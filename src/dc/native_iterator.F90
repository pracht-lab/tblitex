! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later
!
! tblitex is free software: you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! tblitex is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with tblitex.  If not, see <https://www.gnu.org/licenses/>.

!> Linear-scaling DC-SCC iterator: mixes O(N) shell charges (and multipoles),
!> taking charges and energy from the local eigenvectors instead of a global D.
module tblitex_dc_native_iterator
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_basis_type,only:basis_type
  use tblite_container,only:container_cache
  use tblitex_dc_density,only:get_dc_fermi_level,assemble_dc_density,get_dc_electronic_entropy, &
     & dc_occupation
  use tblite_scf_iterator,only:get_electronic_energy,reduce
  use tblitex_dc_local,only:build_local_hamiltonian,build_gfn2_local_hamiltonian, &
     & solve_local_subsystem
  use tblitex_dc_type,only:dc_calculator_type,dc_subsystem_type
  use tblite_integral_type,only:integral_type
  use tblite_scf,only:potential_type,new_potential
  use tblite_wavefunction_type,only:wavefunction_type
  use tblite_xtb_coulomb,only:tb_coulomb
  use tblite_timer,only:timer_type
  use tblitex_dc_mpi,only:dc_mpi_env,dc_mpi_allreduce_inplace,dc_mpi_allgatherv_evals
  implicit none
  private

  public :: dc_native_scc_loop

  type :: dc_broyden_state
    integer :: ndim = 0
    integer :: iter = 0
    integer :: memory = 20
    real(wp) :: damp = 0.4_wp
    real(wp),allocatable :: x_in(:)
    real(wp),allocatable :: r_in(:)
    real(wp),allocatable :: x_last(:)
    real(wp),allocatable :: r_last(:)
    real(wp),allocatable :: delta_r(:,:)
    real(wp),allocatable :: aux_vec(:,:)
    real(wp),allocatable :: overlap(:,:)
    real(wp),allocatable :: weights(:)
    !> Diagonal metric y = scale*x elementwise (1 = no-op) so no state block dominates
    real(wp),allocatable :: scale(:)
  end type

  real(wp),parameter :: w_scale = 0.01_wp
  real(wp),parameter :: min_w = 1.0_wp
  real(wp),parameter :: max_w = 100000.0_wp

  !> Per-block multipliers on the count-normalisation (dc%component_scaling).
  real(wp),parameter :: cscale_dipole = 1.0_wp
  real(wp),parameter :: cscale_quad   = 1.0_wp
  real(wp),parameter :: cscale_dens   = 1.0_wp

  !> Add the local densities D^a_pw to the GFN2 Broyden state; off, since
  !> [qsh, dpat, qpat] alone reach the same fixed point with a far shorter vector.
  logical,parameter :: gfn2_mix_local_density = .false.

  !> Debug switch: evaluate the per-block residual RMS in the GFN2 loop.
  logical,parameter :: diag_tail = .false.

contains

  subroutine dc_broyden_init(mix,ndim)
    !***********************************************
    !* Initialise Broyden mixer for ndim elements.
    !***********************************************
    type(dc_broyden_state),intent(out) :: mix
    integer,intent(in) :: ndim
    mix%ndim = ndim
    mix%iter = 0
    allocate(mix%x_in(ndim),mix%r_in(ndim),source=0.0_wp)
    allocate(mix%x_last(ndim),mix%r_last(ndim),source=0.0_wp)
    allocate(mix%delta_r(ndim,mix%memory),source=0.0_wp)
    allocate(mix%aux_vec(ndim,mix%memory),source=0.0_wp)
    allocate(mix%overlap(mix%memory,mix%memory),source=0.0_wp)
    allocate(mix%weights(mix%memory),source=0.0_wp)
    allocate(mix%scale(ndim),source=1.0_wp)
  end subroutine dc_broyden_init


  subroutine dc_broyden_set(mix,x)
    !***********************************************
    !* Store the reference x_in in scaled coordinates y = scale*x elementwise.
    !***********************************************
    type(dc_broyden_state),intent(inout) :: mix
    real(wp),intent(in) :: x(:)
    mix%x_in(1:mix%ndim) = mix%scale(1:mix%ndim) * x(1:mix%ndim)
  end subroutine dc_broyden_set


  subroutine dc_broyden_diff(mix,x_new)
    !***********************************************
    !* Residual in scaled coordinates, r_in = scale*x_new elementwise - y_in.
    !***********************************************
    type(dc_broyden_state),intent(inout) :: mix
    real(wp),intent(in) :: x_new(:)
    mix%r_in(1:mix%ndim) = mix%scale(1:mix%ndim) * x_new(1:mix%ndim) &
       & - mix%x_in(1:mix%ndim)
  end subroutine dc_broyden_diff


  subroutine dc_broyden_get(mix,x)
    !***********************************************
    !* Return the physical (unscaled) mixed state x = y_in / scale.
    !***********************************************
    type(dc_broyden_state),intent(in) :: mix
    real(wp),intent(out) :: x(:)
    x(1:mix%ndim) = mix%x_in(1:mix%ndim) / mix%scale(1:mix%ndim)
  end subroutine dc_broyden_get


  subroutine build_mixer_scale(mix,nsh,off_dp,off_qp,off_dens,ndim)
    !*******************************************************
    !* Fill the diagonal mixer metric: 1 for charges, cscale_* for the
    !* multipoles, sqrt(nsh/ndens)*cscale_dens for the density block.
    !*******************************************************
    type(dc_broyden_state),intent(inout) :: mix
    integer,intent(in) :: nsh,off_dp,off_qp,off_dens,ndim
    integer :: ndp,nqp,ndens

    mix%scale(:) = 1.0_wp
    ndp   = off_qp   - off_dp
    nqp   = off_dens - off_qp
    ndens = ndim     - off_dens
    if (ndp   > 0) mix%scale(off_dp+1:off_qp)   = cscale_dipole
    if (nqp   > 0) mix%scale(off_qp+1:off_dens) = cscale_quad
    if (ndens > 0) mix%scale(off_dens+1:ndim)   = &
       & sqrt(real(nsh,wp)/real(ndens,wp)) * cscale_dens
  end subroutine build_mixer_scale


  subroutine dc_broyden_collect(mix)
    !***********************************************
    !* Update the Broyden history. Mirrors broyden_mixer%collect.
    !***********************************************
    type(dc_broyden_state),intent(inout) :: mix

    integer :: slot,i,sloti,mem
    real(wp) :: norm_r,norm_dr,inv_norm_dr

    mix%iter = mix%iter + 1

    if (mix%iter == 1) then
      mix%x_last = mix%x_in
      mix%r_last = mix%r_in
      return
    end if

    slot = mod(mix%iter-2,mix%memory) + 1

    norm_r = sqrt(dot_product(mix%r_in,mix%r_in))
    if (norm_r > (w_scale/max_w)) then
      mix%weights(slot) = w_scale / norm_r
    else
      mix%weights(slot) = max_w
    end if
    mix%weights(slot) = min(max(mix%weights(slot),min_w),max_w)

    mix%delta_r(:,slot) = mix%r_in - mix%r_last

    norm_dr = max(sqrt(dot_product(mix%delta_r(:,slot),mix%delta_r(:,slot))), &
       & epsilon(1.0_wp))
    inv_norm_dr = 1.0_wp / norm_dr

    mix%delta_r(:,slot) = inv_norm_dr * mix%delta_r(:,slot)

    mix%aux_vec(:,slot) = mix%damp * mix%delta_r(:,slot) &
       & + inv_norm_dr * (mix%x_in - mix%x_last)

    mem = min(mix%iter-1,mix%memory)
    do i = 1,mem
      sloti = mod((mix%iter-1-mem)+(i-1),mix%memory) + 1
      mix%overlap(slot,sloti) = dot_product(mix%delta_r(:,slot),mix%delta_r(:,sloti))
      mix%overlap(sloti,slot) = mix%overlap(slot,sloti)
    end do

    mix%x_last = mix%x_in
    mix%r_last = mix%r_in
  end subroutine dc_broyden_collect


  subroutine dc_broyden_next(mix,error)
    !***********************************************
    !* Apply the Broyden update to x_in. Mirrors broyden_mixer%next.
    !***********************************************
    type(dc_broyden_state),intent(inout) :: mix
    type(error_type),allocatable,intent(out) :: error

    integer :: mem,start_idx,i,j,si,sj,info
    integer,allocatable :: ipiv(:)
    real(wp),allocatable :: beta(:,:),rhs(:,:)
    real(wp),parameter :: reg = 1.0e-3_wp

    mem = min(mix%iter-1,mix%memory)

    if (mem < 1) then
      mix%x_in = mix%x_in + mix%damp * mix%r_in
      return
    end if

    allocate(beta(mem,mem),rhs(mem,1),source=0.0_wp)

    start_idx = mix%iter - 1 - mem
    do i = 1,mem
      si = mod(start_idx+(i-1),mix%memory) + 1
      rhs(i,1) = mix%weights(si) * dot_product(mix%delta_r(:,si),mix%r_in)
      do j = 1,mem
        sj = mod(start_idx+(j-1),mix%memory) + 1
        beta(i,j) = mix%weights(si) * mix%weights(sj) * mix%overlap(si,sj)
      end do
      beta(i,i) = beta(i,i) + reg*reg
    end do

    allocate(ipiv(mem))
    call dgetrf(mem,mem,beta,mem,ipiv,info)
    if (info /= 0) then
      call fatal_error(error,"DC Broyden: LU factorization failed")
      return
    end if
    call dgetrs('T',mem,1,beta,mem,ipiv,rhs,mem,info)
    if (info /= 0) then
      call fatal_error(error,"DC Broyden: linear solve failed")
      return
    end if

    mix%x_in = mix%x_in + mix%damp * mix%r_in
    do i = 1,mem
      si = mod(start_idx+(i-1),mix%memory) + 1
      mix%x_in = mix%x_in - mix%weights(si) * rhs(i,1) * mix%aux_vec(:,si)
    end do

  end subroutine dc_broyden_next


  function dc_broyden_error(mix) result(err)
    !***********************************************
    !* RMS of residual vector for convergence.
    !***********************************************
    type(dc_broyden_state),intent(in) :: mix
    real(wp) :: err
    if (mix%ndim > 0) then
      err = sqrt(dot_product(mix%r_in,mix%r_in)/real(mix%ndim,wp))
    else
      err = 0.0_wp
    end if
  end function dc_broyden_error


  subroutine get_dc_mulliken(dc,bas,ints,wfn,do_multipoles,xpack,mpi)
    !***********************************************
    !* DC Mulliken charges and optional atomic multipoles from D^a_pw, one gemm
    !* per subsystem. A present xpack receives the D^a_pw blocks, column-major.
    !***********************************************
    use tblite_blas,only:gemm
    type(dc_calculator_type),intent(in) :: dc
    type(basis_type),intent(in) :: bas
    type(integral_type),intent(in) :: ints
    type(wavefunction_type),intent(inout) :: wfn
    logical,intent(in) :: do_multipoles
    real(wp),intent(out),optional :: xpack(:)
    type(dc_mpi_env),intent(in),optional :: mpi

    integer :: isub,i,j,n,p,iao,jao,ish,iat,nocc,k,ipos,mpi_rank,mpi_nprocs
    real(wp) :: e_fermi(2),focc,ssum,dij,dip(3),quad(6)
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    real(wp),allocatable :: CF(:,:),Cocc(:,:),Dpw(:,:)
    integer,allocatable :: ip_off(:)
    logical :: do_mpi

    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if
    do_mpi = mpi_nprocs > 1

    call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)

    !>-- Under MPI a rank holds only its own share: start at 0, add n0sh later
    if (do_mpi) then
      wfn%qsh(:,1) = 0.0_wp
    else
      wfn%qsh(:,1) = wfn%n0sh(:)
    end if
    if (do_multipoles) then
      wfn%dpat(:,:,:) = 0.0_wp
      wfn%qpat(:,:,:) = 0.0_wp
    end if
    if (present(xpack) .and. do_mpi) xpack(:) = 0.0_wp

    !>-- Precomputed xpack offsets; a running accumulator would not be parallel-safe
    allocate(ip_off(dc%n_sub))
    k = 0
    do isub = 1,dc%n_sub
      ip_off(isub) = k
      k = k + dc%sub(isub)%nao_loc**2
    end do

    !>-- xpack blocks are disjoint; buffer AOs are shared between subsystems, hence the atomics
    !$omp parallel do default(shared) schedule(dynamic) &
    !$omp& private(isub,n,nocc,p,focc,i,j,iao,jao,ish,iat,ssum,dip,quad, &
    !$omp&         dij,k,ipos,CF,Cocc,Dpw)
    do isub = 1,dc%n_sub
      n = dc%sub(isub)%nao_loc
      if (n == 0) cycle
      !>-- MPI: only the owning rank holds this subsystem's evecs
      if (mod(isub-1,mpi_nprocs) /= mpi_rank) cycle
      ipos = ip_off(isub)
      allocate(CF(n,n),Cocc(n,n),Dpw(n,n))

      nocc = 0
      do p = 1,n
        focc = dc_occupation(dc%sub(isub)%evals(p),e_fermi,wfn%kt)
        if (focc < tiny(1.0_wp)) cycle
        nocc = nocc + 1
        Cocc(:,nocc) = dc%sub(isub)%evecs(:,p)
        CF(:,nocc)   = focc*dc%sub(isub)%evecs(:,p)
      end do

      !>-- D^a = CF*Cocc^T, then partition weights D^a_pw,ij = 1/2(w_i+w_j) D^a_ij
      Dpw(:,:) = 0.0_wp
      if (nocc > 0) call gemm(CF(:,1:nocc),Cocc(:,1:nocc),Dpw,transb="T")
      do j = 1,n
        do i = 1,n
          Dpw(i,j) = 0.5_wp*(dc%sub(isub)%ao_weights(i) &
             & + dc%sub(isub)%ao_weights(j))*Dpw(i,j)
        end do
      end do

      if (present(xpack)) then
        do j = 1,n
          do i = 1,n
            xpack(ipos + (j-1)*n + i) = Dpw(i,j)
          end do
        end do
      end if

      do i = 1,n
        iao = dc%sub(isub)%ao_loc(i)
        ish = bas%ao2sh(iao)
        iat = bas%ao2at(iao)
        ssum = 0.0_wp
        dip(:) = 0.0_wp
        quad(:) = 0.0_wp
        do j = 1,n
          jao = dc%sub(isub)%ao_loc(j)
          dij = Dpw(i,j)
          ssum = ssum + dij*ints%overlap(iao,jao)
          if (do_multipoles) then
            do k = 1,3
              dip(k) = dip(k) - dij*ints%dipole(k,jao,iao)
            end do
            do k = 1,6
              quad(k) = quad(k) - dij*ints%quadrupole(k,jao,iao)
            end do
          end if
        end do
        !$omp atomic
        wfn%qsh(ish,1) = wfn%qsh(ish,1) - ssum
        if (do_multipoles) then
          do k = 1,3
            !$omp atomic
            wfn%dpat(k,iat,1) = wfn%dpat(k,iat,1) + dip(k)
          end do
          do k = 1,6
            !$omp atomic
            wfn%qpat(k,iat,1) = wfn%qpat(k,iat,1) + quad(k)
          end do
        end if
      end do

      deallocate(CF,Cocc,Dpw)
    end do

    if (do_mpi) then
      call dc_mpi_allreduce_inplace(mpi,wfn%qsh(:,1),bas%nsh)
      if (do_multipoles) then
        call dc_mpi_allreduce_inplace(mpi,wfn%dpat(:,:,1),size(wfn%dpat(:,:,1)))
        call dc_mpi_allreduce_inplace(mpi,wfn%qpat(:,:,1),size(wfn%qpat(:,:,1)))
      end if
      if (present(xpack)) call dc_mpi_allreduce_inplace(mpi,xpack,size(xpack))
      wfn%qsh(:,1) = wfn%qsh(:,1) + wfn%n0sh(:)
    end if

    wfn%qat(:,:) = 0.0_wp
    do ish = 1,bas%nsh
      wfn%qat(bas%sh2at(ish),1) = wfn%qat(bas%sh2at(ish),1) + wfn%qsh(ish,1)
    end do

  end subroutine get_dc_mulliken


  subroutine scatter_local_densities(dc,xvec,density)
    !***********************************************
    !* D^DC = sum_a P^a*D^a (elementwise) from the mixed packed local densities.
    !***********************************************
    type(dc_calculator_type),intent(in) :: dc
    real(wp),intent(in) :: xvec(:)
    real(wp),intent(out) :: density(:,:)

    integer :: isub,i,j,n,iao,jao,ipos

    density(:,:) = 0.0_wp
    ipos = 0
    do isub = 1,dc%n_sub
      n = dc%sub(isub)%nao_loc
      if (n == 0) cycle
      do j = 1,n
        jao = dc%sub(isub)%ao_loc(j)
        do i = 1,n
          iao = dc%sub(isub)%ao_loc(i)
          density(iao,jao) = density(iao,jao) + xvec(ipos + (j-1)*n + i)
        end do
      end do
      ipos = ipos + n*n
    end do
  end subroutine scatter_local_densities


  subroutine unpack_state_to_wfn(bas,nat,off_dp,off_qp,xstate,wfn)
    !***********************************************
    !* Restore qsh, dpat, qpat, qat from [qsh, dpat, qpat, densities].
    !***********************************************
    type(basis_type),intent(in) :: bas
    integer,intent(in) :: nat,off_dp,off_qp
    real(wp),intent(in) :: xstate(:)
    type(wavefunction_type),intent(inout) :: wfn

    integer :: ish,iat,k

    wfn%qsh(:,1) = xstate(1:bas%nsh)
    do iat = 1,nat
      do k = 1,3
        wfn%dpat(k,iat,1) = xstate(off_dp+(iat-1)*3+k)
      end do
      do k = 1,6
        wfn%qpat(k,iat,1) = xstate(off_qp+(iat-1)*6+k)
      end do
    end do
    wfn%qat(:,:) = 0.0_wp
    do ish = 1,bas%nsh
      iat = bas%sh2at(ish)
      wfn%qat(iat,1) = wfn%qat(iat,1) + wfn%qsh(ish,1)
    end do
  end subroutine unpack_state_to_wfn


  function get_dc_electronic_energy(dc,nel,kt) result(e_el)
    !***********************************************
    !* O(N) E_el = sum_a sum_p f_p*eps_p*norm_cent_p, channel-summed f_p in [0,2].
    !***********************************************
    type(dc_calculator_type),intent(in) :: dc
    real(wp),intent(in) :: nel(2),kt
    real(wp) :: e_el

    integer :: isub,p,n
    real(wp) :: e_fermi(2),focc_p
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))

    call get_dc_fermi_level(dc%sub,dc%n_sub,nel,kt,e_fermi)

    e_el = 0.0_wp
    do isub = 1,dc%n_sub
      n = dc%sub(isub)%nao_loc
      do p = 1,n
        focc_p = dc_occupation(dc%sub(isub)%evals(p),e_fermi,kt)
        if (focc_p < tiny(1.0_wp)) cycle
        e_el = e_el + focc_p*dc%sub(isub)%evals(p)*dc%sub(isub)%norm_cent(p)
      end do
    end do

  end function get_dc_electronic_energy


  subroutine dc_native_scc_loop(ctx,mol,dc,wfn,ints,pot,ccache,dcache,icache,energies, &
        & max_iter,econv,pconv,prlevel,use_multipoles,error,timer,rcache,mpi, &
        & converged_out)
    !***********************************************
    !* DC-SCC loop for GFN1 (charges) and GFN2 (charges + multipoles).
    !***********************************************
    use tblite_context,only:context_type,escape
    use tblite_output_format,only:format_string
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(dc_calculator_type),intent(inout) :: dc
    type(wavefunction_type),intent(inout) :: wfn
    type(integral_type),intent(in) :: ints
    type(potential_type),intent(inout) :: pot
    type(container_cache),intent(inout) :: ccache
    type(container_cache),intent(inout),optional :: dcache,icache
    real(wp),intent(inout) :: energies(:)
    integer,intent(in) :: max_iter
    real(wp),intent(in) :: econv,pconv
    integer,intent(in) :: prlevel
    logical,intent(in) :: use_multipoles
    type(error_type),allocatable,intent(out) :: error
    type(timer_type),intent(inout) :: timer
    type(container_cache),intent(inout),optional :: rcache
    !> MPI environment (subsystem loop distributed round-robin; no-op serial)
    type(dc_mpi_env),intent(in),optional :: mpi
    !> .true. if both thresholds were met; hitting max_iter sets no error, the caller decides
    logical,intent(out),optional :: converged_out

    type(dc_broyden_state) :: mix
    integer :: iscf,isub,n,ish,iat,k,ndim_mix,ipos,i,j,iao,jao,p
    integer :: off_dp,off_qp,off_dens,mpi_rank,mpi_nprocs
    real(wp) :: e_band,e_coul,e_vn0,e_vq,vtot,focc_p,arg,part_weight
    real(wp) :: e_total,e_total_old,energy_error,charge_error,e_fermi_x(2)
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    logical :: converged,econverged,pconverged,diag_failed
    real(wp),allocatable :: H_loc(:,:),S_loc(:,:)
    type(error_type),allocatable :: err_loc
    real(wp),allocatable :: ecoul(:),xmix(:),xstate(:)
    real(wp) :: dq_rms,ddp_rms,dqp_rms,dD_rms

    !>-- Pessimistic default so every early return also reports "not converged"
    if (present(converged_out)) converged_out = .false.
    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if

    !>-- Broyden mixer: GFN1 mixes qsh alone, GFN2 [qsh, dpat, qpat, densities]
    if (use_multipoles) then
      off_dp   = dc%calc%bas%nsh
      off_qp   = off_dp + 3*mol%nat
      off_dens = off_qp + 6*mol%nat
      ndim_mix = off_dens
      if (gfn2_mix_local_density) then
        do isub = 1,dc%n_sub
          n = dc%sub(isub)%nao_loc
          ndim_mix = ndim_mix + n*n
        end do
      end if
    else
      ndim_mix = dc%calc%bas%nsh
    end if
    call dc_broyden_init(mix,ndim_mix)
    if (dc%component_scaling .and. use_multipoles) &
       & call build_mixer_scale(mix,dc%calc%bas%nsh,off_dp,off_qp,off_dens,ndim_mix)
    allocate(ecoul(mol%nat),xmix(ndim_mix),xstate(ndim_mix))

    if (prlevel > 0) then
      call ctx%message(repeat("-",60))
      call ctx%message("  cycle         SCC energy     energy error   charge error")
      call ctx%message(repeat("-",60))
    end if

    converged  = .false.
    econverged = .false.
    pconverged = .false.
    e_total_old = 0.0_wp

    !>-- Persistent GFN2 state: the Broyden reference always builds the current potential
    if (use_multipoles) then
      xstate(:) = 0.0_wp
      xstate(1:dc%calc%bas%nsh) = wfn%qsh(:,1)
    end if

    do iscf = 1,max_iter
      if (converged) exit

      if (use_multipoles) then
        call unpack_state_to_wfn(dc%calc%bas,mol%nat,off_dp,off_qp,xstate,wfn)
        call dc_broyden_set(mix,xstate)
      else
        xmix(1:dc%calc%bas%nsh) = wfn%qsh(:,1)
        call dc_broyden_set(mix,xmix)
      end if

      !>-- Self-consistent GFN2 D4 potential included; omitting it gives the wrong fixed point
      call timer%push("scc-potential")
      call pot%reset
      if (allocated(dc%calc%coulomb)) then
        call dc%calc%coulomb%get_potential(mol,ccache,wfn,pot)
      end if
      if (allocated(dc%calc%dispersion).and.present(dcache)) then
        call dc%calc%dispersion%get_potential(mol,dcache,wfn,pot)
      end if
      if (allocated(dc%calc%interactions).and.present(icache)) then
        call dc%calc%interactions%get_potential(mol,icache,wfn,pot)
      end if
      call timer%pop

      !>-- MPI round-robin, then OMP; run with MKL_NUM_THREADS=1 to avoid oversubscription
      call timer%push("scc-localdiag")
      diag_failed = .false.
      !$omp parallel do default(shared) schedule(dynamic) &
      !$omp& private(isub,n,H_loc,S_loc,err_loc)
      do isub = mpi_rank+1,dc%n_sub,mpi_nprocs
        if (diag_failed) cycle
        n = dc%sub(isub)%nao_loc
        if (n == 0) cycle
        allocate(H_loc(n,n),S_loc(n,n))
        if (use_multipoles) then
          call build_gfn2_local_hamiltonian(dc%sub(isub),dc%calc%bas,ints,pot,H_loc,S_loc)
        else
          call build_local_hamiltonian(dc%sub(isub),dc%calc%bas,ints,pot,H_loc,S_loc)
        end if
        call solve_local_subsystem(dc%sub(isub),H_loc,S_loc,err_loc)
        deallocate(H_loc,S_loc)
        if (allocated(err_loc)) then
          !$omp critical
          if (.not.allocated(error)) call move_alloc(err_loc,error)
          diag_failed = .true.
          !$omp end critical
        end if
      end do
      if (diag_failed) return
      if (present(mpi)) call dc_mpi_allgatherv_evals(mpi,dc%sub,dc%n_sub)
      call timer%pop

      call timer%push("scc-mulliken")
      if (use_multipoles .and. gfn2_mix_local_density) then
        call get_dc_mulliken(dc,dc%calc%bas,ints,wfn,use_multipoles, &
           & xpack=xmix(off_dens+1:ndim_mix),mpi=mpi)
      else
        call get_dc_mulliken(dc,dc%calc%bas,ints,wfn,use_multipoles,mpi=mpi)
      end if
      call timer%pop
      if (use_multipoles) then
        xmix(1:dc%calc%bas%nsh) = wfn%qsh(:,1)
        do iat = 1,mol%nat
          do k = 1,3
            xmix(off_dp+(iat-1)*3+k) = wfn%dpat(k,iat,1)
          end do
          do k = 1,6
            xmix(off_qp+(iat-1)*6+k) = wfn%qpat(k,iat,1)
          end do
        end do
      else
        xmix(1:dc%calc%bas%nsh) = wfn%qsh(:,1)
      end if

      !>-- Convergence on the physical variables alone; the density block would swamp the RMS
      if (use_multipoles) then
        charge_error = sqrt(sum((xmix(1:off_dens)-xstate(1:off_dens))**2) &
           & / real(off_dens,wp))
        if (diag_tail) then
          dq_rms  = sqrt(sum((xmix(1:off_dp)-xstate(1:off_dp))**2) &
             & / real(off_dp,wp))
          ddp_rms = sqrt(sum((xmix(off_dp+1:off_qp)-xstate(off_dp+1:off_qp))**2) &
             & / real(off_qp-off_dp,wp))
          dqp_rms = sqrt(sum((xmix(off_qp+1:off_dens)-xstate(off_qp+1:off_dens))**2) &
             & / real(off_dens-off_qp,wp))
        end if
      end if
      call timer%push("scc-broyden")
      call dc_broyden_diff(mix,xmix)
      call dc_broyden_collect(mix)
      if (.not.use_multipoles) charge_error = dc_broyden_error(mix)
      call dc_broyden_next(mix,error)
      call timer%pop
      if (allocated(error)) return

      if (use_multipoles) then
        call dc_broyden_get(mix,xstate)
        call unpack_state_to_wfn(dc%calc%bas,mol%nat,off_dp,off_qp,xstate,wfn)
      else
        wfn%qsh(:,1) = mix%x_in(1:dc%calc%bas%nsh)
      end if
      wfn%qat(:,:) = 0.0_wp
      do ish = 1,dc%calc%bas%nsh
        iat = dc%calc%bas%sh2at(ish)
        wfn%qat(iat,1) = wfn%qat(iat,1) + wfn%qsh(ish,1)
      end do

      call timer%push("scc-energy")
      e_band = get_dc_electronic_energy(dc,wfn%nel,wfn%kt)

      e_vn0 = 0.0_wp
      e_vq  = 0.0_wp
      do ish = 1,dc%calc%bas%nsh
        vtot = pot%vsh(ish,1) + pot%vat(dc%calc%bas%sh2at(ish),1)
        e_vn0 = e_vn0 + vtot * wfn%n0sh(ish)
        e_vq  = e_vq  + vtot * wfn%qsh(ish,1)
      end do
      if (use_multipoles) then
        do iat = 1,mol%nat
          do k = 1,size(wfn%dpat,1)
            e_vq = e_vq + wfn%dpat(k,iat,1) * pot%vdp(k,iat,1)
          end do
          do k = 1,size(wfn%qpat,1)
            e_vq = e_vq + wfn%qpat(k,iat,1) * pot%vqp(k,iat,1)
          end do
        end do
      end if

      ecoul(:) = 0.0_wp
      if (allocated(dc%calc%coulomb)) then
        call dc%calc%coulomb%get_energy(mol,ccache,wfn,ecoul)
      end if
      e_coul = sum(ecoul)
      call timer%pop

      e_total = e_band + e_vn0 - e_vq + e_coul
      energy_error = e_total - e_total_old

      econverged = (abs(energy_error) < econv .and. iscf > 1)
      pconverged = (charge_error < pconv .and. iscf > 1)
      converged  = econverged .and. pconverged

      if (prlevel > 0) then
        call ctx%message(format_string(iscf,"(i7)")// &
           & format_string(e_total,"(g24.13)")// &
           & escape(merge(ctx%terminal%green,ctx%terminal%red,econverged))// &
           & format_string(energy_error,"(es16.7)")// &
           & escape(merge(ctx%terminal%green,ctx%terminal%red,pconverged))// &
           & format_string(charge_error,"(es16.7)")// &
           & escape(ctx%terminal%reset))
      end if


      e_total_old = e_total
    end do

    if (prlevel > 0) then
      call ctx%message(repeat("-",60))
      call ctx%message("")
    end if

    !>-- Downstream tooling keys on this warning line
    if (.not.converged) then
      call ctx%message("WARNING: DC-SCC not converged in "// &
         & format_string(max_iter,"(i0)")//" cycles")
    end if
    if (present(converged_out)) converged_out = converged

    call timer%push("scc-final-energy")
    if (use_multipoles) then
      !>-- GFN2: exact Tr(D*H0) + components, the eigenvalue formula misses
      !>   the multipole cross-terms and their double counting
      call assemble_dc_multipole_energy(dc,mol,wfn,ints,ccache,dcache,icache, &
         & rcache,energies,mpi)
    else
      !>-- GFN1: O(N) eigenvalue sum plus the Mermin -T*S_el of next_scf
      block
        real(wp) :: e_h0_per_at,e_fermi_ts(2)
        call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi_ts)
        call get_dc_electronic_entropy(dc%sub,dc%n_sub,e_fermi_ts,wfn%kt,dc%e_ts)
        e_h0_per_at = (e_band + e_vn0 - e_vq + dc%e_ts) / real(mol%nat,wp)
        energies(:) = ecoul(:)
        do iat = 1,mol%nat
          energies(iat) = energies(iat) + e_h0_per_at
        end do
      end block
    end if
    call timer%pop

  end subroutine dc_native_scc_loop

  subroutine assemble_dc_multipole_energy(dc,mol,wfn,ints,ccache,dcache,icache, &
     & rcache,energies,mpi)
    !***********************************************************
    !* Atom-resolved GFN2 energy: Tr(D*H0) plus every component energy.
    !***********************************************************
    type(dc_calculator_type),intent(inout) :: dc
    type(structure_type),intent(in) :: mol
    type(wavefunction_type),intent(inout) :: wfn
    type(integral_type),intent(in) :: ints
    type(container_cache),intent(inout) :: ccache
    type(container_cache),intent(inout),optional :: dcache,icache,rcache
    real(wp),intent(out) :: energies(:)
    type(dc_mpi_env),intent(in),optional :: mpi

    real(wp) :: esum

    !>-- Summing D^a_pw gives a Mulliken analysis of D^DC without forming it
    call get_dc_mulliken(dc,dc%calc%bas,ints,wfn,.true.,mpi=mpi)
    !>-- Component sums are snapshot between container calls onto dc%e_*
    energies(:) = 0.0_wp
    call get_dc_local_h0_energy(dc,wfn,ints,energies,mpi)
    dc%e_h0 = sum(energies)
    if (allocated(dc%calc%coulomb)) call dc%calc%coulomb%get_energy(mol,ccache,wfn,energies)
    dc%e_coulomb = sum(energies)-dc%e_h0
    if (allocated(dc%calc%dispersion).and.present(dcache)) &
       & call dc%calc%dispersion%get_energy(mol,dcache,wfn,energies)
    dc%e_disp_sc = sum(energies)-dc%e_h0-dc%e_coulomb
    if (allocated(dc%calc%interactions).and.present(icache)) &
       & call dc%calc%interactions%get_energy(mol,icache,wfn,energies)
    dc%e_inter = sum(energies)-dc%e_h0-dc%e_coulomb-dc%e_disp_sc
    dc%e_rep_sc = 0.0_wp
    if (allocated(dc%calc%repulsion).and.present(rcache)) then
      esum = sum(energies)
      call dc%calc%repulsion%get_energy(mol,rcache,wfn,energies)
      dc%e_rep_sc = sum(energies)-esum
    end if

    !>-- Mermin entropy -T*S_el as in next_scf; without it the energy is E, not F
    block
      real(wp) :: e_fermi_ts(2)
      call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi_ts)
      call get_dc_electronic_entropy(dc%sub,dc%n_sub,e_fermi_ts,wfn%kt,dc%e_ts)
      energies(:) = energies(:)+dc%e_ts/real(size(energies),wp)
    end block

  end subroutine assemble_dc_multipole_energy

  subroutine get_dc_local_h0_energy(dc,wfn,ints,energies,mpi)
    !***********************************************************
    !* O(N) atom-resolved Tr(D^DC*H0) = sum_a sum_{i,j in L(a)} 1/2(w_i+w_j) D^a_ij
    !* H0_ij, no global D^DC. Pairs go to the atom owning the column AO.
    !***********************************************************
    use tblite_blas,only:gemm
    type(dc_calculator_type),intent(in) :: dc
    type(wavefunction_type),intent(in) :: wfn
    type(integral_type),intent(in) :: ints
    real(wp),intent(inout) :: energies(:)
    type(dc_mpi_env),intent(in),optional :: mpi

    integer :: isub,i,j,n,p,iao,jao,iat,nocc,mpi_rank,mpi_nprocs
    real(wp) :: e_fermi(2),focc,pw,eloc
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    real(wp),allocatable :: CF(:,:),Cocc(:,:),Dloc(:,:),e_at(:)

    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if

    call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)

    !>-- Local buffer: one allreduce, and energies stays additive for the caller
    allocate(e_at(size(energies)),source=0.0_wp)

    !>-- Buffer atoms are shared between subsystems, hence the array reduction
    !$omp parallel do default(shared) schedule(dynamic) &
    !$omp& private(isub,n,nocc,p,focc,i,j,iao,jao,iat,pw,eloc,CF,Cocc,Dloc) &
    !$omp& reduction(+:e_at)
    do isub = mpi_rank+1,dc%n_sub,mpi_nprocs
      n = dc%sub(isub)%nao_loc
      if (n == 0) cycle
      allocate(CF(n,n),Cocc(n,n),Dloc(n,n))
      nocc = 0
      do p = 1,n
        focc = dc_occupation(dc%sub(isub)%evals(p),e_fermi,wfn%kt)
        if (focc < tiny(1.0_wp)) cycle
        nocc = nocc + 1
        Cocc(:,nocc) = dc%sub(isub)%evecs(:,p)
        CF(:,nocc)   = focc*dc%sub(isub)%evecs(:,p)
      end do
      Dloc(:,:) = 0.0_wp
      if (nocc > 0) call gemm(CF(:,1:nocc),Cocc(:,1:nocc),Dloc,transb="T")
      do j = 1,n
        jao = dc%sub(isub)%ao_loc(j)
        iat = dc%calc%bas%ao2at(jao)
        eloc = 0.0_wp
        do i = 1,n
          iao = dc%sub(isub)%ao_loc(i)
          pw = 0.5_wp*(dc%sub(isub)%ao_weights(i)+dc%sub(isub)%ao_weights(j))
          eloc = eloc + pw*Dloc(i,j)*ints%hamiltonian(iao,jao)
        end do
        e_at(iat) = e_at(iat) + eloc
      end do
      deallocate(CF,Cocc,Dloc)
    end do

    if (mpi_nprocs > 1) call dc_mpi_allreduce_inplace(mpi,e_at,size(e_at))
    energies(:) = energies + e_at

  end subroutine get_dc_local_h0_energy

end module tblitex_dc_native_iterator
