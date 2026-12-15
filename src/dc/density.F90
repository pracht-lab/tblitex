! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> DC density matrix from the local subsystem MOs, D^DC_{mu,nu} = sum_a P^a_{mu,nu} D^a_{mu,nu}
!> with P^a = 1 inside S(a), 1/2 on the boundary, 0 in B(a), plus the global Fermi level
!> that fixes the occupations of the pooled local spectra.
module tblitex_dc_density
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_basis_type,only:basis_type
  use tblitex_dc_type,only:dc_subsystem_type,dc_calculator_type
  use tblitex_dc_mpi,only:dc_mpi_env,dc_mpi_allreduce_inplace
  use tblitex_dc_partition,only:atom_in_subsystem,becke_weight_gradient, &
     & membership_ramp_deriv
  implicit none
  private

  public :: get_dc_fermi_level,assemble_dc_density, &
     & assemble_dc_energy_weighted_density,get_dc_partition_gradient, &
     & get_dc_electronic_entropy,dc_fermi_occ,dc_occupation

contains

  pure function dc_fermi_occ(e,e_fermi,kt) result(f)
    !*****************************************************************
    !* Occupation (0..1) of one orbital in one channel; step function for kt <= sqrt(tiny).
    !*****************************************************************
    real(wp),intent(in) :: e,e_fermi,kt
    real(wp) :: f
    real(wp) :: arg
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    if (kt > sqrttiny) then
      arg = (e-e_fermi)/kt
      f = merge(1.0_wp/(exp(min(arg,50.0_wp))+1.0_wp),0.0_wp,arg < 50.0_wp)
    else
      f = merge(1.0_wp,0.0_wp,e <= e_fermi)
    end if
  end function dc_fermi_occ

  pure function dc_occupation(e,e_fermi,kt) result(f)
    !*****************************************************************
    !* Total occupation (0..2) from the two channel Fermi levels.
    !*****************************************************************
    real(wp),intent(in) :: e,e_fermi(2),kt
    real(wp) :: f
    f = dc_fermi_occ(e,e_fermi(1),kt)+dc_fermi_occ(e,e_fermi(2),kt)
  end function dc_occupation

  subroutine get_dc_fermi_level(sub,n_sub,nel,kt,e_fermi)
    !*****************************************************************************
    !* Global Fermi level per channel from the norm_cent-weighted pooled spectrum of
    !* sub (evals and norm_cent pre-filled), open shell filled as in tblite's scf/diag.f90.
    !*****************************************************************************
    type(dc_subsystem_type),intent(in) :: sub(:)
    integer,intent(in) :: n_sub
    real(wp),intent(in) :: nel(2)
    real(wp),intent(in) :: kt
    real(wp),intent(out) :: e_fermi(2)

    integer :: isub,p,ntot,idx,imin,ichan
    real(wp),allocatable :: pool_e(:),pool_nc(:)
    real(wp) :: tmp_e,tmp_nc

    !>-- Pool the eigenvalues with their norm_cent weights and sort by energy
    ntot = 0
    do isub = 1,n_sub
      ntot = ntot+size(sub(isub)%evals)
    end do

    allocate(pool_e(ntot),pool_nc(ntot))
    idx = 0
    do isub = 1,n_sub
      do p = 1,size(sub(isub)%evals)
        idx = idx+1
        pool_e(idx) = sub(isub)%evals(p)
        pool_nc(idx) = sub(isub)%norm_cent(p)
      end do
    end do

    do idx = 2,ntot
      tmp_e = pool_e(idx)
      tmp_nc = pool_nc(idx)
      imin = idx-1
      do while (imin >= 1.and.pool_e(imin) > tmp_e)
        pool_e(imin+1) = pool_e(imin)
        pool_nc(imin+1) = pool_nc(imin)
        imin = imin-1
      end do
      pool_e(imin+1) = tmp_e
      pool_nc(imin+1) = tmp_nc
    end do

    call solve_channel_fermi(pool_e,pool_nc,ntot,nel(1),kt,e_fermi(1))
    if (abs(nel(2)-nel(1)) <= epsilon(1.0_wp)) then
      e_fermi(2) = e_fermi(1)
    else
      call solve_channel_fermi(pool_e,pool_nc,ntot,nel(2),kt,e_fermi(2))
    end if

  end subroutine get_dc_fermi_level

  subroutine solve_channel_fermi(pool_e,pool_nc,ntot,nel,kt,e_fermi)
    !*****************************************************************************
    !* Solve sum_p nc_p f(eps_p - eps_F) = nel on the sorted pooled spectrum, Newton with a
    !* full-spectrum bisection bracket (+/-10*kt would miss the SOMO of gapped odd-electron systems).
    !*****************************************************************************
    real(wp),intent(in) :: pool_e(:),pool_nc(:)
    integer,intent(in) :: ntot
    real(wp),intent(in) :: nel
    real(wp),intent(in) :: kt
    real(wp),intent(out) :: e_fermi

    integer :: idx,p,ncycle
    integer,parameter :: max_cycle = 200
    real(wp),parameter :: thr = sqrt(epsilon(1.0_wp))
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    real(wp) :: total_n,total_dn,fermi_f,fermi_df,change_ef,arg
    real(wp) :: e_lo,e_hi,cum_n,margin

    if (nel <= 0.0_wp) then
      e_fermi = pool_e(1)-10.0_wp*max(kt,0.1_wp)
      return
    end if

    !>-- Initial guess: gap midpoint at an exact fill, else the fractional level
    cum_n = 0.0_wp
    e_fermi = pool_e(ntot)+5.0_wp*kt   ! fallback: above the highest level
    do idx = 1,ntot
      cum_n = cum_n+pool_nc(idx)
      if (cum_n >= nel-thr) then
        if (abs(cum_n-nel) <= thr.and.idx < ntot) then
          e_fermi = 0.5_wp*(pool_e(idx)+pool_e(idx+1))
        else
          e_fermi = pool_e(idx)
        end if
        exit
      end if
    end do

    margin = 10.0_wp*max(kt,0.1_wp)
    e_lo = pool_e(1)-margin
    e_hi = pool_e(ntot)+margin

    do ncycle = 1,max_cycle
      total_n = 0.0_wp
      total_dn = 0.0_wp
      do p = 1,ntot
        if (kt > sqrttiny) then
          arg = (pool_e(p)-e_fermi)/kt
          if (arg < 50.0_wp) then
            fermi_f = 1.0_wp/(exp(arg)+1.0_wp)
            fermi_df = exp(arg)/(kt*(exp(arg)+1.0_wp)**2)
          else
            fermi_f = 0.0_wp
            fermi_df = 0.0_wp
          end if
        else
          fermi_f = merge(1.0_wp,0.0_wp,pool_e(p) <= e_fermi)
          fermi_df = 0.0_wp
        end if
        total_n = total_n+pool_nc(p)*fermi_f
        total_dn = total_dn+pool_nc(p)*fermi_df
      end do

      if (total_n < nel) then
        e_lo = max(e_lo,e_fermi)
      else
        e_hi = min(e_hi,e_fermi)
      end if

      if (abs(nel-total_n) <= thr) exit

      if (total_dn > sqrttiny) then
        change_ef = (nel-total_n)/total_dn
        !>-- Newton only while the step stays sane, else bisect
        if (abs(change_ef) < 10.0_wp) then
          e_fermi = e_fermi+change_ef
        else
          e_fermi = 0.5_wp*(e_lo+e_hi)
        end if
      else
        if (e_hi-e_lo > sqrttiny) then
          e_fermi = 0.5_wp*(e_lo+e_hi)
        end if
      end if
    end do

  end subroutine solve_channel_fermi

  subroutine get_dc_electronic_entropy(sub,n_sub,e_fermi,kt,ts)
    !*****************************************************************
    !* Mermin entropy, ts = -T*S_el [Eh] = kT sum_s sum_{a,p} w^a_p
    !* [f ln f + (1-f)ln(1-f)] with w = norm_cent.  ts <= 0.
    !*****************************************************************
    type(dc_subsystem_type),intent(in) :: sub(:)
    integer,intent(in) :: n_sub
    real(wp),intent(in) :: e_fermi(2)
    real(wp),intent(in) :: kt
    real(wp),intent(out) :: ts

    integer :: isub,p,ichan
    real(wp) :: arg,f
    real(wp),parameter :: sqrttiny = sqrt(tiny(1.0_wp))
    real(wp),parameter :: thr = 1.0e-14_wp

    ts = 0.0_wp
    if (kt <= sqrttiny) return
    do ichan = 1,2
      do isub = 1,n_sub
        do p = 1,size(sub(isub)%evals)
          arg = (sub(isub)%evals(p)-e_fermi(ichan))/kt
          if (abs(arg) > 50.0_wp) cycle
          f = 1.0_wp/(exp(arg)+1.0_wp)
          if (f < thr .or. f > 1.0_wp-thr) cycle
          ts = ts + kt*sub(isub)%norm_cent(p) &
             & *(f*log(f)+(1.0_wp-f)*log(1.0_wp-f))
        end do
      end do
    end do

  end subroutine get_dc_electronic_entropy

  subroutine assemble_dc_density(sub,n_sub,e_fermi,kt,density,mpi)
    !*****************************************************************************
    !* Add D^DC = sum_a P^a*D^a (elementwise, P^a_{ij} = 1/2(w_i+w_j)) to density; MPI round-robin.
    !*****************************************************************************
    type(dc_subsystem_type),intent(in) :: sub(:)
    integer,intent(in) :: n_sub
    real(wp),intent(in) :: e_fermi(2)
    real(wp),intent(in) :: kt
    real(wp),intent(inout) :: density(:,:,:)
    type(dc_mpi_env),intent(in),optional :: mpi

    integer :: isub,p,i,j,iao,jao,n,mpi_rank,mpi_nprocs
    real(wp) :: focc_p
    real(wp) :: part_weight

    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if

    !$omp parallel do schedule(runtime) default(none) &
    !$omp shared(sub, n_sub, e_fermi, kt, density, mpi_rank, mpi_nprocs) &
    !$omp private(isub, p, i, j, iao, jao, n, focc_p, part_weight)
    do isub = mpi_rank+1,n_sub,mpi_nprocs
      n = sub(isub)%nao_loc
      do p = 1,n
        focc_p = dc_occupation(sub(isub)%evals(p),e_fermi,kt)
        if (focc_p < tiny(1.0_wp)) cycle

        do j = 1,n
          jao = sub(isub)%ao_loc(j)
          do i = 1,n
            iao = sub(isub)%ao_loc(i)
            part_weight = 0.5_wp*(sub(isub)%ao_weights(i)+sub(isub)%ao_weights(j))
            if (part_weight < tiny(1.0_wp)) cycle
            !$omp atomic
            density(iao,jao,1) = density(iao,jao,1) &
               & +focc_p*part_weight*sub(isub)%evecs(i,p)*sub(isub)%evecs(j,p)
          end do
        end do
      end do
    end do
    !$omp end parallel do

    if (present(mpi)) then
      call dc_mpi_allreduce_inplace(mpi,density,size(density))
    end if

  end subroutine assemble_dc_density

  subroutine assemble_dc_energy_weighted_density(sub,n_sub,e_fermi,kt,wdensity,mpi)
    !*****************************************************************************
    !* Energy-weighted density W^DC for the gradient, weighted as D^DC.
    !*****************************************************************************
    type(dc_subsystem_type),intent(in) :: sub(:)
    integer,intent(in) :: n_sub
    real(wp),intent(in) :: e_fermi(2)
    real(wp),intent(in) :: kt
    real(wp),intent(inout) :: wdensity(:,:,:)
    type(dc_mpi_env),intent(in),optional :: mpi

    integer :: isub,p,i,j,iao,jao,n,mpi_rank,mpi_nprocs
    real(wp) :: wocc_p
    real(wp) :: part_weight

    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if

    !$omp parallel do schedule(runtime) default(none) &
    !$omp shared(sub, n_sub, e_fermi, kt, wdensity, mpi_rank, mpi_nprocs) &
    !$omp private(isub, p, i, j, iao, jao, n, wocc_p, part_weight)
    do isub = mpi_rank+1,n_sub,mpi_nprocs
      n = sub(isub)%nao_loc
      do p = 1,n
        wocc_p = sub(isub)%evals(p)*dc_occupation(sub(isub)%evals(p),e_fermi,kt)

        do j = 1,n
          jao = sub(isub)%ao_loc(j)
          do i = 1,n
            iao = sub(isub)%ao_loc(i)
            part_weight = 0.5_wp*(sub(isub)%ao_weights(i)+sub(isub)%ao_weights(j))
            if (part_weight < tiny(1.0_wp)) cycle
            !$omp atomic
            wdensity(iao,jao,1) = wdensity(iao,jao,1) &
               & +wocc_p*part_weight*sub(isub)%evecs(i,p)*sub(isub)%evecs(j,p)
          end do
        end do
      end do
    end do
    !$omp end parallel do

    if (present(mpi)) then
      call dc_mpi_allreduce_inplace(mpi,wdensity,size(wdensity))
    end if

  end subroutine assemble_dc_energy_weighted_density

  subroutine get_dc_partition_gradient(dc,mol,bas,fock,overlap,e_fermi,kt,gradient)
    !*****************************************************************************
    !* Partition weight contribution dE/dR_A|_P = sum_a sum_{k in L(a)} Q^a_k dw^a_k/dR_A,
    !* Q^a_k = sum_{mu in k} sum_{nu in L(a)} D^a_{mu,nu} (F-eps_F*S)_{g(mu)g(nu)}; the eps_F*S
    !* term enforces N_e = const, and dw^a_k/dR_A splits into direct and centroid parts.
    !*****************************************************************************
    type(dc_calculator_type),intent(in) :: dc
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: fock(:,:)
    real(wp),intent(in) :: overlap(:,:)
    real(wp),intent(in) :: e_fermi(2)
    real(wp),intent(in) :: kt
    real(wp),intent(inout) :: gradient(:,:)

    integer :: isub,jsub,iloc,iat,i,j,n,p,iao,jao,ichan
    integer :: n_sub_atom,idx,iao_start,iao_end,iao_loc
    real(wp) :: focc_p,Q_k
    real(wp) :: ri(3)

    real(wp),allocatable :: D_loc(:,:,:)
    real(wp),allocatable :: dw_drk(:),dw_dR(:,:)
    real(wp),allocatable :: grad_cent(:,:)
    integer,allocatable :: sub_list(:)
    integer,allocatable :: ao_start(:),ao_count(:)

    real(wp),allocatable :: W_loc(:,:,:),Sa(:)
    real(wp) :: gij,dsig,ehat(3),rr,ev
    integer :: abuf,anear

    if (.not.(dc%smooth_partition.or.dc%smooth_membership)) return
    if (dc%n_sub <= 1) return

    allocate(sub_list(dc%n_sub))
    allocate(dw_drk(3),dw_dR(3,dc%n_sub))
    allocate(grad_cent(3,dc%n_sub),source=0.0_wp)

    do isub = 1,dc%n_sub
      n = dc%sub(isub)%nao_loc
      if (n == 0) cycle

      !>-- Local densities D^a_s, per channel since Q_k needs its own eps_F(s)
      allocate(D_loc(n,n,2),source=0.0_wp)
      do ichan = 1,2
        do p = 1,n
          focc_p = dc_fermi_occ(dc%sub(isub)%evals(p),e_fermi(ichan),kt)
          if (focc_p < tiny(1.0_wp)) cycle
          do j = 1,n
            do i = 1,n
              D_loc(i,j,ichan) = D_loc(i,j,ichan) &
                 & +focc_p*dc%sub(isub)%evecs(i,p)*dc%sub(isub)%evecs(j,p)
            end do
          end do
        end do
      end do

      !>-- Reconstruction-weight gradient dw/dR (--smooth only)
      if (dc%smooth_partition) then

      allocate(ao_start(dc%sub(isub)%nat_loc),ao_count(dc%sub(isub)%nat_loc))
      iao_loc = 0
      do iloc = 1,dc%sub(isub)%nat_loc
        ao_start(iloc) = iao_loc+1
        iat = dc%sub(isub)%atoms_loc(iloc)
        ao_count(iloc) = 0
        block
          integer :: ii,ish,ish_glob
          ii = bas%ish_at(iat)
          do ish = 1,bas%nsh_at(iat)
            ish_glob = ii+ish
            ao_count(iloc) = ao_count(iloc)+bas%nao_sh(ish_glob)
          end do
        end block
        iao_loc = iao_loc+ao_count(iloc)
      end do

      !>-- Q^a_k and the weight gradient of every atom in L(a)
      do iloc = 1,dc%sub(isub)%nat_loc
        iat = dc%sub(isub)%atoms_loc(iloc)
        ri(:) = mol%xyz(:,iat)

        Q_k = 0.0_wp
        iao_start = ao_start(iloc)
        iao_end = ao_start(iloc)+ao_count(iloc)-1
        do ichan = 1,2
          do i = iao_start,iao_end
            iao = dc%sub(isub)%ao_loc(i)
            do j = 1,n
              jao = dc%sub(isub)%ao_loc(j)
              Q_k = Q_k+D_loc(i,j,ichan) &
                 & *(fock(iao,jao)-e_fermi(ichan)*overlap(iao,jao))
            end do
          end do
        end do

        n_sub_atom = 0
        do jsub = 1,dc%n_sub
          if (atom_in_subsystem(iat,dc%sub(jsub))) then
            n_sub_atom = n_sub_atom+1
            sub_list(n_sub_atom) = jsub
          end if
        end do

        if (n_sub_atom <= 1) cycle

        call becke_weight_gradient(ri,isub,sub_list,n_sub_atom,dc, &
           & dw_drk,dw_dR)

        gradient(:,iat) = gradient(:,iat)+Q_k*dw_drk(:)

        do idx = 1,n_sub_atom
          jsub = sub_list(idx)
          grad_cent(:,jsub) = grad_cent(:,jsub)+Q_k*dw_dR(:,idx)
        end do
      end do

      deallocate(ao_start,ao_count)
      end if   ! smooth_partition

      !>-- Membership-switch gradient dsigma/dR (--smooth-membership): only the scaling
      !>   f_ij=sigma_i*sigma_j on different atoms depends on sigma, giving dE/dsigma_a =
      !>   2 sum_{i in a} sum_{j not in a} g_ij sigma_j, g_ij = D^a_ij H^a_ij - W^a_ij S^a_ij
      if (dc%smooth_membership.and.allocated(dc%sub(isub)%ao_sca)) then
        allocate(W_loc(n,n,2),source=0.0_wp)
        do ichan = 1,2
          do p = 1,n
            focc_p = dc_fermi_occ(dc%sub(isub)%evals(p),e_fermi(ichan),kt)
            if (focc_p < tiny(1.0_wp)) cycle
            ev = focc_p*dc%sub(isub)%evals(p)
            do j = 1,n
              do i = 1,n
                W_loc(i,j,ichan) = W_loc(i,j,ichan) &
                   & +ev*dc%sub(isub)%evecs(i,p)*dc%sub(isub)%evecs(j,p)
              end do
            end do
          end do
        end do

        allocate(Sa(dc%sub(isub)%nat_loc),source=0.0_wp)
        !>-- g_ij carries the Yang-Lee P^a_ij weight; hard buffer states (0) drop out
        do i = 1,n
          iao = dc%sub(isub)%ao_loc(i)
          do j = 1,n
            if (dc%sub(isub)%ao_atom(i) == dc%sub(isub)%ao_atom(j)) cycle
            jao = dc%sub(isub)%ao_loc(j)
            gij = 0.5_wp*(dc%sub(isub)%ao_weights(i)+dc%sub(isub)%ao_weights(j)) &
               & *((D_loc(i,j,1)+D_loc(i,j,2))*fock(iao,jao) &
               &  -(W_loc(i,j,1)+W_loc(i,j,2))*overlap(iao,jao))
            Sa(dc%sub(isub)%ao_atom(i)) = Sa(dc%sub(isub)%ao_atom(i)) &
               & +gij*dc%sub(isub)%ao_sca(j)
          end do
        end do
        Sa(:) = 2.0_wp*Sa(:)

        !>-- Distribute dE/dsigma_a * dsigma_a/dR over buffer and nearest central atom
        do iloc = dc%sub(isub)%nat_cent+1,dc%sub(isub)%nat_loc
          anear = dc%sub(isub)%sw_near(iloc)
          if (anear == 0) cycle
          rr = dc%sub(isub)%sw_rmin(iloc)
          dsig = membership_ramp_deriv(rr,dc%r_buf,dc%r_switch)
          if (dsig == 0.0_wp.or.rr < tiny(1.0_wp)) cycle
          abuf = dc%sub(isub)%atoms_loc(iloc)
          ehat(:) = (mol%xyz(:,abuf)-mol%xyz(:,anear))/rr
          gradient(:,abuf) = gradient(:,abuf)+Sa(iloc)*dsig*ehat(:)
          gradient(:,anear) = gradient(:,anear)-Sa(iloc)*dsig*ehat(:)
        end do

        deallocate(W_loc,Sa)
      end if

      deallocate(D_loc)
    end do

    !>-- Distribute the centroid gradients, dR_gamma/dR_A = (1/|S(gamma)|) I
    do isub = 1,dc%n_sub
      if (dc%sub(isub)%nat_cent == 0) cycle
      do iloc = 1,dc%sub(isub)%nat_cent
        iat = dc%sub(isub)%atoms_loc(iloc)
        gradient(:,iat) = gradient(:,iat) &
           & +grad_cent(:,isub)/real(dc%sub(isub)%nat_cent,wp)
      end do
    end do

  end subroutine get_dc_partition_gradient

end module tblitex_dc_density
