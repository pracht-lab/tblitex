! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Non-self-consistent GFN0-xTB single-point driver: EEQ charges, one
!> Hamiltonian build and diagonalisation, the classical corrections and the
!> analytic gradient with its CN and charge chain rules.
module tblitex_gfn0_singlepoint
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_adjlist,only:adjacency_list,new_adjacency_list
  use tblite_basis_type,only:get_cutoff
  use tblite_blas,only:gemv
  use tblite_container,only:container_cache
  use tblite_context,only:context_type
  use tblite_cutoff,only:get_lattice_points
  use tblite_integral_type,only:integral_type,new_integral
  use tblite_output_format,only:format_string
  use tblite_scf,only:potential_type,new_potential
  use tblite_scf_potential,only:add_pot_to_h1
  use tblite_scf_iterator,only:next_density,get_electronic_energy,reduce
  use tblite_scf_solver,only:solver_type
  use tblite_wavefunction,only:wavefunction_type,get_alpha_beta_occupation
  use tblite_xtb_h0,only:get_selfenergy,get_hamiltonian,get_occupation
  use multicharge,only:get_charges
  use multicharge_model,only:eeq_model,new_eeq_model
  use tblite_disp,only:d4_dispersion
  use tblitex_gfn0_calculator,only:gfn0_calculator
  use tblitex_gfn0_d4,only:get_dispersion_gradient_dEdq
  use tblitex_gfn0_h0,only:get_hamiltonian_gradient_gfn0
  use tblitex_gfn0_eeq,only:solvated_eeq
  use tblite_results,only:results_type
  implicit none
  private

  public :: gfn0_singlepoint

  character(len=*),parameter :: real_format = "(es20.13)"

contains

  subroutine gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient,sigma,verbosity,error, &
        & ddbug,results,dipole,dipgrad,charges)
    !***********************************************************************
    !* Non-SCF GFN0-xTB single point: EEQ charges, one diagonalisation and the
    !* classical corrections (repulsion, D4, SRB). The gradient is evaluated
    !* only if both gradient and sigma are present, and dipgrad requires it.
    !* dipole, dipgrad and charges use the GFN0 EEQ charges; on exit wfn%qat
    !* holds the D4 charge set instead when dispersion is active.
    !***********************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    !> Wavefunction container (must be pre-allocated via new_wavefunction)
    type(wavefunction_type),intent(inout) :: wfn
    !> Total energy (Hartree)
    real(wp),intent(out) :: energy
    real(wp),contiguous,intent(out),optional :: gradient(:,:)
    real(wp),contiguous,intent(out),optional :: sigma(:,:)
    integer,intent(in),optional :: verbosity
    type(error_type),allocatable,intent(out) :: error
    type(results_type),intent(inout),optional :: results
    real(wp),intent(out),optional :: dipole(:)
    !> Atomic polar tensor, dipgrad(mu,xyz,atom)
    real(wp),intent(out),optional :: dipgrad(:,:,:)
    real(wp),intent(out),optional :: charges(:)

    logical :: grad
    integer :: prlevel
    integer :: iat,ish,izp,ii,ic
    real(wp),allocatable :: dmu_tmp(:,:)
    real(wp) :: nel,ts,cutoff
    real(wp) :: e_ies,e_eht,e_rep,e_disp,e_srb,e_polar,e_nonpolar

    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),lattr(:,:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),allocatable :: qat_eeq(:),dqdr(:,:,:)
    real(wp),allocatable :: qat_d4(:),dqdr_d4(:,:,:),dqdL_d4(:,:,:)
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: qloc(:),e_ies_at(:),dqdL_mc(:,:,:)
    real(wp),allocatable :: dEdq_d4(:)
    real(wp),allocatable :: erep(:),edisp(:),esrb(:)
    real(wp),allocatable :: eelec(:),eao(:)
    real(wp),allocatable :: dEdcn(:),dEdq_at(:)
    real(wp),allocatable :: wdensity(:,:,:)

    type(integral_type) :: ints
    type(potential_type) :: pot
    class(solver_type),allocatable :: solver
    type(adjacency_list) :: list
    type(container_cache),allocatable :: rcache,dcache

    logical,intent(in),optional :: ddbug
    logical :: debug

    debug = .false.; if (present(ddbug)) debug = ddbug

    energy = 0.0_wp
    e_ies = 0.0_wp; e_eht = 0.0_wp; e_rep = 0.0_wp; e_disp = 0.0_wp; e_srb = 0.0_wp
    e_polar = 0.0_wp; e_nonpolar = 0.0_wp

    if (present(verbosity)) then
      prlevel = verbosity
    else
      prlevel = ctx%verbosity
    end if

    grad = present(gradient).and.present(sigma)

    if (grad) then
      gradient(:,:) = 0.0_wp
      sigma(:,:) = 0.0_wp
    end if

    !>-- Reference occupations and electron count
    call get_occupation(mol,calc%bas,calc%h0,wfn%nocc,wfn%n0at,wfn%n0sh)
    nel = sum(wfn%n0at)-mol%charge
    if (mod(mol%uhf,2) == mod(nint(nel),2)) then
      wfn%nuhf = mol%uhf
    else
      wfn%nuhf = mod(nint(nel),2)
    end if
    call get_alpha_beta_occupation(wfn%nocc,wfn%nuhf,wfn%nel(1),wfn%nel(2))

    !>-- Coordination numbers (erf-type, k = 7.5) for EEQ and the H0 shifts
    allocate (cn(mol%nat),source=0.0_wp)
    allocate (dcndr(3,mol%nat,mol%nat),source=0.0_wp)
    allocate (dcndL(3,3,mol%nat),source=0.0_wp)
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)

    !>-- EEQ charge model: one-shot linear solve for qat, IES energy + gradient
    allocate (qat_eeq(mol%nat),source=0.0_wp)
    if (grad) then
      allocate (dqdr(3,mol%nat,mol%nat),source=0.0_wp)
    end if

    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    if (allocated(calc%solvation)) then
      if (any(mol%periodic)) then
        call fatal_error(error,"GFN0 implicit solvation is not available for periodic systems")
        return
      end if
      !>-- solvated EEQ: dense solve of the EEQ matrix plus the solvation kernel
      if (grad) then
        allocate (dqdL_mc(3,3,mol%nat),source=0.0_wp)
        call solvated_eeq(mc_eeq,mol,cn,dcndr,qat_eeq,e_ies,error, &
           & solv=calc%solvation,epolar=e_polar,enonpolar=e_nonpolar, &
           & gradient=gradient,sigma=sigma,dqdr=dqdr,dqdL=dqdL_mc)
      else
        call solvated_eeq(mc_eeq,mol,cn,dcndr,qat_eeq,e_ies,error, &
           & solv=calc%solvation,epolar=e_polar,enonpolar=e_nonpolar)
      end if
      if (allocated(error)) return
      energy = e_ies+e_polar+e_nonpolar
    else
      allocate (qloc(mol%nat),source=0.0_wp)  ! no local charge in GFN0 EEQ
      allocate (e_ies_at(mol%nat),source=0.0_wp)
      if (grad) then
        allocate (dqdL_mc(3,3,mol%nat),source=0.0_wp)
        call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL, &
           & energy=e_ies_at,gradient=gradient,sigma=sigma, &
           & qvec=qat_eeq,dqdr=dqdr,dqdL=dqdL_mc)
      else
        call mc_eeq%solve(mol,error,cn,qloc, &
           & energy=e_ies_at,qvec=qat_eeq)
      end if
      if (allocated(error)) return
      energy = energy+sum(e_ies_at)
      e_ies = energy
    end if
    wfn%qat(:,1) = qat_eeq
    !>-- hand the GFN0 EEQ charges to the caller before the D4 set overwrites them
    if (present(charges)) charges(:) = qat_eeq

    !>-- Shell self-energies with CN and charge (EEQ) shifts
    allocate (selfenergy(calc%bas%nsh),source=0.0_wp)
    allocate (dsedcn(calc%bas%nsh),source=0.0_wp)
    allocate (dsedq(calc%bas%nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat_eeq,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)

    !>-- Build AO integrals and one-electron Hamiltonian
    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)

    call new_integral(ints,calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy,ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    !>-- Single diagonalisation (non-SCF: pot = 0, copy H to coeff, diagonalise)
    call new_potential(pot,mol,calc%bas,wfn%nspin)
    call pot%reset
    call add_pot_to_h1(calc%bas,ints,pot,wfn%coeff)

    call ctx%new_solver(solver,ints%overlap,wfn%nel,wfn%kt)
    call next_density(wfn,solver,ints,ts,error)
    if (allocated(error)) then
      call ctx%set_error(error)
      call ctx%delete_solver(solver)
      return
    end if

    allocate (eao(calc%bas%nao),source=0.0_wp)
    allocate (eelec(mol%nat),source=0.0_wp)
    call get_electronic_energy(ints%hamiltonian,wfn%density,eao)
    call reduce(eelec,eao,calc%bas%ao2at)
    e_eht = sum(eelec)
    energy = energy+e_eht

    !>-- Mermin free energy: next_density returns ts = kT sum_s sum_p
    !>   [f ln f + (1-f) ln(1-f)] <= 0, and the analytic gradient below is
    !>   dF/dR, so the reported energy has to be F = E + ts as well
    energy = energy+ts

    allocate (erep(mol%nat),source=0.0_wp)
    if (allocated(calc%repulsion)) then
      allocate (rcache)
      call calc%repulsion%update(mol,rcache)
      call calc%repulsion%get_engrad(mol,rcache,erep,gradient,sigma)
      e_rep = sum(erep)
      energy = energy+e_rep
    end if

    !>-- D4 dispersion: it uses its own EEQ charge set (model%mchrg), distinct
    !>   from the GFN0 EEQ charges that drive the IES energy and the H0 shifts
    allocate (edisp(mol%nat),source=0.0_wp)
    if (allocated(calc%dispersion)) then
      allocate (dcache)
      call calc%dispersion%update(mol,dcache)

      allocate (qat_d4(mol%nat),source=0.0_wp)
      allocate (dqdL_d4(3,3,mol%nat),source=0.0_wp)
      if (grad) then
        allocate (dqdr_d4(3,mol%nat,mol%nat),source=0.0_wp)
      end if
      select type (disp => calc%dispersion)
      class is (d4_dispersion)
        if (grad) then
          call get_charges(disp%model%mchrg,mol,error,qat_d4,dqdr_d4,dqdL_d4)
        else
          call get_charges(disp%model%mchrg,mol,error,qat_d4)
        end if
        if (allocated(error)) return
      class default
        qat_d4(:) = qat_eeq
        if (grad.and.allocated(dqdr_d4)) dqdr_d4 = dqdr
      end select
      wfn%qat(:,1) = qat_d4

      call calc%dispersion%get_energy(mol,dcache,wfn,edisp)
      e_disp = sum(edisp)
      energy = energy+e_disp
      if (grad) then
        allocate (dEdq_d4(mol%nat),source=0.0_wp)
        select type (disp => calc%dispersion)
        class is (d4_dispersion)
          call get_dispersion_gradient_dEdq(disp,mol,dcache,wfn,gradient,sigma,dEdq_d4)
        class default
          call calc%dispersion%get_gradient(mol,dcache,wfn,gradient,sigma)
        end select
        !>-- D4 charge chain rule: dE_disp/dR|_via_q = sum_A dEdq(A) * dqdr(:,:,A)
        if (allocated(dqdr_d4)) then
          call gemv(dqdr_d4,dEdq_d4,gradient,beta=1.0_wp)
        end if
        if (allocated(dqdL_d4)) then
          do iat = 1,mol%nat
            sigma(:,:) = sigma(:,:)+dEdq_d4(iat)*dqdL_d4(:,:,iat)
          end do
        end if
      end if
    end if

    !>-- Short-range bond (SRB) correction
    allocate (esrb(mol%nat),source=0.0_wp)
    if (allocated(calc%srb)) then
      call calc%srb%get_engrad(mol,cn,dcndr,dcndL,esrb,gradient,sigma)
      e_srb = sum(esrb)
      energy = energy+e_srb
    end if

    if (prlevel >= 3) then
      call ctx%message(" Atom    CN           q(EEQ)")
      do iat = 1,mol%nat
        call ctx%message( &
           & "  "//trim(adjustl(mol%sym(mol%id(iat)))) &
           & //"  "//format_string(cn(iat),"(f10.4)") &
           & //"  "//format_string(qat_eeq(iat),real_format))
      end do
    end if

    if (prlevel >= 2) then
      call ctx%message(" GFN0-xTB energy contributions:")
      call ctx%message("   IES     = "//format_string(e_ies,real_format)//" Eh")
      if (allocated(calc%solvation)) then
        call ctx%message("   Gsolv   = "//format_string(e_polar+e_nonpolar,real_format) &
           & //" Eh ("//calc%solvation%model//", "//calc%solvation%solvent//")")
        call ctx%message("    Gpolar = "//format_string(e_polar,real_format)//" Eh")
        call ctx%message("    Gnp    = "//format_string(e_nonpolar,real_format)//" Eh")
      end if
      call ctx%message("   Edisp   = "//format_string(e_disp,real_format)//" Eh")
      call ctx%message("   Erep    = "//format_string(e_rep,real_format)//" Eh")
      call ctx%message("   Esrb    = "//format_string(e_srb,real_format)//" Eh")
      call ctx%message("   Eel     = "//format_string(e_eht,real_format)//" Eh")
      call ctx%message("   -TS     = "//format_string(ts,real_format)//" Eh")
      call ctx%message("   Etot    = "//format_string(energy,real_format)//" Eh")
    end if

    if (grad) then

      if (debug) then
        write (*,*) "DEBUG after IES:",gradient(:,1)
        do iat = 2,mol%nat
          write (*,*) "               ", (gradient(:,iat))
        end do
      end if

      !>-- energy-weighted density for the Pulay term of the Hamiltonian gradient
      allocate (wdensity(calc%bas%nao,calc%bas%nao,wfn%nspin),source=0.0_wp)
      call solver%get_wdensity(wfn%coeff,ints%overlap,wfn%emo,wfn%focc, &
         & wdensity,error)
      if (allocated(error)) then
        call ctx%set_error(error)
        call ctx%delete_solver(solver)
        return
      end if

      allocate (dEdcn(mol%nat),source=0.0_wp)
      allocate (dEdq_at(mol%nat),source=0.0_wp)
      call get_hamiltonian_gradient_gfn0(mol,lattr,list,calc%bas,calc%h0, &
         & selfenergy,dsedcn,dsedq,pot,wfn%density,wdensity,dEdcn,dEdq_at, &
         & gradient,sigma)

      if (debug) then
        write (*,*) "DEBUG after H0:",gradient(:,1)
        do iat = 2,mol%nat
          write (*,*) "               ", (gradient(:,iat))
        end do
        write (*,*) "DEBUG dEdcn:   ",dEdcn(1)
        do iat = 2,mol%nat
          write (*,*) "               ",dEdcn(iat)
        end do
        write (*,*) "DEBUG dEdq_at: ",dEdq_at(1)
        do iat = 2,mol%nat
          write (*,*) "                ",dEdq_at(iat)
        end do
      end if

      !>-- CN chain rule: dE_EHT/dR|_via_CN = sum_A dEdcn(A) * dcndr(:,:,A)
      call gemv(dcndr,dEdcn,gradient,beta=1.0_wp)
      do iat = 1,mol%nat
        sigma(:,:) = sigma(:,:)+dEdcn(iat)*dcndL(:,:,iat)
      end do

      if (debug) then
        write (*,*) "DEBUG after CN:",gradient(:,1)
        do iat = 2,mol%nat
          write (*,*) "               ", (gradient(:,iat))
        end do
      end if

      !>-- EEQ charge chain rule: dE_EHT/dR|_via_q = sum_A dEdq_at(A) * dqdr(:,:,A)
      call gemv(dqdr,dEdq_at,gradient,beta=1.0_wp)
      do iat = 1,mol%nat
        sigma(:,:) = sigma(:,:)+dEdq_at(iat)*dqdL_mc(:,:,iat)
      end do

      if (debug) then
        write (*,*) "DEBUG after dq:",gradient(:,1)
        do iat = 2,mol%nat
          write (*,*) "               ", (gradient(:,iat))
        end do
      end if

      if (prlevel >= 2) then
        call ctx%message("   gnorm   = " &
           & //format_string(norm2(reshape(gradient, [3*mol%nat])),real_format)//" Eh/a0")
      end if
    end if

    !>-- Dipole moment from EEQ point charges only, no atomic dipoles
    if (present(dipole)) then
      dipole(:) = 0.0_wp
      do iat = 1,mol%nat
        dipole(:) = dipole+mol%xyz(:,iat)*qat_eeq(iat)
      end do
    end if

    !>-- dipgrad(a,c,B) = delta_ac q_B + sum_A xyz(a,A) dqdr(c,B,A)
    if (present(dipgrad)) then
      if (.not.grad) then
        call fatal_error(error,"GFN0 dipole gradient requires a gradient evaluation")
        call ctx%delete_solver(solver)
        return
      end if
      allocate (dmu_tmp(3,mol%nat))
      do ic = 1,3
        dmu_tmp(:,:) = 0.0_wp
        call gemv(dqdr,mol%xyz(ic,:),dmu_tmp)
        do iat = 1,mol%nat
          dmu_tmp(ic,iat) = dmu_tmp(ic,iat)+qat_eeq(iat)
        end do
        dipgrad(ic,:,:) = dmu_tmp
      end do
    end if

    if (present(results)) then
      results%overlap = ints%overlap
      results%hamiltonian = ints%hamiltonian
    end if

    call ctx%delete_solver(solver)

  end subroutine gfn0_singlepoint

end module tblitex_gfn0_singlepoint
