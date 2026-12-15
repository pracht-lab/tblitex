! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Implicit solvation (ALPB/GBSA with GFN2 parameters) for the GFN0 EEQ charges:
!> the generalized-Born kernel M(R) incl. the hydrogen-bond diagonal, which is
!> added to the EEQ matrix, plus the non-polar SASA term and the free energy shift.
module tblitex_gfn0_solvation
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_container_cache,only:container_cache
  use tblite_response_type,only:kernel_type,response_type
  use tblite_solvation,only:solvation_type,solvation_input,alpb_input,cds_input, &
     & shift_input,born_kernel,solution_state,solvent_data,get_solvent_data, &
     & new_solvation,new_solvation_cds,new_solvation_shift
  use tblite_wavefunction_type,only:wavefunction_type
  implicit none
  private

  public :: gfn0_solvation,new_gfn0_solvation,gfn0_solvation_cache
  public :: solvation_update,solvation_add_kernel,solvation_energy
  public :: solvation_gradient,solvation_kernel_deriv,solvation_hessian
  public :: solvation_bilinear_hessian

  type :: gfn0_solvation
    !> generalized-Born reaction field (P16 kernel for ALPB, Still kernel for GBSA)
    class(solvation_type),allocatable :: born
    !> SASA surface tension and hydrogen-bond correction
    class(solvation_type),allocatable :: cds
    !> constant free energy shift
    class(solvation_type),allocatable :: shift
    character(len=:),allocatable :: model
    character(len=:),allocatable :: solvent
  end type gfn0_solvation

  type :: gfn0_solvation_cache
    type(container_cache) :: born,cds,shift
  end type gfn0_solvation_cache

contains

  subroutine new_gfn0_solvation(solv,mol,solvent,alpb,error)
    !***********************************
    !* ALPB (alpb=.true.) or GBSA model for a named solvent, built from the
    !* GFN2-xTB parameter sets, GFN0 having none of its own.
    !***********************************
    type(gfn0_solvation),intent(out) :: solv
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: solvent
    logical,intent(in) :: alpb
    type(error_type),allocatable,intent(out) :: error

    type(solvent_data) :: sdata
    type(solvation_input) :: input
    character(len=*),parameter :: method = "gfn2"

    if (any(mol%periodic)) then
      call fatal_error(error,"GFN0 implicit solvation is only available for molecular systems")
      return
    end if
    sdata = get_solvent_data(solvent)
    if (sdata%eps <= 0.0_wp) then
      call fatal_error(error,"Unknown solvent '"//solvent//"' for ALPB/GBSA")
      return
    end if
    input%alpb = alpb_input(sdata%eps,solvent=sdata%solvent, &
       & kernel=merge(born_kernel%p16,born_kernel%still,alpb),alpb=alpb)
    input%cds = cds_input(alpb=alpb,solvent=sdata%solvent)
    input%shift = shift_input(alpb=alpb,solvent=sdata%solvent,state=solution_state%gsolv)

    call new_solvation(solv%born,mol,input,error,method)
    if (allocated(error)) return
    call new_solvation_cds(solv%cds,mol,input,error,method)
    if (allocated(error)) return
    call new_solvation_shift(solv%shift,input,error,method)
    if (allocated(error)) return
    solv%model = merge("alpb","gbsa",alpb)
    solv%solvent = sdata%solvent
  end subroutine new_gfn0_solvation

  subroutine solvation_update(solv,mol,cache)
    !***********************************
    !* Born radii, Born matrix and surface areas at the geometry mol.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache

    call solv%born%update(mol,cache%born)
    call solv%cds%update(mol,cache%cds)
    call solv%shift%update(mol,cache%shift)
  end subroutine solvation_update

  subroutine solvation_add_kernel(solv,mol,cache,amat,error)
    !***********************************
    !* amat(1:nat,1:nat) += M, the charge kernel of the solvation energy.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(inout) :: amat(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(kernel_type) :: kernel
    type(wavefunction_type) :: wfn

    call charge_state(mol%nat,wfn)
    allocate (kernel%kat(mol%nat,mol%nat),source=0.0_wp)
    call solv%born%get_response_kernel(mol,cache%born,wfn,kernel,error)
    if (allocated(error)) return
    call solv%cds%get_response_kernel(mol,cache%cds,wfn,kernel,error)
    if (allocated(error)) return
    amat(:mol%nat,:mol%nat) = amat(:mol%nat,:mol%nat)+kernel%kat
  end subroutine solvation_add_kernel

  subroutine solvation_energy(solv,mol,cache,qat,epolar,enonpolar)
    !***********************************
    !* epolar = 1/2 q^T M q (Born + H-bond), enonpolar = SASA term + shift.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(in) :: qat(:)
    real(wp),intent(out) :: epolar,enonpolar

    real(wp),allocatable :: ep(:),enp(:)
    type(wavefunction_type) :: wfn

    call charge_state(mol%nat,wfn,qat)
    allocate (ep(mol%nat),enp(mol%nat),source=0.0_wp)
    call solv%born%get_energy(mol,cache%born,wfn,ep)
    call solv%cds%get_energy(mol,cache%cds,wfn,ep)
    call solv%cds%get_engrad(mol,cache%cds,enp)
    call solv%shift%get_engrad(mol,cache%shift,enp)
    epolar = sum(ep)
    enonpolar = sum(enp)
  end subroutine solvation_energy

  subroutine solvation_gradient(solv,mol,cache,qat,gradient)
    !***********************************
    !* Gradient of the solvation free energy at fixed charges qat.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(in) :: qat(:)
    real(wp),contiguous,intent(inout) :: gradient(:,:)

    real(wp) :: sigma(3,3)
    real(wp),allocatable :: enp(:)
    type(wavefunction_type) :: wfn

    call charge_state(mol%nat,wfn,qat)
    allocate (enp(mol%nat),source=0.0_wp)
    sigma(:,:) = 0.0_wp
    call solv%born%get_gradient(mol,cache%born,wfn,gradient,sigma)
    call solv%cds%get_gradient(mol,cache%cds,wfn,gradient,sigma)
    call solv%cds%get_engrad(mol,cache%cds,enp,gradient,sigma)
  end subroutine solvation_gradient

  subroutine solvation_kernel_deriv(solv,mol,cache,xat,uf,error)
    !***********************************
    !* uf(:,a) += (dM/dR_a) x, a = 3*(iat-1)+ic, at fixed x.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(in) :: xat(:)
    real(wp),intent(inout) :: uf(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: nat,ndof,ia
    type(response_type) :: resp
    type(wavefunction_type) :: wfn,dwfn

    nat = mol%nat; ndof = 3*nat
    call charge_state(nat,wfn)
    call charge_state(nat,dwfn,xat)
    resp%coord = [(ia,ia=1,ndof)]
    allocate (resp%qat(nat,ndof),resp%vat(nat,ndof),resp%hessian(3,nat,ndof),source=0.0_wp)
    call solv%born%get_response_derivative(mol,cache%born,wfn,resp,error,dwfn)
    if (allocated(error)) return
    call solv%cds%get_response_derivative(mol,cache%cds,wfn,resp,error,dwfn)
    if (allocated(error)) return
    uf(:,:) = uf+resp%vat
  end subroutine solvation_kernel_deriv

  subroutine solvation_hessian(solv,mol,cache,qat,hess,error)
    !***********************************
    !* Hessian of the solvation free energy at fixed charges qat.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(in) :: qat(:)
    real(wp),contiguous,intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(wavefunction_type) :: wfn

    call charge_state(mol%nat,wfn,qat)
    call solv%born%get_hessian(mol,cache%born,wfn,hess,error)
    if (allocated(error)) return
    call solv%cds%get_hessian(mol,cache%cds,wfn,hess,error)
    if (allocated(error)) return
    call solv%shift%get_hessian(mol,cache%shift,wfn,hess,error)
  end subroutine solvation_hessian

  subroutine solvation_bilinear_hessian(solv,mol,cache,xat,yat,coef,hess,error)
    !***********************************
    !* hess += coef x^T (d2M/dR dR) y by polarization of the fixed-charge
    !* Hessian H(v) of 1/2 v^T M v: x^T d2M y = [H(x+y) - H(x-y)]/2. The SASA
    !* term carries no charge and drops out of the difference.
    !***********************************
    type(gfn0_solvation),intent(in) :: solv
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation_cache),intent(inout) :: cache
    real(wp),intent(in) :: xat(:),yat(:)
    real(wp),intent(in) :: coef
    real(wp),contiguous,intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error

    real(wp),allocatable :: hp(:,:),hm(:,:)
    type(wavefunction_type) :: wfn

    allocate (hp(3*mol%nat,3*mol%nat),hm(3*mol%nat,3*mol%nat),source=0.0_wp)
    call charge_state(mol%nat,wfn,xat+yat)
    call solv%born%get_hessian(mol,cache%born,wfn,hp,error)
    if (allocated(error)) return
    call solv%cds%get_hessian(mol,cache%cds,wfn,hp,error)
    if (allocated(error)) return
    wfn%qat(:,1) = xat-yat
    call solv%born%get_hessian(mol,cache%born,wfn,hm,error)
    if (allocated(error)) return
    call solv%cds%get_hessian(mol,cache%cds,wfn,hm,error)
    if (allocated(error)) return
    hess(:,:) = hess+(0.5_wp*coef)*(hp-hm)
  end subroutine solvation_bilinear_hessian

  subroutine charge_state(nat,wfn,qat)
    !***********************************
    !* Minimal state for the solvation containers, which read only wfn%qat.
    !***********************************
    integer,intent(in) :: nat
    type(wavefunction_type),intent(out) :: wfn
    real(wp),intent(in),optional :: qat(:)

    allocate (wfn%qat(nat,1),source=0.0_wp)
    if (present(qat)) wfn%qat(:,1) = qat
  end subroutine charge_state

end module tblitex_gfn0_solvation
