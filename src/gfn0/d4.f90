! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0-specific D4 helpers: an EEQ-based constructor and a gradient routine
!> that also returns dEdq for the non-SCF charge chain rule.
module tblitex_gfn0_d4
  use mctc_env,only:wp,error_type
  use mctc_io,only:structure_type
  use mctc_ncoord,only:new_ncoord,cn_count
  use dftd4,only:new_d4_model,d4_model,rational_damping_param,realspace_cutoff
  use dftd4_model,only:d4_qmod
  use tblite_blas,only:gemv
  use tblite_container_cache,only:container_cache
  use tblite_cutoff,only:get_lattice_points
  use tblite_disp_cache,only:dispersion_cache
  use tblite_disp_d4,only:d4_dispersion
  use tblite_wavefunction_type,only:wavefunction_type
  implicit none
  private

  public :: new_d4_dispersion_eeq
  public :: get_dispersion_gradient_dEdq

contains

  subroutine new_d4_dispersion_eeq(self,mol,s6,s8,a1,a2,s9,error)
    !**********************************************************
    !* D4 with EEQ charges; tblite's new_d4_dispersion hardcodes qmod%gfn2.
    !**********************************************************
    type(d4_dispersion),intent(out) :: self
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: s6,s8,a1,a2,s9
    type(error_type),allocatable,intent(out) :: error

    type(d4_model),allocatable :: tmp

    self%label = "self-consistent DFT-D4 dispersion"

    allocate(tmp)
    call new_d4_model(error,tmp,mol,qmod=d4_qmod%eeq)
    if (allocated(error)) return
    call move_alloc(tmp,self%model)

    self%param = rational_damping_param(s6=s6,s8=s8,s9=s9,a1=a1,a2=a2)
    self%cutoff = realspace_cutoff(disp3=25.0_wp,disp2=50.0_wp)

    call new_ncoord(self%ncoord,mol,cn_count%dftd4,error, &
       & cutoff=self%cutoff%cn,rcov=self%model%rcov,en=self%model%en)

  end subroutine new_d4_dispersion_eeq

  subroutine get_dispersion_gradient_dEdq(disp,mol,cache,wfn,gradient,sigma,dEdq_out)
    !***********************************************************
    !* D4 gradient plus dEdq for the GFN0 charge chain rule.
    !***********************************************************
    class(d4_dispersion),intent(in) :: disp
    type(structure_type),intent(in) :: mol
    type(container_cache),intent(inout) :: cache
    type(wavefunction_type),intent(in) :: wfn
    real(wp),contiguous,intent(inout) :: gradient(:,:)
    real(wp),contiguous,intent(inout) :: sigma(:,:)
    real(wp),contiguous,intent(out) :: dEdq_out(:)

    integer :: mref
    real(wp),allocatable :: gwvec(:,:,:),gwdcn(:,:,:),gwdq(:,:,:)
    real(wp),allocatable :: c6(:,:),dc6dcn(:,:),dc6dq(:,:)
    real(wp),allocatable :: dEdcn(:),dEdq(:),energies(:)
    real(wp),allocatable :: lattr(:,:)
    type(dispersion_cache),pointer :: ptr

    call view_cache(cache,ptr)

    mref = maxval(disp%model%ref)
    allocate(gwvec(mref,mol%nat,disp%model%ncoup), &
       & gwdcn(mref,mol%nat,disp%model%ncoup), &
       & gwdq(mref,mol%nat,disp%model%ncoup))
    call disp%model%weight_references(mol,ptr%cn,wfn%qat(:,1),gwvec,gwdcn,gwdq)

    allocate(c6(mol%nat,mol%nat),dc6dcn(mol%nat,mol%nat),dc6dq(mol%nat,mol%nat))
    call disp%model%get_atomic_c6(mol,gwvec,gwdcn,gwdq,c6,dc6dcn,dc6dq)

    allocate(energies(mol%nat),dEdcn(mol%nat),dEdq(mol%nat))
    energies(:) = 0.0_wp
    dEdcn(:) = 0.0_wp
    dEdq(:) = 0.0_wp

    call get_lattice_points(mol%periodic,mol%lattice,disp%cutoff%disp2,lattr)
    call disp%param%get_dispersion2(mol,lattr,disp%cutoff%disp2,disp%cutoff%width2, &
       & disp%model%r4r2,c6,dc6dcn,dc6dq,energies,dEdcn,dEdq,gradient,sigma)

    call gemv(ptr%dcndr,dEdcn,gradient,beta=1.0_wp)
    call gemv(ptr%dcndL,dEdcn,sigma,beta=1.0_wp)

    dEdq_out(:) = dEdq(:)

  end subroutine get_dispersion_gradient_dEdq

  subroutine view_cache(cache,ptr)
    !**************************************************
    !* Downcast container_cache to dispersion_cache.
    !**************************************************
    type(container_cache),target,intent(inout) :: cache
    type(dispersion_cache),pointer,intent(out) :: ptr
    nullify(ptr)
    select type (target => cache%raw)
    type is (dispersion_cache)
      ptr => target
    end select
  end subroutine view_cache

end module tblitex_gfn0_d4
