! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> AES (anisotropic electrostatics) atom-pair channels copied off a tblite coulomb
!> cache, with kernel, interatomic direction and CN damping already contracted in.
module tblitex_excited_aes
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_container,only:container_cache
  use tblite_coulomb_cache,only:coulomb_cache
  use tblite_xtb_calculator,only:xtb_calculator
  implicit none
  private

  public :: has_aes_channels,get_aes_channels

contains

  pure function has_aes_channels(calc) result(has)
    !***********************************************************************
    !* True if calc carries an anisotropic second-order container (GFN2, not GFN1).
    !***********************************************************************
    type(xtb_calculator),intent(in) :: calc
    logical :: has

    has = .false.
    if (.not.allocated(calc%coulomb)) return
    has = allocated(calc%coulomb%aes2)

  end function has_aes_channels

  subroutine get_aes_channels(calc,mol,amat_sd,amat_dd,amat_sq,error)
    !***********************************************************************
    !* AES atom-pair channels of a built calculator; geometry and parameters only.
    !* amat_sd(3,nat,nat), amat_dd(3,nat,3,nat), amat_sq(6,nat,nat) packed with
    !* the factor two on its off-diagonals. amat_sd(:,B,A): B dipole atom, A charge
    !* atom; both orderings filled, so an energy needs one half. No on-site block.
    !***********************************************************************
    type(xtb_calculator),intent(in) :: calc
    type(structure_type),intent(in) :: mol
    real(wp),allocatable,intent(out) :: amat_sd(:,:,:)
    real(wp),allocatable,intent(out) :: amat_dd(:,:,:,:)
    real(wp),allocatable,intent(out) :: amat_sq(:,:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: nat
    type(container_cache),target :: ccache
    type(coulomb_cache),pointer :: cptr

    nat = mol%nat

    !>-- molecular only; the Ewald branch of get_multipole_matrix is not exercised
    if (any(mol%periodic)) then
      call fatal_error(error,"AES channels: periodic structures are not supported")
      return
    end if

    if (.not.allocated(calc%coulomb)) then
      call fatal_error(error,"AES channels: calculator has no coulomb container")
      return
    end if
    if (.not.allocated(calc%coulomb%aes2)) then
      call fatal_error(error,"AES channels: calculator has no anisotropic "// &
         & "second-order container")
      return
    end if

    !>-- update via the collection; only it fills the CN and damping radii read here
    call calc%coulomb%update(mol,ccache)

    nullify (cptr)
    if (allocated(ccache%raw)) then
      select type (raw => ccache%raw)
      type is (coulomb_cache)
        cptr => raw
      end select
    end if
    if (.not.associated(cptr)) then
      call fatal_error(error,"AES channels: coulomb cache not initialised")
      return
    end if
    if (.not.allocated(cptr%cn)) then
      call fatal_error(error,"AES channels: coordination number missing from "// &
         & "the coulomb cache")
      return
    end if

    !>-- copy into caller-owned storage; the cached channels die with ccache
    if (.not.allocated(cptr%amat_sd).or..not.allocated(cptr%amat_dd) &
       & .or..not.allocated(cptr%amat_sq)) then
      call fatal_error(error,"AES channels: interaction tensors missing from "// &
         & "the coulomb cache")
      return
    end if
    amat_sd = cptr%amat_sd
    amat_dd = cptr%amat_dd
    amat_sq = cptr%amat_sq

  end subroutine get_aes_channels

end module tblitex_excited_aes
