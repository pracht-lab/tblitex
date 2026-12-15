! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Isotropic second-order (charge-charge) Coulomb kernel of a built tblite
!> calculator, in the resolution the parametrisation stores it. Both triangles are
!> filled and the on-site block is non-zero, unlike the AES channels.
module tblitex_excited_charge
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_container,only:container_cache
  use tblite_coulomb_cache,only:coulomb_cache
  use tblite_xtb_calculator,only:xtb_calculator
  implicit none
  private

  public :: has_charge_kernel,get_charge_kernel

contains

  pure function has_charge_kernel(calc) result(has)
    !***********************************************************************
    !* True if calc carries an isotropic second-order container.
    !***********************************************************************
    type(xtb_calculator),intent(in) :: calc
    logical :: has

    has = .false.
    if (.not.allocated(calc%coulomb)) return
    has = allocated(calc%coulomb%es2)

  end function has_charge_kernel

  subroutine get_charge_kernel(calc,mol,amat,nshell,offset,error, &
     & shell_resolved,ao2idx,idx2at)
    !***********************************************************************
    !* Isotropic second-order Coulomb kernel amat of a built calculator, of order
    !* sum(nshell). Index offset(iat)+ish belongs to atom iat (offset zero based);
    !* an atom-resolved container has nshell = 1 throughout. ao2idx/idx2at map AO
    !* and kernel index in the index space of amat. A container with reference
    !* shell charges adds an offsite cross term, so get_energy is not 0.5*q^T A q.
    !***********************************************************************
    type(xtb_calculator),intent(in) :: calc
    type(structure_type),intent(in) :: mol
    real(wp),allocatable,intent(out) :: amat(:,:)
    integer,allocatable,intent(out) :: nshell(:)
    integer,allocatable,intent(out) :: offset(:)
    type(error_type),allocatable,intent(out) :: error
    logical,intent(out),optional :: shell_resolved
    integer,allocatable,intent(out),optional :: ao2idx(:)
    integer,allocatable,intent(out),optional :: idx2at(:)

    integer :: ndim,iat
    logical :: resolved
    type(container_cache),target :: ccache
    type(coulomb_cache),pointer :: cptr

    !>-- molecular only; the Ewald branch of get_coulomb_matrix is not exercised
    if (any(mol%periodic)) then
      call fatal_error(error,"Charge kernel: periodic structures are not supported")
      return
    end if

    if (.not.allocated(calc%coulomb)) then
      call fatal_error(error,"Charge kernel: calculator has no coulomb container")
      return
    end if
    if (.not.allocated(calc%coulomb%es2)) then
      call fatal_error(error,"Charge kernel: calculator has no isotropic "// &
         & "second-order container")
      return
    end if
    if (.not.allocated(calc%coulomb%es2%nshell) &
       & .or..not.allocated(calc%coulomb%es2%offset)) then
      call fatal_error(error,"Charge kernel: second-order container carries no "// &
         & "shell bookkeeping")
      return
    end if

    !>-- update via the collection; coulomb_cache%update alone only prepares Ewald data
    call calc%coulomb%update(mol,ccache)

    nullify (cptr)
    if (allocated(ccache%raw)) then
      select type (raw => ccache%raw)
      type is (coulomb_cache)
        cptr => raw
      end select
    end if
    if (.not.associated(cptr)) then
      call fatal_error(error,"Charge kernel: coulomb cache not initialised")
      return
    end if

    !>-- the AO map below silently addresses wrong rows of amat unless the
    !>   container's shell numbering is the basis' own
    resolved = calc%coulomb%es2%shell_resolved
    if (resolved) then
      if (sum(calc%coulomb%es2%nshell) /= calc%bas%nsh &
         & .or.any(calc%coulomb%es2%nshell /= calc%bas%nsh_at) &
         & .or.any(calc%coulomb%es2%offset /= calc%bas%ish_at)) then
        call fatal_error(error,"Charge kernel: the second-order container and "// &
           & "the basis disagree on the shell numbering")
        return
      end if
    end if

    nshell = calc%coulomb%es2%nshell
    offset = calc%coulomb%es2%offset
    if (present(shell_resolved)) shell_resolved = resolved
    ndim = sum(nshell)

    if (resolved) then
      if (present(ao2idx)) ao2idx = calc%bas%ao2sh
      if (present(idx2at)) idx2at = calc%bas%sh2at
    else
      if (present(ao2idx)) ao2idx = calc%bas%ao2at
      if (present(idx2at)) idx2at = [(iat,iat=1,mol%nat)]
    end if

    !>-- evaluate into caller-owned storage; the cached cache%amat dies with ccache
    allocate (amat(ndim,ndim))
    call calc%coulomb%es2%get_coulomb_matrix(mol,cptr,amat)

  end subroutine get_charge_kernel

end module tblitex_excited_charge
