! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Runtime knobs for the nuclear Hessian drivers, read from the environment.
module tblitex_hessian_config
  implicit none
  private

  public :: hess_omp_columns
  public :: hessian_closed_detail
  public :: smear_force_t0

  !> Diagnostic only: occupation responses drop df/de and the Fermi-level shift.
  logical :: smear_force_t0 = .false.

  !> Diagnostic only: per-term gating of the closed-form kernels against the
  !> Route-B oracle. Production uses the drivers' single closed_form toggle.
  type :: hessian_closed_detail
    logical :: repulsion = .false.
    logical :: srb = .false.
    logical :: dispersion = .false.
    logical :: band = .false. !< electronic band term Tr[P d2H0] - Tr[W d2S]
    logical :: response = .false. !< GFN0 piece-1 band response dH0/dS
    logical :: ies = .false. !< GFN0 EEQ IES electrostatic energy
  end type hessian_closed_detail

contains

  function hess_omp_columns() result(omp)
    !***********************************************************************
    !* TBLITEX_HESS_THREADING switch: .true. (default) threads the 3N columns
    !* over serial BLAS, .false. runs them serially and lets BLAS thread.
    !***********************************************************************
    logical :: omp
    character(len=32) :: val
    integer :: stat,ln,i

    omp = .true.
    call get_environment_variable("TBLITEX_HESS_THREADING",val,ln,stat)
    if (stat /= 0 .or. ln == 0) return
    val = adjustl(val)
    do i = 1,len_trim(val)
      if (val(i:i) >= "A" .and. val(i:i) <= "Z") &
         & val(i:i) = achar(iachar(val(i:i))+32)
    end do
    select case (trim(val))
    case ("mkl","serial","off","0","no")
      omp = .false.
    end select
  end function hess_omp_columns

end module tblitex_hessian_config
