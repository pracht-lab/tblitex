! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Angular-momentum tables and 1D Gaussian-moment helpers shared by the
!> excited-state multipole integrals.
module tblitex_excited_multipole_tables
  use mctc_env,only:wp
  use mctc_io_constants,only:pi
  implicit none
  private

  public :: maxl,maxl2,mlao,msao,lmap,lx
  public :: overlap_1d,accum_binomial,contract_conv_mom

  integer,parameter :: maxl = 6
  integer,parameter :: maxl2 = 2*maxl
  !> Shell sizes and offset map verbatim from tblite, the layout transform0/1/2 expect
  integer,parameter :: mlao(0:maxl) = [1,3,6,10,15,21,28]
  integer,parameter :: msao(0:maxl) = [1,3,5,7,9,11,13]
  integer,parameter :: lmap(0:maxl) = [0,1,4,10,20,35,56]
  real(wp),parameter :: sqrtpi = sqrt(pi)
  real(wp),parameter :: sqrtpi3 = sqrtpi**3

  !> Cartesian angular-momentum powers (x;y;z), tblite ordering (multipole.f90)
  integer, parameter :: lx(3, 84) = reshape([&
      & 0, &
      & 1,0,0, &
      & 2,1,1,0,0,0, &
      & 3,2,2,1,1,1,0,0,0,0, &
      & 4,3,3,2,2,2,1,1,1,1,0,0,0,0,0, &
      & 5,4,4,3,3,3,2,2,2,2,1,1,1,1,1,0,0,0,0,0,0, &
      & 6,5,5,4,4,4,3,3,3,3,2,2,2,2,2,1,1,1,1,1,1,0,0,0,0,0,0,0, &
      & 0, &
      & 0,1,0, &
      & 0,1,0,2,1,0, &
      & 0,1,0,2,1,0,3,2,1,0, &
      & 0,1,0,2,1,0,3,2,1,0,4,3,2,1,0, &
      & 0,1,0,2,1,0,3,2,1,0,4,3,2,1,0,5,4,3,2,1,0, &
      & 0,1,0,2,1,0,3,2,1,0,4,3,2,1,0,5,4,3,2,1,0,6,5,4,3,2,1,0, &
      & 0, &
      & 0,0,1, &
      & 0,0,1,0,1,2, &
      & 0,0,1,0,1,2,0,1,2,3, &
      & 0,0,1,0,1,2,0,1,2,3,0,1,2,3,4, &
      & 0,0,1,0,1,2,0,1,2,3,0,1,2,3,4,0,1,2,3,4,5, &
      & 0,0,1,0,1,2,0,1,2,3,0,1,2,3,4,0,1,2,3,4,5,0,1,2,3,4,5,6], &
      & shape(lx), order=[2, 1])

contains

  pure subroutine accum_binomial(l,ae,scale,poly)
    !***********************************************************************
    !* poly(0:l) += scale * coefficients of (x + ae)^l (binomial expansion)
    !***********************************************************************
    integer,intent(in) :: l
    real(wp),intent(in) :: ae,scale
    real(wp),intent(inout) :: poly(0:)
    integer :: m
    if (l < 0) return
    do m = 0,l
      poly(m) = poly(m)+scale*binomial(l,m)*ae**(l-m)
    end do
  end subroutine accum_binomial

  pure function contract_conv_mom(pa,la,pb,lb,s1d,rpc,m) result(val)
    !***********************************************************************
    !* sum_{a,b} pa(a) pb(b) <x^(a+b) (x + rpc)^(m-1)>, with <x^n> = s1d(n)
    !***********************************************************************
    real(wp),intent(in) :: pa(0:),pb(0:),s1d(0:),rpc
    integer,intent(in) :: la,lb,m
    real(wp) :: val,w
    integer :: a,b,n
    val = 0.0_wp
    do a = 0,la
      do b = 0,lb
        n = a+b
        select case (m)
        case (1)
          w = s1d(n)
        case (2)
          w = s1d(n+1)+rpc*s1d(n)
        case default
          w = s1d(n+2)+2.0_wp*rpc*s1d(n+1)+rpc*rpc*s1d(n)
        end select
        val = val+pa(a)*pb(b)*w
      end do
    end do
  end function contract_conv_mom

  elemental function overlap_1d(moment,alpha) result(s)
    !***********************************************************************
    !* 1D even-moment Gaussian overlap (2m-1)!! (1/2 alpha)^m; odd -> 0
    !***********************************************************************
    integer,intent(in) :: moment
    real(wp),intent(in) :: alpha
    real(wp) :: s
    integer :: m,k
    real(wp) :: df
    if (modulo(moment,2) /= 0) then
      s = 0.0_wp
      return
    end if
    m = moment/2
    df = 1.0_wp
    do k = 1,m
      df = df*real(2*k-1,wp)
    end do
    s = (0.5_wp/alpha)**m*df
  end function overlap_1d

  elemental function binomial(n,k) result(c)
    !***********************************************************************
    !* binomial coefficient C(n,k) (n small: <= maxl+2)
    !***********************************************************************
    integer,intent(in) :: n,k
    real(wp) :: c
    integer :: i
    if (k < 0 .or. k > n) then
      c = 0.0_wp
      return
    end if
    c = 1.0_wp
    do i = 1,min(k,n-k)
      c = c*real(n-i+1,wp)/real(i,wp)
    end do
  end function binomial

end module tblitex_excited_multipole_tables
