! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> From-scratch SECOND-derivative overlap kernel (d2S/dR2), absent from tblite:
!> the (3,3) Cartesian tensor per AO pair. See hessian-d2s-overlap-derivation.md.
module tblitex_hessian_overlap
  use mctc_env,only:wp
  use mctc_io_constants,only:pi
  use tblite_basis_type,only:cgto_type
  use tblite_integral_trafo,only:transform0,transform1,transform2
  implicit none
  private

  public :: overlap_hess_cgto

  integer,parameter :: maxl = 6
  integer,parameter :: maxl2 = 2*maxl
  !> Shell sizes and offset map verbatim from tblite, the layout transform2 expects
  integer,parameter :: mlao(0:maxl) = [1,3,6,10,15,21,28]
  integer,parameter :: msao(0:maxl) = [1,3,5,7,9,11,13]
  integer,parameter :: lmap(0:maxl) = [0,1,4,10,20,35,56]
  real(wp),parameter :: sqrtpi = sqrt(pi)
  real(wp),parameter :: sqrtpi3 = sqrtpi**3

  !> Cartesian angular-momentum powers (x;y;z), tblite ordering (overlap.f90)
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

  pure subroutine overlap_hess_cgto(cgtoj,cgtoi,r2,vec,intcut, &
     & d2overlap,overlap,doverlap)
    !***********************************************************************
    !* d2overlap(a,b,mlj,mli) = d2 S_block / d vec_a d vec_b, vec = Ri - Rj
    !***********************************************************************
    class(cgto_type),intent(in) :: cgtoj,cgtoi
    real(wp),intent(in) :: r2,vec(3),intcut
    real(wp),intent(out) :: d2overlap(3,3,msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out),optional :: overlap(msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out),optional :: doverlap(3,msao(cgtoj%ang),msao(cgtoi%ang))

    integer :: ip,jp,mli,mlj,l
    real(wp) :: eab,oab,est,s1d(0:maxl2+2),rpi(3),rpj(3),cc,pre
    real(wp) :: val,grad(3),hess(3,3)
    real(wp) :: s3d(mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: ds3d(3,mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: d2s3d(3,3,mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: coeffi(cgtoi%nprim),coeffj(cgtoj%nprim)
    logical :: lval,lgrad

    lval = present(overlap)
    lgrad = present(doverlap)
    s3d(:,:) = 0.0_wp
    ds3d(:,:,:) = 0.0_wp
    d2s3d(:,:,:,:) = 0.0_wp

    !>-- fixed basis: the contraction coefficients already carry the norm
    coeffj(:) = cgtoj%coeff(:cgtoj%nprim)
    coeffi(:) = cgtoi%coeff(:cgtoi%nprim)

    do ip = 1,cgtoi%nprim
      do jp = 1,cgtoj%nprim
        eab = cgtoi%alpha(ip)+cgtoj%alpha(jp)
        oab = 1.0_wp/eab
        est = cgtoi%alpha(ip)*cgtoj%alpha(jp)*r2*oab
        if (est > intcut) cycle
        pre = exp(-est)*sqrtpi3*sqrt(oab)**3
        rpi = -vec*cgtoj%alpha(jp)*oab
        rpj = +vec*cgtoi%alpha(ip)*oab
        do l = 0,cgtoi%ang+cgtoj%ang+2
          s1d(l) = overlap_1d(l,eab)
        end do
        cc = coeffi(ip)*coeffj(jp)*pre
        do mli = 1,mlao(cgtoi%ang)
          do mlj = 1,mlao(cgtoj%ang)
            call overlap_hess_3d(rpj,rpi,cgtoi%alpha(ip), &
               & lx(:,mlj+lmap(cgtoj%ang)),lx(:,mli+lmap(cgtoi%ang)), &
               & s1d,val,grad,hess)
            s3d(mlj,mli) = s3d(mlj,mli)+cc*val
            ds3d(:,mlj,mli) = ds3d(:,mlj,mli)+cc*grad
            d2s3d(:,:,mlj,mli) = d2s3d(:,:,mlj,mli)+cc*hess
          end do
        end do
      end do
    end do

    call transform2(cgtoj%ang,cgtoi%ang,d2s3d,d2overlap,.true.,.true.)
    if (lval) call transform0(cgtoj%ang,cgtoi%ang,s3d,overlap,.true.,.true.)
    if (lgrad) call transform1(cgtoj%ang,cgtoi%ang,ds3d,doverlap,.true.,.true.)

  end subroutine overlap_hess_cgto

  pure subroutine overlap_hess_3d(rpj,rpi,ai,lj,li,s1d,s3d,ds3d,d2s3d)
    !***********************************************************************
    !* Primitive 3D overlap value, gradient and Hessian, products of 1D factors
    !***********************************************************************
    real(wp),intent(in) :: rpi(3),rpj(3),ai,s1d(0:)
    integer,intent(in) :: li(3),lj(3)
    real(wp),intent(out) :: s3d,ds3d(3),d2s3d(3,3)
    integer :: k
    real(wp) :: v1d(3),g1d(3),h1d(3)

    do k = 1,3
      call overlap_oned_factors(rpi(k),rpj(k),ai,li(k),lj(k),s1d, &
         & v1d(k),g1d(k),h1d(k))
    end do

    s3d = v1d(1)*v1d(2)*v1d(3)
    ds3d(1) = g1d(1)*v1d(2)*v1d(3)
    ds3d(2) = v1d(1)*g1d(2)*v1d(3)
    ds3d(3) = v1d(1)*v1d(2)*g1d(3)

    d2s3d(1,1) = h1d(1)*v1d(2)*v1d(3)
    d2s3d(2,2) = v1d(1)*h1d(2)*v1d(3)
    d2s3d(3,3) = v1d(1)*v1d(2)*h1d(3)
    d2s3d(1,2) = g1d(1)*g1d(2)*v1d(3); d2s3d(2,1) = d2s3d(1,2)
    d2s3d(1,3) = g1d(1)*v1d(2)*g1d(3); d2s3d(3,1) = d2s3d(1,3)
    d2s3d(2,3) = v1d(1)*g1d(2)*g1d(3); d2s3d(3,2) = d2s3d(2,3)
  end subroutine overlap_hess_3d

  pure subroutine overlap_oned_factors(rpi,rpj,ai,li,lj,s1d,v1d,g1d,h1d)
    !***********************************************************************
    !* 1D value/first/second (d/d center-i) factors for one Cartesian direction
    !***********************************************************************
    real(wp),intent(in) :: rpi,rpj,ai,s1d(0:)
    integer,intent(in) :: li,lj
    real(wp),intent(out) :: v1d,g1d,h1d
    real(wp) :: pv(0:maxl+2),pg(0:maxl+2),ph(0:maxl+2),pjp(0:maxl)

    pv(:) = 0.0_wp; pg(:) = 0.0_wp; ph(:) = 0.0_wp; pjp(:) = 0.0_wp

    call accum_binomial(lj,rpj,1.0_wp,pjp)
    call accum_binomial(li,rpi,1.0_wp,pv)
    !>-- d/dAi x^li = 2 ai x^(li+1) - li x^(li-1)
    call accum_binomial(li+1,rpi,2.0_wp*ai,pg)
    if (li > 0) call accum_binomial(li-1,rpi,-real(li,wp),pg)
    !>-- d2/dAi2 x^li = 4 ai^2 x^(li+2) - 2 ai (2li+1) x^li + li(li-1) x^(li-2)
    call accum_binomial(li+2,rpi,4.0_wp*ai*ai,ph)
    call accum_binomial(li,rpi,-2.0_wp*ai*real(2*li+1,wp),ph)
    if (li >= 2) call accum_binomial(li-2,rpi,real(li*(li-1),wp),ph)

    v1d = contract_conv(pv,li,pjp,lj,s1d)
    g1d = contract_conv(pg,li+1,pjp,lj,s1d)
    h1d = contract_conv(ph,li+2,pjp,lj,s1d)
  end subroutine overlap_oned_factors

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

  pure function contract_conv(pa,la,pb,lb,s1d) result(val)
    !***********************************************************************
    !* sum_{a,b} pa(a) pb(b) s1d(a+b): convolution fused with moment sum
    !***********************************************************************
    real(wp),intent(in) :: pa(0:),pb(0:),s1d(0:)
    integer,intent(in) :: la,lb
    real(wp) :: val
    integer :: a,b
    val = 0.0_wp
    do a = 0,la
      do b = 0,lb
        val = val+pa(a)*pb(b)*s1d(a+b)
      end do
    end do
  end function contract_conv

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

end module tblitex_hessian_overlap
