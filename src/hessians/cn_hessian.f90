! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Weighted CN second derivative, shared by all CN-dependent Hessian terms.
module tblitex_hessian_cn
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use mctc_ncoord_type,only:ncoord_type
  use mctc_ncoord_exp,only:exp_ncoord_type
  use mctc_ncoord_erf,only:erf_ncoord_type
  use mctc_ncoord_dexp,only:dexp_ncoord_type
  use tblite_cutoff,only:get_lattice_points
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  implicit none
  private

  public :: cn_weighted_hessian

  real(wp),parameter :: sqrtpi = 1.7724538509055160_wp

contains

  subroutine cn_weighted_hessian(mol,ncoord,w,hess,error)
    !***********************************************************************
    !* Add sum_K w_K d^2 CN_K/dR dR to hess (accumulated; caller zeroes once),
    !* w e.g. dE/dCN. Onsite and self-image blocks are R-independent: jat < iat.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    class(ncoord_type),intent(in) :: ncoord
    real(wp),intent(in) :: w(:)
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: iat,jat,izp,jzp,itr
    real(wp) :: r1,r2,rij(3),ehat(3),cutoff2,den,df,weight,fp,fpp
    real(wp) :: block(3,3)
    real(wp),allocatable :: trans(:,:)

    !>-- the erf class covers the erf_dftd4/erf_en subtypes, same radial form
    select type (ncoord)
    class is (erf_ncoord_type)
    type is (exp_ncoord_type)
    type is (dexp_ncoord_type)
    class default
      call fatal_error(error,"cn_weighted_hessian: only erf-family, exp and &
         &dexp counting functions supported")
      return
    end select

    call get_lattice_points(mol%periodic,mol%lattice,ncoord%cutoff,trans)
    cutoff2 = ncoord%cutoff**2
    df = ncoord%directed_factor

    do iat = 1,mol%nat
      izp = mol%id(iat)
      do jat = 1,iat-1
        jzp = mol%id(jat)
        den = ncoord%get_en_factor(izp,jzp)
        weight = den*(w(iat)+df*w(jat))
        do itr = 1,size(trans,2)
          rij = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(rij**2)
          if (r2 > cutoff2 .or. r2 < 1.0e-12_wp) cycle
          r1 = sqrt(r2)
          fp = ncoord%ncoord_dcount(izp,jzp,r1)
          fpp = cn_count_ddr(ncoord,izp,jzp,r1)
          ehat = rij/r1
          call pair_hess_block(fp,fpp,r1,ehat,block)
          block = weight*block
          call scatter_pair_hessian(hess,iat,jat,block)
        end do
      end do
    end do

  end subroutine cn_weighted_hessian

  function cn_count_ddr(ncoord,izp,jzp,r) result(fpp)
    !***********************************************************************
    !* Second derivative d^2 f/dr^2 of the counting function, the only piece the
    !* library does not provide (f' is its ncoord_dcount); erf, exp and dexp.
    !***********************************************************************
    class(ncoord_type),intent(in) :: ncoord
    integer,intent(in) :: izp,jzp
    real(wp),intent(in) :: r
    real(wp) :: fpp

    real(wp) :: rc,k,n,z,e
    real(wp) :: w0,w1,w2,ee,ep,epp,ope

    fpp = 0.0_wp
    select type (ncoord)
    class is (erf_ncoord_type)
      rc = ncoord%rcov(izp)+ncoord%rcov(jzp)
      k = ncoord%kcn
      n = ncoord%norm_exp
      z = k*(r-rc)/rc**n
      e = exp(-z*z)
      fpp = 2.0_wp*k**3*(r-rc)/(sqrtpi*rc**(3.0_wp*n))*e
    type is (exp_ncoord_type)
      rc = ncoord%rcov(izp)+ncoord%rcov(jzp)
      k = ncoord%kcn
      w0 = rc/r-1.0_wp
      w1 = -rc/r**2
      w2 = 2.0_wp*rc/r**3
      ee = exp(-k*w0)
      ep = -k*w1*ee
      epp = ee*(k*k*w1*w1-k*w2)
      ope = 1.0_wp+ee
      fpp = 2.0_wp*ep*ep/ope**3-epp/ope**2
    type is (dexp_ncoord_type)
      !>-- dexp count = s(ka,rc)*s(kb,rc+r_shift); ka/kb/r_shift are private
      !>   mctc parameters and are replicated below
      rc = ncoord%rcov(izp)+ncoord%rcov(jzp)
      block
        real(wp) :: sa,spa,sppa,sb,spb,sppb
        real(wp),parameter :: ka = 10.0_wp,kb = 20.0_wp,r_shift = 2.0_wp
        call logistic_sdd(ka,rc,r,sa,spa,sppa)
        call logistic_sdd(kb,rc+r_shift,r,sb,spb,sppb)
        fpp = sppa*sb+2.0_wp*spa*spb+sa*sppb
      end block
    end select

  end function cn_count_ddr

  pure subroutine logistic_sdd(k,r0,r,s,sp,spp)
    !***********************************************************************
    !* Logistic counter s(r) and its first two r derivatives (mctc exp_count).
    !***********************************************************************
    real(wp),intent(in) :: k,r0,r
    real(wp),intent(out) :: s,sp,spp
    real(wp) :: w0,w1,w2,ee,ep,epp,ope
    w0 = r0/r-1.0_wp
    w1 = -r0/r**2
    w2 = 2.0_wp*r0/r**3
    ee = exp(-k*w0)
    ep = -k*w1*ee
    epp = ee*(k*k*w1*w1-k*w2)
    ope = 1.0_wp+ee
    s = 1.0_wp/ope
    sp = -ep/ope**2
    spp = 2.0_wp*ep*ep/ope**3-epp/ope**2
  end subroutine logistic_sdd

end module tblitex_hessian_cn
