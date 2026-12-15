! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Pair Hessian block and 3N x 3N scatter for two-body radial energies f(r).
module tblitex_hessian_pair
  use mctc_env,only:wp
  implicit none
  private

  public :: pair_hess_block,scatter_pair_hessian

contains

  pure subroutine pair_hess_block(fp,fpp,r1,ehat,block)
    !***********************************************************************
    !* B = fpp e e^T + (fp/r)(I - e e^T) for f(r), e = ehat = (R_i - R_j)/r.
    !***********************************************************************
    real(wp),intent(in) :: fp
    real(wp),intent(in) :: fpp
    real(wp),intent(in) :: r1
    real(wp),intent(in) :: ehat(3)
    real(wp),intent(out) :: block(3,3)

    integer :: a,b
    real(wp) :: fpr,proj

    fpr = fp/r1
    do b = 1,3
      do a = 1,3
        proj = merge(1.0_wp,0.0_wp,a == b)-ehat(a)*ehat(b)
        block(a,b) = fpp*ehat(a)*ehat(b)+fpr*proj
      end do
    end do

  end subroutine pair_hess_block

  pure subroutine scatter_pair_hessian(hess,iat,jat,block)
    !***********************************************************************
    !* Add pair block B to hess: H_ii += B, H_jj += B, H_ij -= B, H_ji -= B.
    !***********************************************************************
    real(wp),intent(inout) :: hess(:,:)
    integer,intent(in) :: iat,jat
    real(wp),intent(in) :: block(3,3)

    integer :: a,b,ia,ja

    ia = 3*(iat-1)
    ja = 3*(jat-1)
    do b = 1,3
      do a = 1,3
        hess(ia+a,ia+b) = hess(ia+a,ia+b)+block(a,b)
        hess(ja+a,ja+b) = hess(ja+a,ja+b)+block(a,b)
        hess(ia+a,ja+b) = hess(ia+a,ja+b)-block(a,b)
        hess(ja+a,ia+b) = hess(ja+a,ia+b)-block(a,b)
      end do
    end do

  end subroutine scatter_pair_hessian

end module tblitex_hessian_pair
