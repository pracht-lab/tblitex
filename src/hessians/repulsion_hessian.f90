! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Closed-form nuclear Hessian of the GFN screened-Coulomb repulsion. GFN0 shares
!> the routine; its EN-dependent alpha is folded into self%alpha at construction.
module tblitex_hessian_repulsion
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_repulsion_effective,only:tb_repulsion
  use tblite_cutoff,only:get_lattice_points
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  implicit none
  private

  public :: repulsion_hessian

contains

  subroutine repulsion_hessian(self,mol,hess)
    !***********************************************************************
    !* Add the repulsion Hessian to hess (3*nat, 3*nat, accumulated; caller
    !* zeroes once). Pair block from g = f'/f: f' = g f, f'' = (g' + g^2) f.
    !***********************************************************************
    class(tb_repulsion),intent(in) :: self
    type(structure_type),intent(in) :: mol
    real(wp),intent(inout) :: hess(:,:)

    integer :: iat,jat,izp,jzp,itr
    real(wp) :: r1,r2,rij(3),ehat(3),cutoff2
    real(wp) :: aa,zz,kk,pp,r1k,fval,gfac,gp,fp,fpp
    real(wp) :: block(3,3)
    real(wp),allocatable :: trans(:,:)

    call get_lattice_points(mol%periodic,mol%lattice,self%cutoff,trans)
    cutoff2 = self%cutoff**2

    do iat = 1,mol%nat
      izp = mol%id(iat)
      do jat = 1,iat-1
        jzp = mol%id(jat)
        aa = self%alpha(jzp,izp)
        zz = self%zeff(jzp,izp)
        kk = self%kexp(jzp,izp)
        pp = self%rexp(jzp,izp)
        do itr = 1,size(trans,2)
          rij = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(rij**2)
          if (r2 > cutoff2 .or. r2 < 1.0e-12_wp) cycle
          r1 = sqrt(r2)
          r1k = r1**kk
          fval = zz*exp(-aa*r1k)/r1**pp
          gfac = -(aa*kk*r1k+pp)/r1
          gp = (pp-aa*kk*(kk-1.0_wp)*r1k)/r2
          fp = gfac*fval
          fpp = (gp+gfac*gfac)*fval
          ehat = rij/r1
          call pair_hess_block(fp,fpp,r1,ehat,block)
          call scatter_pair_hessian(hess,iat,jat,block)
        end do
      end do
    end do

  end subroutine repulsion_hessian

end module tblitex_hessian_repulsion
