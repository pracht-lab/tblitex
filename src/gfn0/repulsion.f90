! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0 repulsion constructor with EN-dependent pair exponents.
module tblitex_gfn0_repulsion
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_repulsion_effective,only:tb_repulsion,new_repulsion
  use tblitex_gfn0_data,only:gfn0_en,gfn0_renscale
  implicit none
  private

  public :: new_gfn0_repulsion

contains

  subroutine new_gfn0_repulsion(self,mol,alpha,zeff,kexp,kexp_light,rexp,cutoff)
    !*******************************************************
    !* Repulsion with pair alpha scaled by 1 + 0.01*(dEN^2 + dEN^4)*renscale.
    !*******************************************************
    type(tb_repulsion),intent(out) :: self
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: alpha(:)
    real(wp),intent(in) :: zeff(:)
    real(wp),intent(in) :: kexp
    real(wp),intent(in) :: kexp_light
    real(wp),intent(in) :: rexp
    real(wp),intent(in),optional :: cutoff

    integer :: isp,jsp
    real(wp) :: en_i,en_j,den2,den4,scale

    call new_repulsion(self,mol,alpha,zeff,kexp,kexp_light,rexp,cutoff)

    do isp = 1,mol%nid
      en_i = gfn0_en(mol%num(isp))
      do jsp = 1,mol%nid
        en_j = gfn0_en(mol%num(jsp))
        den2 = (en_i-en_j)**2
        den4 = den2**2
        scale = 1.0_wp+(0.01_wp*den2+0.01_wp*den4)*gfn0_renscale
        self%alpha(jsp,isp) = self%alpha(jsp,isp)*scale
      end do
    end do

  end subroutine new_gfn0_repulsion

end module tblitex_gfn0_repulsion
