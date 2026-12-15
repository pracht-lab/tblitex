! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Closed-form nuclear Hessian of the GFN0 short-range bond correction; mirrors
!> tblitex_gfn0_srb::get_engrad, d^2E = E2 (du (x) du) + E1 d^2u with u = dr.
module tblitex_hessian_srb
  use mctc_env,only:wp,error_type
  use mctc_io,only:structure_type
  use mctc_ncoord_type,only:ncoord_type
  use tblite_cutoff,only:get_lattice_points
  use tblitex_gfn0_srb,only:gfn0_srb_type
  use tblitex_gfn0_data,only:gfn0_srb_en,gfn0_srb_r0,gfn0_srb_cnfak, &
     & gfn0_srb_p,gfn0_pauling_en
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  use tblitex_hessian_cn,only:cn_weighted_hessian
  implicit none
  private

  public :: srb_hessian

contains

  subroutine srb_hessian(self,mol,ncoord,hess,error)
    !***********************************************************************
    !* Add the SRB Hessian to hess (3*nat,3*nat); accumulated, caller zeroes once.
    !* Eligible pairs are heteroatomic with both atoms 5 <= Z <= 9, as in get_engrad.
    !***********************************************************************
    type(gfn0_srb_type),intent(in) :: self
    type(structure_type),intent(in) :: mol
    class(ncoord_type),intent(in) :: ncoord
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: iat,jat,ati,atj,ir,jr,itrans,nat,ndof,a,b
    real(wp) :: r2,rab,dr,rij(3),ehat(3),cutoff2
    real(wp) :: ra,rb,den_ref,ff,rab0,den_pauling,pre,k1,k2
    real(wp) :: expterm,e1,e2
    real(wp) :: block(3,3)
    real(wp),allocatable :: lattr(:,:),cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: wcn(:),du(:,:),duvec(:)

    nat = mol%nat
    ndof = 3*nat
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call ncoord%get_cn(mol,cn,dcndr,dcndL)
    allocate (wcn(nat),source=0.0_wp)
    allocate (du(3,nat),duvec(ndof))

    call get_lattice_points(mol%periodic,mol%lattice,sqrt(self%cutoff),lattr)
    cutoff2 = self%cutoff

    do iat = 1,nat
      ati = mol%num(mol%id(iat))
      if (ati < 5 .or. ati > 9) cycle
      ir = row_index(ati)
      do jat = 1,iat-1
        atj = mol%num(mol%id(jat))
        if (atj < 5 .or. atj > 9) cycle
        if (ati == atj) cycle
        jr = row_index(atj)
        ra = gfn0_srb_r0(ati)+gfn0_srb_cnfak(ati)*cn(iat)+self%shift
        rb = gfn0_srb_r0(atj)+gfn0_srb_cnfak(atj)*cn(jat)+self%shift
        den_ref = abs(gfn0_srb_en(ati)-gfn0_srb_en(atj))
        k1 = 0.005_wp*(gfn0_srb_p(ir,1)+gfn0_srb_p(jr,1))
        k2 = 0.005_wp*(gfn0_srb_p(ir,2)+gfn0_srb_p(jr,2))
        ff = 1.0_wp-k1*den_ref-k2*den_ref**2
        rab0 = (ra+rb)*ff
        den_pauling = gfn0_pauling_en(ati)-gfn0_pauling_en(atj)
        pre = self%steepness*(1.0_wp+self%enscale*den_pauling**2)
        do itrans = 1,size(lattr,2)
          rij = mol%xyz(:,iat)-mol%xyz(:,jat)-lattr(:,itrans)
          r2 = sum(rij**2)
          if (r2 > cutoff2 .or. r2 < 1.0e-12_wp) cycle
          rab = sqrt(r2)
          dr = rab-rab0
          expterm = self%prefactor*exp(-pre*dr**2)
          e1 = -2.0_wp*pre*dr*expterm
          e2 = (4.0_wp*pre**2*dr**2-2.0_wp*pre)*expterm
          ehat = rij/rab
          !>-- full SRB gradient direction du, bond plus CN chain
          du(:,:) = -ff*(gfn0_srb_cnfak(ati)*dcndr(:,:,iat) &
             & +gfn0_srb_cnfak(atj)*dcndr(:,:,jat))
          du(:,iat) = du(:,iat)+ehat
          du(:,jat) = du(:,jat)-ehat
          do a = 1,nat
            duvec(3*(a-1)+1:3*a) = du(:,a)
          end do
          do b = 1,ndof
            do a = 1,ndof
              hess(a,b) = hess(a,b)+e2*duvec(a)*duvec(b)
            end do
          end do
          call pair_hess_block(e1,0.0_wp,rab,ehat,block)
          call scatter_pair_hessian(hess,iat,jat,block)
          wcn(iat) = wcn(iat)-e1*ff*gfn0_srb_cnfak(ati)
          wcn(jat) = wcn(jat)-e1*ff*gfn0_srb_cnfak(atj)
        end do
      end do
    end do

    call cn_weighted_hessian(mol,ncoord,wcn,hess,error)

  end subroutine srb_hessian

  pure integer function row_index(z) result(ir)
    !***********************************************************************
    !* Periodic-table row of Z (capped at 4), mirroring srb.f90's itr.
    !***********************************************************************
    integer,intent(in) :: z
    if (z <= 2) then
      ir = 1
    else if (z <= 10) then
      ir = 2
    else if (z <= 18) then
      ir = 3
    else
      ir = 4
    end if
  end function row_index

end module tblitex_hessian_srb
