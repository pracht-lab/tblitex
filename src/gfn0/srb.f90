! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0-xTB short-range bond (SRB) correction for heteroatomic pairs with Z = 5-9:
!> E_srb = prefactor*exp(-steepness*(1 + enscale*dEN_Pauling^2)*(r - r0)^2).
module tblitex_gfn0_srb
   use mctc_env, only : wp
   use mctc_io, only : structure_type
   use tblite_cutoff, only : get_lattice_points
   use tblitex_gfn0_data, only : &
      & gfn0_srb_en, gfn0_srb_r0, gfn0_srb_cnfak, gfn0_srb_p, &
      & gfn0_srb_prefactor, gfn0_srb_steepness, gfn0_srb_enscale, gfn0_srb_shift, &
      & gfn0_pauling_en
   implicit none
   private

   public :: gfn0_srb_type, new_gfn0_srb


   type :: gfn0_srb_type
      real(wp) :: prefactor
      real(wp) :: steepness
      real(wp) :: enscale
      real(wp) :: shift
      !> Real-space cutoff (bohr^2) for pair screening
      real(wp) :: cutoff = 200.0_wp
   contains
      procedure :: get_engrad
   end type gfn0_srb_type


contains


subroutine new_gfn0_srb(self)
   !***********************************************
   !* Construct a GFN0-xTB SRB correction.
   !***********************************************
   type(gfn0_srb_type), intent(out) :: self

   self%prefactor = gfn0_srb_prefactor
   self%steepness = gfn0_srb_steepness
   self%enscale   = gfn0_srb_enscale
   self%shift     = gfn0_srb_shift

end subroutine new_gfn0_srb


subroutine get_engrad(self, mol, cn, dcndr, dcndL, energies, gradient, sigma)
   !********************************************************************
   !* Add SRB energies and, if present, gradient and sigma, summed over lattice
   !* images inside the cutoff. The reference distance depends on the CN.
   !********************************************************************
   class(gfn0_srb_type), intent(in) :: self
   type(structure_type), intent(in) :: mol
   real(wp), intent(in) :: cn(:)
   !> CN Cartesian derivatives (3, nat, nat)
   real(wp), intent(in) :: dcndr(:, :, :)
   !> CN lattice derivatives (3, 3, nat)
   real(wp), intent(in) :: dcndL(:, :, :)
   real(wp), intent(inout) :: energies(:)
   real(wp), intent(inout), optional :: gradient(:, :)
   real(wp), intent(inout), optional :: sigma(:, :)

   integer :: iat, jat, kat, ati, atj, ir, jr, itrans
   real(wp) :: r2, rab, dr
   real(wp) :: rij(3)
   real(wp) :: ra, rb, den_ref, ff, rab0
   real(wp) :: den_pauling, pre, expterm, dtmp
   real(wp) :: k1, k2
   real(wp) :: dS(3, 3)
   real(wp), allocatable :: lattr(:, :)

   call get_lattice_points(mol%periodic, mol%lattice, sqrt(self%cutoff), lattr)

   do iat = 1, mol%nat
      ati = mol%num(mol%id(iat))
      if (ati < 5 .or. ati > 9) cycle
      ir = itr(ati)

      do jat = 1, iat - 1
         atj = mol%num(mol%id(jat))
         if (atj < 5 .or. atj > 9) cycle
         if (ati == atj) cycle   ! heteroatomic only

         jr = itr(atj)

         ra = gfn0_srb_r0(ati) + gfn0_srb_cnfak(ati) * cn(iat) + self%shift
         rb = gfn0_srb_r0(atj) + gfn0_srb_cnfak(atj) * cn(jat) + self%shift
         den_ref = abs(gfn0_srb_en(ati) - gfn0_srb_en(atj))
         k1 = 0.005_wp * (gfn0_srb_p(ir, 1) + gfn0_srb_p(jr, 1))
         k2 = 0.005_wp * (gfn0_srb_p(ir, 2) + gfn0_srb_p(jr, 2))
         ff = 1.0_wp - k1 * den_ref - k2 * den_ref**2
         rab0 = (ra + rb) * ff

         den_pauling = gfn0_pauling_en(ati) - gfn0_pauling_en(atj)
         pre = self%steepness * (1.0_wp + self%enscale * den_pauling**2)

         do itrans = 1, size(lattr, 2)
            rij(:) = mol%xyz(:, iat) - mol%xyz(:, jat) - lattr(:, itrans)
            r2 = sum(rij**2)
            if (r2 > self%cutoff .or. r2 < 1.0e-12_wp) cycle

            rab = sqrt(r2)
            dr = rab - rab0
            expterm = self%prefactor * exp(-pre * dr**2)

            energies(iat) = energies(iat) + 0.5_wp * expterm
            energies(jat) = energies(jat) + 0.5_wp * expterm

            if (.not. present(gradient) .and. .not. present(sigma)) cycle

            !>-- dtmp = -dE/drab = dE/drab0
            dtmp = 2.0_wp * pre * dr * expterm

            if (present(gradient)) then
               gradient(:, iat) = gradient(:, iat) - dtmp * rij / rab
               gradient(:, jat) = gradient(:, jat) + dtmp * rij / rab

               !>-- CN chain rule: dE/drab0 * drab0/dcn_A * dcn_A/dr_kat
               do kat = 1, mol%nat
                  gradient(:, kat) = gradient(:, kat) + dtmp * ff * &
                     & (gfn0_srb_cnfak(ati) * dcndr(:, kat, iat) &
                     &  + gfn0_srb_cnfak(atj) * dcndr(:, kat, jat))
               end do
            end if

            if (present(sigma)) then
               dS(:, :) = spread(rij, 1, 3) * spread(rij, 2, 3) * (dtmp / rab)
               sigma(:, :) = sigma(:, :) - dS
               sigma(:, :) = sigma(:, :) + dtmp * ff * &
                  & (gfn0_srb_cnfak(ati) * dcndL(:, :, iat) &
                  &  + gfn0_srb_cnfak(atj) * dcndL(:, :, jat))
            end if

         end do
      end do
   end do

end subroutine get_engrad


pure elemental integer function itr(z)
   !***********************************************
   !* Map atomic number to periodic-table row index (capped at 4).
   !***********************************************
   integer, intent(in) :: z
   if (z <= 2) then
      itr = 1
   else if (z <= 10) then
      itr = 2
   else if (z <= 18) then
      itr = 3
   else
      itr = 4
   end if
end function itr


end module tblitex_gfn0_srb
