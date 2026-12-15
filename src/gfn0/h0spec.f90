! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0-xTB Hamiltonian specification (tb_h0spec), filled from the parameter
!> tables in tblitex_gfn0_data.
module tblitex_gfn0_h0spec
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_basis_type,only:basis_type
  use tblite_xtb_spec,only:tb_h0spec
  use tblitex_gfn0_data,only: &
     & gfn0_max_elem,gfn0_nshell,gfn0_angshell, &
     & gfn0_selfenergy,gfn0_kcn_shell,gfn0_kq1_shell,gfn0_kq2_atom, &
     & gfn0_shpoly,gfn0_refocc,gfn0_en,gfn0_slater, &
     & gfn0_kshell,gfn0_enshell,gfn0_kdiff
  implicit none
  private

  !> eV to Hartree: the GFN0 tables are in eV, tblite works in Hartree
  real(wp),parameter :: evtoau = 1.0_wp/27.21138505_wp

  public :: gfn0_h0spec,new_gfn0_h0spec

  type,extends(tb_h0spec) :: gfn0_h0spec
  contains
    procedure :: get_selfenergy
    procedure :: get_cnshift
    procedure :: get_q1shift
    procedure :: get_q2shift
    procedure :: get_hscale
    procedure :: get_shpoly
    procedure :: get_reference_occ
  end type gfn0_h0spec

contains

  subroutine new_gfn0_h0spec(self)
    !***********************************************
    !* Construct a GFN0-xTB Hamiltonian spec.
    !***********************************************
    type(gfn0_h0spec),intent(out) :: self

  end subroutine new_gfn0_h0spec

  subroutine get_selfenergy(self,mol,bas,selfenergy)
    !*****************************************************
    !* Return baseline orbital self-energies h'_k.
    !*****************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: selfenergy(:,:)

    integer :: isp,izp,ish

    selfenergy(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      do ish = 1,bas%nsh_id(isp)
        selfenergy(ish,isp) = gfn0_selfenergy(ish,izp)*evtoau
      end do
    end do

  end subroutine get_selfenergy

  subroutine get_cnshift(self,mol,bas,kcn)
    !*************************************************************
    !* CN-dependent self-energy shift parameters kcn.
    !*************************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: kcn(:,:)

    integer :: isp,izp,ish,il

    kcn(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      do ish = 1,bas%nsh_id(isp)
        il = bas%cgto(ish,isp)%ang
        kcn(ish,isp) = gfn0_kcn_shell(il,izp)*evtoau
      end do
    end do

  end subroutine get_cnshift

  subroutine get_q1shift(self,mol,bas,kq1)
    !***********************************************************
    !* Linear charge shift parameters kq1.
    !***********************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: kq1(:,:)

    integer :: isp,izp,ish,il

    kq1(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      do ish = 1,bas%nsh_id(isp)
        il = bas%cgto(ish,isp)%ang
        kq1(ish,isp) = gfn0_kq1_shell(il,izp)*evtoau
      end do
    end do

  end subroutine get_q1shift

  subroutine get_q2shift(self,mol,bas,kq2)
    !***********************************************************
    !* Quadratic charge shift kq2 (per-atom value for all shells).
    !***********************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: kq2(:,:)

    integer :: isp,izp,ish

    kq2(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      do ish = 1,bas%nsh_id(isp)
        kq2(ish,isp) = gfn0_kq2_atom(izp)*evtoau
      end do
    end do

  end subroutine get_q2shift

  subroutine get_hscale(self,mol,bas,hscale)
    !**********************************************************************
    !* Off-diagonal scaling hscale(jsh,ish,jsp,isp). Valence-valence pairs get
    !* the full km, valence-diffuse pairs km*kdiff, diffuse-diffuse pairs zero.
    !**********************************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: hscale(:,:,:,:)

    integer :: isp,jsp,izp,jzp,ish,jsh,il,jl
    real(wp) :: den2,kscale_ij,enscale_ij,zetaij,zi,zj,km,pairparam
    logical :: val_i,val_j

    hscale(:,:,:,:) = 0.0_wp

    do isp = 1,mol%nid
      izp = mol%num(isp)
      do jsp = 1,mol%nid
        jzp = mol%num(jsp)
        den2 = (gfn0_en(izp)-gfn0_en(jzp))**2
        pairparam = get_pairparam(izp,jzp)
        do ish = 1,bas%nsh_id(isp)
          il = bas%cgto(ish,isp)%ang
          zi = gfn0_slater(ish,izp)
          val_i = is_valence(ish,isp,bas)
          do jsh = 1,bas%nsh_id(jsp)
            jl = bas%cgto(jsh,jsp)%ang
            zj = gfn0_slater(jsh,jzp)
            val_j = is_valence(jsh,jsp,bas)
            kscale_ij = 0.5_wp*(gfn0_kshell(il)+gfn0_kshell(jl))
            enscale_ij = 0.005_wp*(gfn0_enshell(il)+gfn0_enshell(jl))
            zetaij = 2.0_wp*sqrt(zi*zj)/(zi+zj)
            km = kscale_ij*pairparam*zetaij &
                & *(1.0_wp+enscale_ij*den2*(1.0_wp+4.0_wp*den2))
            if (val_i.and.val_j) then
              !>-- valence-valence keeps the full km
            else if (val_i.or.val_j) then
              km = km*gfn0_kdiff
            else
              km = 0.0_wp
            end if
            hscale(jsh,ish,jsp,isp) = km
          end do
        end do
      end do
    end do

  end subroutine get_hscale

  subroutine get_shpoly(self,mol,bas,shpoly)
    !*************************************************************
    !* Distance-polynomial enhancement factors shpoly.
    !*************************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: shpoly(:,:)

    integer :: isp,izp,ish,il

    shpoly(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      do ish = 1,bas%nsh_id(isp)
        il = bas%cgto(ish,isp)%ang
        !>-- the GFN0 table holds raw polynomial coefficients, rescale by 0.01
        shpoly(ish,isp) = gfn0_shpoly(il,izp)*0.01_wp
      end do
    end do

  end subroutine get_shpoly

  subroutine get_reference_occ(self,mol,bas,refocc)
    !**********************************************************
    !* Reference occupations; only the first shell of each l is filled.
    !**********************************************************
    class(gfn0_h0spec),intent(in) :: self
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: refocc(:,:)

    integer :: isp,izp,ish,il
    logical :: first_of_l(0:3)

    refocc(:,:) = 0.0_wp
    do isp = 1,mol%nid
      izp = mol%num(isp)
      first_of_l(:) = .true.
      do ish = 1,bas%nsh_id(isp)
        il = bas%cgto(ish,isp)%ang
        if (first_of_l(il)) then
          refocc(ish,isp) = gfn0_refocc(il,izp)
          first_of_l(il) = .false.
        else
          refocc(ish,isp) = 0.0_wp
        end if
      end do
    end do

  end subroutine get_reference_occ

  pure logical function is_valence(ish,isp,bas)
    !*******************************************************************
    !* First occurrence of an angular momentum is valence, later ones diffuse.
    !*******************************************************************
    integer,intent(in) :: ish,isp
    type(basis_type),intent(in) :: bas

    integer :: jsh,il,jl

    il = bas%cgto(ish,isp)%ang
    is_valence = .true.
    do jsh = 1,ish-1
      jl = bas%cgto(jsh,isp)%ang
      if (jl == il) then
        is_valence = .false.
        return
      end if
    end do

  end function is_valence

  pure real(wp) function get_pairparam(izp,jzp)
    !*******************************************************************
    !* Pair scaling: 0.9 coinage-coinage, 1.1 other d-block pairs, else 1.0.
    !*******************************************************************
    integer,intent(in) :: izp,jzp

    logical :: i_tm,j_tm,i_coin,j_coin

    i_tm = is_dblock(izp)
    j_tm = is_dblock(jzp)

    if (i_tm.and.j_tm) then
      i_coin = is_coin_metal(izp)
      j_coin = is_coin_metal(jzp)
      if (i_coin.and.j_coin) then
        get_pairparam = 0.9_wp
      else
        get_pairparam = 1.1_wp
      end if
    else
      get_pairparam = 1.0_wp
    end if

  end function get_pairparam

  pure logical function is_dblock(zp)
    !***************************************************************************
    !* Test whether atomic number belongs to d-block (Z=21-29, 39-47, 57-79).
    !***************************************************************************
    integer,intent(in) :: zp
    is_dblock = (zp > 20.and.zp < 30).or. &
       &        (zp > 38.and.zp < 48).or. &
       &        (zp > 56.and.zp < 80)
  end function is_dblock

  pure logical function is_coin_metal(zp)
    !***************************************************************************
    !* Test whether atomic number is a coinage metal (Cu=29, Ag=47, Au=79).
    !***************************************************************************
    integer,intent(in) :: zp
    is_coin_metal = (zp == 29.or.zp == 47.or.zp == 79)
  end function is_coin_metal

end module tblitex_gfn0_h0spec
