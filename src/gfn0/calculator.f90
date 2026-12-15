! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0-xTB calculator as one self-contained object. It does not extend
!> xtb_calculator, since GFN0 is non-SCF and has its own flow.
module tblitex_gfn0_calculator
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use mctc_ncoord,only:ncoord_type,new_ncoord,cn_count
  use tblite_basis_ortho,only:orthogonalize
  use tblite_basis_type,only:basis_type,new_basis,cgto_type
  use tblite_basis_slater,only:slater_to_gauss
  use tblite_disp,only:dispersion_type,d4_dispersion
  use tblitex_gfn0_d4,only:new_d4_dispersion_eeq
  use tblite_repulsion_effective,only:tb_repulsion
  use tblitex_gfn0_repulsion,only:new_gfn0_repulsion
  use tblite_xtb_h0,only:tb_hamiltonian,new_hamiltonian
  use tblitex_gfn0_data,only: &
     & gfn0_max_elem,gfn0_max_shell, &
     & gfn0_nshell,gfn0_angshell,gfn0_pqn,gfn0_slater, &
     & gfn0_eeq_chi,gfn0_eeq_gam,gfn0_eeq_kcn,gfn0_eeq_rad, &
     & gfn0_rep_alpha,gfn0_rep_zeff, &
     & gfn0_kexp,gfn0_kexp_light,gfn0_rexp, &
     & gfn0_disp_s6,gfn0_disp_s8,gfn0_disp_a1,gfn0_disp_a2,gfn0_disp_s9
  use tblitex_gfn0_h0spec,only:gfn0_h0spec,new_gfn0_h0spec
  use tblitex_gfn0_srb,only:gfn0_srb_type,new_gfn0_srb
  use tblitex_gfn0_solvation,only:gfn0_solvation,new_gfn0_solvation
  use tblite_output_format,only:format_string
  implicit none
  private

  public :: gfn0_calculator,new_gfn0_calculator,add_gfn0_solvation

  !> EEQ steepness parameter k_CN for the erf coordination number
  real(wp),parameter :: kcn_eeq = 7.5_wp

  type :: gfn0_calculator
    type(basis_type) :: bas
    type(tb_hamiltonian) :: h0
    !> Coordination number model (erf-type, k = kcn_eeq), shared by EEQ and H0
    class(ncoord_type),allocatable :: ncoord
    type(tb_repulsion),allocatable :: repulsion
    class(dispersion_type),allocatable :: dispersion
    !> EEQ parameters, indexed per species (nid)
    real(wp),allocatable :: eeq_chi(:)
    real(wp),allocatable :: eeq_kcn(:)
    real(wp),allocatable :: eeq_gam(:)
    real(wp),allocatable :: eeq_rad(:)
    type(gfn0_srb_type),allocatable :: srb
    !> implicit solvation of the EEQ charges, gas phase if not allocated
    type(gfn0_solvation),allocatable :: solvation
    character(len=:),allocatable :: method
  end type gfn0_calculator

contains

  subroutine new_gfn0_calculator(calc,mol,error)
    !**********************************************************
    !* Construct a GFN0-xTB calculator for the given system.
    !**********************************************************
    type(gfn0_calculator),intent(out) :: calc
    type(structure_type),intent(in) :: mol
    type(error_type),allocatable,intent(out) :: error

    if (any(mol%num > gfn0_max_elem)) then
      call fatal_error(error,"GFN0: No support for elements with Z >" &
         & //format_string(gfn0_max_elem,'(i0)')//".")
      return
    end if

    call add_basis(calc,mol)
    call add_h0(calc,mol)
    call add_ncoord(calc,mol,error)
    if (allocated(error)) return
    call add_repulsion(calc,mol)
    call add_dispersion(calc,mol,error)
    if (allocated(error)) return
    call add_eeq_params(calc,mol)
    call add_srb(calc,mol)

    calc%method = "gfn0"

  end subroutine new_gfn0_calculator

  subroutine add_gfn0_solvation(calc,mol,model,solvent,error)
    !**********************************************************
    !* Attach ALPB (model "alpb") or GBSA ("gbsa") solvation.
    !**********************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: model,solvent
    type(error_type),allocatable,intent(out) :: error

    if (model /= "alpb".and.model /= "gbsa") then
      call fatal_error(error,"GFN0: unknown solvation model '"//model//"'")
      return
    end if
    allocate (calc%solvation)
    call new_gfn0_solvation(calc%solvation,mol,solvent,model == "alpb",error)
    if (allocated(error)) deallocate (calc%solvation)

  end subroutine add_gfn0_solvation

  subroutine add_basis(calc,mol)
    !*************************************************************
    !* Construct the GFN0 Slater-type AO basis for this system.
    !*************************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol

    integer :: isp,izp,ish,stat,ng,il,pqn_ish
    integer,allocatable :: nsh_id(:)
    integer :: ang_idx(0:2),ortho(gfn0_max_shell)
    logical :: is_valence_shell
    type(cgto_type),allocatable :: cgto_raw(:,:)

    nsh_id = gfn0_nshell(mol%num)
    allocate (cgto_raw(maxval(nsh_id),mol%nid))

    do isp = 1,mol%nid
      ang_idx = 0
      ortho = 0
      izp = mol%num(isp)
      do ish = 1,nsh_id(isp)
        il = gfn0_angshell(ish,izp)
        pqn_ish = gfn0_pqn(ish,izp)

        !>-- a repeated l marks a diffuse shell, orthogonalized below against the first one
        if (ang_idx(il) > 0) then
          ortho(ish) = ang_idx(il)
        else
          ang_idx(il) = ish
        end if
        is_valence_shell = (ortho(ish) == 0)

        if (izp <= 2) then
          if (il == 0) then
            ng = merge(3,2,is_valence_shell)
          else
            ng = 3
          end if
        else
          select case (il)
          case (0)   ! s
            ng = merge(6,4,pqn_ish > 5)
          case (1)   ! p
            ng = merge(6,3,pqn_ish > 5)
          case default  ! d, f
            ng = 4
          end select
        end if

        call slater_to_gauss(ng,pqn_ish,il,gfn0_slater(ish,izp), &
           & cgto_raw(ish,isp),.true.,stat)
      end do

      do ish = 1,nsh_id(isp)
        if (ortho(ish) > 0) then
          call orthogonalize(cgto_raw(ortho(ish),isp),cgto_raw(ish,isp))
        end if
      end do
    end do

    call new_basis(calc%bas,mol,nsh_id,cgto_raw,1.0_wp)

  end subroutine add_basis

  subroutine add_h0(calc,mol)
    !*******************************************************
    !* Build the GFN0 core Hamiltonian parameter object.
    !*******************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol

    type(gfn0_h0spec) :: spec

    call new_gfn0_h0spec(spec)
    call new_hamiltonian(calc%h0,mol,calc%bas,spec)

  end subroutine add_h0

  subroutine add_ncoord(calc,mol,error)
    !**********************************************************************
    !* Set up the erf-type coordination number shared by EEQ and H0.
    !**********************************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol
    type(error_type),allocatable,intent(out) :: error

    call new_ncoord(calc%ncoord,mol,cn_count_type=cn_count%erf, &
       & error=error,kcn=kcn_eeq)

  end subroutine add_ncoord

  subroutine add_repulsion(calc,mol)
    !***********************************************
    !* Set up the classical repulsion interaction.
    !***********************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol

    real(wp),allocatable :: alpha(:),zeff(:)

    allocate (calc%repulsion)
    alpha = gfn0_rep_alpha(mol%num)
    zeff = gfn0_rep_zeff(mol%num)
    call new_gfn0_repulsion(calc%repulsion,mol,alpha,zeff, &
       & gfn0_kexp,gfn0_kexp_light,gfn0_rexp)

  end subroutine add_repulsion

  subroutine add_dispersion(calc,mol,error)
    !*******************************************************
    !* Set up D4 London-dispersion (charges via EEQ qat).
    !*******************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol
    type(error_type),allocatable,intent(out) :: error

    type(d4_dispersion),allocatable :: tmp

    allocate (tmp)
    call new_d4_dispersion_eeq(tmp,mol,s6=gfn0_disp_s6,s8=gfn0_disp_s8, &
       & a1=gfn0_disp_a1,a2=gfn0_disp_a2,s9=gfn0_disp_s9,error=error)
    call move_alloc(tmp,calc%dispersion)

  end subroutine add_dispersion

  subroutine add_eeq_params(calc,mol)
    !*************************************************************
    !* Fill per-species EEQ parameters (chi, kcn, gam, rad).
    !*************************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol

    integer :: isp,izp

    allocate (calc%eeq_chi(mol%nid))
    allocate (calc%eeq_kcn(mol%nid))
    allocate (calc%eeq_gam(mol%nid))
    allocate (calc%eeq_rad(mol%nid))

    do isp = 1,mol%nid
      izp = mol%num(isp)
      calc%eeq_chi(isp) = gfn0_eeq_chi(izp)
      calc%eeq_kcn(isp) = gfn0_eeq_kcn(izp)
      calc%eeq_gam(isp) = gfn0_eeq_gam(izp)
      calc%eeq_rad(isp) = gfn0_eeq_rad(izp)
    end do

  end subroutine add_eeq_params

  subroutine add_srb(calc,mol)
    !***********************************************************
    !* Construct the short-range bond correction (SRB).
    !***********************************************************
    type(gfn0_calculator),intent(inout) :: calc
    type(structure_type),intent(in) :: mol

    allocate (calc%srb)
    call new_gfn0_srb(calc%srb)

  end subroutine add_srb

end module tblitex_gfn0_calculator
