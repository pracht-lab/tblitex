! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Data types for the divide-and-conquer (DC) extended tight-binding method.
!> Subsystem a has central region S(a), buffer B(a), localization L(a) = S union B.
!> Nishida et al., J. Comput. Chem. 46, e70255 (2025).
module tblitex_dc_type
  use mctc_env,only:wp
  use tblite_xtb_calculator,only:xtb_calculator
  use tblitex_gfn0_calculator,only:gfn0_calculator
  implicit none
  private

  public :: dc_subsystem_type,dc_calculator_type

  !> Data for a single DC localization region
  type :: dc_subsystem_type

    integer :: nat_cent = 0
    integer :: nao_cent = 0
    integer :: nsh_cent = 0

    integer :: nat_loc = 0
    integer :: nao_loc = 0
    integer :: nsh_loc = 0

    !> Global indices in L(a), the S(a) ones first, then those of B(a)
    integer,allocatable :: atoms_loc(:)
    integer,allocatable :: ao_loc(:)
    integer,allocatable :: sh_loc(:)

    !> Local eigenpairs eps^a_p [nao_loc] and C^a_{mu,p} [nao_loc, nao_loc]
    real(wp),allocatable :: evals(:)
    real(wp),allocatable :: evecs(:,:)

    !> MO norm on S(a), sum_{mu in S(a), nu in L(a)} C^a_{mu,p} S^a_{mu,nu} C^a_{nu,p}
    real(wp),allocatable :: norm_cent(:)

    !> Per-AO partition weights [nao_loc], sum_a = 1 per global AO (hard: 1 on S, 0 on B)
    real(wp),allocatable :: ao_weights(:)

    !> Local atom index (1..nat_loc) of each local AO [nao_loc]
    integer,allocatable :: ao_atom(:)

    !> Membership factor sigma [nao_loc], 1 on S(a), 0 at r_buf; allocated only with smooth_membership
    real(wp),allocatable :: ao_sca(:)

    !> Per local ATOM (1..nat_loc) data for dsigma/dR; central atoms have sw_near = 0
    real(wp),allocatable :: sw_rmin(:)   !< buffer atom to central min distance
    integer,allocatable :: sw_near(:)    !< global index of that central atom

    !> Centroid of S(a) [3], in Bohr
    real(wp) :: centroid(3) = 0.0_wp


  end type dc_subsystem_type

  !> DC calculator around calc (GFN1/GFN2) or, when allocated, gfn0_calc (GFN0)
  type :: dc_calculator_type

    type(xtb_calculator) :: calc

    type(gfn0_calculator),allocatable :: gfn0_calc

    !> Side length of the cubic central regions [Bohr], paper default 7.0 Angstrom
    real(wp) :: d_cent = 13.23_wp

    !> Buffer region radius [Bohr], paper default 5.0 Angstrom
    real(wp) :: r_buf = 9.45_wp

    !> Smooth (Becke-type) partition weights instead of hard 0/(1/2)/1
    logical :: smooth_partition = .false.

    !> Scale each buffer atom's coupling to zero at r_buf, removing r_buf-crossing steps from the PES
    logical :: smooth_membership = .false.

    !> Width [Bohr] of the buffer switching ramp; must be > 0 and <= r_buf
    real(wp) :: r_switch = 2.835_wp

    !> 1 = Becke iterated polynomial (Becke 1988), 2 = error function profile
    integer :: smooth_type = 1

    !> Becke iteration order; higher k approaches the hard partition
    integer :: becke_k = 3

    !> Sharpness of the erf smoothing (smooth_type=2), s(mu) = 1/2 erfc(smooth_par*mu)
    real(wp) :: smooth_par = 3.0_wp

    integer :: n_sub = 0

    type(dc_subsystem_type),allocatable :: sub(:)

    !> Run the Broyden mixer in scaled coordinates y = scale*x elementwise so the density
    !> block of [qsh, dpat, qpat, D^a] does not dominate; the fixed point is unchanged
    logical :: component_scaling = .true.

    !> Component energies [Eh] of the last GFN2 final-energy assembly, huge() = unset
    real(wp) :: e_h0 = huge(1.0_wp)      !< Tr(D*H0) band/core energy
    real(wp) :: e_coulomb = huge(1.0_wp) !< 2nd/3rd order IES + AES multipoles
    real(wp) :: e_disp_sc = huge(1.0_wp) !< self-consistent dispersion part
    real(wp) :: e_inter = huge(1.0_wp)   !< interaction containers
    real(wp) :: e_rep_sc = huge(1.0_wp)  !< charge-dependent repulsion part
    real(wp) :: e_ts = huge(1.0_wp)      !< Mermin electronic entropy -T*S_el

  end type dc_calculator_type

end module tblitex_dc_type
