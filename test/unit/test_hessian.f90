! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Test suite for the analytic GFN0 nuclear Hessian: the numeric oracle
!> invariants, the metric responses, the closed-form kernels and the
!> end-to-end analytic-vs-numeric gates.
module test_hessian
  use mctc_env,only:wp
  use mctc_env_testing,only:new_unittest,unittest_type,error_type,check, &
     & test_failed
  use mctc_io,only:structure_type,new
  use tblite_context_type,only:context_type
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn1,only:new_gfn1_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblite_xtb_singlepoint,only:xtb_singlepoint
  use tblitex_hessian_numeric,only:hessian_numeric,hessian_asymmetry, &
     & hessian_transl_sumrule,hessian_zero_modes
  use tblitex_hessian_response,only:density_response_r,wdensity_response_r
  use tblite_container,only:container_cache
  use tblitex_hessian_overlap,only:overlap_hess_cgto
  use tblitex_hessian_h0,only:shpoly_overlap_hess_cgto,gfn0_band_geom_hessian, &
     & gfn0_halfscaled_overlap,gfn0_h0_deriv_atom
  use tblitex_gfn0_h0,only:get_hamiltonian_gradient_gfn0
  use tblite_xtb_h0,only:get_selfenergy
  use tblite_scf,only:potential_type,new_potential
  use tblite_adjlist,only:adjacency_list,new_adjacency_list
  use tblite_integral_native_integrals,only:msao,overlap_grad_cgto
  use tblite_basis_type,only:get_cutoff,basis_type
  use tblite_cutoff,only:get_lattice_points
  use tblitex_hessian_config,only:hessian_closed_detail
  use tblitex_hessian_eeq,only:eeq_weighted_charge_hessian, &
     & eeq2019_weighted_charge_hessian,eeq2019_ies_energy_hessian
  use tblitex_hessian_gfn0,only:gfn0_hessian,gfn0_h0_overlap
  use multicharge_model,only:eeq_model,new_eeq_model
  use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator,add_gfn0_solvation
  use tblitex_gfn0_eeq,only:solvated_eeq
  use mctc_io_convert,only:aatoau
  use tblitex_gfn0_singlepoint,only:gfn0_singlepoint
  use tblite_repulsion_effective,only:tb_repulsion
  use tblitex_hessian_repulsion,only:repulsion_hessian
  use tblitex_hessian_cn,only:cn_weighted_hessian
  use tblitex_hessian_srb,only:srb_hessian
  use tblite_disp,only:d4_dispersion
  use tblitex_hessian_dispersion,only:d4_dispersion_hessian
  use tblitex_gfn0_d4,only:get_dispersion_gradient_dEdq
  use tblite_blas,only:gemv
  use multicharge,only:get_charges
  use mctc_ncoord_type,only:ncoord_type
  implicit none
  private

  public :: collect_hessian

  real(wp),parameter :: kt = 300.0_wp*3.166808578545117e-06_wp

  !> Water, coordinates in Bohr (near the GFN1/GFN2 minimum)
  integer,parameter :: h2o_num(3) = [8,1,1]
  real(wp),parameter :: h2o_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  1.43052360_wp, 1.10737802_wp, 0.00000000_wp, &
     & -1.43052360_wp, 1.10737802_wp, 0.00000000_wp], &
     & shape(h2o_xyz))

  !> Ammonia (Bohr), pyramidal: a non-planar probe with all three rotational modes
  integer,parameter :: nh3_num(4) = [7,1,1,1]
  real(wp),parameter :: nh3_xyz(3,4) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.22580000_wp, &
     &  0.00000000_wp, 1.77157000_wp,-0.52687000_wp, &
     &  1.53422000_wp,-0.88578000_wp,-0.52687000_wp, &
     & -1.53422000_wp,-0.88578000_wp,-0.52687000_wp], &
     & shape(nh3_xyz))

  !> Fractional-occupation probes (Bohr): ozone, singlet methylene, and the
  !> odd-electron NO2, the latter also giving focc(:,1) /= focc(:,2)
  integer,parameter :: o3_num(3) = [8,8,8]
  real(wp),parameter :: o3_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  2.05700000_wp, 1.26550000_wp, 0.00000000_wp, &
     & -2.05700000_wp, 1.26550000_wp, 0.00000000_wp], &
     & shape(o3_xyz))

  integer,parameter :: ch2_num(3) = [6,1,1]
  real(wp),parameter :: ch2_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  1.63000000_wp, 1.31960000_wp, 0.00000000_wp, &
     & -1.63000000_wp, 1.31960000_wp, 0.00000000_wp], &
     & shape(ch2_xyz))

  integer,parameter :: no2_num(3) = [7,8,8]
  real(wp),parameter :: no2_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  2.08340000_wp, 0.88170000_wp, 0.00000000_wp, &
     & -2.08340000_wp, 0.88170000_wp, 0.00000000_wp], &
     & shape(no2_xyz))

  !> smearing width shared by the finite-T gates and their numeric providers
  real(wp) :: smear_kt = 0.02_wp

  !> Hydrogen sulfide (Bohr): third-row central atom for the EEQ-BC charge gates
  integer,parameter :: h2s_num(3) = [16,1,1]
  real(wp),parameter :: h2s_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  0.00000000_wp, 1.81800000_wp, 1.75200000_wp, &
     &  0.00000000_wp,-1.81800000_wp, 1.75200000_wp], &
     & shape(h2s_xyz))
  !> HCl with the bond on the z-axis (Bohr): d-shell plus a pole-aligned bond
  integer,parameter :: hclz_num(2) = [1,17]
  real(wp),parameter :: hclz_xyz(3,2) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  0.00000000_wp, 0.00000000_wp, 2.40900000_wp], &
     & shape(hclz_xyz))

  !> Fluoromethane C,H,H,H,F (Bohr): the species-index vs atom-index CGTO cache case.
  integer,parameter :: ch3f_num(5) = [6,1,1,1,9]
  real(wp),parameter :: ch3f_xyz(3,5) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  1.94570000_wp, 0.00000000_wp,-0.65860000_wp, &
     & -0.97285000_wp, 1.68503000_wp,-0.65860000_wp, &
     & -0.97285000_wp,-1.68503000_wp,-0.65860000_wp, &
     &  0.00000000_wp, 0.00000000_wp, 2.61350000_wp], &
     & shape(ch3f_xyz))

  !> Hydrogen cyanide (Bohr): the C-N pair is the only SRB-eligible bond here
  integer,parameter :: hcn_num(3) = [1,6,7]
  real(wp),parameter :: hcn_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp,-2.01100000_wp, &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  0.00000000_wp, 0.00000000_wp, 2.18500000_wp], &
     & shape(hcn_xyz))

  !> Br-Br...O=CH2 (Bohr): bent halogen bond, the only probe of the GFN1 halogen term
  integer,parameter :: brbro_num(6) = [35,35,8,6,1,1]
  real(wp),parameter :: brbro_xyz(3,6) = reshape([ &
     & -1.78533374700000_wp,-3.12608299900000_wp, 0.00000000000000_wp, &
     &  0.00000000000000_wp, 0.81604226400000_wp, 0.00000000000000_wp, &
     &  2.65828699900000_wp, 5.29707580600000_wp, 0.00000000000000_wp, &
     &  4.88597158600000_wp, 4.86116137300000_wp, 0.00000000000000_wp, &
     &  5.61550975300000_wp, 2.90822215900000_wp, 0.00000000000000_wp, &
     &  6.28907612600000_wp, 6.39963643500000_wp, 0.00000000000000_wp], &
     & shape(brbro_xyz))

  !> Formamide (Angstrom): amide N-H and carbonyl O for the hydrogen-bond term
  integer,parameter :: fa_num(6) = [6,8,7,1,1,1]
  real(wp),parameter :: fa_xyz(3,6) = reshape([ &
     & -0.16137_wp, 0.38854_wp,0.0_wp, -1.18307_wp,-0.28213_wp,0.0_wp, &
     &  1.07730_wp,-0.15815_wp,0.0_wp, -0.27215_wp, 1.48845_wp,0.0_wp, &
     &  1.20286_wp,-1.16113_wp,0.0_wp,  1.88563_wp, 0.44876_wp,0.0_wp], &
     & shape(fa_xyz))

  !> Acetate anion (Angstrom), the charged solvation probe
  integer,parameter :: ac_num(7) = [6,6,8,8,1,1,1]
  real(wp),parameter :: ac_xyz(3,7) = reshape([ &
     &  0.00_wp, 0.00_wp, 0.00_wp,  1.52_wp, 0.00_wp, 0.00_wp, &
     &  2.12_wp, 1.08_wp, 0.00_wp,  2.12_wp,-1.08_wp, 0.00_wp, &
     & -0.38_wp, 1.02_wp, 0.00_wp, -0.38_wp,-0.51_wp, 0.88_wp, &
     & -0.38_wp,-0.51_wp,-0.88_wp], shape(ac_xyz))

  !> solvation model and solvent read by the solvated gradient provider
  character(len=:),allocatable :: solv_model,solv_name

contains

  subroutine collect_hessian(testsuite)
    !*****************************************************************
    !* Register the Hessian unit tests.
    !*****************************************************************
    type(unittest_type),allocatable,intent(out) :: testsuite(:)
    testsuite = [ &
       & new_unittest("gfn1-h2o-numhess-symmetry",test_gfn1_h2o_sym), &
       & new_unittest("gfn1-h2o-numhess-sumrule",test_gfn1_h2o_sumrule), &
       & new_unittest("gfn1-h2o-numhess-transmodes",test_gfn1_h2o_transmodes), &
       & new_unittest("gfn1-nh3-numhess-symmetry",test_gfn1_nh3_sym), &
       & new_unittest("gfn1-nh3-numhess-sumrule",test_gfn1_nh3_sumrule), &
       & new_unittest("gfn2-nh3-numhess-sumrule",test_gfn2_nh3_sumrule), &
       & new_unittest("response-metric-fd",test_metric_fd), &
       & new_unittest("overlap-hessian-gfn2-fd",test_overlap_hess_gfn2), &
       & new_unittest("shpoly-overlap-hessian-gfn2-fd",test_shpoly_overlap_hess_gfn2), &
       & new_unittest("band-geom-hessian-gfn0-fd",test_band_geom_hess_gfn0), &
       & new_unittest("band-split-gfn0",test_band_split_gfn0), &
       & new_unittest("h0-deriv-gfn0-fd",test_h0_deriv_gfn0), &
       & new_unittest("response-split-gfn0",test_response_split_gfn0), &
       & new_unittest("cn-hessian-gfn2-dexp-fd",test_cn_hessian_gfn2_dexp), &
       & new_unittest("repulsion-hessian-gfn1-fd",test_repulsion_hessian_gfn1), &
       & new_unittest("repulsion-hessian-gfn0-fd",test_repulsion_hessian_gfn0), &
       & new_unittest("repulsion-split-gfn0",test_repulsion_split_gfn0), &
       & new_unittest("cn-hessian-gfn1-fd",test_cn_hessian_gfn1), &
       & new_unittest("cn-hessian-gfn0-fd",test_cn_hessian_gfn0), &
       & new_unittest("eeq2019-charge-hessian-fd",test_eeq2019_charge_hessian), &
       & new_unittest("eeq2019-charge-conservation",test_eeq2019_conservation), &
       & new_unittest("eeq-ies-energy-hessian-fd",test_ies_energy_hessian_gfn0), &
       & new_unittest("ies-split-gfn0",test_ies_split_gfn0), &
       & new_unittest("srb-hessian-gfn0-fd",test_srb_hessian_gfn0), &
       & new_unittest("srb-split-gfn0",test_srb_split_gfn0), &
       & new_unittest("d4-dispersion-hessian-gfn0-fd",test_d4_disp_hessian_gfn0), &
       & new_unittest("d4-dispersion-split-gfn0",test_d4_disp_split_gfn0), &
       & new_unittest("d4-dispersion2-hessian-gfn2-fd",test_d4_disp2_hessian_gfn2), &
       & new_unittest("eeq-charge-conservation",test_eeq_charge_conservation), &
       & new_unittest("eeq-charge-hessian-fd",test_eeq_charge_hessian_fd), &
       & new_unittest("gfn0-hessian-h2o-vs-numeric",test_gfn0_hessian_h2o), &
       & new_unittest("gfn0-strict-analytic-vs-numeric",test_gfn0_strict_vs_numeric), &
       & new_unittest("gfn0-hessian-nh3-vs-numeric",test_gfn0_hessian_nh3), &
       & new_unittest("smear-fractional-vs-numeric-gfn0",test_smear_fractional_gfn0), &
       & new_unittest("solv-ies-energy-hessian-fd",test_solv_ies_energy_hessian), &
       & new_unittest("solv-charge-hessian-fd",test_solv_charge_hessian), &
       & new_unittest("solv-charge-conservation",test_solv_charge_conservation), &
       & new_unittest("solv-ies-split-gfn0",test_solv_ies_split), &
       & new_unittest("solv-band-split-gfn0",test_solv_band_split), &
       & new_unittest("solv-response-split-gfn0",test_solv_response_split), &
       & new_unittest("solv-closed-vs-routeb-gfn0",test_solv_closed_vs_routeb), &
       & new_unittest("solv-strict-analytic-vs-numeric-gfn0",test_solv_strict_vs_numeric), &
       & new_unittest("solv-smear-vs-numeric-gfn0",test_solv_smear_vs_numeric) &
       & ]
  end subroutine collect_hessian

  subroutine gfn1_grad(mol,energy,gradient,error)
    !*****************************************************************
    !* GFN1 analytic gradient oracle (gradient_provider interface).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: energy
    real(wp),intent(out) :: gradient(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(xtb_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: sigma(3,3)

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    !>-- tblite only evaluates the gradient when BOTH gradient and sigma are present
    call xtb_singlepoint(ctx,mol,calc,wfn,1.0e-10_wp,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0)
  end subroutine gfn1_grad

  subroutine gfn2_grad(mol,energy,gradient,error)
    !*****************************************************************
    !* GFN2 analytic gradient oracle (gradient_provider interface).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: energy
    real(wp),intent(out) :: gradient(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(xtb_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: sigma(3,3)

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,1.0e-10_wp,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0)
  end subroutine gfn2_grad

  subroutine numhess(mol,which,hess,error,raw)
    !*****************************************************************
    !* Numeric Hessian for method which (1=GFN1, 2=GFN2). raw=.true. returns the
    !* un-symmetrized column-by-column FD matrix so hessian_asymmetry is meaningful.
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    integer,intent(in) :: which
    real(wp),allocatable,intent(out) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    logical,intent(in),optional :: raw
    integer :: ndof
    logical :: sym

    sym = .true.
    if (present(raw)) sym = .not.raw
    ndof = 3*mol%nat
    allocate (hess(ndof,ndof))
    if (which == 1) then
      call hessian_numeric(mol,gfn1_grad,hess,error,symmetrize=sym)
    else
      call hessian_numeric(mol,gfn2_grad,hess,error,symmetrize=sym)
    end if
  end subroutine numhess

  subroutine test_gfn1_h2o_sym(error)
    !*****************************************************************
    !* Raw FD GFN1 water Hessian must be symmetric; H(a,b), H(b,a) are independent columns.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:)
    real(wp),parameter :: thr = 1.0e-4_wp

    call new(mol,h2o_num,h2o_xyz)
    call numhess(mol,1,hess,error,raw=.true.)
    if (allocated(error)) return
    call check(error,hessian_asymmetry(hess),0.0_wp,thr=thr, &
       & message="GFN1 water numeric Hessian is not symmetric (raw FD)")
  end subroutine test_gfn1_h2o_sym

  subroutine test_gfn1_h2o_sumrule(error)
    !*****************************************************************
    !* Translational sum rule, GFN1 water numeric Hessian. The residual floor ~1e-6
    !* is tblite's own analytic-gradient translational invariance (D3/CN).
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:)
    real(wp),parameter :: thr = 1.0e-3_wp

    call new(mol,h2o_num,h2o_xyz)
    call numhess(mol,1,hess,error)
    if (allocated(error)) return
    call check(error,hessian_transl_sumrule(hess),0.0_wp,thr=thr, &
       & message="GFN1 numeric Hessian violates the translational sum rule")
  end subroutine test_gfn1_h2o_sumrule

  subroutine test_gfn1_h2o_transmodes(error)
    !*****************************************************************
    !* Mass-weighted zero modes: only the three translational ones are exact off a minimum.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:),freq(:)
    real(wp),parameter :: thr = 5.0_wp   ! cm^-1; FD-limited translational residual

    call new(mol,h2o_num,h2o_xyz)
    call numhess(mol,1,hess,error)
    if (allocated(error)) return
    call hessian_zero_modes(hess,mol,freq,error)
    if (allocated(error)) return

    print '("  6 smallest |freq| (cm^-1):",6f10.3)',freq(1:6)
    if (any(abs(freq(1:3)) > thr)) then
      call test_failed(error,"translational modes are not near-zero")
      print '("  translational residual (cm^-1):",3es12.4)',freq(1:3)
    end if
  end subroutine test_gfn1_h2o_transmodes

  subroutine test_gfn1_nh3_sym(error)
    !*****************************************************************
    !* Symmetry of the GFN1 numeric Hessian for pyramidal ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:)
    real(wp),parameter :: thr = 1.0e-3_wp   ! floppy umbrella mode: FD floor ~2e-4

    call new(mol,nh3_num,nh3_xyz)
    call numhess(mol,1,hess,error,raw=.true.)
    if (allocated(error)) return
    call check(error,hessian_asymmetry(hess),0.0_wp,thr=thr, &
       & message="GFN1 ammonia numeric Hessian not symmetric")
  end subroutine test_gfn1_nh3_sym

  subroutine test_gfn1_nh3_sumrule(error)
    !*****************************************************************
    !* Translational sum rule, GFN1 ammonia; the residual sits ~2e-4 (D3/CN floor).
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:)
    real(wp),parameter :: thr = 1.0e-3_wp

    call new(mol,nh3_num,nh3_xyz)
    call numhess(mol,1,hess,error)
    if (allocated(error)) return
    call check(error,hessian_transl_sumrule(hess),0.0_wp,thr=thr, &
       & message="GFN1 ammonia numeric Hessian violates the translational sum rule")
  end subroutine test_gfn1_nh3_sumrule

  subroutine test_gfn2_nh3_sumrule(error)
    !*****************************************************************
    !* Translational sum rule, GFN2 ammonia: the harness is method-agnostic.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: hess(:,:)
    real(wp),parameter :: thr = 1.0e-6_wp

    call new(mol,nh3_num,nh3_xyz)
    call numhess(mol,2,hess,error)
    if (allocated(error)) return
    call check(error,hessian_transl_sumrule(hess),0.0_wp,thr=thr, &
       & message="GFN2 ammonia numeric Hessian violates the translational sum rule")
  end subroutine test_gfn2_nh3_sumrule

  subroutine test_metric_fd(error)
    !*****************************************************************
    !* Metric-aware responses vs central FD of the generalized eigenproblem, on a
    !* synthetic state. P and W are phase- and ordering-safe, so re-solving
    !* (H0+t dH) C = (S0+t dS) C e at t = +-h gives a clean FD.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    integer,parameter :: n = 6, nocc = 3
    real(wp) :: S0(n,n),H0(n,n),C0(n,n),e0(n),focc(n)
    real(wp) :: dH(n,n),dS(n,n)
    real(wp) :: dP_an(n,n),dW_an(n,n),dP_fd(n,n),dW_fd(n,n)
    real(wp) :: dP1(n,n),dW1(n,n),dP2(n,n),dW2(n,n)
    real(wp) :: pplus(n,n),pminus(n,n),wplus(n,n),wminus(n,n)
    integer :: i
    real(wp),parameter :: h = 2.0e-3_wp, thr = 1.0e-8_wp

    !>-- reference state with a distinct H0 diagonal and near-identity S0;
    !>   near-degeneracies would ill-condition both the response and its FD
    call fill_sym(H0,0.11_wp,0.07_wp)
    call fill_sym(S0,0.05_wp,0.09_wp)
    H0 = 0.1_wp*H0; S0 = 0.02_wp*S0
    do i = 1,n
      H0(i,i) = real(i,wp)
      S0(i,i) = 1.0_wp
    end do
    call fill_sym(dH,0.23_wp,0.31_wp)
    call fill_sym(dS,0.05_wp,0.09_wp)
    dS = 0.1_wp*dS

    call gen_eig(H0,S0,C0,e0)
    focc = 0.0_wp
    do i = 1,nocc
      focc(i) = 1.0_wp
    end do

    call density_response_r(C0,e0,focc,dH,dS,dP_an)
    call wdensity_response_r(C0,e0,focc,dH,dS,dW_an)

    !>-- Richardson central FD of the physical P, W (O(h^4)), reference ~1e-10
    call pw_at(H0+h*dH,S0+h*dS,focc,pplus,wplus)
    call pw_at(H0-h*dH,S0-h*dS,focc,pminus,wminus)
    dP1 = (pplus-pminus)/(2.0_wp*h)
    dW1 = (wplus-wminus)/(2.0_wp*h)
    call pw_at(H0+0.5_wp*h*dH,S0+0.5_wp*h*dS,focc,pplus,wplus)
    call pw_at(H0-0.5_wp*h*dH,S0-0.5_wp*h*dS,focc,pminus,wminus)
    dP2 = (pplus-pminus)/(h)
    dW2 = (wplus-wminus)/(h)
    dP_fd = (4.0_wp*dP2-dP1)/3.0_wp
    dW_fd = (4.0_wp*dW2-dW1)/3.0_wp

    call check(error,maxval(abs(dP_an-dP_fd)),0.0_wp,thr=thr, &
       & message="density_response_r does not match generalized-eigenproblem FD")
    if (allocated(error)) then
      print '("  max dP diff:",es12.4)',maxval(abs(dP_an-dP_fd))
      return
    end if
    call check(error,maxval(abs(dW_an-dW_fd)),0.0_wp,thr=thr, &
       & message="wdensity_response_r does not match generalized-eigenproblem FD")
    if (allocated(error)) print '("  max dW diff:",es12.4)',maxval(abs(dW_an-dW_fd))
  end subroutine test_metric_fd

  subroutine fill_sym(a,p,q)
    !*****************************************************************
    !* Deterministic symmetric matrix.
    !*****************************************************************
    real(wp),intent(out) :: a(:,:)
    real(wp),intent(in) :: p,q
    integer :: i,j
    do j = 1,size(a,2)
      do i = 1,size(a,1)
        a(i,j) = sin(p*i+q*j)+sin(p*j+q*i)
      end do
    end do
  end subroutine fill_sym

  subroutine gen_eig(H,S,C,e)
    !*****************************************************************
    !* Generalized symmetric eigenproblem H C = S C e (LAPACK dsygv, itype 1);
    !* C normalized so C^T S C = I, eigenvalues ascending.
    !*****************************************************************
    real(wp),intent(in) :: H(:,:),S(:,:)
    real(wp),intent(out) :: C(:,:),e(:)
    real(wp),allocatable :: A(:,:),B(:,:),work(:)
    real(wp) :: wq(1)
    integer :: n,info,lwork
    external :: dsygv
    n = size(H,1)
    allocate (A(n,n),B(n,n))
    A = H; B = S
    call dsygv(1,'V','U',n,A,n,B,n,e,wq,-1,info)
    lwork = max(1,nint(wq(1)))
    allocate (work(lwork))
    call dsygv(1,'V','U',n,A,n,B,n,e,work,lwork,info)
    C = A
  end subroutine gen_eig

  subroutine pw_at(H,S,focc,P,W)
    !*****************************************************************
    !* Physical P = 2 sum_i f_i C_i C_i^T and W = 2 sum_i f_i e_i C_i C_i^T from a
    !* generalized-eigenproblem solve.
    !*****************************************************************
    real(wp),intent(in) :: H(:,:),S(:,:),focc(:)
    real(wp),intent(out) :: P(:,:),W(:,:)
    real(wp),allocatable :: C(:,:),e(:)
    integer :: n,i
    n = size(H,1)
    allocate (C(n,n),e(n))
    call gen_eig(H,S,C,e)
    P = 0.0_wp; W = 0.0_wp
    do i = 1,n
      P = P+2.0_wp*focc(i)*outer(C(:,i),C(:,i))
      W = W+2.0_wp*focc(i)*e(i)*outer(C(:,i),C(:,i))
    end do
  end subroutine pw_at

  function outer(u,v) result(m)
    !*****************************************************************
    !* Outer product m(i,j) = u(i)*v(j).
    !*****************************************************************
    real(wp),intent(in) :: u(:),v(:)
    real(wp) :: m(size(u),size(v))
    integer :: i,j
    do j = 1,size(v)
      do i = 1,size(u)
        m(i,j) = u(i)*v(j)
      end do
    end do
  end function outer

  subroutine s_hess_atom(mol,bas,trans,cutoff,iA,iB,d2S)
    !*****************************************************************
    !* Analytic d2S/dR_(c,iA) dR_(d,iB) = (nao,nao,3,3) from overlap_hess_cgto; a
    !* block (iat,jat) contributes sigmaA*sigmaB*T, sigma = +1 on iat, -1 on jat.
    !*****************************************************************
    use tblite_basis_type,only:basis_type
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: trans(:,:),cutoff
    integer,intent(in) :: iA,iB
    real(wp),intent(out) :: d2S(:,:,:,:)
    integer :: iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj,c,d
    real(wp) :: r2,vec(3),cutoff2,sA,sB
    real(wp),allocatable :: d2tmp(:,:,:,:)

    d2S(:,:,:,:) = 0.0_wp
    cutoff2 = cutoff**2
    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,mol%nat
        if (iat == jat) cycle
        sA = 0.0_wp; if (iat == iA) sA = 1.0_wp; if (jat == iA) sA = -1.0_wp
        sB = 0.0_wp; if (iat == iB) sB = 1.0_wp; if (jat == iB) sB = -1.0_wp
        if (sA == 0.0_wp .or. sB == 0.0_wp) cycle
        jzp = mol%id(jat); js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(vec**2)
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              if (allocated(d2tmp)) deallocate (d2tmp)
              allocate (d2tmp(3,3,nj,ni))
              call overlap_hess_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
                 & r2,vec,bas%intcut,d2tmp)
              do iao = 1,ni
                do jao = 1,nj
                  do d = 1,3
                    do c = 1,3
                      d2S(jj+jao,ii+iao,c,d) = d2S(jj+jao,ii+iao,c,d) &
                         & +sA*sB*d2tmp(c,d,jao,iao)
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine s_hess_atom

  subroutine overlap_deriv_atom(mol,bas,trans,cutoff,iatB,dS)
    !***********************************************************************
    !* Reference plain-overlap derivative dS(nao,nao,c) = dS/dR_(c,iatB), built
    !* from overlap_grad_cgto blocks: + for iat==iatB, - for jat==iatB.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: trans(:,:)
    real(wp),intent(in) :: cutoff
    integer,intent(in) :: iatB
    real(wp),intent(out) :: dS(:,:,:)

    integer :: iat,jat,izp,jzp,itr,is,js
    integer :: ish,jsh,ii,jj,iao,jao,ni,nj,c
    real(wp) :: r2,vec(3),cutoff2,sgn
    real(wp),allocatable :: stmp(:,:),dtmp(:,:,:)

    dS(:,:,:) = 0.0_wp
    cutoff2 = cutoff**2

    do iat = 1,mol%nat
      izp = mol%id(iat)
      is = bas%ish_at(iat)
      do jat = 1,mol%nat
        !>-- only blocks with exactly one centre on B have a nonzero derivative
        if (iat == jat) cycle
        if (iat /= iatB .and. jat /= iatB) cycle
        sgn = 0.0_wp
        if (iat == iatB) sgn = 1.0_wp
        if (jat == iatB) sgn = -1.0_wp
        jzp = mol%id(jat)
        js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = vec(1)**2+vec(2)**2+vec(3)**2
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish)
            ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh)
              nj = msao(bas%cgto(jsh,jzp)%ang)
              !>-- exact-shell scratch (leading dim nj) for the kernel writes
              if (allocated(stmp)) deallocate (stmp)
              if (allocated(dtmp)) deallocate (dtmp)
              allocate (stmp(nj,ni),dtmp(3,nj,ni))
              call overlap_grad_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
                 & r2,vec,bas%intcut,stmp,dtmp)
              do iao = 1,ni
                do jao = 1,nj
                  do c = 1,3
                    dS(jj+jao,ii+iao,c) = dS(jj+jao,ii+iao,c) &
                       & +sgn*dtmp(c,jao,iao)
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do

  end subroutine overlap_deriv_atom

  subroutine test_overlap_hess_gfn2(error)
    !*****************************************************************
    !* Second-derivative overlap kernel vs central FD of overlap_deriv_atom, GFN2 water.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(xtb_calculator) :: calc
    real(wp),allocatable :: lattr(:,:),d2S(:,:,:,:),dSp(:,:,:),dSm(:,:,:)
    real(wp) :: cutoff,maxdiff,dif
    integer :: nao,nat,iA,iB,c,d
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nao = calc%bas%nao; nat = mol%nat
    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    allocate (d2S(nao,nao,3,3),dSp(nao,nao,3),dSm(nao,nao,3))

    maxdiff = 0.0_wp
    do iA = 1,nat
      do iB = 1,nat
        call s_hess_atom(mol,calc%bas,lattr,cutoff,iA,iB,d2S)
        do d = 1,3
          mtmp = mol; mtmp%xyz(d,iB) = mol%xyz(d,iB)+h
          call overlap_deriv_atom(mtmp,calc%bas,lattr,cutoff,iA,dSp)
          mtmp = mol; mtmp%xyz(d,iB) = mol%xyz(d,iB)-h
          call overlap_deriv_atom(mtmp,calc%bas,lattr,cutoff,iA,dSm)
          do c = 1,3
            dif = maxval(abs(d2S(:,:,c,d)-(dSp(:,:,c)-dSm(:,:,c))/(2.0_wp*h)))
            maxdiff = max(maxdiff,dif)
          end do
        end do
      end do
    end do

    print '("  max|d2S_analytic - FD dS| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"overlap Hessian kernel does not match FD of overlap_deriv_atom")
    end if
  end subroutine test_overlap_hess_gfn2

  subroutine shpolyS_deriv_atom(mol,bas,shpoly,rad,trans,cutoff,iA,dfS)
    !*****************************************************************
    !* Analytic d(shpoly*S)/dR_(c,iA) = (nao,nao,3), the FD reference below.
    !*****************************************************************
    use tblite_basis_type,only:basis_type
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: shpoly(:,:),rad(:),trans(:,:),cutoff
    integer,intent(in) :: iA
    real(wp),intent(out) :: dfS(:,:,:)
    integer :: iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj,c
    real(wp) :: r2,vec(3),cutoff2,sA
    real(wp),allocatable :: d2tmp(:,:,:,:),ftmp(:,:),dftmp(:,:,:)

    dfS(:,:,:) = 0.0_wp
    cutoff2 = cutoff**2
    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,mol%nat
        if (iat == jat) cycle
        sA = 0.0_wp; if (iat == iA) sA = 1.0_wp; if (jat == iA) sA = -1.0_wp
        if (sA == 0.0_wp) cycle
        jzp = mol%id(jat); js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(vec**2)
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              if (allocated(d2tmp)) deallocate (d2tmp,ftmp,dftmp)
              allocate (d2tmp(3,3,nj,ni),ftmp(nj,ni),dftmp(3,nj,ni))
              call shpoly_overlap_hess_cgto(bas%cgto(jsh,jzp), &
                 & bas%cgto(ish,izp),&
                 & r2,vec,bas%intcut,shpoly(ish,izp),shpoly(jsh,jzp), &
                 & rad(izp)+rad(jzp),d2tmp,ftmp,dftmp)
              do iao = 1,ni
                do jao = 1,nj
                  do c = 1,3
                    dfS(jj+jao,ii+iao,c) = dfS(jj+jao,ii+iao,c)+sA*dftmp(c,jao,iao)
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine shpolyS_deriv_atom

  subroutine shpolyS_hess_atom(mol,bas,shpoly,rad,trans,cutoff,iA,iB,d2fS)
    !*****************************************************************
    !* Analytic d2(shpoly*S)/dR_(c,iA) dR_(d,iB) = (nao,nao,3,3), scattered sigmaA*sigmaB*T.
    !*****************************************************************
    use tblite_basis_type,only:basis_type
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: shpoly(:,:),rad(:),trans(:,:),cutoff
    integer,intent(in) :: iA,iB
    real(wp),intent(out) :: d2fS(:,:,:,:)
    integer :: iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj,c,d
    real(wp) :: r2,vec(3),cutoff2,sA,sB
    real(wp),allocatable :: d2tmp(:,:,:,:)

    d2fS(:,:,:,:) = 0.0_wp
    cutoff2 = cutoff**2
    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,mol%nat
        if (iat == jat) cycle
        sA = 0.0_wp; if (iat == iA) sA = 1.0_wp; if (jat == iA) sA = -1.0_wp
        sB = 0.0_wp; if (iat == iB) sB = 1.0_wp; if (jat == iB) sB = -1.0_wp
        if (sA == 0.0_wp .or. sB == 0.0_wp) cycle
        jzp = mol%id(jat); js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(vec**2)
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              if (allocated(d2tmp)) deallocate (d2tmp)
              allocate (d2tmp(3,3,nj,ni))
              call shpoly_overlap_hess_cgto(bas%cgto(jsh,jzp), &
                 & bas%cgto(ish,izp),&
                 & r2,vec,bas%intcut,shpoly(ish,izp),shpoly(jsh,jzp), &
                 & rad(izp)+rad(jzp),d2tmp)
              do iao = 1,ni
                do jao = 1,nj
                  do d = 1,3
                    do c = 1,3
                      d2fS(jj+jao,ii+iao,c,d) = d2fS(jj+jao,ii+iao,c,d) &
                         & +sA*sB*d2tmp(c,d,jao,iao)
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end subroutine shpolyS_hess_atom

  subroutine test_shpoly_overlap_hess_gfn2(error)
    !*****************************************************************
    !* Shpoly-scaled overlap Hessian vs central FD of its own analytic first derivative.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(xtb_calculator) :: calc
    real(wp),allocatable :: lattr(:,:),d2fS(:,:,:,:),dfSp(:,:,:),dfSm(:,:,:)
    real(wp) :: cutoff,maxdiff,dif
    integer :: nao,nat,iA,iB,c,d
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nao = calc%bas%nao; nat = mol%nat
    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    allocate (d2fS(nao,nao,3,3),dfSp(nao,nao,3),dfSm(nao,nao,3))

    maxdiff = 0.0_wp
    do iA = 1,nat
      do iB = 1,nat
        call shpolyS_hess_atom(mol,calc%bas,calc%h0%shpoly,calc%h0%rad, &
           & lattr,cutoff,iA,iB,d2fS)
        do d = 1,3
          mtmp = mol; mtmp%xyz(d,iB) = mol%xyz(d,iB)+h
          call shpolyS_deriv_atom(mtmp,calc%bas,calc%h0%shpoly,calc%h0%rad, &
             & lattr,cutoff,iA,dfSp)
          mtmp = mol; mtmp%xyz(d,iB) = mol%xyz(d,iB)-h
          call shpolyS_deriv_atom(mtmp,calc%bas,calc%h0%shpoly,calc%h0%rad, &
             & lattr,cutoff,iA,dfSm)
          do c = 1,3
            dif = maxval(abs(d2fS(:,:,c,d)-(dfSp(:,:,c)-dfSm(:,:,c))/(2.0_wp*h)))
            maxdiff = max(maxdiff,dif)
          end do
        end do
      end do
    end do

    print '("  max|d2(shpoly*S)_analytic - FD d(shpoly*S)| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"shpoly-scaled overlap Hessian does not match FD of its gradient")
    end if
  end subroutine test_shpoly_overlap_hess_gfn2

  subroutine test_cn_hessian_gfn2_dexp(error)
    !*****************************************************************
    !* dexp branch of cn_weighted_hessian vs central FD of the weighted CN gradient, water.
    !*****************************************************************
    use tblitex_hessian_cn,only:cn_weighted_hessian
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(xtb_calculator) :: calc
    real(wp),allocatable :: w(:),hana(:,:),hnum(:,:)
    real(wp) :: maxdiff
    integer :: nat,ndof,ib,iatB,ic,k
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat; ndof = 3*nat
    allocate (w(nat))
    do k = 1,nat
      w(k) = 0.3_wp+0.4_wp*real(k,wp)-0.2_wp*real(mod(k,2),wp)
    end do

    allocate (hana(ndof,ndof),hnum(ndof,ndof),source=0.0_wp)
    call cn_weighted_hessian(mol,calc%coulomb%aes2%ncoord,w,hana,error)
    if (allocated(error)) return
    hana = 0.5_wp*(hana+transpose(hana))

    block
      real(wp),allocatable :: gp(:,:),gm(:,:)
      allocate (gp(3,nat),gm(3,nat))
      do ib = 1,ndof
        iatB = (ib-1)/3+1; ic = mod(ib-1,3)+1
        mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)+h
        call wcn_grad(calc%coulomb%aes2%ncoord,mtmp,w,gp)
        mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)-h
        call wcn_grad(calc%coulomb%aes2%ncoord,mtmp,w,gm)
        hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end block
    hnum = 0.5_wp*(hnum+transpose(hnum))

    maxdiff = maxval(abs(hana-hnum))
    print '("  max|dexp CN-hess - FD grad| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"dexp CN Hessian does not match FD of the weighted CN gradient")
    end if
  end subroutine test_cn_hessian_gfn2_dexp

  subroutine test_band_geom_hess_gfn0(error)
    !*****************************************************************
    !* GFN0 EHT band Hessian at frozen SE vs central FD of get_hamiltonian_gradient_gfn0.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    type(potential_type) :: potzero
    type(adjacency_list) :: listp
    real(wp),allocatable :: lattr(:,:),cn(:),selfenergy(:),dsedcn0(:),dsedq0(:)
    real(wp),allocatable :: W0(:,:),W0m(:,:,:),hana(:,:),hnum(:,:)
    real(wp),allocatable :: gradp(:,:),gradm(:,:),dEdcn(:),dEdq(:)
    real(wp) :: energy,maxdiff,sig(3,3),fe
    integer :: nao,nat,nsh,ndof,ib,iatB,ic,i,mu,nu
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat; nao = calc%bas%nao; nsh = calc%bas%nsh; ndof = 3*nat
    call new_wavefunction(wfn,nat,nsh,nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    call get_lattice_points(mol%periodic,mol%lattice,get_cutoff(calc%bas),lattr)
    !>-- R0 self-energies (CN + q_EEQ from wfn) frozen for the geometric block
    allocate (cn(nat)); call calc%ncoord%get_cn(mol,cn)
    allocate (selfenergy(nsh),dsedcn0(nsh),dsedq0(nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=wfn%qat(:,1),selfenergy=selfenergy)
    !>-- energy-weighted density W0 = 2 sum_i f_i e_i C_i C_i^T
    allocate (W0(nao,nao),source=0.0_wp)
    do i = 1,nao
      fe = 2.0_wp*wfn%focc(i,1)*wfn%emo(i,1)
      if (abs(fe) < 1.0e-14_wp) cycle
      do nu = 1,nao
        do mu = 1,nao
          W0(mu,nu) = W0(mu,nu)+fe*wfn%coeff(mu,i,1)*wfn%coeff(nu,i,1)
        end do
      end do
    end do

    !>-- closed-form geometric band block
    allocate (hana(ndof,ndof),source=0.0_wp)
    call gfn0_band_geom_hessian(mol,calc%bas,calc%h0,selfenergy, &
       & wfn%density(:,:,1),W0,lattr,get_cutoff(calc%bas),hana)
    hana = 0.5_wp*(hana+transpose(hana))

    !>-- FD of the frozen-SE direct band gradient
    allocate (W0m(nao,nao,1)); W0m(:,:,1) = W0
    allocate (hnum(ndof,ndof),gradp(3,nat),gradm(3,nat),dEdcn(nat),dEdq(nat))
    call new_potential(potzero,mol,calc%bas,1); call potzero%reset
    do ib = 1,ndof
      iatB = (ib-1)/3+1; ic = mod(ib-1,3)+1
      mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)+h
      call new_adjacency_list(listp,mtmp,lattr,get_cutoff(calc%bas))
      gradp = 0.0_wp
      call get_hamiltonian_gradient_gfn0(mtmp,lattr,listp,calc%bas,calc%h0, &
         & selfenergy,dsedcn0,dsedq0,potzero,wfn%density,W0m,dEdcn,dEdq,gradp,sig)
      mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)-h
      call new_adjacency_list(listp,mtmp,lattr,get_cutoff(calc%bas))
      gradm = 0.0_wp
      call get_hamiltonian_gradient_gfn0(mtmp,lattr,listp,calc%bas,calc%h0, &
         & selfenergy,dsedcn0,dsedq0,potzero,wfn%density,W0m,dEdcn,dEdq,gradm,sig)
      hnum(:,ib) = reshape((gradp-gradm)/(2.0_wp*h),[ndof])
    end do
    hnum = 0.5_wp*(hnum+transpose(hnum))

    maxdiff = maxval(abs(hana-hnum))
    print '("  max|band-geom-hess - FD band grad| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 band geometric Hessian does not match FD of the frozen-SE band gradient")
    end if
  end subroutine test_band_geom_hess_gfn0

  subroutine test_band_split_gfn0(error)
    !*****************************************************************
    !* Piece-2 split gate (GFN0 EHT band): closed form (detail%band) vs Route-B, ammonia.
    !* The residual is the FD truncation of the toggled block at the GFN0
    !* frozen-gradient step (1e-3), as in the GFN0 split gates that follow.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 1.0e-5_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.,band=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 band max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form EHT band Hessian disagrees with Route-B piece 2")
    end if
  end subroutine test_band_split_gfn0

  subroutine test_h0_deriv_gfn0(error)
    !*****************************************************************
    !* Closed-form GFN0 dH0/dS vs central FD of gfn0_h0_overlap, water and ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call h0_deriv_check(h2o_num,h2o_xyz,error)
    if (allocated(error)) return
    call h0_deriv_check(nh3_num,nh3_xyz,error)
  end subroutine test_h0_deriv_gfn0

  subroutine h0_deriv_check(num,xyz,error)
    !*****************************************************************
    !* Closed-form dH0/dS vs central FD of gfn0_h0_overlap for one molecule.
    !*****************************************************************
    integer,intent(in) :: num(:)
    real(wp),intent(in) :: xyz(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: lattr(:,:),cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: qat(:),qloc(:),dqdr(:,:,:),dqdL(:,:,:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:),bmat(:,:)
    real(wp),allocatable :: sbase(:,:),h0base(:,:),dH0a(:,:,:),dSa(:,:,:)
    real(wp),allocatable :: h0p(:,:),s0p(:,:),h0m(:,:),s0m(:,:)
    real(wp),allocatable :: dH0fd(:,:),dSfd(:,:)
    real(wp) :: energy,cutoff,maxh,maxs
    integer :: nat,nao,nsh,iatB,ic
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,num,xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat; nao = calc%bas%nao; nsh = calc%bas%nsh
    call new_wavefunction(wfn,nat,nsh,nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)

    !>-- CN and its Jacobian, EEQ charges and dqdr (the piece-1 chains)
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    allocate (qat(nat),qloc(nat),dqdr(3,nat,nat),dqdL(3,3,nat),source=0.0_wp)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error,chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL,qvec=qat,dqdr=dqdr,dqdL=dqdL)
    if (allocated(error)) return

    allocate (selfenergy(nsh),dsedcn(nsh),dsedq(nsh))
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)

    !>-- base overlap and the half-scaled overlap B (SE-chain coefficient)
    allocate (h0base(nao,nao),sbase(nao,nao),bmat(nao,nao))
    call gfn0_h0_overlap(mol,calc,lattr,cutoff,h0base,sbase,error)
    if (allocated(error)) return
    call gfn0_halfscaled_overlap(mol,calc%bas,calc%h0,sbase,cutoff,bmat)

    allocate (dH0a(nao,nao,3),dSa(nao,nao,3))
    allocate (h0p(nao,nao),s0p(nao,nao),h0m(nao,nao),s0m(nao,nao))
    allocate (dH0fd(nao,nao),dSfd(nao,nao))

    maxh = 0.0_wp; maxs = 0.0_wp
    do iatB = 1,nat
      call gfn0_h0_deriv_atom(mol,calc%bas,calc%h0,bmat,selfenergy,dsedcn, &
         & dsedq,dcndr,dqdr,lattr,cutoff,iatB,dH0a,dSa)
      do ic = 1,3
        mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)+h
        call gfn0_h0_overlap(mtmp,calc,lattr,cutoff,h0p,s0p,error)
        if (allocated(error)) return
        mtmp = mol; mtmp%xyz(ic,iatB) = mol%xyz(ic,iatB)-h
        call gfn0_h0_overlap(mtmp,calc,lattr,cutoff,h0m,s0m,error)
        if (allocated(error)) return
        dH0fd = (h0p-h0m)/(2.0_wp*h)
        dSfd = (s0p-s0m)/(2.0_wp*h)
        maxh = max(maxh,maxval(abs(dH0a(:,:,ic)-dH0fd)))
        maxs = max(maxs,maxval(abs(dSa(:,:,ic)-dSfd)))
      end do
    end do

    print '("  GFN0 closed dH0 vs FD =",es12.4,"  dS vs FD =",es12.4)',maxh,maxs
    if (maxh > thr .or. maxs > thr) then
      call test_failed(error,"GFN0 closed-form dH0/dS does not match FD of gfn0_h0_overlap")
    end if
  end subroutine h0_deriv_check

  subroutine test_response_split_gfn0(error)
    !*****************************************************************
    !* Piece-1 split gate: the closed band response (detail%response) vs Route-B, ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 1.0e-5_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.,response=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 response max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form band response disagrees with Route-B piece 1")
    end if
  end subroutine test_response_split_gfn0

  subroutine repulsion_hess_check(rep,mol,error)
    !*****************************************************************
    !* Closed-form repulsion Hessian vs central FD of tblite's get_engrad; column
    !* ib = 3*(iat-1)+ic is d(gradient)/dR_(ic,iat). GFN1/GFN2 and GFN0.
    !*****************************************************************
    class(tb_repulsion),intent(in) :: rep
    type(structure_type),intent(in) :: mol
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mtmp
    type(container_cache) :: cache
    real(wp),allocatable :: hess(:,:),hnum(:,:),gp(:,:),gm(:,:),en(:)
    real(wp) :: sig(3,3),maxdiff
    integer :: ndof,nat,iatB,c,ib
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    nat = mol%nat
    ndof = 3*nat
    allocate (hess(ndof,ndof),source=0.0_wp)
    call repulsion_hessian(rep,mol,hess)

    allocate (hnum(ndof,ndof),gp(3,nat),gm(3,nat),en(nat))
    do iatB = 1,nat
      do c = 1,3
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
        gp = 0.0_wp; en = 0.0_wp; sig = 0.0_wp
        call rep%get_engrad(mtmp,cache,en,gp,sig)
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
        gm = 0.0_wp; en = 0.0_wp; sig = 0.0_wp
        call rep%get_engrad(mtmp,cache,en,gm,sig)
        ib = 3*(iatB-1)+c
        hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    maxdiff = maxval(abs(hess-hnum))
    print '("  max |H_rep - FD grad| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"repulsion Hessian does not match FD of the repulsion gradient")
    end if
  end subroutine repulsion_hess_check

  subroutine test_repulsion_hessian_gfn1(error)
    !*****************************************************************
    !* Repulsion Hessian check on the GFN1 repulsion container, ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(xtb_calculator) :: calc

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return
    associate (rep => calc%repulsion)
      call repulsion_hess_check(rep,mol,error)
    end associate
  end subroutine test_repulsion_hessian_gfn1

  subroutine test_repulsion_hessian_gfn0(error)
    !*****************************************************************
    !* Repulsion Hessian check on the GFN0 repulsion container, water.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call repulsion_hess_check(calc%repulsion,mol,error)
  end subroutine test_repulsion_hessian_gfn0

  subroutine test_repulsion_split_gfn0(error)
    !*****************************************************************
    !* Piece-2 split gate (GFN0 repulsion, EN-dependent alpha): closed form vs Route-B.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 5.0e-5_wp

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(srb=.true.,dispersion=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form repulsion split disagrees with Route-B piece 2")
    end if
  end subroutine test_repulsion_split_gfn0

  subroutine test_srb_hessian_gfn0(error)
    !*****************************************************************
    !* Closed-form SRB Hessian (direct block + CN chain) vs central FD of tblite's
    !* SRB gradient with cn/dcndr recomputed. HCN has one eligible C-N pair.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: hana(:,:),hnum(:,:),cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: gp(:,:),gm(:,:),en(:)
    real(wp) :: sig(3,3),maxdiff
    integer :: nat,ndof,iatB,c,ib
    real(wp),parameter :: h = 5.0e-5_wp, thr = 1.0e-5_wp

    call new(mol,hcn_num,hcn_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    if (.not.allocated(calc%srb)) then
      call test_failed(error,"GFN0 calculator has no SRB container")
      return
    end if
    nat = mol%nat
    ndof = 3*nat
    allocate (hana(ndof,ndof),source=0.0_wp)
    call srb_hessian(calc%srb,mol,calc%ncoord,hana,error)
    if (allocated(error)) return

    allocate (hnum(ndof,ndof),gp(3,nat),gm(3,nat),en(nat))
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    do iatB = 1,nat
      do c = 1,3
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
        call calc%ncoord%get_cn(mtmp,cn,dcndr,dcndL)
        gp = 0.0_wp; en = 0.0_wp; sig = 0.0_wp
        call calc%srb%get_engrad(mtmp,cn,dcndr,dcndL,en,gp,sig)
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
        call calc%ncoord%get_cn(mtmp,cn,dcndr,dcndL)
        gm = 0.0_wp; en = 0.0_wp; sig = 0.0_wp
        call calc%srb%get_engrad(mtmp,cn,dcndr,dcndL,en,gm,sig)
        ib = 3*(iatB-1)+c
        hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    maxdiff = maxval(abs(hana-hnum))
    print '("  max|SRB-hess - FD grad| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"SRB Hessian does not match FD of the SRB gradient")
    end if
  end subroutine test_srb_hessian_gfn0

  subroutine test_eeq2019_charge_hessian(error)
    !*****************************************************************
    !* Closed-form EEQ2019 weighted charge Hessian vs central FD of the library dqdr,
    !* ammonia. The weights are the atomic numbers, so the sum cannot come out
    !* accidentally near zero.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: w(:),hana(:,:),hnum(:,:)
    real(wp),allocatable :: qp(:),qm(:),dqp(:,:,:),dqm(:,:,:),dqL(:,:,:),gp(:,:),gm(:,:)
    real(wp) :: maxdiff
    integer :: nat,ndof,iatB,c,ib,k
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat
    ndof = 3*nat
    allocate (w(nat))
    w = real(mol%num(mol%id(:)),wp)
    allocate (hana(ndof,ndof),source=0.0_wp)
    allocate (hnum(ndof,ndof))
    allocate (qp(nat),qm(nat),dqp(3,nat,nat),dqm(3,nat,nat),dqL(3,3,nat))
    allocate (gp(3,nat),gm(3,nat))

    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call eeq2019_weighted_charge_hessian(disp%model%mchrg,mol,w,hana,error)
      if (allocated(error)) return
      do iatB = 1,nat
        do c = 1,3
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
          call get_charges(disp%model%mchrg,mtmp,error,qp,dqp,dqL)
          if (allocated(error)) return
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
          call get_charges(disp%model%mchrg,mtmp,error,qm,dqm,dqL)
          if (allocated(error)) return
          gp = 0.0_wp; gm = 0.0_wp
          do k = 1,nat
            gp = gp+dqp(:,:,k)*w(k)
            gm = gm+dqm(:,:,k)*w(k)
          end do
          ib = 3*(iatB-1)+c
          hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
        end do
      end do
    class default
      call test_failed(error,"GFN0 dispersion is not a d4_dispersion")
      return
    end select

    hana = 0.5_wp*(hana+transpose(hana))
    hnum = 0.5_wp*(hnum+transpose(hnum))
    maxdiff = maxval(abs(hana-hnum))
    print '("  max|EEQ2019-chargehess - FD dqdr| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"EEQ2019 charge Hessian does not match FD of dqdr")
    end if
  end subroutine test_eeq2019_charge_hessian

  subroutine test_ies_energy_hessian_gfn0(error)
    !*****************************************************************
    !* Closed-form EEQ IES energy Hessian (adjoint 1/2 q^T d2J q - (d2b)^T q -
    !* rho^T S rho) vs central FD of mc_eeq%solve's analytic IES gradient.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call ies_energy_hess_check(h2o_num,h2o_xyz,error)
    if (allocated(error)) return
    call ies_energy_hess_check(nh3_num,nh3_xyz,error)
  end subroutine test_ies_energy_hessian_gfn0

  subroutine ies_energy_hess_check(num,xyz,error)
    !*****************************************************************
    !* Build the GFN0 IES EEQ model (cn_exp=7.5 so the model CN matches calc%ncoord)
    !* and difference mc_eeq%solve's analytic IES gradient over every nuclear DOF.
    !*****************************************************************
    integer,intent(in) :: num(:)
    real(wp),intent(in) :: xyz(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: hana(:,:),hnum(:,:)
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),qloc(:),eies(:)
    real(wp),allocatable :: gp(:,:),gm(:,:)
    real(wp) :: maxdiff,sig(3,3)
    integer :: nat,ndof,iatB,c,ib
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,num,xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat; ndof = 3*nat
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn, &
       & cn_exp=7.5_wp)
    if (allocated(error)) return

    allocate (hana(ndof,ndof),source=0.0_wp)
    call eeq2019_ies_energy_hessian(mc_eeq,mol,mol%charge,hana,error)
    if (allocated(error)) return

    !>-- central FD of the analytic IES energy gradient (full CN + charge chain)
    allocate (hnum(ndof,ndof))
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    allocate (qloc(nat),eies(nat),gp(3,nat),gm(3,nat))
    do iatB = 1,nat
      do c = 1,3
        ib = 3*(iatB-1)+c
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
        call calc%ncoord%get_cn(mtmp,cn,dcndr,dcndL)
        gp = 0.0_wp; eies = 0.0_wp; sig = 0.0_wp; qloc = 0.0_wp
        call mc_eeq%solve(mtmp,error,cn,qloc,dcndr,dcndL, &
           & energy=eies,gradient=gp,sigma=sig)
        if (allocated(error)) return
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
        call calc%ncoord%get_cn(mtmp,cn,dcndr,dcndL)
        gm = 0.0_wp; eies = 0.0_wp; sig = 0.0_wp; qloc = 0.0_wp
        call mc_eeq%solve(mtmp,error,cn,qloc,dcndr,dcndL, &
           & energy=eies,gradient=gm,sigma=sig)
        if (allocated(error)) return
        hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    hana = 0.5_wp*(hana+transpose(hana))
    hnum = 0.5_wp*(hnum+transpose(hnum))
    maxdiff = maxval(abs(hana-hnum))
    print '("  max|EEQ-IES-enhess - FD IES grad| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"EEQ IES energy Hessian does not match FD of the IES gradient")
    end if
  end subroutine ies_energy_hess_check

  subroutine test_ies_split_gfn0(error)
    !*****************************************************************
    !* Piece-2 split gate (GFN0 EEQ IES): the closed adjoint energy Hessian vs Route-B.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 1.0e-5_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.,ies=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 IES max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form IES energy Hessian disagrees with Route-B piece 2")
    end if
  end subroutine test_ies_split_gfn0

  subroutine test_eeq2019_conservation(error)
    !*****************************************************************
    !* sum_K q_K is constant, so the w=1 EEQ2019 charge Hessian must vanish identically.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: w(:),hana(:,:)
    real(wp),parameter :: thr = 1.0e-8_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    allocate (w(mol%nat),source=1.0_wp)
    allocate (hana(3*mol%nat,3*mol%nat),source=0.0_wp)
    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call eeq2019_weighted_charge_hessian(disp%model%mchrg,mol,w,hana,error)
      if (allocated(error)) return
    class default
      call test_failed(error,"GFN0 dispersion is not a d4_dispersion")
      return
    end select
    print '("  EEQ2019 w=1 charge Hessian max|H| =",es12.4)',maxval(abs(hana))
    call check(error,maxval(abs(hana)),0.0_wp,thr=thr, &
       & message="w=1 EEQ2019 charge Hessian is not zero (charge non-conservation)")
  end subroutine test_eeq2019_conservation

  subroutine test_d4_disp_split_gfn0(error)
    !*****************************************************************
    !* Piece-2 split gate (GFN0 D4 dispersion): closed form vs Route-B, ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 1.0e-6_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 disp max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form D4 dispersion split disagrees with Route-B piece 2")
    end if
  end subroutine test_d4_disp_split_gfn0

  subroutine gfn0_disp_grad(disp,mol,calc,wfn,g)
    !*****************************************************************
    !* Full GFN0 D4 dispersion gradient (radial + CN + q_D4 chains), the FD oracle object.
    !*****************************************************************
    class(d4_dispersion),intent(in) :: disp
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(out) :: g(:,:)
    type(container_cache) :: dcache
    type(error_type),allocatable :: error
    real(wp),allocatable :: qd4(:),dqdrd4(:,:,:),dqdLd4(:,:,:),dEdq(:)
    real(wp) :: sig(3,3)
    integer :: nat
    nat = mol%nat
    allocate (qd4(nat),dqdrd4(3,nat,nat),dqdLd4(3,3,nat),dEdq(nat))
    call disp%update(mol,dcache)
    call get_charges(disp%model%mchrg,mol,error,qd4,dqdrd4,dqdLd4)
    wfn%qat(:,1) = qd4
    g = 0.0_wp; sig = 0.0_wp
    call get_dispersion_gradient_dEdq(disp,mol,dcache,wfn,g,sig,dEdq)
    call gemv(dqdrd4,dEdq,g,beta=1.0_wp)
  end subroutine gfn0_disp_grad

  subroutine test_d4_disp_hessian_gfn0(error)
    !*****************************************************************
    !* Closed-form GFN0 D4 dispersion Hessian vs central FD of the frozen disp gradient.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mtmp
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:),gp(:,:),gm(:,:)
    real(wp) :: maxdiff
    integer :: nat,ndof,iatB,c,ib
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat
    ndof = 3*nat
    call new_wavefunction(wfn,nat,calc%bas%nsh,calc%bas%nao,1,kt)
    allocate (hana(ndof,ndof),source=0.0_wp)
    allocate (hnum(ndof,ndof),gp(3,nat),gm(3,nat))

    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call d4_dispersion_hessian(disp,mol,hana,error)
      if (allocated(error)) return
      do iatB = 1,nat
        do c = 1,3
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
          call gfn0_disp_grad(disp,mtmp,calc,wfn,gp)
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
          call gfn0_disp_grad(disp,mtmp,calc,wfn,gm)
          ib = 3*(iatB-1)+c
          hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
        end do
      end do
    class default
      call test_failed(error,"GFN0 dispersion is not a d4_dispersion")
      return
    end select

    hana = 0.5_wp*(hana+transpose(hana))
    hnum = 0.5_wp*(hnum+transpose(hnum))
    maxdiff = maxval(abs(hana-hnum))
    print '("  max|D4-disp-hess - FD grad| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"D4 dispersion Hessian does not match FD of the dispersion gradient")
    end if
  end subroutine test_d4_disp_hessian_gfn0

  subroutine gfn2_disp2_grad(disp,mol,wfn,g)
    !*****************************************************************
    !* GFN2 two-body D4 gradient at FROZEN SCC charges; the s9 ATM term is excluded here.
    !*****************************************************************
    class(d4_dispersion),intent(in) :: disp
    type(structure_type),intent(in) :: mol
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(out) :: g(:,:)
    type(container_cache) :: dcache
    real(wp) :: sig(3,3)
    call disp%update(mol,dcache)
    g = 0.0_wp; sig = 0.0_wp
    call disp%get_gradient(mol,dcache,wfn,g,sig)
  end subroutine gfn2_disp2_grad

  subroutine test_d4_disp2_hessian_gfn2(error)
    !*****************************************************************
    !* Closed-form GFN2 two-body D4 Hessian (CN chains at frozen SCC charges,
    !* dq/dR=0) vs central FD of get_gradient, ammonia; ATM excluded on both sides.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol,mtmp
    type(xtb_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:),gp(:,:),gm(:,:)
    real(wp) :: energy,maxdiff
    integer :: nat,ndof,iatB,c,ib
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nat = mol%nat
    ndof = 3*nat
    call new_wavefunction(wfn,nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,5.0e-7_wp,energy,verbosity=0)
    allocate (hana(ndof,ndof),source=0.0_wp)
    allocate (hnum(ndof,ndof),gp(3,nat),gm(3,nat))

    select type (disp => calc%dispersion)
    type is (d4_dispersion)
      call d4_dispersion_hessian(disp,mol,hana,error,qfrozen=wfn%qat(:,1))
      if (allocated(error)) return
      do iatB = 1,nat
        do c = 1,3
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
          call gfn2_disp2_grad(disp,mtmp,wfn,gp)
          mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
          call gfn2_disp2_grad(disp,mtmp,wfn,gm)
          ib = 3*(iatB-1)+c
          hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
        end do
      end do
    class default
      call test_failed(error,"GFN2 dispersion is not a d4_dispersion")
      return
    end select

    hana = 0.5_wp*(hana+transpose(hana))
    hnum = 0.5_wp*(hnum+transpose(hnum))
    maxdiff = maxval(abs(hana-hnum))
    print '("  max|D4-2b-disp-hess - FD grad| =",es12.4," (max|H|=",es10.3,")")', &
       & maxdiff,maxval(abs(hana))
    if (maxdiff > thr) then
      call test_failed(error,"GFN2 two-body D4 dispersion Hessian does not match FD of get_gradient")
    end if
  end subroutine test_d4_disp2_hessian_gfn2

  subroutine test_srb_split_gfn0(error)
    !*****************************************************************
    !* Piece-2 split gate (GFN0 SRB): closed form (detail%srb) vs Route-B on HCN.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff
    integer :: ndof
    real(wp),parameter :: thr = 5.0e-5_wp

    call new(mol,hcn_num,hcn_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    ndof = 3*mol%nat
    allocate (hon(ndof,ndof),hoff(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error, &
       & detail=hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.))
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error, &
       & detail=hessian_closed_detail(repulsion=.true.,dispersion=.true.))
    if (allocated(error)) return

    maxdiff = maxval(abs(hon-hoff))
    print '("  GFN0 SRB max|H_closed - H_routeB| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"GFN0 closed-form SRB split disagrees with Route-B piece 2")
    end if
  end subroutine test_srb_split_gfn0

  subroutine wcn_grad(ncoord,mol,w,g)
    !*****************************************************************
    !* Weighted CN gradient g(:,K) = sum_A w_A dCN_A/dR_K, the FD oracle's object.
    !*****************************************************************
    class(ncoord_type),intent(in) :: ncoord
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: w(:)
    real(wp),intent(out) :: g(:,:)
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    integer :: iat,kat,nat
    nat = mol%nat
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call ncoord%get_cn(mol,cn,dcndr,dcndL)
    g(:,:) = 0.0_wp
    do iat = 1,nat
      do kat = 1,nat
        g(:,kat) = g(:,kat)+w(iat)*dcndr(:,kat,iat)
      end do
    end do
  end subroutine wcn_grad

  subroutine cn_hess_check(mol,ncoord,error)
    !*****************************************************************
    !* Closed-form weighted CN Hessian sum_K w_K d2CN_K/dR2 vs central FD of the
    !* weighted CN gradient; column ib = 3*(B-1)+c is d(weighted gradient)/dR_(c,B).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    class(ncoord_type),intent(in) :: ncoord
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mtmp
    real(wp),allocatable :: w(:),hana(:,:),hnum(:,:),gp(:,:),gm(:,:)
    real(wp) :: maxdiff
    integer :: nat,ndof,iatB,c,ib
    real(wp),parameter :: h = 1.0e-4_wp, thr = 5.0e-6_wp

    nat = mol%nat
    ndof = 3*nat
    allocate (w(nat))
    w = real(mol%num(mol%id(:)),wp)
    allocate (hana(ndof,ndof),source=0.0_wp)
    call cn_weighted_hessian(mol,ncoord,w,hana,error)
    if (allocated(error)) return

    allocate (hnum(ndof,ndof),gp(3,nat),gm(3,nat))
    do iatB = 1,nat
      do c = 1,3
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)+h
        call wcn_grad(ncoord,mtmp,w,gp)
        mtmp = mol; mtmp%xyz(c,iatB) = mol%xyz(c,iatB)-h
        call wcn_grad(ncoord,mtmp,w,gm)
        ib = 3*(iatB-1)+c
        hnum(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    maxdiff = maxval(abs(hana-hnum))
    print '("  max|CN-hess - FD wgrad| =",es12.4)',maxdiff
    if (maxdiff > thr) then
      call test_failed(error,"weighted CN Hessian does not match FD of the weighted CN gradient")
    end if
  end subroutine cn_hess_check

  subroutine test_cn_hessian_gfn1(error)
    !*****************************************************************
    !* Weighted CN Hessian check with the GFN1 coordination number, ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(xtb_calculator) :: calc

    call new(mol,nh3_num,nh3_xyz)
    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return
    call cn_hess_check(mol,calc%ncoord,error)
  end subroutine test_cn_hessian_gfn1

  subroutine test_cn_hessian_gfn0(error)
    !*****************************************************************
    !* Weighted CN Hessian check with the GFN0 coordination number, water.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc

    call new(mol,h2o_num,h2o_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call cn_hess_check(mol,calc%ncoord,error)
  end subroutine test_cn_hessian_gfn0

  subroutine gfn0_eeq_charges(mol,qat,dqdr,error)
    !*****************************************************************
    !* GFN0 plain-EEQ charge oracle (charge_provider): the EEQ path of gfn0_singlepoint.
    !*****************************************************************
    use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator
    use multicharge_model,only:eeq_model,new_eeq_model
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: qat(:)
    real(wp),intent(out) :: dqdr(:,:,:)
    type(error_type),allocatable,intent(out) :: error

    type(gfn0_calculator) :: calc
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),qloc(:),dqdL(:,:,:)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    allocate (cn(mol%nat),dcndr(3,mol%nat,mol%nat),dcndL(3,3,mol%nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    allocate (qloc(mol%nat),source=0.0_wp)
    allocate (dqdL(3,3,mol%nat),source=0.0_wp)
    call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL,qvec=qat,dqdr=dqdr,dqdL=dqdL)
  end subroutine gfn0_eeq_charges

  subroutine gfn0_wcharge_scalar(mol,w,f,error)
    !*****************************************************************
    !* Scalar f(R) = sum_K w_K q_K(R) from the GFN0 EEQ charges alone (no dqdr).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: w(:)
    real(wp),intent(out) :: f
    type(error_type),allocatable,intent(out) :: error
    real(wp),allocatable :: qat(:),dqdr(:,:,:)
    allocate (qat(mol%nat),dqdr(3,mol%nat,mol%nat))
    call gfn0_eeq_charges(mol,qat,dqdr,error)
    if (allocated(error)) return
    f = sum(w*qat)
  end subroutine gfn0_wcharge_scalar

  subroutine test_eeq_charge_conservation(error)
    !*****************************************************************
    !* Charge conservation is exact (sum_K q_K = Q_tot), so the w=1 weighted charge
    !* Hessian vanishes identically; the only floor is FD round-off (~1e-8).
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp),allocatable :: w(:),hessw(:,:)
    real(wp),parameter :: thr = 1.0e-7_wp

    call new(mol,nh3_num,nh3_xyz)
    allocate (w(mol%nat),source=1.0_wp)
    allocate (hessw(3*mol%nat,3*mol%nat))
    call eeq_weighted_charge_hessian(mol,gfn0_eeq_charges,w,hessw,error)
    if (allocated(error)) return
    call check(error,maxval(abs(hessw)),0.0_wp,thr=thr, &
       & message="w=1 EEQ charge Hessian is not zero (charge non-conservation)")
  end subroutine test_eeq_charge_conservation

  subroutine test_eeq_charge_hessian_fd(error)
    !*****************************************************************
    !* Magnitude/sign gate for the w-weighted second charge derivative: the module
    !* (FD of the analytic dqdr) vs a double central difference of f = sum_K w_K q_K
    !* from the charges alone, two schemes meeting at the double-FD floor (~3e-5
    !* rel, scales h^2). The conservation gate above is the tight check.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,mpp,mpm,mmp,mmm
    real(wp),allocatable :: w(:),hessw(:,:),href(:,:)
    real(wp) :: fpp,fpm,fmp,fmm,h
    integer :: nat,ndof,ia,ja,ca,cb,aa,ab
    real(wp),parameter :: thr = 1.0e-4_wp

    call new(mol,h2o_num,h2o_xyz)
    nat = mol%nat
    ndof = 3*nat
    allocate (w(nat))
    w = real(mol%num(mol%id(:)),wp)

    allocate (hessw(ndof,ndof))
    call eeq_weighted_charge_hessian(mol,gfn0_eeq_charges,w,hessw,error,step=2.0e-4_wp)
    if (allocated(error)) return

    !>-- independent oracle: double central FD of f = sum_K w_K q_K
    h = 1.0e-3_wp
    allocate (href(ndof,ndof))
    do ia = 1,nat
      do ca = 1,3
        aa = 3*(ia-1)+ca
        do ja = 1,nat
          do cb = 1,3
            ab = 3*(ja-1)+cb
            mpp = mol; mpp%xyz(ca,ia) = mpp%xyz(ca,ia)+h; mpp%xyz(cb,ja) = mpp%xyz(cb,ja)+h
            mpm = mol; mpm%xyz(ca,ia) = mpm%xyz(ca,ia)+h; mpm%xyz(cb,ja) = mpm%xyz(cb,ja)-h
            mmp = mol; mmp%xyz(ca,ia) = mmp%xyz(ca,ia)-h; mmp%xyz(cb,ja) = mmp%xyz(cb,ja)+h
            mmm = mol; mmm%xyz(ca,ia) = mmm%xyz(ca,ia)-h; mmm%xyz(cb,ja) = mmm%xyz(cb,ja)-h
            call gfn0_wcharge_scalar(mpp,w,fpp,error); if (allocated(error)) return
            call gfn0_wcharge_scalar(mpm,w,fpm,error); if (allocated(error)) return
            call gfn0_wcharge_scalar(mmp,w,fmp,error); if (allocated(error)) return
            call gfn0_wcharge_scalar(mmm,w,fmm,error); if (allocated(error)) return
            href(aa,ab) = (fpp-fpm-fmp+fmm)/(4.0_wp*h*h)
          end do
        end do
      end do
    end do

    print '("  |hessw| max=",es12.4,"  |ref| max=",es12.4,"  |diff| max=",es12.4)', &
       & maxval(abs(hessw)),maxval(abs(href)),maxval(abs(hessw-href))
    call check(error,maxval(abs(hessw-href)),0.0_wp,thr=thr, &
       & message="EEQ charge Hessian disagrees with double-FD of the charges")
  end subroutine test_eeq_charge_hessian_fd

  subroutine gfn0_grad(mol,energy,gradient,error)
    !*****************************************************************
    !* GFN0 analytic gradient oracle (gradient_provider interface).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: energy
    real(wp),intent(out) :: gradient(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: sigma(3,3)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
  end subroutine gfn0_grad

  subroutine test_gfn0_hessian_h2o(error)
    !*****************************************************************
    !* GFN0 Route-B Hessian vs FD of the analytic gradient, water. GFN0 is non-SCF,
    !* so the numeric oracle carries no SCF noise.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(context_type) :: ctx
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:)
    real(wp) :: energy
    integer :: ndof
    real(wp),parameter :: thr = 5.0e-5_wp

    call new(mol,h2o_num,h2o_xyz)
    ndof = 3*mol%nat
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    allocate (hana(ndof,ndof),hnum(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hana,error,closed_form=.false.)
    if (allocated(error)) return
    call hessian_numeric(mol,gfn0_grad,hnum,error)
    if (allocated(error)) return

    print '("  GFN0 water  max|ana-num|=",es12.4)',maxval(abs(hana-hnum))
    call check(error,maxval(abs(hana-hnum)),0.0_wp,thr=thr, &
       & message="GFN0 analytic Hessian disagrees with numeric (water)")
  end subroutine test_gfn0_hessian_h2o

  subroutine test_gfn0_strict_vs_numeric(error)
    !*****************************************************************
    !* Fully strict-analytic GFN0 Hessian (closed_form) vs numeric, water and ammonia.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    integer :: k
    real(wp),parameter :: thr = 5.0e-5_wp

    do k = 1,2
      block
        type(structure_type) :: mol
        type(context_type) :: ctx
        type(gfn0_calculator) :: calc
        type(wavefunction_type) :: wfn
        real(wp),allocatable :: hana(:,:),hnum(:,:)
        real(wp) :: energy
        integer :: ndof

        if (k == 1) then
          call new(mol,h2o_num,h2o_xyz)
        else
          call new(mol,nh3_num,nh3_xyz)
        end if
        ndof = 3*mol%nat
        call new_gfn0_calculator(calc,mol,error)
        if (allocated(error)) return
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
        if (allocated(error)) return

        allocate (hana(ndof,ndof),hnum(ndof,ndof))
        call gfn0_hessian(ctx,mol,calc,wfn,hana,error,closed_form=.true.)
        if (allocated(error)) return
        call hessian_numeric(mol,gfn0_grad,hnum,error)
        if (allocated(error)) return

        print '("  GFN0 strict-analytic max|ana-num|=",es12.4)', &
           & maxval(abs(hana-hnum))
        call check(error,maxval(abs(hana-hnum)),0.0_wp,thr=thr, &
           & message="fully closed-form GFN0 Hessian disagrees with numeric")
        deallocate (hana,hnum)
      end block
      if (allocated(error)) return
    end do
  end subroutine test_gfn0_strict_vs_numeric

  subroutine test_gfn0_hessian_nh3(error)
    !*****************************************************************
    !* Same GFN0 analytic-vs-numeric gate on ammonia, a non-planar probe.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(context_type) :: ctx
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:)
    real(wp) :: energy
    integer :: ndof
    real(wp),parameter :: thr = 5.0e-5_wp

    call new(mol,nh3_num,nh3_xyz)
    ndof = 3*mol%nat
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    allocate (hana(ndof,ndof),hnum(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hana,error,closed_form=.false.)
    if (allocated(error)) return
    call hessian_numeric(mol,gfn0_grad,hnum,error)
    if (allocated(error)) return

    print '("  GFN0 ammonia  max|ana-num|=",es12.4)',maxval(abs(hana-hnum))
    call check(error,maxval(abs(hana-hnum)),0.0_wp,thr=thr, &
       & message="GFN0 analytic Hessian disagrees with numeric (ammonia)")
  end subroutine test_gfn0_hessian_nh3

  !>-- Finite-temperature gates. Ozone at kt = 0.02 Eh smears to
  !>   max f(1-f) = 1.4e-1; NO2 is odd-electron, so focc(:,1) /= focc(:,2)
  !>   already at 300 K. Both numeric providers re-run at smear_kt.

  subroutine gfn0_grad_smear(mol,energy,gradient,error)
    !*****************************************************************
    !* GFN0 analytic gradient oracle at the electronic temperature smear_kt.
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: energy
    real(wp),intent(out) :: gradient(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: sigma(3,3)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,smear_kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
  end subroutine gfn0_grad_smear

  subroutine test_smear_fractional_gfn0(error)
    !*****************************************************************
    !* GFN0 on smeared ozone: also gates the Mermin entropy in the GFN0
    !* energy, without which the numeric reference is not dF/dR.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:)
    real(wp) :: energy,maxdiff,fmax
    integer :: ndof
    real(wp),parameter :: thr = 5.0e-5_wp

    call new(mol,o3_num,o3_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    smear_kt = 0.02_wp
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,smear_kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return
    fmax = maxval(wfn%focc(:,1)*(1.0_wp-wfn%focc(:,1)))

    ndof = 3*mol%nat
    allocate (hana(ndof,ndof),hnum(ndof,ndof))
    call gfn0_hessian(ctx,mol,calc,wfn,hana,error,closed_form=.true.)
    if (allocated(error)) return
    call hessian_numeric(mol,gfn0_grad_smear,hnum,error)
    if (allocated(error)) return

    maxdiff = maxval(abs(hana-hnum))
    print '("  GFN0 smeared max|H-H_num| =",es12.4,"  max|H| =",es12.4, &
       & "  max f(1-f) =",es12.4)',maxdiff,maxval(abs(hnum)),fmax
    if (maxdiff > thr) call test_failed(error, &
       & "finite-T GFN0 Hessian does not match numeric")
  end subroutine test_smear_fractional_gfn0

  !>-- Implicit solvation (ALPB/GBSA, GFN2 parameters) of the GFN0 EEQ charges

  subroutine solv_molecule(which,mol)
    !*****************************************************************
    !* Solvation probes: 1 water, 2 formamide, 3 acetate anion, 4 ozone.
    !*****************************************************************
    integer,intent(in) :: which
    type(structure_type),intent(out) :: mol
    select case (which)
    case (1)
      call new(mol,h2o_num,h2o_xyz)
    case (2)
      call new(mol,fa_num,fa_xyz*aatoau)
    case (4)
      call new(mol,o3_num,o3_xyz)
    case default
      call new(mol,ac_num,ac_xyz*aatoau,charge=-1.0_wp)
    end select
  end subroutine solv_molecule

  subroutine solv_calc(mol,model,solvent,calc,error)
    !*****************************************************************
    !* GFN0 calculator with ALPB or GBSA solvation attached.
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: model,solvent
    type(gfn0_calculator),intent(out) :: calc
    type(error_type),allocatable,intent(out) :: error
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call add_gfn0_solvation(calc,mol,model,solvent,error)
  end subroutine solv_calc

  subroutine solv_eeq_model(mol,calc,mc_eeq,error)
    !*****************************************************************
    !* GFN0 EEQ model with the CN of calc%ncoord (kcn = 7.5).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(eeq_model),intent(out) :: mc_eeq
    type(error_type),allocatable,intent(out) :: error
    call new_eeq_model(mc_eeq,mol,error,chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn,cn_exp=7.5_wp)
  end subroutine solv_eeq_model

  subroutine solv_eeq_point(mol,calc,mc_eeq,gradient,dqdr,error)
    !*****************************************************************
    !* Solvated EEQ gradient (IES + solvation at fixed q) and dqdr at mol.
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(eeq_model),intent(in) :: mc_eeq
    real(wp),intent(out) :: gradient(:,:),dqdr(:,:,:)
    type(error_type),allocatable,intent(out) :: error
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),q(:)
    real(wp) :: e0
    allocate (cn(mol%nat),dcndr(3,mol%nat,mol%nat),dcndL(3,3,mol%nat),q(mol%nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    gradient(:,:) = 0.0_wp
    call solvated_eeq(mc_eeq,mol,cn,dcndr,q,e0,error,solv=calc%solvation, &
       & gradient=gradient,dqdr=dqdr)
  end subroutine solv_eeq_point

  subroutine test_solv_ies_energy_hessian(error)
    !*****************************************************************
    !* Closed solvated EEQ energy Hessian vs central FD of its analytic gradient,
    !* ALPB and GBSA on water and formamide.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    integer :: k,imod
    character(len=4),parameter :: models(2) = ["alpb","gbsa"]
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    do imod = 1,2
      do k = 1,2
        block
          type(structure_type) :: mol,mtmp
          type(gfn0_calculator) :: calc
          type(eeq_model) :: mc_eeq
          real(wp),allocatable :: hana(:,:),hnum(:,:),gp(:,:),gm(:,:),dq(:,:,:)
          integer :: nat,ndof,iat,c
          real(wp) :: maxdiff
          call solv_molecule(k,mol)
          call solv_calc(mol,models(imod),"water",calc,error)
          if (allocated(error)) return
          call solv_eeq_model(mol,calc,mc_eeq,error)
          if (allocated(error)) return
          nat = mol%nat; ndof = 3*nat
          allocate (hana(ndof,ndof),hnum(ndof,ndof),gp(3,nat),gm(3,nat),dq(3,nat,nat))
          hana = 0.0_wp
          call eeq2019_ies_energy_hessian(mc_eeq,mol,mol%charge,hana,error, &
             & solv=calc%solvation)
          if (allocated(error)) return
          do iat = 1,nat
            do c = 1,3
              mtmp = mol; mtmp%xyz(c,iat) = mol%xyz(c,iat)+h
              call solv_eeq_point(mtmp,calc,mc_eeq,gp,dq,error)
              if (allocated(error)) return
              mtmp = mol; mtmp%xyz(c,iat) = mol%xyz(c,iat)-h
              call solv_eeq_point(mtmp,calc,mc_eeq,gm,dq,error)
              if (allocated(error)) return
              hnum(:,3*(iat-1)+c) = reshape((gp-gm)/(2.0_wp*h),[ndof])
            end do
          end do
          hnum = 0.5_wp*(hnum+transpose(hnum))
          maxdiff = maxval(abs(hana-hnum))
          print '("  ",a," mol",i0,"  max|solv-IES-hess - FD| =",es12.4," (max|H|=",es10.3,")")', &
             & models(imod),k,maxdiff,maxval(abs(hana))
          if (maxdiff > thr) then
            call test_failed(error,"solvated EEQ energy Hessian does not match FD of its gradient")
            return
          end if
        end block
      end do
    end do
  end subroutine test_solv_ies_energy_hessian

  subroutine test_solv_charge_hessian(error)
    !*****************************************************************
    !* Closed solvated weighted charge Hessian vs central FD of the solvated
    !* dqdr, weights = atomic numbers; ALPB and GBSA, formamide and acetate.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    integer :: k,imod
    character(len=4),parameter :: models(2) = ["alpb","gbsa"]
    real(wp),parameter :: h = 1.0e-4_wp, thr = 1.0e-6_wp

    do imod = 1,2
      do k = 2,3
        block
          type(structure_type) :: mol,mtmp
          type(gfn0_calculator) :: calc
          type(eeq_model) :: mc_eeq
          real(wp),allocatable :: w(:),hana(:,:),hnum(:,:),g(:,:),dqp(:,:,:),dqm(:,:,:)
          real(wp),allocatable :: gp(:,:),gm(:,:)
          integer :: nat,ndof,iat,c,kk
          real(wp) :: maxdiff
          call solv_molecule(k,mol)
          call solv_calc(mol,models(imod),"water",calc,error)
          if (allocated(error)) return
          call solv_eeq_model(mol,calc,mc_eeq,error)
          if (allocated(error)) return
          nat = mol%nat; ndof = 3*nat
          allocate (w(nat),hana(ndof,ndof),hnum(ndof,ndof),g(3,nat))
          allocate (dqp(3,nat,nat),dqm(3,nat,nat),gp(3,nat),gm(3,nat))
          w = real(mol%num(mol%id(:)),wp)
          hana = 0.0_wp
          call eeq2019_weighted_charge_hessian(mc_eeq,mol,w,hana,error,solv=calc%solvation)
          if (allocated(error)) return
          do iat = 1,nat
            do c = 1,3
              mtmp = mol; mtmp%xyz(c,iat) = mol%xyz(c,iat)+h
              call solv_eeq_point(mtmp,calc,mc_eeq,g,dqp,error)
              if (allocated(error)) return
              mtmp = mol; mtmp%xyz(c,iat) = mol%xyz(c,iat)-h
              call solv_eeq_point(mtmp,calc,mc_eeq,g,dqm,error)
              if (allocated(error)) return
              gp = 0.0_wp; gm = 0.0_wp
              do kk = 1,nat
                gp = gp+dqp(:,:,kk)*w(kk)
                gm = gm+dqm(:,:,kk)*w(kk)
              end do
              hnum(:,3*(iat-1)+c) = reshape((gp-gm)/(2.0_wp*h),[ndof])
            end do
          end do
          hana = 0.5_wp*(hana+transpose(hana))
          hnum = 0.5_wp*(hnum+transpose(hnum))
          maxdiff = maxval(abs(hana-hnum))
          print '("  ",a," mol",i0,"  max|solv-chargehess - FD dqdr| =",es12.4," (max|H|=",es10.3,")")', &
             & models(imod),k,maxdiff,maxval(abs(hana))
          if (maxdiff > thr) then
            call test_failed(error,"solvated EEQ charge Hessian does not match FD of dqdr")
            return
          end if
        end block
      end do
    end do
  end subroutine test_solv_charge_hessian

  subroutine test_solv_charge_conservation(error)
    !*****************************************************************
    !* The w=1 solvated charge Hessian vanishes identically (sum q = Q).
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(eeq_model) :: mc_eeq
    real(wp),allocatable :: w(:),hana(:,:)
    real(wp),parameter :: thr = 1.0e-10_wp

    call solv_molecule(3,mol)
    call solv_calc(mol,"alpb","water",calc,error)
    if (allocated(error)) return
    call solv_eeq_model(mol,calc,mc_eeq,error)
    if (allocated(error)) return
    allocate (w(mol%nat),source=1.0_wp)
    allocate (hana(3*mol%nat,3*mol%nat),source=0.0_wp)
    call eeq2019_weighted_charge_hessian(mc_eeq,mol,w,hana,error,solv=calc%solvation)
    if (allocated(error)) return
    print '("  max|w=1 solvated charge Hessian| =",es12.4)',maxval(abs(hana))
    call check(error,maxval(abs(hana)),0.0_wp,thr=thr, &
       & message="w=1 solvated charge Hessian is not zero")
  end subroutine test_solv_charge_conservation

  subroutine solv_split(which,model,detail_on,detail_off,thr,label,error)
    !*****************************************************************
    !* max|H(detail_on) - H(detail_off)| for a solvated GFN0 calculation.
    !*****************************************************************
    integer,intent(in) :: which
    character(len=*),intent(in) :: model,label
    type(hessian_closed_detail),intent(in) :: detail_on,detail_off
    real(wp),intent(in) :: thr
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hon(:,:),hoff(:,:)
    real(wp) :: energy,maxdiff

    call solv_molecule(which,mol)
    call solv_calc(mol,model,"water",calc,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return
    allocate (hon(3*mol%nat,3*mol%nat),hoff(3*mol%nat,3*mol%nat))
    call gfn0_hessian(ctx,mol,calc,wfn,hon,error,detail=detail_on)
    if (allocated(error)) return
    call gfn0_hessian(ctx,mol,calc,wfn,hoff,error,detail=detail_off)
    if (allocated(error)) return
    maxdiff = maxval(abs(hon-hoff))
    print '("  ",a," ",a," mol",i0,"  max|H_closed - H_routeB| =",es12.4)', &
       & label,model,which,maxdiff
    if (maxdiff > thr) call test_failed(error,"solvated GFN0 "//label// &
       & " closed form disagrees with Route-B")
  end subroutine solv_split

  subroutine test_solv_ies_split(error)
    !*****************************************************************
    !* Solvated IES term, closed form vs Route-B, ALPB acetate and GBSA water.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(hessian_closed_detail) :: off
    off = hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.)
    call solv_split(3,"alpb",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,ies=.true.),off,1.0e-5_wp,"IES",error)
    if (allocated(error)) return
    call solv_split(1,"gbsa",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,ies=.true.),off,1.0e-5_wp,"IES",error)
  end subroutine test_solv_ies_split

  subroutine test_solv_band_split(error)
    !*****************************************************************
    !* Band term with the solvated charge Hessian, closed form vs Route-B.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(hessian_closed_detail) :: off
    off = hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.)
    call solv_split(3,"alpb",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,band=.true.),off,1.0e-5_wp,"band",error)
    if (allocated(error)) return
    call solv_split(2,"gbsa",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,band=.true.),off,1.0e-5_wp,"band",error)
  end subroutine test_solv_band_split

  subroutine test_solv_response_split(error)
    !*****************************************************************
    !* Band response with the solvated dqdr, closed form vs Route-B.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(hessian_closed_detail) :: off
    off = hessian_closed_detail(repulsion=.true.,srb=.true.,dispersion=.true.)
    call solv_split(3,"alpb",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,response=.true.),off,1.0e-5_wp,"response",error)
  end subroutine test_solv_response_split

  subroutine test_solv_closed_vs_routeb(error)
    !*****************************************************************
    !* Full solvated Hessian, closed_form vs the Route-B oracle, acetate anion.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call solv_split(3,"alpb",hessian_closed_detail(repulsion=.true.,srb=.true., &
       & dispersion=.true.,band=.true.,response=.true.,ies=.true.), &
       & hessian_closed_detail(),1.0e-5_wp,"full",error)
  end subroutine test_solv_closed_vs_routeb

  subroutine gfn0_grad_solv(mol,energy,gradient,error)
    !*****************************************************************
    !* Solvated GFN0 gradient provider (model/solvent from the module).
    !*****************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: energy
    real(wp),intent(out) :: gradient(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: sigma(3,3)
    call solv_calc(mol,solv_model,solv_name,calc,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,smear_kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
  end subroutine gfn0_grad_solv

  subroutine solv_vs_numeric(which,model,solvent,etemp,error)
    !*****************************************************************
    !* Closed-form solvated GFN0 Hessian vs FD of the analytic gradient, plus
    !* the translational sum rule. The SASA switch is only C1, so the FD step
    !* stays small enough not to straddle a grid-point switching boundary.
    !*****************************************************************
    integer,intent(in) :: which
    character(len=*),intent(in) :: model,solvent
    real(wp),intent(in) :: etemp
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: hana(:,:),hnum(:,:)
    real(wp) :: energy,maxdiff,srule
    real(wp),parameter :: thr = 1.0e-7_wp, thr_sum = 1.0e-9_wp, step = 1.0e-4_wp

    solv_model = model; solv_name = solvent; smear_kt = etemp
    call solv_molecule(which,mol)
    call solv_calc(mol,model,solvent,calc,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,etemp)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return
    allocate (hana(3*mol%nat,3*mol%nat),hnum(3*mol%nat,3*mol%nat))
    call gfn0_hessian(ctx,mol,calc,wfn,hana,error,closed_form=.true.)
    if (allocated(error)) return
    call hessian_numeric(mol,gfn0_grad_solv,hnum,error,step=step)
    if (allocated(error)) return
    maxdiff = maxval(abs(hana-hnum))
    srule = hessian_transl_sumrule(hana)
    print '("  ",a,"/",a," mol",i0,"  max|H-H_num| =",es12.4,"  sum rule =",es12.4)', &
       & model,solvent,which,maxdiff,srule
    if (maxdiff > thr) then
      call test_failed(error,"solvated GFN0 Hessian does not match numeric")
      return
    end if
    if (srule > thr_sum) call test_failed(error, &
       & "solvated GFN0 Hessian violates the translational sum rule")
  end subroutine solv_vs_numeric

  subroutine test_solv_strict_vs_numeric(error)
    !*****************************************************************
    !* Strict-analytic solvated GFN0 Hessian vs numeric: ALPB water,
    !* GBSA formamide, ALPB acetate anion.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call solv_vs_numeric(1,"alpb","water",kt,error)
    if (allocated(error)) return
    call solv_vs_numeric(2,"gbsa","water",kt,error)
    if (allocated(error)) return
    call solv_vs_numeric(3,"alpb","water",kt,error)
  end subroutine test_solv_strict_vs_numeric

  subroutine test_solv_smear_vs_numeric(error)
    !*****************************************************************
    !* Solvated GFN0 Hessian with Fermi smearing, GBSA ozone at kt = 0.02 Eh.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call solv_vs_numeric(4,"gbsa","water",0.02_wp,error)
  end subroutine test_solv_smear_vs_numeric

end module test_hessian
