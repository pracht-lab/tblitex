! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

module test_dc_xtb
  use mctc_env,only:wp
  use mctc_env_testing,only:new_unittest,unittest_type,error_type,check, &
     & test_failed
  use mctc_io,only:structure_type,new
  use mstore,only:get_structure
  use tblite_context_type,only:context_type
  use tblite_lapack_solver,only:lapack_solver,lapack_algorithm
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn1,only:new_gfn1_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblite_xtb_singlepoint,only:xtb_singlepoint
  use multicharge,only:get_charges
  use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator
  use tblitex_gfn0_singlepoint,only:gfn0_singlepoint
  use tblitex_dc_type,only:dc_calculator_type
  use tblitex_dc_singlepoint,only:dc_xtb_singlepoint
  use tblite_scf,only:potential_type,new_potential
  use tblite_container_cache,only:container_cache
  use tblite_coulomb,only:coulomb_cache
  implicit none
  private

  public :: collect_dc_xtb

  real(wp),parameter :: acc = 0.01_wp
  real(wp),parameter :: thr = 100_wp*epsilon(1.0_wp)
  real(wp),parameter :: thr2 = sqrt(epsilon(1.0_wp))
  real(wp),parameter :: kt = 300.0_wp*3.166808578545117e-06_wp

  !> Water in Bohr, offset by (3.5,3.5,3.5) so that all atoms land in cube
  !> (0,0,0) at d_cent=7.0. n_sub=1, so DC reproduces the undivided method.
  real(wp),parameter :: water_xyz(3,3) = reshape([ &
     & 3.500000_wp,3.500000_wp,3.500000_wp, &
     & 4.931200_wp,3.500000_wp,4.607400_wp, &
     & 2.068800_wp,3.500000_wp,4.607400_wp  &
     & ],shape(water_xyz))
  integer,parameter :: water_num(3) = [8,1,1]

contains

  subroutine collect_dc_xtb(testsuite)
    !***********************************************
    !* Register all DC-xTB unit tests.
    !***********************************************
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

    testsuite = [ &
                new_unittest("energy-water",test_e_water), &
                new_unittest("numgrad-water",test_g_numgrad), &
                new_unittest("energy-gly-xab",test_e_gly_xab), &
                new_unittest("energy-gly-xac",test_e_gly_xac), &
                new_unittest("numgrad-gly-xac",test_g_gly_xac), &
                new_unittest("gfn2-energy-water",test_gfn2_e_water), &
                new_unittest("gfn2-numgrad-water",test_gfn2_g_numgrad), &
                new_unittest("gfn2-energy-gly-xab",test_gfn2_e_gly_xab), &
                new_unittest("gfn2-energy-gly-xac",test_gfn2_e_gly_xac), &
                new_unittest("gfn2-numgrad-gly-xac",test_gfn2_g_gly_xac), &
                new_unittest("gfn0-energy-water",test_dc_gfn0_energy_water), &
                new_unittest("gfn0-numgrad-water",test_dc_gfn0_numgrad_water), &
                new_unittest("smooth-gfn1-water",test_smooth_gfn1_water), &
                new_unittest("smooth-gfn0-water",test_smooth_gfn0_water), &
                new_unittest("smooth-numgrad-gly",test_smooth_g_gly_xac), &
                new_unittest("smooth-gfn0-numgrad-gly",test_smooth_gfn0_g_gly), &
                new_unittest("unconverged-is-an-error",test_unconverged_is_error) &
                ]

  end subroutine collect_dc_xtb

  subroutine numdiff_grad_dc(ctx,mol,calc,wfn,numgrad,acc_in,r_buf,verbosity)
    !***********************************************************************
    !* Finite-difference gradient for DC-GFN1. A fresh dc_calculator_type is
    !* built per displacement: dc_xtb_singlepoint repartitions each geometry.
    !***********************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(xtb_calculator),intent(in) :: calc
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(out) :: numgrad(:,:)
    real(wp),intent(in),optional :: acc_in
    real(wp),intent(in),optional :: r_buf
    integer,intent(in),optional :: verbosity

    integer :: iat,ic,verb
    real(wp) :: er,el,acc_loc
    type(structure_type) :: moli
    type(wavefunction_type) :: wfni
    type(dc_calculator_type) :: dci

    !>-- step size consistent with the SCF convergence threshold (1e-6 * acc)
    real(wp),parameter :: step = 1.0e-4_wp

    acc_loc = acc
    if (present(acc_in)) acc_loc = acc_in
    verb = 0
    if (present(verbosity)) verb = verbosity

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        wfni = wfn
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        dci%calc = calc
        if (present(r_buf)) dci%r_buf = r_buf
        call dc_xtb_singlepoint(ctx,moli,dci,wfni,acc_loc,er,verbosity=verb)

        moli = mol
        wfni = wfn
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        dci%calc = calc
        if (present(r_buf)) dci%r_buf = r_buf
        call dc_xtb_singlepoint(ctx,moli,dci,wfni,acc_loc,el,verbosity=verb)

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do
  end subroutine numdiff_grad_dc

  subroutine test_e_water(error)
    !*******************************************************************
    !* Water: DC-GFN1 energy against plain GFN1, to 1e-4 Eh.
    !*******************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn1,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn1,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn1,thr=1.0e-4_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN1 energy deviates from GFN1 by more than 1e-4 Eh")
      print'("  GFN1:   ", f20.10, " Eh")',energy_gfn1
      print'("  DC-GFN1:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn1
    end if

  end subroutine test_e_water

  subroutine test_g_numgrad(error)
    !*********************************************************************
    !* Water: DC-GFN1 analytical gradient against finite differences.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy,gradient,sigma,0)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call numdiff_grad_dc(ctx,mol,calc,wfn,numgrad)

    if (any(abs(gradient-numgrad) > thr2)) then
      call test_failed(error,"DC-GFN1 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_g_numgrad

  subroutine test_e_gly_xab(error)
    !*********************************************************************
    !* Glycine xab (19 atoms): DC-GFN1 against GFN1; 1e-3 Eh is the DC error.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn1,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xab")

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn1,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn1,thr=1.0e-3_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN1 energy deviates from GFN1 by more than 1e-3 Eh")
      print'("  GFN1:   ", f20.10, " Eh")',energy_gfn1
      print'("  DC-GFN1:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn1
    end if

  end subroutine test_e_gly_xab

  subroutine test_e_gly_xac(error)
    !*********************************************************************
    !* Glycine xac (19 atoms): DC-GFN1 against GFN1; 1e-3 Eh is the DC error.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn1,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn1,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn1,thr=1.0e-3_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN1 energy deviates from GFN1 by more than 1e-3 Eh")
      print'("  GFN1:   ", f20.10, " Eh")',energy_gfn1
      print'("  DC-GFN1:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn1
    end if

  end subroutine test_e_gly_xac

  subroutine test_g_gly_xac(error)
    !*********************************************************************
    !* Glycine xac: DC-GFN1 analytical gradient against finite
    !* differences. The 1e-3 Eh/Bohr bar covers the hard-grid partition
    !* discontinuity, ~7e-4 Eh/Bohr on components at a cube boundary.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    !> separate SCC accuracy knob for probing FD non-convergences
    real(wp),parameter :: acc_test = acc*10.0_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc_test,energy,gradient,sigma,0)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call numdiff_grad_dc(ctx,mol,calc,wfn,numgrad,acc_in=acc_test,verbosity=0)


    if (any(abs(gradient-numgrad) > 1.0e-3_wp)) then
      call test_failed(error,"DC-GFN1 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_g_gly_xac

  subroutine test_gfn2_e_water(error)
    !*******************************************************************
    !* Water: DC-GFN2 energy against plain GFN2 at n_sub=1, to 2e-4 Eh.
    !*******************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn2,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn2,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn2,thr=2.0e-4_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN2 energy deviates from GFN2 by more than 2e-4 Eh")
      print'("  GFN2:   ", f20.10, " Eh")',energy_gfn2
      print'("  DC-GFN2:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn2
    end if

  end subroutine test_gfn2_e_water

  subroutine test_gfn2_g_numgrad(error)
    !*********************************************************************
    !* Water (n_sub=1): DC-GFN2 analytical gradient against standalone GFN2 FD.
    !* The DC local solver orients near-degenerate eigenvectors differently,
    !* breaking the planar symmetry of a DC-vs-DC difference; 3e-6 covers it.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,mold
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn,wfnd
    real(wp) :: energy,er_g,el_g
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    integer :: iat,ic
    real(wp),parameter :: step = 1.0e-4_wp
    real(wp),parameter :: thr_g2 = 3.0e-6_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy,gradient,sigma,0)

    do iat = 1,mol%nat
      do ic = 1,3
        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call new_wavefunction(wfnd,mold%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call xtb_singlepoint(ctx,mold,calc,wfnd,acc,er_g,verbosity=0)

        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call new_wavefunction(wfnd,mold%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call xtb_singlepoint(ctx,mold,calc,wfnd,acc,el_g,verbosity=0)

        numgrad(ic,iat) = 0.5_wp*(er_g-el_g)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_g2)) then
      call test_failed(error,"DC-GFN2 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_gfn2_g_numgrad

  subroutine test_gfn2_e_gly_xab(error)
    !*********************************************************************
    !* Glycine xab (19 atoms): DC-GFN2 against GFN2; 1e-3 Eh is the DC error.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn2,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xab")

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn2,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn2,thr=1.0e-3_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN2 energy deviates from GFN2 by more than 1e-3 Eh")
      print'("  GFN2:   ", f20.10, " Eh")',energy_gfn2
      print'("  DC-GFN2:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn2
    end if

  end subroutine test_gfn2_e_gly_xab

  subroutine test_gfn2_e_gly_xac(error)
    !*********************************************************************
    !* Glycine xac (19 atoms): DC-GFN2 against GFN2; 1e-3 Eh is the DC error.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn2,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,acc,energy_gfn2,verbosity=0)

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)

    call check(error,energy_dc,energy_gfn2,thr=1.0e-3_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN2 energy deviates from GFN2 by more than 1e-3 Eh")
      print'("  GFN2:   ", f20.10, " Eh")',energy_gfn2
      print'("  DC-GFN2:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn2
    end if

  end subroutine test_gfn2_e_gly_xac

  subroutine test_gfn2_g_gly_xac(error)
    !*********************************************************************
    !* Glycine xac: DC-GFN2 analytical gradient against finite differences.
    !* The 5e-3 Eh/Bohr bar is looser than the GFN1 one because the
    !* anisotropic multipole terms amplify the hard-grid boundary kinks.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    real(wp),parameter :: acc_test = acc*10.0_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return

    dc%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc_test,energy,gradient,sigma,0)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call numdiff_grad_dc(ctx,mol,calc,wfn,numgrad,acc_in=acc_test,verbosity=0)

    if (any(abs(gradient-numgrad) > 5.0e-3_wp)) then
      call test_failed(error,"DC-GFN2 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_gfn2_g_gly_xac

  subroutine test_dc_gfn0_energy_water(error)
    !*********************************************************************
    !* Water: DC-GFN0 against plain GFN0, the same calculation at n_sub=1.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy_gfn0,energy_dc

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy_gfn0,verbosity=0,error=error)
    if (allocated(error)) return

    allocate (dc%gfn0_calc)
    call new_gfn0_calculator(dc%gfn0_calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,dc%gfn0_calc%bas%nsh,dc%gfn0_calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy_dc,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN0 singlepoint failed")
      return
    end if

    call check(error,energy_dc,energy_gfn0,thr=1.0e-6_wp)
    if (allocated(error)) then
      call test_failed(error,"DC-GFN0 energy deviates from GFN0 by more than 1e-6 Eh")
      print'("  GFN0:   ", f20.10, " Eh")',energy_gfn0
      print'("  DC-GFN0:", f20.10, " Eh")',energy_dc
      print'("  diff:   ", es12.4, " Eh")',energy_dc-energy_gfn0
    end if

  end subroutine test_dc_gfn0_energy_water

  subroutine test_dc_gfn0_numgrad_water(error)
    !*********************************************************************
    !* Water (n_sub=1): DC-GFN0 analytical gradient against standalone GFN0.
    !*********************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    integer :: iat,ic
    real(wp),parameter :: step = 1.0e-4_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    allocate (dc%gfn0_calc)
    call new_gfn0_calculator(dc%gfn0_calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,dc%gfn0_calc%bas%nsh,dc%gfn0_calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy,gradient,sigma,0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN0 singlepoint (gradient) failed")
      return
    end if

    !>-- standalone GFN0 as the FD reference: the DC density assembly loops
    !>   instead of calling gemm, and the ~4e-10 Eh it costs would corrupt a
    !>   DC-vs-DC difference
    block
      type(gfn0_calculator) :: calcd
      type(wavefunction_type) :: wfnd
      type(structure_type) :: mold
      real(wp) :: er_g, el_g
      do iat = 1,mol%nat
        do ic = 1,3
          mold = mol
          mold%xyz(ic,iat) = mol%xyz(ic,iat)+step
          call new_gfn0_calculator(calcd,mold,error)
          if (allocated(error)) return
          call new_wavefunction(wfnd,mold%nat,calcd%bas%nsh,calcd%bas%nao,1,kt)
          call gfn0_singlepoint(ctx,mold,calcd,wfnd,er_g,verbosity=0,error=error)
          if (allocated(error)) return
          mold = mol
          mold%xyz(ic,iat) = mol%xyz(ic,iat)-step
          call new_gfn0_calculator(calcd,mold,error)
          if (allocated(error)) return
          call new_wavefunction(wfnd,mold%nat,calcd%bas%nsh,calcd%bas%nao,1,kt)
          call gfn0_singlepoint(ctx,mold,calcd,wfnd,el_g,verbosity=0,error=error)
          if (allocated(error)) return
          numgrad(ic,iat) = 0.5_wp*(er_g-el_g)/step
        end do
      end do
    end block

    if (any(abs(gradient-numgrad) > thr2)) then
      call test_failed(error,"DC-GFN0 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_dc_gfn0_numgrad_water

  subroutine test_smooth_gfn1_water(error)
    !*********************************************************************
    !* Water (n_sub=1, all Becke weights one): smooth and hard DC-GFN1 agree.
    !*********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc_hard,dc_smooth
    type(wavefunction_type) :: wfn
    real(wp) :: e_hard,e_smooth

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)
    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    dc_hard%calc = calc
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc_hard,wfn,acc,e_hard,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN1 hard singlepoint failed")
      return
    end if

    dc_smooth%calc = calc
    dc_smooth%smooth_partition = .true.
    dc_smooth%becke_k = 3
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc_smooth,wfn,acc,e_smooth,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN1 smooth singlepoint failed")
      return
    end if

    call check(error,e_smooth,e_hard,thr=1.0e-10_wp)
    if (allocated(error)) then
      print'("  hard:  ", f20.10, " Eh")',e_hard
      print'("  smooth:", f20.10, " Eh")',e_smooth
    end if

  end subroutine test_smooth_gfn1_water

  subroutine test_smooth_gfn0_water(error)
    !*********************************************************************
    !* Water (n_sub=1, all Becke weights one): smooth and hard DC-GFN0 agree.
    !*********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(dc_calculator_type) :: dc_hard,dc_smooth
    type(wavefunction_type) :: wfn
    real(wp) :: e_hard,e_smooth

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    allocate(dc_hard%gfn0_calc)
    call new_gfn0_calculator(dc_hard%gfn0_calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,dc_hard%gfn0_calc%bas%nsh, &
       & dc_hard%gfn0_calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc_hard,wfn,acc,e_hard,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN0 hard singlepoint failed")
      return
    end if

    allocate(dc_smooth%gfn0_calc)
    call new_gfn0_calculator(dc_smooth%gfn0_calc,mol,error)
    if (allocated(error)) return
    dc_smooth%smooth_partition = .true.
    dc_smooth%becke_k = 3
    call new_wavefunction(wfn,mol%nat,dc_smooth%gfn0_calc%bas%nsh, &
       & dc_smooth%gfn0_calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc_smooth,wfn,acc,e_smooth,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"DC-GFN0 smooth singlepoint failed")
      return
    end if

    call check(error,e_smooth,e_hard,thr=1.0e-10_wp)
    if (allocated(error)) then
      print'("  hard:  ", f20.10, " Eh")',e_hard
      print'("  smooth:", f20.10, " Eh")',e_smooth
    end if

  end subroutine test_smooth_gfn0_water

  subroutine test_smooth_g_gly_xac(error)
    !*********************************************************************
    !* Glycine (n_sub > 1): smooth-partition DC-GFN1 gradient vs FD; 1.5e-3
    !* covers the ~8e-4 Eh/Bohr Pulay error of Yang-Lee when P is not I.
    !*********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,mold
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,er,el
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    integer :: iat,ic
    real(wp),parameter :: step = 1.0e-4_wp
    real(wp),parameter :: acc_test = acc*10.0_wp
    real(wp),parameter :: thr_smooth = 1.5e-3_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    allocate(gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    dc%calc = calc
    dc%smooth_partition = .true.
    dc%becke_k = 3
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc_test,energy,gradient,sigma,0)
    if (ctx%failed()) then
      call test_failed(error,"Smooth DC-GFN1 singlepoint failed")
      return
    end if

    do iat = 1,mol%nat
      do ic = 1,3
        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)+step
        dc%calc = calc
        dc%smooth_partition = .true.
        dc%becke_k = 3
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call dc_xtb_singlepoint(ctx,mold,dc,wfn,acc_test,er,verbosity=0)

        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)-step
        dc%calc = calc
        dc%smooth_partition = .true.
        dc%becke_k = 3
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call dc_xtb_singlepoint(ctx,mold,dc,wfn,acc_test,el,verbosity=0)

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do


    if (any(abs(gradient-numgrad) > thr_smooth)) then
      call test_failed(error, &
         & "Smooth DC-GFN1 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_smooth_g_gly_xac

  subroutine test_smooth_gfn0_g_gly(error)
    !*********************************************************************
    !* Glycine: smooth-partition DC-GFN0 gradient vs FD, at the same 1.5e-3 as
    !* DC-GFN1: the ~8e-4 Pulay residual is not from the weight gradients.
    !*********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,mold
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,er,el
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    integer :: iat,ic
    real(wp),parameter :: step = 1.0e-4_wp
    real(wp),parameter :: thr_smooth = 1.5e-3_wp

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call get_structure(mol,"Amino20x4","GLY_xac")

    allocate(gradient(3,mol%nat),numgrad(3,mol%nat),sigma(3,3))
    energy = 0.0_wp
    gradient(:,:) = 0.0_wp
    numgrad(:,:) = 0.0_wp
    sigma(:,:) = 0.0_wp

    allocate(dc%gfn0_calc)
    call new_gfn0_calculator(dc%gfn0_calc,mol,error)
    if (allocated(error)) return
    dc%smooth_partition = .true.
    dc%becke_k = 3
    call new_wavefunction(wfn,mol%nat,dc%gfn0_calc%bas%nsh, &
       & dc%gfn0_calc%bas%nao,1,kt)
    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy,gradient,sigma,0)
    if (ctx%failed()) then
      call test_failed(error,"Smooth DC-GFN0 singlepoint failed")
      return
    end if

    do iat = 1,mol%nat
      do ic = 1,3
        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)+step
        deallocate(dc%gfn0_calc)
        allocate(dc%gfn0_calc)
        call new_gfn0_calculator(dc%gfn0_calc,mold,error)
        if (allocated(error)) return
        dc%smooth_partition = .true.
        dc%becke_k = 3
        call new_wavefunction(wfn,mold%nat,dc%gfn0_calc%bas%nsh, &
           & dc%gfn0_calc%bas%nao,1,kt)
        call dc_xtb_singlepoint(ctx,mold,dc,wfn,acc,er,verbosity=0)

        mold = mol
        mold%xyz(ic,iat) = mol%xyz(ic,iat)-step
        deallocate(dc%gfn0_calc)
        allocate(dc%gfn0_calc)
        call new_gfn0_calculator(dc%gfn0_calc,mold,error)
        if (allocated(error)) return
        dc%smooth_partition = .true.
        dc%becke_k = 3
        call new_wavefunction(wfn,mold%nat,dc%gfn0_calc%bas%nsh, &
           & dc%gfn0_calc%bas%nao,1,kt)
        call dc_xtb_singlepoint(ctx,mold,dc,wfn,acc,el,verbosity=0)

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do


    if (any(abs(gradient-numgrad) > thr_smooth)) then
      call test_failed(error, &
         & "Smooth DC-GFN0 gradient does not match numerical gradient")
      print'(3es21.14)',gradient
      print'("---")'
      print'(3es21.14)',numgrad
      print'("---")'
      print'(3es21.14)',gradient-numgrad
    end if

  end subroutine test_smooth_gfn0_g_gly

  subroutine test_unconverged_is_error(error)
    !*******************************************************************
    !* A DC-SCC that hits max_iter without meeting both thresholds must raise
    !* an error rather than warn, as tblite's own xtb_singlepoint does: a
    !* numerical Hessian would otherwise be built from a meaningless density.
    !*******************************************************************

    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    type(dc_calculator_type) :: dc
    type(wavefunction_type) :: wfn
    type(error_type),allocatable :: scc_error
    real(wp) :: energy

    ctx%solver = lapack_solver(lapack_algorithm%gvr)
    call new(mol,water_num,water_xyz)

    call new_gfn1_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    dc%calc = calc
    !>-- a cycle budget no SCC can converge in: convergence is only ever
    !>   reported from the second iteration on
    dc%calc%max_iter = 1

    call dc_xtb_singlepoint(ctx,mol,dc,wfn,acc,energy,verbosity=0)

    if (.not.ctx%failed()) then
      call test_failed(error, &
         & "an unconverged DC-SCC was reported as a successful single point")
      return
    end if

    !>-- drain the context so it is clean for the next test
    call ctx%get_error(scc_error)
  end subroutine test_unconverged_is_error

end module test_dc_xtb
