! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

module test_gfn0_xtb
  use mctc_env,only:wp
  use mctc_env_testing,only:new_unittest,unittest_type,error_type,check, &
     & test_failed
  use mctc_io,only:structure_type,new
  use tblite_context_type,only:context_type
  use tblite_lapack_solver,only:lapack_solver,lapack_algorithm
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction, &
     & get_alpha_beta_occupation
  use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator,add_gfn0_solvation
  use tblitex_gfn0_eeq,only:solvated_eeq
  use mctc_io_convert,only:aatoau
  use mctc_ncoord,only:new_ncoord,cn_count
  use tblitex_gfn0_singlepoint,only:gfn0_singlepoint
  use tblite_container,only:container_cache
  use tblite_disp,only:d4_dispersion
  use tblite_blas,only:gemv
  use multicharge,only:get_charges
  use multicharge_model,only:eeq_model,new_eeq_model
  use tblite_basis_type,only:get_cutoff
  use tblite_cutoff,only:get_lattice_points
  use tblite_adjlist,only:adjacency_list,new_adjacency_list
  use tblite_integral_type,only:integral_type,new_integral
  use tblite_scf,only:potential_type,new_potential
  use tblite_scf_potential,only:add_pot_to_h1
  use tblite_scf_iterator,only:next_density,get_electronic_energy,reduce
  use tblite_xtb_h0,only:get_selfenergy,get_hamiltonian,get_occupation
  use tblitex_gfn0_d4,only:get_dispersion_gradient_dEdq
  use tblitex_gfn0_h0,only:get_hamiltonian_gradient_gfn0
  use tblite_scf_solver,only:solver_type
  implicit none
  private

  public :: collect_gfn0_xtb

  real(wp),parameter :: kt = 300.0_wp*3.166808578545117e-06_wp
  real(wp),parameter :: thr_numgrad = sqrt(epsilon(1.0_wp))

  !> Caffeine (C8H10N4O2), 24 atoms in Bohr, from notes/gfn0/testprog/testmol.f90
  integer,parameter :: caffeine_num(24) = &
     & [6,7,6,7,6,6,6,8,7,6,8,7,6,6, &
     &  1,1,1,1,1,1,1,1,1,1]

  real(wp),parameter :: caffeine_xyz(3,24) = reshape([ &
     &  2.02799738646442_wp,0.09231312124713_wp,-0.14310895950963_wp, &
     &  4.75011007621000_wp,0.02373496014051_wp,-0.14324124033844_wp, &
     &  6.33434307654413_wp,2.07098865582721_wp,-0.14235306905930_wp, &
     &  8.72860718071825_wp,1.38002919517619_wp,-0.14265542523943_wp, &
     &  8.65318821103610_wp,-1.19324866489847_wp,-0.14231527453678_wp, &
     &  6.23857175648671_wp,-2.08353643730276_wp,-0.14218299370797_wp, &
     &  5.63266886875962_wp,-4.69950321056008_wp,-0.13940509630299_wp, &
     &  3.44931709749015_wp,-5.48092386085491_wp,-0.14318454855466_wp, &
     &  7.77508917214346_wp,-6.24427872938674_wp,-0.13107140408805_wp, &
     & 10.30229550927022_wp,-5.39739796609292_wp,-0.13672168520430_wp, &
     & 12.07410272485492_wp,-6.91573621641911_wp,-0.13666499342053_wp, &
     & 10.70038521493902_wp,-2.79078533715849_wp,-0.14148379504141_wp, &
     & 13.24597858727017_wp,-1.76969072232377_wp,-0.14218299370797_wp, &
     &  7.40891694074004_wp,-8.95905928176407_wp,-0.11636933482904_wp, &
     &  1.38702118184179_wp,2.05575746325296_wp,-0.14178615122154_wp, &
     &  1.34622199478497_wp,-0.86356704498496_wp,1.55590600570783_wp, &
     &  1.34624089204623_wp,-0.86133716815647_wp,-1.84340893849267_wp, &
     &  5.65596919189118_wp,4.00172183859480_wp,-0.14131371969009_wp, &
     & 14.67430918222276_wp,-3.26230980007732_wp,-0.14344911021228_wp, &
     & 13.50897177220290_wp,-0.60815166181684_wp,1.54898960808727_wp, &
     & 13.50780014200488_wp,-0.60614855212345_wp,-1.83214617078268_wp, &
     &  5.41408424778406_wp,-9.49239668625902_wp,-0.11022772492007_wp, &
     &  8.31919801555568_wp,-9.74947502841788_wp,1.56539243085954_wp, &
     &  8.31511620712388_wp,-9.76854236502758_wp,-1.79108242206824_wp], &
     & shape(caffeine_xyz))

  !> Cubic boron nitride (zinc blende), 2-atom FCC primitive cell in Bohr,
  !> a_conv = 6.834. Both B(Z=5) and N(Z=7) lie in the SRB range [5,9].
  integer,parameter :: bn_num(2) = [5,7]
  real(wp),parameter :: bn_xyz(3,2) = reshape([ &
     & 0.000000_wp,0.000000_wp,0.000000_wp, &
     & 1.718500_wp,1.608500_wp,1.708500_wp], &  ! N, off the ideal a_conv/4 (1,1,1) site
     & shape(bn_xyz))
  !> FCC primitive vectors a1=(0,a/2,a/2), a2=(a/2,0,a/2), a3=(a/2,a/2,0)
  real(wp),parameter :: bn_lattice(3,3) = reshape([ &
     & 0.000000_wp,3.417000_wp,3.417000_wp, &
     & 3.417000_wp,0.000000_wp,3.417000_wp, &
     & 3.417000_wp,3.417000_wp,0.000000_wp], &
     & shape(bn_lattice))

  !> Reference values from notes/gfn0/build/gfn0-tester (vacuum, no solvation)
  real(wp),parameter :: ref_etot = -40.90885036_wp
  real(wp),parameter :: ref_eel = -40.99831095_wp
  real(wp),parameter :: ref_ies = -0.22733457_wp
  real(wp),parameter :: ref_edisp = -0.01204821_wp
  real(wp),parameter :: ref_erep = 0.49093775_wp
  real(wp),parameter :: ref_esrb = -0.16209438_wp
  real(wp),parameter :: ref_gnorm = 0.08357385_wp

  real(wp),parameter :: step = 1.0e-4_wp

  !> Solvation probes (Angstrom): water, formamide, acetate anion
  integer,parameter :: wat_num(3) = [8,1,1]
  real(wp),parameter :: wat_xyz(3,3) = reshape([ &
     & 0.0_wp,0.0_wp,0.1173_wp, 0.0_wp,0.7572_wp,-0.4692_wp, &
     & 0.0_wp,-0.7572_wp,-0.4692_wp],shape(wat_xyz))
  integer,parameter :: fa_num(6) = [6,8,7,1,1,1]
  real(wp),parameter :: fa_xyz(3,6) = reshape([ &
     & -0.16137_wp, 0.38854_wp,0.0_wp, -1.18307_wp,-0.28213_wp,0.0_wp, &
     &  1.07730_wp,-0.15815_wp,0.0_wp, -0.27215_wp, 1.48845_wp,0.0_wp, &
     &  1.20286_wp,-1.16113_wp,0.0_wp,  1.88563_wp, 0.44876_wp,0.0_wp], &
     & shape(fa_xyz))
  integer,parameter :: ac_num(7) = [6,6,8,8,1,1,1]
  real(wp),parameter :: ac_xyz(3,7) = reshape([ &
     &  0.00_wp, 0.00_wp, 0.00_wp,  1.52_wp, 0.00_wp, 0.00_wp, &
     &  2.12_wp, 1.08_wp, 0.00_wp,  2.12_wp,-1.08_wp, 0.00_wp, &
     & -0.38_wp, 1.02_wp, 0.00_wp, -0.38_wp,-0.51_wp, 0.88_wp, &
     & -0.38_wp,-0.51_wp,-0.88_wp], shape(ac_xyz))

contains

  subroutine collect_gfn0_xtb(testsuite)
    type(unittest_type),allocatable,intent(out) :: testsuite(:)

    testsuite = [ &
                new_unittest("energy-caffeine",test_e_caffeine), &
                new_unittest("gradient-caffeine",test_g_caffeine), &
                new_unittest("numgrad-rep",test_numgrad_rep), &
                new_unittest("numgrad-disp",test_numgrad_disp), &
                new_unittest("numgrad-srb",test_numgrad_srb), &
                new_unittest("numgrad-eht-fixed",test_numgrad_eht_fixed), &
                new_unittest("numgrad-caffeine",test_numgrad_caffeine), &
                new_unittest("numdipgrad-caffeine",test_numdipgrad_caffeine), &
                !new_unittest("numgrad-bn-periodic",test_numgrad_bn_periodic), &
                !new_unittest("numsigma-bn-periodic",test_numsigma_bn_periodic), &
                new_unittest("numgrad-rep-pbc",test_numgrad_rep_pbc), &
                new_unittest("numgrad-ies-pbc",test_numgrad_ies_pbc), &
                new_unittest("numgrad-disp-pbc",test_numgrad_disp_pbc), &
                new_unittest("numgrad-srb-pbc",test_numgrad_srb_pbc), &
                new_unittest("numgrad-eht-pbc",test_numgrad_eht_pbc), &
                new_unittest("solv-dense-eeq-vs-multicharge",test_dense_eeq_gas), &
                new_unittest("solv-energy-alpb",test_e_alpb), &
                new_unittest("solv-energy-gbsa",test_e_gbsa), &
                new_unittest("solv-gbsa-vs-xtb",test_gbsa_vs_xtb), &
                new_unittest("solv-numgrad-alpb",test_numgrad_alpb), &
                new_unittest("solv-numgrad-gbsa",test_numgrad_gbsa), &
                new_unittest("solv-numdipgrad",test_numdipgrad_solv), &
                new_unittest("solv-periodic-refused",test_solv_periodic) &
                ]

  end subroutine collect_gfn0_xtb

  subroutine test_e_caffeine(error)
    !***********************************************
    !* GFN0 energy on caffeine vs. reference tester
    !***********************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),parameter :: thr = 2.0e-3_wp

    call new(mol,caffeine_num,caffeine_xyz)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
    if (allocated(error)) return

    call check(error,energy,ref_etot,thr=thr,message="total energy mismatch")

  end subroutine test_e_caffeine

  subroutine test_g_caffeine(error)
    !**************************************************
    !* GFN0 gradient norm on caffeine vs. reference
    !**************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,gnorm
    real(wp),allocatable :: gradient(:,:),sigma(:,:)
    real(wp),parameter :: thr = 2.0e-2_wp

    call new(mol,caffeine_num,caffeine_xyz)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),sigma(3,3))
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
    if (allocated(error)) return

    gnorm = norm2(reshape(gradient, [3*mol%nat]))
    call check(error,gnorm,ref_gnorm,thr=thr,message="gradient norm mismatch")

  end subroutine test_g_caffeine

  subroutine rep_energy_only(mol,calc,energy)
    !*************************************************************
    !* Repulsion energy only (no gradient).
    !*************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(out) :: energy

    real(wp),allocatable :: erep(:)
    type(container_cache) :: rcache

    allocate (erep(mol%nat),source=0.0_wp)
    call calc%repulsion%update(mol,rcache)
    call calc%repulsion%get_engrad(mol,rcache,erep)
    energy = sum(erep)

  end subroutine rep_energy_only

  subroutine disp_energy_only(mol,calc,wfn,energy,error)
    !*************************************************************
    !* D4 dispersion energy, with the D4 EEQ charges recomputed.
    !*************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(out) :: energy
    type(error_type),allocatable,intent(out) :: error

    real(wp),allocatable :: edisp(:),qat_d4(:)
    type(container_cache) :: dcache

    allocate (edisp(mol%nat),source=0.0_wp)
    allocate (qat_d4(mol%nat),source=0.0_wp)

    call calc%dispersion%update(mol,dcache)
    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call get_charges(disp%model%mchrg,mol,error,qat_d4)
      if (allocated(error)) return
    class default
      qat_d4(:) = wfn%qat(:,1)
    end select
    wfn%qat(:,1) = qat_d4

    call calc%dispersion%get_energy(mol,dcache,wfn,edisp)
    energy = sum(edisp)

  end subroutine disp_energy_only

  subroutine srb_energy_only(mol,calc,energy)
    !*************************************************************
    !* SRB energy: recompute CN then evaluate SRB energy.
    !*************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(out) :: energy

    real(wp),allocatable :: cn(:),dcndr_dummy(:,:,:),dcndL_dummy(:,:,:),esrb(:)

    allocate (cn(mol%nat),source=0.0_wp)
    allocate (dcndr_dummy(3,mol%nat,mol%nat),source=0.0_wp)
    allocate (dcndL_dummy(3,3,mol%nat),source=0.0_wp)
    allocate (esrb(mol%nat),source=0.0_wp)

    call calc%ncoord%get_cn(mol,cn)
    call calc%srb%get_engrad(mol,cn,dcndr_dummy,dcndL_dummy,esrb)
    energy = sum(esrb)

  end subroutine srb_energy_only

  subroutine eht_energy_fixed(ctx,mol,calc,wfn,cn_ref,qat_ref,energy,error)
    !*************************************************************
    !* EHT energy with CN and charges frozen, so that only the geometry
    !* dependence of the H0 matrix elements is left.
    !*************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(in) :: cn_ref(:)
    real(wp),intent(in) :: qat_ref(:)
    real(wp),intent(out) :: energy
    type(error_type),allocatable,intent(out) :: error

    real(wp),allocatable :: selfenergy(:),lattr(:,:),eao(:),eelec(:)
    type(integral_type) :: ints
    type(potential_type) :: pot
    class(solver_type),allocatable :: solver
    type(adjacency_list) :: list
    real(wp) :: cutoff,ts

    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)

    allocate (selfenergy(calc%bas%nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn_ref,qat=qat_ref,selfenergy=selfenergy)

    call new_integral(ints,calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy,ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    call new_potential(pot,mol,calc%bas,wfn%nspin)
    call pot%reset
    call add_pot_to_h1(calc%bas,ints,pot,wfn%coeff)

    call ctx%new_solver(solver,ints%overlap,wfn%nel,wfn%kt)
    call next_density(wfn,solver,ints,ts,error)
    call ctx%delete_solver(solver)
    if (allocated(error)) return

    allocate (eao(calc%bas%nao),source=0.0_wp)
    allocate (eelec(mol%nat),source=0.0_wp)
    call get_electronic_energy(ints%hamiltonian,wfn%density,eao)
    call reduce(eelec,eao,calc%bas%ao2at)
    energy = sum(eelec)

  end subroutine eht_energy_fixed

  subroutine test_numgrad_rep(error)
    !*************************************************************
    !* Caffeine: repulsion gradient against finite differences.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    real(wp),allocatable :: erep(:)
    real(wp) :: er,el
    type(container_cache) :: rcache

    integer :: iat,ic

    call new(mol,caffeine_num,caffeine_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)
    allocate (erep(mol%nat),source=0.0_wp)

    call calc%repulsion%update(mol,rcache)
    call calc%repulsion%get_engrad(mol,rcache,erep,gradient,sigma)

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call rep_energy_only(moli,calc,er)

        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call rep_energy_only(moli,calc,el)

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"Repulsion gradient does not match numerical")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_rep

  subroutine test_numgrad_disp(error)
    !*************************************************************
    !* Caffeine: D4 gradient, geometric plus charge chain rule, vs FD.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn,wfni
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    real(wp),allocatable :: qat_d4(:),dqdr_d4(:,:,:),dqdL_d4(:,:,:)
    real(wp),allocatable :: edisp(:),dEdq_d4(:)
    real(wp) :: er,el
    type(container_cache) :: dcache

    integer :: iat,ic

    call new(mol,caffeine_num,caffeine_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)
    allocate (edisp(mol%nat),source=0.0_wp)
    allocate (qat_d4(mol%nat),source=0.0_wp)
    allocate (dqdr_d4(3,mol%nat,mol%nat),source=0.0_wp)
    allocate (dqdL_d4(3,3,mol%nat),source=0.0_wp)
    allocate (dEdq_d4(mol%nat),source=0.0_wp)

    call calc%dispersion%update(mol,dcache)
    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call get_charges(disp%model%mchrg,mol,error,qat_d4,dqdr_d4,dqdL_d4)
      if (allocated(error)) return
      wfn%qat(:,1) = qat_d4
      call get_dispersion_gradient_dEdq(disp,mol,dcache,wfn,gradient,sigma,dEdq_d4)
      call gemv(dqdr_d4,dEdq_d4,gradient,beta=1.0_wp)
    class default
      call test_failed(error,"dispersion is not d4_dispersion")
      return
    end select

    !>-- numerical reference, with the D4 charges recomputed at each geometry
    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        wfni = wfn
        call disp_energy_only(moli,calc,wfni,er,error)
        if (allocated(error)) return

        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        wfni = wfn
        call disp_energy_only(moli,calc,wfni,el,error)
        if (allocated(error)) return

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"Dispersion gradient does not match numerical")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_disp

  subroutine test_numgrad_srb(error)
    !*************************************************************
    !* Caffeine: SRB gradient, direct plus CN chain rule, vs FD.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    real(wp),allocatable :: esrb(:)
    real(wp) :: er,el

    integer :: iat,ic

    call new(mol,caffeine_num,caffeine_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (cn(mol%nat),source=0.0_wp)
    allocate (dcndr(3,mol%nat,mol%nat),source=0.0_wp)
    allocate (dcndL(3,3,mol%nat),source=0.0_wp)
    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)
    allocate (esrb(mol%nat),source=0.0_wp)

    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    call calc%srb%get_engrad(mol,cn,dcndr,dcndL,esrb,gradient,sigma)

    !>-- numerical reference, with the CN recomputed at each geometry
    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call srb_energy_only(moli,calc,er)

        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call srb_energy_only(moli,calc,el)

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"SRB gradient does not match numerical")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_srb

  subroutine test_numgrad_eht_fixed(error)
    !*************************************************************
    !* Caffeine: direct EHT gradient with CN and charges frozen, which
    !* tests get_hamiltonian_gradient without the chain-rule contractions.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn,wfni
    real(wp),allocatable :: cn(:),qat(:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)
    real(wp),allocatable :: lattr(:,:),dEdcn(:),dEdq_at(:)
    real(wp),allocatable :: eao(:),eelec(:),wdensity(:,:,:)
    real(wp) :: cutoff,er,el,ts,nel
    type(integral_type) :: ints
    type(potential_type) :: pot
    class(solver_type),allocatable :: solver
    type(adjacency_list) :: list

    integer :: iat,ic

    call new(mol,caffeine_num,caffeine_xyz)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    !>-- reference CN and EEQ charges, held fixed throughout
    allocate (cn(mol%nat),source=0.0_wp)
    allocate (qat(mol%nat),source=0.0_wp)
    call calc%ncoord%get_cn(mol,cn)
    block
      type(eeq_model),allocatable :: mc_eeq
      real(wp),allocatable :: qloc(:),e_ies_at(:)
      allocate (mc_eeq)
      call new_eeq_model(mc_eeq,mol,error, &
         & chi=calc%eeq_chi,rad=calc%eeq_rad, &
         & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
      if (allocated(error)) return
      allocate (qloc(mol%nat),source=0.0_wp)
      allocate (e_ies_at(mol%nat),source=0.0_wp)
      call mc_eeq%solve(mol,error,cn,qloc,energy=e_ies_at,qvec=qat)
    end block
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call get_occupation(mol,calc%bas,calc%h0,wfn%nocc,wfn%n0at,wfn%n0sh)
    nel = sum(wfn%n0at)-mol%charge
    if (mod(mol%uhf,2) == mod(nint(nel),2)) then
      wfn%nuhf = mol%uhf
    else
      wfn%nuhf = mod(nint(nel),2)
    end if
    call get_alpha_beta_occupation(wfn%nocc,wfn%nuhf,wfn%nel(1),wfn%nel(2))

    allocate (selfenergy(calc%bas%nsh),source=0.0_wp)
    allocate (dsedcn(calc%bas%nsh),source=0.0_wp)
    allocate (dsedq(calc%bas%nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)

    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)

    call new_integral(ints,calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy,ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    call new_potential(pot,mol,calc%bas,wfn%nspin)
    call pot%reset
    call add_pot_to_h1(calc%bas,ints,pot,wfn%coeff)

    call ctx%new_solver(solver,ints%overlap,wfn%nel,wfn%kt)
    call next_density(wfn,solver,ints,ts,error)
    if (allocated(error)) then
      call ctx%delete_solver(solver)
      return
    end if

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)
    allocate (dEdcn(mol%nat),source=0.0_wp)
    allocate (dEdq_at(mol%nat),source=0.0_wp)
    allocate (wdensity(calc%bas%nao,calc%bas%nao,wfn%nspin),source=0.0_wp)

    call solver%get_wdensity(wfn%coeff,ints%overlap,wfn%emo,wfn%focc, &
       & wdensity,error)
    call ctx%delete_solver(solver)
    if (allocated(error)) return

    call get_hamiltonian_gradient_gfn0(mol,lattr,list,calc%bas,calc%h0, &
       & selfenergy,dsedcn,dsedq,pot,wfn%density,wdensity,dEdcn,dEdq_at, &
       & gradient,sigma)
    !>-- deliberately no gemv(dcndr,...) or gemv(dqdr,...): CN and charge are fixed

    !>-- numerical reference at the same frozen CN and charges
    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        wfni = wfn
        call eht_energy_fixed(ctx,moli,calc,wfni,cn,qat,er,error)
        if (allocated(error)) return

        moli = mol
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        wfni = wfn
        call eht_energy_fixed(ctx,moli,calc,wfni,cn,qat,el,error)
        if (allocated(error)) return

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"EHT direct gradient (fixed CN/q) does not match numerical")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_eht_fixed

  subroutine test_numgrad_caffeine(error)
    !*************************************************************
    !* Caffeine: total GFN0 gradient vs FD, at the sqrt(eps) 1.5e-8 bar.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)

    call new(mol,caffeine_num,caffeine_xyz)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call numdiff_grad(ctx,mol,calc,wfn,numgrad,error)
    if (allocated(error)) return

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"Total gradient does not match numerical gradient")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_caffeine

  subroutine test_numdipgrad_caffeine(error)
    !*****************************************************************
    !* Caffeine: GFN0 atomic polar tensor dipgrad(a,c,B) = dmu_a/dR_cB
    !* against central finite differences of the molecular dipole.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,dipr(3),dipl(3)
    real(wp),allocatable :: gradient(:,:),sigma(:,:)
    real(wp),allocatable :: dipgrad(:,:,:),numdip(:,:,:)
    integer :: iat,ic
    real(wp),parameter :: thr = 1.0e-6_wp

    call new(mol,caffeine_num,caffeine_xyz)

    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),sigma(3,3),source=0.0_wp)
    allocate (dipgrad(3,3,mol%nat),source=0.0_wp)
    allocate (numdip(3,3,mol%nat),source=0.0_wp)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient,sigma=sigma, &
       & verbosity=0,error=error,dipgrad=dipgrad)
    if (allocated(error)) return

    !>-- central finite differences of the dipole moment
    do iat = 1,mol%nat
      do ic = 1,3
        mol%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error, &
           & dipole=dipr)
        if (allocated(error)) return
        mol%xyz(ic,iat) = mol%xyz(ic,iat)-2*step
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error, &
           & dipole=dipl)
        if (allocated(error)) return
        mol%xyz(ic,iat) = mol%xyz(ic,iat)+step
        numdip(:,ic,iat) = (dipr-dipl)/(2*step)
      end do
    end do

    if (any(abs(dipgrad-numdip) > thr)) then
      call test_failed(error,"Analytic dipole gradient does not match finite differences")
      print '("  max difference:",es21.14)',maxval(abs(dipgrad-numdip))
    end if

  end subroutine test_numdipgrad_caffeine

  subroutine numdiff_grad(ctx,mol,calc,wfn,numgrad,error)
    !*************************************************************
    !* Total-energy gradient by central differences.
    !*************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(out) :: numgrad(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: iat,ic
    real(wp) :: er,el
    type(structure_type) :: moli
    type(wavefunction_type) :: wfni

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol
        wfni = wfn
        moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call gfn0_singlepoint(ctx,moli,calc,wfni,er,verbosity=0,error=error)
        if (allocated(error)) return

        moli = mol
        wfni = wfn
        moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call gfn0_singlepoint(ctx,moli,calc,wfni,el,verbosity=0,error=error)
        if (allocated(error)) return

        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do
  end subroutine numdiff_grad

  subroutine ies_energy_pbc(mol,calc,energy,error)
    !*************************************************************
    !* IES energy via multicharge EEQ, which supports PBC/Ewald.
    !*************************************************************
    use multicharge_model,only:new_eeq_model,eeq_model
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(out) :: energy
    type(error_type),allocatable,intent(out) :: error
    real(wp),allocatable :: cn(:),qat(:),qloc(:),e_at(:)
    type(eeq_model),allocatable :: mc_eeq
    allocate (cn(mol%nat),source=0.0_wp)
    allocate (qat(mol%nat),source=0.0_wp)
    allocate (qloc(mol%nat),source=0.0_wp)
    allocate (e_at(mol%nat),source=0.0_wp)
    call calc%ncoord%get_cn(mol,cn)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    call mc_eeq%solve(mol,error,cn,qloc,energy=e_at,qvec=qat)
    if (allocated(error)) return
    energy = sum(e_at)
  end subroutine ies_energy_pbc

  subroutine test_numgrad_bn_periodic(error)
    !*************************************************************
    !* Periodic cubic BN: total GFN0 gradient vs FD, with PBC active.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),sigma(:,:)

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (sigma(3,3),source=0.0_wp)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
    if (allocated(error)) return

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call numdiff_grad(ctx,mol,calc,wfn,numgrad,error)
    if (allocated(error)) return

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"Periodic gradient does not match numerical gradient")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
    end if

  end subroutine test_numgrad_bn_periodic

  subroutine test_numsigma_bn_periodic(error)
    !*************************************************************
    !* Periodic BN: GFN0 stress tensor against finite differences of
    !* all nine elementary uniform strains eps(jc,ic) = step.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    integer :: ic,jc
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,er,el
    real(wp) :: sigma(3,3),numsigma(3,3),eps(3,3)
    real(wp),allocatable :: gradient(:,:)
    real(wp),allocatable :: xyz(:,:)
    real(wp) :: lat(3,3)
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp, &
       &  0.0_wp,1.0_wp,0.0_wp, &
       &  0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (xyz(3,mol%nat))

    sigma(:,:) = 0.0_wp
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
       & sigma=sigma,verbosity=0,error=error)
    if (allocated(error)) return

    !>-- numerical sigma from central differences of uniform strain
    eps(:,:) = unity
    xyz(:,:) = mol%xyz
    lat(:,:) = mol%lattice
    numsigma(:,:) = 0.0_wp
    do ic = 1,3
      do jc = 1,3
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz(:,:) = matmul(eps,xyz)
        mol%lattice(:,:) = matmul(eps,lat)
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call gfn0_singlepoint(ctx,mol,calc,wfn,er,verbosity=0,error=error)
        if (allocated(error)) return

        eps(jc,ic) = eps(jc,ic)-2.0_wp*step
        mol%xyz(:,:) = matmul(eps,xyz)
        mol%lattice(:,:) = matmul(eps,lat)
        call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
        call gfn0_singlepoint(ctx,mol,calc,wfn,el,verbosity=0,error=error)
        if (allocated(error)) return

        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz(:,:) = xyz
        mol%lattice(:,:) = lat
        numsigma(jc,ic) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(sigma-numsigma) > thr_numgrad)) then
      call test_failed(error,"Stress tensor does not match numerical stress")
      print '("  analytical:")'
      print '(3es21.14)',sigma
      print '("  numerical:")'
      print '(3es21.14)',numsigma
      print '("  difference:")'
      print '(3es21.14)',sigma-numsigma
    end if

  end subroutine test_numsigma_bn_periodic

  subroutine test_numgrad_rep_pbc(error)
    !*************************************************************
    !* Repulsion gradient + sigma for periodic BN (PBC).
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: erep(:),gradient(:,:),numgrad(:,:),xyz0(:,:)
    real(wp) :: sigma(3,3),numsig(3,3),er,el,lat0(3,3),eps(3,3)
    type(container_cache) :: rcache
    integer :: iat,ic,jc
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (erep(mol%nat),source=0.0_wp)
    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (xyz0(3,mol%nat))
    sigma = 0.0_wp; xyz0 = mol%xyz; lat0 = mol%lattice

    call calc%repulsion%update(mol,rcache)
    call calc%repulsion%get_engrad(mol,rcache,erep,gradient,sigma)

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call rep_energy_only(moli,calc,er)
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call rep_energy_only(moli,calc,el)
        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"Repulsion (PBC) gradient does not match numerical")
      print '("  analytical:")',gradient; print '("  numerical:")',numgrad
      print '("  difference:")',gradient-numgrad; return
    end if

    eps = unity
    numsig = 0.0_wp
    do ic = 1,3
      do jc = 1,3
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call rep_energy_only(mol,calc,er)
        eps(jc,ic) = eps(jc,ic)-2.0_wp*step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call rep_energy_only(mol,calc,el)
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = xyz0; mol%lattice = lat0
        numsig(jc,ic) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(sigma-numsig) > thr_numgrad)) then
      call test_failed(error,"Repulsion (PBC) sigma does not match numerical")
      print '("  analytical sigma:")'; print '(3es21.14)',sigma
      print '("  numerical sigma:")'; print '(3es21.14)',numsig
      print '("  difference:")'; print '(3es21.14)',sigma-numsig
    end if
  end subroutine test_numgrad_rep_pbc

  subroutine test_numgrad_ies_pbc(error)
    !*************************************************************
    !* Multicharge EEQ (IES) gradient + sigma for periodic BN.
    !*************************************************************
    use multicharge_model,only:new_eeq_model,eeq_model
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: qat(:),qloc(:),e_at(:),dqdr(:,:,:),dqdL_mc(:,:,:)
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),xyz0(:,:)
    real(wp) :: sigma(3,3),numsig(3,3),er,el,lat0(3,3),eps(3,3)
    integer :: iat,ic,jc
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (cn(mol%nat),dcndr(3,mol%nat,mol%nat),dcndL(3,3,mol%nat),source=0.0_wp)
    allocate (qat(mol%nat),qloc(mol%nat),e_at(mol%nat),source=0.0_wp)
    allocate (dqdr(3,mol%nat,mol%nat),dqdL_mc(3,3,mol%nat),source=0.0_wp)
    allocate (gradient(3,mol%nat),numgrad(3,mol%nat),source=0.0_wp)
    allocate (xyz0(3,mol%nat))
    sigma = 0.0_wp; xyz0 = mol%xyz; lat0 = mol%lattice

    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error,chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL, &
       & energy=e_at,gradient=gradient,sigma=sigma,qvec=qat,dqdr=dqdr,dqdL=dqdL_mc)
    if (allocated(error)) return

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call ies_energy_pbc(moli,calc,er,error); if (allocated(error)) return
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call ies_energy_pbc(moli,calc,el,error); if (allocated(error)) return
        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"IES (PBC) gradient does not match numerical")
      print '("  analytical:")'; print '(3es21.14)',gradient
      print '("  numerical:")'; print '(3es21.14)',numgrad
      print '("  difference:")'; print '(3es21.14)',gradient-numgrad; return
    end if

    eps = unity; numsig = 0.0_wp
    do ic = 1,3
      do jc = 1,3
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call ies_energy_pbc(mol,calc,er,error); if (allocated(error)) return
        eps(jc,ic) = eps(jc,ic)-2.0_wp*step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call ies_energy_pbc(mol,calc,el,error); if (allocated(error)) return
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = xyz0; mol%lattice = lat0
        numsig(jc,ic) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(sigma-numsig) > thr_numgrad)) then
      call test_failed(error,"IES (PBC) sigma does not match numerical")
      print '("  analytical sigma:")'; print '(3es21.14)',sigma
      print '("  numerical sigma:")'; print '(3es21.14)',numsig
      print '("  difference:")'; print '(3es21.14)',sigma-numsig
    end if
  end subroutine test_numgrad_ies_pbc

  subroutine test_numgrad_disp_pbc(error)
    !*************************************************************
    !* D4 dispersion gradient + sigma for periodic BN (PBC).
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn,wfni
    real(wp),allocatable :: edisp(:),gradient(:,:),numgrad(:,:),xyz0(:,:)
    real(wp),allocatable :: qat_d4(:),dqdr_d4(:,:,:),dqdL_d4(:,:,:),dEdq_d4(:)
    real(wp) :: sigma(3,3),numsig(3,3),er,el,lat0(3,3),eps(3,3)
    type(container_cache) :: dcache
    integer :: iat,ic,jc
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)

    allocate (edisp(mol%nat),gradient(3,mol%nat),numgrad(3,mol%nat),source=0.0_wp)
    allocate (qat_d4(mol%nat),dEdq_d4(mol%nat),source=0.0_wp)
    allocate (dqdr_d4(3,mol%nat,mol%nat),dqdL_d4(3,3,mol%nat),source=0.0_wp)
    allocate (xyz0(3,mol%nat))
    sigma = 0.0_wp; xyz0 = mol%xyz; lat0 = mol%lattice

    call calc%dispersion%update(mol,dcache)
    select type (disp => calc%dispersion)
    class is (d4_dispersion)
      call get_charges(disp%model%mchrg,mol,error,qat_d4,dqdr_d4,dqdL_d4)
      if (allocated(error)) return
      wfn%qat(:,1) = qat_d4
      call get_dispersion_gradient_dEdq(disp,mol,dcache,wfn,gradient,sigma,dEdq_d4)
      call gemv(dqdr_d4,dEdq_d4,gradient,beta=1.0_wp)
      do iat = 1,mol%nat
        sigma(:,:) = sigma(:,:)+dEdq_d4(iat)*dqdL_d4(:,:,iat)
      end do
    class default
      call test_failed(error,"dispersion is not d4_dispersion"); return
    end select

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)+step; wfni = wfn
        call disp_energy_only(moli,calc,wfni,er,error); if (allocated(error)) return
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)-step; wfni = wfn
        call disp_energy_only(moli,calc,wfni,el,error); if (allocated(error)) return
        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"D4 (PBC) gradient does not match numerical")
      print '("  analytical:")'; print '(3es21.14)',gradient
      print '("  numerical:")'; print '(3es21.14)',numgrad
      print '("  difference:")'; print '(3es21.14)',gradient-numgrad; return
    end if

    eps = unity; numsig = 0.0_wp
    do ic = 1,3
      do jc = 1,3
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        wfni = wfn
        call disp_energy_only(mol,calc,wfni,er,error); if (allocated(error)) return
        eps(jc,ic) = eps(jc,ic)-2.0_wp*step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        wfni = wfn
        call disp_energy_only(mol,calc,wfni,el,error); if (allocated(error)) return
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = xyz0; mol%lattice = lat0
        numsig(jc,ic) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(sigma-numsig) > thr_numgrad)) then
      call test_failed(error,"D4 (PBC) sigma does not match numerical")
      print '("  analytical sigma:")'; print '(3es21.14)',sigma
      print '("  numerical sigma:")'; print '(3es21.14)',numsig
      print '("  difference:")'; print '(3es21.14)',sigma-numsig
    end if
  end subroutine test_numgrad_disp_pbc

  subroutine test_numgrad_srb_pbc(error)
    !*************************************************************
    !* SRB gradient + sigma for periodic BN (PBC).
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: esrb(:),gradient(:,:),numgrad(:,:),xyz0(:,:)
    real(wp) :: sigma(3,3),numsig(3,3),er,el,lat0(3,3),eps(3,3)
    integer :: iat,ic,jc
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    allocate (cn(mol%nat),dcndr(3,mol%nat,mol%nat),dcndL(3,3,mol%nat),source=0.0_wp)
    allocate (esrb(mol%nat),gradient(3,mol%nat),numgrad(3,mol%nat),source=0.0_wp)
    allocate (xyz0(3,mol%nat))
    sigma = 0.0_wp; xyz0 = mol%xyz; lat0 = mol%lattice

    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    call calc%srb%get_engrad(mol,cn,dcndr,dcndL,esrb,gradient,sigma)

    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)+step
        call srb_energy_only(moli,calc,er)
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)-step
        call srb_energy_only(moli,calc,el)
        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"SRB (PBC) gradient does not match numerical")
      print '("  analytical:")'; print '(3es21.14)',gradient
      print '("  numerical:")'; print '(3es21.14)',numgrad
      print '("  difference:")'; print '(3es21.14)',gradient-numgrad; return
    end if

    eps = unity; numsig = 0.0_wp
    do ic = 1,3
      do jc = 1,3
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call srb_energy_only(mol,calc,er)
        eps(jc,ic) = eps(jc,ic)-2.0_wp*step
        mol%xyz = matmul(eps,xyz0); mol%lattice = matmul(eps,lat0)
        call srb_energy_only(mol,calc,el)
        eps(jc,ic) = eps(jc,ic)+step
        mol%xyz = xyz0; mol%lattice = lat0
        numsig(jc,ic) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(sigma-numsig) > thr_numgrad)) then
      call test_failed(error,"SRB (PBC) sigma does not match numerical")
      print '("  analytical sigma:")'; print '(3es21.14)',sigma
      print '("  numerical sigma:")'; print '(3es21.14)',numsig
      print '("  difference:")'; print '(3es21.14)',sigma-numsig
    end if
  end subroutine test_numgrad_srb_pbc

  subroutine test_numgrad_eht_pbc(error)
    !*************************************************************
    !* Periodic BN: direct EHT gradient with CN and charges frozen, isolating
    !* get_hamiltonian_gradient_gfn0 under PBC.  The frozen-CN/q sigma is
    !* computed here but left unchecked.
    !*************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(context_type) :: ctx
    type(structure_type) :: mol,moli
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn,wfni
    real(wp),allocatable :: cn(:),qat(:),dcndr_dummy(:,:,:),dcndl_dummy(:,:,:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),allocatable :: gradient(:,:),numgrad(:,:),xyz0(:,:)
    real(wp),allocatable :: lattr(:,:),dEdcn(:),dEdq_at(:)
    real(wp),allocatable :: wdensity(:,:,:)
    real(wp) :: sigma(3,3),numsig(3,3),er,el,cutoff,ts,nel
    real(wp) :: lat0(3,3),eps(3,3)
    type(integral_type) :: ints
    type(potential_type) :: pot
    class(solver_type),allocatable :: solver
    type(adjacency_list) :: list
    integer :: iat,ic,jc
    real(wp),parameter :: unity(3,3) = reshape( &
       & [1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp],shape(unity))

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return

    !>-- reference CN and EEQ charges, held fixed throughout
    allocate (cn(mol%nat),source=0.0_wp)
    allocate (qat(mol%nat),source=0.0_wp)
    allocate (dcndr_dummy(3,mol%nat,mol%nat),source=0.0_wp)
    allocate (dcndl_dummy(3,3,mol%nat),source=0.0_wp)
    call calc%ncoord%get_cn(mol,cn,dcndr_dummy,dcndl_dummy)
    deallocate (dcndr_dummy,dcndl_dummy)

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call get_occupation(mol,calc%bas,calc%h0,wfn%nocc,wfn%n0at,wfn%n0sh)
    nel = sum(wfn%n0at)-mol%charge
    if (mod(mol%uhf,2) == mod(nint(nel),2)) then
      wfn%nuhf = mol%uhf
    else
      wfn%nuhf = mod(nint(nel),2)
    end if
    call get_alpha_beta_occupation(wfn%nocc,wfn%nuhf,wfn%nel(1),wfn%nel(2))

    allocate (selfenergy(calc%bas%nsh),source=0.0_wp)
    allocate (dsedcn(calc%bas%nsh),source=0.0_wp)
    allocate (dsedq(calc%bas%nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)

    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)

    call new_integral(ints,calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy,ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    call new_potential(pot,mol,calc%bas,wfn%nspin)
    call pot%reset
    call add_pot_to_h1(calc%bas,ints,pot,wfn%coeff)

    call ctx%new_solver(solver,ints%overlap,wfn%nel,wfn%kt)
    call next_density(wfn,solver,ints,ts,error)
    if (allocated(error)) then
      call ctx%delete_solver(solver)
      return
    end if

    allocate (gradient(3,mol%nat),source=0.0_wp)
    allocate (numgrad(3,mol%nat),source=0.0_wp)
    allocate (dEdcn(mol%nat),source=0.0_wp)
    allocate (dEdq_at(mol%nat),source=0.0_wp)
    allocate (wdensity(calc%bas%nao,calc%bas%nao,wfn%nspin),source=0.0_wp)
    sigma = 0.0_wp

    call solver%get_wdensity(wfn%coeff,ints%overlap,wfn%emo,wfn%focc, &
       & wdensity,error)
    call ctx%delete_solver(solver)
    if (allocated(error)) return

    call get_hamiltonian_gradient_gfn0(mol,lattr,list,calc%bas,calc%h0, &
       & selfenergy,dsedcn,dsedq,pot,wfn%density,wdensity,dEdcn,dEdq_at, &
       & gradient,sigma)
    !>-- deliberately no gemv(dcndr,...) and no sigma += dEdcn*dcndL

    !>-- numerical reference at the same frozen CN and charges
    allocate (xyz0(3,mol%nat))
    xyz0 = mol%xyz; lat0 = mol%lattice
    do iat = 1,mol%nat
      do ic = 1,3
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)+step; wfni = wfn
        call eht_energy_fixed(ctx,moli,calc,wfni,cn,qat,er,error)
        if (allocated(error)) return
        moli = mol; moli%xyz(ic,iat) = mol%xyz(ic,iat)-step; wfni = wfn
        call eht_energy_fixed(ctx,moli,calc,wfni,cn,qat,el,error)
        if (allocated(error)) return
        numgrad(ic,iat) = 0.5_wp*(er-el)/step
      end do
    end do

    if (any(abs(gradient-numgrad) > thr_numgrad)) then
      call test_failed(error,"EHT direct gradient (PBC, fixed CN/q) does not match numerical")
      print '("  analytical:")'
      print '(3es21.14)',gradient
      print '("  numerical:")'
      print '(3es21.14)',numgrad
      print '("  difference:")'
      print '(3es21.14)',gradient-numgrad
      return
    end if

  end subroutine test_numgrad_eht_pbc

  !>-- Implicit solvation (ALPB/GBSA, GFN2 parameters) of the GFN0 EEQ charges

  subroutine solv_mol(which,mol)
    !*****************************************************************
    !* Solvation probes: 1 water, 2 formamide, 3 acetate anion.
    !*****************************************************************
    integer,intent(in) :: which
    type(structure_type),intent(out) :: mol
    select case (which)
    case (1)
      call new(mol,wat_num,wat_xyz*aatoau)
    case (2)
      call new(mol,fa_num,fa_xyz*aatoau)
    case default
      call new(mol,ac_num,ac_xyz*aatoau,charge=-1.0_wp)
    end select
  end subroutine solv_mol

  subroutine solv_energy(which,model,solvent,energy,error,cncut)
    !*****************************************************************
    !* Solvated GFN0 total energy; cncut replaces the CN by one with the
    !* xtb log-cut at that value.
    !*****************************************************************
    integer,intent(in) :: which
    character(len=*),intent(in) :: model,solvent
    real(wp),intent(out) :: energy
    type(error_type),allocatable,intent(out) :: error
    real(wp),intent(in),optional :: cncut
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn

    call solv_mol(which,mol)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    if (present(cncut)) then
      call new_ncoord(calc%ncoord,mol,cn_count_type=cn_count%erf,error=error, &
         & kcn=7.5_wp,cut=cncut)
      if (allocated(error)) return
    end if
    if (len_trim(model) > 0) then
      call add_gfn0_solvation(calc,mol,model,solvent,error)
      if (allocated(error)) return
    end if
    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error)
  end subroutine solv_energy

  subroutine test_dense_eeq_gas(error)
    !*****************************************************************
    !* Dense EEQ solve without solvation vs multicharge on caffeine: charges,
    !* energy, gradient, sigma, dq/dR and dq/dL.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(eeq_model) :: mc_eeq
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),qloc(:),eat(:)
    real(wp),allocatable :: q1(:),q2(:),g1(:,:),g2(:,:),dq1(:,:,:),dq2(:,:,:)
    real(wp),allocatable :: dl1(:,:,:),dl2(:,:,:)
    real(wp) :: e1,s1(3,3),s2(3,3),dev
    integer :: nat
    real(wp),parameter :: thr = 1.0e-11_wp

    call new(mol,caffeine_num,caffeine_xyz)
    nat = mol%nat
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call new_eeq_model(mc_eeq,mol,error,chi=calc%eeq_chi,rad=calc%eeq_rad, &
       & eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat),qloc(nat),eat(nat),q1(nat),q2(nat))
    allocate (g1(3,nat),g2(3,nat),dq1(3,nat,nat),dq2(3,nat,nat),dl1(3,3,nat),dl2(3,3,nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    qloc = 0.0_wp; eat = 0.0_wp; g1 = 0.0_wp; g2 = 0.0_wp; s1 = 0.0_wp; s2 = 0.0_wp
    call solvated_eeq(mc_eeq,mol,cn,dcndr,q1,e1,error,gradient=g1,sigma=s1, &
       & dqdr=dq1,dqdL=dl1)
    if (allocated(error)) return
    call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL,energy=eat,gradient=g2, &
       & sigma=s2,qvec=q2,dqdr=dq2,dqdL=dl2)
    if (allocated(error)) return
    dev = max(maxval(abs(q1-q2)),abs(e1-sum(eat)),maxval(abs(g1-g2)), &
       & maxval(abs(s1-s2)),maxval(abs(dq1-dq2)),maxval(abs(dl1-dl2)))
    print '("  max deviation dense EEQ vs multicharge =",es12.4)',dev
    call check(error,dev,0.0_wp,thr=thr,message="dense EEQ solve disagrees with multicharge")
  end subroutine test_dense_eeq_gas

  subroutine test_e_alpb(error)
    !*****************************************************************
    !* ALPB(water) total energies of formamide and the acetate anion.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    real(wp) :: energy
    real(wp),parameter :: ref(2) = [-9.9952661931434_wp,-14.031744295721_wp]
    integer :: k
    do k = 2,3
      call solv_energy(k,"alpb","water",energy,error)
      if (allocated(error)) return
      print '("  ALPB(water) mol",i0,"  E =",f20.12)',k,energy
      call check(error,energy,ref(k-1),thr=1.0e-9_wp)
      if (allocated(error)) return
    end do
  end subroutine test_e_alpb

  subroutine test_e_gbsa(error)
    !*****************************************************************
    !* GBSA(water) total energies of formamide and the acetate anion.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    real(wp) :: energy
    real(wp),parameter :: ref(2) = [-9.9924533331850_wp,-14.031320741841_wp]
    integer :: k
    do k = 2,3
      call solv_energy(k,"gbsa","water",energy,error)
      if (allocated(error)) return
      print '("  GBSA(water) mol",i0,"  E =",f20.12)',k,energy
      call check(error,energy,ref(k-1),thr=1.0e-9_wp)
      if (allocated(error)) return
    end do
  end subroutine test_e_gbsa

  subroutine test_gbsa_vs_xtb(error)
    !*****************************************************************
    !* Gas-phase and GBSA total energies against xtb 6.7.1 (--gfn 0 [--gbsa]),
    !* with the CN cut at 8 that xtb applies and this GFN0 does not.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    real(wp) :: energy
    integer :: k
    integer,parameter :: mols(8) = [1,2,3,1,2,2,3,3]
    character(len=8),parameter :: solvents(8) = [character(len=8) :: &
       & "gas","gas","gas","water","water","methanol","water","thf"]
    real(wp),parameter :: ref(8) = [-4.366773861538_wp,-9.983706900831_wp, &
       & -13.930006996422_wp,-4.365547013496_wp,-9.992573795546_wp, &
       & -9.992022690526_wp,-14.031506595076_wp,-14.016141425356_wp]
    real(wp),parameter :: thr = 1.0e-7_wp
    do k = 1,8
      call solv_energy(mols(k),merge("gbsa","    ",k > 3),trim(solvents(k)),energy,error, &
         & cncut=8.0_wp)
      if (allocated(error)) return
      print '("  GBSA(",a,") mol",i0,"  E =",f20.12,"  xtb diff =",es11.3)', &
         & trim(solvents(k)),mols(k),energy,energy-ref(k)
      call check(error,energy,ref(k),thr=thr, &
         & message="solvated GFN0 energy disagrees with xtb")
      if (allocated(error)) return
    end do
  end subroutine test_gbsa_vs_xtb

  subroutine solv_numgrad(model,error)
    !*****************************************************************
    !* Solvated total gradient vs central FD of the energy, water, formamide
    !* and the acetate anion.
    !*****************************************************************
    character(len=*),intent(in) :: model
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp),allocatable :: gradient(:,:),numgrad(:,:)
    real(wp) :: energy,sigma(3,3)
    integer :: k

    do k = 1,3
      call solv_mol(k,mol)
      call new_gfn0_calculator(calc,mol,error)
      if (allocated(error)) return
      call add_gfn0_solvation(calc,mol,model,"water",error)
      if (allocated(error)) return
      if (allocated(gradient)) deallocate (gradient,numgrad)
      allocate (gradient(3,mol%nat),numgrad(3,mol%nat),source=0.0_wp)
      sigma = 0.0_wp
      call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
      call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient, &
         & sigma=sigma,verbosity=0,error=error)
      if (allocated(error)) return
      call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
      call numdiff_grad(ctx,mol,calc,wfn,numgrad,error)
      if (allocated(error)) return
      print '("  ",a," mol",i0,"  max|g - g_num| =",es12.4)',model,k, &
         & maxval(abs(gradient-numgrad))
      if (any(abs(gradient-numgrad) > thr_numgrad)) then
        call test_failed(error,"solvated gradient does not match numerical gradient")
        return
      end if
    end do
  end subroutine solv_numgrad

  subroutine test_numgrad_alpb(error)
    !*****************************************************************
    !* ALPB(water) gradient vs FD.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call solv_numgrad("alpb",error)
  end subroutine test_numgrad_alpb

  subroutine test_numgrad_gbsa(error)
    !*****************************************************************
    !* GBSA(water) gradient vs FD.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    call solv_numgrad("gbsa",error)
  end subroutine test_numgrad_gbsa

  subroutine test_numdipgrad_solv(error)
    !*****************************************************************
    !* Solvated atomic polar tensor vs FD of the dipole: ALPB formamide,
    !* GBSA acetate anion.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(context_type) :: ctx
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc
    type(wavefunction_type) :: wfn
    real(wp) :: energy,dipr(3),dipl(3),sigma(3,3)
    real(wp),allocatable :: gradient(:,:),dipgrad(:,:,:),numdip(:,:,:)
    integer :: iat,ic,k
    character(len=4),parameter :: models(2) = ["alpb","gbsa"]
    real(wp),parameter :: thr = 1.0e-6_wp

    do k = 1,2
      call solv_mol(k+1,mol)
      call new_gfn0_calculator(calc,mol,error)
      if (allocated(error)) return
      call add_gfn0_solvation(calc,mol,models(k),"water",error)
      if (allocated(error)) return
      if (allocated(gradient)) deallocate (gradient,dipgrad,numdip)
      allocate (gradient(3,mol%nat),source=0.0_wp)
      allocate (dipgrad(3,3,mol%nat),numdip(3,3,mol%nat),source=0.0_wp)
      sigma = 0.0_wp
      call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
      call gfn0_singlepoint(ctx,mol,calc,wfn,energy,gradient=gradient,sigma=sigma, &
         & verbosity=0,error=error,dipgrad=dipgrad)
      if (allocated(error)) return
      do iat = 1,mol%nat
        do ic = 1,3
          mol%xyz(ic,iat) = mol%xyz(ic,iat)+step
          call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
          call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error, &
             & dipole=dipr)
          if (allocated(error)) return
          mol%xyz(ic,iat) = mol%xyz(ic,iat)-2*step
          call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
          call gfn0_singlepoint(ctx,mol,calc,wfn,energy,verbosity=0,error=error, &
             & dipole=dipl)
          if (allocated(error)) return
          mol%xyz(ic,iat) = mol%xyz(ic,iat)+step
          numdip(:,ic,iat) = (dipr-dipl)/(2*step)
        end do
      end do
      print '("  ",a," mol",i0,"  max|APT - FD| =",es12.4)',models(k),k+1, &
         & maxval(abs(dipgrad-numdip))
      if (any(abs(dipgrad-numdip) > thr)) then
        call test_failed(error,"solvated dipole gradient does not match finite differences")
        return
      end if
    end do
  end subroutine test_numdipgrad_solv

  subroutine test_solv_periodic(error)
    !*****************************************************************
    !* Solvation on a periodic structure must be refused.
    !*****************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(error_type),allocatable :: err
    type(structure_type) :: mol
    type(gfn0_calculator) :: calc

    call new(mol,bn_num,bn_xyz,lattice=bn_lattice)
    call new_gfn0_calculator(calc,mol,error)
    if (allocated(error)) return
    call add_gfn0_solvation(calc,mol,"alpb","water",err)
    if (.not.allocated(err)) call test_failed(error, &
       & "periodic structure with implicit solvation was not refused")
  end subroutine test_solv_periodic

end module test_gfn0_xtb
