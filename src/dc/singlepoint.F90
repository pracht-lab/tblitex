! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Divide-and-conquer xTB single points: dc_scc_singlepoint_impl (GFN1/GFN2,
!> mirroring tblite's xtb_singlepoint) or the one-shot dc_gfn0_singlepoint_impl.
module tblitex_dc_singlepoint
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use mctc_io_convert,only:autoaa
  use tblite_adjlist,only:adjacency_list,new_adjacency_list
  use tblite_basis_type,only:get_cutoff,basis_type
  use tblite_blas,only:gemv,gemm
  use tblite_container,only:container_cache
  use tblite_context,only:context_type,escape
  use tblite_cutoff,only:get_lattice_points
  use tblitex_dc_density,only:get_dc_fermi_level,assemble_dc_density, &
     & assemble_dc_energy_weighted_density,get_dc_partition_gradient
  use tblitex_dc_native_iterator,only:dc_native_scc_loop
  use tblitex_dc_local,only:build_gfn0_local_hamiltonian,solve_local_subsystem
  use tblitex_dc_mpi,only:dc_mpi_env,dc_mpi_allreduce_inplace,dc_mpi_allgatherv_evals
  use tblitex_dc_partition,only:new_dc_partition
  use tblitex_dc_type,only:dc_calculator_type,dc_subsystem_type
  use tblite_disp,only:d4_dispersion
  use tblitex_gfn0_d4,only:get_dispersion_gradient_dEdq
  use tblitex_gfn0_h0,only:get_hamiltonian_gradient_gfn0
  use tblite_integral_type,only:integral_type,new_integral
  use tblite_output_format,only:format_string
  use tblite_scf,only:potential_type,new_potential
  use tblite_scf_info,only:scf_info
  use tblite_scf_iterator,only:get_electronic_energy,reduce,next_density
  use tblite_scf_potential,only:add_pot_to_h1
  use tblite_scf_solver,only:solver_type
  use tblite_results,only:results_type
  use tblite_timer,only:timer_type,format_time
  use tblite_wavefunction,only:wavefunction_type,new_wavefunction,shell_partition, &
     & get_alpha_beta_occupation,magnet_to_updown,updown_to_magnet
  use tblite_xtb_h0,only:get_selfenergy, &
     & get_hamiltonian,get_occupation,get_hamiltonian_gradient
  use multicharge,only:get_charges
  use multicharge_model,only:eeq_model,new_eeq_model
  implicit none
  private

  public :: dc_xtb_singlepoint

  real(wp),parameter :: cn_cutoff = 25.0_wp

  character(len=*),parameter :: real_format = "(es20.13)"
  character(len=30),parameter :: &
    label_halogen = "halogen bonding energy", &
    label_repulsion = "repulsion energy", &
    label_dispersion = "dispersion energy", &
    label_other = "interaction energy", &
    label_charge = "molecular charge", &
    label_electrons = "number of electrons", &
    label_unpaired = "number of unpaired electrons", &
    label_wavefunction = "wavefunction", &
    label_dc_density_mix = "DC density mixing", &
    label_cutoff = "integral cutoff", &
    label_energy_convergence = "energy convergence", &
    label_charge_convergence = "charge convergence", &
    label_electronic = "electronic energy", &
    label_e_h0 = "  Tr(D*H0) energy", &
    label_e_coulomb = "  Coulomb energy (IES+AES)", &
    label_e_disp_sc = "  dispersion energy (SC)", &
    label_e_inter = "  interaction energy (SC)", &
    label_e_rep_sc = "  repulsion energy (SC,q-dep)", &
    label_e_spin = "  spin polarization energy", &
    label_e_ts = "  el. entropy (-T*S)", &
    label_total = "total energy"

contains

  subroutine dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy,energy,gradient,sigma, &
        & verbosity,mpi,results,orbitals)
    !*****************************************************************************
    !* DC-xTB dispatcher: GFN0 when dc%gfn0_calc is allocated, SCC otherwise.
    !* The optional QM data costs extra work, `orbitals` a full diagonalisation.
    !*****************************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(dc_calculator_type),intent(inout) :: dc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(in) :: accuracy
    real(wp),intent(out) :: energy
    real(wp),contiguous,intent(out),optional :: gradient(:,:)
    real(wp),contiguous,intent(out),optional :: sigma(:,:)
    integer,intent(in),optional :: verbosity
    type(dc_mpi_env),intent(in),optional :: mpi
    type(results_type),intent(inout),optional :: results
    logical,intent(in),optional :: orbitals

    if (allocated(dc%gfn0_calc)) then
      call dc_gfn0_singlepoint_impl(ctx,mol,dc,wfn,accuracy,energy,gradient,sigma, &
         & verbosity,mpi,results,orbitals)
    else
      call dc_scc_singlepoint_impl(ctx,mol,dc,wfn,accuracy,energy,gradient,sigma, &
         & verbosity,mpi,results,orbitals)
    end if

  end subroutine dc_xtb_singlepoint

  subroutine dc_full_system_diag(ctx,ints,wfn,error)
    !*****************************************************************************
    !* On-request O(N^3) diagonalisation of (F, S), F already assembled in
    !* wfn%coeff. Fills wfn%emo/focc/coeff and the global density.
    !*****************************************************************************
    type(context_type),intent(inout) :: ctx
    type(integral_type),intent(in) :: ints
    type(wavefunction_type),intent(inout) :: wfn
    type(error_type),allocatable,intent(out) :: error
    class(solver_type),allocatable :: solver
    real(wp) :: ts
    call ctx%new_solver(solver,ints%overlap,wfn%nel,wfn%kt)
    call next_density(wfn,solver,ints,ts,error)
    call ctx%delete_solver(solver)
  end subroutine dc_full_system_diag

  subroutine dc_scc_singlepoint_impl(ctx,mol,dc,wfn,accuracy,energy,gradient,sigma, &
        & verbosity,mpi,results,orbitals)
    !*****************************************************************************
    !* DC-SCC single point for GFN1 and GFN2: non-electronic terms, SCC loop,
    !* gradient. energy [Eh], gradient [3,nat], sigma [3,3].
    !*****************************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(dc_calculator_type),intent(inout) :: dc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(in) :: accuracy
    real(wp),intent(out) :: energy
    real(wp),contiguous,intent(out),optional :: gradient(:,:)
    real(wp),contiguous,intent(out),optional :: sigma(:,:)
    integer,intent(in),optional :: verbosity
    type(dc_mpi_env),intent(in),optional :: mpi
    type(results_type),intent(inout),optional :: results
    logical,intent(in),optional :: orbitals

    logical :: grad,converged
    integer :: prlevel
    real(wp) :: cutoff,nel,e_fermi(2)
    real(wp) :: econv,pconv
    real(wp),allocatable :: energies(:),edisp(:),erep(:),exbond(:),eint(:),eelec(:)
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),dEdcn(:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),lattr(:,:),wdensity(:,:,:)
    real(wp),allocatable :: dEdad(:,:),dEdcnbas(:),dEdqbas(:),dEdq(:)
    type(integral_type) :: ints
    type(potential_type) :: pot
    type(container_cache),allocatable :: ccache,dcache,icache,hcache,rcache
    type(timer_type) :: timer
    type(error_type),allocatable :: error
    type(scf_info) :: info
    type(adjacency_list) :: list

    call timer%push("total")

    if (present(verbosity)) then
      prlevel = verbosity
    else
      prlevel = ctx%verbosity
    end if

    grad = present(gradient).and.present(sigma)

    if (prlevel > 0) then
      call ctx%message(dc%calc%info(prlevel," | "))
      call ctx%message("")
    end if

    allocate(energies(mol%nat),source=0.0_wp)
    allocate(erep(mol%nat),source=0.0_wp)
    allocate(edisp(mol%nat),source=0.0_wp)
    allocate(eint(mol%nat),source=0.0_wp)
    allocate(exbond(mol%nat),source=0.0_wp)
    if (grad) then
      gradient(:,:) = 0.0_wp
      sigma(:,:) = 0.0_wp
    end if


    call get_occupation(mol,dc%calc%bas,dc%calc%h0,wfn%nocc,wfn%n0at,wfn%n0sh)
    nel = sum(wfn%n0at)-mol%charge
    if (mod(mol%uhf,2) == mod(nint(nel),2)) then
      wfn%nuhf = mol%uhf
    else
      if (mol%uhf /= 0) then
        call fatal_error(error,"Total number of electrons ("// &
           & format_string(nint(nel),"(i0)")//") and number unpaired electrons ("// &
           & format_string(mol%uhf,"(i0)")//") is not compatible")
        call ctx%set_error(error)
        return
      end if
      wfn%nuhf = mod(nint(nel),2)
    end if
    call get_alpha_beta_occupation(wfn%nocc,wfn%nuhf,wfn%nel(1),wfn%nel(2))

    !>-- DC partition: geometry-only, built before any energies; the cutoff and
    !>   lattice points set up here are reused for the Hamiltonian below
    call timer%push("dc-partition")
    cutoff = get_cutoff(dc%calc%bas,accuracy)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_dc_partition(dc,mol,dc%calc%bas,lattr)
    if (prlevel > 1) call print_dc_partition_box(ctx,dc,mol%nat)
    call timer%pop

    if (allocated(dc%calc%halogen)) then
      call timer%push("halogen")
      allocate(hcache)
      call dc%calc%halogen%update(mol,hcache)
      call dc%calc%halogen%get_engrad(mol,hcache,exbond,gradient,sigma)
      if (prlevel > 1 .and. abs(sum(exbond)) > epsilon(0.0_wp)) &
        call ctx%message(label_halogen//format_string(sum(exbond),real_format)//" Eh")
      energies(:) = energies+exbond
      call timer%pop
    end if

    if (allocated(dc%calc%repulsion)) then
      call timer%push("repulsion")
      allocate(rcache)
      call dc%calc%repulsion%update(mol,rcache)
      call dc%calc%repulsion%get_engrad(mol,rcache,erep,gradient,sigma)
      if (prlevel > 1 .and. abs(sum(erep)) > epsilon(0.0_wp)) &
        call ctx%message(label_repulsion//format_string(sum(erep),real_format)//" Eh")
      energies(:) = energies+erep
      call timer%pop
    end if

    if (allocated(dc%calc%dispersion)) then
      call timer%push("dispersion")
      allocate(dcache)
      call dc%calc%dispersion%update(mol,dcache)
      call dc%calc%dispersion%get_engrad(mol,dcache,edisp,gradient,sigma)
      if (prlevel > 1 .and. abs(sum(edisp)) > epsilon(0.0_wp)) &
        call ctx%message(label_dispersion//format_string(sum(edisp),real_format)//" Eh")
      energies(:) = energies+edisp
      call timer%pop
    end if

    if (allocated(dc%calc%interactions)) then
      call timer%push("interactions")
      allocate(icache)
      call dc%calc%interactions%update(mol,icache)
      call dc%calc%interactions%get_engrad(mol,icache,eint,gradient,sigma)
      if (prlevel > 1 .and. abs(sum(eint)) > epsilon(0.0_wp)) &
        call ctx%message(label_other//format_string(sum(eint),real_format)//" Eh")
      energies(:) = energies+eint
      call timer%pop
    end if

    call new_potential(pot,mol,dc%calc%bas,wfn%nspin)
    if (allocated(dc%calc%coulomb)) then
      allocate(ccache)
      call timer%push("coulomb")
      call dc%calc%coulomb%update(mol,ccache)
      call timer%pop
    end if

    if (prlevel > 1) then
      call ctx%message(label_charge//format_string(mol%charge,real_format)//" e")
      call ctx%message(label_electrons//format_string(wfn%nocc,real_format)//" e")
      call ctx%message(label_unpaired//format_string(wfn%nuhf,real_format)//" e")
      if (wfn%nspin == 1) then
        call ctx%message(label_wavefunction//" restricted")
      else
        call ctx%message(label_wavefunction//" unrestricted")
      end if
    end if

    !>-- Global H0 and S, once per geometry
    call timer%push("hamiltonian")
    if (allocated(dc%calc%ncoord)) then
      allocate(cn(mol%nat))
      if (grad) then
        allocate(dcndr(3,mol%nat,mol%nat),dcndL(3,3,mol%nat))
      end if
      call dc%calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    end if

    allocate(selfenergy(dc%calc%bas%nsh),dsedcn(dc%calc%bas%nsh))
    call get_selfenergy(dc%calc%h0,mol%id,dc%calc%bas%ish_at,dc%calc%bas%nsh_id, &
       & cn=cn,selfenergy=selfenergy,dsedcn=dsedcn)


    call new_adjacency_list(list,mol,lattr,cutoff)

    !>-- SCC thresholds as in tblite's xtb_singlepoint
    econv = 1.0e-6_wp*accuracy
    pconv = 2.0e-5_wp*accuracy

    if (prlevel > 1) then
      call ctx%message(label_cutoff//format_string(cutoff,real_format)//" bohr")
      call ctx%message(label_energy_convergence// &
         & format_string(econv,real_format)//" Eh")
      call ctx%message(label_charge_convergence// &
         & format_string(pconv,real_format)//" e")
    end if


    call new_integral(ints,dc%calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,dc%calc%bas,dc%calc%h0,selfenergy,ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    call timer%pop

    call timer%push("dc-scc")
    allocate(eelec(mol%nat),source=0.0_wp)

    converged = .false.
    info = dc%calc%variable_info()
    call dc_native_scc_loop(ctx,mol,dc,wfn,ints,pot,ccache,dcache,icache,eelec, &
       & dc%calc%max_iter,econv,pconv,prlevel, &
       & use_multipoles=(info%dipole /= 0),error=error,timer=timer, &
       & rcache=rcache,mpi=mpi,converged_out=converged)
    if (allocated(error)) then
      call ctx%set_error(error)
      call timer%pop
      return
    end if

    !>-- An unconverged DC-SCC is fatal: a caller differencing the gradients
    !>   would otherwise build its matrix from a meaningless density
    if (.not.converged) then
      call fatal_error(error,"DC-SCC not converged in "// &
         & format_string(dc%calc%max_iter,"(i0)")//" cycles")
      call ctx%set_error(error)
      call timer%pop
      return
    end if

    energies(:) = energies+eelec
    energy = sum(energies)
    call timer%pop

    if (prlevel > 1) then
      call ctx%message(label_electronic//format_string(sum(eelec),real_format)//" Eh")
      if (dc%e_h0 < huge(1.0_wp)) then
        call ctx%message(label_e_h0//format_string(dc%e_h0,real_format)//" Eh")
        call ctx%message(label_e_coulomb//format_string(dc%e_coulomb,real_format)//" Eh")
        call ctx%message(label_e_disp_sc//format_string(dc%e_disp_sc,real_format)//" Eh")
        if (allocated(dc%calc%interactions)) &
           & call ctx%message(label_e_inter//format_string(dc%e_inter,real_format)//" Eh")
        if (dc%e_ts < huge(1.0_wp)) &
           & call ctx%message(label_e_ts//format_string(dc%e_ts,real_format)//" Eh")
      end if
      call ctx%message(label_total//format_string(sum(energies),real_format)//" Eh")
      call ctx%message("")
    end if

    if (ctx%failed()) return

    !>-- TEMP, remove later: DC_DUMP_DMAT=<prefix> dumps P, S and meta (only
    !>   meaningful for --d-cent 1000)
    block
      character(len=512) :: dump_prefix
      integer :: dump_len,dump_stat,iunit,iao,nao_loc,iat
      real(wp),allocatable :: ptot(:,:)
      call get_environment_variable("DC_DUMP_DMAT",dump_prefix,dump_len,dump_stat)
      if (dump_stat == 0 .and. dump_len > 0) then
        call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)
        wfn%density(:,:,:) = 0.0_wp
        call assemble_dc_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wfn%density,mpi)
        nao_loc = dc%calc%bas%nao
        allocate(ptot(nao_loc,nao_loc))
        ptot = sum(wfn%density,dim=3)
        open(newunit=iunit,file=trim(dump_prefix)//".meta",action="write")
        write(iunit,'(i0,1x,i0)') mol%nat,nao_loc
        do iat = 1,mol%nat
          write(iunit,'(i0,3(1x,es24.16))') mol%num(mol%id(iat)),mol%xyz(:,iat)
        end do
        do iao = 1,nao_loc
          write(iunit,'(i0)') dc%calc%bas%ao2at(iao)
        end do
        close(iunit)
        open(newunit=iunit,file=trim(dump_prefix)//".P",access="stream", &
           & form="unformatted",action="write")
        write(iunit) ptot
        close(iunit)
        open(newunit=iunit,file=trim(dump_prefix)//".S",access="stream", &
           & form="unformatted",action="write")
        write(iunit) ints%overlap
        close(iunit)
        deallocate(ptot)
        call ctx%message("density matrix dumped to "//trim(dump_prefix))
      end if
    end block

    !>-- Optional QM data, before the gradient's own density/Fock rebuild
    if (present(results)) then
      results%overlap = ints%overlap
      results%hamiltonian = ints%hamiltonian
    end if
    if (present(orbitals)) then
      if (orbitals) then
        call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)
        wfn%density(:,:,:) = 0.0_wp
        call assemble_dc_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wfn%density,mpi)
        call pot%reset
        if (allocated(dc%calc%coulomb)) &
           & call dc%calc%coulomb%get_potential(mol,ccache,wfn,pot)
        if (allocated(dc%calc%dispersion)) &
           & call dc%calc%dispersion%get_potential(mol,dcache,wfn,pot)
        if (allocated(dc%calc%interactions)) &
           & call dc%calc%interactions%get_potential(mol,icache,wfn,pot)
        if (allocated(dc%calc%repulsion)) &
           & call dc%calc%repulsion%get_potential(mol,rcache,wfn,pot)
        call add_pot_to_h1(dc%calc%bas,ints,pot,wfn%coeff)
        call dc_full_system_diag(ctx,ints,wfn,error)
        if (allocated(error)) then
          call ctx%set_error(error)
          return
        end if
      end if
    end if

    if (grad) then
      call timer%push("gradient")

      !>-- Assemble D^DC and rebuild the full converged potential, Coulomb plus
      !>   the self-consistent shifts, to match the energy the loop converged
      call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)
      wfn%density(:,:,:) = 0.0_wp
      call assemble_dc_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wfn%density,mpi)
      call pot%reset
      if (allocated(dc%calc%coulomb)) &
         & call dc%calc%coulomb%get_potential(mol,ccache,wfn,pot)
      if (allocated(dc%calc%dispersion)) &
         & call dc%calc%dispersion%get_potential(mol,dcache,wfn,pot)
      if (allocated(dc%calc%interactions)) &
         & call dc%calc%interactions%get_potential(mol,icache,wfn,pot)
      if (allocated(dc%calc%repulsion)) &
         & call dc%calc%repulsion%get_potential(mol,rcache,wfn,pot)
      call add_pot_to_h1(dc%calc%bas,ints,pot,wfn%coeff)

      allocate(wdensity(dc%calc%bas%nao,dc%calc%bas%nao,wfn%nspin),source=0.0_wp)
      allocate(dEdcn(mol%nat),dEdad(3,mol%nat), &
         & dEdcnbas(mol%nat),dEdqbas(mol%nat),dEdq(mol%nat),source=0.0_wp)

      if (allocated(dc%calc%coulomb)) then
        call timer%push("coulomb gradient")
        call dc%calc%coulomb%get_gradient(mol,ccache,wfn,gradient,sigma)
        call timer%pop
      end if

      if (allocated(dc%calc%dispersion)) then
        call timer%push("dispersion gradient")
        call dc%calc%dispersion%get_gradient(mol,dcache,wfn,gradient,sigma)
        call timer%pop
      end if

      if (allocated(dc%calc%interactions)) then
        call timer%push("interactions gradient")
        call dc%calc%interactions%get_gradient(mol,icache,wfn,gradient,sigma)
        call timer%pop
      end if

      if (allocated(dc%calc%repulsion)) then
        call timer%push("repulsion gradient")
        call dc%calc%repulsion%get_gradient(mol,rcache,wfn,gradient,sigma)
        call timer%pop
      end if

      call timer%push("hamiltonian gradient")

      call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)

      !>-- DC energy-weighted density, a dense non-local nao^2 assemble
      call timer%push("grad-wdensity")
      call assemble_dc_energy_weighted_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wdensity,mpi)
      call timer%pop

      !>-- Smooth partition weight dP/dR and/or membership dsigma/dR gradient
      if (dc%smooth_partition.or.dc%smooth_membership) then
        call get_dc_partition_gradient(dc,mol,dc%calc%bas,ints%hamiltonian, &
           & ints%overlap,e_fermi,wfn%kt,gradient)
      end if

      call updown_to_magnet(wfn%density)
      call updown_to_magnet(wdensity)

      call get_hamiltonian_gradient(mol,lattr,list,dc%calc%bas,dc%calc%h0, &
         & selfenergy,dsedcn,pot,wfn%density,wdensity, &
         & dEdcn,gradient,sigma)

      call magnet_to_updown(wfn%density)

      if (allocated(dcndr)) then
        call gemv(dcndr,dEdcn,gradient,beta=1.0_wp)
      end if
      if (allocated(dcndL)) then
        call gemv(dcndL,dEdcn,sigma,beta=1.0_wp)
      end if


      call timer%pop
      call timer%pop
    end if

    if (ctx%failed()) return

    block
      integer :: it
      real(wp) :: ttime,stime
      character(len=*),parameter :: label(*) = [character(len=22):: &
         & "dc-partition","hamiltonian", &
         & "repulsion","halogen","dispersion","interactions", &
         & "coulomb", &
         & "dc-scc", &
         & "scc-potential","scc-localdiag", &
         & "scc-mulliken","scc-broyden","scc-energy","scc-final-energy", &
         & "gradient", &
         & "coulomb gradient","dispersion gradient","interactions gradient", &
         & "repulsion gradient", &
         & "grad-wdensity","hamiltonian gradient"]
      character(len=*),parameter :: scal(*) = [character(len=10):: &
         & "O(N)","O(N)", &
         & "O(N)","O(N)","O(N)","O(N)", &
         & "O(N^2)","O(nao^2)","O(N)","O(N)", &
         & "[loop]", &
         & "O(N^2)!","O(N)","O(N)","O(nao^3)!", &
         & "O(N)","O(N)","O(N^2)!","O(N)", &
         & "[grad]", &
         & "O(N^2)!","O(N^2)!","O(N^2)!", &
         & "O(N)","O(N)","O(N)", &
         & "O(nao^2)!","O(N)"]
      if (prlevel > 0) then
        ttime = timer%get("total")
        call ctx%message(" total:"//repeat(" ",18)//format_time(ttime))
      end if
      if (prlevel > 1) then
        call ctx%message("   (scaling: O(N)=local/linear; '!' marks non-O(N) "// &
           & "hotspots)")
        do it = 1,size(label)
          stime = timer%get(label(it))
          if (stime <= epsilon(0.0_wp)) cycle
          call ctx%message(" - "//label(it)//format_time(stime) &
             & //" ("//format_string(int(stime/ttime*100),'(i3)')//"%)  "//scal(it))
        end do
        call ctx%message("")
      end if
    end block

  end subroutine dc_scc_singlepoint_impl

  subroutine dc_gfn0_singlepoint_impl(ctx,mol,dc,wfn,accuracy,energy,gradient,sigma, &
        & verbosity,mpi,results,orbitals)
    !*****************************************************************************
    !* DC-GFN0 single point: one-shot EEQ plus a single pass of subsystem
    !* diagonalizations. The charges are geometry-only, hence baked into H0.
    !*****************************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    !> DC calculator, gfn0_calc must be allocated
    type(dc_calculator_type),intent(inout) :: dc
    type(wavefunction_type),intent(inout) :: wfn
    real(wp),intent(in) :: accuracy
    real(wp),intent(out) :: energy
    real(wp),contiguous,intent(out),optional :: gradient(:,:)
    real(wp),contiguous,intent(out),optional :: sigma(:,:)
    integer,intent(in),optional :: verbosity
    type(dc_mpi_env),intent(in),optional :: mpi
    type(results_type),intent(inout),optional :: results
    logical,intent(in),optional :: orbitals

    logical :: grad
    integer :: prlevel,isub,iat,mpi_rank,mpi_nprocs
    real(wp) :: nel,cutoff,e_fermi(2)
    real(wp) :: e_ies,e_eht,e_rep,e_disp,e_srb

    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),lattr(:,:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),allocatable :: qat_eeq(:),dqdr(:,:,:),dqdL_mc(:,:,:)
    real(wp),allocatable :: qat_d4(:),dqdr_d4(:,:,:),dqdL_d4(:,:,:)
    real(wp),allocatable :: dEdcn(:),dEdq_at(:),dEdq_d4(:)
    real(wp),allocatable :: eao(:),eelec(:),wdensity(:,:,:)
    real(wp),allocatable :: erep(:),edisp(:),esrb(:)
    real(wp),allocatable :: H_loc(:,:),S_loc(:,:)
    real(wp),allocatable :: e_ies_at(:),qloc(:)
    type(eeq_model),allocatable :: mc_eeq
    type(integral_type) :: ints
    type(potential_type) :: pot
    type(container_cache),allocatable :: rcache,dcache
    type(adjacency_list) :: list
    type(error_type),allocatable :: error
    type(timer_type) :: timer

    call timer%push("total")

    if (present(verbosity)) then
      prlevel = verbosity
    else
      prlevel = ctx%verbosity
    end if

    grad = present(gradient).and.present(sigma)

    energy = 0.0_wp
    e_ies = 0.0_wp; e_eht = 0.0_wp
    e_rep = 0.0_wp; e_disp = 0.0_wp; e_srb = 0.0_wp

    if (grad) then
      gradient(:,:) = 0.0_wp
      sigma(:,:) = 0.0_wp
    end if

    call get_occupation(mol,dc%gfn0_calc%bas,dc%gfn0_calc%h0, &
       & wfn%nocc,wfn%n0at,wfn%n0sh)
    nel = sum(wfn%n0at)-mol%charge
    if (mod(mol%uhf,2) == mod(nint(nel),2)) then
      wfn%nuhf = mol%uhf
    else
      wfn%nuhf = mod(nint(nel),2)
    end if
    call get_alpha_beta_occupation(wfn%nocc,wfn%nuhf,wfn%nel(1),wfn%nel(2))

    !>-- Coordination numbers (erf-type, k=7.5)
    call timer%push("ncoord")
    allocate(cn(mol%nat),source=0.0_wp)
    allocate(dcndr(3,mol%nat,mol%nat),source=0.0_wp)
    allocate(dcndL(3,3,mol%nat),source=0.0_wp)
    call dc%gfn0_calc%ncoord%get_cn(mol,cn,dcndr,dcndL)
    call timer%pop

    !>-- EEQ global linear solve for qat_eeq and E_IES
    call timer%push("eeq")
    allocate(qat_eeq(mol%nat),source=0.0_wp)
    allocate(e_ies_at(mol%nat),source=0.0_wp)
    allocate(qloc(mol%nat),source=0.0_wp)
    if (grad) then
      allocate(dqdr(3,mol%nat,mol%nat),source=0.0_wp)
      allocate(dqdL_mc(3,3,mol%nat),source=0.0_wp)
    end if
    allocate(mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=dc%gfn0_calc%eeq_chi,rad=dc%gfn0_calc%eeq_rad, &
       & eta=dc%gfn0_calc%eeq_gam,kcnchi=dc%gfn0_calc%eeq_kcn)
    if (allocated(error)) then
      call ctx%set_error(error)
      return
    end if
    if (grad) then
      call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL, &
         & energy=e_ies_at,gradient=gradient,sigma=sigma, &
         & qvec=qat_eeq,dqdr=dqdr,dqdL=dqdL_mc)
    else
      call mc_eeq%solve(mol,error,cn,qloc, &
         & energy=e_ies_at,qvec=qat_eeq)
    end if
    if (allocated(error)) then
      call ctx%set_error(error)
      return
    end if
    e_ies = sum(e_ies_at)
    energy = energy+e_ies
    wfn%qat(:,1) = qat_eeq
    call timer%pop

    if (prlevel > 1) &
      call ctx%message("  IES energy  "//format_string(e_ies,real_format)//" Eh")

    !>-- Shell self-energies with CN and charge (EEQ) shifts
    call timer%push("hamiltonian")
    allocate(selfenergy(dc%gfn0_calc%bas%nsh),source=0.0_wp)
    allocate(dsedcn(dc%gfn0_calc%bas%nsh),source=0.0_wp)
    allocate(dsedq(dc%gfn0_calc%bas%nsh),source=0.0_wp)
    call get_selfenergy(dc%gfn0_calc%h0,mol%id,dc%gfn0_calc%bas%ish_at, &
       & dc%gfn0_calc%bas%nsh_id,cn=cn,qat=qat_eeq, &
       & selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)


    !>-- Global H0 and S, CN and charge shifts already encoded
    cutoff = get_cutoff(dc%gfn0_calc%bas,accuracy)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)


    call new_integral(ints,dc%gfn0_calc%bas%nao)
    call get_hamiltonian(mol,lattr,list,dc%gfn0_calc%bas,dc%gfn0_calc%h0, &
       & selfenergy,ints%overlap,ints%dipole,ints%quadrupole, &
       & ints%hamiltonian)
    call timer%pop

    call timer%push("dc-partition")
    call new_dc_partition(dc,mol,dc%gfn0_calc%bas,lattr)
    if (prlevel > 1) then
      call ctx%message("DC-GFN0: "//format_string(dc%n_sub,"(i0)")//" subsystems, " &
         & //format_string(mol%nat,"(i0)")//" atoms")
    end if
    call timer%pop

    mpi_rank   = 0
    mpi_nprocs = 1
    if (present(mpi)) then
      mpi_rank   = mpi%rank
      mpi_nprocs = mpi%nprocs
    end if

    !>-- Single pass, each subsystem diagonalized once
    call timer%push("dc-diag")
    do isub = mpi_rank+1,dc%n_sub,mpi_nprocs
      associate(sub => dc%sub(isub))
        allocate(H_loc(sub%nao_loc,sub%nao_loc))
        allocate(S_loc(sub%nao_loc,sub%nao_loc))
        call build_gfn0_local_hamiltonian(sub,ints,H_loc,S_loc)
        call solve_local_subsystem(sub,H_loc,S_loc,error)
        if (allocated(error)) then
          call ctx%set_error(error)
          return
        end if
        deallocate(H_loc,S_loc)
      end associate
    end do
    call timer%pop

    if (present(mpi)) call dc_mpi_allgatherv_evals(mpi,dc%sub,dc%n_sub)

    call get_dc_fermi_level(dc%sub,dc%n_sub,wfn%nel,wfn%kt,e_fermi)

    call timer%push("dc-density")
    call assemble_dc_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wfn%density,mpi)
    call timer%pop

    !>-- EHT electronic energy: E_EHT = Tr(D^DC * H0)
    allocate(eao(dc%gfn0_calc%bas%nao),source=0.0_wp)
    allocate(eelec(mol%nat),source=0.0_wp)
    call get_electronic_energy(ints%hamiltonian,wfn%density,eao)
    call reduce(eelec,eao,dc%gfn0_calc%bas%ao2at)
    e_eht = sum(eelec)
    energy = energy+e_eht

    if (prlevel > 1) &
      call ctx%message("  EHT energy  "//format_string(e_eht,real_format)//" Eh")

    allocate(erep(mol%nat),source=0.0_wp)
    if (allocated(dc%gfn0_calc%repulsion)) then
      allocate(rcache)
      call dc%gfn0_calc%repulsion%update(mol,rcache)
      call dc%gfn0_calc%repulsion%get_engrad(mol,rcache,erep,gradient,sigma)
      e_rep = sum(erep)
      energy = energy+e_rep
    end if

    if (prlevel > 1) &
      call ctx%message("  Rep energy  "//format_string(e_rep,real_format)//" Eh")

    allocate(edisp(mol%nat),source=0.0_wp)
    if (allocated(dc%gfn0_calc%dispersion)) then
      allocate(dcache)
      call dc%gfn0_calc%dispersion%update(mol,dcache)

      allocate(qat_d4(mol%nat),source=0.0_wp)
      allocate(dqdL_d4(3,3,mol%nat),source=0.0_wp)
      if (grad) then
        allocate(dqdr_d4(3,mol%nat,mol%nat),source=0.0_wp)
      end if
      select type(disp => dc%gfn0_calc%dispersion)
      class is (d4_dispersion)
        if (grad) then
          call get_charges(disp%model%mchrg,mol,error,qat_d4,dqdr_d4,dqdL_d4)
        else
          call get_charges(disp%model%mchrg,mol,error,qat_d4)
        end if
        if (allocated(error)) then
          call ctx%set_error(error)
          return
        end if
      class default
        qat_d4(:) = qat_eeq
        if (grad.and.allocated(dqdr_d4)) dqdr_d4 = dqdr
      end select
      wfn%qat(:,1) = qat_d4
      call dc%gfn0_calc%dispersion%get_energy(mol,dcache,wfn,edisp)
      e_disp = sum(edisp)
      energy = energy+e_disp
      if (grad) then
        allocate(dEdq_d4(mol%nat),source=0.0_wp)
        select type(disp => dc%gfn0_calc%dispersion)
        class is (d4_dispersion)
          call get_dispersion_gradient_dEdq(disp,mol,dcache,wfn,gradient,sigma,dEdq_d4)
        class default
          call dc%gfn0_calc%dispersion%get_gradient(mol,dcache,wfn,gradient,sigma)
        end select
        if (allocated(dqdr_d4)) then
          call gemv(dqdr_d4,dEdq_d4,gradient,beta=1.0_wp)
        end if
        if (allocated(dqdL_d4)) then
          do iat = 1,mol%nat
            sigma(:,:) = sigma(:,:)+dEdq_d4(iat)*dqdL_d4(:,:,iat)
          end do
        end if
      end if
    end if

    if (prlevel > 1) &
      call ctx%message("  Disp energy "//format_string(e_disp,real_format)//" Eh")

    allocate(esrb(mol%nat),source=0.0_wp)
    if (allocated(dc%gfn0_calc%srb)) then
      call dc%gfn0_calc%srb%get_engrad(mol,cn,dcndr,dcndL,esrb,gradient,sigma)
      e_srb = sum(esrb)
      energy = energy+e_srb
    end if

    if (prlevel > 1) then
      call ctx%message("  SRB energy  "//format_string(e_srb,real_format)//" Eh")
      call ctx%message("  Total       "//format_string(energy,real_format)//" Eh")
      call ctx%message("")
    end if

    if (grad) then

      !>-- DC energy-weighted density W^DC for the Pulay correction
      allocate(wdensity(dc%gfn0_calc%bas%nao,dc%gfn0_calc%bas%nao,wfn%nspin), &
         & source=0.0_wp)
      call assemble_dc_energy_weighted_density(dc%sub,dc%n_sub,e_fermi,wfn%kt,wdensity,mpi)

      !>-- Smooth dP/dR and dsigma/dR gradients; GFN0's H0 is already the Fock
      if (dc%smooth_partition.or.dc%smooth_membership) then
        call get_dc_partition_gradient(dc,mol,dc%gfn0_calc%bas, &
           & ints%hamiltonian,ints%overlap,e_fermi,wfn%kt,gradient)
      end if

      !>-- GFN0 Hamiltonian gradient: Pulay plus chain rules, zero potential
      allocate(dEdcn(mol%nat),source=0.0_wp)
      allocate(dEdq_at(mol%nat),source=0.0_wp)

      call new_potential(pot,mol,dc%gfn0_calc%bas,wfn%nspin)
      call pot%reset

      call updown_to_magnet(wfn%density)
      call updown_to_magnet(wdensity)

      call get_hamiltonian_gradient_gfn0(mol,lattr,list,dc%gfn0_calc%bas, &
         & dc%gfn0_calc%h0,selfenergy,dsedcn,dsedq,pot, &
         & wfn%density,wdensity,dEdcn,dEdq_at,gradient,sigma)

      call magnet_to_updown(wfn%density)


      !>-- CN chain rule dE_EHT/dR|_via_CN
      call gemv(dcndr,dEdcn,gradient,beta=1.0_wp)
      do iat = 1,mol%nat
        sigma(:,:) = sigma(:,:)+dEdcn(iat)*dcndL(:,:,iat)
      end do


      !>-- EEQ charge chain rule dE_EHT/dR|_via_q
      if (allocated(dqdr)) then
        call gemv(dqdr,dEdq_at,gradient,beta=1.0_wp)
      end if
      if (allocated(dqdL_mc)) then
        do iat = 1,mol%nat
          sigma(:,:) = sigma(:,:)+dEdq_at(iat)*dqdL_mc(:,:,iat)
        end do
      end if

    end if

    !>-- Optional QM data; GFN0 is non-SCF, so the full-system Fock is H0
    if (present(results)) then
      results%overlap = ints%overlap
      results%hamiltonian = ints%hamiltonian
    end if
    if (present(orbitals)) then
      if (orbitals) then
        call new_potential(pot,mol,dc%gfn0_calc%bas,wfn%nspin)
        call pot%reset
        call add_pot_to_h1(dc%gfn0_calc%bas,ints,pot,wfn%coeff)
        call dc_full_system_diag(ctx,ints,wfn,error)
        if (allocated(error)) then
          call ctx%set_error(error)
          return
        end if
      end if
    end if

    block
      integer :: it
      real(wp) :: ttime,stime
      character(len=*),parameter :: label(*) = [character(len=20):: &
         & "ncoord","eeq","hamiltonian","dc-partition","dc-diag","dc-density"]
      if (prlevel > 0) then
        ttime = timer%get("total")
        call ctx%message(" total:"//repeat(" ",16)//format_time(ttime))
      end if
      if (prlevel > 1) then
        do it = 1,size(label)
          stime = timer%get(label(it))
          if (stime <= epsilon(0.0_wp)) cycle
          call ctx%message(" - "//label(it)//format_time(stime) &
             & //" ("//format_string(int(stime/ttime*100),'(i3)')//"%)")
        end do
        call ctx%message("")
      end if
    end block

  end subroutine dc_gfn0_singlepoint_impl

  subroutine print_dc_partition_box(ctx,dc,nat)
    !***********************************************************************
    !* Print a bold box with the subsystem counts, radii and weighting scheme.
    !***********************************************************************
    type(context_type),intent(inout) :: ctx
    type(dc_calculator_type),intent(in) :: dc
    integer,intent(in) :: nat

    !> Display width of the box interior; ASCII content lines are w bytes wide
    integer,parameter :: w = 46
    character(len=w) :: c_title,c_sub,c_part,c_bas,c_avg
    !> One byte more: these carry a 2-byte Angstrom glyph worth one display column
    character(len=w+1) :: c_cen,c_buf
    character(len=:),allocatable :: scheme
    integer :: nao
    real(wp) :: avg_nao

    if (.not.dc%smooth_partition) then
      scheme = "sharp (hard cutoff)"
    else if (dc%smooth_type == 1) then
      scheme = "Becke smooth (k="//format_string(dc%becke_k,"(i0)")//")"
    else
      scheme = "erf smooth (a="//format_string(dc%smooth_par,"(f0.2)")//")"
    end if

    nao = dc%calc%bas%nao
    if (dc%n_sub > 0) then
      avg_nao = real(sum(dc%sub(1:dc%n_sub)%nao_loc),wp)/real(dc%n_sub,wp)
    else
      avg_nao = 0.0_wp
    end if

    c_title = "  Divide & Conquer partitioning"
    c_sub   = "  subsystems       "//format_string(dc%n_sub,"(i0)")// &
       & "  ("//format_string(nat,"(i0)")//" atoms)"
    c_bas   = "  basis functions  "//format_string(nao,"(i0)")
    c_avg   = "  avg / subsystem  "//format_string(avg_nao,"(f0.1)")//" basis fn."
    c_cen   = "  central radius   "//format_string(dc%d_cent,"(f0.2)")// &
       & " a0  ("//format_string(dc%d_cent*autoaa,"(f0.2)")//" Å)"
    c_buf   = "  buffer radius    "//format_string(dc%r_buf,"(f0.2)")// &
       & " a0  ("//format_string(dc%r_buf*autoaa,"(f0.2)")//" Å)"
    c_part  = "  partitioning     "//scheme

    call ctx%message(escape(ctx%terminal%bold)//"  ┌"//repeat("─",w)//"┐")
    call ctx%message("  │"//c_title//"│")
    call ctx%message("  │"//c_sub//"│")
    call ctx%message("  │"//c_bas//"│")
    call ctx%message("  │"//c_avg//"│")
    call ctx%message("  │"//c_cen//"│")
    call ctx%message("  │"//c_buf//"│")
    call ctx%message("  │"//c_part//"│")
    call ctx%message("  └"//repeat("─",w)//"┘"//escape(ctx%terminal%reset))
    call ctx%message("")
  end subroutine print_dc_partition_box

end module tblitex_dc_singlepoint
