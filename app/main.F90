! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later
!
! tblitex is free software: you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! tblitex is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with tblitex.  If not, see <https://www.gnu.org/licenses/>.

!> Driver for tblitex methods: tblitex [options] <structure-file>.
!> The option list lives in print_help below.
program tblitex_main
  use,intrinsic :: iso_fortran_env,only:output_unit,error_unit
  use,intrinsic :: iso_c_binding,only:c_long_long
  use omp_lib,only:omp_set_num_threads,omp_get_max_threads
  use mctc_env,only:wp,error_type,get_argument,fatal_error
  use mctc_io,only:structure_type,read_structure
  use mctc_io_convert,only:aatoau
  use tblite_context_type,only:context_type
  use tblite_lapack_solver,only:lapack_solver,lapack_algorithm
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn1,only:new_gfn1_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblite_xtb_singlepoint,only:xtb_singlepoint
  use tblite_wavefunction_mulliken,only:get_molecular_dipole_moment
  use tblitex_hessian_gfn0,only:gfn0_hessian
  use tblitex_hessian_timing,only:htimer_set_level
  use tblitex_hessian_numeric,only:hessian_numeric,hessian_asymmetry, &
     & hessian_zero_modes
  use tblitex_dc_type,only:dc_calculator_type
  use tblitex_dc_singlepoint,only:dc_xtb_singlepoint
  use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator,add_gfn0_solvation
  use tblitex_gfn0_singlepoint,only:gfn0_singlepoint
  use tblite_output_ascii,only:tagged_result
  use tblitex_md,only:md_input,run_md
  implicit none

  interface
    function get_peak_rss_kb() bind(C,name="get_peak_rss_kb") result(kb)
      !**********************************************************
      !* Peak resident set size in kB (C shim, see mempeak.c).
      !**********************************************************
      import :: c_long_long
      integer(c_long_long) :: kb
    end function get_peak_rss_kb
  end interface

  character(len=:),allocatable :: input,arg,method,val,solv_model,solvent
  type(structure_type) :: mol
  type(context_type) :: ctx
  type(xtb_calculator) :: gfn1_calc
  type(dc_calculator_type) :: dc
  type(gfn0_calculator) :: gfn0_calc
  type(wavefunction_type) :: wfn
  type(md_input) :: mdin
  type(error_type),allocatable :: error
  real(wp) :: energy
  real(wp),allocatable :: gradient(:,:),sigma(:,:)
  real(wp),allocatable :: dipole(:),dipgrad(:,:,:),numdipgrad(:,:,:)
  real(wp),allocatable :: hess(:,:),hnum(:,:),freq(:)

  integer :: iarg,narg,charge_val,spin_val,verbosity_val,solver_val
  integer :: becke_k_val,smooth_type_val,nthreads,md_stat
  integer :: hess_timing_val
  logical :: do_md
  real(wp) :: etemp_val,accuracy_val,smooth_par_val
  !> accuracy giving pconv = 1e-11 through tblite's pconv = 2e-5*accuracy
  real(wp),parameter :: acc_tight = 5.0e-7_wp
  real(wp) :: d_cent_val,r_buf_val
  logical :: has_dcent,has_rbuf
  logical :: do_grad,has_charge,has_spin,has_accuracy,do_smooth
  logical :: no_component_scaling,do_smooth_membership
  logical :: do_dipole,do_dipgrad,do_hess,do_numhess,do_numdipgrad
  real(wp) :: switch_width_val

  method = "gfn0"
  verbosity_val = 2
  !>-- finite etemp is required: at kt=0 the step occupations of the pooled
  !>   subsystem spectra stall the DC-SCC (cost is a few nEh if gapped)
  etemp_val = 300.0_wp
  accuracy_val = 1.0_wp
  do_grad = .false.
  has_charge = .false.
  has_spin = .false.
  has_accuracy = .false.
  charge_val = 0
  spin_val = 0
  solver_val = lapack_algorithm%gvr
  do_smooth = .false.
  do_smooth_membership = .false.
  switch_width_val = 2.835_wp
  no_component_scaling = .false.
  becke_k_val = 3
  smooth_type_val = 1
  smooth_par_val = 3.0_wp
  has_dcent = .false.
  has_rbuf = .false.
  d_cent_val = 0.0_wp
  r_buf_val = 0.0_wp
  nthreads = 0   ! 0 = keep thread counts from the environment
  do_md = .false.
  do_dipole = .false.
  do_dipgrad = .false.
  do_hess = .false.
  do_numhess = .false.
  do_numdipgrad = .false.

  narg = command_argument_count()
  iarg = 0
  do while (iarg < narg)
    iarg = iarg+1
    call get_argument(iarg,arg)
    select case (arg)
    case ('--method')
      iarg = iarg+1
      call get_argument(iarg,method)
    case ('--charge','--chrg')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) charge_val
      has_charge = .true.
    case ('--spin','--uhf')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) spin_val
      has_spin = .true.
    case ('--grad')
      do_grad = .true.
    case ('--dipole')
      do_dipole = .true.
    case ('--dipgrad')
      do_dipgrad = .true.
      do_dipole = .true.
      do_grad = .true.   ! the polar tensor rides on the gradient pass
    case ('--hess')
      do_hess = .true.
    case ('--hess-timing')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) hess_timing_val
      call htimer_set_level(hess_timing_val)
    case ('--numhess')
      do_numhess = .true.
    case ('--numdipgrad')
      do_numdipgrad = .true.
      do_dipole = .true.
    case ('--alpb','--gbsa')
      if (allocated(solv_model)) then
        write (error_unit,'(a)') "Cannot use multiple solvation models"
        error stop
      end if
      solv_model = arg(3:)
      iarg = iarg+1
      call get_argument(iarg,solvent)
      if (.not.allocated(solvent)) then
        write (error_unit,'(a)') "Missing solvent for "//arg
        error stop
      end if
    case ('--verbosity')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) verbosity_val
    case ('-v')
      verbosity_val = verbosity_val+1
    case ('--etemp')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) etemp_val
    case ('--accuracy')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) accuracy_val
      has_accuracy = .true.
    case ('--solver')
      iarg = iarg+1
      call get_argument(iarg,val)
      select case (val)
      case ('gvr')
        solver_val = lapack_algorithm%gvr
      case ('gvd')
        solver_val = lapack_algorithm%gvd
      case default
        write (error_unit,'("Unknown solver: ", a)') val
        error stop
      end select
    case ('--threads','-T')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) nthreads
    case ('--md')
      do_md = .true.
    case ('--mdtime')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%time_ps
    case ('--mdstep','--dt')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%dt_fs
    case ('--mdtemp')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%temp
    case ('--mdtau')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%tau_fs
    case ('--mddump')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%dump_fs
    case ('--mdprint')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%printstep
    case ('--mdtrj')
      iarg = iarg+1
      call get_argument(iarg,mdin%trajfile)
    case ('--mdseed')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%seed
    case ('--hmass')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) mdin%hmass
    case ('--thermostat')
      iarg = iarg+1
      call get_argument(iarg,val)
      select case (val)
      case ('none','berendsen','csvr')
        mdin%thermostat = val
      case ('bussi')
        mdin%thermostat = 'csvr'
      case default
        write (error_unit,'("Unknown thermostat: ", a)') val
        error stop
      end select
    case ('--no-component-scaling')
      no_component_scaling = .true.
    case ('--smooth')
      !>-- reconstruction weights only; buffer-membership smoothing lacks its
      !>   dsigma/dR force term and stays opt-in (--smooth-membership)
      do_smooth = .true.
    case ('--no-smooth-membership')
      do_smooth_membership = .false.
    case ('--smooth-membership','--smooth-buffer')
      do_smooth_membership = .true.
    case ('--switch-width')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) switch_width_val
    case ('--becke-k')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) becke_k_val
    case ('--smooth-type')
      iarg = iarg+1
      call get_argument(iarg,val)
      select case (val)
      case ('becke')
        smooth_type_val = 1
      case ('erf')
        smooth_type_val = 2
      case default
        write (error_unit,'("Unknown smooth-type: ", a)') val
        error stop
      end select
    case ('--smooth-par')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) smooth_par_val
    case ('--d-cent')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) d_cent_val
      has_dcent = .true.
    case ('--r-buf')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) r_buf_val
      has_rbuf = .true.
    case ('--help','-h')
      call print_help()
      stop
    case default
      if (arg(1:1) == '-') then
        write (error_unit,'("Unknown option: ", a)') arg
        error stop
      end if
      input = arg
    end select
  end do

  if (.not.allocated(input)) then
    write (error_unit,'(a)') "Error: no structure file provided"
    call print_help()
    error stop
  end if

  !>-- set OMP and MKL thread counts only for -T; otherwise the environment
  !>   (OMP_NUM_THREADS, MKL_NUM_THREADS) stays in control
  if (nthreads > 0) then
    call omp_set_num_threads(nthreads)
#ifdef WITH_MKL
    call mkl_set_num_threads(nthreads)
#endif
  end if
  if (verbosity_val > 0) &
    write (output_unit,'("OMP threads: ",i0)') omp_get_max_threads()

  ctx%solver = lapack_solver(solver_val)

  call read_structure(mol,input,error)
  if (allocated(error)) then
    write (error_unit,'(a)') error%message
    error stop
  end if

  if (has_charge) mol%charge = real(charge_val,wp)
  if (has_spin) mol%uhf = spin_val

  !>-- DC runtypes need a looser default accuracy (large systems, coarser SCC)
  if (method(1:3) == 'dc-'.and..not.has_accuracy) accuracy_val = 10.0_wp

  if (do_grad.or.do_md) then
    allocate (gradient(3,mol%nat),sigma(3,3))
  end if
  if (do_dipgrad.and.method /= 'gfn0') then
    write (error_unit,'(a)') &
       & "Analytic dipole gradient (--dipgrad) is only available for --method gfn0"
    error stop
  end if
  if (do_hess.and.method /= 'gfn0') then
    write (error_unit,'(a)') &
       & "Analytic Hessian (--hess) is only available for --method gfn0; "// &
       & "GFN1/GFN2 analytic Hessians come from tblite itself"
    error stop
  end if
  if (do_numhess.and.method /= 'gfn0'.and.method /= 'gfn1' &
     & .and.method /= 'gfn2') then
    write (error_unit,'(a)') &
       & "Numeric Hessian (--numhess) is currently only available for "// &
       & "--method gfn0/gfn1/gfn2"
    error stop
  end if
  if (do_numdipgrad.and.method /= 'gfn1'.and.method /= 'gfn2') then
    write (error_unit,'(a)') &
       & "Numeric dipole gradient (--numdipgrad) is currently only available for "// &
       & "--method gfn1/gfn2"
    error stop
  end if
  if (allocated(solv_model).and.method /= 'gfn0') then
    write (error_unit,'(a)') &
       & "Implicit solvation (--alpb/--gbsa) is only available for --method gfn0"
    error stop
  end if
  if (do_dipole)  allocate (dipole(3))
  if (do_dipgrad) allocate (dipgrad(3,3,mol%nat))
  if (do_numdipgrad) allocate (numdipgrad(3,3,mol%nat))

  !>-- electronic temperature from K to Hartree
  associate (kt => etemp_val*3.166808578545117e-06_wp)

    if (verbosity_val > 0) then
      write (output_unit,'("Electronic temperature: ",f10.2," K  (kT = ",es12.5," Eh)")') &
         & etemp_val,kt
    end if

    select case (method)

    case ('gfn0')
      call new_gfn0_calculator(gfn0_calc,mol,error)
      if (.not.allocated(error).and.allocated(solv_model)) &
         & call add_gfn0_solvation(gfn0_calc,mol,solv_model,solvent,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      call new_wavefunction(wfn,mol%nat,gfn0_calc%bas%nsh,gfn0_calc%bas%nao,1,kt)
      if (do_grad) then
        if (do_dipgrad) then
          call gfn0_singlepoint(ctx,mol,gfn0_calc,wfn,energy,gradient,sigma, &
             & verbosity=verbosity_val,error=error,dipole=dipole,dipgrad=dipgrad)
        else if (do_dipole) then
          call gfn0_singlepoint(ctx,mol,gfn0_calc,wfn,energy,gradient,sigma, &
             & verbosity=verbosity_val,error=error,dipole=dipole)
        else
          call gfn0_singlepoint(ctx,mol,gfn0_calc,wfn,energy,gradient,sigma, &
             & verbosity=verbosity_val,error=error)
        end if
      else
        if (do_dipole) then
          call gfn0_singlepoint(ctx,mol,gfn0_calc,wfn,energy, &
             & verbosity=verbosity_val,error=error,dipole=dipole)
        else
          call gfn0_singlepoint(ctx,mol,gfn0_calc,wfn,energy, &
             & verbosity=verbosity_val,error=error)
        end if
      end if
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      if (ctx%failed()) then
        write (error_unit,'(a)') "GFN0-xTB singlepoint failed"
        error stop
      end if
      write (output_unit,'("GFN0-xTB energy:", f20.10, " Eh")') energy

      !>-- nuclear Hessian; GFN0 is non-SCF, so no SCF to tighten beforehand
      if (do_hess.or.do_numhess) then
        associate (ndof => 3*mol%nat)
          if (do_hess) then
            allocate (hess(ndof,ndof))
            call gfn0_hessian(ctx,mol,gfn0_calc,wfn,hess,error,closed_form=.true.)
            if (allocated(error)) then
              write (error_unit,'(a)') error%message
              error stop
            end if
          end if
          if (do_numhess) then
            allocate (hnum(ndof,ndof))
            call hessian_numeric(mol,app_gradient,hnum,error)
            if (allocated(error)) then
              write (error_unit,'(a)') error%message
              error stop
            end if
          end if
          if (do_hess.and.do_numhess) &
             & write (output_unit,'("Hessian max|analytic - numeric| =",es12.4)') &
             & maxval(abs(hess-hnum))
          call report_hessian(output_unit,mol,verbosity_val)
        end associate
      end if

    case ('dc-gfn1')
      call new_gfn1_calculator(gfn1_calc,mol,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      dc%calc = gfn1_calc
      dc%calc%max_iter = max(250,mol%nat)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      dc%smooth_membership = do_smooth_membership
      dc%r_switch = switch_width_val
      if (has_dcent) dc%d_cent = d_cent_val*aatoau   ! Angstrom -> Bohr
      if (has_rbuf)  dc%r_buf  = r_buf_val*aatoau
      dc%component_scaling = .not.no_component_scaling
      call new_wavefunction(wfn,mol%nat,gfn1_calc%bas%nsh,gfn1_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val)
      end if
      if (ctx%failed()) then
        write (error_unit,'(a)') "DC-GFN1 singlepoint failed"
        error stop
      end if
      write (output_unit,'("DC-GFN1 energy:", f20.10, " Eh")') energy

    case ('dc-gfn2')
      call new_gfn2_calculator(gfn1_calc,mol,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      dc%calc = gfn1_calc
      dc%calc%max_iter = max(250,mol%nat)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      dc%smooth_membership = do_smooth_membership
      dc%r_switch = switch_width_val
      if (has_dcent) dc%d_cent = d_cent_val*aatoau   ! Angstrom -> Bohr
      if (has_rbuf)  dc%r_buf  = r_buf_val*aatoau
      dc%component_scaling = .not.no_component_scaling
      call new_wavefunction(wfn,mol%nat,gfn1_calc%bas%nsh,gfn1_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val)
      end if
      if (ctx%failed()) then
        write (error_unit,'(a)') "DC-GFN2 singlepoint failed"
        error stop
      end if
      write (output_unit,'("DC-GFN2 energy:", f20.10, " Eh")') energy

    case ('dc-gfn0')
      allocate (dc%gfn0_calc)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      dc%smooth_membership = do_smooth_membership
      dc%r_switch = switch_width_val
      if (has_dcent) dc%d_cent = d_cent_val*aatoau   ! Angstrom -> Bohr
      if (has_rbuf)  dc%r_buf  = r_buf_val*aatoau
      call new_gfn0_calculator(dc%gfn0_calc,mol,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      call new_wavefunction(wfn,mol%nat,dc%gfn0_calc%bas%nsh, &
         & dc%gfn0_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val)
      end if
      if (ctx%failed()) then
        write (error_unit,'(a)') "DC-GFN0 singlepoint failed"
        error stop
      end if
      write (output_unit,'("DC-GFN0 energy:", f20.10, " Eh")') energy

    case ('gfn1','gfn2')
      select case (method)
      case ('gfn1'); call new_gfn1_calculator(gfn1_calc,mol,error)
      case ('gfn2'); call new_gfn2_calculator(gfn1_calc,mol,error)
      end select
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        error stop
      end if
      call new_wavefunction(wfn,mol%nat,gfn1_calc%bas%nsh,gfn1_calc%bas%nao,1,kt)
      if (do_grad) then
        call xtb_singlepoint(ctx,mol,gfn1_calc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val)
      else
        call xtb_singlepoint(ctx,mol,gfn1_calc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val)
      end if
      if (ctx%failed()) then
        write (error_unit,'(a)') trim(method)//" singlepoint failed"
        error stop
      end if
      write (output_unit,'(a," energy:", f20.10, " Eh")') trim(method),energy
      if (do_dipole) &
         & call get_molecular_dipole_moment(mol,wfn%qat(:,1),wfn%dpat(:,:,1),dipole)
      if (do_numdipgrad) then
        call numeric_dipgrad(mol,numdipgrad,error)
        if (allocated(error)) then
          write (error_unit,'(a)') error%message
          error stop
        end if
      end if
      if (do_numhess) then
        associate (ndof => 3*mol%nat)
          allocate (hnum(ndof,ndof))
          call hessian_numeric(mol,app_gradient,hnum,error)
          if (allocated(error)) then
            write (error_unit,'(a)') error%message
            error stop
          end if
          call report_hessian(output_unit,mol,verbosity_val)
        end associate
      end if
      if (do_dipgrad.and.do_numdipgrad) &
         & write (output_unit,'("Dipole gradient max|analytic - numeric| =",es12.4)') &
         & maxval(abs(dipgrad-numdipgrad))

    case default
      write (error_unit,'("Unknown method: ", a)') trim(method)
      write (error_unit,'(a)') &
         & "Available methods: gfn0, gfn1, gfn2, dc-gfn1, dc-gfn2, dc-gfn0"
      error stop

    end select

  end associate

  if (do_md) then
    call run_md(output_unit,mol,mdin,md_engrad,md_stat)
    if (md_stat /= 0) then
      write (error_unit,'(a)') "MD simulation failed"
      error stop
    end if
  end if

  if (do_grad.or.do_dipole) then
    block
      integer :: unit
      character(len=*),parameter :: tag_header = &
         & '(a,t20,":",a,":",i0,":",*(i0:,","))'
      open (file="tblite.txt",newunit=unit)
      if (do_grad) call tagged_result(unit,energy,gradient,sigma)
      if (do_dipole.and.allocated(dipole)) then
        write (unit,tag_header) "dipole","real",1,shape(dipole)
        write (unit,'(3es24.16)') dipole
      end if
      if (do_dipgrad.and.allocated(dipgrad)) then
        write (unit,tag_header) "dipole gradient","real",3,shape(dipgrad)
        write (unit,'(3es24.16)') dipgrad
      end if
      close (unit)
      if (verbosity_val > 0) &
        write (output_unit,'(a)') &
           & "[Info] Tight-binding results written to 'tblite.txt'"
    end block
  end if

  if (do_dipole.and.allocated(dipole).and.verbosity_val > 0) then
    write (output_unit,'(/,"Molecular dipole moment (a.u.):",3f14.6)') dipole
    write (output_unit,'("  |mu| =",f12.6," a.u. =",f12.6," Debye")') &
       & norm2(dipole),norm2(dipole)*2.5417464519_wp
  end if
  if (do_dipgrad.and.allocated(dipgrad).and.verbosity_val > 0) then
    block
      integer :: iat
      write (output_unit,'(/,"Atomic polar tensor  dmu(a)/dR(c,atom)  (a.u.)")')
      write (output_unit,'("  atom",9x,"d/dx",9x,"d/dy",9x,"d/dz")')
      do iat = 1,mol%nat
        write (output_unit,'(i5," mu_x",3f13.6)') iat,dipgrad(1,:,iat)
        write (output_unit,'(5x," mu_y",3f13.6)')     dipgrad(2,:,iat)
        write (output_unit,'(5x," mu_z",3f13.6)')     dipgrad(3,:,iat)
      end do
    end block
  end if
  if (do_numdipgrad.and..not.do_dipgrad.and.allocated(numdipgrad) &
     & .and.verbosity_val > 0) then
    block
      integer :: iat
      write (output_unit,'(/,"Numeric atomic polar tensor  dmu(a)/dR(c,atom)  (a.u.)")')
      write (output_unit,'("  atom",9x,"d/dx",9x,"d/dy",9x,"d/dz")')
      do iat = 1,mol%nat
        write (output_unit,'(i5," mu_x",3f13.6)') iat,numdipgrad(1,:,iat)
        write (output_unit,'(5x," mu_y",3f13.6)')     numdipgrad(2,:,iat)
        write (output_unit,'(5x," mu_z",3f13.6)')     numdipgrad(3,:,iat)
      end do
    end block
  end if

  if (verbosity_val > 0) then
    block
      real(wp) :: mem
      mem = real(get_peak_rss_kb(),wp)
      if (mem > 0.0_wp) &
        write (output_unit,'("Peak RSS: ",f14.2," MiB (",f10.3," GiB)")') &
           & mem/1024.0_wp,mem/1048576.0_wp
    end block
  end if

contains

  subroutine md_engrad(mol_,energy_,gradient_,stat_)
    !*****************************************************************
    !* Energy+gradient callback for the MD driver; dispatches to the
    !* host-associated calculator built in the main dispatch.
    !*****************************************************************
    type(structure_type),intent(inout) :: mol_
    real(wp),intent(out) :: energy_
    real(wp),intent(out) :: gradient_(:,:)
    integer,intent(out) :: stat_
    real(wp) :: sigma_(3,3)
    type(error_type),allocatable :: error_
    stat_ = 0
    select case (method)
    case ('gfn0')
      call gfn0_singlepoint(ctx,mol_,gfn0_calc,wfn,energy_,gradient_,sigma_, &
         & verbosity=0,error=error_)
      if (allocated(error_)) stat_ = 1
    case ('gfn1','gfn2')
      call xtb_singlepoint(ctx,mol_,gfn1_calc,wfn,accuracy_val,energy_,gradient_, &
         & sigma_,verbosity=0)
    case default   ! dc-gfn1 / dc-gfn2 / dc-gfn0
      call dc_xtb_singlepoint(ctx,mol_,dc,wfn,accuracy_val,energy_,gradient_, &
         & sigma_,verbosity=0)
    end select
    if (ctx%failed()) stat_ = 1
  end subroutine md_engrad

  subroutine app_gradient(mol_,energy_,gradient_,error_)
    !*****************************************************************
    !* Gradient provider for the numeric Hessian: rebuilds the calculator at
    !* the passed geometry with tight SCF density convergence, then returns
    !* the analytic gradient.  Method and etemp come from host association.
    !*****************************************************************
    type(structure_type),intent(in) :: mol_
    real(wp),intent(out) :: energy_
    real(wp),intent(out) :: gradient_(:,:)
    type(error_type),allocatable,intent(out) :: error_
    type(context_type) :: lctx
    type(xtb_calculator) :: lcalc
    type(wavefunction_type) :: lwfn
    real(wp) :: lsigma(3,3),lkt

    lkt = etemp_val*3.166808578545117e-06_wp

    !>-- GFN0 is non-SCF and standalone, not an xtb_calculator
    if (method == 'gfn0') then
      block
        type(gfn0_calculator) :: g0calc
        type(wavefunction_type) :: g0wfn
        call new_gfn0_calculator(g0calc,mol_,error_)
        if (.not.allocated(error_).and.allocated(solv_model)) &
           & call add_gfn0_solvation(g0calc,mol_,solv_model,solvent,error_)
        if (allocated(error_)) return
        call new_wavefunction(g0wfn,mol_%nat,g0calc%bas%nsh,g0calc%bas%nao,1,lkt)
        call gfn0_singlepoint(lctx,mol_,g0calc,g0wfn,energy_,gradient=gradient_, &
           & sigma=lsigma,verbosity=0,error=error_)
      end block
      return
    end if

    select case (method)
    case ('gfn1'); call new_gfn1_calculator(lcalc,mol_,error_)
    case ('gfn2'); call new_gfn2_calculator(lcalc,mol_,error_)
    end select
    if (allocated(error_)) return
    call new_wavefunction(lwfn,mol_%nat,lcalc%bas%nsh,lcalc%bas%nao,1,lkt)
    call xtb_singlepoint(lctx,mol_,lcalc,lwfn,5.0e-7_wp,energy_, &
       & gradient=gradient_,sigma=lsigma,verbosity=0)
  end subroutine app_gradient

  subroutine app_dipole(mol_,dip_,error_)
    !*****************************************************************
    !* Molecular dipole provider for the numeric atomic polar tensor, from
    !* Mulliken point charges plus atomic dipole moments at a tightly
    !* re-converged SCF.  Method and etemp come from host association.
    !*****************************************************************
    type(structure_type),intent(in) :: mol_
    real(wp),intent(out) :: dip_(3)
    type(error_type),allocatable,intent(out) :: error_
    type(context_type) :: lctx
    type(xtb_calculator) :: lcalc
    type(wavefunction_type) :: lwfn
    real(wp) :: lenergy,lkt

    lkt = etemp_val*3.166808578545117e-06_wp
    select case (method)
    case ('gfn1'); call new_gfn1_calculator(lcalc,mol_,error_)
    case ('gfn2'); call new_gfn2_calculator(lcalc,mol_,error_)
    end select
    if (allocated(error_)) return
    call new_wavefunction(lwfn,mol_%nat,lcalc%bas%nsh,lcalc%bas%nao,1,lkt)
    call xtb_singlepoint(lctx,mol_,lcalc,lwfn,5.0e-7_wp,lenergy,verbosity=0)
    if (lctx%failed()) then
      call fatal_error(error_,"numeric dipole gradient: displaced singlepoint failed")
      return
    end if
    call get_molecular_dipole_moment(mol_,lwfn%qat(:,1),lwfn%dpat(:,:,1),dip_)
  end subroutine app_dipole

  subroutine numeric_dipgrad(mol_,ndg,error_)
    !*****************************************************************
    !* Numeric atomic polar tensor ndg(a,c,B) = d mu_a / d R_(c,B) by central
    !* difference; same layout as the analytic gfn0 dipgrad output.
    !*****************************************************************
    type(structure_type),intent(in) :: mol_
    real(wp),intent(out) :: ndg(:,:,:)
    type(error_type),allocatable,intent(out) :: error_
    type(structure_type) :: mt
    real(wp) :: dp(3),dm(3)
    real(wp),parameter :: h = 1.0e-3_wp
    integer :: ib,ic

    do ib = 1,mol_%nat
      do ic = 1,3
        mt = mol_; mt%xyz(ic,ib) = mol_%xyz(ic,ib)+h
        call app_dipole(mt,dp,error_)
        if (allocated(error_)) return
        mt = mol_; mt%xyz(ic,ib) = mol_%xyz(ic,ib)-h
        call app_dipole(mt,dm,error_)
        if (allocated(error_)) return
        ndg(:,ic,ib) = (dp-dm)/(2.0_wp*h)
      end do
    end do
  end subroutine numeric_dipgrad

  subroutine report_hessian(unit,mol_,verbosity)
    !*****************************************************************
    !* Report the nuclear Hessian: the matrix (analytic if computed, else
    !* numeric) to a tagged 'tblite_hessian.txt', plus its residual asymmetry
    !* and the mass-weighted harmonic frequencies, whose 6/5 near-zero modes
    !* are the translations and rotations.
    !*****************************************************************
    integer,intent(in) :: unit
    type(structure_type),intent(in) :: mol_
    integer,intent(in) :: verbosity
    integer :: hunit,i,ndof
    character(len=*),parameter :: tag_header = '(a,t20,":",a,":",i0,":",*(i0:,","))'

    ndof = 3*mol_%nat

    open (file="tblite_hessian.txt",newunit=hunit)
    if (do_hess) then
      write (hunit,tag_header) "hessian","real",2,shape(hess)
      write (hunit,'(3es24.16)') hess
    else
      write (hunit,tag_header) "hessian","real",2,shape(hnum)
      write (hunit,'(3es24.16)') hnum
    end if
    close (hunit)

    if (verbosity <= 0) return

    !>-- asymmetry quality metric + harmonic frequencies
    if (do_hess) then
      write (unit,'("Analytic Hessian  max|H-H^T| =",es12.4)') hessian_asymmetry(hess)
      call hessian_zero_modes(hess,mol_,freq,error)
    else
      call hessian_zero_modes(hnum,mol_,freq,error)
    end if
    if (allocated(error)) then
      write (error_unit,'(a)') error%message
      error stop
    end if
    write (unit,'(/,"Harmonic frequencies (cm^-1), lowest first:")')
    do i = 1,ndof
      write (unit,'(f12.3)',advance='no') freq(i)
      if (mod(i,6) == 0 .or. i == ndof) write (unit,'(a)') ""
    end do
    write (unit,'("[Info] Hessian written to ''tblite_hessian.txt''")')
  end subroutine report_hessian

  subroutine print_help()
    write (output_unit,'(a)') "Usage: tblitex [options] <structure-file>"
    write (output_unit,'(a)') ""
    write (output_unit,'(a)') "Options:"
    write (output_unit,'(a)') "  --method <name>         gfn0, gfn1, gfn2, dc-gfn1, dc-gfn2, dc-gfn0"
    write (output_unit,'(a)') "  --charge, --chrg <int>  Total charge"
    write (output_unit,'(a)') "  --spin, --uhf <int>     Unpaired electrons"
    write (output_unit,'(a)') "  --grad                  Compute analytic gradient (written to tblite.txt)"
    write (output_unit,'(a)') "  --dipole                Compute molecular dipole moment"
    write (output_unit,'(a)') "  --dipgrad               Analytic dipole derivatives / polar tensor (gfn0)"
    write (output_unit,'(a)') "  --hess                  Compute strict-analytic nuclear Hessian (gfn0)"
    write (output_unit,'(a)') "  --hess-timing <int>     Hessian timing verbosity: 0 off, 1 summary, 2 kernels, 3 sub-kernels"
    write (output_unit,'(a)') "  --numhess               Compute numeric Hessian (FD of gradient; gfn0, gfn1, gfn2)"
    write (output_unit,'(a)') "  --numdipgrad            Numeric atomic polar tensor (FD of dipole; gfn1, gfn2)"
    write (output_unit,'(a)') "  --alpb <solvent>        ALPB implicit solvation (gfn0; GFN2-xTB parameters)"
    write (output_unit,'(a)') "  --gbsa <solvent>        GBSA implicit solvation (gfn0; GFN2-xTB parameters)"
    write (output_unit,'(a)') "  --threads, -T <int>     OMP/MKL threads (default: from environment)"
    write (output_unit,'(a)') "  --verbosity <int>       Output verbosity (default: 2)"
    write (output_unit,'(a)') "  -v                      Increment verbosity"
    write (output_unit,'(a)') "  --etemp <real>          Electronic temperature in K (default: 300)"
    write (output_unit,'(a)') "  --accuracy <real>       Numerical accuracy (default: 1.0)"
    write (output_unit,'(a)') "  --solver gvr|gvd        LAPACK solver algorithm (default: gvr)"
    write (output_unit,'(a)') "  --smooth                Enable Becke smooth DC partition weights"
    write (output_unit,'(a)') "  --smooth-membership     Smooth buffer membership (EXPERIMENTAL): removes"
    write (output_unit,'(a)') "                          r_buf-crossing PES steps but lacks its force term, so it"
    write (output_unit,'(a)') "                          can worsen NVE drift for crossing-free systems"
    write (output_unit,'(a)') "  --switch-width <real>   Buffer switching ramp width in Bohr (default 2.835 ≈ 1.5 Å)"
    write (output_unit,'(a)') "  --smooth-type becke|erf Smoothing function type (default: becke)"
    write (output_unit,'(a)') "  --becke-k <int>         Becke iteration order (default: 3)"
    write (output_unit,'(a)') "  --smooth-par <real>     Erf sharpness parameter (default: 3.0)"
    write (output_unit,'(a)') "  --no-component-scaling  DC-GFN2: disable Broyden component scaling (A/B; default on)"
    write (output_unit,'(a)') "  --d-cent <real>         DC central-region grid size in Angstrom (default: 7.0)"
    write (output_unit,'(a)') "  --r-buf <real>          DC buffer radius in Angstrom (default: 5.0)"
    write (output_unit,'(a)') "  --md                    Run a molecular dynamics simulation"
    write (output_unit,'(a)') "  --mdtime <real>         MD length in ps (default: 10.0)"
    write (output_unit,'(a)') "  --mdstep, --dt <real>   MD timestep in fs (default: 1.0)"
    write (output_unit,'(a)') "  --mdtemp <real>         MD bath temperature in K (default: 300)"
    write (output_unit,'(a)') "  --thermostat <name>     none, berendsen, csvr|bussi (default: csvr)"
    write (output_unit,'(a)') "  --mdtau <real>          Thermostat time constant in fs (default: 100)"
    write (output_unit,'(a)') "  --mddump <real>         Trajectory dump interval in fs (default: 100)"
    write (output_unit,'(a)') "  --mdprint <int>         Log printout interval in steps (default: 200)"
    write (output_unit,'(a)') "  --mdtrj <file>          Trajectory output file (default: tblitex.trj.xyz)"
    write (output_unit,'(a)') "  --mdseed <int>          RNG seed for reproducible MD (default: random)"
    write (output_unit,'(a)') "  --hmass <real>          Hydrogen mass in u for MD (default: 1.00794)"
  end subroutine print_help

end program tblitex_main
