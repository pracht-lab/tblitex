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

!> MPI-parallel driver for DC-xTB methods: subsystem diagonalizations are
!> distributed across ranks, each rank using OpenMP threads for BLAS/LAPACK.
program tblitex_mpi_main
#ifdef WITH_MPI
  use mpi
#endif
  use,intrinsic :: iso_fortran_env,only:output_unit,error_unit
  use,intrinsic :: iso_c_binding,only:c_long_long
  use omp_lib,only:omp_set_num_threads,omp_get_max_threads
  use mctc_env,only:wp,error_type,get_argument
  use mctc_io,only:structure_type,read_structure
  use tblite_context_type,only:context_type
  use tblite_lapack_solver,only:lapack_solver,lapack_algorithm
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn1,only:new_gfn1_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblitex_dc_type,only:dc_calculator_type
  use tblitex_dc_singlepoint,only:dc_xtb_singlepoint
  use tblitex_dc_mpi,only:dc_mpi_env,dc_mpi_init_env
  use tblitex_gfn0_calculator,only:gfn0_calculator,new_gfn0_calculator
  use tblitex_gfn0_singlepoint,only:gfn0_singlepoint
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

  character(len=:),allocatable :: input,arg,method,val
  type(structure_type) :: mol
  type(context_type) :: ctx
  type(xtb_calculator) :: gfn1_calc
  type(dc_calculator_type) :: dc
  type(gfn0_calculator) :: gfn0_calc
  type(wavefunction_type) :: wfn
  type(dc_mpi_env) :: mpienv
  type(error_type),allocatable :: error
  real(wp) :: energy
  real(wp),allocatable :: gradient(:,:),sigma(:,:)

  integer :: iarg,narg,charge_val,spin_val,verbosity_val,solver_val
  integer :: becke_k_val,smooth_type_val,nthreads
  real(wp) :: etemp_val,accuracy_val,smooth_par_val
  logical :: do_grad,has_charge,has_spin,has_accuracy,do_smooth
#ifdef WITH_MPI
  integer :: ierr,provided
#endif

#ifdef WITH_MPI
  call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
#endif
  call dc_mpi_init_env(mpienv)

  method = "dc-gfn1"
  verbosity_val = 2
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
  becke_k_val = 3
  smooth_type_val = 1
  smooth_par_val = 3.0_wp
  nthreads = 1

  !>-- parse command-line arguments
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
        call mpi_abort_all(1)
      end select
    case ('--threads','-T')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) nthreads
    case ('--smooth')
      do_smooth = .true.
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
        call mpi_abort_all(1)
      end select
    case ('--smooth-par')
      iarg = iarg+1
      call get_argument(iarg,val)
      read (val,*) smooth_par_val
    case ('--help','-h')
      if (mpienv%rank == 0) call print_help()
      call mpi_abort_all(0)
    case default
      if (arg(1:1) == '-') then
        write (error_unit,'("Unknown option: ", a)') arg
        call mpi_abort_all(1)
      end if
      input = arg
    end select
  end do

  !>-- set both OMP and MKL thread counts; without this MKL spawns threads on
  !>   all cores independently per rank and runs out of memory
  call omp_set_num_threads(nthreads)
#ifdef WITH_MKL
  call mkl_set_num_threads(nthreads)
#endif

  if (mpienv%rank /= 0) verbosity_val = 0

  if (mpienv%rank == 0) then
    write (output_unit,'(a)') ""
    write (output_unit,'(a)') "  tblitex (MPI)"
    write (output_unit,'(a,i0,a,i0,a,i0,a)') &
       & "  parallelization: ",mpienv%nprocs," MPI process(es) x ", &
       & omp_get_max_threads()," OMP thread(s) = ", &
       & mpienv%nprocs*omp_get_max_threads()," total"
    write (output_unit,'(a)') ""
  end if

#ifdef WITH_MPI
  if (provided < MPI_THREAD_FUNNELED .and. mpienv%rank == 0) then
    write (error_unit,'(a)') &
       & " WARNING: MPI does not support MPI_THREAD_FUNNELED"
  end if
#endif

  if (.not.allocated(input)) then
    if (mpienv%rank == 0) then
      write (error_unit,'(a)') "Error: no structure file provided"
      call print_help()
    end if
    call mpi_abort_all(1)
  end if

  ctx%solver = lapack_solver(solver_val)

  call read_structure(mol,input,error)
  if (allocated(error)) then
    if (mpienv%rank == 0) write (error_unit,'(a)') error%message
    call mpi_abort_all(1)
  end if

  if (has_charge) mol%charge = real(charge_val,wp)
  if (has_spin) mol%uhf = spin_val

  if (method(1:3) == 'dc-'.and..not.has_accuracy) accuracy_val = 10.0_wp

  if (do_grad) then
    allocate (gradient(3,mol%nat),sigma(3,3))
  end if

  !>-- dispatch

  associate (kt => etemp_val*3.166808578545117e-06_wp)

    if (verbosity_val > 0.and.mpienv%rank == 0) then
      write (output_unit,'("Electronic temperature: ",f10.2," K  (kT = ",es12.5," Eh)")') &
         & etemp_val,kt
    end if

    select case (method)

    case ('dc-gfn1')
      call new_gfn1_calculator(gfn1_calc,mol,error)
      if (allocated(error)) then
        if (mpienv%rank == 0) write (error_unit,'(a)') error%message
        call mpi_abort_all(1)
      end if
      dc%calc = gfn1_calc
      dc%calc%iterator%max_iter = max(250,mol%nat)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      call new_wavefunction(wfn,mol%nat,gfn1_calc%bas%nsh,gfn1_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val,mpi=mpienv)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val,mpi=mpienv)
      end if
      if (ctx%failed()) then
        if (mpienv%rank == 0) write (error_unit,'(a)') "DC-GFN1 singlepoint failed"
        call mpi_abort_all(1)
      end if
      if (mpienv%rank == 0) &
        write (output_unit,'("DC-GFN1 energy:", f20.10, " Eh")') energy

    case ('dc-gfn2')
      call new_gfn2_calculator(gfn1_calc,mol,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        call mpi_abort_all(1)
      end if
      dc%calc = gfn1_calc
      dc%calc%iterator%max_iter = max(250,mol%nat)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      call new_wavefunction(wfn,mol%nat,gfn1_calc%bas%nsh,gfn1_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val,mpi=mpienv)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val,mpi=mpienv)
      end if
      if (ctx%failed()) then
        if (mpienv%rank == 0) write (error_unit,'(a)') "DC-GFN2 singlepoint failed"
        call mpi_abort_all(1)
      end if
      if (mpienv%rank == 0) &
        write (output_unit,'("DC-GFN2 energy:", f20.10, " Eh")') energy

    case ('dc-gfn0')
      allocate (dc%gfn0_calc)
      dc%smooth_partition = do_smooth
      dc%smooth_type = smooth_type_val
      dc%becke_k = becke_k_val
      dc%smooth_par = smooth_par_val
      call new_gfn0_calculator(dc%gfn0_calc,mol,error)
      if (allocated(error)) then
        write (error_unit,'(a)') error%message
        call mpi_abort_all(1)
      end if
      call new_wavefunction(wfn,mol%nat,dc%gfn0_calc%bas%nsh, &
         & dc%gfn0_calc%bas%nao,1,kt)
      if (do_grad) then
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & gradient,sigma,verbosity=verbosity_val,mpi=mpienv)
      else
        call dc_xtb_singlepoint(ctx,mol,dc,wfn,accuracy_val,energy, &
           & verbosity=verbosity_val,mpi=mpienv)
      end if
      if (ctx%failed()) then
        if (mpienv%rank == 0) write (error_unit,'(a)') "DC-GFN0 singlepoint failed"
        call mpi_abort_all(1)
      end if
      if (mpienv%rank == 0) &
        write (output_unit,'("DC-GFN0 energy:", f20.10, " Eh")') energy


    case default
      if (mpienv%rank == 0) then
        write (error_unit,'("Unknown method: ", a)') trim(method)
        write (error_unit,'(a)') &
           & "Available DC methods: dc-gfn1, dc-gfn2, dc-gfn0"
      end if
      call mpi_abort_all(1)

    end select

  end associate

  if (do_grad .and. mpienv%rank == 0) then
    write (output_unit,'(a)') ""
    write (output_unit,'(a)') "Gradient (Eh/a0):"
    block
      integer :: iat
      do iat = 1,mol%nat
        write (output_unit,'(3(f16.10, 2x))') gradient(:,iat)
      end do
    end block
  end if

  if (verbosity_val > 0) then
    block
      real(wp) :: mem,mem_max
      mem = real(get_peak_rss_kb(),wp)
      mem_max = mem
#ifdef WITH_MPI
      call MPI_Reduce(mem,mem_max,1,MPI_DOUBLE_PRECISION,MPI_MAX,0, &
         & MPI_COMM_WORLD,ierr)
#endif
      if (mpienv%rank == 0.and.mem_max > 0.0_wp) &
        write (output_unit,'("Peak RSS (max over ranks): ",f14.2," MiB (",f10.3," GiB)")') &
           & mem_max/1024.0_wp,mem_max/1048576.0_wp
    end block
  end if

#ifdef WITH_MPI
  call MPI_Finalize(ierr)
#endif

contains

  subroutine print_help()
    write (output_unit,'(a)') &
       & "Usage: mpirun -np X tblitex-mpi [options] <structure-file>"
    write (output_unit,'(a)') ""
    write (output_unit,'(a)') "Options:"
    write (output_unit,'(a)') &
       & "  --method <name>         dc-gfn1, dc-gfn2, dc-gfn0 (default: dc-gfn1)"
    write (output_unit,'(a)') "  --threads, -T <int>     OMP threads per MPI rank"
    write (output_unit,'(a)') "  --charge, --chrg <int>  Total charge"
    write (output_unit,'(a)') "  --spin, --uhf <int>     Unpaired electrons"
    write (output_unit,'(a)') "  --grad                  Compute analytic gradient"
    write (output_unit,'(a)') "  --verbosity <int>       Output verbosity (default: 1)"
    write (output_unit,'(a)') "  -v                      Increment verbosity"
    write (output_unit,'(a)') "  --etemp <real>           Electronic temperature in K (default: 300)"
    write (output_unit,'(a)') "  --accuracy <real>       Numerical accuracy (default: 1.0)"
    write (output_unit,'(a)') "  --solver gvr|gvd        LAPACK solver algorithm (default: gvr)"
    write (output_unit,'(a)') "  --smooth                Enable Becke smooth DC partition weights"
    write (output_unit,'(a)') "  --smooth-type becke|erf Smoothing function type (default: becke)"
    write (output_unit,'(a)') "  --becke-k <int>         Becke iteration order (default: 3)"
    write (output_unit,'(a)') "  --smooth-par <real>     Erf sharpness parameter (default: 3.0)"
  end subroutine print_help

  subroutine mpi_abort_all(code)
    integer,intent(in) :: code
#ifdef WITH_MPI
    integer :: ierr2
    call MPI_Abort(MPI_COMM_WORLD,code,ierr2)
#else
    if (code /= 0) error stop
    stop
#endif
  end subroutine mpi_abort_all

end program tblitex_mpi_main
