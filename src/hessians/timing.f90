! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Hierarchical wall-time instrumentation for the Hessian drivers,
!> steered by TBLITEX_HESS_TIMING (0 off, 1 top level, 2 kernel, 3 sub kernel).
module tblitex_hessian_timing
  use mctc_env,only:wp
  use iso_fortran_env,only:int64,output_unit
  implicit none
  private

  public :: htimer_init,htimer_now,htimer_acc,htimer_report,htimer_enabled
  public :: htimer_count_apply,htimer_level,htimer_set_level

  integer,parameter,public :: ht_nbucket = 22

  !>-- top level first, then the children of rebuild, b0, solve, closed and band
  integer,parameter,public :: ht_rebuild = 1,ht_solve = 2,ht_contract = 3, &
     & ht_piece2 = 4,ht_setup = 5,ht_closed = 6
  integer,parameter,public :: ht_rb_fpass = 7,ht_rb_b0 = 8
  integer,parameter,public :: ht_b0_ds = 9,ht_b0_metric = 10
  integer,parameter,public :: ht_sv_kernel = 11,ht_sv_cg = 12
  integer,parameter,public :: ht_cl_band = 13,ht_cl_disp = 14,ht_cl_coul = 15, &
     & ht_cl_rep = 16,ht_cl_srb = 17,ht_cl_ies = 18
  integer,parameter,public :: ht_bd_geom = 19,ht_bd_aesm = 20,ht_bd_aesc = 21, &
     & ht_bd_potx = 22

  character(len=10),parameter :: htname(ht_nbucket) = [character(len=10) :: &
     & "rebuild","solve","contract","piece2","setup","closed", &
     & "fpass","b0", &
     & "dS","metric", &
     & "kernel","bicgstab", &
     & "band","dispersion","coulomb","repulsion","srb","ies", &
     & "geom","aes-metric","aes-cross","potcross"]

  !> Parent bucket (0 = top level)
  integer,parameter :: htpar(ht_nbucket) = [ &
     &  0, 0, 0, 0, 0, 0, &
     &  1, 1, &
     &  8, 8, &
     &  2, 2, &
     &  6, 6, 6, 6, 6, 6, &
     & 13,13,13,13]

  !> Minimum verbosity level at which a bucket is reported
  integer,parameter :: htlev(ht_nbucket) = [ &
     &  1, 1, 1, 1, 1, 1, &
     &  2, 2, &
     &  3, 3, &
     &  2, 2, &
     &  2, 2, 2, 2, 2, 2, &
     &  3, 3, 3, 3]

  logical,protected :: htimer_enabled = .false.
  integer,protected :: htimer_level = 0
  real(wp) :: htacc(ht_nbucket) = 0.0_wp
  real(wp) :: htwall0 = 0.0_wp
  integer :: htnapply = 0
  !> CLI override of the verbosity level; -1 = unset, env var decides
  integer :: htlevel_cli = -1

contains

  subroutine htimer_set_level(level)
    !***********************************************************************
    !* CLI level override applied at the next htimer_init; negative clears it.
    !***********************************************************************
    integer,intent(in) :: level

    htlevel_cli = level
  end subroutine htimer_set_level

  subroutine htimer_init()
    !***********************************************************************
    !* Per-driver reset: level from the CLI override, else TBLITEX_HESS_TIMING
    !* (unparsable or negative reads as 1); zeroes buckets, starts the wall clock.
    !***********************************************************************
    character(len=32) :: val
    integer :: stat,ln,ios,lev

    lev = 0
    if (htlevel_cli >= 0) then
      lev = htlevel_cli
    else
      call get_environment_variable("TBLITEX_HESS_TIMING",val,ln,stat)
      if (stat == 0 .and. ln > 0) then
        select case (trim(val))
        case ("0","no","off","false")
          lev = 0
        case ("yes","on","true")
          lev = 1
        case default
          read (val,*,iostat=ios) lev
          if (ios /= 0) lev = 1
          if (lev < 0) lev = 1
        end select
      end if
    end if

    htimer_level = lev
    htimer_enabled = lev > 0
    htacc(:) = 0.0_wp
    htnapply = 0
    htwall0 = htimer_now()
  end subroutine htimer_init

  subroutine htimer_count_apply()
    !***********************************************************************
    !* Count one CP-SCC operator apply (A.x).
    !***********************************************************************
    if (.not.htimer_enabled) return
    !$omp atomic
    htnapply = htnapply+1
  end subroutine htimer_count_apply

  function htimer_now() result(t)
    !***********************************************************************
    !* Wall-clock reading in seconds, meaningful only as a difference.
    !***********************************************************************
    real(wp) :: t
    integer(int64) :: c,r

    call system_clock(c,r)
    t = real(c,wp)/real(r,wp)
  end function htimer_now

  subroutine htimer_acc(bucket,t0)
    !***********************************************************************
    !* Add (now - t0) seconds to a bucket. Buckets touched in the parallel
    !* column loop accumulate CPU-seconds, not wall time.
    !***********************************************************************
    integer,intent(in) :: bucket
    real(wp),intent(in) :: t0
    real(wp) :: dt

    if (.not.htimer_enabled) return
    dt = htimer_now()-t0
    !$omp atomic
    htacc(bucket) = htacc(bucket)+dt
  end subroutine htimer_acc

  subroutine htimer_report(label,ncol)
    !***********************************************************************
    !* Print the bucket tree down to the active level, then sum, wall and the
    !* UNACCOUNTED remainder; ncol = number of Hessian columns (3*nat).
    !***********************************************************************
    character(len=*),intent(in) :: label
    integer,intent(in) :: ncol
    real(wp) :: tot,wall,unacc
    integer :: i

    if (.not.htimer_enabled) return
    wall = htimer_now()-htwall0
    tot = 0.0_wp
    do i = 1,ht_nbucket
      if (htpar(i) == 0) tot = tot+htacc(i)
    end do
    unacc = wall-tot

    write (output_unit,'(a)') ""
    write (output_unit,'(3a,i0,a)') "Hessian timing breakdown: ",trim(label), &
       & "  (level ",htimer_level,")"
    write (output_unit,'(a,i0)') "  columns: ",ncol
    do i = 1,ht_nbucket
      if (htpar(i) /= 0) cycle
      call print_tree(i,0)
    end do
    call print_row("sum",0,tot)
    call print_row("wall",0,wall)
    call print_row("UNACCOUNTED",0,unacc)
    if (htnapply > 0) then
      write (output_unit,'(2x,a12,i10,"    (",f9.2," /col)")') "applies", &
         & htnapply,real(htnapply,wp)/real(max(ncol,1),wp)
    end if

  contains

    recursive subroutine print_tree(ib,depth)
      !***********************************************************************
      !* Print bucket ib and, level permitting, its nonzero children.
      !***********************************************************************
      integer,intent(in) :: ib,depth
      integer :: j

      if (htlev(ib) > htimer_level) return
      if (depth > 0 .and. htacc(ib) == 0.0_wp) return
      call print_row(htname(ib),depth,htacc(ib))
      do j = 1,ht_nbucket
        if (htpar(j) == ib) call print_tree(j,depth+1)
      end do
    end subroutine print_tree

    subroutine print_row(name,depth,t)
      !***********************************************************************
      !* One indented seconds / s-per-col / percent-of-wall line.
      !***********************************************************************
      character(len=*),intent(in) :: name
      integer,intent(in) :: depth
      real(wp),intent(in) :: t
      character(len=32) :: pad

      pad = ""
      write (output_unit,'(2x,a,a12,f10.3," s  (",f9.4," s/col, ",f6.1," %)")') &
         & pad(1:2*depth),name,t,t/real(max(ncol,1),wp), &
         & 100.0_wp*t/max(wall,tiny(1.0_wp))
    end subroutine print_row

  end subroutine htimer_report

end module tblitex_hessian_timing
