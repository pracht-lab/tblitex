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

!> Thin MPI wrapper for DC-xTB: replicated data, with the diag loop and density
!> assembly distributed round-robin.  Without WITH_MPI every routine is a no-op.
module tblitex_dc_mpi
#ifdef WITH_MPI
  use mpi
#endif
  use mctc_env,only:wp
  use tblitex_dc_type,only:dc_subsystem_type
  implicit none
  private

  public :: dc_mpi_env,dc_mpi_init_env
  public :: dc_mpi_allreduce_inplace,dc_mpi_allgatherv_evals

  type :: dc_mpi_env
    integer :: rank   = 0
    integer :: nprocs = 1
    integer :: comm   = 0
  end type dc_mpi_env

contains

  subroutine dc_mpi_init_env(env)
    !***********************************************
    !* Populate dc_mpi_env from MPI_COMM_WORLD.
    !***********************************************
    type(dc_mpi_env),intent(out) :: env
#ifdef WITH_MPI
    integer :: ierr
    call MPI_Comm_rank(MPI_COMM_WORLD,env%rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,env%nprocs,ierr)
    env%comm = MPI_COMM_WORLD
#else
    env%rank   = 0
    env%nprocs = 1
    env%comm   = 0
#endif
  end subroutine dc_mpi_init_env


  subroutine dc_mpi_allreduce_inplace(env,buf,n)
    !***********************************************
    !* In-place MPI_Allreduce(SUM) on buf(1:n).
    !***********************************************
    type(dc_mpi_env),intent(in) :: env
    integer,intent(in)          :: n
    real(wp),intent(inout)      :: buf(*)
#ifdef WITH_MPI
    integer :: ierr
    if (env%nprocs > 1) then
      call MPI_Allreduce(MPI_IN_PLACE,buf,n,MPI_DOUBLE_PRECISION, &
         & MPI_SUM,env%comm,ierr)
    end if
#else
    if (.false.) print*,env%rank,n,buf(1)
#endif
  end subroutine dc_mpi_allreduce_inplace


  subroutine dc_mpi_allgatherv_evals(env,sub,n_sub)
    !***********************************************
    !* Broadcast evals and norm_cent from their owner ranks,
    !* so every rank can find the global Fermi level.
    !***********************************************
    type(dc_mpi_env),intent(in)          :: env
    type(dc_subsystem_type),intent(inout) :: sub(:)
    integer,intent(in)                   :: n_sub
#ifdef WITH_MPI
    integer :: isub,n,ierr
    if (env%nprocs <= 1) return
    do isub = 1,n_sub
      n = sub(isub)%nao_loc
      if (n == 0) cycle
      call MPI_Bcast(sub(isub)%evals,n,MPI_DOUBLE_PRECISION, &
         & mod(isub-1,env%nprocs),env%comm,ierr)
      call MPI_Bcast(sub(isub)%norm_cent,n,MPI_DOUBLE_PRECISION, &
         & mod(isub-1,env%nprocs),env%comm,ierr)
    end do
#else
    if (.false.) print*,env%rank,n_sub,sub(1)%nao_loc
#endif
  end subroutine dc_mpi_allgatherv_evals

end module tblitex_dc_mpi
