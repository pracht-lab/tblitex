! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Packing map of the symmetric second moment, its inverse and the off-diagonal
!> multiplicities for the excited-state multipole expansion, in tblite's order.
module tblitex_excited_moments
  use mctc_env,only:wp
  implicit none
  private

  public :: nmom_monopole,nmom_dipole,nmom_full
  public :: nquad_packed,quad_alpha,quad_beta,quad_weight
  public :: quad_index,quad_unpack

  !> Moment channels per atom at the q, (q,mu) and (q,mu,Theta) truncations
  integer,parameter :: nmom_monopole = 1
  integer,parameter :: nmom_dipole = 4
  integer,parameter :: nmom_full = 10

  integer,parameter :: nquad_packed = 6

  !> Cartesian directions of each packed component (xx, xy, yy, xz, yz, zz)
  integer,parameter :: quad_alpha(nquad_packed) = [1,1,2,1,2,3]
  integer,parameter :: quad_beta(nquad_packed) = [1,2,2,3,3,3]
  !> Multiplicity in a full 3x3 double contraction, for plain packed symmetric
  !> matrices only; tblite's amat_sq already carries the factor two off-diagonal.
  real(wp),parameter :: quad_weight(nquad_packed) = &
     & [1.0_wp,2.0_wp,1.0_wp,2.0_wp,2.0_wp,1.0_wp]

contains

  pure function quad_index(alpha,beta) result(ij)
    !***********************************************************************
    !* Packed index of the second-moment component (alpha,beta), either order.
    !***********************************************************************
    integer,intent(in) :: alpha,beta
    integer :: ij
    integer :: lo,hi

    lo = min(alpha,beta)
    hi = max(alpha,beta)
    ij = hi*(hi - 1)/2 + lo

  end function quad_index

  pure subroutine quad_unpack(ij,alpha,beta)
    !***********************************************************************
    !* Cartesian directions of a packed second-moment component, alpha <= beta.
    !***********************************************************************
    integer,intent(in) :: ij
    integer,intent(out) :: alpha,beta

    alpha = quad_alpha(ij)
    beta = quad_beta(ij)

  end subroutine quad_unpack

end module tblitex_excited_moments
