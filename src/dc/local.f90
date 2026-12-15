! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Local Hamiltonian H^a and overlap S^a construction for each DC localization
!> region L(a), followed by a local generalized eigenvalue solve.
module tblitex_dc_local
  use mctc_env,only:wp,error_type
  use tblite_basis_type,only:basis_type
  use tblite_blas,only:gemm
  use tblitex_dc_type,only:dc_subsystem_type
  use tblite_integral_type,only:integral_type
  use tblite_lapack_sygvr,only:sygvr_solver,new_sygvr
  use tblite_scf_potential,only:potential_type
  implicit none
  private

  public :: build_local_hamiltonian,build_gfn0_local_hamiltonian, &
     & build_gfn2_local_hamiltonian,solve_local_subsystem

contains

  subroutine build_local_hamiltonian(sub,bas,ints,pot,H_loc,S_loc)
    !*****************************************************************************
    !* Local H^a, S^a [nao_loc,nao_loc] with the global Coulomb potential, Eq. 11 in paper:
    !* H^a_{ij} = H0_{mu,nu} - (1/2)(vao_mu+vao_nu) S_{mu,nu}, mu = ao_loc(i), nu = ao_loc(j)
    !*****************************************************************************
    type(dc_subsystem_type),intent(in) :: sub
    type(basis_type),intent(in) :: bas
    type(integral_type),intent(in) :: ints
    type(potential_type),intent(in) :: pot
    real(wp),intent(out) :: H_loc(:,:)
    real(wp),intent(out) :: S_loc(:,:)

    integer :: i,j,iao,jao,ish,n
    real(wp),allocatable :: vao(:)

    n = sub%nao_loc

    !$omp parallel do default(shared) private(i,j,iao,jao) if(n > 64)
    do j = 1,n
      jao = sub%ao_loc(j)
      do i = 1,n
        iao = sub%ao_loc(i)
        S_loc(i,j) = ints%overlap(iao,jao)
        H_loc(i,j) = ints%hamiltonian(iao,jao)
      end do
    end do

    !>-- AO potentials as in add_vat_to_vsh + add_vsh_to_vao (spin=1)
    allocate (vao(bas%nao),source=0.0_wp)
    do ish = 1,bas%nsh
      associate (vsh_eff => pot%vsh(ish,1)+pot%vat(bas%sh2at(ish),1))
        do iao = 1,bas%nao_sh(ish)
          vao(bas%iao_sh(ish)+iao) = vao(bas%iao_sh(ish)+iao)+vsh_eff
        end do
      end associate
    end do

    !>-- Add the potential to H^a, same sign as add_vao_to_h1 in potential.f90
    !$omp parallel do default(shared) private(i,j,iao,jao) if(n > 64)
    do j = 1,n
      jao = sub%ao_loc(j)
      do i = 1,n
        iao = sub%ao_loc(i)
        H_loc(i,j) = H_loc(i,j)-0.5_wp*(vao(iao)+vao(jao))*S_loc(i,j)
      end do
    end do

  end subroutine build_local_hamiltonian

  subroutine build_gfn0_local_hamiltonian(sub,ints,H_loc,S_loc)
    !*******************************************************************************
    !* Slice local H^a and S^a sub-blocks for a GFN0 subsystem. No Coulomb
    !* potential: get_selfenergy baked the charge and CN shifts into H0 already.
    !*******************************************************************************
    type(dc_subsystem_type),intent(in) :: sub
    type(integral_type),intent(in) :: ints
    real(wp),intent(out) :: H_loc(:,:)
    real(wp),intent(out) :: S_loc(:,:)

    integer :: i,j,iao,jao,n

    n = sub%nao_loc

    do j = 1,n
      jao = sub%ao_loc(j)
      do i = 1,n
        iao = sub%ao_loc(i)
        S_loc(i,j) = ints%overlap(iao,jao)
        H_loc(i,j) = ints%hamiltonian(iao,jao)
      end do
    end do

  end subroutine build_gfn0_local_hamiltonian

  subroutine build_gfn2_local_hamiltonian(sub,bas,ints,pot,H_loc,S_loc)
    !*******************************************************************************
    !* Local H^a, S^a with the GFN2 Coulomb and multipole (aes2) potentials,
    !* same form as add_vmp_to_h1 of tblite/scf/potential.f90.
    !*******************************************************************************
    type(dc_subsystem_type),intent(in) :: sub
    type(basis_type),intent(in) :: bas
    type(integral_type),intent(in) :: ints
    type(potential_type),intent(in) :: pot
    real(wp),intent(out) :: H_loc(:,:)
    real(wp),intent(out) :: S_loc(:,:)

    integer :: i,j,iao,jao,ish,n,iat,jat
    real(wp),allocatable :: vao(:)

    n = sub%nao_loc

    !$omp parallel do default(shared) private(i,j,iao,jao) if(n > 64)
    do j = 1,n
      jao = sub%ao_loc(j)
      do i = 1,n
        iao = sub%ao_loc(i)
        S_loc(i,j) = ints%overlap(iao,jao)
        H_loc(i,j) = ints%hamiltonian(iao,jao)
      end do
    end do

    allocate (vao(bas%nao),source=0.0_wp)
    do ish = 1,bas%nsh
      associate (vsh_eff => pot%vsh(ish,1)+pot%vat(bas%sh2at(ish),1))
        do iao = 1,bas%nao_sh(ish)
          vao(bas%iao_sh(ish)+iao) = vao(bas%iao_sh(ish)+iao)+vsh_eff
        end do
      end associate
    end do

    !>-- The multipole term pairs dipole(:,iao,jao) with vdp of jat=ao2at(jao)
    !$omp parallel do default(shared) private(i,j,iao,jao,iat,jat) if(n > 64)
    do j = 1,n
      jao = sub%ao_loc(j)
      jat = bas%ao2at(jao)
      do i = 1,n
        iao = sub%ao_loc(i)
        iat = bas%ao2at(iao)
        H_loc(i,j) = H_loc(i,j) &
          & - 0.5_wp*(vao(iao)+vao(jao))*S_loc(i,j) &
          & - 0.5_wp*dot_product(ints%dipole(:,iao,jao),    pot%vdp(:,jat,1)) &
          & - 0.5_wp*dot_product(ints%dipole(:,jao,iao),    pot%vdp(:,iat,1)) &
          & - 0.5_wp*dot_product(ints%quadrupole(:,iao,jao),pot%vqp(:,jat,1)) &
          & - 0.5_wp*dot_product(ints%quadrupole(:,jao,iao),pot%vqp(:,iat,1))
      end do
    end do

  end subroutine build_gfn2_local_hamiltonian

  subroutine solve_local_subsystem(sub,H_loc,S_loc,error)
    !*****************************************************************************
    !* Solve H^a C^a = eps^a S^a C^a and fill sub%evals, sub%evecs, sub%norm_cent.
    !* H_loc is overwritten by C^a, S_loc is unchanged.
    !*****************************************************************************
    type(dc_subsystem_type),intent(inout) :: sub
    real(wp),intent(inout) :: H_loc(:,:)
    real(wp),intent(in) :: S_loc(:,:)
    type(error_type),allocatable,intent(out) :: error

    type(sygvr_solver) :: solver
    integer :: p,i,j,n
    real(wp),allocatable :: SC(:,:),S_work(:,:)
    real(wp) :: nel_dummy(2),f

    n = sub%nao_loc
    if (n == 0) return

    !>-- Smooth buffer membership: scale different-atom elements of H^a and S^a by
    !>   sigma_i*sigma_j so a buffer atom with sigma->0 decouples continuously. S^a
    !>   stays PD, being a convex combination of S^a and its atomic block diagonal.
    allocate (S_work(n,n))
    if (allocated(sub%ao_sca)) then
      do j = 1,n
        do i = 1,n
          if (sub%ao_atom(i) == sub%ao_atom(j)) then
            f = 1.0_wp
          else
            f = sub%ao_sca(i)*sub%ao_sca(j)
          end if
          S_work(i,j) = f*S_loc(i,j)
          H_loc(i,j) = f*H_loc(i,j)
        end do
      end do
    else
      S_work = S_loc
    end if

    !>-- nel and kt are not used for solve_dp
    nel_dummy = [0.0_wp,0.0_wp]
    call new_sygvr(solver,S_work,nel_dummy,0.0_wp)

    call solver%solve(H_loc,S_work,sub%evals,error)
    if (allocated(error)) return

    sub%evecs = H_loc

    !>-- norm_cent(p) = sum_i w_i (S^a C^a)_{ip} C^a_{ip}, with the S^a of the solve
    allocate (SC(n,n),source=0.0_wp)
    call gemm(S_work,sub%evecs,SC)

    sub%norm_cent(:) = 0.0_wp
    !$omp parallel do default(shared) private(p,i) if(n > 64)
    do p = 1,n
      do i = 1,n
        sub%norm_cent(p) = sub%norm_cent(p) &
           & +sub%ao_weights(i)*SC(i,p)*sub%evecs(i,p)
      end do
    end do

  end subroutine solve_local_subsystem

end module tblitex_dc_local
