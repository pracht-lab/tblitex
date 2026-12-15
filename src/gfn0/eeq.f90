! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Dense EEQ2019 system shared by the GFN0 single point and the closed-form
!> charge Hessians: the augmented matrix [J 1; 1 0], the right-hand side, dJ/dR x,
!> and the solve with an optional implicit-solvation kernel M added to J.
module tblitex_gfn0_eeq
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use multicharge_model,only:mchrg_model_type
  use tblitex_gfn0_solvation,only:gfn0_solvation,gfn0_solvation_cache,solvation_update, &
     & solvation_add_kernel,solvation_energy,solvation_gradient,solvation_kernel_deriv
  implicit none
  private

  public :: eeq2019_matrix,eeq2019_rhs,eeq2019_coulomb_deriv,solvated_eeq

  real(wp),parameter :: sqrtpi = 1.7724538509055160_wp
  real(wp),parameter :: sqrt2pi = 0.7978845608028654_wp
  real(wp),parameter :: reg = 1.0e-14_wp

contains

  subroutine eeq2019_matrix(mchrg,mol,amat)
    !***********************************
    !* Augmented EEQ2019 matrix (nat+1,nat+1): J_ii = eta + sqrt(2/pi)/rad,
    !* J_ij = erf(r gam)/r, plus the total-charge constraint row and column.
    !***********************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(out) :: amat(:,:)

    integer :: nat,n1,iat,jat,izp,jzp
    real(wp) :: rij(3),r1,r2,g2,gam,ev

    nat = mol%nat; n1 = nat+1
    amat(:,:) = 0.0_wp
    do iat = 1,nat
      izp = mol%id(iat)
      amat(iat,iat) = mchrg%eta(izp)+sqrt2pi/mchrg%rad(izp)
      do jat = 1,iat-1
        jzp = mol%id(jat)
        rij = mol%xyz(:,iat)-mol%xyz(:,jat)
        r2 = sum(rij**2)
        r1 = sqrt(r2)
        g2 = mchrg%rad(izp)**2+mchrg%rad(jzp)**2
        gam = 1.0_wp/sqrt(g2)
        ev = erf(r1*gam)/r1
        amat(iat,jat) = ev
        amat(jat,iat) = ev
      end do
      amat(iat,n1) = 1.0_wp
      amat(n1,iat) = 1.0_wp
    end do
  end subroutine eeq2019_matrix

  subroutine eeq2019_rhs(mchrg,mol,cn,charge,rhs)
    !***********************************
    !* Right-hand side b_i = -chi_i + kcn_i cn_i/sqrt(cn_i), rhs(nat+1) = charge.
    !***********************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: cn(:),charge
    real(wp),intent(out) :: rhs(:)

    integer :: iat,izp

    do iat = 1,mol%nat
      izp = mol%id(iat)
      rhs(iat) = -mchrg%chi(izp)+mchrg%kcnchi(izp)*(cn(iat)/sqrt(cn(iat)+reg))
    end do
    rhs(mol%nat+1) = charge
  end subroutine eeq2019_rhs

  subroutine eeq2019_coulomb_deriv(mchrg,mol,xat,uf)
    !***********************************
    !* uf(:,a) += (dJ/dR_a) x, a = 3*(iat-1)+ic.
    !***********************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: xat(:)
    real(wp),intent(inout) :: uf(:,:)

    integer :: iat,jat,izp,jzp,ic
    real(wp) :: rij(3),ehat(3),r1,r2,g2,gam,erfv,ev,kr

    do iat = 1,mol%nat
      izp = mol%id(iat)
      do jat = 1,iat-1
        jzp = mol%id(jat)
        rij = mol%xyz(:,iat)-mol%xyz(:,jat)
        r2 = sum(rij**2)
        r1 = sqrt(r2)
        ehat = rij/r1
        g2 = mchrg%rad(izp)**2+mchrg%rad(jzp)**2
        gam = 1.0_wp/sqrt(g2)
        erfv = erf(r1*gam)
        ev = exp(-r2*gam*gam)
        kr = 2.0_wp*gam/(sqrtpi*r1)*ev-erfv/r2
        do ic = 1,3
          uf(iat,3*(iat-1)+ic) = uf(iat,3*(iat-1)+ic)+kr*ehat(ic)*xat(jat)
          uf(jat,3*(iat-1)+ic) = uf(jat,3*(iat-1)+ic)+kr*ehat(ic)*xat(iat)
          uf(iat,3*(jat-1)+ic) = uf(iat,3*(jat-1)+ic)-kr*ehat(ic)*xat(jat)
          uf(jat,3*(jat-1)+ic) = uf(jat,3*(jat-1)+ic)-kr*ehat(ic)*xat(iat)
        end do
      end do
    end do
  end subroutine eeq2019_coulomb_deriv

  subroutine solvated_eeq(mchrg,mol,cn,dcndr,qat,e_ies,error,solv,epolar,enonpolar, &
     & gradient,sigma,dqdr,dqdL)
    !***********************************
    !* EEQ charges minimising E = q^T(1/2 J q - b) + 1/2 q^T M q + G_np under the
    !* charge constraint, M the solvation kernel (zero without solv). e_ies is
    !* the gas-phase form at the solvated charges, epolar = 1/2 q^T M q,
    !* enonpolar = SASA + shift. gradient/sigma get dE/dR at fixed q (molecular
    !* virial sum_A g_A (x) R_A), dqdr(c,B,K) = dq_K/dR_cB. cn, dcndr: the CN
    !* entering b and its derivative.
    !***********************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: cn(:),dcndr(:,:,:)
    real(wp),intent(out) :: qat(:)
    real(wp),intent(out) :: e_ies
    type(error_type),allocatable,intent(out) :: error
    type(gfn0_solvation),intent(in),optional :: solv
    real(wp),intent(out),optional :: epolar,enonpolar
    real(wp),contiguous,intent(inout),optional :: gradient(:,:),sigma(:,:)
    real(wp),intent(out),optional :: dqdr(:,:,:),dqdL(:,:,:)

    integer :: nat,n1,ndof,iat,izp,a,info
    real(wp) :: ep,enp
    integer,allocatable :: ipiv(:)
    real(wp),allocatable :: amat(:,:),jmat(:,:),rhs(:),dbf(:,:),uf(:,:),rsol(:,:),geeq(:,:)
    type(gfn0_solvation_cache) :: scache

    nat = mol%nat; n1 = nat+1; ndof = 3*nat
    if (any(mol%periodic)) then
      call fatal_error(error,"Dense EEQ solve is only available for molecular systems")
      return
    end if

    allocate (amat(n1,n1),rhs(n1),ipiv(n1))
    call eeq2019_matrix(mchrg,mol,amat)
    call eeq2019_rhs(mchrg,mol,cn,mol%charge,rhs)
    jmat = amat(:nat,:nat)
    if (present(solv)) then
      call solvation_update(solv,mol,scache)
      call solvation_add_kernel(solv,mol,scache,amat,error)
      if (allocated(error)) return
    end if

    call dgetrf(n1,n1,amat,n1,ipiv,info)
    if (info == 0) call dgetrs("N",n1,1,amat,n1,ipiv,rhs,n1,info)
    if (info /= 0) then
      call fatal_error(error,"EEQ: factorisation of the charge equations failed")
      return
    end if
    qat(:) = rhs(:nat)

    call eeq2019_rhs(mchrg,mol,cn,mol%charge,rhs)
    e_ies = dot_product(qat,0.5_wp*matmul(jmat,qat)-rhs(:nat))
    ep = 0.0_wp; enp = 0.0_wp
    if (present(solv)) call solvation_energy(solv,mol,scache,qat,ep,enp)
    if (present(epolar)) epolar = ep
    if (present(enonpolar)) enonpolar = enp

    if (.not.(present(gradient).or.present(dqdr))) return

    !>-- db/dR_a and (dJ/dR_a) q, flat as (nat,ndof)
    allocate (dbf(nat,ndof),uf(nat,ndof),source=0.0_wp)
    do iat = 1,nat
      izp = mol%id(iat)
      do a = 1,nat
        dbf(iat,3*(a-1)+1:3*a) = mchrg%kcnchi(izp) &
           & *((0.5_wp*cn(iat)+reg)*(cn(iat)+reg)**(-1.5_wp))*dcndr(:,a,iat)
      end do
    end do
    call eeq2019_coulomb_deriv(mchrg,mol,qat,uf)

    if (present(gradient)) then
      allocate (geeq(3,nat),source=0.0_wp)
      geeq(:,:) = reshape(matmul(qat,0.5_wp*uf-dbf),[3,nat])
      if (present(solv)) call solvation_gradient(solv,mol,scache,qat,geeq)
      gradient(:,:) = gradient+geeq
      if (present(sigma)) sigma(:,:) = sigma+matmul(geeq,transpose(mol%xyz))
    end if

    if (present(dqdr)) then
      !>-- dq/dR_a = -S rho_a, rho_a = (dJ/dR_a + dM/dR_a) q - db/dR_a
      if (present(solv)) then
        call solvation_kernel_deriv(solv,mol,scache,qat,uf,error)
        if (allocated(error)) return
      end if
      allocate (rsol(n1,ndof),source=0.0_wp)
      rsol(:nat,:) = uf-dbf
      call dgetrs("N",n1,ndof,amat,n1,ipiv,rsol,n1,info)
      if (info /= 0) then
        call fatal_error(error,"EEQ: charge derivative solve failed")
        return
      end if
      do iat = 1,nat
        dqdr(:,:,iat) = -reshape(rsol(iat,:),[3,nat])
      end do
      if (present(dqdL)) then
        do iat = 1,nat
          dqdL(:,:,iat) = matmul(dqdr(:,:,iat),transpose(mol%xyz))
        end do
      end if
    end if
  end subroutine solvated_eeq

end module tblitex_gfn0_eeq
