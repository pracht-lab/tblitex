! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Weighted second geometric derivative of the EEQ atomic charges,
!> Hw = sum_K w_K d^2 q_K/dR^2 with w_K = dE/dq_K, by central difference of the
!> analytic dqdr for any charge model and in closed form for EEQ2019.
module tblitex_hessian_eeq
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use multicharge,only:get_charges
  use multicharge_model,only:mchrg_model_type
  use mctc_ncoord_erf,only:erf_ncoord_type,new_erf_ncoord
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  use tblitex_hessian_cn,only:cn_weighted_hessian
  use tblitex_gfn0_eeq,only:eeq2019_matrix,eeq2019_rhs,eeq2019_coulomb_deriv
  use tblitex_gfn0_solvation,only:gfn0_solvation,gfn0_solvation_cache,solvation_update, &
     & solvation_add_kernel,solvation_kernel_deriv,solvation_hessian, &
     & solvation_bilinear_hessian
  implicit none
  private

  public :: charge_provider,eeq_weighted_charge_hessian
  public :: eeq2019_weighted_charge_hessian
  public :: eeq2019_ies_energy_hessian

  real(wp),parameter :: sqrtpi = 1.7724538509055160_wp
  real(wp),parameter :: reg = 1.0e-14_wp

  abstract interface
    !> Charge oracle: solve the EEQ / EEQ-BC system at geometry `mol`.
    !> dqdr(c,A,K) = d q_K / d R_(c,A), charge atom last.
    subroutine charge_provider(mol,qat,dqdr,error)
      import :: structure_type,wp,error_type
      type(structure_type),intent(in) :: mol
      real(wp),intent(out) :: qat(:)
      real(wp),intent(out) :: dqdr(:,:,:)
      type(error_type),allocatable,intent(out) :: error
    end subroutine charge_provider
  end interface

contains

  subroutine eeq_weighted_charge_hessian(mol,provider,w,hessw,error,step,symmetrize)
    !***********************************************************************
    !* hessw((c,A),(d,B)) = sum_K w_K d^2 q_K / dR_(c,A) dR_(d,B), one central
    !* difference of the analytic charge gradient per DOF (w constant in R);
    !* w=1 must give identically zero. hessw is (3*nat,3*nat) in DOF order
    !* 3*(A-1)+c, symmetrized by default; step is the FD step in bohr (1e-3).
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    procedure(charge_provider) :: provider
    real(wp),intent(in) :: w(:)
    real(wp),intent(out) :: hessw(:,:)
    type(error_type),allocatable,intent(out) :: error
    real(wp),intent(in),optional :: step
    logical,intent(in),optional :: symmetrize

    type(structure_type) :: mtmp
    real(wp),allocatable :: qp(:),qm(:),dqp(:,:,:),dqm(:,:,:),gp(:,:),gm(:,:)
    real(wp) :: h
    integer :: nat,ndof,iat,ic,ib
    logical :: dosym

    nat = mol%nat
    ndof = 3*nat
    h = 1.0e-3_wp
    if (present(step)) h = step
    dosym = .true.
    if (present(symmetrize)) dosym = symmetrize

    allocate (qp(nat),qm(nat),dqp(3,nat,nat),dqm(3,nat,nat),gp(3,nat),gm(3,nat))

    do iat = 1,nat
      do ic = 1,3
        ib = 3*(iat-1)+ic

        mtmp = mol
        mtmp%xyz(ic,iat) = mol%xyz(ic,iat)+h
        call provider(mtmp,qp,dqp,error)
        if (allocated(error)) return
        call contract_weight(dqp,w,gp)

        mtmp = mol
        mtmp%xyz(ic,iat) = mol%xyz(ic,iat)-h
        call provider(mtmp,qm,dqm,error)
        if (allocated(error)) return
        call contract_weight(dqm,w,gm)

        hessw(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    if (dosym) hessw = 0.5_wp*(hessw+transpose(hessw))

  end subroutine eeq_weighted_charge_hessian

  pure subroutine contract_weight(dqdr,w,g)
    !***********************************************************************
    !* g(c,A) = sum_K dqdr(c,A,K) w_K, the gradient of sum_K w_K q_K.
    !***********************************************************************
    real(wp),intent(in) :: dqdr(:,:,:)
    real(wp),intent(in) :: w(:)
    real(wp),intent(out) :: g(:,:)
    integer :: k,nat
    nat = size(w)
    g = 0.0_wp
    do k = 1,nat
      g(:,:) = g(:,:)+dqdr(:,:,k)*w(k)
    end do
  end subroutine contract_weight

  subroutine eeq2019_weighted_charge_hessian(mchrg,mol,w,hess,error,solv)
    !***********************************************************************
    !* Closed-form sum_K w_K d^2 q_K/dR dR for EEQ2019 charges, accumulated into
    !* hess (3*nat,3*nat). Molecular (0d) only. K = J (+ M with solv) and
    !* M[q;lambda]=[b;Q]; with the adjoint z = M^{-1}[w;0] and u_a = (d_a K) z,
    !*   Hw_ab = z^T(d2b - d2K q) - u_a^T dq_b - u_b^T dq_a.
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: w(:)
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(gfn0_solvation),intent(in),optional :: solv

    integer :: nat,n1,ndof,iat,ic,a,b,info
    real(wp) :: cnmax
    real(wp),allocatable :: q(:),dqdr(:,:,:),dqdL(:,:,:)
    real(wp),allocatable :: cnraw(:),dcnraw(:,:,:),cnv(:)
    real(wp),allocatable :: amat(:,:),rhs(:,:),zeta(:),qchk(:)
    real(wp),allocatable :: uf(:,:),dqf(:,:),ct(:,:)
    integer,allocatable :: ipiv(:)
    type(erf_ncoord_type) :: rawcn
    type(gfn0_solvation_cache) :: scache

    nat = mol%nat
    n1 = nat+1
    ndof = 3*nat
    if (any(mol%periodic)) then
      call fatal_error(error,"eeq2019_weighted_charge_hessian: molecular (0d) only")
      return
    end if

    allocate (q(nat),dqdr(3,nat,nat),dqdL(3,3,nat))
    if (.not.present(solv)) then
      call get_charges(mchrg,mol,error,q,dqdr,dqdL)
      if (allocated(error)) return
    end if

    call raw_cn(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,error)
    if (allocated(error)) return
    cnv = [(cnval(cnraw(iat),cnmax),iat=1,nat)]

    allocate (amat(n1,n1),rhs(n1,2),ipiv(n1))
    call eeq2019_matrix(mchrg,mol,amat)
    if (present(solv)) then
      call solvation_update(solv,mol,scache)
      call solvation_add_kernel(solv,mol,scache,amat,error)
      if (allocated(error)) return
    end if

    !>-- RHS: col1 = [b; Q_tot] (q-solve sanity), col2 = [w; 0] (adjoint)
    call eeq2019_rhs(mchrg,mol,cnv,mol%charge,rhs(:,1))
    rhs(:nat,2) = w
    rhs(n1,2) = 0.0_wp

    call dgetrf(n1,n1,amat,n1,ipiv,info)
    if (info /= 0) then
      call fatal_error(error,"eeq2019_weighted_charge_hessian: dgetrf failed")
      return
    end if
    call dgetrs("N",n1,2,amat,n1,ipiv,rhs,n1,info)
    if (info /= 0) then
      call fatal_error(error,"eeq2019_weighted_charge_hessian: dgetrs failed")
      return
    end if
    allocate (qchk(nat),zeta(nat))
    qchk = rhs(1:nat,1)
    zeta = rhs(1:nat,2)
    if (present(solv)) then
      q = qchk
    else if (maxval(abs(qchk-q)) > 1.0e-8_wp) then
      call fatal_error(error,"eeq2019_weighted_charge_hessian: rebuilt M inconsistent with get_charges")
      return
    end if

    !>-- u_a = (d_a K) zeta and dqf = dqdr, both flat as (nat, ndof)
    allocate (uf(nat,ndof),source=0.0_wp)
    allocate (dqf(nat,ndof))
    call eeq2019_coulomb_deriv(mchrg,mol,zeta,uf)
    if (present(solv)) then
      call solvated_charge_deriv(mchrg,mol,solv,scache,cnraw,dcnraw,cnmax,q,amat,ipiv,dqf, &
         & error)
      if (allocated(error)) return
      call solvation_kernel_deriv(solv,mol,scache,zeta,uf,error)
      if (allocated(error)) return
    else
      do a = 1,ndof
        ic = mod(a-1,3)+1
        b = (a-1)/3+1
        dqf(:,a) = dqdr(ic,b,:)
      end do
    end if

    call coulomb_pair_hessian(mchrg,mol,zeta,q,-1.0_wp,hess)

    !>-- explicit chi block z^T d2b: log-cut CN chain plus a rank-one term
    call rhs_hessian(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,zeta,hess,error)
    if (allocated(error)) return

    if (present(solv)) then
      call solvation_bilinear_hessian(solv,mol,scache,zeta,q,-1.0_wp,hess,error)
      if (allocated(error)) return
    end if

    !>-- response coupling -(u_a^T dq_b + u_b^T dq_a)
    allocate (ct(ndof,ndof))
    ct = matmul(transpose(uf),dqf)
    do b = 1,ndof
      do a = 1,ndof
        hess(a,b) = hess(a,b)-ct(a,b)-ct(b,a)
      end do
    end do

  end subroutine eeq2019_weighted_charge_hessian

  subroutine eeq2019_ies_energy_hessian(mchrg,mol,mol_charge,hess,error,solv)
    !***********************************************************************
    !* Closed-form nuclear Hessian of the EEQ2019 IES energy E = 1/2 q^T J q -
    !* q^T b, plus the solvation free energy 1/2 q^T M q + G_np with solv,
    !* accumulated into hess. Molecular (0d) only. q is variational, so with
    !* K = J + M, rho_a = (d_a K) q - d_a b and S = (M^{-1})_{1:N,1:N}
    !*   d2E/dR_a dR_b = 1/2 q^T (d2K) q - (d2b)^T q + d2G_np - rho_a^T S rho_b.
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: mol_charge
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    type(gfn0_solvation),intent(in),optional :: solv

    integer :: nat,n1,ndof,iat,a,b,info
    real(wp) :: cnmax
    real(wp),allocatable :: q(:),dqdr(:,:,:),dqdL(:,:,:)
    real(wp),allocatable :: cnraw(:),dcnraw(:,:,:),cnv(:)
    real(wp),allocatable :: amat(:,:),rhs(:,:),qchk(:)
    real(wp),allocatable :: uf(:,:),rho(:,:),dbf(:,:),rsol(:,:),ct(:,:)
    integer,allocatable :: ipiv(:)
    type(erf_ncoord_type) :: rawcn
    type(gfn0_solvation_cache) :: scache

    nat = mol%nat
    n1 = nat+1
    ndof = 3*nat
    if (any(mol%periodic)) then
      call fatal_error(error,"eeq2019_ies_energy_hessian: molecular (0d) only")
      return
    end if

    allocate (q(nat),dqdr(3,nat,nat),dqdL(3,3,nat))
    if (.not.present(solv)) then
      call get_charges(mchrg,mol,error,q,dqdr,dqdL)
      if (allocated(error)) return
    end if

    call raw_cn(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,error)
    if (allocated(error)) return
    cnv = [(cnval(cnraw(iat),cnmax),iat=1,nat)]

    allocate (amat(n1,n1),rhs(n1,1),ipiv(n1))
    call eeq2019_matrix(mchrg,mol,amat)
    if (present(solv)) then
      call solvation_update(solv,mol,scache)
      call solvation_add_kernel(solv,mol,scache,amat,error)
      if (allocated(error)) return
    end if
    call eeq2019_rhs(mchrg,mol,cnv,mol_charge,rhs(:,1))

    call dgetrf(n1,n1,amat,n1,ipiv,info)
    if (info /= 0) then
      call fatal_error(error,"eeq2019_ies_energy_hessian: dgetrf failed")
      return
    end if
    call dgetrs("N",n1,1,amat,n1,ipiv,rhs,n1,info)
    if (info /= 0) then
      call fatal_error(error,"eeq2019_ies_energy_hessian: dgetrs failed")
      return
    end if
    allocate (qchk(nat))
    qchk = rhs(1:nat,1)
    if (present(solv)) then
      q = qchk
    else if (maxval(abs(qchk-q)) > 1.0e-8_wp) then
      call fatal_error(error,"eeq2019_ies_energy_hessian: rebuilt M inconsistent with get_charges")
      return
    end if

    !>-- residual rho_a = (d_a K) q - d_a b, flat as (nat, ndof)
    allocate (dbf(nat,ndof))
    call rhs_deriv(mchrg,mol,cnraw,dcnraw,cnmax,dbf)

    !>-- explicit 1/2 q^T (d2J) q and 1/2 q^T (d2M) q + d2G_np
    call coulomb_pair_hessian(mchrg,mol,q,q,0.5_wp,hess)
    allocate (uf(nat,ndof),source=0.0_wp)
    call eeq2019_coulomb_deriv(mchrg,mol,q,uf)
    if (present(solv)) then
      call solvation_kernel_deriv(solv,mol,scache,q,uf,error)
      if (allocated(error)) return
      call solvation_hessian(solv,mol,scache,q,hess,error)
      if (allocated(error)) return
    end if

    allocate (rho(nat,ndof))
    rho = uf-dbf

    !>-- explicit chi block -(d2b)^T q: log-cut CN chain plus a rank-one term
    call rhs_hessian(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,-q,hess,error)
    if (allocated(error)) return

    !>-- response coupling -rho_a^T S rho_b via S rho_b = (M^{-1}[rho_b;0])_1:N
    allocate (rsol(n1,ndof),source=0.0_wp)
    rsol(1:nat,:) = rho
    call dgetrs("N",n1,ndof,amat,n1,ipiv,rsol,n1,info)
    if (info /= 0) then
      call fatal_error(error,"eeq2019_ies_energy_hessian: dgetrs (coupling) failed")
      return
    end if
    allocate (ct(ndof,ndof))
    ct = matmul(transpose(rho),rsol(1:nat,:))
    do b = 1,ndof
      do a = 1,ndof
        hess(a,b) = hess(a,b)-ct(a,b)
      end do
    end do

  end subroutine eeq2019_ies_energy_hessian

  subroutine solvated_charge_deriv(mchrg,mol,solv,scache,cnraw,dcnraw,cnmax,q,amat,ipiv, &
     & dqf,error)
    !***********************************************************************
    !* dqf(:,a) = dq/dR_a = -S [(d_a J + d_a M) q - d_a b] with the factorized
    !* augmented solvated matrix (amat, ipiv).
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    type(gfn0_solvation),intent(in) :: solv
    type(gfn0_solvation_cache),intent(inout) :: scache
    real(wp),intent(in) :: cnraw(:),dcnraw(:,:,:),cnmax,q(:),amat(:,:)
    integer,intent(in) :: ipiv(:)
    real(wp),intent(out) :: dqf(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: nat,n1,info
    real(wp),allocatable :: dbf(:,:),rsol(:,:)

    nat = mol%nat; n1 = nat+1
    allocate (dbf(nat,3*nat),rsol(n1,3*nat),source=0.0_wp)
    call rhs_deriv(mchrg,mol,cnraw,dcnraw,cnmax,dbf)
    call eeq2019_coulomb_deriv(mchrg,mol,q,rsol)
    call solvation_kernel_deriv(solv,mol,scache,q,rsol(:nat,:),error)
    if (allocated(error)) return
    rsol(:nat,:) = rsol(:nat,:)-dbf
    call dgetrs("N",n1,3*nat,amat,n1,ipiv,rsol,n1,info)
    if (info /= 0) then
      call fatal_error(error,"solvated_charge_deriv: dgetrs failed")
      return
    end if
    dqf(:,:) = -rsol(:nat,:)
  end subroutine solvated_charge_deriv

  subroutine raw_cn(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,error)
    !***********************************************************************
    !* Raw (uncut) erf CN and Jacobian of the charge model; cnmax < 0: no log-cut.
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    type(erf_ncoord_type),intent(out) :: rawcn
    real(wp),allocatable,intent(out) :: cnraw(:),dcnraw(:,:,:)
    real(wp),intent(out) :: cnmax
    type(error_type),allocatable,intent(out) :: error

    real(wp),allocatable :: kcn_rc(:),dcnrawL(:,:,:)
    real(wp) :: kcn,cutoff,nexp

    select type (nc => mchrg%ncoord)
    type is (erf_ncoord_type)
      kcn = nc%kcn; cutoff = nc%cutoff; nexp = nc%norm_exp; cnmax = nc%cut
      allocate (kcn_rc(size(nc%rcov)),source=nc%rcov)
    class default
      call fatal_error(error,"EEQ charge Hessian: the EEQ CN is not erf")
      return
    end select
    call new_erf_ncoord(rawcn,mol,kcn=kcn,cutoff=cutoff,rcov=kcn_rc,cut=-1.0_wp, &
       & norm_exp=nexp)
    allocate (cnraw(mol%nat),dcnraw(3,mol%nat,mol%nat),dcnrawL(3,3,mol%nat))
    call rawcn%get_cn(mol,cnraw,dcnraw,dcnrawL)
  end subroutine raw_cn

  subroutine rhs_deriv(mchrg,mol,cnraw,dcnraw,cnmax,dbf)
    !***********************************************************************
    !* dbf(i,a) = d b_i/dR_a = s'_i g'_i d_a cn_raw_i, flat as (nat, ndof).
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: cnraw(:),dcnraw(:,:,:),cnmax
    real(wp),intent(out) :: dbf(:,:)

    integer :: iat,a
    real(wp) :: gpv,spv

    dbf(:,:) = 0.0_wp
    do iat = 1,mol%nat
      gpv = gpcut(cnraw(iat),cnmax)
      spv = mchrg%kcnchi(mol%id(iat))*tpcn(cnval(cnraw(iat),cnmax))
      do a = 1,mol%nat
        dbf(iat,3*(a-1)+1:3*a) = spv*gpv*dcnraw(:,a,iat)
      end do
    end do
  end subroutine rhs_deriv

  subroutine rhs_hessian(mchrg,mol,rawcn,cnraw,dcnraw,cnmax,x,hess,error)
    !***********************************************************************
    !* hess += x^T d2b, the CN Hessian chain plus the rank-one b(cn) curvature.
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    type(erf_ncoord_type),intent(in) :: rawcn
    real(wp),intent(in) :: cnraw(:),dcnraw(:,:,:),cnmax,x(:)
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: nat,ndof,iat,a,b
    real(wp) :: gpv,gppv,spv,sppv,coef
    real(wp),allocatable :: wcn(:),civ(:)

    nat = mol%nat; ndof = 3*nat
    allocate (wcn(nat),civ(ndof))
    do iat = 1,nat
      gpv = gpcut(cnraw(iat),cnmax)
      gppv = gppcut(cnraw(iat),cnmax)
      spv = mchrg%kcnchi(mol%id(iat))*tpcn(cnval(cnraw(iat),cnmax))
      sppv = mchrg%kcnchi(mol%id(iat))*tppcn(cnval(cnraw(iat),cnmax))
      wcn(iat) = x(iat)*spv*gpv
      coef = x(iat)*(spv*gppv+sppv*gpv*gpv)
      do a = 1,nat
        civ(3*(a-1)+1:3*a) = dcnraw(:,a,iat)
      end do
      do b = 1,ndof
        do a = 1,ndof
          hess(a,b) = hess(a,b)+coef*civ(a)*civ(b)
        end do
      end do
    end do
    call cn_weighted_hessian(mol,rawcn,wcn,hess,error)
  end subroutine rhs_hessian

  subroutine coulomb_pair_hessian(mchrg,mol,x,y,cfac,hess)
    !***********************************************************************
    !* hess += cfac x^T (d2J) y over the atom pairs, weight x_i y_j + x_j y_i.
    !***********************************************************************
    class(mchrg_model_type),intent(in) :: mchrg
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: x(:),y(:),cfac
    real(wp),intent(inout) :: hess(:,:)

    integer :: iat,jat,izp,jzp
    real(wp) :: r1,r2,rij(3),ehat(3),g2,gam,kr,krr,ev,erfv,blk(3,3)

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
        krr = -(2.0_wp*gam/sqrtpi)*ev*(2.0_wp*gam*gam+2.0_wp/r2)+2.0_wp*erfv/(r1*r2)
        call pair_hess_block(kr,krr,r1,ehat,blk)
        blk = cfac*(x(iat)*y(jat)+x(jat)*y(iat))*blk
        call scatter_pair_hessian(hess,iat,jat,blk)
      end do
    end do
  end subroutine coulomb_pair_hessian

  pure real(wp) function cnval(x,cm) result(y)
    !***********************************************************************
    !* Log-cut CN g(x); cm<0 deactivates the cut (g = identity). gpcut and
    !* gppcut are g' and g''.
    !***********************************************************************
    real(wp),intent(in) :: x,cm
    if (cm < 0.0_wp) then
      y = x
    else
      y = log(1.0_wp+exp(cm))-log(1.0_wp+exp(cm-x))
    end if
  end function cnval

  pure real(wp) function gpcut(x,cm) result(y)
    real(wp),intent(in) :: x,cm
    if (cm < 0.0_wp) then
      y = 1.0_wp
    else
      y = exp(cm)/(exp(cm)+exp(x))
    end if
  end function gpcut

  pure real(wp) function gppcut(x,cm) result(y)
    real(wp),intent(in) :: x,cm
    if (cm < 0.0_wp) then
      y = 0.0_wp
    else
      y = -exp(cm)*exp(x)/(exp(cm)+exp(x))**2
    end if
  end function gppcut

  pure real(wp) function tpcn(c) result(y)
    real(wp),intent(in) :: c
    y = (0.5_wp*c+reg)*(c+reg)**(-1.5_wp)
  end function tpcn

  pure real(wp) function tppcn(c) result(y)
    real(wp),intent(in) :: c
    y = -(0.25_wp*c+reg)*(c+reg)**(-2.5_wp)
  end function tppcn

end module tblitex_hessian_eeq
