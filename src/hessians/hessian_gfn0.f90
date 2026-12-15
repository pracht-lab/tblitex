! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Analytic nuclear Hessian for non-self-consistent GFN0-xTB, restricted and
!> gapped only. GFN0 keeps TWO independent EEQ charge sets, q_EEQ (IES, H0
!> self-energy) and q_D4 (dispersion), which must not be mixed.
module tblitex_hessian_gfn0
  !$ use omp_lib,only:omp_set_max_active_levels
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use tblite_context,only:context_type
  use tblite_container,only:container_cache
  use tblite_basis_type,only:get_cutoff
  use tblite_cutoff,only:get_lattice_points
  use tblite_adjlist,only:adjacency_list,new_adjacency_list
  use tblite_integral_type,only:integral_type,new_integral
  use tblite_scf,only:potential_type,new_potential
  use tblite_scf_potential,only:add_pot_to_h1
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_h0,only:get_selfenergy,get_hamiltonian
  use tblitex_gfn0_h0,only:get_hamiltonian_gradient_gfn0
  use tblitex_gfn0_calculator,only:gfn0_calculator
  use tblitex_gfn0_d4,only:get_dispersion_gradient_dEdq
  use tblite_disp,only:d4_dispersion
  use multicharge,only:get_charges
  use multicharge_model,only:eeq_model,new_eeq_model
  use tblite_blas,only:gemv
  use tblitex_hessian_response,only:density_response_r,wdensity_response_r
  use tblitex_hessian_timing,only:htimer_init,htimer_now,htimer_acc, &
     & htimer_report,htimer_count_apply,ht_rebuild,ht_solve,ht_contract,ht_piece2, &
     & ht_setup,ht_closed,ht_cl_band,ht_cl_disp,ht_cl_rep,ht_cl_srb,ht_cl_ies
  use tblitex_hessian_config,only:hess_omp_columns,hessian_closed_detail
  use tblite_repulsion_effective,only:tb_repulsion
  use tblitex_hessian_repulsion,only:repulsion_hessian
  use tblitex_hessian_srb,only:srb_hessian
  use tblitex_hessian_dispersion,only:d4_dispersion_hessian
  use tblitex_hessian_h0,only:gfn0_band_hessian,gfn0_halfscaled_overlap, &
     & gfn0_h0_deriv_atom
  use tblitex_hessian_eeq,only:eeq2019_ies_energy_hessian
  use tblitex_gfn0_eeq,only:solvated_eeq
  implicit none
  private

  public :: gfn0_hessian
  public :: gfn0_h0_overlap

contains

  subroutine gfn0_hessian(ctx,mol,calc,wfn,hess,error,closed_form,detail)
    !***********************************************************************
    !* GFN0 nuclear Hessian hess(3*nat,3*nat), DOF order (c,A)->3*(A-1)+c, from a
    !* converged GFN0 wfn. Per DOF: band density response, contract into a gradient
    !* column, add the explicit frozen-density column, then symmetrize.
    !***********************************************************************
    type(context_type),intent(inout) :: ctx
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(out) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    !> strict-analytic Hessian for every GFN0 term (default .true.), .false. = Route-B
    logical,intent(in),optional :: closed_form
    !> TEST/DIAGNOSTIC ONLY: per-term selection, used verbatim when present
    type(hessian_closed_detail),intent(in),optional :: detail

    integer :: nat,nao,nsh,ndof,ib
    real(wp) :: cutoff
    logical :: use_omp,lclosed_rep,lclosed_srb,lclosed_disp,lclosed_band,lclosed_resp
    logical :: lclosed_ies
    type(eeq_model),allocatable :: mc_eeq
    real(wp),allocatable :: lattr(:,:),selfenergy(:),dsedcn(:),dsedq(:),aniso(:,:)
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:),bmat(:,:)
    real(wp),allocatable :: qat(:),dqdr(:,:,:),dqdL(:,:,:),W0(:,:),hcol(:)
    type(integral_type) :: ints0
    type(adjacency_list) :: list
    type(potential_type) :: potzero
    type(error_type),allocatable :: err_t
    type(hessian_closed_detail) :: cl
    logical :: lcf
    real(wp) :: ts,tsub

    call htimer_init()
    nat = mol%nat; nao = calc%bas%nao; nsh = calc%bas%nsh; ndof = 3*nat
    if (present(detail)) then
      cl = detail
    else
      lcf = .true.
      if (present(closed_form)) lcf = closed_form
      if (lcf) then
        cl%repulsion = .true.; cl%srb = .true.; cl%dispersion = .true.
        cl%band = .true.; cl%response = .true.; cl%ies = .true.
      end if
    end if
    lclosed_rep = cl%repulsion
    lclosed_srb = cl%srb
    lclosed_disp = cl%dispersion
    lclosed_band = cl%band
    lclosed_resp = cl%response
    lclosed_ies = cl%ies

    ts = htimer_now()
    cutoff = get_cutoff(calc%bas)
    call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)
    call new_adjacency_list(list,mol,lattr,cutoff)
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)

    !>-- R0 intermediates shared by every column: q_EEQ/dqdr, self-energies, H0
    allocate (qat(nat),dqdr(3,nat,nat),dqdL(3,3,nat))
    call gfn0_eeq_charges(mol,calc,cn,dcndr,dcndL,qat,dqdr,dqdL,error)
    if (allocated(error)) return

    allocate (selfenergy(nsh),dsedcn(nsh),dsedq(nsh))
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)

    allocate (aniso(3,nat),source=0.0_wp)
    call new_integral(ints0,nao)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy, &
       & ints0%overlap,ints0%dipole,ints0%quadrupole,ints0%hamiltonian)

    !>-- base half-scaled overlap B, the SE-chain coefficient of the closed dH0
    allocate (bmat(nao,nao),source=0.0_wp)
    if (lclosed_resp) then
      call gfn0_halfscaled_overlap(mol,calc%bas,calc%h0,ints0%overlap,cutoff,bmat)
    end if

    !>-- zero potential (GFN0 has no self-consistent AO Fock)
    call new_potential(potzero,mol,calc%bas,1)
    call potzero%reset

    allocate (W0(nao,nao))
    call build_wdensity(wfn,W0)
    call htimer_acc(ht_setup,ts)

    hess(:,:) = 0.0_wp

    !>-- column threading (TBLITEX_HESS_THREADING): OMP columns + serial BLAS, or "mkl"
    use_omp = hess_omp_columns()
    !$ if (use_omp) call omp_set_max_active_levels(1)
    !$omp parallel if(use_omp) default(none) &
    !$omp   shared(mol,calc,wfn,lattr,cutoff,selfenergy,dsedcn,dsedq,aniso) &
    !$omp   shared(potzero,dcndr,dqdr,W0,list,ndof,hess,error,lclosed_rep,lclosed_srb) &
    !$omp   shared(lclosed_disp,lclosed_band,lclosed_resp,lclosed_ies,bmat) &
    !$omp   private(ib,hcol,err_t)
    allocate (hcol(ndof))
    !$omp do schedule(dynamic)
    do ib = 1,ndof
      call gfn0_hessian_column(ib,mol,calc,wfn,lattr,cutoff,selfenergy,dsedcn, &
         & dsedq,aniso,potzero,dcndr,dqdr,W0,list,hcol,err_t,skip_rep=lclosed_rep, &
         & skip_srb=lclosed_srb,skip_disp=lclosed_disp,skip_band=lclosed_band, &
         & bmat=bmat,closed_response=lclosed_resp,skip_ies=lclosed_ies)
      if (allocated(err_t)) then
        !$omp critical
        if (.not.allocated(error)) error = err_t
        !$omp end critical
      else
        hess(:,ib) = hcol
      end if
    end do
    !$omp end do
    !$omp end parallel
    if (allocated(error)) return

    hess = 0.5_wp*(hess+transpose(hess))

    !>-- repulsion piece 2; the EN-dependent alpha is baked into calc%repulsion%alpha
    ts = htimer_now()
    if (lclosed_rep .and. allocated(calc%repulsion)) then
      tsub = htimer_now()
      call repulsion_hessian(calc%repulsion,mol,hess)
      call htimer_acc(ht_cl_rep,tsub)
    end if

    if (lclosed_srb .and. allocated(calc%srb)) then
      tsub = htimer_now()
      call srb_hessian(calc%srb,mol,calc%ncoord,hess,error)
      call htimer_acc(ht_cl_srb,tsub)
      if (allocated(error)) return
    end if

    if (lclosed_disp .and. allocated(calc%dispersion)) then
      tsub = htimer_now()
      select type (disp => calc%dispersion)
      type is (d4_dispersion)
        call d4_dispersion_hessian(disp,mol,hess,error)
        if (allocated(error)) return
      end select
      call htimer_acc(ht_cl_disp,tsub)
    end if

    !>-- EHT band term Tr[P d2H0]-Tr[W d2S]; the EEQ IES energy is separate, below
    if (lclosed_band) then
      tsub = htimer_now()
      allocate (mc_eeq)
      !>-- cn_exp=7.5 (kcn of calc%ncoord): model CN reproduces the GFN0 IES charges
      call new_eeq_model(mc_eeq,mol,error, &
         & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn, &
         & cn_exp=7.5_wp)
      if (allocated(error)) return
      call gfn0_band_hessian(mol,calc%bas,calc%h0,calc%ncoord,mc_eeq, &
         & selfenergy,dsedcn,dsedq,wfn%density(:,:,1),W0,dcndr,dqdr,lattr,cutoff, &
         & hess,error,solv=calc%solvation)
      if (allocated(error)) return
      call htimer_acc(ht_cl_band,tsub)
    end if

    !>-- EEQ IES energy Hessian, whose gradient the frozen difference dropped above
    if (lclosed_ies) then
      tsub = htimer_now()
      if (.not.allocated(mc_eeq)) then
        allocate (mc_eeq)
        call new_eeq_model(mc_eeq,mol,error, &
           & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn, &
           & cn_exp=7.5_wp)
        if (allocated(error)) return
      end if
      call eeq2019_ies_energy_hessian(mc_eeq,mol,mol%charge,hess,error, &
         & solv=calc%solvation)
      if (allocated(error)) return
      call htimer_acc(ht_cl_ies,tsub)
    end if
    call htimer_acc(ht_closed,ts)

    call htimer_report("gfn0",ndof)

  end subroutine gfn0_hessian

  subroutine gfn0_hessian_column(ib,mol,calc,wfn,lattr,cutoff,selfenergy,dsedcn, &
     & dsedq,aniso,potzero,dcndr,dqdr,W0,list,hcol,error,skip_rep,skip_srb,skip_disp, &
     & skip_band,bmat,closed_response,skip_ies)
    !***********************************************************************
    !* One GFN0 Hessian column ib = 3*(iat-1)+ic: piece 1 (dH0/dS0 -> dP/dW ->
    !* contraction) + piece 2 (explicit frozen-density column), summed into hcol.
    !* Scratch and caches are local per call, so columns run concurrently.
    !***********************************************************************
    integer,intent(in) :: ib
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(in) :: lattr(:,:),cutoff
    real(wp),intent(in) :: selfenergy(:),dsedcn(:),dsedq(:),aniso(:,:)
    type(potential_type),intent(in) :: potzero
    real(wp),intent(in) :: dcndr(:,:,:),dqdr(:,:,:),W0(:,:)
    type(adjacency_list),intent(in) :: list
    real(wp),intent(out) :: hcol(:)
    type(error_type),allocatable,intent(out) :: error
    logical,intent(in),optional :: skip_rep
    logical,intent(in),optional :: skip_srb
    logical,intent(in),optional :: skip_disp
    logical,intent(in),optional :: skip_band
    !> base half-scaled overlap B (SE-chain coefficient), required if closed_response
    real(wp),intent(in),optional :: bmat(:,:)
    logical,intent(in),optional :: closed_response
    !> omit the EEQ IES gradient from piece 2, closed elsewhere
    logical,intent(in),optional :: skip_ies

    integer :: iat,ic,nat,nao,jat,jc
    logical :: lskip,lskipsrb,lskipd,lskipband,lclosed_resp,lskipies
    real(wp) :: t0
    real(wp),allocatable :: h0p(:,:),s0p(:,:),h0m(:,:),s0m(:,:),dH0(:,:),dS0(:,:)
    real(wp),allocatable :: dH0a(:,:,:),dSa(:,:,:)
    real(wp),allocatable :: dPm(:,:,:),dWm(:,:,:),dgr(:,:),gp(:,:),gm(:,:),ecol(:,:)
    type(structure_type) :: mtmp
    real(wp),parameter :: he = 1.0e-3_wp

    iat = (ib-1)/3+1; ic = mod(ib-1,3)+1
    nat = mol%nat; nao = calc%bas%nao
    lskip = .false.
    if (present(skip_rep)) lskip = skip_rep
    lskipsrb = .false.
    if (present(skip_srb)) lskipsrb = skip_srb
    lskipd = .false.
    if (present(skip_disp)) lskipd = skip_disp
    lskipband = .false.
    if (present(skip_band)) lskipband = skip_band
    lclosed_resp = .false.
    if (present(closed_response)) lclosed_resp = closed_response
    lskipies = .false.
    if (present(skip_ies)) lskipies = skip_ies
    allocate (dH0(nao,nao),dS0(nao,nao),dPm(nao,nao,1),dWm(nao,nao,1))
    allocate (dgr(3,nat),gp(3,nat),gm(3,nat),ecol(3,nat))

    !>-- piece 1: dH0^(b)/dS^(b) in closed form (SE chain B(dSE+dSE) plus the
    !>   geometric d(shpoly S) on iatB) or by differencing the deterministic H0/S
    t0 = htimer_now()
    if (lclosed_resp) then
      allocate (dH0a(nao,nao,3),dSa(nao,nao,3))
      call gfn0_h0_deriv_atom(mol,calc%bas,calc%h0,bmat,selfenergy,dsedcn, &
         & dsedq,dcndr,dqdr,lattr,cutoff,iat,dH0a,dSa)
      dH0 = dH0a(:,:,ic)
      dS0 = dSa(:,:,ic)
    else
      allocate (h0p(nao,nao),s0p(nao,nao),h0m(nao,nao),s0m(nao,nao))
      mtmp = mol; mtmp%xyz(ic,iat) = mol%xyz(ic,iat)+he
      call gfn0_h0_overlap(mtmp,calc,lattr,cutoff,h0p,s0p,error)
      if (allocated(error)) return
      mtmp = mol; mtmp%xyz(ic,iat) = mol%xyz(ic,iat)-he
      call gfn0_h0_overlap(mtmp,calc,lattr,cutoff,h0m,s0m,error)
      if (allocated(error)) return
      dH0 = (h0p-h0m)/(2.0_wp*he)
      dS0 = (s0p-s0m)/(2.0_wp*he)
    end if
    call htimer_acc(ht_rebuild,t0)

    t0 = htimer_now()
    call htimer_count_apply()
    call density_response_r(wfn%coeff(:,:,1),wfn%emo(:,1),wfn%focc(:,1), &
       & dH0,dS0,dPm(:,:,1),kt=wfn%kt,foccb=wfn%focc(:,2))
    call wdensity_response_r(wfn%coeff(:,:,1),wfn%emo(:,1),wfn%focc(:,1), &
       & dH0,dS0,dWm(:,:,1),kt=wfn%kt,foccb=wfn%focc(:,2))
    call htimer_acc(ht_solve,t0)

    t0 = htimer_now()
    call gfn0_response_column(mol,calc,lattr,list,selfenergy,dsedcn,dsedq, &
       & aniso,potzero,dcndr,dqdr,dPm,dWm,dgr)
    call htimer_acc(ht_contract,t0)

    !>-- piece 2: explicit frozen-density second-derivative column, skipped when
    !>   every term is closed and gfn0_frozen_gradient would accumulate nothing
    t0 = htimer_now()
    if (lskip .and. lskipsrb .and. lskipd .and. lskipband .and. lskipies) then
      ecol(:,:) = 0.0_wp
    else
      mtmp = mol; mtmp%xyz(ic,iat) = mol%xyz(ic,iat)+he
      call gfn0_frozen_gradient(mtmp,calc,wfn,W0,lattr,cutoff,gp,error, &
         & skip_repulsion=lskip,skip_srb=lskipsrb,skip_dispersion=lskipd, &
         & skip_band=lskipband,skip_ies=lskipies)
      if (allocated(error)) return
      mtmp = mol; mtmp%xyz(ic,iat) = mol%xyz(ic,iat)-he
      call gfn0_frozen_gradient(mtmp,calc,wfn,W0,lattr,cutoff,gm,error, &
         & skip_repulsion=lskip,skip_srb=lskipsrb,skip_dispersion=lskipd, &
         & skip_band=lskipband,skip_ies=lskipies)
      if (allocated(error)) return
      ecol(:,:) = (gp-gm)/(2.0_wp*he)
    end if
    call htimer_acc(ht_piece2,t0)

    hcol(:) = 0.0_wp
    do jat = 1,nat
      do jc = 1,3
        hcol(3*(jat-1)+jc) = dgr(jc,jat)+ecol(jc,jat)
      end do
    end do
  end subroutine gfn0_hessian_column

  subroutine gfn0_response_column(mol,calc,lattr,list,selfenergy,dsedcn, &
     & dsedq,aniso,potzero,dcndr,dqdr,dPm,dWm,dgr)
    !***********************************************************************
    !* Contract the band density response (dP, dW) into a gradient column
    !*   dgr = gA + dEdcn(dP).dcndr + dEdq(dP).dqdr,   gA = band gradient of dP
    !* against BASE integrals. The (dg/dP).dP half; gfn0_frozen_gradient the other.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(in) :: lattr(:,:)
    type(adjacency_list),intent(in) :: list
    real(wp),intent(in) :: selfenergy(:),dsedcn(:),dsedq(:),aniso(:,:)
    type(potential_type),intent(in) :: potzero
    real(wp),intent(in) :: dcndr(:,:,:),dqdr(:,:,:)
    real(wp),intent(in) :: dPm(:,:,:),dWm(:,:,:)
    real(wp),intent(out) :: dgr(:,:)

    integer :: nat
    real(wp),allocatable :: dEdcn(:),dEdq(:),sig(:,:)

    nat = mol%nat
    allocate (dEdcn(nat),dEdq(nat),sig(3,3),source=0.0_wp)
    dgr(:,:) = 0.0_wp

    call get_hamiltonian_gradient_gfn0(mol,lattr,list,calc%bas,calc%h0, &
       & selfenergy,dsedcn,dsedq,potzero,dPm,dWm,dEdcn,dEdq,dgr,sig)
    call gemv(dcndr,dEdcn,dgr,beta=1.0_wp)
    call gemv(dqdr,dEdq,dgr,beta=1.0_wp)

  end subroutine gfn0_response_column

  subroutine gfn0_frozen_gradient(mol,calc,wfn,W0,lattr,cutoff,grad,error, &
     & skip_repulsion,skip_srb,skip_dispersion,skip_band,skip_ies)
    !***********************************************************************
    !* Full GFN0 gradient at `mol` with P/W FROZEN at wfn%density/W0, but every
    !* geometry-dependent quantity recomputed (CN, both EEQ charge sets, integrals,
    !* self-energies, classical terms). SCF-free, so differencing it gives piece 2.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(in) :: W0(:,:)
    real(wp),intent(in) :: lattr(:,:),cutoff
    real(wp),intent(out) :: grad(:,:)
    type(error_type),allocatable,intent(out) :: error
    logical,intent(in),optional :: skip_repulsion
    logical,intent(in),optional :: skip_srb
    logical,intent(in),optional :: skip_dispersion
    logical,intent(in),optional :: skip_band
    !> EEQ is still solved (qat/dqdr feed the band term), its gradient left out
    logical,intent(in),optional :: skip_ies

    integer :: nat,nao,nsh,iat
    logical :: lskiprep,lskipsrb,lskipdisp,lskipband,lskipies
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: qat(:),dqdr(:,:,:),dqdL(:,:,:)
    real(wp),allocatable :: qat_d4(:),dqdr_d4(:,:,:),dqdL_d4(:,:,:),dEdq_d4(:)
    real(wp),allocatable :: selfenergy(:),dsedcn(:),dsedq(:),aniso(:,:)
    real(wp),allocatable :: dEdcn(:),dEdq(:),sig(:,:),ener(:),W0m(:,:,:)
    type(eeq_model),allocatable :: mc_eeq
    type(integral_type) :: ints
    type(adjacency_list) :: list
    type(container_cache) :: rcache,dcache
    type(potential_type) :: potzero
    type(wavefunction_type) :: wloc

    nat = mol%nat; nao = calc%bas%nao; nsh = calc%bas%nsh
    allocate (sig(3,3),ener(nat),source=0.0_wp)
    allocate (dEdcn(nat),dEdq(nat),source=0.0_wp)
    allocate (W0m(nao,nao,1))
    W0m(:,:,1) = W0
    grad(:,:) = 0.0_wp

    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call calc%ncoord%get_cn(mol,cn,dcndr,dcndL)

    !>-- IES: the EEQ solve folds its variational gradient into grad unless skip_ies
    allocate (qat(nat),dqdr(3,nat,nat),dqdL(3,3,nat),source=0.0_wp)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    lskipies = .false.
    if (present(skip_ies)) lskipies = skip_ies
    block
      real(wp),allocatable :: qloc(:),eies(:)
      real(wp) :: e0
      allocate (qloc(nat),eies(nat),source=0.0_wp)
      if (allocated(calc%solvation)) then
        if (lskipies) then
          call solvated_eeq(mc_eeq,mol,cn,dcndr,qat,e0,error,solv=calc%solvation, &
             & dqdr=dqdr,dqdL=dqdL)
        else
          call solvated_eeq(mc_eeq,mol,cn,dcndr,qat,e0,error,solv=calc%solvation, &
             & gradient=grad,sigma=sig,dqdr=dqdr,dqdL=dqdL)
        end if
      else if (lskipies) then
        call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL, &
           & qvec=qat,dqdr=dqdr,dqdL=dqdL)
      else
        call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL, &
           & energy=eies,gradient=grad,sigma=sig,qvec=qat,dqdr=dqdr,dqdL=dqdL)
      end if
    end block
    if (allocated(error)) return

    lskiprep = .false.
    if (present(skip_repulsion)) lskiprep = skip_repulsion
    if (allocated(calc%repulsion) .and. .not.lskiprep) then
      block
        type(container_cache) :: hc
        call calc%repulsion%update(mol,hc)
        ener = 0.0_wp
        call calc%repulsion%get_engrad(mol,hc,ener,grad,sig)
      end block
    end if

    !>-- D4 dispersion on the independent q_D4 charge set
    lskipdisp = .false.
    if (present(skip_dispersion)) lskipdisp = skip_dispersion
    if (allocated(calc%dispersion) .and. .not.lskipdisp) then
      call calc%dispersion%update(mol,dcache)
      allocate (qat_d4(nat),dqdr_d4(3,nat,nat),dqdL_d4(3,3,nat),source=0.0_wp)
      allocate (dEdq_d4(nat),source=0.0_wp)
      wloc = wfn
      select type (disp => calc%dispersion)
      class is (d4_dispersion)
        call get_charges(disp%model%mchrg,mol,error,qat_d4,dqdr_d4,dqdL_d4)
        if (allocated(error)) return
        wloc%qat(:,1) = qat_d4
        call get_dispersion_gradient_dEdq(disp,mol,dcache,wloc,grad,sig,dEdq_d4)
        call gemv(dqdr_d4,dEdq_d4,grad,beta=1.0_wp)
      class default
        wloc%qat(:,1) = qat
        call calc%dispersion%get_gradient(mol,dcache,wloc,grad,sig)
      end select
    end if

    lskipsrb = .false.
    if (present(skip_srb)) lskipsrb = skip_srb
    if (allocated(calc%srb) .and. .not.lskipsrb) then
      block
        real(wp),allocatable :: esrb(:)
        allocate (esrb(nat),source=0.0_wp)
        call calc%srb%get_engrad(mol,cn,dcndr,dcndL,esrb,grad,sig)
      end block
    end if

    !>-- band (EHT): self-energies (CN + q_EEQ), integrals, frozen-density gradient
    lskipband = .false.
    if (present(skip_band)) lskipband = skip_band
    if (.not.lskipband) then
      allocate (selfenergy(nsh),dsedcn(nsh),dsedq(nsh))
      call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
         & cn=cn,qat=qat,selfenergy=selfenergy,dsedcn=dsedcn,dsedq=dsedq)
      allocate (aniso(3,nat),source=0.0_wp)
      call new_integral(ints,nao)
      call new_adjacency_list(list,mol,lattr,cutoff)
      call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy, &
         & ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

      call new_potential(potzero,mol,calc%bas,1)
      call potzero%reset
      call get_hamiltonian_gradient_gfn0(mol,lattr,list,calc%bas,calc%h0, &
         & selfenergy,dsedcn,dsedq,potzero,wfn%density,W0m,dEdcn,dEdq,grad,sig)
      call gemv(dcndr,dEdcn,grad,beta=1.0_wp)
      call gemv(dqdr,dEdq,grad,beta=1.0_wp)
    end if

  end subroutine gfn0_frozen_gradient

  subroutine gfn0_h0_overlap(mol,calc,lattr,cutoff,h0mat,smat,error)
    !***********************************************************************
    !* GFN0 core Hamiltonian and overlap at `mol`: CN -> EEQ charges ->
    !* self-energies(CN, q_EEQ) -> get_hamiltonian. Deterministic in R (no SCF),
    !* so differencing h0mat/smat gives the exact dH0^(b)/dS^(b), feedback included.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(in) :: lattr(:,:),cutoff
    real(wp),intent(out) :: h0mat(:,:),smat(:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: nat,nao,nsh
    real(wp) :: e0
    real(wp),allocatable :: cn(:),qat(:),qloc(:),selfenergy(:),aniso(:,:)
    real(wp),allocatable :: dcndr(:,:,:)
    type(eeq_model),allocatable :: mc_eeq
    type(integral_type) :: ints
    type(adjacency_list) :: list

    nat = mol%nat; nao = calc%bas%nao; nsh = calc%bas%nsh

    allocate (cn(nat),dcndr(3,nat,nat),source=0.0_wp)
    call calc%ncoord%get_cn(mol,cn)

    allocate (qat(nat),qloc(nat),source=0.0_wp)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    if (allocated(calc%solvation)) then
      call solvated_eeq(mc_eeq,mol,cn,dcndr,qat,e0,error,solv=calc%solvation)
    else
      call mc_eeq%solve(mol,error,cn,qloc,qvec=qat)
    end if
    if (allocated(error)) return

    allocate (selfenergy(nsh),source=0.0_wp)
    call get_selfenergy(calc%h0,mol%id,calc%bas%ish_at,calc%bas%nsh_id, &
       & cn=cn,qat=qat,selfenergy=selfenergy)

    allocate (aniso(3,nat),source=0.0_wp)
    call new_integral(ints,nao)
    call new_adjacency_list(list,mol,lattr,cutoff)
    call get_hamiltonian(mol,lattr,list,calc%bas,calc%h0,selfenergy, &
       & ints%overlap,ints%dipole,ints%quadrupole,ints%hamiltonian)

    h0mat(:,:) = ints%hamiltonian(:,:)
    smat(:,:) = ints%overlap(:,:)

  end subroutine gfn0_h0_overlap

  subroutine gfn0_eeq_charges(mol,calc,cn,dcndr,dcndL,qat,dqdr,dqdL,error)
    !***********************************************************************
    !* GFN0 EEQ charges q_EEQ and dqdr (solvated if calc carries solvation), the
    !* solve gfn0_singlepoint performs.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(gfn0_calculator),intent(in) :: calc
    real(wp),intent(in) :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),intent(out) :: qat(:),dqdr(:,:,:),dqdL(:,:,:)
    type(error_type),allocatable,intent(out) :: error

    real(wp) :: e0
    real(wp),allocatable :: qloc(:)
    type(eeq_model),allocatable :: mc_eeq

    allocate (qloc(mol%nat),source=0.0_wp)
    allocate (mc_eeq)
    call new_eeq_model(mc_eeq,mol,error, &
       & chi=calc%eeq_chi,rad=calc%eeq_rad,eta=calc%eeq_gam,kcnchi=calc%eeq_kcn)
    if (allocated(error)) return
    if (allocated(calc%solvation)) then
      call solvated_eeq(mc_eeq,mol,cn,dcndr,qat,e0,error,solv=calc%solvation, &
         & dqdr=dqdr,dqdL=dqdL)
    else
      call mc_eeq%solve(mol,error,cn,qloc,dcndr,dcndL,qvec=qat,dqdr=dqdr,dqdL=dqdL)
    end if

  end subroutine gfn0_eeq_charges

  subroutine build_wdensity(wfn,W)
    !***********************************************************************
    !* W = sum_i (f_i,a+f_i,b) e_i C_i C_i^T, the gfn0 gradient's convention.
    !***********************************************************************
    type(wavefunction_type),intent(in) :: wfn
    real(wp),intent(out) :: W(:,:)
    integer :: nao,i,mu,nu
    real(wp) :: fe

    nao = size(W,1)
    W(:,:) = 0.0_wp
    do i = 1,nao
      fe = (wfn%focc(i,1)+wfn%focc(i,2))*wfn%emo(i,1)
      if (abs(fe) < 1.0e-14_wp) cycle
      do nu = 1,nao
        do mu = 1,nao
          W(mu,nu) = W(mu,nu)+fe*wfn%coeff(mu,i,1)*wfn%coeff(nu,i,1)
        end do
      end do
    end do
  end subroutine build_wdensity

end module tblitex_hessian_gfn0
