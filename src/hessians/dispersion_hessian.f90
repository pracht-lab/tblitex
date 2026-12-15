! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Closed-form nuclear Hessian of the D4 two-body dispersion term, accumulated
!> into hess(3*nat,3*nat).
module tblitex_hessian_dispersion
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use multicharge,only:get_charges
  use tblite_disp,only:d4_dispersion
  use dftd4_model,only:d4_model
  use tblite_cutoff,only:get_lattice_points
  use tblite_blas,only:gemm
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  use tblitex_hessian_cn,only:cn_weighted_hessian
  use tblitex_hessian_eeq,only:eeq2019_weighted_charge_hessian
  implicit none
  private

  public :: d4_dispersion_hessian

  real(wp),parameter :: tiny = 1.0e-300_wp

contains

  pure subroutine smooth_cut(r,cutoff,width,sw,swp,swpp)
    !***********************************************************************
    !* Quintic cutoff switch and its first two radial derivatives; sw=1 inside
    !* cutoff-width (the library provides only sw and sw').
    !***********************************************************************
    real(wp),intent(in) :: r,cutoff,width
    real(wp),intent(out) :: sw,swp,swpp
    real(wp) :: x,inner

    sw = 1.0_wp; swp = 0.0_wp; swpp = 0.0_wp
    if (width <= 0.0_wp .or. width >= cutoff) return
    inner = cutoff-width
    if (r <= inner) return
    if (r >= cutoff) then
      sw = 0.0_wp; return
    end if
    x = (cutoff-r)/width
    sw = x**3*(10.0_wp+x*(-15.0_wp+6.0_wp*x))
    swp = -30.0_wp*x**2*(1.0_wp-x)**2/width
    swpp = 60.0_wp*x*(1.0_wp-x)*(1.0_wp-2.0_wp*x)/width**2
  end subroutine smooth_cut
  subroutine d4_dispersion_hessian(disp,mol,hess,error,qfrozen)
    !***********************************************************************
    !* Closed-form D4 TWO-BODY dispersion Hessian (no s9 ATM), accumulated into
    !* hess; fields are CN and the charges q. With qfrozen (GFN2) q is fixed,
    !* dq/dR = 0 and the EEQ2019 charge Hessian is skipped (the CP-SCC supplies
    !* the charge response); without it (GFN0) the q chain is full.
    !***********************************************************************
    type(d4_dispersion),intent(in) :: disp
    type(structure_type),intent(in) :: mol
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    real(wp),intent(in),optional :: qfrozen(:)

    integer :: nat,ndof,iat,jat,izp,jzp,itr,mref,a,m2
    logical :: lfrozen
    real(wp) :: r1,r2,rij(3),ehat(3),cutoff,cutoff2,width
    real(wp) :: s6,s8,a1,a2,rr,r0ij,f6,f8,t6d,t8d,phi,phip,phipp
    real(wp) :: sw,swp,swpp,cap,capp,cappp,c6
    real(wp) :: da,db,dqa,dqb
    real(wp) :: haa,hbb,hab,hqaa,hqbb,hqab,haqa,hbqb,haqb,hbqa
    real(wp) :: blk(3,3)
    real(wp),allocatable :: q(:),dqdr(:,:,:),dqdL(:,:,:)
    real(wp),allocatable :: cn(:),dcndr(:,:,:),dcndL(:,:,:)
    real(wp),allocatable :: gwvec(:,:,:),gwdcn(:,:,:),gwdq(:,:,:)
    real(wp),allocatable :: gwd2cn(:,:),gwd2q(:,:),gwd2cnq(:,:)
    real(wp),allocatable :: dedcn(:),dedq(:),lattr(:,:)
    real(wp),allocatable :: fcn(:,:),fq(:,:),ftmp(:,:)
    real(wp),allocatable :: kcc(:,:),kqq(:,:),kcq(:,:),scn(:,:),sq(:,:)
    real(wp) :: ehi(3)

    nat = mol%nat
    ndof = 3*nat
    s6 = disp%param%s6; s8 = disp%param%s8
    a1 = disp%param%a1; a2 = disp%param%a2
    cutoff = disp%cutoff%disp2; width = disp%cutoff%width2
    cutoff2 = cutoff*cutoff

    lfrozen = present(qfrozen)
    allocate (q(nat),dqdr(3,nat,nat),dqdL(3,3,nat))
    if (lfrozen) then
      q(:) = qfrozen
      dqdr(:,:,:) = 0.0_wp
      dqdL(:,:,:) = 0.0_wp
    else
      call get_charges(disp%model%mchrg,mol,error,q,dqdr,dqdL)
      if (allocated(error)) return
    end if
    allocate (cn(nat),dcndr(3,nat,nat),dcndL(3,3,nat))
    call disp%ncoord%get_cn(mol,cn,dcndr,dcndL)

    select type (m => disp%model)
    type is (d4_model)
      mref = maxval(m%ref(mol%id))
      allocate (gwvec(mref,nat,m%ncoup),gwdcn(mref,nat,m%ncoup), &
         & gwdq(mref,nat,m%ncoup),source=0.0_wp)
      allocate (gwd2cn(mref,nat),gwd2q(mref,nat),gwd2cnq(mref,nat),source=0.0_wp)
      call m%weight_references(mol,cn,q,gwvec,gwdcn,gwdq)
      call weight_second_derivs(m,mol,cn,q,gwvec,gwdcn,gwdq,gwd2cn,gwd2q,gwd2cnq)

      allocate (dedcn(nat),dedq(nat),source=0.0_wp)
      allocate (fcn(ndof,nat),fq(ndof,nat))
      do m2 = 1,nat
        do a = 1,nat
          fcn(3*(a-1)+1:3*a,m2) = dcndr(:,a,m2)
          fq(3*(a-1)+1:3*a,m2) = dqdr(:,a,m2)
        end do
      end do
      allocate (kcc(nat,nat),kqq(nat,nat),kcq(nat,nat),source=0.0_wp)
      allocate (scn(ndof,nat),sq(ndof,nat),source=0.0_wp)
      call get_lattice_points(mol%periodic,mol%lattice,cutoff,lattr)

      do iat = 1,nat
        izp = mol%id(iat)
        do jat = 1,iat-1
          jzp = mol%id(jat)
          call c6_field_derivs(m,izp,jzp,iat,jat,gwvec,gwdcn,gwdq,gwd2cn,gwd2q, &
             & gwd2cnq,c6,da,db,dqa,dqb,haa,hbb,hab,hqaa,hqbb,hqab,haqa,hbqb,haqb,hbqa)
          rr = 3.0_wp*m%r4r2(izp)*m%r4r2(jzp)
          r0ij = a1*sqrt(rr)+a2
          f6 = r0ij**6; f8 = r0ij**8
          do itr = 1,size(lattr,2)
            rij = mol%xyz(:,iat)-mol%xyz(:,jat)-lattr(:,itr)
            r2 = sum(rij**2)
            if (r2 > cutoff2 .or. r2 < 1.0e-12_wp) cycle
            r1 = sqrt(r2)
            t6d = r1**6+f6; t8d = r1**8+f8
            phi = s6/t6d+s8*rr/t8d
            phip = -6.0_wp*s6*r1**5/t6d**2-8.0_wp*s8*rr*r1**7/t8d**2
            phipp = s6*(-30.0_wp*r1**4/t6d**2+72.0_wp*r1**10/t6d**3) &
               & +s8*rr*(-56.0_wp*r1**6/t8d**2+128.0_wp*r1**14/t8d**3)
            call smooth_cut(r1,cutoff,width,sw,swp,swpp)
            cap = sw*phi
            capp = swp*phi+sw*phip
            cappp = swpp*phi+2.0_wp*swp*phip+sw*phipp
            ehat = rij/r1
            !>-- block 1: radial at frozen C6
            call pair_hess_block(capp,cappp,r1,ehat,blk)
            blk = -c6*blk
            call scatter_pair_hessian(hess,iat,jat,blk)
            dedcn(iat) = dedcn(iat)-cap*da
            dedcn(jat) = dedcn(jat)-cap*db
            dedq(iat) = dedq(iat)-cap*dqa
            dedq(jat) = dedq(jat)-cap*dqb
            !>-- block 3: mixed R-field, only the sparse r' side stored
            ehi = -capp*ehat
            call add_pair_column(scn,iat,jat,ehi,da,iat)
            call add_pair_column(scn,iat,jat,ehi,db,jat)
            if (.not.lfrozen) then
              call add_pair_column(sq,iat,jat,ehi,dqa,iat)
              call add_pair_column(sq,iat,jat,ehi,dqb,jat)
            end if
            kcc(iat,iat) = kcc(iat,iat)-cap*haa
            kcc(jat,jat) = kcc(jat,jat)-cap*hbb
            kcc(iat,jat) = kcc(iat,jat)-cap*hab
            kcc(jat,iat) = kcc(jat,iat)-cap*hab
            if (.not.lfrozen) then
              kqq(iat,iat) = kqq(iat,iat)-cap*hqaa
              kqq(jat,jat) = kqq(jat,jat)-cap*hqbb
              kqq(iat,jat) = kqq(iat,jat)-cap*hqab
              kqq(jat,iat) = kqq(jat,iat)-cap*hqab
              kcq(iat,iat) = kcq(iat,iat)-cap*haqa
              kcq(jat,jat) = kcq(jat,jat)-cap*hbqb
              kcq(iat,jat) = kcq(iat,jat)-cap*haqb
              kcq(jat,iat) = kcq(jat,iat)-cap*hbqa
            end if
          end do
        end do
      end do

      !>-- blocks 3 and 4, applied once against the dense field Jacobians
      call gemm(fcn,scn,hess,transb='t',beta=1.0_wp)
      call gemm(scn,fcn,hess,transb='t',beta=1.0_wp)
      allocate (ftmp(ndof,nat))
      call gemm(fcn,kcc,ftmp)
      call gemm(ftmp,fcn,hess,transb='t',beta=1.0_wp)
      if (.not.lfrozen) then
        call gemm(fq,sq,hess,transb='t',beta=1.0_wp)
        call gemm(sq,fq,hess,transb='t',beta=1.0_wp)
        call gemm(fq,kqq,ftmp)
        call gemm(ftmp,fq,hess,transb='t',beta=1.0_wp)
        call gemm(fcn,kcq,ftmp)
        call gemm(ftmp,fq,hess,transb='t',beta=1.0_wp)
        call gemm(fq,kcq,ftmp,transb='t')
        call gemm(ftmp,fcn,hess,transb='t',beta=1.0_wp)
      end if
      deallocate (ftmp)

      !>-- block 2: dE/dCN . d2CN + dE/dq . d2q, the latter only when self-charged
      call cn_weighted_hessian(mol,disp%ncoord,dedcn,hess,error)
      if (allocated(error)) return
      if (.not.lfrozen) then
        call eeq2019_weighted_charge_hessian(disp%model%mchrg,mol,dedq,hess,error)
        if (allocated(error)) return
      end if

    class default
      call fatal_error(error,"d4_dispersion_hessian: unsupported dispersion model")
      return
    end select

  end subroutine d4_dispersion_hessian

  subroutine weight_second_derivs(m,mol,cn,q,gwvec,gwdcn,gwdq,gwd2cn,gwd2q,gwd2cnq)
    !***********************************************************************
    !* Second derivatives of gwvec = gwk(CN) zeta(q): gwd2cn = d2gwk/dCN2 . zeta,
    !* gwd2q = gwvec(g^2+g') with g = gwdq/gwvec, gwd2cnq = gwdcn gwdq / gwvec.
    !***********************************************************************
    class(d4_model),intent(in) :: m
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: cn(:),q(:)
    real(wp),intent(in) :: gwvec(:,:,:),gwdcn(:,:,:),gwdq(:,:,:)
    real(wp),intent(out) :: gwd2cn(:,:),gwd2q(:,:),gwd2cnq(:,:)

    integer :: iat,izp,ir,igw
    real(wp) :: zi,gi,c,u,qref,g,gp,z,zd,gv
    real(wp) :: wf,dc,gw,nrm,dnrm,d2nrm,expw,expd,exp2,gwk,d2gwk,zeta_r
    real(wp),allocatable :: expwr(:),expdr(:),exp2r(:)

    gwd2cn(:,:) = 0.0_wp; gwd2q(:,:) = 0.0_wp; gwd2cnq(:,:) = 0.0_wp
    allocate (expwr(size(gwvec,1)),expdr(size(gwvec,1)),exp2r(size(gwvec,1)))

    do iat = 1,mol%nat
      izp = mol%id(iat)
      zi = m%zeff(izp)
      gi = m%eta(izp)*m%gc
      nrm = 0.0_wp; dnrm = 0.0_wp; d2nrm = 0.0_wp
      do ir = 1,m%ref(izp)
        expw = 0.0_wp; expd = 0.0_wp; exp2 = 0.0_wp
        do igw = 1,m%ngw(ir,izp)
          wf = igw*m%wf
          dc = m%cn(ir,izp)-cn(iat)
          gw = exp(-wf*dc*dc)
          expw = expw+gw
          expd = expd+2.0_wp*wf*dc*gw
          exp2 = exp2+(4.0_wp*wf*wf*dc*dc-2.0_wp*wf)*gw
        end do
        expwr(ir) = expw; expdr(ir) = expd; exp2r(ir) = exp2
        nrm = nrm+expw; dnrm = dnrm+expd; d2nrm = d2nrm+exp2
      end do
      if (nrm <= tiny) cycle
      nrm = 1.0_wp/nrm
      do ir = 1,m%ref(izp)
        gwk = expwr(ir)*nrm
        d2gwk = nrm*exp2r(ir)-2.0_wp*dnrm*nrm*nrm*expdr(ir) &
           & -expwr(ir)*d2nrm*nrm*nrm+2.0_wp*expwr(ir)*dnrm*dnrm*nrm**3
        gv = gwvec(ir,iat,1)
        if (abs(gwk) > tiny) then
          zeta_r = gv/gwk
          gwd2cn(ir,iat) = d2gwk*zeta_r
        end if
        z = gv
        zd = gwdq(ir,iat,1)
        u = q(iat)+zi
        if (abs(z) > tiny .and. abs(u) > 1.0e-12_wp) then
          qref = m%q(ir,izp)+zi
          g = zd/z
          gp = g*(gi*qref/u**2-2.0_wp/u)
          gwd2q(ir,iat) = z*(g*g+gp)
        end if
        if (abs(gv) > tiny) gwd2cnq(ir,iat) = gwdcn(ir,iat,1)*gwdq(ir,iat,1)/gv
      end do
    end do
  end subroutine weight_second_derivs

  subroutine c6_field_derivs(m,izp,jzp,iat,jat,gw,dcn,dq,d2cn,d2q,d2cnq, &
     & c6,da,db,dqa,dqb,haa,hbb,hab,hqaa,hqbb,hqab,haqa,hbqb,haqb,hbqa)
    !***********************************************************************
    !* C6_ij and its field derivatives up to second order in (CN_i,CN_j,q_i,q_j).
    !***********************************************************************
    class(d4_model),intent(in) :: m
    integer,intent(in) :: izp,jzp,iat,jat
    real(wp),intent(in) :: gw(:,:,:),dcn(:,:,:),dq(:,:,:)
    real(wp),intent(in) :: d2cn(:,:),d2q(:,:),d2cnq(:,:)
    real(wp),intent(out) :: c6,da,db,dqa,dqb
    real(wp),intent(out) :: haa,hbb,hab,hqaa,hqbb,hqab,haqa,hbqb,haqb,hbqa
    integer :: ir,jr
    real(wp) :: rc,wi,ci,qi2,c2i,cqi,wj,cj,qj2,c2j,cqj

    c6 = 0.0_wp; da = 0.0_wp; db = 0.0_wp; dqa = 0.0_wp; dqb = 0.0_wp
    haa = 0.0_wp; hbb = 0.0_wp; hab = 0.0_wp; hqaa = 0.0_wp; hqbb = 0.0_wp
    hqab = 0.0_wp; haqa = 0.0_wp; hbqb = 0.0_wp; haqb = 0.0_wp; hbqa = 0.0_wp
    do ir = 1,m%ref(izp)
      wi = gw(ir,iat,1); ci = dcn(ir,iat,1); qi2 = dq(ir,iat,1)
      c2i = d2cn(ir,iat); cqi = d2cnq(ir,iat)
      do jr = 1,m%ref(jzp)
        wj = gw(jr,jat,1); cj = dcn(jr,jat,1); qj2 = dq(jr,jat,1)
        c2j = d2cn(jr,jat); cqj = d2cnq(jr,jat)
        rc = m%c6(ir,jr,izp,jzp)
        c6 = c6+wi*wj*rc
        da = da+ci*wj*rc
        db = db+wi*cj*rc
        dqa = dqa+qi2*wj*rc
        dqb = dqb+wi*qj2*rc
        haa = haa+c2i*wj*rc
        hbb = hbb+wi*c2j*rc
        hab = hab+ci*cj*rc
        hqaa = hqaa+d2q(ir,iat)*wj*rc
        hqbb = hqbb+wi*d2q(jr,jat)*rc
        hqab = hqab+qi2*qj2*rc
        haqa = haqa+cqi*wj*rc
        hbqb = hbqb+wi*cqj*rc
        haqb = haqb+ci*qj2*rc
        hbqa = hbqa+qi2*cj*rc
      end do
    end do
  end subroutine c6_field_derivs

  pure subroutine add_pair_column(smat,a1,b1,w,coef,col)
    !***********************************************************************
    !* smat(:,col) += coef * v, v the sparse pair vector +w on a1, -w on b1.
    !***********************************************************************
    real(wp),intent(inout) :: smat(:,:)
    integer,intent(in) :: a1,b1,col
    real(wp),intent(in) :: w(3),coef
    integer :: o1,o2

    if (coef == 0.0_wp) return
    o1 = 3*(a1-1); o2 = 3*(b1-1)
    smat(o1+1:o1+3,col) = smat(o1+1:o1+3,col)+coef*w
    smat(o2+1:o2+3,col) = smat(o2+1:o2+3,col)-coef*w
  end subroutine add_pair_column

end module tblitex_hessian_dispersion
