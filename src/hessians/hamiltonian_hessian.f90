! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Second nuclear derivative of the GFN0 core Hamiltonian, block by block. GFN0
!> uses the PLAIN overlap, so H0_mn = 0.5 (SE_m + SE_n) K_AB shpoly(r) S_mn with
!> shpoly(r) = (1 + p_i rr)(1 + p_j rr), rr = sqrt(r/(rad_i + rad_j)).
module tblitex_hessian_h0
  use mctc_env,only:wp,error_type
  use mctc_io,only:structure_type
  use tblite_basis_type,only:cgto_type,basis_type
  use tblite_integral_native_integrals,only:msao,overlap_grad_cgto
  use tblite_xtb_h0,only:tb_hamiltonian
  use mctc_ncoord_type,only:ncoord_type
  use multicharge_model,only:mchrg_model_type
  use tblitex_hessian_overlap,only:overlap_hess_cgto
  use tblitex_hessian_pair,only:pair_hess_block,scatter_pair_hessian
  use tblitex_hessian_cn,only:cn_weighted_hessian
  use tblitex_hessian_eeq,only:eeq2019_weighted_charge_hessian
  use tblitex_gfn0_solvation,only:gfn0_solvation
  implicit none
  private

  public :: shpoly_overlap_hess_cgto
  public :: gfn0_band_geom_hessian
  public :: gfn0_band_hessian
  public :: gfn0_halfscaled_overlap
  public :: gfn0_h0_deriv_atom

contains

  pure subroutine shpoly_overlap_hess_cgto(cgtoj,cgtoi,r2,vec, &
     & intcut,pa,pb,radsum,d2fs,fs,dfs,d2s)
    !***********************************************************************
    !* Second derivative w.r.t. vec (= Ri - Rj) of f = shpoly(r) S, with shpoly
    !* expanded as 1 + a sqrt(r) + b r. Optionally returns f, df and the raw d2S.
    !***********************************************************************
    class(cgto_type),intent(in) :: cgtoj,cgtoi
    real(wp),intent(in) :: r2,vec(3),intcut,pa,pb,radsum
    real(wp),intent(out) :: d2fs(3,3,msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out),optional :: fs(msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out),optional :: dfs(3,msao(cgtoj%ang),msao(cgtoi%ang))
    !> raw overlap second derivative, unscaled by shpoly, for the -W d2S term
    real(wp),intent(out),optional :: d2s(3,3,msao(cgtoj%ang),msao(cgtoi%ang))

    integer :: ni,nj,iao,jao,c,d
    real(wp) :: r1,a,b,sh,shp,shpp,ehat(3),shg(3),shH(3,3)
    real(wp) :: s0(msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp) :: ds0(3,msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp) :: d2s0(3,3,msao(cgtoj%ang),msao(cgtoi%ang))

    ni = msao(cgtoi%ang); nj = msao(cgtoj%ang)

    call overlap_hess_cgto(cgtoj,cgtoi,r2,vec,intcut,d2s0,s0,ds0)

    r1 = sqrt(r2)
    a = (pa+pb)/sqrt(radsum)
    b = pa*pb/radsum
    sh = 1.0_wp+a*sqrt(r1)+b*r1
    shp = a/(2.0_wp*sqrt(r1))+b            ! d shpoly / d r
    shpp = -a/(4.0_wp*r1*sqrt(r1))         ! d2 shpoly / d r2
    ehat = vec/r1
    shg = shp*ehat                         ! d shpoly / d vec
    call pair_hess_block(shp,shpp,r1,ehat,shH)   ! d2 shpoly / d vec2

    do iao = 1,ni
      do jao = 1,nj
        do d = 1,3
          do c = 1,3
            d2fs(c,d,jao,iao) = sh*d2s0(c,d,jao,iao) &
               & +shg(c)*ds0(d,jao,iao)+shg(d)*ds0(c,jao,iao) &
               & +shH(c,d)*s0(jao,iao)
          end do
        end do
      end do
    end do
    if (present(d2s)) d2s(:,:,:,:) = d2s0(:,:,:,:)
    if (present(fs)) fs(:,:) = sh*s0(:,:)
    if (present(dfs)) then
      do iao = 1,ni
        do jao = 1,nj
          do c = 1,3
            dfs(c,jao,iao) = sh*ds0(c,jao,iao)+shg(c)*s0(jao,iao)
          end do
        end do
      end do
    end if
  end subroutine shpoly_overlap_hess_cgto

  subroutine gfn0_band_geom_hessian(mol,bas,h0,selfenergy,pmat,wmat, &
     & trans,cutoff,hess)
    !***********************************************************************
    !* Frozen-self-energy piece of Tr[P d2H0] - Tr[W d2S], accumulated into hess:
    !*   sum_mn [ P_mn c0_mn d2(shpoly S)_mn - W_mn d2S_mn ], c0 = 0.5 K (SE_i+SE_j).
    !* Off-site pairs only, factor 2 for both AO orderings, scattered [[t,-t],[-t,t]].
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    type(tb_hamiltonian),intent(in) :: h0
    real(wp),intent(in) :: selfenergy(:),pmat(:,:),wmat(:,:),trans(:,:),cutoff
    real(wp),intent(inout) :: hess(:,:)

    integer :: iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj,c,d
    real(wp) :: r2,vec(3),cutoff2,c0,pw,ww,t(3,3)
    real(wp),allocatable :: d2fs(:,:,:,:),d2s(:,:,:,:)

    cutoff2 = cutoff**2
    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,iat-1
        jzp = mol%id(jat); js = bas%ish_at(jat)
        t(:,:) = 0.0_wp
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(vec**2)
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              c0 = 0.5_wp*h0%hscale(jsh,ish,jzp,izp) &
                 & *(selfenergy(is+ish)+selfenergy(js+jsh))
              if (allocated(d2fs)) deallocate (d2fs,d2s)
              allocate (d2fs(3,3,nj,ni),d2s(3,3,nj,ni))
              call shpoly_overlap_hess_cgto(bas%cgto(jsh,jzp), &
                 & bas%cgto(ish,izp),&
                 & r2,vec,bas%intcut,h0%shpoly(ish,izp),h0%shpoly(jsh,jzp), &
                 & h0%rad(izp)+h0%rad(jzp),d2fs,d2s=d2s)
              do iao = 1,ni
                do jao = 1,nj
                  pw = pmat(jj+jao,ii+iao); ww = wmat(jj+jao,ii+iao)
                  do d = 1,3
                    do c = 1,3
                      t(c,d) = t(c,d)+pw*c0*d2fs(c,d,jao,iao)-ww*d2s(c,d,jao,iao)
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
        call scatter_pair_hessian(hess,iat,jat,2.0_wp*t)
      end do
    end do
  end subroutine gfn0_band_geom_hessian

  subroutine gfn0_band_hessian(mol,bas,h0,ncoord,mchrg,selfenergy,dsedcn, &
     & dsedq,pmat,wmat,dcndr,dqdr,trans,cutoff,hess,error,solv)
    !***********************************************************************
    !* Full GFN0 EHT band Hessian Tr[P d2H0] - Tr[W d2S], added to hess. SE is
    !* linear in CN and quadratic in q, giving geometric, mixed R-CN/R-q and
    !* curvature terms (dEdcn.d2CN + dEdq.d2q - Wq2_A gradq_A (x) gradq_A).
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    type(tb_hamiltonian),intent(in) :: h0
    class(ncoord_type),intent(in) :: ncoord
    class(mchrg_model_type),intent(in) :: mchrg
    real(wp),intent(in) :: selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),intent(in) :: pmat(:,:),wmat(:,:),dcndr(:,:,:),dqdr(:,:,:)
    real(wp),intent(in) :: trans(:,:),cutoff
    real(wp),intent(inout) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    !> solvation kernel of the EEQ charges, if any
    type(gfn0_solvation),intent(in),optional :: solv

    integer :: nat,ndof,iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj,a,c
    real(wp) :: r2,vec(3),cutoff2,kfac,dcni,dcnj,dqi,dqj,q2i,q2j,pw,g,dg(3)
    real(wp),allocatable :: d2fs(:,:,:,:),fs(:,:),dfs(:,:,:)
    real(wp),allocatable :: dedcn(:),dedq(:),wq2(:),gcn(:,:,:),gq(:,:,:)
    real(wp),allocatable :: uf(:),vf(:)

    nat = mol%nat; ndof = 3*nat
    cutoff2 = cutoff**2

    call gfn0_band_geom_hessian(mol,bas,h0,selfenergy,pmat,wmat,trans,cutoff,hess)

    !>-- one pass: per-atom band weights (value G) and gradient objects (dG)
    allocate (dedcn(nat),dedq(nat),wq2(nat),source=0.0_wp)
    allocate (gcn(3,nat,nat),gq(3,nat,nat),source=0.0_wp)
    do iat = 1,nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,iat-1
        jzp = mol%id(jat); js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = sum(vec**2)
          if (r2 > cutoff2) cycle
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              kfac = 0.5_wp*h0%hscale(jsh,ish,jzp,izp)
              dcni = dsedcn(is+ish); dcnj = dsedcn(js+jsh)
              dqi = dsedq(is+ish); dqj = dsedq(js+jsh)
              q2i = 2.0_wp*h0%kq2(ish,izp); q2j = 2.0_wp*h0%kq2(jsh,jzp)
              if (allocated(fs)) deallocate (d2fs,fs,dfs)
              allocate (d2fs(3,3,nj,ni),fs(nj,ni),dfs(3,nj,ni))
              call shpoly_overlap_hess_cgto(bas%cgto(jsh,jzp), &
                 & bas%cgto(ish,izp),&
                 & r2,vec,bas%intcut,h0%shpoly(ish,izp),h0%shpoly(jsh,jzp), &
                 & h0%rad(izp)+h0%rad(jzp),d2fs,fs=fs,dfs=dfs)
              do iao = 1,ni
                do jao = 1,nj
                  pw = 2.0_wp*pmat(jj+jao,ii+iao)*kfac   ! factor 2, both orderings
                  g = fs(jao,iao); dg(:) = dfs(:,jao,iao)
                  dedcn(iat) = dedcn(iat)+pw*dcni*g
                  dedcn(jat) = dedcn(jat)+pw*dcnj*g
                  dedq(iat) = dedq(iat)+pw*dqi*g
                  dedq(jat) = dedq(jat)+pw*dqj*g
                  wq2(iat) = wq2(iat)+pw*q2i*g
                  wq2(jat) = wq2(jat)+pw*q2j*g
                  gcn(:,iat,iat) = gcn(:,iat,iat)+pw*dcni*dg
                  gcn(:,jat,iat) = gcn(:,jat,iat)-pw*dcni*dg
                  gcn(:,iat,jat) = gcn(:,iat,jat)+pw*dcnj*dg
                  gcn(:,jat,jat) = gcn(:,jat,jat)-pw*dcnj*dg
                  gq(:,iat,iat) = gq(:,iat,iat)+pw*dqi*dg
                  gq(:,jat,iat) = gq(:,jat,iat)-pw*dqi*dg
                  gq(:,iat,jat) = gq(:,iat,jat)+pw*dqj*dg
                  gq(:,jat,jat) = gq(:,jat,jat)-pw*dqj*dg
                end do
              end do
            end do
          end do
        end do
      end do
    end do

    !>-- onsite diagonal H0_mumu = SE_mu: G = 1, dG = 0, so it only feeds dedcn/dedq/wq2
    do iat = 1,nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do ish = 1,bas%nsh_id(izp)
        ii = bas%iao_sh(is+ish)
        do iao = 1,msao(bas%cgto(ish,izp)%ang)
          pw = pmat(ii+iao,ii+iao)
          dedcn(iat) = dedcn(iat)+dsedcn(is+ish)*pw
          dedq(iat) = dedq(iat)+dsedq(is+ish)*pw
          wq2(iat) = wq2(iat)+2.0_wp*h0%kq2(ish,izp)*pw
        end do
      end do
    end do

    call cn_weighted_hessian(mol,ncoord,dedcn,hess,error)
    if (allocated(error)) return
    call eeq2019_weighted_charge_hessian(mchrg,mol,dedq,hess,error,solv)
    if (allocated(error)) return

    !>-- mixed terms, then -Wq2_a gradq_a (x) gradq_a with uf still holding gradq_a
    allocate (uf(ndof),vf(ndof))
    do a = 1,nat
      do c = 1,nat
        uf(3*(c-1)+1:3*c) = dcndr(:,c,a)
        vf(3*(c-1)+1:3*c) = gcn(:,c,a)
      end do
      call add_sym_outer(hess,uf,vf,ndof)
      do c = 1,nat
        uf(3*(c-1)+1:3*c) = dqdr(:,c,a)
        vf(3*(c-1)+1:3*c) = gq(:,c,a)
      end do
      call add_sym_outer(hess,uf,vf,ndof)
      call add_outer(hess,-wq2(a),uf,ndof)
    end do
  end subroutine gfn0_band_hessian

  subroutine gfn0_halfscaled_overlap(mol,bas,h0,smat,cutoff,bmat)
    !***********************************************************************
    !* Base half-scaled overlap B = 0.5 K_AB shpoly(r) S (off-site) and B = 0.5 S
    !* (onsite, K = shpoly = 1), the coefficient of the self-energy sum in
    !* H0_mn = (SE_m + SE_n) B_mn. Geometry-fixed, so built once. Molecular only.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    type(tb_hamiltonian),intent(in) :: h0
    real(wp),intent(in) :: smat(:,:),cutoff
    real(wp),intent(out) :: bmat(:,:)

    integer :: iat,jat,izp,jzp,is,js,ish,jsh,ii,jj,iao,jao,ni,nj
    real(wp) :: r2,vec(3),cutoff2,r,rr,radsum,shpolyi,shpolyj,fac

    bmat(:,:) = 0.0_wp
    cutoff2 = cutoff**2

    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,mol%nat
        if (iat == jat) cycle
        jzp = mol%id(jat); js = bas%ish_at(jat)
        vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)
        r2 = vec(1)**2+vec(2)**2+vec(3)**2
        if (r2 > cutoff2) cycle
        r = sqrt(r2); radsum = h0%rad(izp)+h0%rad(jzp); rr = sqrt(r/radsum)
        do ish = 1,bas%nsh_id(izp)
          ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
          shpolyi = 1.0_wp+h0%shpoly(ish,izp)*rr
          do jsh = 1,bas%nsh_id(jzp)
            jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
            shpolyj = 1.0_wp+h0%shpoly(jsh,jzp)*rr
            fac = 0.5_wp*h0%hscale(jsh,ish,jzp,izp)*shpolyi*shpolyj
            do iao = 1,ni
              do jao = 1,nj
                bmat(jj+jao,ii+iao) = fac*smat(jj+jao,ii+iao)
              end do
            end do
          end do
        end do
      end do
    end do

    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do ish = 1,bas%nsh_id(izp)
        ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
        do jsh = 1,bas%nsh_id(izp)
          jj = bas%iao_sh(is+jsh); nj = msao(bas%cgto(jsh,izp)%ang)
          do iao = 1,ni
            do jao = 1,nj
              bmat(jj+jao,ii+iao) = 0.5_wp*smat(jj+jao,ii+iao)
            end do
          end do
        end do
      end do
    end do

  end subroutine gfn0_halfscaled_overlap

  subroutine gfn0_h0_deriv_atom(mol,bas,h0,bmat,selfenergy,dsedcn,dsedq, &
     & dcndr,dqdr,trans,cutoff,iatB,dH0,dS)
    !***********************************************************************
    !* Closed-form dH0(:,:,ic) and plain overlap dS(:,:,ic) w.r.t. the Cartesian
    !* coordinates of atom iatB, from H0_mn = (SE_m + SE_n) B_mn: SE chain term
    !* B_mn (dSE_m + dSE_n) on all blocks, geometric term on blocks touching iatB.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    type(tb_hamiltonian),intent(in) :: h0
    real(wp),intent(in) :: bmat(:,:),selfenergy(:),dsedcn(:),dsedq(:)
    real(wp),intent(in) :: dcndr(:,:,:),dqdr(:,:,:),trans(:,:),cutoff
    integer,intent(in) :: iatB
    real(wp),intent(out) :: dH0(:,:,:)
    !> plain overlap derivative; callers that already build dS omit it
    real(wp),intent(out),optional :: dS(:,:,:)

    integer :: nao,imu,inu,ic,sh,at
    integer :: iat,jat,izp,jzp,itr,is,js,ish,jsh,ii,jj,iao,jao,ni,nj
    real(wp) :: r2,vec(3),cutoff2,sgn,r,radsum,pa,pb,a,b,sh0,shp,ehat(3),shg(3)
    real(wp) :: c0,dsb,sb,dfs
    real(wp),allocatable :: dseao(:,:),stmp(:,:),dtmp(:,:,:)

    nao = bas%nao
    dH0(:,:,:) = 0.0_wp
    if (present(dS)) dS(:,:,:) = 0.0_wp

    !>-- per-AO self-energy sensitivity to moving iatB (CN + charge chains)
    allocate (dseao(nao,3))
    do imu = 1,nao
      sh = bas%ao2sh(imu); at = bas%ao2at(imu)
      do ic = 1,3
        dseao(imu,ic) = dsedcn(sh)*dcndr(ic,iatB,at)+dsedq(sh)*dqdr(ic,iatB,at)
      end do
    end do

    do ic = 1,3
      do inu = 1,nao
        do imu = 1,nao
          if (bmat(imu,inu) == 0.0_wp) cycle
          dH0(imu,inu,ic) = dH0(imu,inu,ic) &
             & +bmat(imu,inu)*(dseao(imu,ic)+dseao(inu,ic))
        end do
      end do
    end do

    !>-- geometric term (SE frozen); the two atom orderings fill both triangles
    cutoff2 = cutoff**2
    do iat = 1,mol%nat
      izp = mol%id(iat); is = bas%ish_at(iat)
      do jat = 1,mol%nat
        if (iat == jat) cycle
        if (iat /= iatB .and. jat /= iatB) cycle
        sgn = 0.0_wp
        if (iat == iatB) sgn = 1.0_wp
        if (jat == iatB) sgn = -1.0_wp
        jzp = mol%id(jat); js = bas%ish_at(jat)
        do itr = 1,size(trans,2)
          vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
          r2 = vec(1)**2+vec(2)**2+vec(3)**2
          if (r2 > cutoff2) cycle
          r = sqrt(r2); radsum = h0%rad(izp)+h0%rad(jzp); ehat(:) = vec/r
          do ish = 1,bas%nsh_id(izp)
            ii = bas%iao_sh(is+ish); ni = msao(bas%cgto(ish,izp)%ang)
            pa = h0%shpoly(ish,izp)
            do jsh = 1,bas%nsh_id(jzp)
              jj = bas%iao_sh(js+jsh); nj = msao(bas%cgto(jsh,jzp)%ang)
              pb = h0%shpoly(jsh,jzp)
              a = (pa+pb)/sqrt(radsum); b = pa*pb/radsum
              sh0 = 1.0_wp+a*sqrt(r)+b*r
              shp = a/(2.0_wp*sqrt(r))+b
              shg(:) = shp*ehat(:)
              c0 = 0.5_wp*h0%hscale(jsh,ish,jzp,izp) &
                 & *(selfenergy(is+ish)+selfenergy(js+jsh))
              if (allocated(stmp)) deallocate (stmp,dtmp)
              allocate (stmp(nj,ni),dtmp(3,nj,ni))
              call overlap_grad_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
                 & r2,vec,bas%intcut,stmp,dtmp)
              do iao = 1,ni
                do jao = 1,nj
                  sb = stmp(jao,iao)
                  do ic = 1,3
                    dsb = dtmp(ic,jao,iao)
                    if (present(dS)) dS(jj+jao,ii+iao,ic) = dS(jj+jao,ii+iao,ic)+sgn*dsb
                    dfs = sh0*dsb+shg(ic)*sb
                    dH0(jj+jao,ii+iao,ic) = dH0(jj+jao,ii+iao,ic)+c0*sgn*dfs
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do

  end subroutine gfn0_h0_deriv_atom

  pure subroutine add_outer(hess,coef,u,ndof)
    !***********************************************************************
    !* hess += coef * u (x) u
    !***********************************************************************
    real(wp),intent(inout) :: hess(:,:)
    real(wp),intent(in) :: coef,u(:)
    integer,intent(in) :: ndof
    integer :: a,b
    if (coef == 0.0_wp) return
    do b = 1,ndof
      do a = 1,ndof
        hess(a,b) = hess(a,b)+coef*u(a)*u(b)
      end do
    end do
  end subroutine add_outer

  pure subroutine add_sym_outer(hess,u,v,ndof)
    !***********************************************************************
    !* hess += u (x) v + v (x) u
    !***********************************************************************
    real(wp),intent(inout) :: hess(:,:)
    real(wp),intent(in) :: u(:),v(:)
    integer,intent(in) :: ndof
    integer :: a,b
    do b = 1,ndof
      do a = 1,ndof
        hess(a,b) = hess(a,b)+u(a)*v(b)+v(a)*u(b)
      end do
    end do
  end subroutine add_sym_outer

end module tblitex_hessian_h0
