! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> AO dipole and second-moment integrals for the CAMM build: one global gauge
!> origin, trace kept. Neither is recoverable from tblite's integrals_type.
module tblitex_excited_integrals
  use mctc_env,only:wp,error_type,fatal_error
  use mctc_io,only:structure_type
  use mctc_io_constants,only:pi
  use tblite_basis_type,only:basis_type,cgto_type
  use tblite_integral_trafo,only:transform0,transform1
  use tblitex_excited_multipole_tables,only:maxl,maxl2,mlao,msao,lmap,lx, &
     & overlap_1d,accum_binomial,contract_conv_mom
  implicit none
  private

  public :: get_ao_multipole_integrals,multipole_value_cgto
  public :: to_ket_atom_gauge

contains

  subroutine get_ao_multipole_integrals(mol,bas,origin,overlap,dpint, &
     & qpint,error)
    !***********************************************************************
    !* AO overlap, dipole and raw second moments (xx,xy,yy,xz,yz,zz, trace kept)
    !* about one global origin; allocated here, screened only by bas%intcut.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: origin(3)
    real(wp),allocatable,intent(out) :: overlap(:,:)
    real(wp),allocatable,intent(out) :: dpint(:,:,:)
    real(wp),allocatable,intent(out) :: qpint(:,:,:)
    type(error_type),allocatable,intent(out) :: error

    integer :: iat,jat,izp,jzp,is,js,ish,jsh,ii,jj,iao,jao,nao,nj
    real(wp) :: r2,vec(3),roj(3)
    real(wp),allocatable :: stmp(:),dtmp(:,:),qtmp(:,:)

    !>-- the excited-state layer is molecular; a periodic gauge origin is ill posed
    if (any(mol%periodic)) then
      call fatal_error(error,"AO multipole integrals: periodic structures are "// &
         & "not supported")
      return
    end if
    nao = bas%nao
    allocate (overlap(nao,nao),source=0.0_wp)
    allocate (dpint(3,nao,nao),source=0.0_wp)
    allocate (qpint(6,nao,nao),source=0.0_wp)

    !$omp parallel do schedule(runtime) default(none) &
    !$omp shared(mol,bas,origin,overlap,dpint,qpint) &
    !$omp private(iat,jat,izp,jzp,is,js,ish,jsh,ii,jj,iao,jao,nj) &
    !$omp private(r2,vec,roj,stmp,dtmp,qtmp)
    do iat = 1,mol%nat
      allocate (stmp(msao(bas%maxl)**2),dtmp(3,msao(bas%maxl)**2), &
         & qtmp(6,msao(bas%maxl)**2))
      izp = mol%id(iat)
      is = bas%ish_at(iat)
      do jat = 1,mol%nat
        jzp = mol%id(jat)
        js = bas%ish_at(jat)
        vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)
        r2 = vec(1)**2+vec(2)**2+vec(3)**2
        roj(:) = mol%xyz(:,jat)-origin
        do ish = 1,bas%nsh_id(izp)
          ii = bas%iao_sh(is+ish)
          do jsh = 1,bas%nsh_id(jzp)
            jj = bas%iao_sh(js+jsh)
            call multipole_value_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
               & r2,vec,roj,bas%intcut, &
               & stmp,dtmp,qtmp)

            nj = msao(bas%cgto(jsh,jzp)%ang)
            do iao = 1,msao(bas%cgto(ish,izp)%ang)
              do jao = 1,nj
                overlap(jj+jao,ii+iao) = overlap(jj+jao,ii+iao) &
                   & +stmp(jao+nj*(iao-1))
                dpint(:,jj+jao,ii+iao) = dpint(:,jj+jao,ii+iao) &
                   & +dtmp(:,jao+nj*(iao-1))
                qpint(:,jj+jao,ii+iao) = qpint(:,jj+jao,ii+iao) &
                   & +qtmp(:,jao+nj*(iao-1))
              end do
            end do

          end do
        end do
      end do
      deallocate (stmp,dtmp,qtmp)
    end do

  end subroutine get_ao_multipole_integrals

  pure subroutine to_ket_atom_gauge(mol,bas,origin,overlap,dpint,qpint, &
     & dpket,qpket)
    !***********************************************************************
    !* Re-gauge global-origin moments to tblite's integrals_type convention:
    !* about the atom of the ket (column) AO, second moment traceless.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: origin(3)
    real(wp),intent(in) :: overlap(:,:),dpint(:,:,:),qpint(:,:,:)
    real(wp),intent(out) :: dpket(:,:,:),qpket(:,:,:)

    integer,parameter :: cmap(6) = [1,1,2,1,2,3],dmap(6) = [1,2,2,3,3,3]
    integer :: iao,jao,c,a,b
    real(wp) :: shift(3),qq(6),tr

    do jao = 1,bas%nao
      shift(:) = mol%xyz(:,bas%ao2at(jao))-origin
      do iao = 1,bas%nao
        dpket(:,iao,jao) = dpint(:,iao,jao)-shift*overlap(iao,jao)
        do c = 1,6
          a = cmap(c)
          b = dmap(c)
          qq(c) = qpint(c,iao,jao)-shift(a)*dpint(b,iao,jao) &
             & -shift(b)*dpint(a,iao,jao)+shift(a)*shift(b)*overlap(iao,jao)
        end do
        tr = 0.5_wp*(qq(1)+qq(3)+qq(6))
        qpket(:,iao,jao) = 1.5_wp*qq
        qpket(1,iao,jao) = qpket(1,iao,jao)-tr
        qpket(3,iao,jao) = qpket(3,iao,jao)-tr
        qpket(6,iao,jao) = qpket(6,iao,jao)-tr
      end do
    end do

  end subroutine to_ket_atom_gauge

  pure subroutine multipole_value_cgto(cgtoj,cgtoi,r2,vec,roj, &
     & intcut,overlap,dpint,qpint)
    !***********************************************************************
    !* Overlap, dipole and raw second-moment block (trace kept) for one CGTO
    !* pair about an arbitrary gauge origin: vec = R_i - R_j, roj = R_j - origin.
    !***********************************************************************
    class(cgto_type),intent(in) :: cgtoj,cgtoi
    real(wp),intent(in) :: r2,vec(3),roj(3),intcut
    real(wp),intent(out) :: overlap(msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out) :: dpint(3,msao(cgtoj%ang),msao(cgtoi%ang))
    real(wp),intent(out) :: qpint(6,msao(cgtoj%ang),msao(cgtoi%ang))

    integer :: ip,jp,mli,mlj,l,k
    real(wp) :: eab,oab,est,cc,pre,s1d(0:maxl2+2)
    real(wp) :: rpi(3),rpj(3),rpc(3),vf(3,3),vs,vd(3),vq(6)
    real(wp) :: s3d(mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: d3d(3,mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: q3d(6,mlao(cgtoj%ang),mlao(cgtoi%ang))
    real(wp) :: coeffi(cgtoi%nprim),coeffj(cgtoj%nprim)
    real(wp),parameter :: sqrtpi3 = sqrt(pi)**3

    s3d(:,:) = 0.0_wp
    d3d(:,:,:) = 0.0_wp
    q3d(:,:,:) = 0.0_wp

    !>-- fixed basis: the contraction coefficients already carry the norm
    coeffj(:) = cgtoj%coeff(:cgtoj%nprim)
    coeffi(:) = cgtoi%coeff(:cgtoi%nprim)

    do ip = 1,cgtoi%nprim
      do jp = 1,cgtoj%nprim
        eab = cgtoi%alpha(ip)+cgtoj%alpha(jp)
        oab = 1.0_wp/eab
        est = cgtoi%alpha(ip)*cgtoj%alpha(jp)*r2*oab
        if (est > intcut) cycle
        pre = exp(-est)*sqrtpi3*sqrt(oab)**3
        rpi = -vec*cgtoj%alpha(jp)*oab
        rpj = +vec*cgtoi%alpha(ip)*oab
        rpc = rpj+roj
        do l = 0,cgtoi%ang+cgtoj%ang+2
          s1d(l) = overlap_1d(l,eab)
        end do
        cc = coeffi(ip)*coeffj(jp)*pre
        do mli = 1,mlao(cgtoi%ang)
          do mlj = 1,mlao(cgtoj%ang)
            do k = 1,3
              call value_oned(rpi(k),rpj(k),rpc(k), &
                 & lx(k,mli+lmap(cgtoi%ang)),lx(k,mlj+lmap(cgtoj%ang)), &
                 & s1d,vf(k,:))
            end do
            vs = vf(1,1)*vf(2,1)*vf(3,1)
            vd(1) = vf(1,2)*vf(2,1)*vf(3,1)
            vd(2) = vf(1,1)*vf(2,2)*vf(3,1)
            vd(3) = vf(1,1)*vf(2,1)*vf(3,2)
            vq(1) = vf(1,3)*vf(2,1)*vf(3,1)
            vq(2) = vf(1,2)*vf(2,2)*vf(3,1)
            vq(3) = vf(1,1)*vf(2,3)*vf(3,1)
            vq(4) = vf(1,2)*vf(2,1)*vf(3,2)
            vq(5) = vf(1,1)*vf(2,2)*vf(3,2)
            vq(6) = vf(1,1)*vf(2,1)*vf(3,3)
            s3d(mlj,mli) = s3d(mlj,mli)+cc*vs
            d3d(:,mlj,mli) = d3d(:,mlj,mli)+cc*vd
            q3d(:,mlj,mli) = q3d(:,mlj,mli)+cc*vq
          end do
        end do
      end do
    end do

    call transform0(cgtoj%ang,cgtoi%ang,s3d,overlap,.true.,.true.)
    call transform1(cgtoj%ang,cgtoi%ang,d3d,dpint,.true.,.true.)
    call transform1(cgtoj%ang,cgtoi%ang,q3d,qpint,.true.,.true.)

  end subroutine multipole_value_cgto

  pure subroutine value_oned(rpi,rpj,rpc,li,lj,s1d,vfac)
    !***********************************************************************
    !* 1D factors of one Cartesian direction, vfac = (overlap, dipole, second
    !* moment); rpc is the gauge origin seen from the product center.
    !***********************************************************************
    real(wp),intent(in) :: rpi,rpj,rpc,s1d(0:)
    integer,intent(in) :: li,lj
    real(wp),intent(out) :: vfac(3)

    integer :: m
    real(wp) :: pv(0:maxl),pjp(0:maxl)

    pv(:) = 0.0_wp
    pjp(:) = 0.0_wp

    call accum_binomial(lj,rpj,1.0_wp,pjp)
    call accum_binomial(li,rpi,1.0_wp,pv)

    do m = 1,3
      vfac(m) = contract_conv_mom(pv,li,pjp,lj,s1d,rpc,m)
    end do

  end subroutine value_oned

end module tblitex_excited_integrals
