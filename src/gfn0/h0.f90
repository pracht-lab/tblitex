! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> GFN0 Hamiltonian gradient that accumulates the coordination-number (dEdcn)
!> and charge (dEdq) chain rules in a single neighbour-list pass. It exists
!> separately because tblite's generic get_hamiltonian_gradient has no dsedq.
module tblitex_gfn0_h0
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_adjlist,only:adjacency_list
  use tblite_basis_type,only:basis_type
  use tblite_integral_native_integrals,only:multipole_grad_cgto,msao
  use tblite_scf_potential,only:potential_type
  use tblite_xtb_h0,only:tb_hamiltonian
  implicit none
  private

  public :: get_hamiltonian_gradient_gfn0

contains

  subroutine get_hamiltonian_gradient_gfn0(mol,trans,list,bas,h0,selfenergy, &
        & dsedcn,dsedq,pot,pmat,xmat,dEdcn,dEdq,gradient,sigma)
    !*********************************************************
    !* Analytic GFN0 Hamiltonian gradient; also accumulates dEdcn and dEdq.
    !*********************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: trans(:,:)
    type(adjacency_list),intent(in) :: list
    type(basis_type),intent(in) :: bas
    type(tb_hamiltonian),intent(in) :: h0
    real(wp),intent(in) :: selfenergy(:)
    !> dh_s/dCN of the shell self-energies
    real(wp),intent(in) :: dsedcn(:)
    !> dh_s/dq of the shell self-energies
    real(wp),intent(in) :: dsedq(:)
    type(potential_type),intent(in) :: pot
    !> Density and energy-weighted density matrices (nao,nao,nspin)
    real(wp),intent(in) :: pmat(:,:,:)
    real(wp),intent(in) :: xmat(:,:,:)
    real(wp),intent(inout) :: dEdcn(:)
    real(wp),intent(inout) :: dEdq(:)
    real(wp),intent(inout) :: gradient(:,:)
    real(wp),intent(inout) :: sigma(:,:)

    integer :: iat,jat,izp,jzp,itr,img,inl,spin,nspin
    integer :: ish,jsh,is,js,ii,jj,iao,jao,nao,ij
    real(wp) :: rr,r2,vec(3),hij,dG(3),hscale,hs
    real(wp) :: shpolyi,shpolyj,shpoly,dshpoly,dsv(3)
    real(wp) :: sval,dcni,dcnj,dhdcni,dhdcnj,hpij,pij
    real(wp) :: dqi,dqj,dhdqi,dhdqj
    real(wp),allocatable :: dEdq_loc(:)
    real(wp),allocatable :: stmp(:),dtmp(:,:),qtmp(:,:)
    real(wp),allocatable :: dstmp(:,:),ddtmpi(:,:,:),dqtmpi(:,:,:)
    real(wp),allocatable :: ddtmpj(:,:,:),dqtmpj(:,:,:)

    nspin = size(pmat,3)
    allocate (dEdq_loc(mol%nat),source=0.0_wp)

    allocate (stmp(msao(bas%maxl)**2),dstmp(3,msao(bas%maxl)**2), &
       & dtmp(3,msao(bas%maxl)**2),ddtmpi(3,3,msao(bas%maxl)**2), &
       & qtmp(6,msao(bas%maxl)**2),dqtmpi(3,6,msao(bas%maxl)**2), &
       & ddtmpj(3,3,msao(bas%maxl)**2),dqtmpj(3,6,msao(bas%maxl)**2))

    !$omp parallel do schedule(runtime) default(none) &
    !$omp& reduction(+:dEdcn, dEdq_loc, gradient, sigma) &
    !$omp& shared(mol, bas,  trans, h0, selfenergy, dsedcn, dsedq, pot, pmat, xmat, list, nspin) &
    !$omp& private(iat, jat, izp, jzp, itr, is, js, ish, jsh, ii, jj, iao, jao, nao, ij, spin, &
    !$omp& r2, vec, stmp, dtmp, qtmp, dstmp, ddtmpi, dqtmpi, ddtmpj, dqtmpj, hij, &
    !$omp& dG, dcni, dcnj, dhdcni, dhdcnj, hpij, rr, sval, hscale, pij, inl, img, &
    !$omp& hs, shpolyi, shpolyj, shpoly, dshpoly, dsv, dqi, dqj, dhdqi, dhdqj)
    do iat = 1,mol%nat
      izp = mol%id(iat)
      is = bas%ish_at(iat)
      inl = list%inl(iat)
      do img = 1,list%nnl(iat)
        jat = list%nlat(img+inl)
        itr = list%nltr(img+inl)
        jzp = mol%id(jat)
        js = bas%ish_at(jat)
        if (iat == jat) cycle
        vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)-trans(:,itr)
        r2 = vec(1)**2+vec(2)**2+vec(3)**2
        rr = sqrt(sqrt(r2)/(h0%rad(jzp)+h0%rad(izp)))
        do ish = 1,bas%nsh_id(izp)
          ii = bas%iao_sh(is+ish)
          do jsh = 1,bas%nsh_id(jzp)
            jj = bas%iao_sh(js+jsh)
            call multipole_grad_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
               & r2,vec,bas%intcut,stmp,dtmp,qtmp,dstmp,ddtmpj,dqtmpj, &
               & ddtmpi,dqtmpi)

            shpolyi = 1.0_wp+h0%shpoly(ish,izp)*rr
            shpolyj = 1.0_wp+h0%shpoly(jsh,jzp)*rr
            shpoly = shpolyi*shpolyj
            dshpoly = (shpolyi*h0%shpoly(jsh,jzp)+shpolyj* &
               & h0%shpoly(ish,izp))*0.5_wp*rr/r2
            dsv(:) = dshpoly/shpoly*vec

            hscale = h0%hscale(jsh,ish,jzp,izp)
            hs = hscale*shpoly
            hij = 0.5_wp*(selfenergy(is+ish)+selfenergy(js+jsh))*hs

            dhdcni = dsedcn(is+ish)*hs
            dhdcnj = dsedcn(js+jsh)*hs
            dhdqi = dsedq(is+ish)*hs
            dhdqj = dsedq(js+jsh)*hs

            dG(:) = 0.0_wp
            dcni = 0.0_wp
            dcnj = 0.0_wp
            dqi = 0.0_wp
            dqj = 0.0_wp
            nao = msao(bas%cgto(jsh,jzp)%ang)
            do iao = 1,msao(bas%cgto(ish,izp)%ang)
              do jao = 1,nao
                ij = jao+nao*(iao-1)
                do spin = 1,nspin
                  pij = pmat(jj+jao,ii+iao,spin)
                  sval = -pij*(pot%vao(jj+jao,spin)+pot%vao(ii+iao,spin))
                  dG(:) = dG+sval*dstmp(:,ij)
                end do
                pij = pmat(jj+jao,ii+iao,1)
                hpij = pij*hij
                sval = 2*hpij-2*xmat(jj+jao,ii+iao,1)

                dG(:) = dG+sval*dstmp(:,ij) &
                        +2*hpij*stmp(ij)*dsv &
                        -pij*matmul(ddtmpi(:,:,ij),pot%vdp(:,iat,1)) &
                        -pij*matmul(ddtmpj(:,:,ij),pot%vdp(:,jat,1)) &
                        -pij*matmul(dqtmpi(:,:,ij),pot%vqp(:,iat,1)) &
                        -pij*matmul(dqtmpj(:,:,ij),pot%vqp(:,jat,1))

                dcni = dcni+dhdcni*pmat(jj+jao,ii+iao,1)*stmp(ij)
                dcnj = dcnj+dhdcnj*pmat(jj+jao,ii+iao,1)*stmp(ij)
                dqi = dqi+dhdqi*pmat(jj+jao,ii+iao,1)*stmp(ij)
                dqj = dqj+dhdqj*pmat(jj+jao,ii+iao,1)*stmp(ij)
              end do
            end do
            dEdcn(iat) = dEdcn(iat)+dcni
            dEdcn(jat) = dEdcn(jat)+dcnj
            dEdq_loc(iat) = dEdq_loc(iat)+dqi
            dEdq_loc(jat) = dEdq_loc(jat)+dqj
            gradient(:,iat) = gradient(:,iat)+dG
            gradient(:,jat) = gradient(:,jat)-dG
            sigma(:,:) = sigma+0.5_wp*(spread(vec,1,3)*spread(dG,2,3) &
                                       +spread(dG,1,3)*spread(vec,2,3))

          end do
        end do

      end do
    end do

    !$omp parallel do schedule(runtime) default(none) &
    !$omp& reduction(+:dEdcn, dEdq_loc) &
    !$omp& shared(mol, bas, dsedcn, dsedq, pmat, nspin) &
    !$omp& private(iat, izp, jzp, is, ish, ii, iao, dcni, dhdcni, dqi, dhdqi, spin)
    do iat = 1,mol%nat
      izp = mol%id(iat)
      is = bas%ish_at(iat)
      do ish = 1,bas%nsh_id(izp)
        ii = bas%iao_sh(is+ish)
        dhdcni = dsedcn(is+ish)
        dhdqi = dsedq(is+ish)
        dcni = 0.0_wp
        dqi = 0.0_wp
        do iao = 1,msao(bas%cgto(ish,izp)%ang)
          dcni = dcni+dhdcni*pmat(ii+iao,ii+iao,1)
          dqi = dqi+dhdqi*pmat(ii+iao,ii+iao,1)
        end do
        dEdcn(iat) = dEdcn(iat)+dcni
        dEdq_loc(iat) = dEdq_loc(iat)+dqi
      end do
    end do

    dEdq(:) = dEdq(:)+dEdq_loc(:)

  end subroutine get_hamiltonian_gradient_gfn0

end module tblitex_gfn0_h0
