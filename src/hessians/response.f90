! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> CP density and energy-weighted density responses for nuclear perturbations,
!> which move the overlap metric; the field-engine responses assume dS = 0.
module tblitex_hessian_response
  use mctc_env,only:wp
  use tblite_blas,only:gemm
  use tblitex_hessian_config,only:smear_force_t0
  implicit none
  private

  public :: density_response_r,wdensity_response_r
  public :: smear_occupations,fermi_shift,occtol

  real(wp),parameter :: degtol = 1.0e-8_wp
  !> an orbital below this occupation in both channels carries no response
  real(wp),parameter :: occtol = 1.0e-12_wp

contains

  subroutine density_response_r(coeff,emo,focc,dH,dS,dP,kt,foccb)
    !***********************************************************************
    !* Response dP of P = sum_s sum_p f_sp C_p C_p^T to a Fock dH and a metric
    !* dS. focc/foccb: alpha/beta occupations in [0,1]; kt: smearing width in Eh.
    !***********************************************************************
    real(wp),intent(in) :: coeff(:,:),emo(:),focc(:)
    real(wp),intent(in) :: dH(:,:),dS(:,:)
    real(wp),intent(out) :: dP(:,:)
    real(wp),intent(in),optional :: kt
    real(wp),intent(in),optional :: foccb(:)

    integer :: nao,nact,i,q,is
    real(wp) :: de,deF
    real(wp),allocatable :: htocc(:,:),stocc(:,:),wmocc(:,:),t1(:,:)
    real(wp),allocatable :: z(:,:),w2(:,:),f(:,:),fp(:,:),dep(:)

    !>-- active set is a prefix (f monotone in emo); w2 undoes its double count
    nao = size(coeff,1)
    call smear_occupations(nao,focc,foccb,kt,f,fp)
    nact = count(max(f(:,1),f(:,2)) > occtol)
    if (nact == 0) then
      dP(:,:) = 0.0_wp
      return
    end if

    allocate (t1(nact,nao),htocc(nact,nao),stocc(nact,nao))
    allocate (wmocc(nact,nao),source=0.0_wp)
    call gemm(coeff(:,1:nact),dH,t1,transa='t'); call gemm(t1,coeff,htocc)
    call gemm(coeff(:,1:nact),dS,t1,transa='t'); call gemm(t1,coeff,stocc)

    allocate (dep(nact))
    do i = 1,nact
      dep(i) = htocc(i,i)-emo(i)*stocc(i,i)
    end do

    do is = 1,2
      deF = fermi_shift(fp(1:nact,is),dep)
      do q = 1,nao
        do i = 1,nact
          de = emo(i)-emo(q)
          if (i == q .or. abs(de) < degtol) then
            wmocc(i,q) = wmocc(i,q)+fp(i,is)*(htocc(i,q)-emo(i)*stocc(i,q)) &
               & -f(i,is)*stocc(i,q)
          else
            wmocc(i,q) = wmocc(i,q)+((f(i,is)-f(q,is))*htocc(i,q) &
               & -(f(i,is)*emo(i)-f(q,is)*emo(q))*stocc(i,q))/de
          end if
        end do
      end do
      do i = 1,nact
        wmocc(i,i) = wmocc(i,i)-deF*fp(i,is)
      end do
    end do

    allocate (z(nact,nao),w2(nact,nao))
    call gemm(wmocc,coeff,z,transb='t')
    call gemm(wmocc(:,1:nact),coeff(:,1:nact),w2,transb='t')
    call gemm(coeff(:,1:nact),z,dP)
    call gemm(z,coeff(:,1:nact),dP,transa='t',transb='t',beta=1.0_wp)
    call gemm(coeff(:,1:nact),w2,dP,alpha=-1.0_wp,beta=1.0_wp)

  end subroutine density_response_r

  subroutine wdensity_response_r(coeff,emo,focc,dH,dS,dW,kt,foccb)
    !***********************************************************************
    !* Response dW of W = sum_s sum_p f_sp e_p C_p C_p^T, same conventions as
    !* density_response_r. W is not occ-occ invariant, so all pairs use g = f e.
    !***********************************************************************
    real(wp),intent(in) :: coeff(:,:),emo(:),focc(:)
    real(wp),intent(in) :: dH(:,:),dS(:,:)
    real(wp),intent(out) :: dW(:,:)
    real(wp),intent(in),optional :: kt
    real(wp),intent(in),optional :: foccb(:)

    integer :: nao,nact,i,q,is
    real(wp) :: de,deF,gi,gq
    real(wp),allocatable :: htocc(:,:),stocc(:,:),wmocc(:,:),t1(:,:)
    real(wp),allocatable :: z(:,:),w2(:,:),f(:,:),fp(:,:),dep(:)

    nao = size(coeff,1)
    call smear_occupations(nao,focc,foccb,kt,f,fp)
    nact = count(max(f(:,1),f(:,2)) > occtol)
    if (nact == 0) then
      dW(:,:) = 0.0_wp
      return
    end if

    allocate (t1(nact,nao),htocc(nact,nao),stocc(nact,nao))
    allocate (wmocc(nact,nao),source=0.0_wp)
    call gemm(coeff(:,1:nact),dH,t1,transa='t'); call gemm(t1,coeff,htocc)
    call gemm(coeff(:,1:nact),dS,t1,transa='t'); call gemm(t1,coeff,stocc)

    allocate (dep(nact))
    do i = 1,nact
      dep(i) = htocc(i,i)-emo(i)*stocc(i,i)
    end do

    do is = 1,2
      deF = fermi_shift(fp(1:nact,is),dep)
      do q = 1,nao
        do i = 1,nact
          de = emo(i)-emo(q)
          gi = f(i,is)*emo(i)
          gq = f(q,is)*emo(q)
          if (i == q .or. abs(de) < degtol) then
            wmocc(i,q) = wmocc(i,q) &
               & +(f(i,is)+emo(i)*fp(i,is))*(htocc(i,q)-emo(i)*stocc(i,q)) &
               & -gi*stocc(i,q)
          else
            wmocc(i,q) = wmocc(i,q)+((gi-gq)*htocc(i,q) &
               & -(gi*emo(i)-gq*emo(q))*stocc(i,q))/de
          end if
        end do
      end do
      do i = 1,nact
        wmocc(i,i) = wmocc(i,i)-deF*emo(i)*fp(i,is)
      end do
    end do

    allocate (z(nact,nao),w2(nact,nao))
    call gemm(wmocc,coeff,z,transb='t')
    call gemm(wmocc(:,1:nact),coeff(:,1:nact),w2,transb='t')
    call gemm(coeff(:,1:nact),z,dW)
    call gemm(z,coeff(:,1:nact),dW,transa='t',transb='t',beta=1.0_wp)
    call gemm(coeff(:,1:nact),w2,dW,alpha=-1.0_wp,beta=1.0_wp)

  end subroutine wdensity_response_r

  subroutine smear_occupations(nao,focc,foccb,kt,f,fp)
    !***********************************************************************
    !* Per-channel occupations f(:,1:2) and fp = df/de = -f(1-f)/kT.
    !***********************************************************************
    integer,intent(in) :: nao
    real(wp),intent(in) :: focc(:)
    real(wp),intent(in),optional :: foccb(:)
    real(wp),intent(in),optional :: kt
    real(wp),allocatable,intent(out) :: f(:,:),fp(:,:)

    real(wp) :: ktl

    allocate (f(nao,2),fp(nao,2))
    f(:,1) = focc
    if (present(foccb)) then
      f(:,2) = foccb
    else
      f(:,2) = focc
    end if

    ktl = 0.0_wp
    if (present(kt)) ktl = kt
    if (smear_force_t0) ktl = 0.0_wp
    if (ktl > 0.0_wp) then
      fp(:,:) = -f*(1.0_wp-f)/ktl
    else
      fp(:,:) = 0.0_wp
    end if
  end subroutine smear_occupations

  function fermi_shift(fp,dep) result(deF)
    !***********************************************************************
    !* Fermi-level shift conserving the electron count; dep = Ht_pp - e_p St_pp.
    !***********************************************************************
    real(wp),intent(in) :: fp(:),dep(:)
    real(wp) :: deF

    real(wp) :: sfp

    deF = 0.0_wp
    sfp = sum(fp)
    if (abs(sfp) < 1.0e-14_wp) return
    deF = sum(fp*dep)/sfp
  end function fermi_shift

end module tblitex_hessian_response
