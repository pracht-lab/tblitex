! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Numerical FD-of-gradient reference Hessian and its quality metrics.
module tblitex_hessian_numeric
  use mctc_env,only:wp,error_type
  use mctc_io,only:structure_type
  implicit none
  private

  public :: gradient_provider,hessian_numeric
  public :: hessian_asymmetry,hessian_transl_sumrule,hessian_zero_modes

  !> amu -> electron masses, and Hartree/bohr^2/m_e -> cm^-1
  real(wp),parameter :: amu2au = 1822.888486209_wp
  real(wp),parameter :: au2rcm = 219474.6313705_wp

  abstract interface
    !> Energy and analytic dE/dR (3,nat) at `mol`; rebuilds calculator and wavefunction.
    subroutine gradient_provider(mol,energy,gradient,error)
      import :: structure_type,wp,error_type
      type(structure_type),intent(in) :: mol
      real(wp),intent(out) :: energy
      real(wp),intent(out) :: gradient(:,:)
      type(error_type),allocatable,intent(out) :: error
    end subroutine gradient_provider
  end interface

contains

  subroutine hessian_numeric(mol,provider,hess,error,step,symmetrize)
    !***********************************************************************
    !* Central FD of the analytic gradient. hess is (3*nat,3*nat) in DOF order
    !* (c,A)->3*(A-1)+c, symmetrized unless symmetrize=.false.; step in bohr.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    procedure(gradient_provider) :: provider
    real(wp),intent(out) :: hess(:,:)
    type(error_type),allocatable,intent(out) :: error
    real(wp),intent(in),optional :: step
    logical,intent(in),optional :: symmetrize

    type(structure_type) :: mtmp
    real(wp),allocatable :: gp(:,:),gm(:,:)
    real(wp) :: h,ep,em
    integer :: nat,ndof,iat,ic,ib
    logical :: dosym

    nat = mol%nat
    ndof = 3*nat
    h = 5.0e-3_wp
    if (present(step)) h = step
    dosym = .true.
    if (present(symmetrize)) dosym = symmetrize

    allocate (gp(3,nat),gm(3,nat))

    do iat = 1,nat
      do ic = 1,3
        ib = 3*(iat-1)+ic

        mtmp = mol
        mtmp%xyz(ic,iat) = mol%xyz(ic,iat)+h
        call provider(mtmp,ep,gp,error)
        if (allocated(error)) return

        mtmp = mol
        mtmp%xyz(ic,iat) = mol%xyz(ic,iat)-h
        call provider(mtmp,em,gm,error)
        if (allocated(error)) return

        hess(:,ib) = reshape((gp-gm)/(2.0_wp*h),[ndof])
      end do
    end do

    if (dosym) hess = 0.5_wp*(hess+transpose(hess))

  end subroutine hessian_numeric

  function hessian_asymmetry(hess) result(amax)
    !***********************************************************************
    !* max|H - H^T|. Call on the PRE-symmetrized matrix.
    !***********************************************************************
    real(wp),intent(in) :: hess(:,:)
    real(wp) :: amax
    amax = maxval(abs(hess-transpose(hess)))
  end function hessian_asymmetry

  function hessian_transl_sumrule(hess) result(smax)
    !***********************************************************************
    !* Largest violation of the acoustic sum rule sum_B H((c',A),(c,B)) = 0.
    !***********************************************************************
    real(wp),intent(in) :: hess(:,:)
    real(wp) :: smax
    integer :: ndof,nat,ia,c,iat,ib
    real(wp) :: s

    ndof = size(hess,1)
    nat = ndof/3
    smax = 0.0_wp
    do ia = 1,ndof
      do c = 1,3
        s = 0.0_wp
        do iat = 1,nat
          ib = 3*(iat-1)+c
          s = s+hess(ia,ib)
        end do
        smax = max(smax,abs(s))
      end do
    end do
  end function hessian_transl_sumrule

  subroutine hessian_zero_modes(hess,mol,freq,error)
    !***********************************************************************
    !* All 3N frequencies (cm^-1) of the mass-weighted Hessian, sorted by |freq|,
    !* imaginary as negative; the leading 6 or 5 are trans/rot and must vanish.
    !***********************************************************************
    real(wp),intent(in) :: hess(:,:)
    type(structure_type),intent(in) :: mol
    real(wp),allocatable,intent(out) :: freq(:)
    type(error_type),allocatable,intent(out) :: error

    real(wp),allocatable :: fmw(:,:),eval(:),mem(:)
    integer :: nat,ndof,iat,ic,ib,jb,i
    integer,allocatable :: idx(:)

    nat = mol%nat
    ndof = 3*nat
    allocate (fmw(ndof,ndof),eval(ndof),mem(ndof),freq(ndof))

    do iat = 1,nat
      do ic = 1,3
        ib = 3*(iat-1)+ic
        mem(ib) = atomic_weight(mol%num(mol%id(iat)))*amu2au
      end do
    end do

    do jb = 1,ndof
      do ib = 1,ndof
        fmw(ib,jb) = hess(ib,jb)/sqrt(mem(ib)*mem(jb))
      end do
    end do

    call symeig(fmw,eval,error)
    if (allocated(error)) return

    do i = 1,ndof
      freq(i) = sign(sqrt(abs(eval(i))),eval(i))*au2rcm
    end do

    allocate (idx(ndof))
    idx = argsort_abs(freq)
    freq = freq(idx)

  end subroutine hessian_zero_modes

  subroutine symeig(a,w,error)
    !***********************************************************************
    !* Symmetric eigenvalues, in-place eigenvectors, via LAPACK dsyev.
    !***********************************************************************
    real(wp),intent(inout) :: a(:,:)
    real(wp),intent(out) :: w(:)
    type(error_type),allocatable,intent(out) :: error

    integer :: n,lwork,info
    real(wp) :: wq(1)
    real(wp),allocatable :: work(:)
    external :: dsyev

    n = size(a,1)
    call dsyev('V','U',n,a,n,w,wq,-1,info)
    lwork = max(1,nint(wq(1)))
    allocate (work(lwork))
    call dsyev('V','U',n,a,n,w,work,lwork,info)
    if (info /= 0) then
      block
        use mctc_env,only:fatal_error
        call fatal_error(error,"dsyev failed in hessian_zero_modes")
      end block
    end if
  end subroutine symeig

  function argsort_abs(x) result(idx)
    !***********************************************************************
    !* Indices sorting x by ascending |x|; insertion sort, arrays are 3N.
    !***********************************************************************
    real(wp),intent(in) :: x(:)
    integer,allocatable :: idx(:)
    integer :: n,i,j,k

    n = size(x)
    allocate (idx(n))
    idx = [(i,i=1,n)]
    do i = 2,n
      k = idx(i)
      j = i-1
      do while (j >= 1)
        if (abs(x(idx(j))) <= abs(x(k))) exit
        idx(j+1) = idx(j)
        j = j-1
      end do
      idx(j+1) = k
    end do
  end function argsort_abs

  pure function atomic_weight(z) result(m)
    !***********************************************************************
    !* Standard atomic weight in amu, Z = 1..118 (IUPAC 2021, most-stable
    !* isotope where no standard weight exists).
    !***********************************************************************
    integer,intent(in) :: z
    real(wp) :: m
    real(wp),parameter :: w(118) = [ &
       &   1.008_wp,   4.0026_wp,  6.94_wp,    9.0122_wp, 10.81_wp,   12.011_wp, &
       &  14.007_wp,  15.999_wp,  18.998_wp,  20.180_wp, 22.990_wp,  24.305_wp, &
       &  26.982_wp,  28.085_wp,  30.974_wp,  32.06_wp,  35.45_wp,   39.948_wp, &
       &  39.098_wp,  40.078_wp,  44.956_wp,  47.867_wp, 50.942_wp,  51.996_wp, &
       &  54.938_wp,  55.845_wp,  58.933_wp,  58.693_wp, 63.546_wp,  65.38_wp,  &
       &  69.723_wp,  72.630_wp,  74.922_wp,  78.971_wp, 79.904_wp,  83.798_wp, &
       &  85.468_wp,  87.62_wp,   88.906_wp,  91.224_wp, 92.906_wp,  95.95_wp,  &
       &  97.0_wp,   101.07_wp,  102.91_wp,  106.42_wp, 107.87_wp,  112.41_wp, &
       & 114.82_wp,  118.71_wp,  121.76_wp,  127.60_wp, 126.90_wp,  131.29_wp, &
       & 132.91_wp,  137.33_wp,  138.91_wp,  140.12_wp, 140.91_wp,  144.24_wp, &
       & 145.0_wp,   150.36_wp,  151.96_wp,  157.25_wp, 158.93_wp,  162.50_wp, &
       & 164.93_wp,  167.26_wp,  168.93_wp,  173.05_wp, 174.97_wp,  178.49_wp, &
       & 180.95_wp,  183.84_wp,  186.21_wp,  190.23_wp, 192.22_wp,  195.08_wp, &
       & 196.97_wp,  200.59_wp,  204.38_wp,  207.2_wp,  208.98_wp,  209.0_wp,  &
       & 210.0_wp,   222.0_wp,   223.0_wp,   226.0_wp,  227.0_wp,   232.04_wp, &
       & 231.04_wp,  238.03_wp,  237.0_wp,   244.0_wp,  243.0_wp,   247.0_wp,  &
       & 247.0_wp,   251.0_wp,   252.0_wp,   257.0_wp,  258.0_wp,   259.0_wp,  &
       & 262.0_wp,   267.0_wp,   270.0_wp,   269.0_wp,  270.0_wp,   270.0_wp,  &
       & 278.0_wp,   281.0_wp,   281.0_wp,   285.0_wp,  286.0_wp,   289.0_wp,  &
       & 289.0_wp,   293.0_wp,   293.0_wp,   294.0_wp]
    if (z >= 1 .and. z <= 118) then
      m = w(z)
    else
      m = 1.0_wp
    end if
  end function atomic_weight

end module tblitex_hessian_numeric
