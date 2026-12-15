! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Unit tests for the excited-state multipole layer: second-moment packing,
!> parity of the harvested AES and charge-charge channels, and moment gauge.
module test_excited
  use mctc_env,only:wp
  use mctc_env_testing,only:new_unittest,unittest_type,error_type,check, &
     & test_failed
  use mctc_io,only:structure_type,new
  use mstore,only:get_structure
  use tblite_basis_type,only:basis_type
  use tblite_container,only:container_cache
  use tblite_context_type,only:context_type
  use tblite_integral_native_integrals,only:multipole_cgto,msao
  use tblite_wavefunction_type,only:wavefunction_type,new_wavefunction
  use tblite_xtb_calculator,only:xtb_calculator
  use tblite_xtb_gfn1,only:new_gfn1_calculator
  use tblite_xtb_gfn2,only:new_gfn2_calculator
  use tblite_xtb_singlepoint,only:xtb_singlepoint
  use tblite_ceh_ceh,only:new_ceh_calculator
  use tblite_ceh_singlepoint,only:ceh_singlepoint
  use tblitex_excited_aes,only:get_aes_channels,has_aes_channels
  use tblitex_excited_charge,only:get_charge_kernel,has_charge_kernel
  use tblitex_excited_integrals,only:get_ao_multipole_integrals,to_ket_atom_gauge
  use tblitex_excited_moments,only:nmom_monopole,nmom_dipole,nmom_full, &
     & nquad_packed,quad_alpha,quad_beta,quad_weight,quad_index,quad_unpack
  implicit none
  private

  public :: collect_excited

  real(wp),parameter :: kt = 300.0_wp*3.166808578545117e-06_wp

  !> Parity bar on the atom-resolved AES energy. Agreement is at round-off,
  !> 1e-18 Eh; the bar sits far above so no BLAS change can redden the suite.
  real(wp),parameter :: thr_aes = 1.0e-10_wp

  !> Same bar for the isotropic second-order energy; symv sums in another order.
  real(wp),parameter :: thr_qq = 1.0e-10_wp

  !> Bar on the AO moment gauge identities: exact algebra, observed at 1e-14.
  real(wp),parameter :: thr_ints = 1.0e-12_wp

  !> Packed second-moment component maps, tblite order xx, xy, yy, xz, yz, zz
  integer,parameter :: cmap(6) = [1,1,2,1,2,3]
  integer,parameter :: dmap(6) = [1,2,2,3,3,3]

  !> Water in Bohr. The sharpest discriminator of the charge-dipole index
  !> order: the sqrt(CN) scaling on the dipole index makes amat_sd asymmetric.
  integer,parameter :: h2o_num(3) = [8,1,1]
  real(wp),parameter :: h2o_xyz(3,3) = reshape([ &
     &  0.00000000_wp, 0.00000000_wp, 0.00000000_wp, &
     &  1.43052360_wp, 1.10737802_wp, 0.00000000_wp, &
     & -1.43052360_wp, 1.10737802_wp, 0.00000000_wp], &
     & shape(h2o_xyz))

  !> Titanium tetrachloride, tetrahedral, r(Ti-Cl) = 2.17 A, in Bohr; mstore
  !> carries no transition metal, so the d-block case is given here.
  integer,parameter :: ticl4_num(5) = [22,17,17,17,17]
  real(wp),parameter :: ticl4_d = 2.367551_wp
  real(wp),parameter :: ticl4_xyz(3,5) = reshape([ &
     &  0.0_wp, 0.0_wp, 0.0_wp, &
     &  ticl4_d, ticl4_d, ticl4_d, &
     &  ticl4_d,-ticl4_d,-ticl4_d, &
     & -ticl4_d, ticl4_d,-ticl4_d, &
     & -ticl4_d,-ticl4_d, ticl4_d], &
     & shape(ticl4_xyz))

contains

  subroutine collect_excited(testsuite)
    type(unittest_type),allocatable,intent(out) :: testsuite(:)
    testsuite = [ &
       & new_unittest("quad-packing-roundtrip",test_quad_packing), &
       & new_unittest("quad-weights",test_quad_weights), &
       & new_unittest("moment-channel-counts",test_moment_counts), &
       & new_unittest("aes-parity-gfn2-water",test_aes_gfn2_water), &
       & new_unittest("aes-parity-gfn2-ticl4",test_aes_gfn2_ticl4), &
       & new_unittest("aes-parity-detects-transposed-sd",test_aes_transposed), &
       & new_unittest("charge-kernel-bookkeeping",test_qq_bookkeeping), &
       & new_unittest("charge-kernel-ao-map",test_qq_ao_map), &
       & new_unittest("charge-parity-gfn1-water",test_qq_gfn1_water), &
       & new_unittest("charge-parity-gfn2-ticl4",test_qq_gfn2_ticl4), &
       & new_unittest("charge-parity-ceh-glycine",test_qq_ceh_glycine), &
       & new_unittest("charge-parity-detects-shuffled-offset",test_qq_shuffled), &
       & new_unittest("ao-moments-origin-shift",test_ints_origin_shift), &
       & new_unittest("ao-moments-translation",test_ints_translation), &
       & new_unittest("ao-moments-vs-tblite-gfn2",test_ints_vs_tblite_gfn2), &
       & new_unittest("ao-moments-symmetry-and-trace",test_ints_symmetry)]
  end subroutine collect_excited

  subroutine test_quad_packing(error)
    !***********************************************************************
    !* quad_index is a symmetric bijection onto 1..6, inverted by quad_unpack.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    integer :: alpha,beta,ij,a,b
    integer :: hits(nquad_packed)

    hits(:) = 0

    do beta = 1,3
      do alpha = 1,3
        ij = quad_index(alpha,beta)
        call check(error,ij >= 1 .and. ij <= nquad_packed)
        if (allocated(error)) return
        call check(error,ij,quad_index(beta,alpha))
        if (allocated(error)) return
        if (alpha <= beta) hits(ij) = hits(ij) + 1
      end do
    end do

    do ij = 1,nquad_packed
      call check(error,hits(ij),1)
      if (allocated(error)) return
    end do

    do ij = 1,nquad_packed
      call quad_unpack(ij,a,b)
      call check(error,a,quad_alpha(ij))
      if (allocated(error)) return
      call check(error,b,quad_beta(ij))
      if (allocated(error)) return
      call check(error,a <= b)
      if (allocated(error)) return
      call check(error,quad_index(a,b),ij)
      if (allocated(error)) return
    end do

  end subroutine test_quad_packing

  subroutine test_quad_weights(error)
    !***********************************************************************
    !* The off-diagonal multiplicities restore the full 3x3 double contraction.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    integer :: alpha,beta,ij
    real(wp) :: amat(3,3),bmat(3,3),full,packed
    real(wp),parameter :: thr = 1.0e-14_wp

    call random_number(amat)
    call random_number(bmat)
    amat = 0.5_wp*(amat + transpose(amat))
    bmat = 0.5_wp*(bmat + transpose(bmat))

    full = 0.0_wp
    do beta = 1,3
      do alpha = 1,3
        full = full + amat(alpha,beta)*bmat(alpha,beta)
      end do
    end do

    packed = 0.0_wp
    do ij = 1,nquad_packed
      packed = packed + quad_weight(ij) &
         & *amat(quad_alpha(ij),quad_beta(ij))*bmat(quad_alpha(ij),quad_beta(ij))
    end do

    call check(error,packed,full,thr=thr)
    if (allocated(error)) then
      call test_failed(error,"Packed double contraction does not match the full one")
      return
    end if

  end subroutine test_quad_weights

  subroutine test_moment_counts(error)
    !***********************************************************************
    !* The truncation levels count 1, 1+3 and 1+3+6 channels per atom.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    call check(error,nmom_monopole,1)
    if (allocated(error)) return
    call check(error,nmom_dipole,nmom_monopole + 3)
    if (allocated(error)) return
    call check(error,nmom_full,nmom_dipole + nquad_packed)
    if (allocated(error)) return

  end subroutine test_moment_counts

  subroutine test_aes_gfn2_water(error)
    !***********************************************************************
    !* Water: AES channel parity against tblite's own GFN2 AES energy.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call new(mol,h2o_num,h2o_xyz)
    call check_aes_parity(mol,"gfn2","water",error)

  end subroutine test_aes_gfn2_water

  subroutine test_aes_gfn2_ticl4(error)
    !***********************************************************************
    !* TiCl4: AES parity on the d-block, over the CN branch of the radii.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call new(mol,ticl4_num,ticl4_xyz)
    call check_aes_parity(mol,"gfn2","TiCl4",error)

  end subroutine test_aes_gfn2_ticl4

  subroutine test_aes_transposed(error)
    !***********************************************************************
    !* Transposing the atom indices of amat_sd must break the AES energy. Run on
    !* water: on a homonuclear system amat_sd is symmetric and the swap passes.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp) :: dev

    call new(mol,h2o_num,h2o_xyz)
    call aes_parity_deviation(mol,"gfn2",dev,error,swap_sd=.true.)
    if (allocated(error)) return

    if (dev <= thr_aes) then
      call test_failed(error,"Transposing amat_sd left the AES energy intact; "// &
         & "the parity test cannot see the charge-dipole index order")
      print '("  deviation with transposed amat_sd:",es14.6)',dev
    end if

  end subroutine test_aes_transposed

  subroutine check_aes_parity(mol,method,label,error)
    !***********************************************************************
    !* Run the AES parity check and fail with a readable message.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: method,label
    type(error_type),allocatable,intent(out) :: error

    real(wp) :: dev

    call aes_parity_deviation(mol,method,dev,error)
    if (allocated(error)) return

    if (dev > thr_aes) then
      call test_failed(error,"AES channel contraction does not reproduce the "// &
         & "tblite AES energy for "//label//" / "//method)
      print '("  max atom-resolved deviation:",es14.6," Eh")',dev
    end if

  end subroutine check_aes_parity

  subroutine aes_parity_deviation(mol,method,dev,error,swap_sd)
    !***********************************************************************
    !* dev = max_A |E_A(here) - E_A(tblite)| between an independent contraction
    !* of the three harvested channels and damped_multipole%get_energy_aes.
    !* Fails on a non-zero on-site block; swap_sd transposes amat_sd first.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: method
    real(wp),intent(out) :: dev
    type(error_type),allocatable,intent(out) :: error
    logical,intent(in),optional :: swap_sd

    type(context_type) :: ctx
    type(xtb_calculator) :: calc
    type(wavefunction_type) :: wfn
    type(container_cache) :: ccache
    real(wp),allocatable :: amat_sd(:,:,:),amat_dd(:,:,:,:),amat_sq(:,:,:)
    real(wp),allocatable :: swp(:,:,:)
    real(wp),allocatable :: eref(:),ehere(:)
    real(wp) :: energy,onsite
    integer :: nat,iat,jat

    dev = 0.0_wp
    nat = mol%nat

    select case (method)
    case ("gfn2")
      call new_gfn2_calculator(calc,mol,error)
    case default
      call test_failed(error,"Unknown method "//method)
    end select
    if (allocated(error)) return

    if (.not.has_aes_channels(calc)) then
      call test_failed(error,"Calculator for "//method//" reports no AES channels")
      return
    end if

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    call xtb_singlepoint(ctx,mol,calc,wfn,1.0e-9_wp,energy,verbosity=0)
    if (ctx%failed()) then
      call test_failed(error,"Single point did not converge for "//method)
      return
    end if

    allocate (eref(nat),ehere(nat),source=0.0_wp)
    call calc%coulomb%update(mol,ccache)
    call calc%coulomb%aes2%get_energy_aes(mol,ccache,wfn,eref)

    call get_aes_channels(calc,mol,amat_sd,amat_dd,amat_sq,error)
    if (allocated(error)) return

    !>-- no on-site anisotropy: get_multipole_matrix_0d skips iat == jat
    onsite = 0.0_wp
    do iat = 1,nat
      onsite = max(onsite,maxval(abs(amat_sd(:,iat,iat))))
      onsite = max(onsite,maxval(abs(amat_sq(:,iat,iat))))
      onsite = max(onsite,maxval(abs(amat_dd(:,iat,:,iat))))
    end do
    if (onsite /= 0.0_wp) then
      call test_failed(error,"AES channels carry a non-zero on-site block")
      print '("  max on-site element:",es14.6)',onsite
      return
    end if

    if (present(swap_sd)) then
      if (swap_sd) then
        allocate (swp(3,nat,nat))
        do iat = 1,nat
          do jat = 1,nat
            swp(:,jat,iat) = amat_sd(:,iat,jat)
          end do
        end do
        call move_alloc(swp,amat_sd)
      end if
    end if

    call contract_aes(wfn%qat(:,1),wfn%dpat(:,:,1),wfn%qpat(:,:,1), &
       & amat_sd,amat_dd,amat_sq,ehere)

    dev = maxval(abs(ehere - eref))

  end subroutine aes_parity_deviation

  pure subroutine contract_aes(qat,dpat,qpat,amat_sd,amat_dd,amat_sq, &
     & energies)
    !***********************************************************************
    !* Atom-resolved AES energy from the channels and moments, reproducing
    !* damped_multipole%get_energy_aes without its code. A global factor one
    !* half, since get_multipole_matrix_0d fills every ordered pair A /= B; an
    !* extra one third on qq; no off-diagonal weight on the packed second
    !* moments, which carry it already. amat_sd(:,B,A) is dipole B, charge A.
    !***********************************************************************
    real(wp),intent(in) :: qat(:),dpat(:,:),qpat(:,:)
    real(wp),intent(in) :: amat_sd(:,:,:),amat_dd(:,:,:,:),amat_sq(:,:,:)
    real(wp),intent(out) :: energies(:)

    integer :: nat,iat,jat,a,b,k,l
    real(wp) :: e01,e11,e02,e12,e22,s

    nat = size(qat)

    do iat = 1,nat
      e01 = 0.0_wp
      e11 = 0.0_wp
      e02 = 0.0_wp
      e12 = 0.0_wp
      e22 = 0.0_wp
      do jat = 1,nat

        !>-- charge-dipole, charge here against dipole there and back
        s = 0.0_wp
        do a = 1,3
          s = s + amat_sd(a,jat,iat)*dpat(a,jat)
        end do
        e01 = e01 + s*qat(iat)
        s = 0.0_wp
        do a = 1,3
          s = s + dpat(a,iat)*amat_sd(a,iat,jat)*qat(jat)
        end do
        e01 = e01 + s

        !>-- dipole-dipole, counted once
        do b = 1,3
          do a = 1,3
            e11 = e11 + dpat(a,iat)*amat_dd(a,iat,b,jat)*dpat(b,jat)
          end do
        end do

        !>-- charge-quadrupole, both orientations
        s = 0.0_wp
        do k = 1,6
          s = s + amat_sq(k,jat,iat)*qpat(k,jat)
        end do
        e02 = e02 + s*qat(iat)
        s = 0.0_wp
        do k = 1,6
          s = s + qpat(k,iat)*amat_sq(k,iat,jat)*qat(jat)
        end do
        e02 = e02 + s

        !>-- dipole-quadrupole: no such channel is harvested, nothing accumulates
        do k = 1,6
          do a = 1,3
          end do
        end do

        !>-- quadrupole-quadrupole, likewise empty
        do l = 1,6
          do k = 1,6
          end do
        end do

      end do
      energies(iat) = 0.5_wp*(e01 + e11 + e02 + e12 + e22/3.0_wp)
    end do

  end subroutine contract_aes

  subroutine test_qq_bookkeeping(error)
    !***********************************************************************
    !* Shell bookkeeping of the charge-charge kernel on glycine: on GFN2 it must
    !* agree with the basis, on CEH it degenerates to nshell = 1, offset = iat - 1.
    !* Unlike the AES channels this matrix has a non-zero on-site block.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    real(wp),allocatable :: amat(:,:)
    integer,allocatable :: nshell(:),offset(:)
    logical :: shell_resolved
    integer :: iat,ii,ish,jsh,nat,ndim
    real(wp) :: onsite

    call get_structure(mol,"Amino20x4","GLY_xab")
    nat = mol%nat

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    call check(error,has_charge_kernel(calc))
    if (allocated(error)) return

    call get_charge_kernel(calc,mol,amat,nshell,offset,error, &
       & shell_resolved=shell_resolved)
    if (allocated(error)) return

    call check(error,shell_resolved)
    if (allocated(error)) return
    ndim = sum(nshell)
    call check(error,ndim,calc%bas%nsh)
    if (allocated(error)) return
    call check(error,size(amat,1),ndim)
    if (allocated(error)) return
    call check(error,size(amat,2),ndim)
    if (allocated(error)) return
    call check(error,size(nshell),nat)
    if (allocated(error)) return
    call check(error,size(offset),nat)
    if (allocated(error)) return

    do iat = 1,nat
      call check(error,nshell(iat),calc%bas%nsh_at(iat))
      if (allocated(error)) return
      call check(error,offset(iat),calc%bas%ish_at(iat))
      if (allocated(error)) return
      if (iat == 1) then
        call check(error,offset(iat),0)
      else
        call check(error,offset(iat),offset(iat-1) + nshell(iat-1))
      end if
      if (allocated(error)) return
    end do

    call check(error,maxval(nshell) > 1)
    if (allocated(error)) return

    call check(error,maxval(abs(amat - transpose(amat))),0.0_wp,thr=0.0_wp)
    if (allocated(error)) return

    onsite = 0.0_wp
    do iat = 1,nat
      ii = offset(iat)
      do ish = 1,nshell(iat)
        do jsh = 1,nshell(iat)
          onsite = max(onsite,abs(amat(ii+ish,ii+jsh)))
        end do
      end do
    end do
    if (onsite <= 0.0_wp) then
      call test_failed(error,"Charge kernel has a vanishing on-site block; the "// &
         & "shell hardness has gone missing")
      return
    end if

    deallocate (amat,nshell,offset)
    call new_ceh_calculator(calc,mol,error)
    if (allocated(error)) return
    call check(error,has_charge_kernel(calc))
    if (allocated(error)) return

    call get_charge_kernel(calc,mol,amat,nshell,offset,error, &
       & shell_resolved=shell_resolved)
    if (allocated(error)) return

    call check(error,.not.shell_resolved)
    if (allocated(error)) return
    call check(error,sum(nshell),nat)
    if (allocated(error)) return
    call check(error,size(amat,1),nat)
    if (allocated(error)) return
    do iat = 1,nat
      call check(error,nshell(iat),1)
      if (allocated(error)) return
      call check(error,offset(iat),iat-1)
      if (allocated(error)) return
    end do

  end subroutine test_qq_bookkeeping

  subroutine test_qq_ao_map(error)
    !***********************************************************************
    !* The AO-level map beside the charge-charge kernel: which kernel row a basis
    !* function feeds its charge to. Asserts structure and resolution on GFN2 and
    !* CEH, and that the map addresses this matrix: off site the kernel stays
    !* below 1/R, on site it is undamped, so a one-shell shift breaks the bound.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    real(wp),allocatable :: amat(:,:)
    integer,allocatable :: nshell(:),offset(:),ao2idx(:),idx2at(:)
    integer,allocatable :: shifted(:)
    logical :: shell_resolved
    integer :: iat,ish,k,nat,ndim,last,ii
    integer,allocatable :: nao_idx(:)

    call get_structure(mol,"Amino20x4","GLY_xab")
    nat = mol%nat

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    call get_charge_kernel(calc,mol,amat,nshell,offset,error, &
       & shell_resolved=shell_resolved,ao2idx=ao2idx,idx2at=idx2at)
    if (allocated(error)) return

    ndim = sum(nshell)
    call check(error,shell_resolved)
    if (allocated(error)) return
    call check(error,size(ao2idx),calc%bas%nao)
    if (allocated(error)) return
    call check(error,size(idx2at),ndim)
    if (allocated(error)) return

    if (ndim <= nat) then
      call test_failed(error,"The charge kernel is not finer than the "// &
         & "atomic partition; the shell path is not being exercised")
      return
    end if

    last = 0
    do ish = 1,ndim
      if (idx2at(ish) < last.or.idx2at(ish) > last+1) then
        call test_failed(error,"idx2at is not non-decreasing and gapless")
        return
      end if
      last = max(last,idx2at(ish))
    end do
    call check(error,last,nat)
    if (allocated(error)) return

    do iat = 1,nat
      call check(error,count(idx2at == iat),nshell(iat))
      if (allocated(error)) return
      do ish = 1,nshell(iat)
        call check(error,idx2at(offset(iat)+ish),iat)
        if (allocated(error)) return
      end do
    end do

    do k = 1,calc%bas%nao
      if (ao2idx(k) < 1.or.ao2idx(k) > ndim) then
        call test_failed(error,"ao2idx out of range")
        return
      end if
      call check(error,idx2at(ao2idx(k)),calc%bas%ao2at(k))
      if (allocated(error)) return
    end do

    allocate (nao_idx(ndim),source=0)
    do k = 1,calc%bas%nao
      nao_idx(ao2idx(k)) = nao_idx(ao2idx(k))+1
    end do
    do ish = 1,ndim
      call check(error,nao_idx(ish),calc%bas%nao_sh(ish))
      if (allocated(error)) return
    end do

    if (.not.offsite_below_coulomb(mol,amat,idx2at)) then
      call test_failed(error,"An off-site entry of the charge kernel exceeds "// &
         & "1/R for the atom pair its map claims; the map does not address "// &
         & "this matrix")
      return
    end if

    !>-- a map shifted by one shell must break the bound
    shifted = [idx2at(2:ndim),idx2at(ndim)]
    if (offsite_below_coulomb(mol,amat,shifted)) then
      call test_failed(error,"Shifting the shell-to-atom map by one left the "// &
         & "1/R bound intact; the check cannot see a misaligned map")
      return
    end if

    !>-- atom-resolved container: idx2at degenerates to the identity
    deallocate (amat,nshell,offset,ao2idx,idx2at)
    call new_ceh_calculator(calc,mol,error)
    if (allocated(error)) return
    call get_charge_kernel(calc,mol,amat,nshell,offset,error, &
       & shell_resolved=shell_resolved,ao2idx=ao2idx,idx2at=idx2at)
    if (allocated(error)) return

    call check(error,.not.shell_resolved)
    if (allocated(error)) return
    call check(error,size(idx2at),nat)
    if (allocated(error)) return
    call check(error,size(ao2idx),calc%bas%nao)
    if (allocated(error)) return
    do ii = 1,nat
      call check(error,idx2at(ii),ii)
      if (allocated(error)) return
    end do
    do k = 1,calc%bas%nao
      call check(error,ao2idx(k),calc%bas%ao2at(k))
      if (allocated(error)) return
    end do
    if (.not.offsite_below_coulomb(mol,amat,idx2at)) then
      call test_failed(error,"The atom-resolved kernel violates the 1/R bound")
      return
    end if

  end subroutine test_qq_ao_map

  logical function offsite_below_coulomb(mol,amat,idx2at) result(ok)
    !***********************************************************************
    !* Whether every off-site entry stays below the bare Coulomb interaction of
    !* the atom pair its map assigns it to, as any Mataga-Nishimoto form does.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: amat(:,:)
    integer,intent(in) :: idx2at(:)
    integer :: i,j
    real(wp) :: r

    ok = .true.
    do j = 1,size(idx2at)
      do i = 1,size(idx2at)
        if (idx2at(i) == idx2at(j)) cycle
        r = norm2(mol%xyz(:,idx2at(i))-mol%xyz(:,idx2at(j)))
        if (amat(i,j) > 1.0_wp/r) then
          ok = .false.
          return
        end if
      end do
    end do

  end function offsite_below_coulomb

  subroutine test_qq_gfn1_water(error)
    !***********************************************************************
    !* Water: charge-kernel parity on GFN1, the same container class but with
    !* no CN dependence, damping or reference shell charges.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call new(mol,h2o_num,h2o_xyz)
    call check_qq_parity(mol,"gfn1","water",error)

  end subroutine test_qq_gfn1_water

  subroutine test_qq_gfn2_ticl4(error)
    !***********************************************************************
    !* TiCl4: charge-kernel parity where the shell offsets are not a stride.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call new(mol,ticl4_num,ticl4_xyz)
    call check_qq_parity(mol,"gfn2","TiCl4",error)

  end subroutine test_qq_gfn2_ticl4

  subroutine test_qq_ceh_glycine(error)
    !***********************************************************************
    !* Glycine on CEH, the only atom-resolved case: its kernel is (nat,nat)
    !* and contracts against wfn%qat instead of wfn%qsh.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call get_structure(mol,"Amino20x4","GLY_xab")
    call check_qq_parity(mol,"ceh","glycine",error)

  end subroutine test_qq_ceh_glycine

  subroutine test_qq_shuffled(error)
    !***********************************************************************
    !* A reversed offset array must break the charge parity; transposing the
    !* symmetric kernel would prove nothing. On water no symmetry absorbs it.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol
    real(wp) :: dev

    call new(mol,h2o_num,h2o_xyz)
    call qq_parity_deviation(mol,"gfn2",dev,error,shuffle=.true.)
    if (allocated(error)) return

    if (dev <= thr_qq) then
      call test_failed(error,"Permuting the shell offsets left the second-order "// &
         & "energy intact; the parity test cannot see the shell-to-atom map")
      print '("  deviation with permuted offsets:",es14.6)',dev
    end if

  end subroutine test_qq_shuffled

  subroutine check_qq_parity(mol,method,label,error)
    !***********************************************************************
    !* Run the charge-charge parity check and fail with a readable message.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: method,label
    type(error_type),allocatable,intent(out) :: error

    real(wp) :: dev

    call qq_parity_deviation(mol,method,dev,error)
    if (allocated(error)) return

    if (dev > thr_qq) then
      call test_failed(error,"Charge kernel contraction does not reproduce the "// &
         & "tblite second-order energy for "//label//" / "//method)
      print '("  max atom-resolved deviation:",es14.6," Eh")',dev
    end if

  end subroutine check_qq_parity

  subroutine qq_parity_deviation(mol,method,dev,error,shuffle)
    !***********************************************************************
    !* Largest atom-resolved disagreement between tblite's isotropic
    !* second-order energy and an independent contraction of the kernel. The
    !* reference is get_energy on the es2 container alone: tb_coulomb's would
    !* fold in the onsite higher orders and the anisotropic container.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: method
    real(wp),intent(out) :: dev
    type(error_type),allocatable,intent(out) :: error
    logical,intent(in),optional :: shuffle

    type(context_type) :: ctx
    type(xtb_calculator) :: calc
    type(wavefunction_type) :: wfn
    type(container_cache) :: ccache
    real(wp),allocatable :: amat(:,:),qvec(:)
    real(wp),allocatable :: eref(:),ehere(:)
    integer,allocatable :: nshell(:),offset(:),use_offset(:)
    logical :: shell_resolved,is_ceh
    real(wp) :: energy
    integer :: nat,ndim,iat

    dev = 0.0_wp
    nat = mol%nat
    is_ceh = method == "ceh"

    select case (method)
    case ("gfn2")
      call new_gfn2_calculator(calc,mol,error)
    case ("gfn1")
      call new_gfn1_calculator(calc,mol,error)
    case ("ceh")
      call new_ceh_calculator(calc,mol,error)
    case default
      call test_failed(error,"Unknown method "//method)
    end select
    if (allocated(error)) return

    if (.not.has_charge_kernel(calc)) then
      call test_failed(error,"Calculator for "//method//" reports no charge kernel")
      return
    end if

    call new_wavefunction(wfn,mol%nat,calc%bas%nsh,calc%bas%nao,1,kt)
    if (is_ceh) then
      call ceh_singlepoint(ctx,calc,mol,wfn,1.0e-9_wp,verbosity=0)
    else
      call xtb_singlepoint(ctx,mol,calc,wfn,1.0e-9_wp,energy,verbosity=0)
    end if
    if (ctx%failed()) then
      call test_failed(error,"Single point did not converge for "//method)
      return
    end if

    allocate (eref(nat),ehere(nat),source=0.0_wp)
    call calc%coulomb%update(mol,ccache)
    call calc%coulomb%es2%get_energy(mol,ccache,wfn,eref)

    call get_charge_kernel(calc,mol,amat,nshell,offset,error, &
       & shell_resolved=shell_resolved)
    if (allocated(error)) return

    ndim = sum(nshell)

    if (shell_resolved) then
      qvec = wfn%qsh(1:ndim,1)
    else
      qvec = wfn%qat(1:ndim,1)
    end if

    allocate (use_offset(nat))
    use_offset(:) = offset
    if (present(shuffle)) then
      if (shuffle) then
        do iat = 1,nat
          use_offset(iat) = ndim - offset(iat) - nshell(iat)
        end do
      end if
    end if

    call contract_charge(nshell,use_offset,amat,qvec,ehere)

    dev = maxval(abs(ehere - eref))

  end subroutine qq_parity_deviation

  pure subroutine contract_charge(nshell,offset,amat,qvec,energies)
    !***********************************************************************
    !* Atom-resolved isotropic second-order energy from the kernel and the
    !* converged charges, reproducing coulomb_charge_type%get_energy without
    !* its code. One half of the full double sum over all index pairs, on-site
    !* block included; offset is zero-based. The reference reads only the upper
    !* triangle (symv defaults to 'u'), so the symmetry is under test here too.
    !***********************************************************************
    integer,intent(in) :: nshell(:),offset(:)
    real(wp),intent(in) :: amat(:,:),qvec(:)
    real(wp),intent(out) :: energies(:)

    integer :: nat,ndim,iat,jat,ii,jj,ish,jsh,kdx
    real(wp) :: s,tmp

    nat = size(nshell)
    ndim = size(qvec)

    do iat = 1,nat
      ii = offset(iat)

      s = 0.0_wp
      do ish = 1,nshell(iat)
        tmp = 0.0_wp
        do kdx = 1,ndim
          tmp = tmp + amat(ii+ish,kdx)*qvec(kdx)
        end do
        s = s + 0.5_wp*tmp*qvec(ii+ish)
      end do

      energies(iat) = s
    end do

  end subroutine contract_charge

  subroutine test_ints_origin_shift(error)
    !***********************************************************************
    !* Moving the gauge origin from O to O + t must map, exactly,
    !*   D -> D - t S,   Q -> Q - t (x) D - D (x) t + t (x) t S.
    !* On TiCl4, s, p and d shells, along no symmetry element of the molecule.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    real(wp),allocatable :: s0(:,:),d0(:,:,:),q0(:,:,:)
    real(wp),allocatable :: st(:,:),dt(:,:,:),qt(:,:,:)
    real(wp) :: devd,devq,ref
    integer :: nao,iao,jao,c,a,b
    real(wp),parameter :: org(3) = 0.0_wp
    real(wp),parameter :: t(3) = [0.7_wp,-1.3_wp,2.1_wp]

    call new(mol,ticl4_num,ticl4_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nao = calc%bas%nao

    call get_ao_multipole_integrals(mol,calc%bas,org,s0,d0,q0,error)
    if (allocated(error)) return
    call get_ao_multipole_integrals(mol,calc%bas,org+t,st,dt,qt,error)
    if (allocated(error)) return

    devd = 0.0_wp
    devq = 0.0_wp
    do jao = 1,nao
      do iao = 1,nao
        do c = 1,3
          ref = d0(c,iao,jao)-t(c)*s0(iao,jao)
          devd = max(devd,abs(dt(c,iao,jao)-ref))
        end do
        do c = 1,6
          a = cmap(c)
          b = dmap(c)
          ref = q0(c,iao,jao)-t(a)*d0(b,iao,jao)-t(b)*d0(a,iao,jao) &
             & +t(a)*t(b)*s0(iao,jao)
          devq = max(devq,abs(qt(c,iao,jao)-ref))
        end do
      end do
    end do

    if (devd > thr_ints .or. devq > thr_ints) then
      call test_failed(error,"AO moments do not follow the origin translation identity")
      print '("  max deviation  D:",es14.6,"  Q:",es14.6)',devd,devq
    end if

  end subroutine test_ints_origin_shift

  subroutine test_ints_translation(error)
    !***********************************************************************
    !* With the origin fixed and the molecule translated by t,
    !*   D -> D + t S,   Q -> Q + t (x) D + D (x) t + t (x) t S.
    !* The basis does not depend on the coordinates, so one calculator built at
    !* the undisplaced geometry serves both.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol,shifted
    type(xtb_calculator) :: calc
    real(wp),allocatable :: s0(:,:),d0(:,:,:),q0(:,:,:)
    real(wp),allocatable :: st(:,:),dt(:,:,:),qt(:,:,:)
    real(wp) :: xyz(3,size(h2o_num)),devd,devq,devs,ref
    integer :: nao,iao,jao,c,a,b,iat
    real(wp),parameter :: org(3) = 0.0_wp
    real(wp),parameter :: t(3) = [-0.9_wp,1.7_wp,0.4_wp]

    call new(mol,h2o_num,h2o_xyz)
    do iat = 1,size(h2o_num)
      xyz(:,iat) = h2o_xyz(:,iat)+t
    end do
    call new(shifted,h2o_num,xyz)

    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nao = calc%bas%nao

    call get_ao_multipole_integrals(mol,calc%bas,org,s0,d0,q0,error)
    if (allocated(error)) return
    call get_ao_multipole_integrals(shifted,calc%bas,org,st,dt,qt,error)
    if (allocated(error)) return

    devs = maxval(abs(st-s0))
    devd = 0.0_wp
    devq = 0.0_wp
    do jao = 1,nao
      do iao = 1,nao
        do c = 1,3
          ref = d0(c,iao,jao)+t(c)*s0(iao,jao)
          devd = max(devd,abs(dt(c,iao,jao)-ref))
        end do
        do c = 1,6
          a = cmap(c)
          b = dmap(c)
          ref = q0(c,iao,jao)+t(a)*d0(b,iao,jao)+t(b)*d0(a,iao,jao) &
             & +t(a)*t(b)*s0(iao,jao)
          devq = max(devq,abs(qt(c,iao,jao)-ref))
        end do
      end do
    end do

    if (devs > thr_ints .or. devd > thr_ints .or. devq > thr_ints) then
      call test_failed(error,"AO moments do not follow the rigid translation identity")
      print '("  max deviation  S:",es14.6,"  D:",es14.6,"  Q:",es14.6)',devs,devd,devq
    end if

  end subroutine test_ints_translation

  subroutine test_ints_vs_tblite_gfn2(error)
    !***********************************************************************
    !* AO moments against tblite's own on a mindless structure: eight species
    !* of unequal shell count, where a species/atom index confusion surfaces.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error
    type(structure_type) :: mol

    call get_structure(mol,"MB16-43","01")
    call check_ints_vs_tblite(mol,"gfn2","MB16-43/01",error)

  end subroutine test_ints_vs_tblite_gfn2

  subroutine test_ints_symmetry(error)
    !***********************************************************************
    !* S, D and Q are symmetric in the AO index pair, which is not built in: the
    !* (i,j) and (j,i) blocks are evaluated independently. The second moments
    !* keep their trace, so the diagonal <phi|r^2|phi> must stay positive.
    !***********************************************************************
    type(error_type),allocatable,intent(out) :: error

    type(structure_type) :: mol
    type(xtb_calculator) :: calc
    real(wp),allocatable :: s0(:,:),d0(:,:,:),q0(:,:,:)
    real(wp) :: dev,trmin
    integer :: nao,iao,jao
    real(wp),parameter :: org(3) = 0.0_wp

    call new(mol,ticl4_num,ticl4_xyz)
    call new_gfn2_calculator(calc,mol,error)
    if (allocated(error)) return
    nao = calc%bas%nao

    call get_ao_multipole_integrals(mol,calc%bas,org,s0,d0,q0,error)
    if (allocated(error)) return

    dev = 0.0_wp
    do jao = 1,nao
      do iao = 1,nao
        dev = max(dev,abs(s0(iao,jao)-s0(jao,iao)))
        dev = max(dev,maxval(abs(d0(:,iao,jao)-d0(:,jao,iao))))
        dev = max(dev,maxval(abs(q0(:,iao,jao)-q0(:,jao,iao))))
      end do
    end do
    if (dev > thr_ints) then
      call test_failed(error,"AO moment matrices are not symmetric in the AO pair")
      print '("  max asymmetry:",es14.6)',dev
      return
    end if

    trmin = huge(1.0_wp)
    do iao = 1,nao
      trmin = min(trmin,q0(1,iao,iao)+q0(3,iao,iao)+q0(6,iao,iao))
    end do
    if (trmin <= 0.0_wp) then
      call test_failed(error,"Second moments lost their trace; a traceless "// &
         & "projection must not be applied here")
      print '("  smallest diagonal <r^2>:",es14.6)',trmin
    end if

  end subroutine test_ints_symmetry

  subroutine check_ints_vs_tblite(mol,method,label,error)
    !***********************************************************************
    !* Put the global-origin moments into tblite's stored convention with
    !* to_ket_atom_gauge, then compare against its multipole_cgto kernel. The
    !* reference is built here and not taken from get_multipole_integrals,
    !* which indexes the CGTO cache by species where update fills it by atom.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    character(len=*),intent(in) :: method,label
    type(error_type),allocatable,intent(out) :: error

    type(xtb_calculator) :: calc
    real(wp),allocatable :: s0(:,:),d0(:,:,:),q0(:,:,:)
    real(wp),allocatable :: sr(:,:),dr(:,:,:),qr(:,:,:)
    real(wp),allocatable :: dk(:,:,:),qk(:,:,:)
    real(wp) :: devs,devd,devq
    integer :: nao
    real(wp),parameter :: org(3) = 0.0_wp

    select case (method)
    case ("gfn2")
      call new_gfn2_calculator(calc,mol,error)
    case default
      call test_failed(error,"Unknown method "//method)
    end select
    if (allocated(error)) return

    nao = calc%bas%nao

    call get_ao_multipole_integrals(mol,calc%bas,org,s0,d0,q0,error)
    if (allocated(error)) return

    allocate (sr(nao,nao),dr(3,nao,nao),qr(6,nao,nao))
    allocate (dk(3,nao,nao),qk(6,nao,nao))
    call tblite_reference_moments(mol,calc%bas,sr,dr,qr)
    call to_ket_atom_gauge(mol,calc%bas,org,s0,d0,q0,dk,qk)

    devs = maxval(abs(s0-sr))
    devd = maxval(abs(dk-dr))
    devq = maxval(abs(qk-qr))

    if (devs > thr_ints .or. devd > thr_ints .or. devq > thr_ints) then
      call test_failed(error,"Re-gauged AO moments do not reproduce tblite's "// &
         & "own integrals for "//label//" / "//method)
      print '("  max deviation  S:",es14.6,"  D:",es14.6,"  Q:",es14.6)', &
         & devs,devd,devq
    end if

  end subroutine check_ints_vs_tblite

  subroutine tblite_reference_moments(mol,bas,overlap,dpint,qpint)
    !***********************************************************************
    !* Overlap and moment matrices from tblite's multipole_cgto kernel, gauged
    !* at the ket centre and traceless. Independent of the routine under test
    !* down to the primitive level: tblite recurses, the kernel convolves.
    !***********************************************************************
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    real(wp),intent(out) :: overlap(:,:),dpint(:,:,:),qpint(:,:,:)

    integer :: iat,jat,izp,jzp,is,js,ish,jsh,ii,jj,iao,jao,nj
    real(wp) :: r2,vec(3)
    real(wp),allocatable :: stmp(:),dtmp(:,:),qtmp(:,:)

    overlap(:,:) = 0.0_wp
    dpint(:,:,:) = 0.0_wp
    qpint(:,:,:) = 0.0_wp
    allocate (stmp(msao(bas%maxl)**2),dtmp(3,msao(bas%maxl)**2), &
       & qtmp(6,msao(bas%maxl)**2))

    do iat = 1,mol%nat
      izp = mol%id(iat)
      is = bas%ish_at(iat)
      do jat = 1,mol%nat
        jzp = mol%id(jat)
        js = bas%ish_at(jat)
        vec(:) = mol%xyz(:,iat)-mol%xyz(:,jat)
        r2 = vec(1)**2+vec(2)**2+vec(3)**2
        do ish = 1,bas%nsh_id(izp)
          ii = bas%iao_sh(is+ish)
          do jsh = 1,bas%nsh_id(jzp)
            jj = bas%iao_sh(js+jsh)
            call multipole_cgto(bas%cgto(jsh,jzp),bas%cgto(ish,izp), &
               & r2,vec,bas%intcut, &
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
    end do

  end subroutine tblite_reference_moments

end module test_excited
