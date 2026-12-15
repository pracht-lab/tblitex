! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later

!> Grid-based partitioning into DC subsystems: central regions S(a) are cubic
!> cells of side d_cent, buffers B(a) collect atoms within r_buf. Defaults
!> 13.23/9.45 Bohr (Nishida et al., J. Comput. Chem. 46, e70255, 2025).
module tblitex_dc_partition
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use tblite_basis_type,only:basis_type
  use tblitex_dc_type,only:dc_subsystem_type,dc_calculator_type
  implicit none
  private

  public :: new_dc_partition,atom_in_subsystem,becke_weight_gradient,becke_raw_weight
  public :: membership_ramp,membership_ramp_deriv

  integer,parameter,public :: smooth_becke = 1
  integer,parameter,public :: smooth_erf = 2

  real(wp),parameter :: pi_wp = 4.0_wp*atan(1.0_wp)

contains

  subroutine new_dc_partition(dc,mol,bas,lattr)
    !*****************************************************************************
    !* Build the DC subsystem partition from d_cent/r_buf into dc%sub(:).
    !*****************************************************************************
    type(dc_calculator_type),intent(inout) :: dc
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas
    !> Lattice points for periodic images [3, nlat]
    real(wp),intent(in) :: lattr(:,:)

    integer,allocatable :: atom_to_sub(:)
    integer,allocatable :: grid_id(:)
    integer,allocatable :: unique_grids(:)
    integer :: n_sub_max,iat,jat,itr,isub,jsub
    integer :: ix,iy,iz,gx,gy,gz,grid_flat
    integer :: gi(3),gmin(3),gmax(3)
    real(wp) :: pos(3),rij(3),r2,r_buf2
    real(wp) :: d_cent_inv
    logical,allocatable :: in_buffer(:)
    integer,allocatable :: atoms_cent_tmp(:),atoms_buf_tmp(:)
    real(wp),allocatable :: buf_rmin(:)      ! min dist to central region per buffer atom
    integer,allocatable :: buf_near(:)       ! nearest central atom, global index
    real(wp) :: rmin2
    integer :: near_iat
    integer :: n_cent,n_buf,ish,iao,ii

    r_buf2 = dc%r_buf*dc%r_buf
    d_cent_inv = 1.0_wp/dc%d_cent

    !>-- One central region per unique hash of gi = floor(xyz/d_cent); the flat
    !>   hash is collision-free for |gi(1:2)| < 5000 and overflows for |gi(3)| > 21
    allocate (grid_id(mol%nat))
    do iat = 1,mol%nat
      pos = mol%xyz(:,iat)
      gi(1) = floor(pos(1)*d_cent_inv)
      gi(2) = floor(pos(2)*d_cent_inv)
      gi(3) = floor(pos(3)*d_cent_inv)
      grid_id(iat) = gi(1)+10000*(gi(2)+10000*gi(3))
    end do

    allocate (unique_grids(mol%nat))
    n_sub_max = 0
    do iat = 1,mol%nat
      jsub = 0
      do isub = 1,n_sub_max
        if (unique_grids(isub) == grid_id(iat)) then
          jsub = isub
          exit
        end if
      end do
      if (jsub == 0) then
        n_sub_max = n_sub_max+1
        unique_grids(n_sub_max) = grid_id(iat)
      end if
    end do
    dc%n_sub = n_sub_max

    allocate (atom_to_sub(mol%nat))
    do iat = 1,mol%nat
      do isub = 1,dc%n_sub
        if (unique_grids(isub) == grid_id(iat)) then
          atom_to_sub(iat) = isub
          exit
        end if
      end do
    end do

    if (allocated(dc%sub)) deallocate (dc%sub)
    allocate (dc%sub(dc%n_sub))

    allocate (atoms_cent_tmp(mol%nat),atoms_buf_tmp(mol%nat))
    allocate (in_buffer(mol%nat),buf_rmin(mol%nat),buf_near(mol%nat))

    do isub = 1,dc%n_sub

      n_cent = 0
      do iat = 1,mol%nat
        if (atom_to_sub(iat) == isub) then
          n_cent = n_cent+1
          atoms_cent_tmp(n_cent) = iat
        end if
      end do

      !>-- Buffer atoms: within r_buf of any central atom or lattice image.
      !>   Smooth membership needs the minimum distance, hence no early exit.
      in_buffer(:) = .false.
      n_buf = 0
      do jat = 1,mol%nat
        if (atom_to_sub(jat) == isub) cycle
        rmin2 = huge(1.0_wp)
        near_iat = 0
        do ix = 1,n_cent
          iat = atoms_cent_tmp(ix)
          do itr = 1,size(lattr,2)
            rij = mol%xyz(:,jat)+lattr(:,itr)-mol%xyz(:,iat)
            r2 = sum(rij**2)
            if (r2 < rmin2) then
              rmin2 = r2
              near_iat = iat
            end if
          end do
        end do
        if (rmin2 <= r_buf2) then
          in_buffer(jat) = .true.
          n_buf = n_buf+1
          atoms_buf_tmp(n_buf) = jat
          buf_rmin(n_buf) = sqrt(rmin2)
          buf_near(n_buf) = near_iat
        end if
      end do

      dc%sub(isub)%nat_cent = n_cent
      dc%sub(isub)%nat_loc = n_cent+n_buf
      allocate (dc%sub(isub)%atoms_loc(n_cent+n_buf))
      dc%sub(isub)%atoms_loc(1:n_cent) = atoms_cent_tmp(1:n_cent)
      dc%sub(isub)%atoms_loc(n_cent+1:n_cent+n_buf) = atoms_buf_tmp(1:n_buf)

      call build_ao_index(dc%sub(isub),bas)

      !>-- Membership sigma per local AO, scaling the coupling in solve_local_subsystem
      if (dc%smooth_membership) then
        allocate (dc%sub(isub)%ao_sca(dc%sub(isub)%nao_loc))
        allocate (dc%sub(isub)%sw_rmin(dc%sub(isub)%nat_loc),source=0.0_wp)
        allocate (dc%sub(isub)%sw_near(dc%sub(isub)%nat_loc),source=0)
        block
          integer :: iloc,ia
          real(wp),allocatable :: sw_at(:)
          allocate (sw_at(dc%sub(isub)%nat_loc))
          do iloc = 1,dc%sub(isub)%nat_loc
            if (iloc <= n_cent) then
              sw_at(iloc) = 1.0_wp
            else
              sw_at(iloc) = membership_ramp(buf_rmin(iloc-n_cent), &
                 & dc%r_buf,dc%r_switch)
              dc%sub(isub)%sw_rmin(iloc) = buf_rmin(iloc-n_cent)
              dc%sub(isub)%sw_near(iloc) = buf_near(iloc-n_cent)
            end if
          end do
          do ia = 1,dc%sub(isub)%nao_loc
            dc%sub(isub)%ao_sca(ia) = sw_at(dc%sub(isub)%ao_atom(ia))
          end do
        end block
      end if

      associate (n => dc%sub(isub)%nao_loc)
        allocate (dc%sub(isub)%evals(n),source=0.0_wp)
        allocate (dc%sub(isub)%evecs(n,n),source=0.0_wp)
        allocate (dc%sub(isub)%norm_cent(n),source=0.0_wp)
        allocate (dc%sub(isub)%ao_weights(n),source=0.0_wp)
      end associate

      dc%sub(isub)%centroid(:) = 0.0_wp
      do ix = 1,n_cent
        dc%sub(isub)%centroid(:) = dc%sub(isub)%centroid(:) &
           & +mol%xyz(:,atoms_cent_tmp(ix))
      end do
      dc%sub(isub)%centroid(:) = dc%sub(isub)%centroid(:)/real(n_cent,wp)

    end do

    if (dc%smooth_partition) then
      call compute_smooth_weights(dc,mol,bas)
    else
      call compute_hard_weights(dc)
    end if

  end subroutine new_dc_partition

  pure function membership_ramp(r,r_buf,r_switch) result(sigma)
    !*****************************************************************************
    !* Buffer-membership factor sigma(r): 1 for r <= r_buf - r_switch, 0 for
    !* r >= r_buf, C1 smoothstep t^2(3-2t) between. r_switch <= 0 gives a hard cut.
    !*****************************************************************************
    real(wp),intent(in) :: r,r_buf,r_switch
    real(wp) :: sigma,t

    if (r_switch <= 0.0_wp.or.r <= r_buf-r_switch) then
      sigma = 1.0_wp
    else if (r >= r_buf) then
      sigma = 0.0_wp
    else
      t = (r_buf-r)/r_switch          ! t: 1 at inner edge, 0 at r_buf
      sigma = t*t*(3.0_wp-2.0_wp*t)
    end if

  end function membership_ramp

  pure function membership_ramp_deriv(r,r_buf,r_switch) result(dsigma)
    !*****************************************************************************
    !* dsigma/dr of membership_ramp; 0 outside the switching interval.
    !*****************************************************************************
    real(wp),intent(in) :: r,r_buf,r_switch
    real(wp) :: dsigma,t

    if (r_switch <= 0.0_wp.or.r <= r_buf-r_switch.or.r >= r_buf) then
      dsigma = 0.0_wp
    else
      t = (r_buf-r)/r_switch
      dsigma = -6.0_wp*t*(1.0_wp-t)/r_switch
    end if

  end function membership_ramp_deriv

  subroutine build_ao_index(sub,bas)
    !*****************************************************************************
    !* Fill sh_loc and ao_loc from sub%atoms_loc. Central atoms come first,
    !* so ao_loc(1:nao_cent) indexes AOs in S(a), the remainder B(a).
    !*****************************************************************************
    type(dc_subsystem_type),intent(inout) :: sub
    type(basis_type),intent(in) :: bas

    integer :: iat,ish,iao,ii,i_loc,ish_glob
    integer :: nsh_cent,nsh_loc,nao_cent,nao_loc
    integer,allocatable :: sh_tmp(:),ao_tmp(:),ao_at_tmp(:)

    allocate (sh_tmp(bas%nsh),ao_tmp(bas%nao),ao_at_tmp(bas%nao))

    nsh_cent = 0
    nao_cent = 0
    do i_loc = 1,sub%nat_cent
      iat = sub%atoms_loc(i_loc)
      ii = bas%ish_at(iat)          ! 0-based shell offset, ish_glob is 1-based
      do ish = 1,bas%nsh_at(iat)
        ish_glob = ii+ish
        nsh_cent = nsh_cent+1
        sh_tmp(nsh_cent) = ish_glob
        do iao = 1,bas%nao_sh(ish_glob)
          nao_cent = nao_cent+1
          ao_tmp(nao_cent) = bas%iao_sh(ish_glob)+iao
          ao_at_tmp(nao_cent) = i_loc
        end do
      end do
    end do

    nsh_loc = nsh_cent
    nao_loc = nao_cent
    do i_loc = sub%nat_cent+1,sub%nat_loc
      iat = sub%atoms_loc(i_loc)
      ii = bas%ish_at(iat)
      do ish = 1,bas%nsh_at(iat)
        ish_glob = ii+ish
        nsh_loc = nsh_loc+1
        sh_tmp(nsh_loc) = ish_glob
        do iao = 1,bas%nao_sh(ish_glob)
          nao_loc = nao_loc+1
          ao_tmp(nao_loc) = bas%iao_sh(ish_glob)+iao
          ao_at_tmp(nao_loc) = i_loc
        end do
      end do
    end do

    sub%nsh_cent = nsh_cent
    sub%nao_cent = nao_cent
    sub%nsh_loc = nsh_loc
    sub%nao_loc = nao_loc

    allocate (sub%sh_loc(nsh_loc))
    allocate (sub%ao_loc(nao_loc))
    allocate (sub%ao_atom(nao_loc))
    sub%sh_loc = sh_tmp(1:nsh_loc)
    sub%ao_loc = ao_tmp(1:nao_loc)
    sub%ao_atom = ao_at_tmp(1:nao_loc)


  end subroutine build_ao_index

  subroutine compute_hard_weights(dc)
    !*****************************************************************************
    !* Set hard partition weights: 1 for S(a) AOs, 0 for B(a) AOs.
    !*****************************************************************************
    type(dc_calculator_type),intent(inout) :: dc
    integer :: isub,i

    do isub = 1,dc%n_sub
      do i = 1,dc%sub(isub)%nao_loc
        if (i <= dc%sub(isub)%nao_cent) then
          dc%sub(isub)%ao_weights(i) = 1.0_wp
        else
          dc%sub(isub)%ao_weights(i) = 0.0_wp
        end if
      end do
    end do

  end subroutine compute_hard_weights

  subroutine compute_smooth_weights(dc,mol,bas)
    !*****************************************************************************
    !* Becke weights w_a(i) = P_a(i)/sum_gamma P_gamma(i) from atom-centroid distances
    !* (JCP 88, 2547, 1988), copied to the AOs; sum_a w_a(i) = 1 conserves N_e.
    !*****************************************************************************
    type(dc_calculator_type),intent(inout) :: dc
    type(structure_type),intent(in) :: mol
    type(basis_type),intent(in) :: bas

    integer :: isub,jsub,iloc,iat
    integer :: n_sub_atom,idx
    real(wp) :: ri(3),wsum
    real(wp),allocatable :: atom_w(:)

    integer,allocatable :: sub_list(:)
    real(wp),allocatable :: raw_list(:)

    allocate(sub_list(dc%n_sub),raw_list(dc%n_sub))

    do isub = 1,dc%n_sub

      allocate(atom_w(dc%sub(isub)%nat_loc))

      do iloc = 1,dc%sub(isub)%nat_loc
        iat = dc%sub(isub)%atoms_loc(iloc)
        ri(:) = mol%xyz(:,iat)

        n_sub_atom = 0
        do jsub = 1,dc%n_sub
          if (atom_in_subsystem(iat,dc%sub(jsub))) then
            n_sub_atom = n_sub_atom+1
            sub_list(n_sub_atom) = jsub
          end if
        end do

        do idx = 1,n_sub_atom
          raw_list(idx) = becke_raw_weight(ri,sub_list(idx),sub_list, &
             & n_sub_atom,dc)
        end do

        wsum = sum(raw_list(1:n_sub_atom))
        if (wsum > tiny(1.0_wp)) then
          raw_list(1:n_sub_atom) = raw_list(1:n_sub_atom)/wsum
        end if

        atom_w(iloc) = 0.0_wp
        do idx = 1,n_sub_atom
          if (sub_list(idx) == isub) then
            atom_w(iloc) = raw_list(idx)
            exit
          end if
        end do
      end do

      call expand_atom_to_ao_weights(dc%sub(isub),bas,atom_w)

      deallocate(atom_w)
    end do

  end subroutine compute_smooth_weights

  subroutine expand_atom_to_ao_weights(sub,bas,atom_w)
    !*****************************************************************************
    !* Map per-atom to per-AO weights, traversing atoms in build_ao_index order.
    !*****************************************************************************
    type(dc_subsystem_type),intent(inout) :: sub
    type(basis_type),intent(in) :: bas
    real(wp),intent(in) :: atom_w(:)

    integer :: iloc,iat,ii,ish,ish_glob,iao,iao_loc

    iao_loc = 0
    do iloc = 1,sub%nat_loc
      iat = sub%atoms_loc(iloc)
      ii = bas%ish_at(iat)
      do ish = 1,bas%nsh_at(iat)
        ish_glob = ii+ish
        do iao = 1,bas%nao_sh(ish_glob)
          iao_loc = iao_loc+1
          sub%ao_weights(iao_loc) = atom_w(iloc)
        end do
      end do
    end do

  end subroutine expand_atom_to_ao_weights

  pure function atom_in_subsystem(iat,sub) result(found)
    !*****************************************************************************
    !* True if global atom iat is a central or buffer atom of sub.
    !*****************************************************************************
    integer,intent(in) :: iat
    type(dc_subsystem_type),intent(in) :: sub
    logical :: found
    integer :: k

    found = .false.
    do k = 1,sub%nat_loc
      if (sub%atoms_loc(k) == iat) then
        found = .true.
        return
      end if
    end do

  end function atom_in_subsystem

  function becke_raw_weight(ri,isub,sub_list,n_sub_atom,dc) result(raw)
    !*****************************************************************************
    !* Unnormalized Becke cell function P_a(r_i) = prod_{b /= a} s_k(mu_{ab}).
    !*****************************************************************************
    real(wp),intent(in) :: ri(3)
    integer,intent(in) :: isub
    integer,intent(in) :: sub_list(:)
    integer,intent(in) :: n_sub_atom
    type(dc_calculator_type),intent(in) :: dc
    real(wp) :: raw

    integer :: idx,jsub
    real(wp) :: d_alpha,d_beta,R_ab,mu,rij(3)

    d_alpha = norm2(ri-dc%sub(isub)%centroid)
    raw = 1.0_wp

    do idx = 1,n_sub_atom
      jsub = sub_list(idx)
      if (jsub == isub) cycle
      d_beta = norm2(ri-dc%sub(jsub)%centroid)
      rij = dc%sub(isub)%centroid-dc%sub(jsub)%centroid
      R_ab = norm2(rij)
      if (R_ab < tiny(1.0_wp)) cycle
      mu = (d_alpha-d_beta)/R_ab
      mu = max(-1.0_wp,min(1.0_wp,mu))
      raw = raw*switching_function(mu,dc%smooth_type,dc%becke_k,dc%smooth_par)
    end do

  end function becke_raw_weight

  pure function switching_function(mu,smooth_type,becke_k,smooth_par) result(s)
    !*****************************************************************************
    !* Switching function s(mu) in [0,1], falling from mu = -1 (own center) to +1.
    !* Becke: 1/2(1 - f_k(mu)), f_k the k-fold iterated 3/2 mu - 1/2 mu^3; s(-1) = 1.
    !* erf: 1/2 erfc(smooth_par*mu), which reaches 1 and 0 only asymptotically.
    !*****************************************************************************
    real(wp),intent(in) :: mu
    integer,intent(in) :: smooth_type
    integer,intent(in) :: becke_k
    real(wp),intent(in) :: smooth_par
    real(wp) :: s

    real(wp) :: f
    integer :: iter

    select case(smooth_type)
    case(smooth_erf)
      s = 0.5_wp*erfc(smooth_par*mu)
    case default
      f = mu
      do iter = 1,becke_k
        f = 1.5_wp*f-0.5_wp*f*f*f
      end do
      s = 0.5_wp*(1.0_wp-f)
    end select

  end function switching_function

  pure subroutine switching_function_deriv(mu,smooth_type,becke_k,smooth_par,s,ds)
    !*****************************************************************************
    !* Evaluate switching function s(mu) and its derivative ds/dmu.
    !*****************************************************************************
    real(wp),intent(in) :: mu
    integer,intent(in) :: smooth_type
    integer,intent(in) :: becke_k
    real(wp),intent(in) :: smooth_par
    real(wp),intent(out) :: s,ds

    real(wp) :: f,df
    integer :: iter

    select case(smooth_type)
    case(smooth_erf)
      s = 0.5_wp*erfc(smooth_par*mu)
      ds = -smooth_par/sqrt(pi_wp)*exp(-smooth_par*smooth_par*mu*mu)
    case default
      f = mu
      df = 1.0_wp
      do iter = 1,becke_k
        df = df*1.5_wp*(1.0_wp-f*f)
        f = 1.5_wp*f-0.5_wp*f*f*f
      end do
      s = 0.5_wp*(1.0_wp-f)
      ds = -0.5_wp*df
    end select

  end subroutine switching_function_deriv

  subroutine becke_weight_gradient(ri,isub,sub_list,n_sub_atom,dc,dw_drk,dw_dR)
    !*****************************************************************************
    !* Gradient of the Becke weight w^a_k = P_a/Z. Out: dw_drk(3) = dw/dr_k,
    !* dw_dR(3,n_sub_atom) = dw/dR_gamma per sub_list entry (assumed-size).
    !*****************************************************************************
    real(wp),intent(in) :: ri(3)
    integer,intent(in) :: isub
    integer,intent(in) :: sub_list(:)
    integer,intent(in) :: n_sub_atom
    type(dc_calculator_type),intent(in) :: dc
    real(wp),intent(out) :: dw_drk(3)
    real(wp),intent(out) :: dw_dR(3,*)

    integer :: idx,jdx,jsub,ksub,target_idx
    real(wp) :: d_a,d_b,R_ab,mu,s_val,ds_val
    real(wp) :: e_ka(3),e_kb(3),e_ab(3)
    real(wp) :: dmu_drk(3),dmu_dRa(3),dmu_dRb(3)
    real(wp) :: ratio
    real(wp),allocatable :: P_raw(:),w_norm(:)
    real(wp),allocatable :: dP_drk(:,:),dP_dR(:,:,:)
    real(wp) :: Z,dZ_drk(3),dZ_dR(3)
    real(wp) :: dlogP_drk(3),dlogP_dRg(3)

    allocate(P_raw(n_sub_atom),w_norm(n_sub_atom))
    allocate(dP_drk(3,n_sub_atom),dP_dR(3,n_sub_atom,n_sub_atom))

    dP_drk(:,:) = 0.0_wp
    dP_dR(:,:,:) = 0.0_wp

    do idx = 1,n_sub_atom
      P_raw(idx) = becke_raw_weight(ri,sub_list(idx),sub_list,n_sub_atom,dc)
    end do

    Z = sum(P_raw(1:n_sub_atom))
    if (Z > tiny(1.0_wp)) then
      w_norm(1:n_sub_atom) = P_raw(1:n_sub_atom)/Z
    else
      w_norm(:) = 0.0_wp
    end if

    !>-- Derivative of each P_gamma from its log-derivative
    do idx = 1,n_sub_atom
      ksub = sub_list(idx)
      if (P_raw(idx) < tiny(1.0_wp)) cycle

      d_a = norm2(ri-dc%sub(ksub)%centroid)
      if (d_a < tiny(1.0_wp)) then
        e_ka = 0.0_wp
      else
        e_ka = (ri-dc%sub(ksub)%centroid)/d_a
      end if

      dlogP_drk(:) = 0.0_wp

      do jdx = 1,n_sub_atom
        jsub = sub_list(jdx)
        if (jsub == ksub) cycle

        d_b = norm2(ri-dc%sub(jsub)%centroid)
        if (d_b < tiny(1.0_wp)) then
          e_kb = 0.0_wp
        else
          e_kb = (ri-dc%sub(jsub)%centroid)/d_b
        end if

        R_ab = norm2(dc%sub(ksub)%centroid-dc%sub(jsub)%centroid)
        if (R_ab < tiny(1.0_wp)) cycle

        e_ab = (dc%sub(ksub)%centroid-dc%sub(jsub)%centroid)/R_ab
        mu = (d_a-d_b)/R_ab
        mu = max(-1.0_wp,min(1.0_wp,mu))

        call switching_function_deriv(mu,dc%smooth_type,dc%becke_k,dc%smooth_par, &
           & s_val,ds_val)

        if (abs(s_val) < tiny(1.0_wp)) cycle
        ratio = ds_val/s_val

        dmu_drk = (e_ka-e_kb)/R_ab
        dmu_dRa = (-e_ka-mu*e_ab)/R_ab
        dmu_dRb = (e_kb+mu*e_ab)/R_ab

        dlogP_drk(:) = dlogP_drk(:)+ratio*dmu_drk(:)

        !>-- dP_dR(:,jdx,idx) is dP_{sub_list(idx)}/dR_{sub_list(jdx)}
        dP_dR(:,idx,idx) = dP_dR(:,idx,idx)+P_raw(idx)*ratio*dmu_dRa(:)
        dP_dR(:,jdx,idx) = dP_dR(:,jdx,idx)+P_raw(idx)*ratio*dmu_dRb(:)
      end do

      dP_drk(:,idx) = P_raw(idx)*dlogP_drk(:)
    end do

    !>-- dw_a/dx = [dP_a/dx - w_a sum_gamma dP_gamma/dx] / Z
    target_idx = 0
    do idx = 1,n_sub_atom
      if (sub_list(idx) == isub) then
        target_idx = idx
        exit
      end if
    end do

    if (target_idx == 0.or.Z < tiny(1.0_wp)) then
      dw_drk(:) = 0.0_wp
      dw_dR(:,1:n_sub_atom) = 0.0_wp
      return
    end if

    dZ_drk(:) = 0.0_wp
    do idx = 1,n_sub_atom
      dZ_drk(:) = dZ_drk(:)+dP_drk(:,idx)
    end do
    dw_drk(:) = (dP_drk(:,target_idx)-w_norm(target_idx)*dZ_drk(:))/Z

    do jdx = 1,n_sub_atom
      dZ_dR(:) = 0.0_wp
      do idx = 1,n_sub_atom
        dZ_dR(:) = dZ_dR(:)+dP_dR(:,jdx,idx)
      end do
      dw_dR(:,jdx) = (dP_dR(:,jdx,target_idx)-w_norm(target_idx)*dZ_dR(:))/Z
    end do

  end subroutine becke_weight_gradient

end module tblitex_dc_partition
