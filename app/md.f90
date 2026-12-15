! This file is part of tblitex.
! SPDX-Identifier: LGPL-3.0-or-later
!
! tblitex is free software: you can redistribute it and/or modify it
! under the terms of the GNU Lesser General Public License as published by
! the Free Software Foundation, either version 3 of the License, or
! (at your option) any later version.
!
! tblitex is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU Lesser General Public License for more details.
!
! You should have received a copy of the GNU Lesser General Public License
! along with tblitex.  If not, see <https://www.gnu.org/licenses/>.

module tblitex_md
  !> Self-contained Born-Oppenheimer MD driver: velocity Verlet, Maxwell-Boltzmann
  !> initial velocities, Berendsen or CSVR thermostat.  No constraints yet.
  use,intrinsic :: iso_fortran_env,only:output_unit
  use mctc_env,only:wp
  use mctc_io,only:structure_type
  use mctc_io_convert,only:autoaa,autoev
  implicit none
  private

  public :: md_input,run_md,engrad_iface

!&> 
  real(wp),parameter :: kB = 3.166808578545117e-06_wp    ! Boltzmann, Eh/K
  real(wp),parameter :: fstoau = 41.3413733365614_wp     ! fs -> atomic time unit
  real(wp),parameter :: amutoau = 1822.888486209_wp      ! u  -> electron masses
  real(wp),parameter :: pi = 3.14159265358979323846_wp

  !>-- Standard atomic masses /u for Z = 1..103
  real(wp),parameter :: ams(103) = [ &
     &   1.00794_wp,  4.002602_wp,  6.941_wp,     9.012182_wp, 10.811_wp,    &
     &  12.011_wp,   14.00674_wp,  15.9994_wp,   18.9984032_wp,20.1797_wp,   &
     &  22.989768_wp,24.3050_wp,   26.981539_wp, 28.0855_wp,   30.973762_wp, &
     &  32.066_wp,   35.4527_wp,   39.948_wp,    39.0983_wp,   40.078_wp,    &
     &  44.955910_wp,47.88_wp,     50.9415_wp,   51.9961_wp,   54.93805_wp,  &
     &  55.847_wp,   58.93320_wp,  58.69_wp,     63.546_wp,    65.39_wp,     &
     &  69.723_wp,   72.61_wp,     74.92159_wp,  78.96_wp,     79.904_wp,    &
     &  83.80_wp,    85.4678_wp,   87.62_wp,     88.90585_wp,  91.224_wp,    &
     &  92.90638_wp, 95.94_wp,     98.9063_wp,  101.07_wp,    102.9055_wp,   &
     & 106.42_wp,   107.8682_wp,  112.411_wp,   114.82_wp,    118.710_wp,    &
     & 121.753_wp,  127.60_wp,    126.90447_wp, 131.29_wp,    132.90543_wp,  &
     & 137.327_wp,  138.9055_wp,  140.115_wp,   140.90765_wp, 144.24_wp,     &
     & 147.91_wp,   150.36_wp,    151.965_wp,   157.25_wp,    158.92534_wp,  &
     & 162.50_wp,   164.93032_wp, 167.26_wp,    168.93421_wp, 173.04_wp,     &
     & 174.967_wp,  178.49_wp,    180.9479_wp,  183.85_wp,    186.207_wp,    &
     & 190.2_wp,    192.22_wp,    195.08_wp,    196.96654_wp, 200.59_wp,     &
     & 204.3833_wp, 207.2_wp,     208.98037_wp, 208.9824_wp,  209.9871_wp,   &
     & 222.0176_wp, 223.0197_wp,  226.0254_wp,  227.0278_wp,  232.0381_wp,   &
     & 231.0359_wp, 238.0289_wp,  237.0482_wp,  244.0642_wp,  243.0614_wp,   &
     & 247.0703_wp, 247.0703_wp,  251.0796_wp,  252.0829_wp,  257.0951_wp,   &
     & 258.0986_wp, 259.1009_wp,  262.11_wp]

  type :: md_input
    real(wp) :: time_ps  = 10.0_wp            ! total simulation length /ps
    real(wp) :: dt_fs    = 1.0_wp             ! integration time step /fs
    real(wp) :: temp     = 300.0_wp           ! target (bath) temperature /K
    real(wp) :: tau_fs   = 100.0_wp           ! thermostat time constant /fs
    real(wp) :: dump_fs  = 100.0_wp           ! trajectory dump interval /fs
    real(wp) :: hmass    = 1.00794_wp         ! hydrogen mass /u
    integer :: printstep = 200                ! log printout interval /steps
    integer :: seed      = -1                 ! RNG seed (<0 = non-deterministic)
    character(len=12) :: thermostat = 'csvr'  ! 'none'|'berendsen'|'csvr'
    character(len=:),allocatable :: trajfile
  end type md_input

  abstract interface
    subroutine engrad_iface(mol,energy,gradient,stat)
      !**********************************************************
      !* Energy+gradient callback of the caller; stat /= 0 aborts the MD.
      !**********************************************************
      import :: structure_type,wp
      type(structure_type),intent(inout) :: mol
      real(wp),intent(out) :: energy
      real(wp),intent(out) :: gradient(:,:)
      integer,intent(out) :: stat
    end subroutine engrad_iface
  end interface
!&<

contains

  subroutine run_md(unit,mol,set,engrad,stat)
    !*****************************************************************
    !* Run an NVE/NVT Born-Oppenheimer MD simulation.  mol%xyz is propagated
    !* in place; stat is 0 on normal termination and /= 0 on failure.
    !*****************************************************************
    integer,intent(in) :: unit
    type(structure_type),intent(inout) :: mol
    type(md_input),intent(in) :: set
    procedure(engrad_iface) :: engrad
    integer,intent(out) :: stat

    integer :: nat,ndof,nstep,idump,blockl,istep,iat,k,trj
    real(wp) :: dt,tau,t0,epot,ekin,tinst,lam,etot,etot0,time_ps,drift
    real(wp) :: avg_epot,avg_ekin,avg_etot,avg_t,avg_t2,tvar
    real(wp) :: blk_epot,blk_t,blk_etot
    integer :: nblk
    real(wp),allocatable :: vel(:,:),acc(:,:),grad(:,:),mass(:)
    character(len=:),allocatable :: thermo_name,simtype,trajfile

    stat = 0
    nat = mol%nat
    if (nat < 2) then
      write (unit,'(a)') "MD requires at least two atoms"
      stat = 1
      return
    end if

    ndof = max(1,3*nat-6)                   ! COM translation + rotation removed
    dt = set%dt_fs*fstoau
    tau = max(set%tau_fs,set%dt_fs)*fstoau
    t0 = set%temp
    nstep = max(1,nint(set%time_ps*1000.0_wp/set%dt_fs))
    idump = max(1,nint(set%dump_fs/set%dt_fs))
    blockl = min(5000,max(1,nstep/2))
    select case (trim(set%thermostat))
    case ('none')
      thermo_name = 'none'
      simtype = 'NVE'
    case ('berendsen')
      thermo_name = 'Berendsen'
      simtype = 'NVT'
    case ('csvr')
      thermo_name = 'Bussi-CSVR'
      simtype = 'NVT'
    case default
      write (unit,'("Unknown thermostat: ",a)') trim(set%thermostat)
      stat = 1
      return
    end select
    trajfile = 'tblitex.trj.xyz'
    if (allocated(set%trajfile)) trajfile = set%trajfile

    write (unit,'(/,1x,a)') repeat('─',15)//' Molecular Dynamics Settings '// &
       & repeat('─',14)
    write (unit,'(2x,a,t26,":",a10)') 'Simulation type',simtype
    write (unit,'(2x,a,t26,":",f10.2," ps")') 'MD time (length)',set%time_ps
    write (unit,'(2x,a,t26,":",f10.2," fs")') 'dt (timestep)',set%dt_fs
    write (unit,'(2x,a,t26,":",f10.2," K")') 'temperature',t0
    write (unit,'(2x,a,t26,":",i10)') 'max steps',nstep
    write (unit,'(2x,a,t26,":",i10)') 'block length (av.)',blockl
    write (unit,'(2x,a,t26,":",f10.2," (",i0,")")') 'dumpstep(trj) /fs', &
       & set%dump_fs,idump
    write (unit,'(2x,a,t26,":",i10," steps")') 'printstep (log)',set%printstep
    write (unit,'(2x,a,t26,":",i10)') '# deg. of freedom',ndof
    write (unit,'(2x,a,t26,": ",a)') 'thermostat',thermo_name
    write (unit,'(2x,a,t26,":",f10.2," fs")') 'thermostat tau',set%tau_fs
    write (unit,'(2x,a,t26,":",a10)') 'SHAKE constraint','false'
    write (unit,'(2x,a,t26,":",i10,a)') '# SHAKE bonds',0,' (not implemented)'
    write (unit,'(2x,a,t26,":",f10.5)') 'hydrogen mass /u',set%hmass
    write (unit,'(1x,a)') repeat('─',58)

    !>-- Masses (H optionally repartitioned), velocities, first gradient
    allocate (vel(3,nat),acc(3,nat),grad(3,nat),mass(nat))
    do iat = 1,nat
      k = mol%num(mol%id(iat))
      if (k < 1.or.k > size(ams)) then
        write (unit,'("No atomic mass for element Z=",i0)') k
        stat = 1
        return
      end if
      mass(iat) = ams(k)*amutoau
      if (k == 1) mass(iat) = set%hmass*amutoau
    end do

    call seed_rng(set%seed)
    call init_velocities(vel,mass,mol%xyz,t0,ndof)

    call engrad(mol,epot,grad,stat)
    if (stat /= 0) then
      write (unit,'(a)') "MD aborted: initial energy/gradient evaluation failed"
      return
    end if
    do iat = 1,nat
      acc(:,iat) = -grad(:,iat)/mass(iat)
    end do
    ekin = kinetic_energy(mass,vel)
    etot0 = epot+ekin

    open (file=trajfile,newunit=trj,status='replace',action='write')
    call dump_xyz(trj,mol,grad,vel,epot,0.0_wp)

    !>-- Propagation loop (velocity Verlet)
    avg_epot = 0.0_wp; avg_ekin = 0.0_wp; avg_etot = 0.0_wp
    avg_t = 0.0_wp; avg_t2 = 0.0_wp
    blk_epot = 0.0_wp; blk_t = 0.0_wp; blk_etot = 0.0_wp
    nblk = 0

    write (unit,'(/,a,/)') "> Starting simulation"
    write (unit,'(a)') &
       & "           time (ps)       <Epot>        Ekin     <T>       T  "// &
       & "          Etot"

    do istep = 1,nstep
      vel(:,:) = vel+0.5_wp*dt*acc
      mol%xyz(:,:) = mol%xyz+dt*vel

      call engrad(mol,epot,grad,stat)
      if (stat /= 0) then
        write (unit,'(a,i0)') "MD aborted: energy/gradient failed at step ",istep
        close (trj)
        return
      end if

      do iat = 1,nat
        acc(:,iat) = -grad(:,iat)/mass(iat)
      end do
      vel(:,:) = vel+0.5_wp*dt*acc
      call remove_com_motion(vel,mass,mol%xyz)

      ekin = kinetic_energy(mass,vel)
      tinst = 2.0_wp*ekin/(real(ndof,wp)*kB)
      select case (trim(set%thermostat))
      case ('berendsen')
        lam = sqrt(1.0_wp+dt/tau*(t0/max(tinst,1.0e-6_wp)-1.0_wp))
        lam = min(max(lam,0.5_wp),2.0_wp)
      case ('csvr')
        lam = csvr_scaling(ekin,0.5_wp*real(ndof,wp)*kB*t0,ndof,dt/tau)
      case default
        lam = 1.0_wp
      end select
      vel(:,:) = lam*vel
      ekin = lam*lam*ekin
      tinst = 2.0_wp*ekin/(real(ndof,wp)*kB)
      etot = epot+ekin

      avg_epot = avg_epot+(epot-avg_epot)/real(istep,wp)
      avg_ekin = avg_ekin+(ekin-avg_ekin)/real(istep,wp)
      avg_etot = avg_etot+(etot-avg_etot)/real(istep,wp)
      avg_t = avg_t+(tinst-avg_t)/real(istep,wp)
      avg_t2 = avg_t2+(tinst*tinst-avg_t2)/real(istep,wp)
      blk_epot = blk_epot+epot
      blk_t = blk_t+tinst
      blk_etot = blk_etot+etot

      time_ps = real(istep,wp)*set%dt_fs*1.0e-3_wp
      if (istep == 1.or.mod(istep,set%printstep) == 0) then
        write (unit,'(i7,f10.2,f16.5,f12.4,2f8.1,f16.5)') &
           & istep,time_ps,avg_epot,ekin,avg_t,tinst,etot
      end if

      if (mod(istep,blockl) == 0) then
        nblk = nblk+1
        drift = blk_etot/real(blockl,wp)-etot0
        write (unit,'("block <Epot> / <T> :",f14.5,f7.1,4x,"drift:",d10.2,3x,"Tbath :",f6.1)') &
           & blk_epot/real(blockl,wp),blk_t/real(blockl,wp),drift,t0
        blk_epot = 0.0_wp; blk_t = 0.0_wp; blk_etot = 0.0_wp
      end if

      if (mod(istep,idump) == 0) call dump_xyz(trj,mol,grad,vel,epot,time_ps)
    end do
    close (trj)

    tvar = max(avg_t2-avg_t*avg_t,0.0_wp)
    write (unit,'(/,1x,a)') "average properties"
    write (unit,'(1x,a)') repeat('-',42)
    write (unit,'(1x,a,t8,f31.8," Eh")') '<Epot>',avg_epot
    write (unit,'(1x,a,t8,f31.8," Eh")') '<Ekin>',avg_ekin
    write (unit,'(1x,a,t8,f31.8," Eh")') '<Etot>',avg_etot
    write (unit,'(1x,a,t8,f31.2," K")') '<T>',avg_t
    write (unit,'(1x,a,t8,f31.2," K²")') 'Tvar',tvar
    write (unit,'(1x,a,t8,f31.2," K")') 'σ(T)',sqrt(tvar)
    write (unit,'(1x,a)') repeat('-',42)
    write (unit,'(1x,a)') "normal MD termination"
  end subroutine run_md

  subroutine init_velocities(vel,mass,xyz,t0,ndof)
    !*****************************************************************
    !* Maxwell-Boltzmann velocities without COM translation/rotation, rescaled to exactly t0.
    !*****************************************************************
    real(wp),intent(out) :: vel(:,:)
    real(wp),intent(in) :: mass(:)
    real(wp),intent(in) :: xyz(:,:)
    real(wp),intent(in) :: t0
    integer,intent(in) :: ndof
    integer :: iat,k
    real(wp) :: sigma,ekin,tinst
    do iat = 1,size(mass)
      sigma = sqrt(kB*max(t0,1.0e-6_wp)/mass(iat))
      do k = 1,3
        vel(k,iat) = sigma*gauss_rand()
      end do
    end do
    call remove_com_motion(vel,mass,xyz)
    ekin = kinetic_energy(mass,vel)
    tinst = 2.0_wp*ekin/(real(ndof,wp)*kB)
    if (tinst > 1.0e-10_wp) vel(:,:) = sqrt(t0/tinst)*vel
  end subroutine init_velocities

  function csvr_scaling(ekin,ekin0,ndof,dt_over_tau) result(lam)
    !*****************************************************************
    !* Velocity scaling factor of one timestep for the CSVR thermostat of Bussi, Donadio,
    !* Parrinello, J. Chem. Phys. 126, 014101 (2007); ekin0 is the target 0.5*ndof*kB*T0.
    !*****************************************************************
    real(wp),intent(in) :: ekin,ekin0,dt_over_tau
    integer,intent(in) :: ndof
    real(wp) :: lam
    real(wp) :: c,r1,rsum,eknew,g
    integer :: i
    c = exp(-dt_over_tau)
    r1 = gauss_rand()
    rsum = 0.0_wp
    do i = 1,ndof-1
      g = gauss_rand()
      rsum = rsum+g*g
    end do
    eknew = ekin*c+(1.0_wp-c)*ekin0/real(ndof,wp)*(r1*r1+rsum) &
       & +2.0_wp*r1*sqrt(c*(1.0_wp-c)*ekin*ekin0/real(ndof,wp))
    lam = sqrt(max(eknew,1.0e-12_wp)/max(ekin,1.0e-12_wp))
  end function csvr_scaling

  function kinetic_energy(mass,vel) result(ekin)
    !***********************************
    !* Total kinetic energy in Eh.
    !***********************************
    real(wp),intent(in) :: mass(:),vel(:,:)
    real(wp) :: ekin
    integer :: iat
    ekin = 0.0_wp
    do iat = 1,size(mass)
      ekin = ekin+0.5_wp*mass(iat)*sum(vel(:,iat)**2)
    end do
  end function kinetic_energy

  subroutine remove_com_motion(vel,mass,xyz)
    !*****************************************************************
    !* Remove centre-of-mass linear momentum and the rigid rotation omega = Theta^-1*L.
    !* For a (near-)linear inertia tensor Theta the rotational part is skipped.
    !*****************************************************************
    real(wp),intent(inout) :: vel(:,:)
    real(wp),intent(in) :: mass(:)
    real(wp),intent(in) :: xyz(:,:)
    real(wp) :: p(3),rcom(3),mtot,l(3),omega(3),ri(3)
    real(wp) :: th(3,3),tinv(3,3),det,tr
    integer :: iat,nat

    nat = size(mass)
    mtot = sum(mass)

    p = 0.0_wp; rcom = 0.0_wp
    do iat = 1,nat
      p = p+mass(iat)*vel(:,iat)
      rcom = rcom+mass(iat)*xyz(:,iat)
    end do
    rcom = rcom/mtot
    do iat = 1,nat
      vel(:,iat) = vel(:,iat)-p/mtot
    end do

    !>-- angular momentum L and inertia tensor Theta, both about the COM
    l = 0.0_wp; th = 0.0_wp
    do iat = 1,nat
      ri = xyz(:,iat)-rcom
      l(1) = l(1)+mass(iat)*(ri(2)*vel(3,iat)-ri(3)*vel(2,iat))
      l(2) = l(2)+mass(iat)*(ri(3)*vel(1,iat)-ri(1)*vel(3,iat))
      l(3) = l(3)+mass(iat)*(ri(1)*vel(2,iat)-ri(2)*vel(1,iat))
      th(1,1) = th(1,1)+mass(iat)*(ri(2)**2+ri(3)**2)
      th(2,2) = th(2,2)+mass(iat)*(ri(1)**2+ri(3)**2)
      th(3,3) = th(3,3)+mass(iat)*(ri(1)**2+ri(2)**2)
      th(1,2) = th(1,2)-mass(iat)*ri(1)*ri(2)
      th(1,3) = th(1,3)-mass(iat)*ri(1)*ri(3)
      th(2,3) = th(2,3)-mass(iat)*ri(2)*ri(3)
    end do
    th(2,1) = th(1,2); th(3,1) = th(1,3); th(3,2) = th(2,3)

    !>-- Solve Theta*omega = L via cofactor inverse, guarded for singular Theta
    det = th(1,1)*(th(2,2)*th(3,3)-th(2,3)*th(3,2)) &
       & -th(1,2)*(th(2,1)*th(3,3)-th(2,3)*th(3,1)) &
       & +th(1,3)*(th(2,1)*th(3,2)-th(2,2)*th(3,1))
    tr = th(1,1)+th(2,2)+th(3,3)
    if (abs(det) < 1.0e-10_wp*max(tr,1.0e-30_wp)**3) return
    tinv(1,1) = (th(2,2)*th(3,3)-th(2,3)*th(3,2))/det
    tinv(1,2) = (th(1,3)*th(3,2)-th(1,2)*th(3,3))/det
    tinv(1,3) = (th(1,2)*th(2,3)-th(1,3)*th(2,2))/det
    tinv(2,1) = (th(2,3)*th(3,1)-th(2,1)*th(3,3))/det
    tinv(2,2) = (th(1,1)*th(3,3)-th(1,3)*th(3,1))/det
    tinv(2,3) = (th(1,3)*th(2,1)-th(1,1)*th(2,3))/det
    tinv(3,1) = (th(2,1)*th(3,2)-th(2,2)*th(3,1))/det
    tinv(3,2) = (th(1,2)*th(3,1)-th(1,1)*th(3,2))/det
    tinv(3,3) = (th(1,1)*th(2,2)-th(1,2)*th(2,1))/det
    omega = matmul(tinv,l)

    do iat = 1,nat
      ri = xyz(:,iat)-rcom
      vel(1,iat) = vel(1,iat)-(omega(2)*ri(3)-omega(3)*ri(2))
      vel(2,iat) = vel(2,iat)-(omega(3)*ri(1)-omega(1)*ri(3))
      vel(3,iat) = vel(3,iat)-(omega(1)*ri(2)-omega(2)*ri(1))
    end do
  end subroutine remove_com_motion

  function gauss_rand() result(g)
    !*****************************************************
    !* Standard normal deviate (Box-Muller transform).
    !*****************************************************
    real(wp) :: g
    real(wp) :: u1,u2
    call random_number(u1)
    call random_number(u2)
    u1 = max(u1,tiny(1.0_wp))
    g = sqrt(-2.0_wp*log(u1))*cos(2.0_wp*pi*u2)
  end function gauss_rand

  subroutine seed_rng(seed)
    !*****************************************************************
    !* Seed the intrinsic RNG: deterministic for seed >= 0, entropy otherwise.
    !*****************************************************************
    integer,intent(in) :: seed
    integer :: n,i
    integer,allocatable :: s(:)
    if (seed < 0) then
      call random_seed()
    else
      call random_seed(size=n)
      allocate (s(n))
      s = [(seed+37*i,i=1,n)]
      call random_seed(put=s)
    end if
  end subroutine seed_rng

  subroutine dump_xyz(unit,mol,grad,vel,epot,time_ps)
    !*****************************************************************
    !* Append a frame in extended xyz format: positions in Angstrom, forces in
    !* eV/Angstrom, velocities in Angstrom/fs, energy in eV and time in ps in the
    !* comment line.  The velocities let the trajectory alone yield a power spectrum.
    !*****************************************************************
    integer,intent(in) :: unit
    type(structure_type),intent(in) :: mol
    real(wp),intent(in) :: grad(:,:)
    real(wp),intent(in) :: vel(:,:)
    real(wp),intent(in) :: epot,time_ps
    real(wp),parameter :: autoevaa = autoev/autoaa     ! Eh/Bohr -> eV/Angstrom
    real(wp),parameter :: autoaafs = autoaa*fstoau     ! Bohr/aut -> Angstrom/fs
    integer :: iat
    character(len=32) :: senergy,stime
    write (senergy,'(f24.8)') epot*autoev
    write (stime,'(f20.4)') time_ps
    write (unit,'(i0)') mol%nat
    write (unit,'(a)') 'Properties=species:S:1:pos:R:3:forces:R:3:velo:R:3 energy='// &
       & trim(adjustl(senergy))//' time_ps='//trim(adjustl(stime))//' pbc="F F F"'
    do iat = 1,mol%nat
      write (unit,'(a4,9f18.10)') mol%sym(mol%id(iat)), &
         & mol%xyz(:,iat)*autoaa,-grad(:,iat)*autoevaa,vel(:,iat)*autoaafs
    end do
  end subroutine dump_xyz

end module tblitex_md
