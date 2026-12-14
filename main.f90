program main
  use constants, only: p_, twopi, pi, kev, two, mu0, one_half, zero
  use control_parameters, only: kstart, kend, dt_omega_i_axis, iplot_mode_structure, &
       &  store_restart_data, fk_switch, diagnosis, adiabatic_electrons
  use normalizing, only: bn,ln, dtao_main, qu, tu, vu, nu
  use magnetic_coordinates, only: mpol,nrad, xlow, xupp, nsegment, dtheta, vol, grad_psi, &
       & mpar, mtor, zgrid, tor_shift_mc, toroidal_range, GSpsi_prime
  use magnetic_field, only: pfn_func
  use func_in_mc, only: minor_r_radcor
  use table_in_mc, only: prepare_table_in_mc
  use radial_module, only: baxis, r_axis, minor_a, radcor_fixed, j_fixed, qpsi
  use fk_module, only: mass_i,charge_i,dtao_fk, nmarker_i, ni0,ti0,kappa_ti, &
       & nmarker_i_per_cell, r_i,z_i,phi_i, radcor_i,theta_i,alpha_i,tor_shift_i,ps_vol_i,&
       & touch_bdry_i,active_i, touch_bdry_i_mid,active_i_mid, &
       & radcor_i_mid,theta_i_mid,alpha_i_mid, &
       & vr_i,vz_i,vphi_i, ntouch_bdry_i, total_ntouch_bdry_i, &
       & vr_i_integer,vz_i_integer,vphi_i_integer,&
       & vr_i_mid,vphi_i_mid,vz_i_mid, &
       & r_i_mid,z_i_mid,phi_i_mid,vr_i_integer_mid,vz_i_integer_mid,vphi_i_integer_mid, &
       & grad_psi_i_mid,grad_alpha_i_mid,grad_psi_dot_grad_alpha_i_mid,bval_i_mid, &
       & v_i_mid,vpar_i_mid,vx_i_mid,vy_i_mid, &
       & w_i,w_i_star,w_i_mid, initialize_fk, tn_fk, vn_fk, omegan_fk
  use gk_module, only: nsm, nmmax, nm_gk, mass_gk, charge_gk, tgk0, ngk0, &
       & dtao_gk, vn_gk, w_unit, xgc, zgc, ygc, vpar_gk, upar_gk, w_gk, w_gk_mid, &
       & xgc_mid, zgc_mid, ygc_mid, vpar_gk_mid, upar_gk_mid, mu_gk, v_gk, ps_vol_gk, lost_gc, &
       & x_ring, y_ring, z_ring, refilled_mid, initialize_gk, sort_gk_markers
  use load_gk_mod, only: load_gk
  use gyro_ring_mod, only: set_gyro_phase, gyro_ring
  use gyro_average_mod, only: gyro_average
  use drift, only: compute_drift
  use gk_trajectory_pusher, only: push_gc !, count_lost_markers_gk
  use gk_weight_pusher, only: push_gk_weight
  use perturbation_field, only: allocate_field_matrix, potential, phix, phiy, phiz, phi_dft, &
       &  apara, apara_h, apara_s, apara_s_old, ax, ay, az, ahx, ahy, ahz, apara_dft, antenna
  use domain_decomposition, only: myid,numprocs, nvp, tube_comm, grid_comm, ntube, gclr, tclr, &
       & dtheta2,theta_start,my_right,my_left, my_right2, my_left2, multi_eq_cells, ipol_eq, dvol
  use misc, only: calculate_dvol, qfunc

  use fk_particle_coordinates_transform_module, only: compute_particle_magnetic_coordinates, &
       & clean_up_lost_markers_fk, count_lost_markers_fk
  use mode_structure
  use diagnosis_mod, only: report, mode_evolution, nharmonic_evolution, bperp_perturbation, &
       & compute_particle_and_heat_flux, compute_entropy
  use deposit_fk_module, only: deposit_fk
  use deposit_gk_module, only: deposit_gk
  use poisson, only: prepare_poisson_matrix, solve_poisson
  use ampere, only: prepare_ampere_matrix, solve_ampere, apara_s_evolution, &
       & apara_resplit_and_weight_pullback
  use push_ion_weight_module
  use initial_half_step_for_boris
  use interpolate_module, only: linear_2d_interpolate
  use restart, only: write_data_for_restarting, read_data_for_restarting
  use my_FFTW3
  use spectrum_diagnostic
  use environment, only : dt_second, tsecond
  use mpi
  implicit none

  integer :: ierr, id_writing_evolution, k, kt, ns, nm
  integer :: file_unit1, file_unit2, file_unit3, file_unit4, file_unit5
  real(p_) :: omega_i_axis, rho_i, k_binormal1, k_binormal2, beta_ni
  real(p_) :: minor_r_min, minor_r_max, minor_r_width, va0
  real(p_) :: t1, t2, tarray(2) !store the cpu clock time
  real(p_), allocatable :: xdrift0(:), ydrift0(:), zdrift0(:), zdrift00(:), mirror_force(:), upar_dot(:)
  real(p_), allocatable :: xdrift1(:), ydrift1(:), zdrift1(:)
  real(p_), allocatable :: w_new(:), xgc_new(:), zgc_new(:), ygc_new(:), vpar_new(:), upar_new(:)
  real(p_), allocatable :: corrector_dt(:)
  real(p_), allocatable :: phix_ga(:), phiy_ga(:), phiz_ga(:), ax_ga(:), ay_ga(:), az_ga(:)
  real(p_), allocatable :: ahx_ga(:), ahy_ga(:), ahz_ga(:), ah_ga(:) !gyro-averaged perturbations
  real(p_), dimension(:,:), allocatable :: density_left, density_right !gk density
  real(p_), dimension(:,:), allocatable :: jpar_left, jpar_right !gk parallel current
  real(p_), allocatable :: vthermal(:)
  character(len=9) :: tmp

  CALL MPI_INIT(ierr)
  CALL MPI_COMM_SIZE(MPI_COMM_WORLD, numprocs, ierr)
  CALL MPI_COMM_RANK(MPI_COMM_WORLD, myid, ierr)
  if(myid==0) write(*,*) 'numprocs=', numprocs
  call cpu_time(tarray(1))  !f95 intrinsic subroutine
  t1 = mpi_wtime() !measure the wall time

  call read_parameters()

  if(mod(mpol-1, mpar) .ne. 0) then
     write(*,*) 'Error: Mod(mpol-1, mpar) must be zero. ', &
          & 'Please adjust mpol or mpar (in the input namelist)'
     goto 1234 !end the job
  endif

  if(mod(numprocs, mpar) .ne. 0) then
     write(*,*) "mod(numprocs, mpar) must be zero to do z domain decomposition. ', &
          & 'Please adjust numprocs or mpar"
     goto 1234 !end the job
  endif

  !ntube is the number of mpi processors per z cell, mainly for particle parallelization,
  !also used for radial parallization and toroidal mode number parallization
  ntube = numprocs/mpar
  if(myid==0) write(*,*) 'Number of mpi processors per z-cell, ntube=', ntube
  nvp = mpar ! number of z domains in z domain decomposition
  GCLR = INT(myid/ntube)
  TCLR = MOD(myid,ntube)
  CALL MPI_COMM_SPLIT(MPI_COMM_WORLD, GCLR, TCLR, GRID_COMM, ierr)
  CALL MPI_COMM_SPLIT(MPI_COMM_WORLD, TCLR, GCLR, TUBE_COMM, ierr)

  dtheta = twopi/(mpol-1) !poloidal grid spacing for equilibrium grids  
  dtheta2 = twopi/mpar !the poloidal angle spacing of grids for perturbations
  !multi_eq_cells = NINT(dtheta2/dtheta)
  multi_eq_cells = (mpol-1)/mpar
  ! Domain decomposition. A mpi process is responsible for the poloidal range [theta_start : theta_start+dtheta2]
  theta_start = -pi + GCLR*dtheta2 
  my_right = GCLR+1
  my_right2 = GCLR+2
  if(my_right==mpar) my_right=0
  if(my_right2==mpar) my_right2=0
  if(my_right2==mpar+1) my_right2=1

  my_left = GCLR-1
  my_left2 = GCLR-2
  if(my_left==-1) my_left=mpar-1
  if(my_left2==-1) my_left2=mpar-1
  if(my_left2==-2) my_left2=mpar-2

  call read_and_process_equilibrium() !in cylindrical coordinates
  call construct_magnetic_coordinates()

  !equilibrium poloidal index of the present MPI processes
  ipol_eq = 1 + nint((theta_start-zgrid(1))/dtheta)
  if(myid==0) write(*,*) 'multi_eq_cells=', multi_eq_cells
  call calculate_dvol(multi_eq_cells, dvol)
  call mapping_table_for_cylindrical_to_magnetic_coordinates()
  !if(myid.eq.0) call field_lines_analyse()
  call prepare_table_in_mc() 

  if(myid==0 .and. diagnosis .eqv. .true.) call visualize_grid()
  minor_r_min = minor_r_radcor(xlow)
  minor_r_max = minor_r_radcor(xupp)
  minor_r_width = minor_r_max-minor_r_min
  if(myid==0) write(*,*) 'minor_r_min, minor_r_max:',  minor_r_min, minor_r_max
  if(myid==0) write(*,*) 'minor_r_width:', minor_r_width
  if(myid==0) write(*,*) 'minor_r center (m):', (minor_r_min+minor_r_max)/two

  call initialize_gk(nsm, baxis, minor_a, dt_omega_i_axis) !set radial profiles etc.
  w_unit = ngk0(1)*vol/nm_gk(1) !gk marker weight unit
  if(myid==0) write(*,*) 'w_unit=', w_unit
  qu = charge_gk(1)
  tu = tgk0(1)
  vu = vn_gk(1)
  nu = ngk0(1)
  dtao_main = dtao_gk(1)
  allocate(vthermal(nsm))
  vthermal(:) = sqrt(2*tgk0(:)*kev/mass_gk(:))
  if(myid==0) write(*,'(A30, 10ES16.4)') 'velocity unit (m/s) =', vu
  if(myid==0) write(*,'(A30, 10ES16.4)') 'vu/vthermal=', vu/vthermal
  if(myid==0) write(*,'(A30, 10ES16.4)') 'Temperature unit (keV)', Tu
  if(myid==0) write(*,*) 'mtor, nrad, mpar =', mtor, nrad, mpar

  call allocate_field_matrix(mtor, nrad)

  if(kstart == 0) then
     potential = 0; phix = 0; phiy = 0; phiz = 0
     apara = 0; ax = 0; ay = 0; az = 0
     apara_s = 0; apara_h = 0; ahx = 0; ahy = 0; ahz = 0
     do ns = 1, nsm
        call load_gk(ns, nm_gk(ns), xgc(:,ns), zgc(:,ns), ygc(:,ns), vpar_gk(:,ns), upar_gk(:,ns), &
             & mu_gk(:,ns), v_gk(:,ns), ps_vol_gk(:,ns), w_gk(:,ns), lost_gc(:,ns))
     enddo
  else if(kstart > 0) then
     call read_data_for_restarting(kstart)
  else
     stop "Error: kstart should >= zero"
  endif

  call set_gyro_phase()

  if(fk_switch==1) then
     call initialize_fk()
     omegan_fk = bn*charge_i/mass_i !cyclotron angular frequency in Hz
     tn_fk = twopi/omegan_fk !time unit used in this program
     vn_fk = Ln/tn_fk !the value of the normalizing velocity in SI unit m/s
     beta_ni = ni0*mass_i*vn_fk**2/two/(bn**2/(two*mu0)) !following the notation used in my notes
     call load_fk()
     call compute_particle_magnetic_coordinates(nmarker_i,r_i,phi_i,z_i,radcor_i,active_i,touch_bdry_i,theta_i,alpha_i)
  endif

  omega_i_axis = abs(baxis)*charge_gk(1)/mass_gk(1)
  rho_i = sqrt(tgk0(1)*kev/mass_gk(1))/omega_i_axis
  if(fk_switch==1) dtao_fk = dt_omega_i_axis/omega_i_axis/tn_fk
  dt_second = dt_omega_i_axis/omega_i_axis
  if(myid==0) write(*,*) 'dt (seconds)=', dt_second
  if(myid==0) write(*,'(A40, 10ES16.4)') 'Gyro-frequency (MHz): ', abs(baxis)*charge_gk/mass_gk/10**6
  if(myid==0) write(*,'(A40, 10ES16.4)') 'Parallel CFL condition: dt*vt/dz', dt_second*vthermal/(r_axis*qpsi(1)*(twopi/mpar))
  if(myid==0) write(*,*) 'First radial sine harmonic: kr*rho_i=', pi/minor_r_width*rho_i
  k_binormal1 = nsegment*abs(qfunc(radcor_fixed))/minor_r_radcor(radcor_fixed)*rho_i
  k_binormal2 = nsegment*abs(baxis)/(GSpsi_prime*&
       & (grad_psi(1,j_fixed)+grad_psi(mpol/2,j_fixed))/two)*rho_i
  if(myid==0) write(*,*) 'k_binorm*rhoi1=', k_binormal1, 'k_binorm*rhoi2=', k_binormal2
  !if(myid==0) write(*,*) 'number of radial harmonics that should be included (pi*shear0*k_binormal/kr1)=',&
  !     & pi*0.84*k_binormal1/(pi/minor_r_width*rho_i)

  if(myid==0) write(*,'(A25, 10ES16.4)') 'Species beta at axis=', tgk0*kev*ngk0/(baxis**2/(two*mu0))
  if(myid==0) write(*,'(A20, 10ES16.4)') 'tgk0 (keV)=', tgk0(:)
  if(myid==0) write(*,'(A20, 10ES16.4)') 'ngk0 (m^-3)=', ngk0(:)
  va0 = abs(baxis)/sqrt(mu0*mass_gk(1)*ngk0(1))

  if(myid==0) write(*,*) 'VA0 (10^6m/s)=',va0/(1.d6)
  if(myid==0) write(*,'(A30, 10ES16.4)') 'Thermal speed (10^6m/s)=', vthermal/(1.d6)
  if(myid==0) write(*,'(A30, 10ES16.4)') 'VA0/vthermal=',va0/vthermal
  if(myid==0) write(*,'(A30, 10ES16.4)') 'R0/vthermal (seconds) =', r_axis/vthermal(:)
  if(myid==0) write(*,*) 'compressional Alfven wave freq/omega_i=k_binorma*va0/omega_axis=',k_binormal1/rho_i*va0/omega_i_axis

  if(kstart==0 .and. fk_switch==1) then
     vr_i_integer = vr_i !vr_i_integer is the projection of velocity at t_{n} to the basis vectors at t_{n}
     vz_i_integer = vz_i 
     vphi_i_integer = vphi_i 

     do k = 1, nmarker_i
        !vr_i is initially the the projection of velocity at t_{0} to basis vectors at t_{0}, after the backward pushing, vr_i is the projection of velocity at t_{-1/2} to basis vector at t_{0}
        call backward_half_step_for_boris(sign(1._p_,charge_i),dtao_fk,r_i(k),z_i(k),phi_i(k),vr_i(k),vz_i(k),vphi_i(k)) !push only velocity, to set initial condition for the first step of boris algorithm, using mutiple steps (2nd RK)
!!$        call forward_half_step_for_boris(sign(1._p_,charge_i),dtao_fk,r_i(k),z_i(k),phi_i(k),&
!!$             & vr_i_integer(k),vz_i_integer(k),vphi_i_integer(k),&
!!$             & r_i_mid(k),z_i_mid(k),phi_i_mid(k),vr_i_integer_mid(k),vz_i_integer_mid(k),vphi_i_integer_mid(k)) !push location half-step and then the velocity is projected onto the new local vector basis
        w_i(k) = ps_vol_i(k)*1d-15 !initial weight of markers
     enddo

     call compute_particle_magnetic_coordinates(nmarker_i, r_i, phi_i, z_i, radcor_i, active_i, &
          & touch_bdry_i, theta_i, alpha_i) !so that markers can be sorted and deposited in magnetic coordinates
     call push_ion_orbit_first_step(dtao_fk)
  endif

  call initialize_fft()
  if(kstart > 0 .and. fk_switch==1)  then
     call compute_particle_magnetic_coordinates(nmarker_i,r_i,phi_i,z_i,&
          & radcor_i,active_i,touch_bdry_i,theta_i,alpha_i) !theta of lost markers are not calculated
     call clean_up_lost_markers_fk() !drop lost markers so that we we have smaller particle arrays
  endif

  id_writing_evolution = numprocs/2 !corresponding to theta=0
  if(myid == id_writing_evolution) then
     write(tmp,'(i9.9)') kstart
     open(newunit=file_unit1, file='phi_evolution'//tmp//'.txt')
     open(newunit=file_unit2, file='apara_evolution'//tmp//'.txt')
     open(newunit=file_unit3, file='phi_n_evolution'//tmp//'.txt')
     open(newunit=file_unit4, file='apara_n_evolution'//tmp//'.txt')
  endif

  if(myid == 0) then
     write(tmp,'(i9.9)') kstart
     open(newunit=file_unit5, file='bperp_evolution'//tmp//'.txt')
  endif

  t2=mpi_wtime(); if(myid.eq.0) write(*,*) 'wall_time (seconds) used before calculating polarization matrix=', t2-t1
  call prepare_poisson_matrix()
  call prepare_ampere_matrix()
  t2=mpi_wtime(); if(myid.eq.0) write(*,*) 'wall_time (seconds) used before main time loop=', t2-t1

  allocate(corrector_dt(nmmax))
  allocate(phix_ga(nmmax), phiy_ga(nmmax), phiz_ga(nmmax)) ! _ga stands for "gyro-average"
  allocate(ax_ga(nmmax), ay_ga(nmmax), az_ga(nmmax))
  allocate(ahx_ga(nmmax), ahy_ga(nmmax), ahz_ga(nmmax))
  allocate(ah_ga(nmmax)) 
  allocate(xdrift0(nmmax), ydrift0(nmmax), zdrift0(nmmax))
  allocate(xdrift1(nmmax), ydrift1(nmmax), zdrift1(nmmax))
  allocate(zdrift00(nmmax))
  allocate(mirror_force(nmmax), upar_dot(nmmax))
  allocate(w_new(nmmax), xgc_new(nmmax), zgc_new(nmmax), ygc_new(nmmax), vpar_new(nmmax), upar_new(nmmax))

  allocate(density_left(mtor,nrad), density_right(mtor,nrad)) 
  allocate(jpar_left(mtor,nrad), jpar_right(mtor,nrad))

  do ns = 1, nsm
     call gyro_ring(ns, lost_gc(:,ns), xgc(:,ns), ygc(:,ns), zgc(:,ns), &
          & mu_gk(:,ns), x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns)) 
  enddo

  if(myid==0) call system('mkdir -p ms') ! folder ms is used to store mode structure files
  call MPI_BARRIER(MPI_COMM_WORLD, ierr)

  do kt = kstart+1, kend ! time-advancing
     tsecond = kt*dt_second
     if(myid==numprocs/2 .and. mod(kt-1, 100)==0) write(*,*) 'time-step, phi(mtor/2,nrad/2) =', &
          & kt, potential(mtor/2, nrad/2,1)
     !---- first step of the 2nd order Runge-Kutta-------
     if(fk_switch==1) then
        call fk_push_first_step()
        call deposit_fk(nmarker_i, active_i_mid,radcor_i_mid,theta_i_mid,alpha_i_mid,phi_i_mid,w_i_mid)
     endif
     density_left = zero;  density_right = zero !before the deposition, set the array to zero
     jpar_left = zero; jpar_right = zero
     do ns = 1, nsm ! loop over gk species
        nm = nm_gk(ns)
        call gyro_average(ns, lost_gc(:,ns), x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns), &
             & phix_ga, phiy_ga, phiz_ga, ax_ga, ay_ga, az_ga, ahx_ga, ahy_ga, ahz_ga, ah_ga)
        call compute_drift(ns, lost_gc(:,ns), xgc(:,ns), zgc(:,ns), mu_gk(:,ns), vpar_gk(:,ns), &
             & phix_ga, phiy_ga, phiz_ga, ax_ga, ay_ga, az_ga, ahx_ga, ahy_ga, ahz_ga, &
             & xdrift0, zdrift0, ydrift0, mirror_force, upar_dot, zdrift00, xdrift1, zdrift1, ydrift1)
        if(mod(kt-1, 100)==0)  call compute_particle_and_heat_flux((kt-1)*dt_second, ns, lost_gc(:, ns), &
             & mu_gk(:,ns), vpar_gk(:,ns), w_gk(:,ns), xgc(:,ns), zgc(:,ns), xdrift1(:), xdrift0(:))
        if(mod(kt-1, 100)==0) call compute_entropy((kt-1)*dt_second, ns, lost_gc(:, ns), w_gk(:,ns), xgc(:,ns), v_gk(:,ns))
        call push_gk_weight(ns, lost_gc(:,ns), one_half*dtao_gk(ns), xgc(:,ns),&
             & vpar_gk(:,ns), v_gk(:,ns), xdrift0, ydrift0, zdrift0, zdrift00, &
             & mirror_force, xdrift1, ydrift1, zdrift1, &
             & phix_ga, phiy_ga, phiz_ga, ahx_ga, ahy_ga, ahz_ga, ah_ga, w_gk(:,ns), w_gk_mid(:,ns))
        call push_gc(ns, lost_gc(:,ns), one_half*dtao_gk(ns), xdrift0, zdrift0, ydrift0, mirror_force, upar_dot, ah_ga, &
             & xdrift1, zdrift1, ydrift1, xgc(:,ns), zgc(:,ns), ygc(:,ns), vpar_gk(:,ns), upar_gk(:,ns), &
             & w_gk_mid(:,ns), xgc_mid(:,ns), zgc_mid(:,ns), ygc_mid(:,ns), vpar_gk_mid(:,ns), upar_gk_mid(:,ns), &
             & refilled=refilled_mid(:,ns))

        lost_gc(1:nm,ns) = lost_gc(1:nm,ns) .or. xgc_mid(1:nm,ns)>xupp .or. xgc_mid(1:nm,ns)<xlow
        call sort_gk_markers(ns, zgc_mid(:,ns), step=1)

        call gyro_ring(ns, lost_gc(:,ns), xgc_mid(:,ns), ygc_mid(:,ns),  zgc_mid(:,ns), &
             & mu_gk(:,ns),  x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns))
        call deposit_gk(ns, lost_gc(:,ns), vpar_gk_mid(:,ns), w_gk_mid(:,ns), &
             & x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns),  &
             & density_left, density_right, jpar_left, jpar_right)
     enddo

     call solve_poisson(density_left, density_right, potential, phix, phiy, phiz, phi_dft)
     if(adiabatic_electrons .eqv. .false.) then ! EM case, so Ampere's law needs to be solved.
        apara_s_old = apara_s
        call apara_s_evolution(apara_s_old(:,:,1), apara_s(:,:,1), phiz, 0.5_p_*dtao_main)
        call solve_ampere(1, jpar_left, jpar_right, apara_s, apara_h, apara, ax, ay, az, ahx, ahy, ahz, apara_dft)
     endif
     !---------------second step of 2nd order Runge-Kutta------------------------
     if(fk_switch==1) then
        call fk_push_second_step()
        call deposit_fk(nmarker_i, active_i, radcor_i, theta_i, alpha_i, phi_i, w_i_star)
     endif
     density_left = zero; density_right = zero
     jpar_left = zero; jpar_right = zero
     do ns = 1, nsm
        nm = nm_gk(ns)
        call gyro_average(ns, lost_gc(:,ns), x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns), &
             & phix_ga, phiy_ga, phiz_ga, ax_ga, ay_ga, az_ga, ahx_ga, ahy_ga, ahz_ga, ah_ga)
        call compute_drift(ns, lost_gc(:,ns), xgc_mid(:,ns), zgc_mid(:,ns), mu_gk(:,ns), vpar_gk_mid(:,ns), &
             &  phix_ga, phiy_ga, phiz_ga, ax_ga, ay_ga, az_ga, ahx_ga, ahy_ga, ahz_ga, &
             & xdrift0, zdrift0, ydrift0, mirror_force, upar_dot, zdrift00, xdrift1, zdrift1, ydrift1)

        ! A midpoint refill starts a new orbit segment with zero perturbation weight.
        ! Use that state as the corrector base and advance only the remaining half-step.
        corrector_dt(1:nm) = dtao_gk(ns)
        do k = 1, nm
           if (.not. refilled_mid(k,ns)) cycle
           corrector_dt(k) = one_half*dtao_gk(ns)
           xgc(k,ns) = xgc_mid(k,ns)
           zgc(k,ns) = zgc_mid(k,ns)
           ygc(k,ns) = ygc_mid(k,ns)
           vpar_gk(k,ns) = vpar_gk_mid(k,ns)
           upar_gk(k,ns) = upar_gk_mid(k,ns)
           w_gk(k,ns) = w_gk_mid(k,ns)
        enddo

        call push_gk_weight(ns, lost_gc(:,ns), dtao_gk(ns),  xgc_mid(:,ns), &
             & vpar_gk_mid(:,ns), v_gk(:,ns), xdrift0, ydrift0, zdrift0, zdrift00, &
             & mirror_force, xdrift1, ydrift1, zdrift1, &
             & phix_ga, phiy_ga, phiz_ga, ahx_ga, ahy_ga, ahz_ga, ah_ga, w_gk(:,ns), w_new(:), marker_dt=corrector_dt)
        w_gk(1:nm, ns) = w_new(1:nm) ! update
        call push_gc(ns, lost_gc(:,ns), dtao_gk(ns), xdrift0, zdrift0, ydrift0, mirror_force, upar_dot, ah_ga, &
             & xdrift1, zdrift1, ydrift1, xgc(:,ns), zgc(:,ns), ygc(:,ns), vpar_gk(:,ns), upar_gk(:,ns), &
             & w_gk(:,ns), xgc_new(:), zgc_new(:), ygc_new(:), vpar_new(:), upar_new(:), marker_dt=corrector_dt)
        xgc(1:nm, ns) = xgc_new(1:nm) ! Update
        zgc(1:nm, ns) = zgc_new(1:nm) ! Update
        ygc(1:nm, ns) = ygc_new(1:nm) ! Update
        vpar_gk(1:nm, ns) = vpar_new(1:nm) ! Update
        upar_gk(1:nm, ns) = upar_new(1:nm)! Update

        lost_gc(1:nm,ns) = lost_gc(1:nm,ns) .or. xgc(1:nm,ns)>xupp .or. xgc(1:nm,ns)<xlow 
        call sort_gk_markers(ns, zgc(:,ns), step=2)

        call gyro_ring(ns, lost_gc(:,ns), xgc(:,ns), ygc(:,ns), zgc(:,ns), &
             & mu_gk(:,ns), x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns))
        call deposit_gk(ns, lost_gc(:,ns), vpar_gk(:,ns), w_gk(:,ns), &
             & x_ring(:,:,ns), y_ring(:,:,ns), z_ring(:,:,ns), &
             density_left, density_right,  jpar_left, jpar_right)
        !if(mod(kt,1000)==0) call count_lost_markers_gk(ns)
     enddo

     call solve_poisson(density_left, density_right, potential, phix, phiy, phiz, phi_dft)
     if(adiabatic_electrons .eqv. .false.) then
        call apara_s_evolution(apara_s_old(:,:,1), apara_s(:,:,1), phiz, dtao_main)
        call solve_ampere(2, jpar_left, jpar_right, apara_s, apara_h, apara, ax, ay, az, ahx, ahy, ahz, apara_dft)
        call apara_resplit_and_weight_pullback(w_gk, lost_gc, apara, apara_s, apara_h, ahx, ahy, ahz) !at the end of each time-step
     endif
     !--------end of the second step of the 2nd RK---------

     ! Particle pusher and field solver finish one full time step. The following are diagnosis:
     if(myid == id_writing_evolution .and. mod(kt-1, 10)==0) then
        !call mode_evolution(kt*dt_second, potential(:,:,1)-antenna(:,:,1), mtor, nrad, file_unit1)
        call mode_evolution(kt*dt_second, potential(:,:,1), mtor, nrad, file_unit1)
        call nharmonic_evolution(kt*dt_second, phi_dft, file_unit3)
        if(adiabatic_electrons .eqv. .false.) then
           call mode_evolution(kt*dt_second, apara(:,:,1),     mtor, nrad, file_unit2)
           call nharmonic_evolution(kt*dt_second, apara_dft, file_unit4)
        endif
     endif

     if(myid==0 .and. mod(kt-1, 100)==0) call bperp_perturbation(kt*dt_second, file_unit5) 

     if(TCLR==0 .and. mod((kt-1), iplot_mode_structure)==0) then
        ! call mode_structure_in_xy_plane(kt, GCLR, potential(:,:,1), 'Phi')
        ! call mode_structure_in_xy_plane(kt, GCLR, apara(:,:,1), 'Apara')
        ! call mode_structure_in_xz_plane(kt, potential(:,:,1), 'Phi')
        ! call mode_structure_in_xz_plane(kt, apara(:,:,1), 'Apara')
        ! call mode_structure_in_yz_plane(kt, potential(:,:,:), 'Phi')
        ! call mode_structure_in_yz_plane(kt, apara(:,:,:), 'Apara')

        !call mode_structure_in_poloidal_plane(kt, potential(:,:, :)-antenna, 'Phi')
        call mode_structure_in_poloidal_plane(kt, potential(:,:, :), 'Phi')
        call mode_structure_in_poloidal_plane(kt, apara(:,:, :), 'Apara')
        ! call nharmonics_in_poloidal_plane(kt, phi_dft, 'Phi')
        ! call nharmonics_in_poloidal_plane(kt, apara_dft, 'Apara')
     endif

  enddo !-----------time advancing loop---------

  if(myid == id_writing_evolution) then
     close(file_unit1)
     close(file_unit2)
     close(file_unit3)
     close(file_unit4)
  endif
  if(myid==0) close(file_unit5)
  if(store_restart_data .eqv. .true.) call write_data_for_restarting(kend)

1234 call cpu_time(tarray(2))  !total CPU time used by all threads of each process

  t2 = mpi_wtime()
  if (myid==0) write(*,*) 'Total CPU time of all threads of MPI process 0 (seconds): ', tarray(2)-tarray(1)
  if (myid==0) write(*,*)  'MPI_wall_time (seconds)=',  t2 - t1, 'Hours =', (t2 - t1)/3600

  call MPI_FINALIZE(ierr)
end program main


subroutine read_parameters()
  use constants, only: p_
  use control_parameters, only: kstart,kend,dt_omega_i_axis, &
       &  poloidal_angle_type,iplot_mode_structure,&
       & n0_radial_filter, store_restart_data, &
       & fk_switch, space_charge_switch, adiabatic_electrons, &
       &   diagnosis, ismooth, nh_min, nh_max, polarization_method, mfilter
  use magnetic_coordinates, only: nrad,mpol,mtor, mpar, x_inner, x_outer, x_bdry_coordinate, nsegment
  use domain_decomposition, only: myid
  use gk_module, only : nsm
  use mpi
  implicit none
  integer:: u,ierr
  namelist/control_nmlt/kstart,kend,dt_omega_i_axis, &
       & iplot_mode_structure,&
       & n0_radial_filter, store_restart_data, &
       & poloidal_angle_type,nsegment, nrad, mpol,mtor,x_inner, x_outer, x_bdry_coordinate, mpar, &
       & fk_switch, space_charge_switch, adiabatic_electrons, &
       &  nh_min, nh_max, diagnosis, ismooth, nsm, polarization_method, mfilter

  open(newunit=u,file='input.nmlt')
  read(u,control_nmlt)
  close(u)
  if(myid==0)  write(*,control_nmlt)
end subroutine read_parameters
