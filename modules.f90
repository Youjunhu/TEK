module constants
  implicit none
  save
  integer,parameter:: p_=kind(1.0d0) !precision
  real(p_),parameter :: coulomb_log=15._p_ !assumed to be a constant
  real(p_),parameter :: kev=1.6022d-16   !unit J
  real(p_),parameter :: Mev=1.6022d-13   !unit J
  real(p_),parameter :: elementary_charge=1.6022d-19   !in unit of Coulomb
  real(p_),parameter :: epsilon0=8.8542d-12 !Permittivity of free space 
  real(p_),parameter :: pi = acos(-1.0_p_)
  real(p_),parameter :: twopi=pi*2.0_p_
  real(p_),parameter :: fourpi=pi*4.0_p_
  real(p_),parameter :: half_pi=pi*0.5_p_
  real(p_),parameter :: mu0=fourpi*1.0d-7 !permeability in SI unit
  real(p_),parameter :: zero=0.0_p_
  real(p_),parameter :: one=1.0_p_
  real(p_),parameter :: two=2.0_p_
  real(p_),parameter :: three=3.0_p_
  real(p_),parameter :: four=4.0_p_
  real(p_),parameter :: five=5.0_p_
  real(p_),parameter :: six=6.0_p_
  real(p_),parameter :: seven=7.0_p_
  real(p_),parameter :: eight=8.0_p_
  real(p_),parameter :: nine=9.0_p_
  real(p_),parameter :: ten=10.0_p_
  real(p_),parameter :: eleven=11.0_p_
  real(p_),parameter :: twelve=12.0_p_
  real(p_),parameter :: thirteen=13.0_p_
  real(p_),parameter :: fourteen=14.0_p_
  real(p_),parameter :: fifteen=15.0_p_
  real(p_),parameter :: one_half=0.5_p_
  real(p_),parameter :: one_third=one/three
  real(p_),parameter :: one_fifth=0.2_p_
  real(p_),parameter :: three_halfs=1.5_p_
  real(p_),parameter :: c=299792458d0 !speed of light in vaccuum
  real(p_),parameter:: atom_mass_unit=1.660539066d-27  !kg
  complex(p_), parameter :: ii=(0.0_p_, 1._p_) 
end module constants

module environment
  use constants, only : p_
  implicit none
  real(p_) :: dt_second, tsecond
end module environment

module normalizing
  use constants, only : p_
  implicit none
  save
  real(p_), parameter :: Ln=1.0d0 !length unit (in unit of meter), do not change the value because I have assumed this value (1.0) in some parts of the code
  real(p_), parameter :: bn=1.0d0 !nmagnetic field strength (in unit of Tesla), do not change the value
  real(p_) :: tu  !temperature unit in keV
  real(p_) :: nu !SI unit (m^-3)
  real(p_) :: qu   !elementary_charge  in SI unit (Coulomb)
  real(p_) :: vu !in SI unit
  real(p_) :: dtao_main
end module normalizing

module  poloidal_flux_2d !poloidal flux and its partial derivatives in (R,Z) plane
  use constants,only:p_
  implicit none
  save
  integer:: nx, nz !number of gridpoints in R and Z directions (specified in G-file)
  real(p_), dimension(:), allocatable :: xarray, zarray ! R and Z array
  real(p_), dimension(:,:), allocatable :: psi !psi is related to poloidal magnetic field by Bp=\nabla{psi}\times\nabla{phi}
  real(p_),dimension(:,:),allocatable :: psi_x, psi_z  !partial derivatives
  real(p_),dimension(:,:),allocatable :: psi_xx, psi_zz, psi_xz, psi_zx !partial derivatives
  real(p_),dimension(:,:),allocatable :: psi_gradient, y2a_gradient
  !strength of the gradient of the poloidal flux, y2a_gradient is the second derivative array used in 2D spline interpolation
  real(p_), dimension(:,:), allocatable :: y2a_psi, y2a_psi_x,y2a_psi_z,y2a_psi_xx,y2a_psi_zz,y2a_psi_xz,y2a_psi_zx
  ! y2a_* is the second derivative array used in 2D spline interpolation
end module poloidal_flux_2d


module radial_module
  use constants, only: p_
  implicit none
  save
  integer :: npsi
  real(p_) :: r_axis, z_axis, baxis, psi_axis, psi_lcfs, minor_a, sign_bphi
  integer :: j_fixed
  real(p_) :: radcor_fixed !the radcor of the center of computational region
  real(p_), dimension(:), allocatable :: fpsi, ffprime, fprime, qpsi
  real(p_), dimension(:), allocatable :: pressure, pprime
  real(p_), dimension(:), allocatable :: psi_1d, pfn_npsi, tfn_npsi
  real(p_), dimension(:), allocatable :: q_with_sign
  real(p_), dimension(:), allocatable :: qrad
end module radial_module

module boundary
  use constants, only: p_
  save
  integer :: nlim, np_lcfs
  real(p_), dimension(:), allocatable :: rlim, zlim, x_lcfs, z_lcfs
end module boundary


module domain_decomposition
  use constants, only: p_
  implicit none
  integer :: numprocs, myid, nvp
  integer :: GRID_COMM, TUBE_COMM
  integer :: GCLR, TCLR, ntube, my_left, my_right, my_left2, my_right2
  integer :: multi_eq_cells
  !1D domain decomposion along theta coordinates, a processor treats [theta_start, theta_start+dtheta2]
  real(p_) :: dtheta2, theta_start 
  integer :: ipol_eq !index of theta_start in the equilibrium zgrid
  real(p_), allocatable :: dvol(:)
end module domain_decomposition

module control_parameters
  use constants, only: p_
  implicit none
  save
  integer  :: kstart,kend
  real(p_) :: dt_omega_i_axis
  character(100):: poloidal_angle_type, polarization_method
  logical :: adiabatic_electrons, mfilter
  logical :: store_restart_data
  integer  :: iplot_mode_structure
  logical  :: n0_radial_filter  ! if true, filter the n=0 harmonic to remove low kx components
  logical  :: diagnosis ! if ture, output additional testing information
  integer  :: order_faraday_scheme
  integer :: space_charge_switch, fk_switch
  integer :: ismooth
  integer :: nh_min !non-negative integer
  integer :: nh_max !non-negative integer, nh_max musch be larger than or equal to nh_min
  !toroidal harmonics included are exp(i*nsegment*y) with i = nh_min, ..., nh_max and i = -nh_max, ..., -nh_min
end module control_parameters


module perturbation_field
  use constants, only: p_, zero
  implicit none
  save
  real(p_), dimension(:,:,:), allocatable :: potential, phix, phiy, phiz !electrostatic potential and its derivatives
  complex(p_), allocatable :: phi_dft(:,:)
  real(p_), dimension(:,:,:), allocatable :: apara, ax, ay, az !parallel component of the vector potnetial and its derivative
  complex(p_), allocatable :: apara_dft(:,:)
  real(p_), dimension(:,:,:), allocatable :: apara_h, apara_s, apara_s_old !used in the mixed-variable pullback method
  real(p_), dimension(:,:,:), allocatable :: ahx, ahy, ahz

  real(p_), allocatable :: antenna(:,:,:)
  real(p_), dimension(:,:), allocatable :: ef_cyl_r_left,ef_cyl_z_left,ef_cyl_phi_left
  real(p_), dimension(:,:), allocatable :: ef_cyl_r_right,ef_cyl_z_right,ef_cyl_phi_right

contains

  subroutine allocate_field_matrix(m, n)
    implicit none
    integer, intent(in) :: m, n !toroidal, radial

    allocate(potential(m, n, 2)) ! (:,:,1) is at the left-boundary of the present z-cell, (:,:,2) is at the right-boundary
    allocate(phix(m, n, 2)) !dphi/dx
    allocate(phiy(m, n, 2)) !dphi/dy
    allocate(phiz(m, n, 2)) !dphi/dz
    allocate(phi_dft(0:m-1, n-2)) 

    allocate(apara  (m,n,2))
    allocate(apara_h(m,n,2))
    allocate(apara_s(m,n,2))
    allocate(apara_s_old(m,n,2))
    allocate(ax(m,n,2)) !dApar/dx
    allocate(ay(m,n,2)) !dApar/dy
    allocate(az(m,n,2)) !dApar/dz
    allocate(ahx(m,n,2)) !dApar_h/dx
    allocate(ahy(m,n,2)) !dApar_h/dy
    allocate(ahz(m,n,2)) !dApar_h/dz
    allocate(apara_dft(0:m-1, n-2))

    !allocate(antenna(m, n,2), source=zero) 
    allocate(ef_cyl_r_left(m+1,n))
    allocate(ef_cyl_z_left(m+1,n))
    allocate(ef_cyl_phi_left(m+1,n))
    allocate(ef_cyl_r_right(m+1,n))
    allocate(ef_cyl_z_right(m+1,n))
    allocate(ef_cyl_phi_right(m+1,n))

  end subroutine allocate_field_matrix

end module perturbation_field
