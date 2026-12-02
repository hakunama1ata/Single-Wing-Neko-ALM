!-------------------------------------------------------------------------------------------------
!User-defined module for a rectangular tapered wing with linear twist implemented using ALM
!Stages of the Implementation:
!1. Define the geometry of the wing and the actuator positions
!2. Initialise ALM Positions and read polar data
!3. Register ALM Fields and initialise kernel normalisation
!4. Compute local velocity, AoA and interpolate polar 
!5. Calculate aerodynamic forces
!6. Spread forces back to the mesh using gaussian kernel
!7. Check global force conservation
!--------------------------------------------------------------------------------------------------
module user

  use neko
  use mpi_f08,  only: mpi_allreduce, mpi_bcast, mpi_in_place, mpi_sum, mpi_integer
  use comm,     only: neko_comm, mpi_real_precision, pe_rank

  implicit none
  private
  public :: user_setup
  
  !Wing parameters : Rectangular tapered wing with linear twist
  integer, parameter :: nspan
  real(rp) :: xwing_center
  real(rp):: ywing
  real(rp) :: zwing
  real(rp) :: span
  real(rp):: chord_root
  real(rp):: chord_tip
  real(rp):: twist_root
  real(rp):: twist_tip
  real(rp):: dx

  real(rp), save :: actuator_position(3,nspan)
  integer, save :: npolar = 0
  real(rp), allocatable, save :: polar_alpha(:), polar_cl(:), polar_cd(:)

  real(rp) :: smearing_parameter_epsilon
  real(rp) :: rad_cutoff


contains
  subroutine user_setup(user)
    type(user_t), intent(inout) :: user
    user%startup              => wing_startup
    user%initial_conditions => initial_conditions
    user%source_term       => wing_source
  end subroutine user_setup
  
  subroutine wing_startup(params)
    type(json_file), intent(inout) :: params
    integer :: i
    
    !Check and abort if the backend is GPU since ALM is not implemented for GPU maybe later ! to be clarified -------!
    if (NEKO_BCKND_DEVICE == 1) call neko_error('Wing startup not implemented for GPU backend')
    !add json_get calls to read in the wing parameters from the input file and remove the pre declared variable values---!
    call json_get(params, 'case.alm.nspan', nspan)
    call json_get(params, 'case.alm.xwing_center', xwing_center)
    call json_get(params, 'case.alm.ywing', ywing)
    call json_get(params, 'case.alm.zwing', zwing)
    call json_get(params, 'case.alm.span', span)
    call json_get(params, 'case.alm.chord_root', chord_root)
    call json_get(params, 'case.alm.chord_tip', chord_tip)
    call json_get(params, 'case.alm.twist_root', twist_root)
    call json_get(params, 'case.alm.twist_tip', twist_tip)
    call json_get(params, 'case.alm.smearing_parameter_epsilon', smearing_parameter_epsilon)
    call json_get(params, 'case.alm.rad_cutoff', rad_cutoff)
    !Add if loops to call error in case of missing parameters or invalid inputs
    dx = span/real(nspan,rp)
    sqr_epsilon = smearing_parameter_epsilon**2
    rad_cutoff = 3.0_rp*smearing_parameter_epsilon
    sqr_rad_cutoff = rad_cutoff**2
    pi_const = (pi**1.5_rp) * smearing_parameter_epsilon**3

    !allocate arrays whose size depend on nspan

    do i = 1, nspan
      !put each actuator point at the centre of its spanwise segment.
      !currently actuatpt line therefore runs along x
      actuator_position(1,i)  = -span/2.0_rp + (real(i,rp)-0.5_rp)*dx
      actuator_position(2,i)  = ywing
      actuator_position(3,i)  = zwing
    end do

    call read_polar()

  end subroutine wing_startup

  subroutine read_polar()
    npolar = 7
    allocate(polar_alpha(npolar))
    allocate(polar_cl(npolar))
    allocate(polar_cd(npolar))

    !Placeholder polar data to be ideally switched with a file read in the future
    !Add mpi_bcast to broadcast polar data to all ranks if the polar data is read in by rank 0
    polar_alpha = [ -10.0_rp, -5.0_rp, 0.0_rp, 5.0_rp, 10.0_rp, 15.0_rp, 20.0_rp ]
    polar_cl    = [ -0.5_rp, 0.0_rp, 0.5_rp, 1.0_rp, 1.2_rp, 1.1_rp, 0.8_rp ]
    polar_cd    = [ 0.05_rp, 0.02_rp, 0.01_rp, 0.02_rp, 0.04_rp, 0.08_rp, 0.15_rp ]

  end subroutine read_polar
  
  subroutine interpolate_polar(alpha_deg, cl_val, cd_val)
    real(rp), intent(in)  :: alpha_deg
    real(rp), intent(out) :: cl_val, cd_val
    real(rp) :: j
    integer :: i

    !Linear interpolation of polar data
    if (alpha_deg <= polar_alpha(1)) then
      cl_val = polar_cl(1); cd_val = polar_cd(1); return
    end if
    
    if (alpha_deg >= polar_alpha(npolar)) then
      cl_val = polar_cl(npolar); cd_val = polar_cd(npolar); return
    end if

    do i = 1, npolar -1 
      if ((alpha_deg >= polar_alpha(i))) .and. ((alpha_deg <= polar_alpha(i+1))) then
        j = (alpha_deg - polar_alpha(i)) / (polar_alpha(i+1) - polar_alpha(i))
        cl_val = polar_cl(i) + j * (polar_cl(i+1) - polar_cl(i))
        cd_val = polar_cd(i) + j * (polar_cd(i+1) - polar_cd(i))
        return
      end if
    end do

    call neko_error('interpolate_polar: failed')

  end subroutine interpolate_polar

  subroutine register_alm_fields(dm)
    type(dofmap_t), intent(in) :: dm
    integer :: a, b

    if (fields_ready) return
    !register ALM fields to store aerodynamic forces on neko mesh

    call neko_registry%add_field(dm, 'alm_fx')
    call neko_registry%add_field(dm, 'alm_fy')
    call neko_registry%add_field(dm, 'alm_fz')
    call neko_registry%add_field(dm, 'alm_force')

    call field_rzero(neko_registry%get_field(dm, 'alm_fx'))
    call field_rzero(neko_registry%get_field(dm, 'alm_fy'))
    call field_rzero(neko_registry%get_field(dm, 'alm_fz'))
    call field_rzero(neko_registry%get_field(dm, 'alm_force'))

    b = size(dm%x,4)

    if (.not. allocated(elem_box)) then 
      allocate(elem_box(6,b))
    end if
    
    do a = 1, b
      elem_box(1,a) = minval(dm%x(:,:,:,a))
      elem_box(2,a) = maxval(dm%x(:,:,:,a))
      elem_box(3,a) = minval(dm%y(:,:,:,a))
      elem_box(4,a) = maxval(dm%y(:,:,:,a))
      elem_box(5,a) = minval(dm%z(:,:,:,a))
      elem_box(6,a) = maxval(dm%z(:,:,:,a))
    end do

    fields_ready = .true.

  end subroutine register_alm_fields

  subroutine init_kernel_mass(dm)
    type(dofmap_t), intent(in) :: dm

    !initialise kernel mass for ALM force spreading
  end subroutine init_kernel_mass

  subroutine initial_conditions(scheme_name, fields)
    type(time_state_t), intent(in) :: time

    call register_alm_fields(neko_user_access%case%fluid%dm)
    call register_alm_fields(neko_user_access%case%fluid%dm)

  end subroutine initial_conditions

  subroutine wing_source(scheme_name, rhs, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time

    type(field_t), pointer :: u_fld, v_fld, w_fld
    type(field_t), pointer :: fx, fy, fz
    type(field_t), pointer :: alm_fx, alm_fy, alm_fz, alm_force
    !add functions to compute local velocity, AoA, interpolate polar and calculate aerodynamic forces
    !add functions to spread forces back to the mesh using gaussian kernel

  end subroutine wing_source

  !maybe a logical function to check if the GLL nodes is within the ALM domain using a cutoff radius (rad_cutoff) 
end module user

    

