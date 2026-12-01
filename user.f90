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
  integer, parameter :: nspan       = 24
  real(rp), parameter :: ywing      = 4.0_rp
  real(rp), parameter :: zwing      = 0.0_rp
  real(rp), parameter :: span       = 4.0_rp
  real(rp), parameter :: chord_root = 1.0_rp
  real(rp), parameter :: chord_tip  = 0.7_rp
  real(rp), parameter :: twist_root = 4.0_rp
  real(rp), parameter :: twist_tip  = 0.0_rp
  real(rp), parameter :: dx        = span/real(nspan,rp)
  real(rp), parameter :: u_init = 0.0_rp
  real(rp), parameter :: v_init = 10.0_rp
  real(rp), parameter :: w_init = 0.0_rp

  real(rp), save :: actuator_position(3,nspan)
  integer, save :: npolar = 0
  real(rp), allocatable, save :: polar_alpha(:), polar_cl(:), polar_cd(:)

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

    do i = 1, nspan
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

    !register ALM fields to store aerodynamic forces on neko mesh

  end subroutine register_alm_fields

  subroutine init_kernel_mass
  !Initialise the normalisation of gaussian kernel for ALM force spreading
  !Ensure that the total force is consistent with orginal force
  end subroutine init_kernel_mass

  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: u, v, w

    if (scheme_name /= 'fluid') return

    u   => fields%get('u')
    v   => fields%get('v')
    w   => fields%get('w')

    call register_alm_fields(u%dof)
    
    call field_cfill(u, u_init)
    call field_cfill(v, v_init)
    call field_cfill(w, w_init)

  end subroutine initial_conditions

  subroutine wing_source(scheme_name, rhs, time)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in) :: time

    !Practically speaking a stationary wing is being simuated and one of the force component is assumed to be zero. to be clarified!!
    type(field_t), pointer :: u_fld, v_fld, w_fld
    type(field_t), pointer :: fx, fy, fz
    type(field_t), pointer :: alm_fx, alm_fy, alm_fz, alm_force

  end subroutine wing_source

  
end module user

    

