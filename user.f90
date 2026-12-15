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
      actuator_position(1,i)  = -span/2.0_rp + (real(i,rp)-0.5_rp)*dx + xwing_center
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

    if (fields_ready) return
    !register ALM fields to store aerodynamic forces on neko mesh
    call neko_registry%add_field(dm, 'alm_fx', ignore existing = .true.)
    call neko_registry%add_field(dm, 'alm_fy', ignore existing = .true.)
    call neko_registry%add_field(dm, 'alm_fz', ignore existing = .true.)
    call neko_registry%add_field(dm, 'alm_force')

    call field_rzero(neko_registry%get_field(dm, 'alm_fx'))
    call field_rzero(neko_registry%get_field(dm, 'alm_fy'))
    call field_rzero(neko_registry%get_field(dm, 'alm_fz'))
    call field_rzero(neko_registry%get_field(dm, 'alm_force'))
    fields_ready = .true.
  end subroutine register_alm_fields

  subroutine init_kernel_mass(dm)
    type(dofmap_t), intent(in) :: dm
    real(rp) :: norm(nspan), xyz(3), r2, w
    integer :: i, j, k, e, ni, nj, nk, ne, m, ierr

    if (mass_ready) return

    fluid_rho = neko_user_access%case%fluid%rho%x(1,1,1,1)
    if (fluid_rho <= 0.0_rp) call neko_error('Wing ALM: invalid rho')

    ni = size(dm%x, 1)
    nj = size(dm%x, 2)
    nk = size(dm%x, 3)
    ne = size(dm%x, 4)

    allocate (bbox(6,ne))
    do e = 1, ne
      bbox(1,e) = minval(dm%x(:,:,:,e))
      bbox(2,e) = maxval(dm%x(:,:,:,e))
      bbox(3,e) = minval(dm%y(:,:,:,e))
      bbox(4,e) = maxval(dm%y(:,:,:,e))
      bbox(5,e) = minval(dm%z(:,:,:,e))
      bbox(6,e) = maxval(dm%z(:,:,:,e))
    end do
    !initialise kernel mass for ALM force spreading
    associate(xm => dm%x, ym => dm%y, zm => dm%z, &
              B_arr => neko_user_access%case%fluid%c_Xh%B)
      
      node_count = 0
      h_max = 0.0_rp

      do m = 1, span
        do e = 1, ne
          if (.not. is_within_alm_domain(actuator_position(:,m), rad_cutoff, bbox(:,e))) cycle

          if (ni > 1) then
            h_elem = maxval(abs(xm(2:ni,:,:,e) - xm(1:ni-1,:,:,e)))
            h_max = max(h_max, h_elem)
          end if
          if (nj > 1) then
            h_elem = maxval(abs(ym(:,2:nj,;,e) - ym(:,1:nj-1,:,e)))
            h_max = max(h_max, h_elem)
          end if
          if (nk > 1) then
            h_elem = maxval(abs(zm(:,:,2:nk,e) - zm(:,:,1:nk-1,e)))
            h_max = max(h_max, h_elem)
          end if

          do k = 1, nk
            do j = 1, nj
              do i = 1, ni
                dx_p = xm(i,j,k,e) - actuator_position(1,m)
                dy_p = ym(i,j,k,e) - actuator_position(2,m)
                dz_p = zm(i,j,k,e) - actuator_position(3,m)
                r2 = dx_p*dx_p + dy_p*dy_p + dz_p*dz_p
                if (r2 < sqr_rad_cutoff) node_count(m) = node_count(m)+1
              end do
            end do
          end do           
        end do
      end do

      allocate(strip_ptr(span+1))
      strip_ptr(1) = 1
      do m = 1, span
        strip_ptr(m+1) = strip_ptr(m) + node_count(m)
      end do
      nnz = strip_ptr(span+1) - 1

      allocate(node_idx(4, max(1, nnz)))
      allocate(w_sample(max(1,nnz)))
      allocate(w_spread(max(1,nnz)))

      raw_mass = 0.0_rp
      do m = 1, span
        idx = strip_ptr(m)
        do e = 1, ne
          if (.not. is_within_alm_domain(actuator_position(:,m), rad_cutoff, bbox(:,e))) cycle

          do k = 1, nk
            do j = 1, nj
              do i = 1, ni
                dx_p = xm(i,j,k,e) - actuator_position(1,m)
                dy_p = ym(i,j,k,e) - actuator_position(2,m)
                dz_p = zm(i,j,k,e) - actuator_position(3,m)
                r2 = dx_p*dx_p + dy_p*dy_p + dz_p*dz_p
                if (r2 >= sqr_rad_cutoff) cycle

                g = exp(-r2/eps2)
                node_idx(:, idx) = [i, j, k, e]
                w_sample(idx) = g * B_arr(i,j,k,e)
                w_spread(idx) = g
                raw_mass(m) = raw_mass(m) + w_sample(idx)
                idx = idx + 1
              end do 
            end do
          end do          
        end do
      end do
    end associate
    deallocate(bbox)

    call mpi_allreduce(mpi_in_place, raw_mass, span, &
                       mpi_real_precision, mpi_sum, neko_comm, ierr)
    if (ierr /=0) call neko_error('Wing ALM: MPI kernel reduce failed')

    call mpi_allreduce(mpi_in_place, h_max, 1, &
                       mpi_real_precision, mpi_max, neko_comm, ierr)
    if (ierr /=0) call neko_error('WING ALM: MPI h_max reduce failed')

    do m = 1, span
      if (raw_mass(m) <= tiny(1.0_rp)) then
        call neko_error('Wing ALM: strip outside mesh or eps too small')
      end if

      do idx = strip_ptr(m), strip_ptr(m+1) - 1
        w_spread(idx) = w_spread(idx) / (fluid_rho * raw_mass(m))
      end do

      norm(m) = raw_mass(m) / pi15_e3
      if (pe_rank ==0 .and. (norm(m) < 0.90_rp .or. norm(m) > 1.10_rp)) then
        write(*,'(A,IO,A,F7.4)') 'Wing Warning: strip ', m, 'kernel norm=',
      end if
    end do

    mass_ready = .true.

    call mpi_allreduce(nnz, nnz_tot, 1, mpi_-integer, mpi_sum, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI nnz reduce failed')

    if (pe_rank == 0) then
      write(*,'(A,F6.4,A,F6.4,A,F6.4,A,F6.4)') &
        'Wing Kernel rho=', fluid_rho, &
        ' norm min=', minval(norm), &
        ' norm max=', maxval(norm), &
        ' h_gll_max=', h_max
      write(*,'(A,I0,A,F8.1)') 'Wing Kernel: stored nodes(all ranks)=', nnz_tot, &
        ' per strip=', real(nnz_tot, rp)/ real(span, rp)
      if (eps<2.0_rp*h_max) then
        write(*,'(A,F6.4,A,F6.4)') &
          'Wing Warning: eps=', eps, ' < 2*h_gll_max=', 2.0_rp*h_max
      end if
    end if 
  
  end subroutine init_kernel_mass

  subroutine initial_conditions(scheme_name, fields)
    character(len=*), intent(in) :: scheme_name
    type(field_list_t), intent(inout) :: fields
    type(field_t), pointer :: u, v, w

    if (scheme_name /= 'fluid') return
    
    u => fields%get('u')
    v => fields%get('v')
    w => fields%get('w')

    call register_alm_fields(u%dof)

    call field_cfill(u, u_inf)
    call field_cfill(v, v_inf)
    call field_cfill(w, w_inf)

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

  !maybe a logical function to check if the GLL nodes is within the ALM domain using a cutoff radius (rad_cutoff) 
  pure logical function is_within_alm_domain(center, radius, bbox)
    real(rp), intent(in) :: center(3), radius, bbox(6)
    
    is_within_alm_domain = .not. ( &
      center(1)+radius < bbox(1) .or. center(1)-radius > bbox(2) .or. &
      center(2)+radius < bbox(3) .or. center(2)-radius > bbox(4) .or. &
      center(3)+radius < bbox(5) .or. center(3)-radius > bbox(6) )
  end function is_within_alm_domain
end module user
 
    

