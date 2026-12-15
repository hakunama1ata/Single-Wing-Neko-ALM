!-------------------------------------------------------------------------------------------------
! User-defined module for a general 3D-oriented tapered wing with linear twist using ALM (CPU)
! Stages of the Implementation:
! 1. Read fluid & wing geometry from .case and build orthonormal wing frame (wing_startup)
! 2. Read variable-length airfoil polar table on rank 0 and broadcast (read_polar)
! 3. Register ALM output fields and build static CSR kernel stencil (register_alm_fields + init_kernel_mass)
! 4. Sample 3D velocity over CSR stencil and project into airfoil plane (wing_source Pass 1-2)
! 5. Evaluate sectional lift/drag and Newton's 3rd Law reaction force (wing_source Pass 2)
! 6. Scatter forces onto sparse CSR GLL nodes and audit conservation (wing_source Pass 3-5)
!
! LIMITATION: the CSR stencil is built once, so the wing must be STATIONARY. A rotating rotor or a
! moving platform needs the stencil (or its weights) rebuilt every step.
!
! Optional case.alm keys (defaults in brackets):
!   symmetric_taper [true]  : true  -> root at wing_center, tips at both ends (eta = |s|/(span/2))
!                             false -> root at the s = -span/2 end, tip at s = +span/2
!   ramp_time       [0.0]   : linear force ramp 0->1 over this physical time [s]; 0 disables it
!-------------------------------------------------------------------------------------------------
module user

  use neko
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi_f08,  only: mpi_allreduce, mpi_bcast, mpi_in_place, &
                      mpi_sum, mpi_max, mpi_integer
  use comm,     only: neko_comm, mpi_real_precision, pe_rank

  implicit none
  private
  public :: user_setup

  ! Wing geometry & orientation (strictly loaded from case.alm)
  integer,  save :: nspan        = -1
  integer,  save :: log_interval = -1
  real(rp), save :: wing_center(3) = 0.0_rp
  real(rp), save :: e_span(3)      = 0.0_rp
  real(rp), save :: e_chord(3)     = 0.0_rp
  real(rp), save :: e_lift(3)      = 0.0_rp
  real(rp), save :: span         = -1.0_rp
  real(rp), save :: chord_root   = -1.0_rp
  real(rp), save :: chord_tip    = -1.0_rp
  real(rp), save :: twist_root   = 0.0_rp
  real(rp), save :: twist_tip    = 0.0_rp
  real(rp), save :: db           = -1.0_rp
  logical,  save :: sym_taper    = .true.
  real(rp), save :: ramp_time    = 0.0_rp

  ! Dynamic airfoil polar table
  character(len=:), allocatable, save :: polar_file
  integer,  save :: npolar = 0
  real(rp), allocatable, save :: polar_alpha(:), polar_cl(:), polar_cd(:)

  ! Gaussian regularization parameters
  real(rp), save :: eps          = -1.0_rp
  real(rp), save :: eps2         = -1.0_rp
  real(rp), save :: r_cut_factor = -1.0_rp
  real(rp), save :: r_cut        = -1.0_rp
  real(rp), save :: cutoff2      = -1.0_rp
  real(rp), save :: pi15_e3      = -1.0_rp

  ! Fluid density (taken from the solver field in init_kernel_mass)
  real(rp), save :: fluid_rho = -1.0_rp

  ! Persistent ALM state & static CSR kernel footprint
  logical,  save :: fields_ready = .false.
  logical,  save :: mass_ready   = .false.

  integer,  allocatable, save :: strip_ptr(:)
  integer,  allocatable, save :: node_idx(:,:)
  real(rp), allocatable, save :: w_sample(:)
  real(rp), allocatable, save :: w_spread(:)

  real(rp), allocatable, save :: act_pos(:,:)
  real(rp), allocatable, save :: raw_mass(:)
  real(rp), allocatable, save :: alpha_strip(:)
  real(rp), allocatable, save :: speed_strip(:)
  real(rp), allocatable, save :: force_vec(:,:)

contains

  subroutine user_setup(usr)
    type(user_t), intent(inout) :: usr
    usr%startup     => wing_startup
    usr%source_term => wing_source
  end subroutine user_setup


  subroutine wing_startup(params)
    type(json_file), intent(inout) :: params
    character(len=:), allocatable :: ic_type
    real(rp), allocatable :: tmp_vec(:)
    real(rp) :: span_dir(3), chord_dir(3), lift_dir(3), nrm, s_loc
    integer  :: i

    if (NEKO_BCKND_DEVICE == 1) then
      call neko_error('Wing ALM: CPU-only implementation cannot run on GPU backend')
    end if

    ! 1. Wing geometry, orientation & numerical controls from case.alm
    !    (fluid density is read from the solver field in init_kernel_mass)
    call json_get(params, 'case.alm.nspan',        nspan)
    call json_get(params, 'case.alm.span',         span)
    call json_get(params, 'case.alm.chord_root',   chord_root)
    call json_get(params, 'case.alm.chord_tip',    chord_tip)
    call json_get(params, 'case.alm.twist_root',   twist_root)
    call json_get(params, 'case.alm.twist_tip',    twist_tip)
    call json_get(params, 'case.alm.eps',          eps)
    call json_get(params, 'case.alm.r_cut_factor', r_cut_factor)
    call json_get(params, 'case.alm.log_interval', log_interval)
    call json_get(params, 'case.alm.polar_file',   polar_file)

    call json_get_or_default(params, 'case.alm.symmetric_taper', sym_taper, .true.)
    call json_get_or_default(params, 'case.alm.ramp_time',       ramp_time, 0.0_rp)

    call read_vec3(params, 'case.alm.center',    wing_center)
    call read_vec3(params, 'case.alm.span_dir',  span_dir)
    call read_vec3(params, 'case.alm.chord_dir', chord_dir)
    call read_vec3(params, 'case.alm.lift_dir',  lift_dir)

    if (nspan < 2 .or. span <= 0.0_rp .or. eps <= 0.0_rp) then
      call neko_error('Wing ALM: nspan >= 2, span > 0, and eps > 0 required')
    end if
    if (chord_root <= 0.0_rp .or. chord_tip <= 0.0_rp) then
      call neko_error('Wing ALM: chord_root and chord_tip must be positive')
    end if
    if (r_cut_factor <= 0.0_rp .or. log_interval < 1) then
      call neko_error('Wing ALM: r_cut_factor > 0 and log_interval >= 1 required')
    end if
    if (ramp_time < 0.0_rp) call neko_error('Wing ALM: ramp_time must be >= 0')
    if (r_cut_factor < 3.0_rp .and. pe_rank == 0) then
      write(*, '(A,F5.2,A)') 'WING WARNING: r_cut_factor=', r_cut_factor, &
        ' < 3.0 truncates Gaussian tail excessively'
    end if
    if (len_trim(polar_file) == 0) then
      call neko_error('Wing ALM: empty case.alm.polar_file')
    end if

    ! 2. Build orthonormal basis (e_span, e_chord, e_lift) via Gram-Schmidt
    nrm = norm2(span_dir)
    if (nrm < 1.0e-12_rp) call neko_error('Wing ALM: zero span_dir vector')
    e_span = span_dir / nrm

    chord_dir = chord_dir - dot_product(chord_dir, e_span) * e_span
    nrm = norm2(chord_dir)
    if (nrm < 1.0e-12_rp) call neko_error('Wing ALM: chord_dir is collinear with span_dir')
    e_chord = chord_dir / nrm

    lift_dir = lift_dir - dot_product(lift_dir, e_span)  * e_span &
                        - dot_product(lift_dir, e_chord) * e_chord
    nrm = norm2(lift_dir)
    if (nrm < 1.0e-12_rp) call neko_error('Wing ALM: lift_dir lies in span-chord plane')
    e_lift = lift_dir / nrm

    ! Verify uniform IC (if present) has non-zero flow component in airfoil plane
    call json_get_or_default(params, 'case.fluid.initial_condition.type', ic_type, 'none')
    if (trim(ic_type) == 'uniform') then
      call json_get(params, 'case.fluid.initial_condition.value', tmp_vec)
      if (size(tmp_vec) /= 3) then
        call neko_error('Wing ALM: initial_condition.value must have 3 elements')
      end if
      if (hypot(dot_product(tmp_vec, e_chord), dot_product(tmp_vec, e_lift)) <= 1.0e-6_rp) then
        call neko_error('Wing ALM: uniform IC has zero velocity component in airfoil plane')
      end if
      deallocate(tmp_vec)
    end if
    if (allocated(ic_type)) deallocate(ic_type)

    ! 3. Derived spacing & kernel scalars
    db      = span / real(nspan, rp)
    eps2    = eps**2
    r_cut   = r_cut_factor * eps
    cutoff2 = r_cut**2
    pi15_e3 = (pi**1.5_rp) * (eps**3)

    if (db > eps .and. pe_rank == 0) then
      write(*, '(A,F7.4,A,F7.4)') 'WING WARNING: strip width db=', db, ' > eps=', eps
    end if

    ! 4. Allocate strip arrays & place cell-centered markers along e_span
    if (allocated(act_pos)) then
      deallocate(act_pos, raw_mass, alpha_strip, speed_strip, force_vec)
    end if
    allocate(act_pos(3, nspan), raw_mass(nspan), alpha_strip(nspan), &
             speed_strip(nspan), force_vec(3, nspan))

    do i = 1, nspan
      s_loc = -0.5_rp * span + (real(i, rp) - 0.5_rp) * db
      act_pos(:, i) = wing_center + s_loc * e_span
    end do

    if (pe_rank == 0) then
      write(*, '(A,I0,A,F6.3,A,F6.3,A,F6.3,A,F6.3)') &
        'WING config: nspan=', nspan, ' span=', span, &
        ' chord=[', chord_root, ',', chord_tip, '] eps=', eps
      write(*, '(A,L1,A,ES10.3)') 'WING config: symmetric_taper=', sym_taper, &
        '  ramp_time=', ramp_time
    end if

    call read_polar()

  end subroutine wing_startup


  subroutine read_vec3(params, path, vec)
    type(json_file),  intent(inout) :: params
    character(len=*), intent(in)    :: path
    real(rp),         intent(out)   :: vec(3)
    real(rp), allocatable :: tmp(:)

    call json_get(params, path, tmp)
    if (size(tmp) /= 3) call neko_error('Wing ALM: ' // path // ' must have 3 elements')
    vec = tmp
    deallocate(tmp)
  end subroutine read_vec3


  ! Parse one polar line.  status: 0 = valid data row, 1 = blank/comment (ignore),
  ! 2 = rejected (not numeric, or outside physical range -> header/garbage row)
  subroutine parse_polar_line(line, a, cl_val, cd_val, status)
    character(len=*), intent(in)  :: line
    real(rp),         intent(out) :: a, cl_val, cd_val
    integer,          intent(out) :: status
    character(len=512) :: s
    real(rp) :: cm_val
    integer  :: ios

    a = 0.0_rp; cl_val = 0.0_rp; cd_val = 0.0_rp
    s = adjustl(line)

    if (len_trim(s) == 0 .or. s(1:1) == '!' .or. s(1:1) == '#') then
      status = 1
      return
    end if

    read(s, *, iostat=ios) a, cl_val, cd_val, cm_val
    if (ios /= 0) then
      read(s, *, iostat=ios) a, cl_val, cd_val
      if (ios /= 0) then
        status = 2
        return
      end if
    end if

    ! Physical range guards: stop numeric header rows being ingested as data
    if (a < -180.0_rp .or. a > 180.0_rp .or. &
        cl_val < -5.0_rp .or. cl_val > 5.0_rp .or. &
        cd_val < 0.0_rp  .or. cd_val > 5.0_rp) then
      status = 2
      return
    end if

    status = 0
  end subroutine parse_polar_line


  subroutine read_polar()
    character(len=512) :: line
    real(rp) :: a, cl_val, cd_val
    integer  :: unit, ios, n_valid, n_skipped, i, ierr, st, pstat

    if (allocated(polar_alpha)) deallocate(polar_alpha, polar_cl, polar_cd)
    npolar    = 0
    n_skipped = 0
    pstat     = 0     ! 0 ok, 1 cannot open, 2 too few points, 3 not ascending

    if (pe_rank == 0) then
      open(newunit=unit, file=polar_file, status='old', action='read', iostat=ios)
      if (ios /= 0) then
        pstat = 1
      else
        ! Pass 1: count valid rows
        n_valid = 0
        do
          read(unit, '(A)', iostat=ios) line
          if (ios /= 0) exit
          call parse_polar_line(line, a, cl_val, cd_val, st)
          if (st == 0) n_valid = n_valid + 1
          if (st == 2) n_skipped = n_skipped + 1
        end do

        if (n_valid < 2) then
          pstat = 2
        else
          allocate(polar_alpha(n_valid), polar_cl(n_valid), polar_cd(n_valid))

          ! Pass 2: populate
          rewind(unit)
          do
            read(unit, '(A)', iostat=ios) line
            if (ios /= 0) exit
            call parse_polar_line(line, a, cl_val, cd_val, st)
            if (st /= 0) cycle
            npolar = npolar + 1
            polar_alpha(npolar) = a
            polar_cl(npolar)    = cl_val
            polar_cd(npolar)    = cd_val
          end do

          do i = 1, npolar - 1
            if (polar_alpha(i+1) <= polar_alpha(i)) then
              pstat = 3
              exit
            end if
          end do
        end if
        close(unit)
      end if
    end if

    ! Broadcast status first so EVERY rank errors out together (no hang at the bcast below)
    call mpi_bcast(pstat, 1, mpi_integer, 0, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI polar status bcast failed')

    if (pstat /= 0) then
      if (pe_rank == 0) then
        select case (pstat)
        case (1)
          write(*, '(A,A)') 'WING ERROR: cannot open polar file ', polar_file
        case (2)
          write(*, '(A,A)') 'WING ERROR: fewer than two valid polar rows in ', polar_file
        case (3)
          write(*, '(A,A)') 'WING ERROR: polar_alpha not strictly ascending in ', polar_file
        end select
      end if
      call neko_error('Wing ALM: polar file problem (see rank 0 message)')
    end if

    call mpi_bcast(npolar, 1, mpi_integer, 0, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI polar count bcast failed')

    if (pe_rank /= 0) then
      allocate(polar_alpha(npolar), polar_cl(npolar), polar_cd(npolar))
    end if

    call mpi_bcast(polar_alpha, npolar, mpi_real_precision, 0, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI polar_alpha bcast failed')
    call mpi_bcast(polar_cl,    npolar, mpi_real_precision, 0, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI polar_cl bcast failed')
    call mpi_bcast(polar_cd,    npolar, mpi_real_precision, 0, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI polar_cd bcast failed')

    if (pe_rank == 0) then
      write(*, '(A,A,A,I0,A,F7.2,A,F7.2,A,I0)') &
        'WING polar (', polar_file, '): ', npolar, &
        ' pts alpha=[', polar_alpha(1), ', ', polar_alpha(npolar), '] skipped=', n_skipped
    end if

  end subroutine read_polar


  subroutine interpolate_polar(alpha_deg, cl_val, cd_val)
    real(rp), intent(in)  :: alpha_deg
    real(rp), intent(out) :: cl_val, cd_val
    real(rp) :: frac
    integer  :: i

    if (alpha_deg <= polar_alpha(1)) then
      cl_val = polar_cl(1); cd_val = polar_cd(1); return
    end if

    if (alpha_deg >= polar_alpha(npolar)) then
      cl_val = polar_cl(npolar); cd_val = polar_cd(npolar); return
    end if

    do i = 1, npolar - 1
      if (alpha_deg >= polar_alpha(i) .and. alpha_deg <= polar_alpha(i+1)) then
        frac   = (alpha_deg - polar_alpha(i)) / (polar_alpha(i+1) - polar_alpha(i))
        cl_val = polar_cl(i) + frac * (polar_cl(i+1) - polar_cl(i))
        cd_val = polar_cd(i) + frac * (polar_cd(i+1) - polar_cd(i))
        return
      end if
    end do

    call neko_error('Wing ALM: interpolate_polar failed')

  end subroutine interpolate_polar


  subroutine register_alm_fields(dm)
    type(dofmap_t), intent(in) :: dm

    if (fields_ready) return

    call neko_registry%add_field(dm, 'alm_fx',    ignore_existing=.true.)
    call neko_registry%add_field(dm, 'alm_fy',    ignore_existing=.true.)
    call neko_registry%add_field(dm, 'alm_fz',    ignore_existing=.true.)
    call neko_registry%add_field(dm, 'alm_force', ignore_existing=.true.)

    call field_rzero(neko_registry%get_field('alm_fx'))
    call field_rzero(neko_registry%get_field('alm_fy'))
    call field_rzero(neko_registry%get_field('alm_fz'))
    call field_rzero(neko_registry%get_field('alm_force'))

    fields_ready = .true.

  end subroutine register_alm_fields


  subroutine init_kernel_mass(dm)
    type(dofmap_t), intent(in) :: dm
    real(rp), allocatable :: bbox(:,:)
    logical,  allocatable :: h_done(:)
    real(rp) :: norm(nspan), dx_p, dy_p, dz_p, r2, g, h_max, h_elem
    integer  :: node_count(nspan)
    integer  :: i, j, k, e, ni, nj, nk, ne, m, idx, nnz, nnz_tot, ierr

    if (mass_ready) return

    ! Density straight from the solver (works for Re-based and rho/mu-based cases)
    fluid_rho = neko_user_access%case%fluid%rho%x(1,1,1,1)
    if (fluid_rho <= 0.0_rp) call neko_error('Wing ALM: invalid solver rho')

    ni = size(dm%x, 1)
    nj = size(dm%x, 2)
    nk = size(dm%x, 3)
    ne = size(dm%x, 4)

    allocate(bbox(6, ne), h_done(ne))
    h_done = .false.
    do e = 1, ne
      bbox(1,e) = minval(dm%x(:,:,:,e)); bbox(2,e) = maxval(dm%x(:,:,:,e))
      bbox(3,e) = minval(dm%y(:,:,:,e)); bbox(4,e) = maxval(dm%y(:,:,:,e))
      bbox(5,e) = minval(dm%z(:,:,:,e)); bbox(6,e) = maxval(dm%z(:,:,:,e))
    end do

    associate(xm => dm%x, ym => dm%y, zm => dm%z, &
              B_arr => neko_user_access%case%fluid%c_Xh%B)

      node_count = 0
      h_max      = 0.0_rp

      do m = 1, nspan
        do e = 1, ne
          if (.not. is_within_alm_domain(act_pos(:,m), r_cut, bbox(:,e))) cycle

          ! Max GLL spacing: once per element, not once per (strip, element)
          if (.not. h_done(e)) then
            h_done(e) = .true.
            if (ni > 1) then
              h_elem = maxval(sqrt((xm(2:ni,:,:,e) - xm(1:ni-1,:,:,e))**2 + &
                                   (ym(2:ni,:,:,e) - ym(1:ni-1,:,:,e))**2 + &
                                   (zm(2:ni,:,:,e) - zm(1:ni-1,:,:,e))**2))
              h_max  = max(h_max, h_elem)
            end if
            if (nj > 1) then
              h_elem = maxval(sqrt((xm(:,2:nj,:,e) - xm(:,1:nj-1,:,e))**2 + &
                                   (ym(:,2:nj,:,e) - ym(:,1:nj-1,:,e))**2 + &
                                   (zm(:,2:nj,:,e) - zm(:,1:nj-1,:,e))**2))
              h_max  = max(h_max, h_elem)
            end if
            if (nk > 1) then
              h_elem = maxval(sqrt((xm(:,:,2:nk,e) - xm(:,:,1:nk-1,e))**2 + &
                                   (ym(:,:,2:nk,e) - ym(:,:,1:nk-1,e))**2 + &
                                   (zm(:,:,2:nk,e) - zm(:,:,1:nk-1,e))**2))
              h_max  = max(h_max, h_elem)
            end if
          end if

          do k = 1, nk
            do j = 1, nj
              do i = 1, ni
                dx_p = xm(i,j,k,e) - act_pos(1,m)
                dy_p = ym(i,j,k,e) - act_pos(2,m)
                dz_p = zm(i,j,k,e) - act_pos(3,m)
                r2   = dx_p*dx_p + dy_p*dy_p + dz_p*dz_p
                if (r2 < cutoff2) node_count(m) = node_count(m) + 1
              end do
            end do
          end do
        end do
      end do

      if (allocated(strip_ptr)) deallocate(strip_ptr, node_idx, w_sample, w_spread)
      allocate(strip_ptr(nspan + 1))
      strip_ptr(1) = 1
      do m = 1, nspan
        strip_ptr(m + 1) = strip_ptr(m) + node_count(m)
      end do
      nnz = strip_ptr(nspan + 1) - 1

      allocate(node_idx(4, max(1, nnz)))
      allocate(w_sample(max(1, nnz)))
      allocate(w_spread(max(1, nnz)))

      raw_mass = 0.0_rp
      do m = 1, nspan
        idx = strip_ptr(m)
        do e = 1, ne
          if (.not. is_within_alm_domain(act_pos(:,m), r_cut, bbox(:,e))) cycle

          do k = 1, nk
            do j = 1, nj
              do i = 1, ni
                dx_p = xm(i,j,k,e) - act_pos(1,m)
                dy_p = ym(i,j,k,e) - act_pos(2,m)
                dz_p = zm(i,j,k,e) - act_pos(3,m)
                r2   = dx_p*dx_p + dy_p*dy_p + dz_p*dz_p
                if (r2 >= cutoff2) cycle

                g = exp(-r2/eps2)
                node_idx(:, idx) = [i, j, k, e]
                w_sample(idx)    = g * B_arr(i,j,k,e)
                w_spread(idx)    = g
                raw_mass(m)      = raw_mass(m) + w_sample(idx)
                idx = idx + 1
              end do
            end do
          end do
        end do
      end do

    end associate
    deallocate(bbox, h_done)

    call mpi_allreduce(mpi_in_place, raw_mass, nspan, &
                       mpi_real_precision, mpi_sum, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI kernel reduce failed')

    call mpi_allreduce(mpi_in_place, h_max, 1, &
                       mpi_real_precision, mpi_max, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI h_max reduce failed')

    do m = 1, nspan
      if (raw_mass(m) <= tiny(1.0_rp)) then
        call neko_error('Wing ALM: strip outside mesh or eps too small')
      end if

      do idx = strip_ptr(m), strip_ptr(m + 1) - 1
        w_spread(idx) = w_spread(idx) / (fluid_rho * raw_mass(m))
      end do

      norm(m) = raw_mass(m) / pi15_e3
      if (pe_rank == 0 .and. (norm(m) < 0.97_rp .or. norm(m) > 1.03_rp)) then
        write(*, '(A,I0,A,F7.4,A)') 'WING WARNING: strip ', m, ' kernel norm=', norm(m), &
          ' (check mesh resolution or domain clipping within r_cut)'
      end if
    end do

    mass_ready = .true.

    call mpi_allreduce(nnz, nnz_tot, 1, mpi_integer, mpi_sum, neko_comm, ierr)
    if (ierr /= 0) call neko_error('Wing ALM: MPI nnz reduce failed')

    if (pe_rank == 0) then
      write(*, '(A,F6.4,A,F6.4,A,F6.4,A,F6.4)') &
        'WING kernel: rho=', fluid_rho, &
        '  norm_min=', minval(norm), &
        '  norm_max=', maxval(norm), &
        '  h_gll_max=', h_max
      write(*, '(A,I0,A,F8.1)') 'WING kernel: stored nodes(all ranks)=', nnz_tot, &
        '  per strip=', real(nnz_tot, rp) / real(nspan, rp)
      if (eps < 2.0_rp * h_max) then
        write(*, '(A,F6.4,A,F6.4)') &
          'WING WARNING: eps=', eps, ' < 2*h_gll_max=', 2.0_rp * h_max
      end if
    end if

  end subroutine init_kernel_mass


  subroutine wing_source(scheme_name, rhs, time)
    character(len=*),   intent(in)    :: scheme_name
    type(field_list_t), intent(inout) :: rhs
    type(time_state_t), intent(in)    :: time

    type(field_t), pointer :: u_fld, v_fld, w_fld
    type(field_t), pointer :: fx, fy, fz
    type(field_t), pointer :: alm_fx, alm_fy, alm_fz, alm_force

    real(rp) :: moment(3, nspan), lift(nspan), drag(nspan)
    real(rp) :: u_loc(3), u_c, u_n, aero_speed, phi, alpha_deg, alpha_clamped
    real(rp) :: cl_local, cd_local, eta, s_loc, chord_local, twist_deg_loc
    real(rp) :: f_chord, f_lift_dir, integral(3), total_f(3), w_quad, ramp
    integer  :: i, j, k, e, ni, nj, nk, ne, m, idx, n_clamped, ierr

    if (scheme_name /= 'fluid') return
    if (rhs%size() < 3) call neko_error('Wing ALM: expected 3 RHS fields')

    u_fld => neko_registry%get_field('u')
    v_fld => neko_registry%get_field('v')
    w_fld => neko_registry%get_field('w')

    fx => rhs%items(1)%ptr
    fy => rhs%items(2)%ptr
    fz => rhs%items(3)%ptr
    if (.not. associated(fx) .or. .not. associated(fy) .or. .not. associated(fz)) then
      call neko_error('Wing ALM: unassociated RHS field pointer')
    end if

    if (.not. fields_ready) call register_alm_fields(fx%dof)
    if (.not. mass_ready)   call init_kernel_mass(fx%dof)

    alm_fx    => neko_registry%get_field('alm_fx')
    alm_fy    => neko_registry%get_field('alm_fy')
    alm_fz    => neko_registry%get_field('alm_fz')
    alm_force => neko_registry%get_field('alm_force')

    call field_rzero(alm_fx)
    call field_rzero(alm_fy)
    call field_rzero(alm_fz)
    call field_rzero(alm_force)

    ni = size(fx%x, 1)
    nj = size(fx%x, 2)
    nk = size(fx%x, 3)
    ne = size(fx%x, 4)

    ! Optional linear startup ramp (0 -> 1 over ramp_time)
    ramp = 1.0_rp
    if (ramp_time > 0.0_rp) ramp = max(0.0_rp, min(1.0_rp, time%t / ramp_time))

    associate(u_arr => u_fld%x, v_arr => v_fld%x, w_arr => w_fld%x, &
              fx_arr => fx%x, fy_arr => fy%x, fz_arr => fz%x, &
              afx_arr => alm_fx%x, afy_arr => alm_fy%x, afz_arr => alm_fz%x, &
              aforce_arr => alm_force%x, &
              B_arr => neko_user_access%case%fluid%c_Xh%B)

      ! 1. Sample 3D velocity at stored CSR stencil nodes
      moment = 0.0_rp
      do m = 1, nspan
        do idx = strip_ptr(m), strip_ptr(m + 1) - 1
          i = node_idx(1, idx)
          j = node_idx(2, idx)
          k = node_idx(3, idx)
          e = node_idx(4, idx)
          moment(1,m) = moment(1,m) + w_sample(idx) * u_arr(i,j,k,e)
          moment(2,m) = moment(2,m) + w_sample(idx) * v_arr(i,j,k,e)
          moment(3,m) = moment(3,m) + w_sample(idx) * w_arr(i,j,k,e)
        end do
      end do

      call mpi_allreduce(mpi_in_place, moment, 3 * nspan, &
                         mpi_real_precision, mpi_sum, neko_comm, ierr)
      if (ierr /= 0) call neko_error('Wing ALM: MPI velocity reduce failed')

      if (.not. all(ieee_is_finite(moment))) then
        call neko_error('Wing ALM: non-finite sampled velocity in ALM stencil')
      end if

      ! 2. Sectional aerodynamics in general 3D airfoil plane (e_chord, e_lift)
      n_clamped = 0
      do m = 1, nspan
        s_loc = dot_product(act_pos(:,m) - wing_center, e_span)
        if (sym_taper) then
          eta = abs(s_loc) / (0.5_rp * span)          ! root at centre, tips at both ends
        else
          eta = (s_loc + 0.5_rp * span) / span        ! root at -span/2, tip at +span/2
        end if
        eta = max(0.0_rp, min(1.0_rp, eta))

        chord_local   = chord_root + eta * (chord_tip - chord_root)
        twist_deg_loc = twist_root + eta * (twist_tip - twist_root)

        u_loc = moment(:, m) / raw_mass(m)
        u_c   = dot_product(u_loc, e_chord)
        u_n   = dot_product(u_loc, e_lift)

        aero_speed = hypot(u_c, u_n)
        speed_strip(m) = aero_speed
        if (aero_speed < 1.0e-12_rp) then
          phi       = 0.0_rp
          alpha_deg = twist_deg_loc
        else
          phi       = atan2(u_n, u_c)
          alpha_deg = twist_deg_loc + phi * (180.0_rp / pi)
        end if

        ! Wrap to [-180, 180) so twist + phi > 180 maps to the correct side of the polar
        alpha_deg = modulo(alpha_deg + 180.0_rp, 360.0_rp) - 180.0_rp

        alpha_strip(m) = alpha_deg
        if (alpha_deg < polar_alpha(1) .or. alpha_deg > polar_alpha(npolar)) then
          n_clamped = n_clamped + 1
        end if

        alpha_clamped = max(polar_alpha(1), min(polar_alpha(npolar), alpha_deg))
        call interpolate_polar(alpha_clamped, cl_local, cd_local)

        lift(m) = ramp * 0.5_rp * fluid_rho * aero_speed**2 * chord_local * db * cl_local
        drag(m) = ramp * 0.5_rp * fluid_rho * aero_speed**2 * chord_local * db * cd_local

        ! Reaction force on fluid (Newton's 3rd Law) mapped to 3D Cartesian axes
        f_chord        = -drag(m)*cos(phi) + lift(m)*sin(phi)
        f_lift_dir     = -drag(m)*sin(phi) - lift(m)*cos(phi)
        force_vec(:,m) = f_chord * e_chord + f_lift_dir * e_lift
      end do

      ! 3. Scatter forces onto sparse CSR GLL nodes & inject into momentum RHS
      do m = 1, nspan
        do idx = strip_ptr(m), strip_ptr(m + 1) - 1
          i = node_idx(1, idx)
          j = node_idx(2, idx)
          k = node_idx(3, idx)
          e = node_idx(4, idx)

          afx_arr(i,j,k,e) = afx_arr(i,j,k,e) + force_vec(1,m) * w_spread(idx)
          afy_arr(i,j,k,e) = afy_arr(i,j,k,e) + force_vec(2,m) * w_spread(idx)
          afz_arr(i,j,k,e) = afz_arr(i,j,k,e) + force_vec(3,m) * w_spread(idx)

          fx_arr(i,j,k,e)  = fx_arr(i,j,k,e)  + force_vec(1,m) * w_spread(idx)
          fy_arr(i,j,k,e)  = fy_arr(i,j,k,e)  + force_vec(2,m) * w_spread(idx)
          fz_arr(i,j,k,e)  = fz_arr(i,j,k,e)  + force_vec(3,m) * w_spread(idx)
        end do
      end do

      ! 4. Force magnitude for output: AFTER all strips have been accumulated
      !    (overlapping strips each touch the same node, so this cannot live in the strip loop)
      do e = 1, ne
        do k = 1, nk
          do j = 1, nj
            do i = 1, ni
              aforce_arr(i,j,k,e) = sqrt(afx_arr(i,j,k,e)**2 + &
                                         afy_arr(i,j,k,e)**2 + &
                                         afz_arr(i,j,k,e)**2)
            end do
          end do
        end do
      end do

      ! 5. Global force conservation check
      if (mod(time%tstep, log_interval) == 0) then
        integral = 0.0_rp
        do e = 1, ne
          do k = 1, nk
            do j = 1, nj
              do i = 1, ni
                w_quad = fluid_rho * B_arr(i,j,k,e)
                integral(1) = integral(1) + w_quad * afx_arr(i,j,k,e)
                integral(2) = integral(2) + w_quad * afy_arr(i,j,k,e)
                integral(3) = integral(3) + w_quad * afz_arr(i,j,k,e)
              end do
            end do
          end do
        end do

        call mpi_allreduce(mpi_in_place, integral, 3, &
                           mpi_real_precision, mpi_sum, neko_comm, ierr)
        if (ierr /= 0) call neko_error('Wing ALM: MPI conservation reduce failed')

        total_f = sum(force_vec, dim=2)
        if (pe_rank == 0) then
          write(*, '(A,I6,7(A,ES11.4))') &
            'WING step=', time%tstep, &
            '  drag[N]=',   sum(drag), &
            '  lift[N]=',   sum(lift), &
            '  alpha_min=', minval(alpha_strip), &
            '  alpha_max=', maxval(alpha_strip), &
            '  |V|_min=',   minval(speed_strip), &
            '  |V|_max=',   maxval(speed_strip), &
            '  |err|[N]=',  norm2(integral - total_f)
          if (n_clamped > 0) write(*, '(A,I0)') 'WING WARNING: clamped strips=', n_clamped
        end if
      end if

    end associate

  end subroutine wing_source


  pure logical function is_within_alm_domain(center, radius, bbox)
    real(rp), intent(in) :: center(3), radius, bbox(6)

    is_within_alm_domain = .not. ( &
      center(1)+radius < bbox(1) .or. center(1)-radius > bbox(2) .or. &
      center(2)+radius < bbox(3) .or. center(2)-radius > bbox(4) .or. &
      center(3)+radius < bbox(5) .or. center(3)-radius > bbox(6))

  end function is_within_alm_domain

end module user