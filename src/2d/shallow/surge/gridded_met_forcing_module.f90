! ==============================================================================
! gridded_met_forcing_module
!
! Module contains routines for constructing a wind and pressure field based on a
! provided set of data files.
!
! ==============================================================================
!                   Copyright (C) Clawpack Developers 2017
!  Distributed under the terms of the Berkeley Software Distribution (BSD)
!  license
!                     http://www.opensource.org/licenses/
! ==============================================================================
module gridded_met_forcing_module

    use, intrinsic :: iso_fortran_env, only: real64
    
    implicit none

    save

    ! Precision definition
    integer, parameter :: wp = real64      ! working precision

    logical, private :: module_setup = .false.
    logical, private :: DEBUG = .false.

    ! Model storm type definition
    type gridded_met_forcing_type

        ! Total number of wind/pressure fields
        ! integer :: num_casts
        integer :: num_regions

        ! Time offset in string - parsed for times by not used directly
        character(len=19) :: time_offset

        ! Storm data, wind velocity in x and y, pressure and wind speed
        real(kind=8), allocatable :: pressure(:,:,:)
        real(kind=8), allocatable :: wind_u(:,:,:)
        real(kind=8), allocatable :: wind_v(:,:,:)

        ! Wind field dimension arrays
        real(kind=8), allocatable :: latitude(:)
        real(kind=8), allocatable :: longitude(:)
        integer, allocatable :: time(:)

        ! Paths to data
        character(len=512), allocatable :: paths(:)

    end type gridded_met_forcing_type

    ! *** LEGACY ***
    integer, private :: last_storm_index

    ! Run-time storm modification settings
    real(kind=8) :: wind_scaling, pressure_scaling
    real(kind=8) :: storm_time_scale

    ! Spatial crop + edge ramping.  crop_extent = [lon0, lon1, lat0, lat1]
    ! restricts the forcing to a sub-region read directly from the file
    ! (NetCDF: strided read; OWI/ASCII: read full then subset).  ramp_width
    ! tapers wind and pressure to ambient over this many degrees just inside
    ! the crop edges, avoiding a discontinuity where the data ends.  When no
    ! crop is set the full file is used and no taper is applied.
    logical :: has_crop
    real(kind=8) :: crop_extent(4), ramp_width

    ! Registration shift (domain = file + shift) applied to the forcing grid
    ! coordinates before cropping/placement.  Parallels topo/dtopo x_shift,
    ! y_shift; lets a projected or mis-registered met grid be placed onto the
    ! domain.  Zero = no shift.
    real(kind=8) :: x_shift, y_shift

    ! Spatial interpolation scheme, read from the line after y_shift:
    !   1 = bilinear on the bracketing data cell (default)
    !   0 = legacy 2-dx stencil (deprecated; removed in v5.16)
    integer :: interp_code

    ! Time tracking tolerance allowance - allows for the beginning of the storm
    ! track to be close to but not equal the start time of the simulation
    real(kind=wp), parameter :: TRACKING_TOLERANCE = 1e-10_wp

contains

    ! ==========================================================================
    !  Setup and Data I/O
    ! ==========================================================================

    ! === set_storm ============================================================
    ! Initializes the storm type for an HWRF type data derived storm that is
    ! saved as a netcdf format
    subroutine set_storm(storm_data_path, storm, storm_spec_type, log_unit)

#ifdef NETCDF
        use netcdf
#endif

        use amr_module, only: t0, tfinal
        use utility_module, only: to_upper, check_netcdf_error
        use utility_module, only: seconds_from_epoch, ISO_time_format

        implicit none

        ! Subroutine I/O
        character(len=*), optional :: storm_data_path
        type(gridded_met_forcing_type), intent(inout) :: storm
        integer, intent(in) :: storm_spec_type, log_unit

        ! General data
        integer, parameter :: data_unit = 10
        integer :: i, io_status, file_format, num_data_files
        integer :: mt, mx, my, time(6, 2)

        ! Crop window (full file dims and 1-based inclusive kept index range)
        integer :: mx_full, my_full, i0, i1, j0, j1
        real(kind=8), allocatable :: lon_full(:), lat_full(:)

        ! ASCII
        real(kind=8) :: sw_lon, sw_lat, dx, dy

        ! NetCDF
        integer :: nc_fid, num_dims, num_vars, var_id
        character(len=16) :: name, dim_names(3), var_names(3)

        ! NetCDF descriptor parsing (format 2)
        real(kind=8) :: nc_time_offset
        real(kind=8) :: nc_time_scale       ! seconds per file time unit (unit conversion)
        real(kind=8) :: var_scale(3), nc_sf ! per-variable unit-conversion scale factors
        integer :: lon_wrap
        character(len=512) :: nc_line, nc_key, nc_val
        integer :: nc_eq_pos, nc_in_file_info
        integer :: nc_vn_start, nc_vn_end, nc_role_start, nc_role_end
        integer :: nc_sf_pos, nc_sf_start, nc_sf_end

        if (.not.module_setup) then
            ! Open data file
            print *,'Reading storm data file ', trim(storm_data_path)
            print *
            open(unit=data_unit, file=storm_data_path, status='old',        &
                 action='read', iostat=io_status)
            if (io_status /= 0) then
                print *, "Error opening storm data file. status = ", io_status
                stop
            endif

            read(data_unit, *) ! Comment line
            read(data_unit, "(a)") storm%time_offset
            read(data_unit, "(i2)") file_format
            read(data_unit, "(i2)") num_data_files
            read(data_unit, *) wind_scaling, pressure_scaling
            read(data_unit, *) ramp_width
            ! crop_extent = lon0 lon1 lat0 lat1; all-zero = full file.
            read(data_unit, *) crop_extent
            has_crop = any(crop_extent /= 0.0d0)

            write(log_unit, "('time_offset = ',a)") storm%time_offset
            write(log_unit, "('format = ',i2)") file_format
            write(log_unit, "('num files = ',i2)") num_data_files
            write(log_unit, "('scaling = ',2d16.8)") wind_scaling, pressure_scaling
            write(log_unit, "('ramp_width = ',d16.8)") ramp_width
            if (has_crop) then
                write(log_unit, "('crop_extent = ',4d16.8)") crop_extent
            else
                write(log_unit, *) "crop_extent = (full file)"
            end if

            ! storm_time_scale stretches (>1) or compresses (<1) the time axis
            ! to simulate slower or faster storm translation speeds.
            read(data_unit, *) storm_time_scale
            write(log_unit, "('storm_time_scale = ',d16.8)") storm_time_scale

            ! Registration shift of the forcing grid (domain = file + shift).
            read(data_unit, *) x_shift
            read(data_unit, *) y_shift
            write(log_unit, "('x_shift = ',d16.8)") x_shift
            write(log_unit, "('y_shift = ',d16.8)") y_shift

            ! Spatial interpolation scheme (1 bilinear, 0 legacy).
            read(data_unit, *) interp_code
            select case(interp_code)
                case(1)
                    write(log_unit, *) "spatial_interp = bilinear"
                case(0)
                    write(log_unit, *) "spatial_interp = legacy (deprecated)"
                    print *, "WARNING: spatial_interp = 'legacy' is deprecated", &
                             " and will be removed in v5.16."
                case default
                    print *, "ERROR: unknown spatial_interp code ", interp_code
                    print *, "  expected 1 (bilinear) or 0 (legacy)."
                    stop 1
            end select

            if (DEBUG) then
                print "('time_offset = ',a)", storm%time_offset
                print "('Format = ',i2)", file_format
                print "('Num files = ',i2)", num_data_files
            end if

            ! Format specific
            lon_wrap = 180
            select case(file_format)
                case(1) ! ASCII/OWI
                    read(data_unit, *)
                    read(data_unit, *)
                case(2) ! NetCDF - &file_info / &variable_info namelist format
                    read(data_unit, *)  ! "# Format Data Information"
                    nc_time_offset = 0.0d0
                    nc_time_scale = 1.0d0
                    var_scale = 1.0d0
                    lon_wrap = 180
                    nc_in_file_info = 0
                    dim_names = ''
                    var_names = ''

                    do
                        read(data_unit, '(a)', iostat=io_status) nc_line
                        if (io_status /= 0) exit
                        nc_line = adjustl(nc_line)

                        ! Stop at "# File paths" — put it back for post-case read
                        if (nc_line(1:12) == '# File paths') then
                            backspace(data_unit)
                            exit
                        end if

                        ! Start of &file_info block
                        if (nc_line(1:10) == '&file_info') then
                            nc_in_file_info = 1
                            cycle
                        end if

                        ! End of block (standalone /)
                        if (trim(nc_line) == '/') then
                            nc_in_file_info = 0
                            cycle
                        end if

                        ! &variable_info inline block
                        ! Format: &variable_info  var_name=u10  geoclaw_role=wind_u  /
                        if (nc_line(1:14) == '&variable_info') then
                            nc_vn_start = index(nc_line, 'var_name=') + 9
                            nc_vn_end = nc_vn_start
                            do while (nc_vn_end <= len_trim(nc_line) .and. &
                                      nc_line(nc_vn_end:nc_vn_end) /= ' ' .and. &
                                      nc_line(nc_vn_end:nc_vn_end) /= '/')
                                nc_vn_end = nc_vn_end + 1
                            end do
                            nc_val = nc_line(nc_vn_start:nc_vn_end-1)

                            nc_role_start = index(nc_line, 'geoclaw_role=') + 13
                            nc_role_end = nc_role_start
                            do while (nc_role_end <= len_trim(nc_line) .and. &
                                      nc_line(nc_role_end:nc_role_end) /= ' ' .and. &
                                      nc_line(nc_role_end:nc_role_end) /= '/')
                                nc_role_end = nc_role_end + 1
                            end do
                            nc_key = nc_line(nc_role_start:nc_role_end-1)

                            ! Optional scale_factor= token (unit conversion);
                            ! defaults to 1.0 when absent (older descriptors).
                            nc_sf = 1.0d0
                            nc_sf_pos = index(nc_line, 'scale_factor=')
                            if (nc_sf_pos > 0) then
                                nc_sf_start = nc_sf_pos + 13
                                nc_sf_end = nc_sf_start
                                do while (nc_sf_end <= len_trim(nc_line) .and. &
                                          nc_line(nc_sf_end:nc_sf_end) /= ' ' .and. &
                                          nc_line(nc_sf_end:nc_sf_end) /= '/')
                                    nc_sf_end = nc_sf_end + 1
                                end do
                                read(nc_line(nc_sf_start:nc_sf_end-1), *) nc_sf
                            end if

                            select case(trim(nc_key))
                                case('wind_u')
                                    var_names(1) = trim(nc_val)
                                    var_scale(1) = nc_sf
                                case('wind_v')
                                    var_names(2) = trim(nc_val)
                                    var_scale(2) = nc_sf
                                case('pressure')
                                    var_names(3) = trim(nc_val)
                                    var_scale(3) = nc_sf
                            end select
                            cycle
                        end if

                        ! key = value lines inside &file_info
                        if (nc_in_file_info == 1) then
                            nc_eq_pos = index(nc_line, '=')
                            if (nc_eq_pos > 0) then
                                nc_key = adjustl(trim(nc_line(1:nc_eq_pos-1)))
                                nc_val = adjustl(trim(nc_line(nc_eq_pos+1:)))
                                select case(trim(nc_key))
                                    case('x_name')
                                        dim_names(1) = trim(nc_val)
                                    case('y_name')
                                        dim_names(2) = trim(nc_val)
                                    case('time_name')
                                        dim_names(3) = trim(nc_val)
                                    case('lon_wrap')
                                        read(nc_val, *) lon_wrap
                                    case('time_offset')
                                        read(nc_val, *) nc_time_offset
                                    case('time_scale')
                                        read(nc_val, *) nc_time_scale
                                end select
                            end if
                        end if
                    end do

                    write(log_unit, "('dims = ',3(1x,a))") dim_names
                    write(log_unit, "('vars = ',3(1x,a))") var_names
                    write(log_unit, "('lon_wrap = ',i4)") lon_wrap
                    write(log_unit, "('nc_time_offset = ',d16.8)") nc_time_offset

                    if (DEBUG) then
                        print *, "dims = ", dim_names
                        print *, "vars = ", var_names
                    end if
                case default
                    print *, "Storm data format", file_format," not available."
                    stop
            end select

            ! Read rest of data file and close
            allocate(storm%paths(num_data_files))
            read(data_unit, *)
            write(log_unit, *) "File Paths = "
            do i=1, num_data_files
                read(data_unit, "(a)") storm%paths(i)
                write(log_unit, "(' ', a)") storm%paths(i)
                if (DEBUG) then
                    print "(' ', a)", storm%paths(i)
                end if
            end do
            close(data_unit)

            ! Calculate number of seconds from epoch - needed below
            read(storm%time_offset, ISO_time_format) time(:, 1)

            ! Read actual data
            select case(file_format)
                case(1)
                    ! Load headers for setting up the rest of the data
                    call read_OWI_ASCII_header(storm%paths(1),               &
                                               mx_full, my_full, mt,         &
                                               sw_lon, sw_lat, dy, dx)
                    write(log_unit, *) "Storm header info:"
                    write(log_unit, "('  mx,mx,mt = ', 3i4)") mx_full, my_full, mt
                    write(log_unit, "('  sw = ', 2D25.16)") sw_lon, sw_lat
                    write(log_unit, "('  delta = ', 2D25.16)") dx, dy

                    if (DEBUG) then
                        print *, "Storm header info:"
                        print "('  mx,mx,mt = ', 3i4)", mx_full, my_full, mt
                        print "('  sw = ', 2D25.16)", sw_lon, sw_lat
                        print "('  delta = ', 2D25.16)", dx, dy
                    end if

                    ! Full-file coordinates (OWI grids are S-to-N / W-to-E
                    ! from the SW corner), then crop to met_crop_extent.  The
                    ! SW corner (sw_lon, sw_lat) is the first grid node, so
                    ! point i is at sw + (i-1)*d -- using sw + i*d shifted the
                    ! whole grid one cell NE relative to the NetCDF path.
                    allocate(lon_full(mx_full), lat_full(my_full))
                    do i = 1, mx_full
                        lon_full(i) = sw_lon + (i - 1) * dx
                    end do
                    do i = 1, my_full
                        lat_full(i) = sw_lat + (i - 1) * dy
                    end do
                    ! Registration shift (domain = file + shift) before crop.
                    if (x_shift /= 0.0d0) lon_full = lon_full + x_shift
                    if (y_shift /= 0.0d0) lat_full = lat_full + y_shift
                    call crop_indices(lon_full, mx_full, lat_full,       &
                                          my_full, i0, i1, j0, j1)
                    mx = i1 - i0 + 1
                    my = j1 - j0 + 1

                    ! allocate arrays in storm object (cropped extent)
                    allocate(storm%pressure(mx, my, mt))
                    allocate(storm%wind_u(mx, my, mt))
                    allocate(storm%wind_v(mx, my, mt))
                    allocate(storm%longitude(mx))
                    allocate(storm%latitude(my))
                    allocate(storm%time(mt))
                    storm%longitude = lon_full(i0:i1)
                    storm%latitude  = lat_full(j0:j1)
                    deallocate(lon_full, lat_full)

                    ! Fill out variable data/info
                    print *, "Reading pressure file ", trim(storm%paths(1))
                    print *, "Reading wind file ", trim(storm%paths(2))
                    print *
                    ! OWI cannot random-access a subregion: read the full
                    ! grid and keep only the [i0:i1, j0:j1] crop window.
                    call read_OWI_ASCII(storm%paths(2), storm%paths(1),        &
                                        mx_full, my_full, mt, i0, j0, mx, my,  &
                                        storm, seconds_from_epoch(time(:, 1)))

                case(2)
#ifdef NETCDF
                    ! Open file and get file ID
                    ! :TODO: Only read in times that are between t0 and tfinal
                    print *, "Reading storm NetCDF file ", trim(storm%paths(1))
                    print *
                    call check_netcdf_error(nf90_open(storm%paths(1), nf90_nowrite, nc_fid))
                    ! Check dim/var number
                    call check_netcdf_error(nf90_inquire(nc_fid, num_dims, num_vars))
                    ! Check to make sure the mimimal number of dimansions and
                    ! variables are there to read in the data
                    if (num_dims < 3 .or. num_vars < 3) then
                        print *, "Invalid number of dimensions/variables."
                        print *, "  num_dims = ", num_dims
                        print *, "  num_vars = ", num_vars
                        stop
                    end if

                    ! Full file dimension sizes
                    call check_netcdf_error(nf90_inq_dimid(nc_fid, dim_names(1), var_ID))
                    call check_netcdf_error(nf90_inquire_dimension(nc_fid, var_ID, name, mx_full))
                    call check_netcdf_error(nf90_inq_dimid(nc_fid, dim_names(2), var_ID))
                    call check_netcdf_error(nf90_inquire_dimension(nc_fid, var_ID, name, my_full))
                    call check_netcdf_error(nf90_inq_dimid(nc_fid, dim_names(3), var_ID))
                    call check_netcdf_error(nf90_inquire_dimension(nc_fid, var_ID, name, mt))

                    ! Read full coordinate arrays (cheap) to locate the crop.
                    allocate(lon_full(mx_full), lat_full(my_full))
                    call check_netcdf_error(nf90_inq_varid(nc_fid, dim_names(1), var_ID))
                    call check_netcdf_error(nf90_get_var(nc_fid, var_ID, lon_full))
                    call check_netcdf_error(nf90_inq_varid(nc_fid, dim_names(2), var_ID))
                    call check_netcdf_error(nf90_get_var(nc_fid, var_ID, lat_full))

                    ! Normalize [0,360] longitude to [-180,180] before cropping
                    ! so crop_extent (domain coords) compares correctly.
                    if (lon_wrap == 360) then
                        where (lon_full > 180.0d0)
                            lon_full = lon_full - 360.0d0
                        end where
                    end if

                    ! Registration shift (domain = file + shift), after the
                    ! geographic wrap normalization, before cropping.
                    if (x_shift /= 0.0d0) lon_full = lon_full + x_shift
                    if (y_shift /= 0.0d0) lat_full = lat_full + y_shift

                    call crop_indices(lon_full, mx_full, lat_full, my_full, &
                                          i0, i1, j0, j1)
                    mx = i1 - i0 + 1
                    my = j1 - j0 + 1

                    ! allocate arrays in storm object (cropped extent)
                    allocate(storm%pressure(mx, my, mt))
                    allocate(storm%wind_u(mx, my, mt))
                    allocate(storm%wind_v(mx, my, mt))
                    allocate(storm%longitude(mx))
                    allocate(storm%latitude(my))
                    allocate(storm%time(mt))
                    storm%longitude = lon_full(i0:i1)
                    storm%latitude  = lat_full(j0:j1)
                    deallocate(lon_full, lat_full)

                    write(log_unit, *) "Storm header info:"
                    write(log_unit, "('  mx,my,mt = ', 3i4)") mx, my, mt

                    if (DEBUG) then
                        print *, "Storm header info:"
                        print "('  mx,my,mt = ', 3i4)", mx, my, mt
                    end if

                    ! Time (read full, no spatial crop)
                    call check_netcdf_error(nf90_inq_varid(nc_fid, dim_names(3), var_ID))
                    call check_netcdf_error(nf90_get_var(nc_fid, var_ID, storm%time))

                    ! nc_time_offset = (first_file_time - storm_offset) in s.
                    ! Subtracting raw[0] handles files where time is stored as
                    ! absolute seconds (e.g. Unix epoch) rather than relative.
                    ! nc_time_scale (seconds per file time unit; 1.0 for a
                    ! "seconds since" axis) converts the elapsed raw time to
                    ! seconds -- e.g. an "hours since" ERA5 axis uses 3600.
                    ! (Distinct from the physical storm_time_scale applied
                    ! uniformly after the select.)
                    storm%time(:) = &
                        nint(dble(storm%time(:) - storm%time(1)) * nc_time_scale) &
                        + nint(nc_time_offset)

                    ! Wind/pressure: strided read of the [i0:i1, j0:j1] crop
                    ! window over all times.  Variable dims are (lon, lat, time)
                    ! in Fortran order, so start/count are lon-first.
                    ! (optional — zero-fill if not in descriptor)
                    if (len_trim(var_names(1)) > 0) then
                        call check_netcdf_error(nf90_inq_varid(nc_fid, trim(var_names(1)), var_ID))
                        call check_netcdf_error(nf90_get_var(nc_fid, var_ID, &
                            storm%wind_u, start=[i0, j0, 1], count=[mx, my, mt]))
                        storm%wind_u = storm%wind_u * var_scale(1)   ! -> m/s
                    else
                        write(log_unit, *) "Warning: wind_u not in descriptor, setting to zero."
                        storm%wind_u = 0.0d0
                    end if
                    if (len_trim(var_names(2)) > 0) then
                        call check_netcdf_error(nf90_inq_varid(nc_fid, trim(var_names(2)), var_ID))
                        call check_netcdf_error(nf90_get_var(nc_fid, var_ID, &
                            storm%wind_v, start=[i0, j0, 1], count=[mx, my, mt]))
                        storm%wind_v = storm%wind_v * var_scale(2)   ! -> m/s
                    else
                        write(log_unit, *) "Warning: wind_v not in descriptor, setting to zero."
                        storm%wind_v = 0.0d0
                    end if
                    ! Pressure
                    if (len_trim(var_names(3)) > 0) then
                        call check_netcdf_error(nf90_inq_varid(nc_fid, trim(var_names(3)), var_ID))
                        call check_netcdf_error(nf90_get_var(nc_fid, var_ID, &
                            storm%pressure, start=[i0, j0, 1], count=[mx, my, mt]))
                        storm%pressure = storm%pressure * var_scale(3)   ! -> Pa
                    else
                        write(log_unit, *) "Warning: pressure not in descriptor, setting to zero."
                        storm%pressure = 0.0d0
                    end if

                    ! Close file to stop corrupting the netcdf files
                    call check_netcdf_error(nf90_close(nc_fid))
#else
                    print *, "GeoClaw was not compiled with NetCDF support."
                    stop
#endif
            end select

            ! Normalize the latitude axis to ascending order for all read paths.
            ! Some met files (e.g. NetCDF with y_increasing = .false.) store
            ! latitude N-to-S; the extent tests in set_data_fields and assume
            ! monotonically increasing latitude.  Reverse the coordinate and the
            ! lat dimension of the field arrays once here so every downstream
            ! consumer sees an ascending axis.  No-op when already ascending.
            ! This is done for bracket.
            if (my > 1) then
                if (storm%latitude(1) > storm%latitude(my)) then
                    storm%latitude = storm%latitude(my:1:-1)
                    storm%pressure = storm%pressure(:, my:1:-1, :)
                    storm%wind_u   = storm%wind_u(:, my:1:-1, :)
                    storm%wind_v   = storm%wind_v(:, my:1:-1, :)
                end if
            end if

            ! Preconditions of set_data_fields_bilinear(theory doc A4), checked
            ! on the axes it will see: after wrap, shift, crop and the lat flip.
            call check_axes(storm%longitude, storm%latitude, lon_wrap)

            ! Stretch (>1) or compress (<1) the time axis relative to the
            ! first time step (anchor), for both ASCII/OWI and NetCDF paths.
            ! No-op when scale is 1.0.
            if (storm_time_scale /= 1.0d0) then
                storm%time(:) = storm%time(1) &
                    + nint(storm_time_scale &
                           * dble(storm%time(:) - storm%time(1)))
            end if

            ! Make sure first time step in setrun is inside the times in the data
            if (t0 - storm%time(1) < -TRACKING_TOLERANCE) then
                print *, 'Start time', t0, " is outside of the tracking"
                print *, 'tolerance range with the track start'
                print *, storm%time(1), '.'
                stop
            end if

            ! *** LEGACY *** will be removed in v5.16
            last_storm_index = 2
            last_storm_index = storm_index(t0, storm)
            if (last_storm_index == -1) then
                print *, 'Forecast not found for time ', t0, '.'
                stop
            end if

            ! The forcing extent is the (possibly cropped) data extent; the
            ! edge taper in set_data_fields is derived from storm%longitude /
            ! storm%latitude directly, so no separate window is stored.
            write(log_unit, "('data extent = ',4d16.8)") &
                storm%longitude(1), storm%latitude(1), &
                storm%longitude(size(storm%longitude)), &
                storm%latitude(size(storm%latitude))

            module_setup = .true.
        endif

    end subroutine set_storm


    ! === crop_indices =====================================================
    ! Given full-file longitude/latitude arrays, return the 1-based inclusive
    ! index range [i0:i1] x [j0:j1] of points inside crop_extent.  When no
    ! crop is set the full range is returned.  Assumes monotonic coordinates
    ! (the points within the bounds form a contiguous block).  Aborts if the
    ! crop does not overlap the file.
    subroutine crop_indices(lon, nlon, lat, nlat, i0, i1, j0, j1)

        implicit none

        integer, intent(in) :: nlon, nlat
        real(kind=8), intent(in) :: lon(nlon), lat(nlat)
        integer, intent(out) :: i0, i1, j0, j1

        integer :: k

        if (.not. has_crop) then
            i0 = 1; i1 = nlon; j0 = 1; j1 = nlat
            return
        end if

        i0 = nlon + 1; i1 = 0
        do k = 1, nlon
            if (lon(k) >= crop_extent(1) .and. &
                lon(k) <= crop_extent(2)) then
                if (k < i0) i0 = k
                if (k > i1) i1 = k
            end if
        end do

        j0 = nlat + 1; j1 = 0
        do k = 1, nlat
            if (lat(k) >= crop_extent(3) .and. &
                lat(k) <= crop_extent(4)) then
                if (k < j0) j0 = k
                if (k > j1) j1 = k
            end if
        end do

        if (i0 > i1 .or. j0 > j1) then
            print *, "ERROR: crop_extent does not overlap the met file."
            print *, "  crop_extent = ", crop_extent
            stop 1
        end if

    end subroutine crop_indices


    ! === check_axes ===========================================================
    ! Stop with a non-zero exit status unless both axes have at least two
    ! points and are strictly increasing (theory doc A1, A2, Algorithm A4).
    ! The comparison is written as .not. (a(k+1) > a(k)) so that a NaN
    ! coordinate also fails.  Exits with stop 1, not a bare stop, so a test
    ! harness or batch script sees the failure.
    subroutine check_axes(lon, lat, lon_wrap)

        implicit none

        real(kind=wp), intent(in) :: lon(:), lat(:)
        integer, intent(in) :: lon_wrap

        integer :: k

        if (size(lon) < 2 .or. size(lat) < 2) then
            print *, "ERROR: gridded met forcing needs at least 2 points on", &
                     " each axis after cropping."
            print *, "  Nx = ", size(lon), ", Ny = ", size(lat)
            print *, "  Widen crop_extent to span at least one data spacing", &
                     " in each direction."
            stop 1
        end if

        do k = 1, size(lon) - 1
            if (.not. (lon(k + 1) > lon(k))) then
                print *, "ERROR: gridded met forcing longitude must be", &
                         " strictly increasing after wrap/shift/crop."
                print *, "  lon(k) = ", lon(k), ", lon(k+1) = ", lon(k + 1), &
                         " at k = ", k
                if (lon_wrap == 360) then
                    print *, "  lon_wrap = 360 maps longitudes above 180 to", &
                             " negative values in place; a global 0..360", &
                             " file, or a crop_extent across the 0/360 seam,", &
                             " is not monotone after that mapping. Regrid", &
                             " to -180..180 in preprocessing."
                end if
                stop 1
            end if
        end do

        do k = 1, size(lat) - 1
            if (.not. (lat(k + 1) > lat(k))) then
                print *, "ERROR: gridded met forcing latitude must be", &
                         " strictly increasing after shift/crop/flip."
                print *, "  lat(k) = ", lat(k), ", lat(k+1) = ", lat(k + 1), &
                         " at k = ", k
                stop 1
            end if
        end do

    end subroutine check_axes


    ! === read_OWI_ASCII_header ================================================
    ! Opens ASCII formatted OWI file and reads the header for use in parsing the
    ! data structure
    subroutine read_OWI_ASCII_header(pressure_file, mx, my, mt, swlon, swlat, &
                                                    dy, dx)

        use utility_module, only: seconds_from_epoch

        implicit none

        ! Subroutine I/O
        character(len=*), intent(in) :: pressure_file

        ! Output arguments
        integer, intent(out) ::  mx, my, mt
        real(kind=8), intent(out) :: swlat, swlon, dx, dy

        ! Format strings
        character(len=*), parameter :: header_format =          &
                                            "(t56,i4,i2,i2,i2,t71,i4,i2,i2,i2)"
        character(len=*), parameter :: full_info_format =       &
                                            "(t6,i4,t16,i4,t23,f6.0,t32,"   // &
                                            "f6.0,t44,f8.0,t58,f8.0,t69,"   // &
                                            "i4,i2,i2,i2,i2)"
        character(len=*), parameter :: time_info_format =       &
                                            "(t69,i4,i2,i2,i2,i2)"

        ! Local
        integer, parameter :: OWI_unit = 156
        integer :: i, time(5, 2), total_time, dt


        ! Read in start and end dates of file from first header line
        open(OWI_unit, file=pressure_file, status='old', action='read')

        ! Total number of time in seconds of the dataset
        read(OWI_unit, header_format) time(1:4, 1), time(1:4, 2)
        total_time =   seconds_from_epoch(time(1:4, 2))           &
                     - seconds_from_epoch(time(1:4, 1))

        ! Read second header from file to obtain array sizes and first timestep
        read(OWI_unit, full_info_format) my, mx, dx, dy, swlat, swlon, time(:, 1)

        ! ! Would need to multiply by 2 if using the wind file
        do i=1, (mx * my / 8 + merge(0, 1, mod(mx * my, 8) == 0))
            read(OWI_unit, *)
        end do
        read(OWI_unit, time_info_format) time(:, 2)

        close(OWI_unit)

        dt = seconds_from_epoch(time(:, 2)) - seconds_from_epoch(time(:, 1))
        mt = (total_time / dt) + 1

    end subroutine read_OWI_ASCII_header


    ! === read_OWI_ASCII =======================================================
    ! Reads the OWI wind/pressure files and fills the storm data arrays.
    ! OWI cannot random-access a subregion, so each full mx_full x my_full
    ! field is read into a temporary and only the crop window
    ! [i0:i0+mx-1, j0:j0+my-1] is stored.  storm%longitude / storm%latitude
    ! are set by the caller (set_storm) to the cropped coordinates.
    subroutine read_OWI_ASCII(wind_file, pressure_file, mx_full, my_full, mt, &
                              i0, j0, mx, my, storm, seconds_from_offset)

        use utility_module, only: seconds_from_epoch

        implicit none

        ! Input arguments
        type(gridded_met_forcing_type) :: storm
        character(len=*), intent(in) :: wind_file, pressure_file
        integer, intent(in) :: mx_full, my_full, mt, i0, j0, mx, my
        integer, intent(in) :: seconds_from_offset

        ! Local storage
        integer, parameter :: wind_unit = 700, pressure_unit = 800
        integer :: i, j, n, time(5)
        real(kind=8), allocatable :: u_full(:,:), v_full(:,:), p_full(:,:)

        allocate(u_full(mx_full, my_full), v_full(mx_full, my_full), &
                 p_full(mx_full, my_full))

        ! Open both storm forcing files
        open(wind_unit, file=wind_file, status='old', action='read')
        open(pressure_unit, file=pressure_file, status='old', action='read')

        ! Skip file headers
        read(wind_unit, *)
        read(pressure_unit, *)
        ! Loop over all timesteps
        do n = 1, mt
            ! Read each time from the next array
            read(wind_unit, '(t69, i4,i2,i2,i2, i2)') time
            storm%time(n) = seconds_from_epoch(time) - seconds_from_offset

            read(wind_unit, '(8f10.0)') ((u_full(i,j),i=1,mx_full),j=1,my_full)
            read(wind_unit, '(8f10.0)') ((v_full(i,j),i=1,mx_full),j=1,my_full)

            read(pressure_unit, *) ! Skip header line since we have it from above
            read(pressure_unit, '(8f10.0)') ((p_full(i,j),i=1,mx_full),j=1,my_full)

            ! Keep only the crop window; convert pressure from Pa to hPa.
            storm%wind_u(:,:,n) = u_full(i0:i0+mx-1, j0:j0+my-1)
            storm%wind_v(:,:,n) = v_full(i0:i0+mx-1, j0:j0+my-1)
            storm%pressure(:,:,n) = p_full(i0:i0+mx-1, j0:j0+my-1) * 100.0
        end do
        close(wind_unit)
        close(pressure_unit)

        deallocate(u_full, v_full, p_full)

    end subroutine read_OWI_ASCII


    ! ==========================================================================
    !  Management functions
    ! ==========================================================================

    ! === storm_location(t,storm) ==============================================
    ! Interpolate location of hurricane in the current time interval
    function storm_location(t,storm) result(location)
        ! used in other potential data storm types, requires eye location
        implicit none

        ! Input
        real(kind=8), intent(in) :: t
        type(gridded_met_forcing_type), intent(in) :: storm

        ! Output
        real(kind=8) :: location(2)

        stop "Storm location for data storms is not supported."

    end function storm_location


    ! === storm_direction ======================================================
    ! Angle off of due north that the storm is traveling
    real(kind=8) function storm_direction(t, storm) result(theta)
        ! Used for other types of data storm types, requires eye location
        implicit none

        ! Input
        real(kind=8), intent(in) :: t
        type(gridded_met_forcing_type), intent(in) :: storm

        stop "Storm direction for data storms is not supported."

    end function storm_direction

    ! === set_ascii_fields =====================================================
    ! Stub that points to the generic set_data_fields
    subroutine set_ascii_fields(maux, mbc, mx, my, xlower, ylower,    &
                                dx, dy, t, aux, wind_index,           &
                                pressure_index, storm)
        implicit none
        integer, intent(in) :: maux, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t
        type(gridded_met_forcing_type), intent(in) :: storm
        integer, intent(in) :: wind_index, pressure_index
        real(kind=8), intent(inout) :: aux(maux, 1-mbc:mx+mbc, 1-mbc:my+mbc)

        call set_data_fields(maux, mbc, mx, my, xlower, ylower, dx, dy, t,     &
                             aux, wind_index, pressure_index, storm)

    end subroutine set_ascii_fields


    ! === set_netcdf_fields ====================================================
    ! Stub that points to the generic set_data_fields
    subroutine set_netcdf_fields(maux, mbc, mx, my, xlower, ylower,    &
                                 dx, dy, t, aux, wind_index,           &
                                 pressure_index, storm)
        implicit none
        integer, intent(in) :: maux, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t
        type(gridded_met_forcing_type), intent(in) :: storm
        integer, intent(in) :: wind_index, pressure_index
        real(kind=8), intent(inout) :: aux(maux, 1-mbc:mx+mbc, 1-mbc:my+mbc)

        call set_data_fields(maux, mbc, mx, my, xlower, ylower, dx, dy, t,     &
                             aux, wind_index, pressure_index, storm)

    end subroutine set_netcdf_fields

    ! === set_data_fields ======================================================
    ! Fills out data for current time step and current patch
    subroutine set_data_fields(maux, mbc, mx, my, xlower, ylower,    &
                               dx, dy, t, aux, wind_index,           &
                               pressure_index, storm)

        implicit none

        integer, intent(in) :: maux, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t

        ! Storm description
        type(gridded_met_forcing_type), intent(in) :: storm

        ! Array storing wind and pressure field
        integer, intent(in) :: wind_index, pressure_index
        real(kind=8), intent(inout) :: aux(maux, 1-mbc:mx+mbc, 1-mbc:my+mbc)

        if (interp_code == 0) then
            ! *** LEGACY *** will be removed in v5.16
            call set_data_fields_legacy(maux, mbc, mx, my, xlower, ylower,     &
                                        dx, dy, t, aux, wind_index,            &
                                        pressure_index, storm)
        else if (interp_code == 1) then
            call set_data_fields_bilinear(maux, mbc, mx, my, xlower, ylower,   &
                                          dx, dy, t, aux, wind_index,          &
                                          pressure_index, storm)
        end if

    end subroutine set_data_fields


    ! === Legacy Data Field Interpolation ======================================
    ! *** LEGACY *** Will be removed in v 5.16 in favor of bilinear interp
    subroutine set_data_fields_legacy(maux, mbc, mx, my, xlower, ylower,    &
                                      dx, dy, t, aux, wind_index,           &
                                      pressure_index, storm)

        use geoclaw_module, only: Pa => ambient_pressure, pi
        use utility_module, only: point_in_rectangle, rects_intersect

        implicit none
        ! subroutine i/o
        integer, intent(in) :: maux, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t

        ! Storm description
        type(gridded_met_forcing_type), intent(in) :: storm

        ! Array storing wind and pressure field
        integer, intent(in) :: wind_index, pressure_index
        real(kind=8), intent(inout) :: aux(maux, 1-mbc:mx+mbc, 1-mbc:my+mbc)

        ! Local storage
        real(kind=8) :: u_value, v_value, p_value
        integer :: i, j
        real(kind=8) :: x, y

        ! Temporally interpolated fields
        real(kind=8) :: wind_u(size(storm%longitude),size(storm%latitude))
        real(kind=8) :: wind_v(size(storm%longitude), size(storm%latitude))
        real(kind=8) :: pressure(size(storm%longitude),size(storm%latitude))

        ! Edge ramp support.  The forcing extent is the (possibly cropped)
        ! data extent ext = [lon_min, lat_min, lon_max, lat_max]; forcing is
        ! applied inside ext and tapered to ambient over the innermost
        ! ramp_eff degrees of that boundary.  ramp_eff is ramp_width only
        ! when a crop is active — without a crop there is no artificial edge
        ! to ramp, so the full file is applied with a hard cutoff at its edge.
        real(kind=8) :: d, ramp, ramp_eff, xhi, yhi, ext(4)

        ext = [storm%longitude(1), storm%latitude(1),                          &
        storm%longitude(size(storm%longitude)),                         &
        storm%latitude(size(storm%latitude))]
        ramp_eff = merge(ramp_width, 0.0d0, has_crop)

        ! Skip the patch entirely if it does not overlap the data extent.
        xhi = xlower + (mx + mbc - 0.5d0) * dx
        yhi = ylower + (my + mbc - 0.5d0) * dy
        if (rects_intersect([xlower, ylower, xhi, yhi], ext)) then

            ! Get the wind and pressure arrays for the current timestep
            call interp_time(storm, t, wind_u, wind_v, pressure)

            ! Loop over every point in the patch and fill in the data
            do j=1-mbc, my+mbc
                y = ylower + (j-0.5d0) * dy
                do i=1-mbc, mx+mbc
                    x = xlower + (i-0.5d0) * dx

                    ! Inside the data extent: interpolate and taper near edges.
                    if (point_in_rectangle([x, y], ext)) then

                        aux(wind_index, i, j) = spatial_interp(storm, x, y, wind_u)
                        aux(wind_index + 1, i, j) = spatial_interp(storm, x, y, wind_v)
                        aux(pressure_index, i, j) = spatial_interp(storm, x, y, pressure)

                        ! d = distance to the nearest edge of ext (>= 0 inside).
                        ! Raised-cosine taper: 0 at the edge, 1 at ramp_eff in.
                        d = min(x - ext(1), ext(3) - x,                        &
                                y - ext(2), ext(4) - y)
                        if (ramp_eff <= 0.0d0 .or. d >= ramp_eff) then
                            ramp = 1.d0
                        else
                            ramp = 0.5d0 * (1.d0 - cos(pi * d / ramp_eff))
                        end if
                        aux(pressure_index,i,j) =                              &
                                    Pa + (aux(pressure_index,i,j) - Pa)        &
                                                    * ramp * pressure_scaling
                        aux(wind_index:wind_index+1,i,j) =                     &
                                    aux(wind_index:wind_index+1,i,j)           &
                                                        * ramp * wind_scaling

                    else
                        aux(wind_index:wind_index + 1, i, j) = 0.d0
                        aux(pressure_index, i, j) = Pa
                    end if
                end do
            end do
        else
            aux(wind_index:wind_index+1, :, :) = 0.d0
            aux(pressure_index, :, :) = Pa
        end if

    end subroutine set_data_fields_legacy

    ! storm_index(t,storm)
    ! Finds the index of the next storm data point
    !
    ! *** LEGACY *** Will be removed in v 5.16 in favor of bilinear interp
    integer function storm_index(t, storm) result(index)

        implicit none

        ! Input
        real(kind=8), intent(in) :: t
        type(gridded_met_forcing_type), intent(in) :: storm

        ! Locals
        real(kind=8) :: t0,t1
        logical :: found

        ! Figure out where we are relative to the last time we checked for the
        ! index (stored in last_storm_index)
        ! Check if we are already beyond the end of the last forecast time
        if (last_storm_index == size(storm%time) + 1) then
            index = size(storm%time) + 1
        else
            t0 = storm%time(last_storm_index - 1)
            t1 = storm%time(last_storm_index)

            ! Check to see if we are close enough to the current index to just
            ! use that, tolerance is based on TRACKING_TOLERANCE
            if ((abs(t0 - t) < TRACKING_TOLERANCE) .or.   &
                (abs(t1 - t) < TRACKING_TOLERANCE) .or.   &
                (t0 < t .and. t < t1)) then

                index = last_storm_index
            else if ( t1 < t ) then
                found = .false.
                do index=last_storm_index+1,size(storm%time)
                    if (t < storm%time(index)) then
                        found = .true.
                        exit
                    endif
                enddo
                ! Assume we have gone past last forecast time
                if (.not. found) then
                    index = size(storm%time) + 1
                endif
            else
                ! Fail gracefully
                if (last_storm_index == 2) then
                    index = -1
                else
                    do index=last_storm_index-1,2,-1
                        if (storm%time(index-1) < t) exit
                    enddo
                endif
            endif
        endif

    end function storm_index

    ! interp_time(storm, t, wind_u, wind_v, pressure)
    !   Interpolate storm arrays to get current time
    ! 
    ! *** LEGACY *** Will be removed in v 5.16 in favor of bilinear interp
    subroutine interp_time(storm, t, wind_u, wind_v, pressure)

        implicit none
        ! Subroutine IO
        type(gridded_met_forcing_type), intent(in) :: storm
        real(kind=8), intent(in) :: t
        real(kind=8), intent(inout) :: wind_u(size(storm%longitude),        &
                                              size(storm%latitude))
        real(kind=8), intent(inout) :: wind_v(size(storm%longitude),        &
                                              size(storm%latitude))
        real(kind=8), intent(inout) :: pressure(size(storm%longitude),      &
                                                size(storm%latitude))

        ! Local storage
        integer :: i
        real(kind=8) :: tn, tnm, weight

        ! Get indices of bracketing storm fields
        last_storm_index = 2
        i = storm_index(t, storm)
        last_storm_index = i

        ! List of possible error conditions
        if (i <= 1) then
            if (i == 0) then
                print *,"Invalid storm forecast requested for t = ",t
                print *,"Time requested is before any forecast data."
                print *,"    first time = ",storm%time(1)
                print *,"   ERROR = ",i
                stop
            else if (i > size(storm%time) + 2) then
                print *,"Invalid storm indexing, i > num_casts + 2..."
                print *,"This really should not happen, what have you done?"
                stop
            endif
        endif
        if (i == size(storm%time) + 1) then
            i = i -1
            wind_u = storm%wind_u(:,:,i)
            wind_v = storm%wind_v(:,:,i)
            pressure = storm%pressure(:,:,i)
        else
            tn = storm%time(i)
            tnm = storm%time(i - 1)
            weight = (t - tnm) / (tn - tnm)
            wind_u = (storm%wind_u(:,:,i) - storm%wind_u(:,:,i - 1)) * weight + &
                      storm%wind_u(:,:, i-1)
            wind_v = (storm%wind_v(:,:,i) - storm%wind_v(:,:,i - 1)) * weight + &
                      storm%wind_v(:,:, i-1)
            pressure = (storm%pressure(:,:,i) - storm%pressure(:,:,i - 1)) * weight + &
                        storm%pressure(:,:,i - 1)
        end if

    end subroutine interp_time

    ! pure function spatial_interp(gridded_met_forcing_type storm, real x, real y, real interp_array(:, :)) -> value(:, :)
    !   Spatially interpolate interp_array onto (x,y) point
    ! *** LEGACY *** Will be removed in v 5.16 in favor of bilinear interp
    pure real(kind=wp) function spatial_interp(storm, x, y, interp_array) result(value)

        implicit none

        ! Input
        type(gridded_met_forcing_type), intent(in) :: storm
        real(kind=wp), intent(in) :: x, y, interp_array(size(storm%longitude),  &
                                                       size(storm%latitude))

        ! *** LEGACY *** will be removed in v5.16
        real(kind=wp) :: q11, q12, q21, q22
        real(kind=wp) :: llon, llat, ulon, ulat
        real(kind=wp) :: storm_dx, storm_dy ! initial wind field dx and dy
        integer :: xidx_low, xidx_high, yidx_low, yidx_high

        ! Get the data resolution
        storm_dx = storm%longitude(2) - storm%longitude(1)
        storm_dy = storm%latitude(2) - storm%latitude(1)

        ! Add a edge case handling that reflects the boundary
        if (x < minval(storm%longitude) .or. x > maxval(storm%longitude) .or. &
            y < minval(storm%latitude) .or. y > maxval(storm%latitude)) then
                ! Set safe defaults in case of out-of-bounds
                xidx_low = 1
                xidx_high = 1
                yidx_low = 1
                yidx_high = 1

                if (x < minval(storm%longitude)) then
                    xidx_low = 1
                    xidx_high = 1
                elseif (x > maxval(storm%longitude)) then
                    xidx_low = size(storm%longitude)
                    xidx_high = size(storm%longitude)
                endif
                if (y < minval(storm%latitude)) then
                    yidx_low = 1
                    yidx_high = 1
                elseif (y > maxval(storm%latitude)) then
                    yidx_low = size(storm%latitude)
                    yidx_high = size(storm%latitude)
                endif

                value = interp_array(xidx_low, yidx_low)

        else
            call find_nearest(storm, x - storm_dx, y - storm_dy, llon, llat,  xidx_low, yidx_low)
            call find_nearest(storm, x + storm_dx, y + storm_dy, ulon, ulat,  xidx_high, yidx_high)
            ! Find the values at the corners
            q11 = interp_array(xidx_low, yidx_low)
            q12 = interp_array(xidx_low, yidx_high)
            q21 = interp_array(xidx_high, yidx_low)
            q22 = interp_array(xidx_high, yidx_high)

            ! Calculate the value at the center of the box using bilinear interpolation
            value = (q11 * (ulon - x) * (ulat - y) + &
                    q21 * (x - llon) * (ulat - y) + &
                    q12 * (ulon - x) * (y - llat) + &
                    q22 * (x - llon) * (y - llat)) / ((ulon - llon) * (ulat - llat) + 0.0_wp)

        end if
    end function spatial_interp

    ! find_nearest(storm, x, y, lon, lat, xidx, yidx)
    ! Finds nearest value to x and y for interpolation points. Finds the nearest
    ! actual point to the patch values using minimum distance
    !
    ! *** LEGACY *** Will be removed in v 5.16 in favor of bilinear interp
    pure subroutine find_nearest(storm, x, y, lon, lat,  xidx, yidx)
        implicit none
        ! Subroutine I/O
        type(gridded_met_forcing_type), intent(in) :: storm
        real(kind=8), intent(in) :: x, y
        real(kind=8), intent(out) :: lon, lat
        integer, intent(out) :: xidx, yidx

        xidx = minloc(abs(storm%longitude - x), dim=1)
        yidx = minloc(abs(storm%latitude - y), dim=1)
        lon = storm%longitude(xidx)
        lat = storm%latitude(yidx)
    end subroutine find_nearest

    ! === Bilinear Data Field Interpolation ====================================
    ! subroutine set_data_fields_bilinear(...) 
    !   Compute interpolation of fields for given time on the patch.  This 
    !   variant uses bilinear interpolation and is designed to be thread safe
    !   and significantly faster with cost proportional to the patch, 
    !   independent of the data grid size
    subroutine set_data_fields_bilinear(maux, mbc, mx, my, xlower, ylower,     &
                                        dx, dy, t, aux, wind_index,            &
                                        pressure_index, storm)

        use geoclaw_module, only: Pa => ambient_pressure, pi
        use utility_module, only: point_in_rectangle, rects_intersect

        implicit none
        ! subroutine i/o
        integer, intent(in) :: maux, mbc, mx, my
        real(kind=8), intent(in) :: xlower, ylower, dx, dy, t

        ! Storm description
        type(gridded_met_forcing_type), intent(in) :: storm

        ! Array storing wind and pressure field
        integer, intent(in) :: wind_index, pressure_index
        real(kind=8), intent(inout) :: aux(maux, 1-mbc:mx+mbc, 1-mbc:my+mbc)
        
        ! Local
        integer :: i, j, n, i0, i1, j0, j1, k, M, Nx, Ny
        integer :: ix(1-mbc:mx+mbc), jy(1-mbc:my+mbc) 
        integer :: field_indices(3)
        logical :: hold
        real(kind=wp) :: xlo, ylo, xhi, yhi, ext(4)
        real(kind=wp) :: r0, r1, wt, d, ramp_eff, ramp
        real(kind=wp), dimension(1-mbc:mx+mbc) :: xc, wx
        real(kind=wp), dimension(1-mbc:my+mbc) :: yc, wy
        real(kind=wp), allocatable :: B(:, :, :)

        ! Skip the patch entirely if it does not overlap the data extent.
        xlo = xlower - (mbc - 0.5d0) * dx
        ylo = ylower - (mbc - 0.5d0) * dy
        xhi = xlower + (mx + mbc - 0.5d0) * dx
        yhi = ylower + (my + mbc - 0.5d0) * dy
        ext = [storm%longitude(1), storm%latitude(1),                          &
               storm%longitude(size(storm%longitude)),                         &
               storm%latitude(size(storm%latitude))]
        ramp_eff = merge(ramp_width, 0.0d0, has_crop)
        if (.not.rects_intersect([xlo, ylo, xhi, yhi], ext)) then
            aux(wind_index:wind_index+1, :, :) = 0.0_wp
            aux(pressure_index, :, :) = Pa
            return
        end if

        M = size(storm%time)
        Nx = size(storm%longitude)
        Ny = size(storm%latitude)

        ! Build indexing and tables
        do i=1-mbc, mx+mbc
            xc(i) = xlower + (i - 0.5_wp) * dx
            ix(i) = bracket(storm%longitude, Nx, xc(i))
            wx(i) = weight(storm%longitude, ix(i), xc(i))
        end do
        do j=1-mbc, my+mbc
            yc(j) = ylower + (j - 0.5_wp) * dy
            jy(j) = bracket(storm%latitude, Ny, yc(j))
            wy(j) = weight(storm%latitude, jy(j), yc(j))
        end do
        i0 = minval(ix)
        i1 = maxval(ix) + 1
        j0 = minval(jy)
        j1 = maxval(jy) + 1
        allocate(B(3, i0:i1, j0:j1))

        ! Time interpolation       
        ! Put here as it cannot be in time_interval as a pure subroutine 
        if (t < real(storm%time(1), kind=wp) - TRACKING_TOLERANCE) then
            print *, "ERROR: forcing requested at t =", t,                     &
                        " before first data time", storm%time(1)
            stop 1
        end if
        call time_interval(storm%time, M, t, k, wt, hold)
        if (hold) then
            B(1, :, :) = storm%wind_u(i0:i1, j0:j1, M)
            B(2, :, :) = storm%wind_v(i0:i1, j0:j1, M)
            B(3, :, :) = storm%pressure(i0:i1, j0:j1, M)
        else
            B(1, :, :) = (storm%wind_u(i0:i1, j0:j1, k+1)                      &
                            - storm%wind_u(i0:i1, j0:j1, k)) * wt              &
                                + storm%wind_u(i0:i1, j0:j1, k)
            B(2, :, :) = (storm%wind_v(i0:i1, j0:j1, k+1)                      &
                            - storm%wind_v(i0:i1, j0:j1, k)) * wt              &
                                + storm%wind_v(i0:i1, j0:j1, k)
            B(3, :, :) = (storm%pressure(i0:i1, j0:j1, k+1)                    &
                            - storm%pressure(i0:i1, j0:j1, k)) * wt            &
                                + storm%pressure(i0:i1, j0:j1, k)
        end if
        
        ! Spatial Interpolation
        field_indices = [wind_index, wind_index + 1, pressure_index]
        do j=1-mbc, my+mbc
            do i=1-mbc, mx+mbc
                if (point_in_rectangle([xc(i), yc(j)], ext)) then
                    do n=1, 3
                        r0 = (1.0_wp - wx(i)) * B(n, ix(i), jy(j))             &
                            +          wx(i)  * B(n, ix(i) + 1, jy(j))
                        r1 = (1.0_wp - wx(i)) * B(n, ix(i), jy(j) + 1)         &
                            +          wx(i)  * B(n, ix(i) + 1, jy(j) + 1)
                        aux(field_indices(n), i, j) = (1.0_wp - wy(j)) * r0    &
                                                        + wy(j) * r1
                    end do

                    ! Tapering and scaling
                    d = min(xc(i) - ext(1), ext(3) - xc(i),                    &
                            yc(j) - ext(2), ext(4) - yc(j))
                    if (ramp_eff <= 0.0_wp .or. d >= ramp_eff) then
                        ramp = 1.0_wp
                    else
                        ramp = 0.5_wp * (1.0_wp - cos(pi * d / ramp_eff))
                    end if
                    aux(pressure_index,i,j) =                                  &
                                Pa + (aux(pressure_index,i,j) - Pa)            &
                                                * ramp * pressure_scaling
                    aux(wind_index:wind_index+1,i,j) =                         &
                                aux(wind_index:wind_index+1,i,j)               &
                                                * ramp * wind_scaling
                
                else
                    aux(wind_index:wind_index+1, i, j) = 0.0_wp
                    aux(pressure_index, i, j) = Pa
                end if
            end do
        end do

    end subroutine set_data_fields_bilinear

    ! time_interval(tau, M, t, k, wt, hold)
    !   in: int tau(:) -- storm%time, int in seconds, strictly increasing M>=2,
    !                     we are also checking for t < tau(1) outside of here
    !       real(wp) t
    !   out: int k, real(wp) wt, logical hold, always defined
    pure subroutine time_interval(tau, M, t, k, wt, hold)

        implicit none

        ! Input
        real(kind=wp), intent(in) :: t
        integer, intent(in) :: tau(:), M

        ! Output
        integer, intent(out) :: k
        real(kind=wp), intent(out) :: wt
        logical, intent(out) :: hold

        ! Hold the last field
        if (t >= real(tau(M), kind=wp)) then
            k = M
            wt = 0.0_wp
            hold = .true.
        else
            ! We are in the valid data interval
            k = bracket(real(tau, kind=wp), M, t)
            wt = (t - real(tau(k), kind=wp)) /                                 &
                    (real(tau(k+1), kind=wp) - real(tau(k), kind=wp))
            hold = .false.
        end if

    end subroutine time_interval

    ! pure function bracket(real a(:), int N, real x) -> int i
    !   Find index for enclosing interval 
    !   Pre:  For N >= 2, a strictly increasing (A1, A2); x finite (A3)
    !   Post: 1 <= i <= N - 1 and
    !           a(i) <= x < a(i+1)    if a(1) <= x < a(N)
    !           i = 1                 if x < a(1)
    !           i = N - 1             if x >= a(N)
    pure integer function bracket(a, N, x) result(i)

        implicit none

        ! Input
        real(kind=wp), intent(in) :: a(:), x
        integer, intent(in) :: N
        ! Local
        integer :: lo, hi, mid

        lo = 1
        hi = N
        do while (hi - lo > 1)
            mid = lo + (hi - lo) / 2
            if (a(mid) <= x) then
                lo = mid
            else
                hi = mid
            end if
        end do
        i = lo

    end function bracket

    ! pure function weight(real a(:), int i, real x) -> real W
    !   Compute the weight from coordinates a inside of interval i at point x
    pure real(kind=wp) function weight(a, i, x) result(w)

        implicit none

        ! Input
        real(kind=wp), intent(in) :: a(:), x
        integer, intent(in) :: i

        w = (x - a(i)) / (a(i+1) - a(i))
        w = min(1.0_wp, max(0.0_wp, w))   ! constant extrap outside of [a(1), a(N)]

    end function weight

end module gridded_met_forcing_module
