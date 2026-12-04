! ============================================================================
!  Module for topography data
! ============================================================================
module topo_module

    use amr_module, only: xlower,xupper,ylower,yupper,hxposs,hyposs,nghost
    implicit none

    logical, private :: module_setup = .false.

    ! Work array for topography for all t
    real(kind=8), allocatable :: topowork(:)

    ! Topography file data
    integer :: test_topography
    character(len=512), allocatable :: topofname(:)
    integer :: mtopofiles
    integer(kind=8) :: mtoposize
    real(kind=8), allocatable :: xlowtopo(:), ylowtopo(:), tlowtopo(:)
    real(kind=8), allocatable :: xhitopo(:), yhitopo(:), thitopo(:)
    real(kind=8), allocatable :: dxtopo(:), dytopo(:)
    real(kind=8), allocatable :: topotime(:)
    integer(kind=8), allocatable :: mtopo(:), i0topo(:)
    integer, allocatable :: mxtopo(:), mytopo(:), mtopoorder(:)
    integer, allocatable :: itopotype(:)
    integer, allocatable :: topoID(:),topo0save(:)
    logical :: topo_finalized

    ! Moving topography support
    integer :: imovetopo, aux_finalized

    ! Analytic topography
    real(kind=8), private :: topo_left, topo_right, topo_location
    real(kind=8), private :: topo_x0,topo_x1,topo_x2,topo_basin_depth
    real(kind=8), private :: topo_shelf_depth,topo_shelf_slope,topo_beach_slope

    ! NetCDF4 support
    real(kind=4), parameter :: CONVENTION_REQUIREMENT = 1.0

    ! Round-off allowance where a crop edge meets a grid point, as a fraction
    ! of the grid spacing: a point within CROP_TOL*dx outside a crop edge
    ! counts as on it.  Guards round-off only; it does not move crop edges.
    ! Must equal coordinate_tools.CROP_TOL in Python, which selects the same
    ! window (tests/test_crop_tolerance.py checks this).
    real(kind=8), parameter :: CROP_TOL = 1.0d-6

    ! NetCDF descriptor fields — one slot per topo file, populated from the
    ! descriptor lines in topo.data by read_netcdf_descriptor (type 4 only;
    ! nc_lon_wrap_offset is read with each entry's settings, for every type).
    character(len=64), allocatable :: nc_var_name(:)     ! topo variable name
    character(len=64), allocatable :: nc_x_name(:)     ! x coordinate variable name
    character(len=64), allocatable :: nc_y_name(:)     ! y coordinate variable name
    character(len=256), allocatable :: nc_units(:)       ! z 'units' attribute at make data
    logical,           allocatable :: nc_has_units(:)    ! the file had a 'units' attribute
    character(len=8),  allocatable :: nc_fill_action(:)  ! 'abort' or 'warn'
    real(kind=8),      allocatable :: nc_lon_wrap_offset(:) ! longitude 0-360 wrap: x_domain = x_file + lon_wrap_offset
    real(kind=8),      allocatable :: nc_scale_factor(:) ! multiply elevation by this on read (unit conversion -> meters)
    real(kind=8),      allocatable :: nc_fill_value(:)   ! fill/nodata sentinel
    logical,           allocatable :: nc_has_fill(:)     ! fill_value was specified

    ! Per-file preprocessing parameters — read from the 8 new lines in topo.data
    ! for all topo file types (2, 3, 4, 5). Type-1 files are skipped.
    real(kind=8), allocatable :: topo_crop_extent(:,:)  ! (4,n): x1,x2,y1,y2 domain coords; all-zero=no crop
    integer,      allocatable :: topo_coarsen(:)         ! subsampling factor (1=none)
    integer,      allocatable :: topo_buffer(:)          ! buffer cells (grid points) around crop region
    real(kind=8), allocatable :: topo_align(:,:)         ! (2,n): align point (valid when topo_has_align)
    logical, allocatable :: topo_has_align(:)            ! align given (None in topo.data = not given)
    real(kind=8), allocatable :: topo_x_shift(:)         ! x coordinate registration offset
    real(kind=8), allocatable :: topo_y_shift(:)         ! y coordinate registration offset
    real(kind=8), allocatable :: topo_z_shift(:)         ! bulk datum offset
    logical,      allocatable :: topo_negate_z(:)        ! explicit Z sign flip

    ! Full (un-cropped) file sizes and kept-window start indices for types 2/3,
    ! saved by read_topo_settings so read_topo_file can extract the kept
    ! (cropped/coarsened) lattice: 0-based indices from the file's south-west
    ! corner; kept points are topo_i_start + k*topo_coarsen, k = 0..mxtopo-1.
    integer,      allocatable :: mxtopo_full(:), mytopo_full(:)
    integer,      allocatable :: topo_i_start(:), topo_j_start(:)

    ! Per-file dtopo preprocessing parameters — read from the 8 preprocessing
    ! lines in dtopo.data.  x_shift, y_shift, z_shift and negate_z are
    ! implemented for dtopography; the others trigger a stop in
    ! read_dtopo_settings.
    real(kind=8), allocatable :: dtopo_x_shift(:), dtopo_y_shift(:)
    real(kind=8), allocatable :: dtopo_z_shift(:)
    logical,      allocatable :: dtopo_negate_z(:)

    ! NetCDF descriptor values for type-4 dtopo files, parsed from the
    ! descriptor lines in dtopo.data by read_dtopo_netcdf_descriptor.  The
    ! time axis stays in the file: read_dtopo_header reads it and computes
    ! t = offset + dnc_time_scale * raw.  Units are resolved in Python; the
    ! *_units strings are the attributes they came from, checked against the
    ! file (dev/design/topo_input_roadmap.md §2.8).
    character(len=64), allocatable :: dnc_var_name(:), dnc_x_name(:), &
                                      dnc_y_name(:), dnc_time_name(:)
    character(len=256), allocatable :: dnc_units(:), dnc_time_units(:)
    logical, allocatable :: dnc_has_units(:), dnc_has_time_units(:)
    real(kind=8), allocatable :: dnc_lon_wrap_offset(:)
    real(kind=8), allocatable :: dnc_scale_factor(:) ! multiply deformation by this on read (-> meters)
    real(kind=8), allocatable :: dnc_time_scale(:)   ! seconds per file time unit
    real(kind=8), allocatable :: dnc_time_offset(:)  ! seconds (when dnc_has_time_offset)
    logical, allocatable :: dnc_has_time_offset(:)   ! None: default t = 0 rule
    logical, allocatable :: dnc_has_descriptor(:)

    ! dtopo variables
    ! Work array
    real(kind=8), allocatable :: dtopowork(:)
    real(kind=8) :: dt_max_dtopo

    ! File data parameters
    character(len=512), allocatable :: dtopofname(:)
    real(kind=8), allocatable :: xlowdtopo(:),ylowdtopo(:),xhidtopo(:)
    real(kind=8), allocatable :: yhidtopo(:),t0dtopo(:),tfdtopo(:)
    real(kind=8), allocatable :: dxdtopo(:),dydtopo(:),dtdtopo(:)
    real(kind=8), allocatable :: tdtopo1(:),tdtopo2(:),taudtopo(:)

    integer, allocatable :: mxdtopo(:), mydtopo(:), mtdtopo(:)
    integer(kind=8), allocatable :: mdtopo(:), i0dtopo(:)
    integer, allocatable :: dtopotype(:), mdtopoorder(:),kdtopo1(:),kdtopo2(:)
    integer(kind=8), allocatable :: index0_dtopowork1(:),index0_dtopowork2(:)

    integer :: num_dtopo
    real(kind=8) dz
    logical, allocatable :: topoaltered(:) !don't think this is needed anymore

    ! Initial topography
    ! Work array for initial topography (only arrays where topo evolves)
    real(kind=8), allocatable :: topo0work(:)
    integer, allocatable :: topo0ID(:)
    integer(kind=8), allocatable :: i0topo0(:)
    integer(kind=8) :: mtopo0size
    integer :: mtopo0files

    real(kind=8) topo_missing

contains

    ! ========================================================================
    ! Read topography files as specified in topography.data
    !
    ! Each topography file has a type stored in topotype(i).
    !   topotype = 1:  standard GIS format: 3 columns: lon,lat,height(m)
    !   topotype = 2:  Header as in DEM file, height(m) one value per line
    !   topotype = 3:  Header as in DEM file, height(m) one row per line
    ! For other formats modify readtopo routine.
    !
    ! advancing northwest to northeast then from north to south. Values should
    ! be uniformly spaced.
    !
    ! Finest value of topography in a given region will be used for
    ! computation
    ! ========================================================================
    subroutine read_topo_settings(restart,file_name)

        use geoclaw_module
        use utility_module, only: read_keyed_line, is_none

        implicit none

        ! Input arguments
        character(len=*), intent(in), optional :: file_name
        logical, intent(in) :: restart

        ! Locals
        integer, parameter :: iunit = 7
        integer :: i,j,rank,irank,jrank,krank,idtopo
        real(kind=8) :: area, area_domain, area_maxj, area_tol
        real(kind=8), allocatable :: areatopo(:)
        ! Crop index locals (types 2/3 only)
        integer :: i_start, i_end, j_start, j_end
        real(kind=8) :: x1_c, x2_c, y1_c, y2_c
        ! topo.data reading: every line is `value =: key` (read_keyed_line)
        character(len=256) :: data_file
        character(len=4096) :: val
        if (.not.module_setup) then

            ! Open and begin parameter file output
            write(GEO_PARM_UNIT,*) ' '
            write(GEO_PARM_UNIT,*) '--------------------------------------------'
            write(GEO_PARM_UNIT,*) 'SETTOPO:'
            write(GEO_PARM_UNIT,*) '---------'


            if (present(file_name)) then
                data_file = file_name
            else
                data_file = 'topo.data'
            endif
            call opendatafile(iunit, trim(data_file))
            ! Read in value to use in place of no_data_value in topofile
            call read_keyed_line(iunit, data_file, 'topo_missing', val)
            read(val,*) topo_missing

            ! Read in topography specification type
            call read_keyed_line(iunit, data_file, 'test_topography', val)
            read(val,*) test_topography

            ! Primary topography type, read in topography files specified
            if (test_topography == 0) then
                call read_keyed_line(iunit, data_file, 'ntopofiles', val)
                read(val,*) mtopofiles

                if (mtopofiles == 0) then
                    write(GEO_PARM_UNIT,*) '   mtopofiles = 0'
                    write(GEO_PARM_UNIT,*) '   No topo files specified, '
                    write(GEO_PARM_UNIT,*) '          will set B(x,y) = 0 in setaux'
                    return
                endif

                ! modified topo ordering algorithm for v5.14.0:
                ! don't increment mtopofiles by num_dtopo until
                ! after the initial ordering is done

                write(GEO_PARM_UNIT,*) '   mtopofiles = ',mtopofiles

                ! Allocate arrays for each file,
                ! including space for the topo_for_dtopo array:
                mtopofiles = mtopofiles + num_dtopo  ! increment for allocates
                allocate(mxtopo(mtopofiles),mytopo(mtopofiles))
                allocate(xlowtopo(mtopofiles),ylowtopo(mtopofiles))
                allocate(tlowtopo(mtopofiles),xhitopo(mtopofiles),yhitopo(mtopofiles))
                allocate(thitopo(mtopofiles),dxtopo(mtopofiles),dytopo(mtopofiles))
                allocate(topofname(mtopofiles),itopotype(mtopofiles))
                allocate(i0topo(mtopofiles),mtopo(mtopofiles),mtopoorder(mtopofiles))
                allocate(topoID(mtopofiles),topotime(mtopofiles),topo0save(mtopofiles))
                allocate(i0topo0(mtopofiles),topo0ID(mtopofiles))
                allocate(areatopo(mtopofiles))

                ! NetCDF descriptor arrays — allocated for all files; only
                ! filled in for type 4 entries by read_netcdf_descriptor.
                allocate(nc_var_name(mtopofiles), nc_x_name(mtopofiles))
                allocate(nc_y_name(mtopofiles), nc_units(mtopofiles))
                allocate(nc_has_units(mtopofiles), nc_fill_action(mtopofiles))
                allocate(nc_lon_wrap_offset(mtopofiles), nc_fill_value(mtopofiles))
                allocate(nc_scale_factor(mtopofiles))
                allocate(nc_has_fill(mtopofiles))
                nc_var_name      = ''
                nc_x_name      = ''
                nc_y_name      = ''
                nc_units         = ''
                nc_has_units     = .false.
                nc_fill_action   = 'abort'
                nc_lon_wrap_offset    = 0.0d0
                nc_scale_factor  = 1.0d0
                nc_fill_value    = 0.0d0
                nc_has_fill      = .false.

                allocate(topo_crop_extent(4, mtopofiles), topo_coarsen(mtopofiles))
                allocate(topo_buffer(mtopofiles), topo_align(2, mtopofiles))
                allocate(topo_has_align(mtopofiles))
                allocate(topo_x_shift(mtopofiles), topo_y_shift(mtopofiles))
                allocate(topo_z_shift(mtopofiles))
                allocate(topo_negate_z(mtopofiles))
                topo_crop_extent = 0.0d0
                topo_coarsen     = 1
                topo_buffer      = 0
                topo_align       = 0.0d0
                topo_has_align   = .false.
                topo_x_shift     = 0.0d0
                topo_y_shift     = 0.0d0
                topo_z_shift     = 0.0d0
                topo_negate_z    = .false.

                allocate(mxtopo_full(mtopofiles), mytopo_full(mtopofiles))
                allocate(topo_i_start(mtopofiles), topo_j_start(mtopofiles))
                mxtopo_full = 0
                mytopo_full = 0
                topo_i_start  = 0
                topo_j_start  = 0

                mtopofiles = mtopofiles - num_dtopo  ! decrement after allocates

                do i=1,mtopofiles
                    call read_keyed_line(iunit, data_file, 'topo_path', val)
                    read(val,*) topofname(i)
                    call read_keyed_line(iunit, data_file, 'topo_type', val)
                    read(val,*) itopotype(i)

                    ! Deprecation warning for topo_type=1 (unstructured).
                    if (abs(itopotype(i)) == 1) then
                        print *, "WARNING: topo_type=1 is deprecated. Convert to topo_type=2, 3,"
                        print *, "  or 4 using topotools.Topography. Unstructured type-1 data is"
                        print *, "  not supported and will produce incorrect results."
                    end if

                    ! The per-file settings lines, present for ALL file types
                    ! (written by TopographyData.write()).  An unset crop or
                    ! align is None; an unset crop is kept as the all-zero
                    ! sentinel (never a valid crop, which needs x1 < x2), and
                    ! align has its own flag because [0, 0] is a valid align.
                    call read_keyed_line(iunit, data_file, 'crop_extent', val)
                    if (.not. is_none(val)) read(val,*) topo_crop_extent(:,i)
                    call read_keyed_line(iunit, data_file, 'coarsen', val)
                    read(val,*) topo_coarsen(i)
                    call read_keyed_line(iunit, data_file, 'buffer', val)
                    read(val,*) topo_buffer(i)
                    call read_keyed_line(iunit, data_file, 'align', val)
                    topo_has_align(i) = .not. is_none(val)
                    if (topo_has_align(i)) read(val,*) topo_align(:,i)
                    call read_keyed_line(iunit, data_file, 'x_shift', val)
                    read(val,*) topo_x_shift(i)
                    call read_keyed_line(iunit, data_file, 'y_shift', val)
                    read(val,*) topo_y_shift(i)
                    call read_keyed_line(iunit, data_file, 'z_shift', val)
                    read(val,*) topo_z_shift(i)
                    call read_keyed_line(iunit, data_file, 'negate_z', val)
                    read(val,*) topo_negate_z(i)
                    call read_keyed_line(iunit, data_file, 'lon_wrap_offset', val)
                    read(val,*) nc_lon_wrap_offset(i)
                    if (abs(itopotype(i)) /= 4 .and. &
                            nc_lon_wrap_offset(i) /= 0.0d0) then
                        print *, "ERROR in read_topo_settings: lon_wrap_offset ", &
                            "is only implemented for NetCDF (topo_type 4); ", &
                            trim(topofname(i)), " has type ", itopotype(i)
                        stop 1
                    end if

                    ! Preprocessing is not supported for topo_type=1.
                    if (abs(itopotype(i)) == 1 .and. ( &
                            any(topo_crop_extent(:,i) /= 0.0d0) .or. &
                            topo_coarsen(i) > 1 .or. &
                            topo_buffer(i) /= 0 .or. &
                            topo_has_align(i) .or. &
                            topo_negate_z(i) .or. &
                            topo_x_shift(i) /= 0.0d0 .or. &
                            topo_y_shift(i) /= 0.0d0 .or. &
                            topo_z_shift(i) /= 0.0d0)) then
                        print *, "ERROR: preprocessing attributes (crop, coarsen, shift) are not"
                        print *, "  supported for topo_type=1. Convert to type 2/3/4 first."
                        stop 1
                    end if

                    ! For NetCDF files, read the descriptor lines that follow
                    ! the settings lines.
                    if (abs(itopotype(i)) == 4) then
                        call read_netcdf_descriptor(iunit, i, data_file)

                        ! Authoritative coordinate-system gate: antimeridian
                        ! longitude wrapping is only meaningful on a lon-lat
                        ! sphere.  A non-zero lon_wrap_offset under a Cartesian
                        ! run (coordinate_system == 1) is a coordinate-system
                        ! mismatch -- refuse rather than silently add +/-360 to
                        ! projected coordinates.  (set_geo runs before this in
                        ! amr2, so coordinate_system is already set.)
                        if (coordinate_system == 1 .and. &
                                nc_lon_wrap_offset(i) /= 0.0d0) then
                            print *, "ERROR in read_topo_settings: NetCDF topo ", &
                                trim(topofname(i))
                            print *, "  requests longitude wrapping ", &
                                "(lon_wrap_offset =", nc_lon_wrap_offset(i), ")"
                            print *, "  but coordinate_system = 1 (Cartesian). ", &
                                "Longitude wrapping is only valid for lon-lat"
                            print *, "  (coordinate_system = 2).  Use a projected ", &
                                "topo file or set coordinate_system = 2."
                            stop
                        end if
                    end if

                    write(GEO_PARM_UNIT,*) '   '
                    write(GEO_PARM_UNIT,*) '   ',topofname(i)
                    write(GEO_PARM_UNIT,*) '  itopotype = ', itopotype(i)
                    call read_topo_header(topofname(i),itopotype(i),mxtopo(i), &
                        mytopo(i),xlowtopo(i),ylowtopo(i),xhitopo(i),yhitopo(i), &
                        dxtopo(i),dytopo(i), i)

                    ! For types 2/3: apply crop_extent/align/buffer/coarsen by
                    ! computing the kept index window, mirroring Python
                    ! Topography.crop().  The full file sizes and the window
                    ! start are saved so read_topo_file can extract the kept
                    ! lattice.  For type 4 the window is computed inside
                    ! read_topo_header and applied via strided NetCDF reads.
                    if (abs(itopotype(i)) == 2 .or. abs(itopotype(i)) == 3) then
                        mxtopo_full(i) = mxtopo(i)
                        mytopo_full(i) = mytopo(i)

                        if (any(topo_crop_extent(:,i) /= 0.0d0) .or. &
                                topo_coarsen(i) > 1) then

                            ! Base window: indices of file points inside the
                            ! crop extent (first >= lower edge, last <= upper
                            ! edge, with a tolerance so grid-aligned extents
                            ! stay exact), or the full file if only coarsening.
                            ! topo_crop_extent is in domain coordinates; subtract
                            ! topo_x_shift to get file coordinates (the header
                            ! values are in file coords at this point, before
                            ! topo_x_shift is applied below).
                            if (any(topo_crop_extent(:,i) /= 0.0d0)) then
                                x1_c = topo_crop_extent(1,i) - topo_x_shift(i)
                                x2_c = topo_crop_extent(2,i) - topo_x_shift(i)
                                y1_c = topo_crop_extent(3,i) - topo_y_shift(i)
                                y2_c = topo_crop_extent(4,i) - topo_y_shift(i)
                                i_start = max(0, ceiling((x1_c - xlowtopo(i)) &
                                                / dxtopo(i) - CROP_TOL))
                                i_end   = min(mxtopo(i)-1, &
                                              floor((x2_c - xlowtopo(i)) &
                                                / dxtopo(i) + CROP_TOL))
                                j_start = max(0, ceiling((y1_c - ylowtopo(i)) &
                                                / dytopo(i) - CROP_TOL))
                                j_end   = min(mytopo(i)-1, &
                                              floor((y2_c - ylowtopo(i)) &
                                                / dytopo(i) + CROP_TOL))
                                if (i_start > i_end .or. j_start > j_end) then
                                    print *, "ERROR: topo_crop_extent does not overlap topo file:"
                                    print *, "  file = ", trim(topofname(i))
                                    print *, "  crop = ", topo_crop_extent(:,i)
                                    stop 1
                                end if
                            else
                                i_start = 0
                                i_end   = mxtopo(i) - 1
                                j_start = 0
                                j_end   = mytopo(i) - 1
                            end if

                            ! Align targets are in domain coordinates; convert
                            ! to file coordinates for x.  All-zero align is the
                            ! "no alignment" sentinel (matches the topo.data
                            ! format written by TopographyData.write()).
                            call apply_align_buffer_coarsen(i_start, i_end, &
                                mxtopo(i), xlowtopo(i), dxtopo(i), &
                                topo_align(1,i) - topo_x_shift(i), &
                                topo_has_align(i), &
                                max(1, topo_coarsen(i)), topo_buffer(i), &
                                topofname(i), 'x')
                            call apply_align_buffer_coarsen(j_start, j_end, &
                                mytopo(i), ylowtopo(i), dytopo(i), &
                                topo_align(2,i) - topo_y_shift(i), &
                                topo_has_align(i), &
                                max(1, topo_coarsen(i)), topo_buffer(i), &
                                topofname(i), 'y')

                            ! Update stored extents/sizes to the kept lattice
                            ! (still file coords; topo_x_shift is applied below).
                            xlowtopo(i) = xlowtopo(i) + real(i_start,8)*dxtopo(i)
                            xhitopo(i)  = xlowtopo(i) + real(i_end-i_start,8)*dxtopo(i)
                            ylowtopo(i) = ylowtopo(i) + real(j_start,8)*dytopo(i)
                            yhitopo(i)  = ylowtopo(i) + real(j_end-j_start,8)*dytopo(i)
                            mxtopo(i) = (i_end - i_start)/max(1, topo_coarsen(i)) + 1
                            mytopo(i) = (j_end - j_start)/max(1, topo_coarsen(i)) + 1
                            dxtopo(i) = dxtopo(i)*max(1, topo_coarsen(i))
                            dytopo(i) = dytopo(i)*max(1, topo_coarsen(i))
                            topo_i_start(i) = i_start
                            topo_j_start(i) = j_start
                        end if
                    end if

                    ! Apply topo_x_shift to the stored domain extents so that all
                    ! coordinate comparisons (topoarea, rectintegral,
                    ! set_topo_for_dtopo) use the shifted bounds.  For types 2/3
                    ! this is the only place x_shift is applied; for type 4 we
                    ! also shift xlocs inside read_topo_file so the xstart
                    ! lookup against xlowtopo (= xll) still finds the right index.
                    if (topo_x_shift(i) /= 0.0d0) then
                        xlowtopo(i) = xlowtopo(i) + topo_x_shift(i)
                        xhitopo(i)  = xhitopo(i)  + topo_x_shift(i)
                    end if
                    if (topo_y_shift(i) /= 0.0d0) then
                        ylowtopo(i) = ylowtopo(i) + topo_y_shift(i)
                        yhitopo(i)  = yhitopo(i)  + topo_y_shift(i)
                    end if

                    topoID(i) = i
                    mtopo(i) = int(mxtopo(i), 8) * int(mytopo(i), 8)
                    areatopo(i) = dxtopo(i)*dytopo(i)
                enddo

                ! adding extra topo arrays corresponding spatially to dtopo
                ! arrays will be part of time dependent topowork as with all others.
                ! the state of these arrays at t=0 will be stored in topo0work
                topo0save(:)= 0
                do j=1,num_dtopo
                   i = mtopofiles + j
                   itopotype(i) = dtopotype(j)
                   mxtopo(i) = mxdtopo(j)
                   mytopo(i) = mydtopo(j)
                   xlowtopo(i) = xlowdtopo(j)
                   ylowtopo(i) = ylowdtopo(j)
                   xhitopo(i) = xhidtopo(j)
                   yhitopo(i) = yhidtopo(j)
                   dxtopo(i) = dxdtopo(j)
                   dytopo(i) = dydtopo(j)
                   mtopo(i) = int(mxtopo(i), 8) * int(mytopo(i), 8)
                   topoID(i) = i
                   topotime(i) = -huge(1.0)
                   topo0save(i) = 1
                   areatopo(i) = dxtopo(i)*dytopo(i)
                enddo

                ! Indexing into work array
                i0topo(1)=1
                if (mtopofiles+num_dtopo > 1) then
                    do i=2,mtopofiles+num_dtopo
                        i0topo(i)=i0topo(i-1) + mtopo(i-1)
                    enddo
                endif

                ! Read topography and allocate space for each file
                mtoposize = sum(mtopo)
                allocate(topowork(mtoposize))

                do i=1,mtopofiles
                    topoID(i) = i
                    topotime(i) = -huge(1.0)
                    call read_topo_file(mxtopo(i),mytopo(i),itopotype(i),topofname(i), &
                        xlowtopo(i),ylowtopo(i),topowork(i0topo(i):i0topo(i)+mtopo(i)-1), i)
                    ! set topo0save(i) = 1 if this topo file intersects any
                    ! dtopo file.  This approach to setting topo0save is changed from
                    ! v5.4.1, where it only checked if some dtopo point lies within the
                    ! topo grid, which might not happen for small scale topo
                    !
                    ! The topo_for_dtopo entries occupy slots mtopofiles+1 ...
                    ! mtopofiles+num_dtopo (filled above); mtopofiles itself is the
                    ! real file count here, having been decremented after the
                    ! allocates and not yet re-incremented.  Iterating
                    ! "mtopofiles-num_dtopo+1, mtopofiles" instead compared the topo
                    ! files against each other, which is only harmless when there is
                    ! a single topo file (it then compares file 1 with itself).
                    !
                    ! Accumulate rather than assign: with num_dtopo > 1 an
                    ! if/else that also cleared topo0save let each dtopo file
                    ! overwrite the previous one's verdict, so only the last
                    ! counted.  topo0save was zeroed above, so only ever set it.
                    do j=mtopofiles + 1, mtopofiles + num_dtopo
                        if (.not. ((xhitopo(i)<xlowtopo(j)) .or. &
                                   (xlowtopo(i)>xhitopo(j)) .or. &
                                   (yhitopo(i)<ylowtopo(j)) .or. &
                                   (ylowtopo(i)>yhitopo(j)))) then
                              topo0save(i) = 1
                          endif

                    enddo
                enddo

                ! Topography priority order.
                ! mtopoorder(rank) = i means the i'th topo file has the given rank.
                ! rank=1 is the finest (highest priority); rank=mtopofiles is coarsest.
                ! rectintegral/topoarea use mtopoorder coarse-to-fine and finer files
                ! always overwrite coarser contributions in overlapping regions.
                !
                ! Convention: last file listed in topo.data = rank 1 = highest priority.
                ! Python's _compute_priority_order writes files coarsest-first (finest
                ! last), matching the traditional GeoClaw listing order, so the reversed
                ! assignment mtopoorder(i)=mtopofiles+1-i gives the last (finest) file
                ! rank 1 without any Fortran-side re-sort.  dtopo_for_topo files are
                ! inserted below by cell area, independent of this base ordering.

                area_tol = 1.d-3  ! relative tol used in dtopo insertion below

                do i=1,mtopofiles
                    mtopoorder(i) = mtopofiles + 1 - i
                end do

                ! now insert topo_for_dtopo arrays into ordering:

                do i=1,num_dtopo
                    idtopo = mtopofiles + i  ! file number of topo_for_dtopo
                    ! initialize topo_for_dtopo at lowest priority:
                    irank = mtopofiles + i
                    mtopoorder(irank) = irank

                    ! now bump up in priority as long as its cell area dx*dy
                    ! remains smaller than the maximum cell area of all
                    ! higher priority (lower rank) topos:

                    do jrank=mtopofiles+i-1, 1, -1
                        ! compute max area dx*dy over the top jrank topofiles
                        area_maxj = areatopo(mtopoorder(1))
                        do krank=2,jrank
                            area_maxj = max(area_maxj, &
                                            areatopo(mtopoorder(krank)))
                        enddo

                        if (areatopo(idtopo) < (1.d0-area_tol)*area_maxj) then
                            ! better resolution than first jrank, bump it up
                            ! (with fudge factor so it must be clearly better)
                            irank = irank - 1
                            mtopoorder(irank+1) = mtopoorder(irank) ! shift
                            mtopoorder(irank) = mtopofiles + i      ! insert
                        endif
                    enddo
                enddo

                ! update mtopofiles to include topo_for_dtopo as well:
                mtopofiles = mtopofiles + num_dtopo

                write(GEO_PARM_UNIT,*) ' '
                write(GEO_PARM_UNIT,*) 'Ranking of topography files', &
                    '  (including topo_for_dtopo) finest to coarsest: '
                write(GEO_PARM_UNIT,*) '   (filenumber is order they appear in'&
                                    // ' setrun.py, topofiles first)'
                write(GEO_PARM_UNIT,*) ' '

  301           format('rank = ',i3,'  filenumber = ',i3,'  dx*dy = ',e16.6)
                do rank=1,mtopofiles
                    write(GEO_PARM_UNIT,301) rank, mtopoorder(rank), &
                            areatopo(mtopoorder(rank))
                enddo
                write(GEO_PARM_UNIT,*) ' '

                !set values in topo array for dtopo generated topo
                !this call will also determine which topo arrays to save in topo0work
                do i = mtopofiles - num_dtopo + 1, mtopofiles
                   call set_topo_for_dtopo(mxtopo(i),mytopo(i),dxtopo(i),dytopo(i), &
                        xlowtopo(i),yhitopo(i), topowork(i0topo(i):i0topo(i)+mtopo(i)-1))
                enddo

                !create topo0work array for finest arrays covering dtopo
                !arrays to be saved are indicated in topo0save
                topo_finalized = .true.
                aux_finalized = 2   !# indicates aux arrays properly set with dtopo
                if (num_dtopo>0) then
                   topo_finalized = .false.
                   if (.not. restart) then ! rest is read in
                      aux_finalized = 0  !# will be incremented each time level 1 goes
                   endif

                   i0topo0(1) = 1
                   mtopo0size = dot_product(mtopo,topo0save)
                   allocate(topo0work(mtopo0size))
                   do i = 2,mtopofiles
                      i0topo0(i)= i0topo0(i-1) + mtopo(i-1)*topo0save(i-1)
                   enddo

                   do i = 1,mtopofiles
                      if (topo0save(i)>0) then
                         topo0work(i0topo0(i):i0topo0(i)+mtopo(i)-1) = &
                            topowork(i0topo(i):i0topo(i)+mtopo(i)-1)
                      endif
                   enddo
                endif

                ! Check that topo arrays cover full domain:
                call topoarea(xlower,xupper,ylower,yupper,1,area)
                area_domain = (yupper-ylower)*(xupper-xlower)
                if (abs(area - area_domain) > 1e-2*area_domain) then
                    write(6,*) '**** topo arrays do not cover domain'
                    write(6,*) '**** area of overlap = ', area
                    write(6,*) '**** area of domain  = ', area_domain
                    ! Nonzero status so scripts and CI see the failure; a
                    ! bare stop exits 0.
                    stop 1
                else if (abs(area - area_domain) > 1e-12*area_domain) then
                    write(6,*) '**** WARNING'
                    write(6,*) '**** topo arrays do not quite cover domain'
                    write(6,*) '**** area of overlap = ', area
                    write(6,*) '**** area of domain  = ', area_domain
                    write(6,*) '**** error is less than 1% so proceeding...'
                endif

            !---------------tests for analytic bathymetry-------------------
            ! Simple jump discontinuity in bathymetry
            else if (test_topography == 1) then
                topo_finalized = .true.
                call read_keyed_line(iunit, data_file, 'topo_location', val)
                read(val,*) topo_location
                call read_keyed_line(iunit, data_file, 'topo_left', val)
                read(val,*) topo_left
                call read_keyed_line(iunit, data_file, 'topo_right', val)
                read(val,*) topo_right

            ! Idealized ocean shelf
            else if (test_topography == 2 .or. test_topography == 3) then
                topo_finalized = .true.
                call read_keyed_line(iunit, data_file, 'x0', val)
                read(val,*) topo_x0
                call read_keyed_line(iunit, data_file, 'x1', val)
                read(val,*) topo_x1
                call read_keyed_line(iunit, data_file, 'x2', val)
                read(val,*) topo_x2
                call read_keyed_line(iunit, data_file, 'basin_depth', val)
                read(val,*) topo_basin_depth
                call read_keyed_line(iunit, data_file, 'shelf_depth', val)
                read(val,*) topo_shelf_depth
                call read_keyed_line(iunit, data_file, 'beach_slope', val)
                read(val,*) topo_beach_slope
                topo_shelf_slope = (topo_basin_depth - topo_shelf_depth) &
                                            / (topo_x0 - topo_x1)
            else
                print *,"Error:  Unknown test topography type ",test_topography
                stop
            endif

            module_setup = .true.
        end if

    end subroutine read_topo_settings

    ! ========================================================================
    !  apply_align_buffer_coarsen
    !
    !  Adjust a kept index window [i_lo, i_hi] (0-based file indices along one
    !  axis) for the align, buffer, and coarsen preprocessing attributes,
    !  mirroring Python Topography.crop() exactly (topotools.py):
    !
    !    1. align (only when coarsening): among the first c candidate start
    !       offsets, pick the one minimizing the fractional misalignment of
    !       (x - align_val) / (dxf*c); then trim i_hi onto the kept lattice.
    !    2. buffer: expand the window by nbuf*c points each side, clamped to
    !       the available range (clamping re-anchors the lattice, as Python's
    !       slicing does).
    !    3. coarsen: snap i_hi to the last kept lattice point
    !       (i_hi - i_lo becomes a multiple of c).
    !
    !  The kept points are then i_lo + k*c for k = 0..(i_hi-i_lo)/c.
    !
    !  If the align shift moves i_lo past i_hi, no point of the aligned coarse
    !  lattice lies inside the window and the run stops, naming fname and axis
    !  (Python's crop_indices raises EmptyAlignedCropWindow in the same case).
    !  Continuing would keep a point outside the crop, possibly outside the
    !  file.
    !
    !  x0 is the coordinate of file index 0 and dxf the signed spacing in
    !  file index order (negative for descending axes, e.g. N-to-S latitude).
    ! ========================================================================
    subroutine apply_align_buffer_coarsen(i_lo, i_hi, n_avail, x0, dxf, &
                                          align_val, has_align, c, nbuf, &
                                          fname, axis)

        implicit none

        integer, intent(inout) :: i_lo, i_hi
        integer, intent(in) :: n_avail, c, nbuf
        real(kind=8), intent(in) :: x0, dxf, align_val
        logical, intent(in) :: has_align
        character(len=*), intent(in) :: fname, axis

        integer :: k, ioff
        real(kind=8) :: dx_new, r, frac, best

        if (c > 1 .and. has_align) then
            dx_new = dxf * c
            best = huge(1.0d0)
            ioff = 0
            do k = 0, c - 1
                r = (x0 + real(i_lo + k, 8)*dxf - align_val) / dx_new
                frac = abs(r - nint(r))
                if (frac < best) then
                    best = frac
                    ioff = k
                end if
            end do
            if (i_lo + ioff > i_hi) then
                print *, "ERROR: crop contains no point of the coarsened grid:"
                print *, "  file    = ", trim(fname)
                print *, "  axis    = ", axis
                print *, "  coarsen = ", c, "  align = ", align_val
                print *, "  Widen the crop to at least coarsen grid points,"
                print *, "  or change align."
                stop 1
            end if
            i_lo = i_lo + ioff
            i_hi = i_hi - mod(i_hi - i_lo, c)
        end if

        i_lo = max(0, i_lo - nbuf*c)
        i_hi = min(n_avail - 1, i_hi + nbuf*c)

        ! Snap the upper index onto the kept lattice.
        i_hi = i_lo + ((i_hi - i_lo)/c)*c

    end subroutine apply_align_buffer_coarsen

    ! ========================================================================
    !  set_topo_for_dtopo()
    !
    !  Set topography values in new topo arrays that correspond to dtopo spatialy
    !  array values come from the finest topography already in topowork
    ! ========================================================================

    subroutine set_topo_for_dtopo(mx,my,dx,dy,xlow,yhi,newtopo)

        !arguments
        integer, intent(in) :: mx,my
        real(kind=8), intent(in) :: dx,dy,xlow,yhi
        real(kind=8), intent(inout) :: newtopo(1:int(mx, 8) * int(my, 8))

        !locals
        integer :: id,irank,itopo1,itopo2,jtopo1,jtopo2
        integer(kind=8) :: i,j,ij,ijll,ijlr,ijul,ijur
        real(kind=8) :: x,y,xl,xr,yu,yl,zll,zlr,zul,zur,z,dxdy

        do j=1,int(my, 8)
               y = yhi - (j-1)*dy
            do i=1,int(mx, 8)
               x = xlow + (i-1)*dx
               ij = (j-1)*int(mx, 8) + i
               !find intersection starting from finest topo
               !all points must lie in some topo file therefore the
               !finest topo file for all dtopo points will be saved in topo0
               do irank = 1,mtopofiles
                  id = mtopoorder(irank)
                  if (id.gt.mtopofiles-num_dtopo) then
                     !this is another dtopo ==> topo file: skip
                     cycle
                  elseif ( (x>xhitopo(id)).or.(x<xlowtopo(id)).or. &
                          (y>yhitopo(id)).or.(y<ylowtopo(id))) then
                     !no intersection
                     cycle
                  else !lies in this topofile

                     ! Old way of setting topo0save up to v5.4.1.
                     ! This assumed topo file did not
                     ! intersect dtopo file if this point was never reached.
                     ! Not true if topofile has such small extent that it lies between
                     ! dtopo points.  Now instead we set topo0save earlier.
                     !topo0save(id) = 1

                     !find indices for bilinear cell in topo
                     !arrays are in form of DEM...high y values first
                     !note for xy points lying on nodes all indices will be equal
                     itopo1 = int(floor((x-xlowtopo(id))/dxtopo(id)))+1
                     itopo2 = int(ceiling((x-xlowtopo(id))/dxtopo(id)))+1
                     jtopo1 = int(floor((yhitopo(id)-y)/dytopo(id))) + 1
                     jtopo2 = int(ceiling((yhitopo(id)-y)/dytopo(id))) + 1
                     !indices for work array
                     ijll = i0topo(id) + (jtopo2-1)*mxtopo(id) + itopo1 -1
                     ijlr = i0topo(id) + (jtopo2-1)*mxtopo(id) + itopo2 -1
                     ijul = i0topo(id) + (jtopo1-1)*mxtopo(id) + itopo1 -1
                     ijur = i0topo(id) + (jtopo1-1)*mxtopo(id) + itopo2 -1
                     !find x,y,z values for bilinear
                     !z may be from only 1 or 2 nodes for aligned grids
                     !bilinear should still evaluate correctly
                     zll = topowork(ijll)
                     zlr = topowork(ijlr)
                     zul = topowork(ijul)
                     zur = topowork(ijur)
                     xl = xlowtopo(id) + real(itopo1-1,kind=8)*dxtopo(id)
                     xr = xl + dxtopo(id)
                     yu = yhitopo(id) - real(jtopo1-1,kind=8)*dytopo(id)
                     yl = yu - dytopo(id)
                     dxdy = dxtopo(id)*dytopo(id)
                     z = zll*(xr-x)*(yu-y) + zlr*(x-xl)*(yu-y) + zul*(xr-x)*(y-yl) + zur*(x-xl)*(y-yl)
                     newtopo(ij) = z/dxdy
                     !this was the finest topo file, move to next point
                     exit
                  endif
               enddo
            enddo
        enddo

    end subroutine set_topo_for_dtopo


    ! ========================================================================
    !  read_topo_file(mx,my,topo_type,fname,xll,yll,topo)
    !
    !  Read topo file.
    ! ========================================================================

    subroutine read_topo_file(mx,my,topo_type,fname,xll,yll,topo,topo_idx)

#ifdef NETCDF
        use netcdf
#endif

        use geoclaw_module
        use utility_module, only: parse_values, to_lower

        implicit none

        ! Arguments
        integer, intent(in) :: mx,my,topo_type
        character(len=512), intent(in) :: fname
        real(kind=8), intent(inout) :: topo(1:int(mx, 8)*int(my, 8))
        real(kind=8), intent(in) :: xll,yll
        integer, intent(in), optional :: topo_idx

        ! Locals
        integer, parameter :: iunit = 19, miss_unit = 17
        logical, parameter :: maketype2 = .false.
        integer :: missing,status,n
        real(kind=8) :: no_data_value,x,y,topo_temp
        real(kind=8) :: values(16)
        character(len=80) :: str
        integer(kind=8) :: i, j, mtot
        ! For types 2/3 crop/coarsen extraction
        real(kind=8), allocatable :: topo_full(:)
        logical :: crop_active
        integer :: mx_full, my_full, cf
        integer(kind=8) :: mtot_full, icrop, jcrop, i_in_full, j_in_full

        ! NetCDF Support
        character(len=64) :: direction, x_dim_name, x_var_name, y_dim_name, &
            y_var_name, z_var_name, var_name
        real(kind=8), allocatable :: nc_buffer(:, :), xlocs(:), ylocs(:)
        integer(kind=4) :: x_var_id, y_var_id, z_var_id, x_dim_id, y_dim_id
        integer(kind=4) :: xstart(1), ystart(1), mx_tot, my_tot
        integer(kind=4) :: ios, nc_file, dim_ids(2), num_dims, &
            var_type, num_vars, num_dims_tot, z_dim_ids(2)
        logical :: lat_south_to_north

        mtot = int(mx, 8) * int(my, 8)

        print *, ' '
        print *, 'Reading topography file  ', trim(fname)
        print *

        select case(abs(topo_type))
            ! ASCII file with x,y,z values on each line.
            ! (progressing from upper left corner across rows, then down)
            ! Assumes a uniform rectangular grid of data values.
            case(1)
                open(unit=iunit, file=fname, status='unknown',form='formatted')
                i = 0
                status = 0
                do i=1,mtot
                    read(iunit,fmt=*,iostat=status) x,y,topo_temp
                    if ((i > mtot) .and. (status == 0)) then
                        print *,'*** Error: i > mx*my = ',mtot
                        print *,'*** i, mx, my: ',i,mx,my
                        print *,'*** status = ',status
                        stop
                    endif

                    if (status /= 0) then
                        print *,"Error reading topography file, reached EOF."
                        print *,"  File = ",fname
                        stop
                    else
                        topo(i) = topo_temp
                    endif
                enddo
                
                close(unit=iunit)

            ! ================================================================
            ! ASCII file with header followed by z data
            ! (progressing from upper left corner across rows, then down)
            ! one value per line if topo_type=2 or
            ! mx values per line if topo_type=3
            ! ================================================================
            case(2:3)
                open(unit=iunit, file=fname, status='unknown',form='formatted')
                ! Skip 5-line header; read no_data_value from line 6.
                do i=1,5
                    read(iunit,*)
                enddo
                read(iunit,'(a)') str
                call parse_values(str, n, values)
                no_data_value = values(1)

                missing = 0

                if (present(topo_idx)) then
                    crop_active = any(topo_crop_extent(:,topo_idx) /= 0.0d0) &
                                  .or. topo_coarsen(topo_idx) > 1
                else
                    crop_active = .false.
                end if

                if (crop_active) then
                    ! ----------------------------------------------------------
                    ! Crop and/or coarsen active: read the full file into a
                    ! temporary array, then extract the kept lattice computed
                    ! by read_topo_settings (topo_i_start/topo_j_start, stride
                    ! topo_coarsen) into the output topo.
                    ! ----------------------------------------------------------
                    mx_full  = mxtopo_full(topo_idx)
                    my_full  = mytopo_full(topo_idx)
                    mtot_full = int(mx_full,8) * int(my_full,8)
                    allocate(topo_full(mtot_full))

                    select case(abs(topo_type))
                        case(2)
                            do i = 1, mtot_full
                                read(iunit,*) topo_full(i)
                                if (topo_full(i) == no_data_value) then
                                    missing = missing + 1
                                    topo_full(i) = topo_missing
                                end if
                            end do
                        case(3)
                            do j = 1, int(my_full,8)
                                read(iunit,*) (topo_full((j-1)*int(mx_full,8)+i), &
                                               i=1,mx_full)
                                do i = 1, int(mx_full,8)
                                    if (topo_full((j-1)*int(mx_full,8)+i) &
                                            == no_data_value) then
                                        missing = missing + 1
                                        topo_full((j-1)*int(mx_full,8)+i) = topo_missing
                                    end if
                                end do
                            end do
                    end select

                    ! Extract the kept mx-by-my lattice from topo_full.  The
                    ! output topo rows run N-to-S while topo_j_start counts from
                    ! the south, so output row jcrop corresponds to the kept
                    ! south-based row topo_j_start + (my - jcrop)*c, which is
                    ! file row my_full - that (file rows are 1-based from the
                    ! north).
                    cf = max(1, topo_coarsen(topo_idx))
                    do jcrop = 1, int(my, 8)
                        j_in_full = int(my_full,8) - (int(topo_j_start(topo_idx),8) &
                                    + (int(my,8) - jcrop)*int(cf,8))
                        do icrop = 1, int(mx, 8)
                            i_in_full = int(topo_i_start(topo_idx),8) &
                                        + (icrop - 1)*int(cf,8) + 1
                            topo((jcrop-1)*int(mx,8) + icrop) = &
                                topo_full((j_in_full-1)*int(mx_full,8) + i_in_full)
                        end do
                    end do

                    deallocate(topo_full)

                else
                    ! ----------------------------------------------------------
                    ! No crop: read directly into the output topo array.
                    ! ----------------------------------------------------------
                    select case(abs(topo_type))
                        case(2)
                            do i=1,mtot
                                read(iunit,*) topo(i)
                                if (topo(i) == no_data_value) then
                                    missing = missing + 1
                                    topo(i) = topo_missing
                                    ! uncomment next line to print row i
                                    ! write(6,600) i
 600                                format('*** missing data, i = ',i6)
                                endif
                            enddo
                        case(3)
                            do j=1,int(my, 8)
                                read(iunit,*) (topo((j-1)*int(mx, 8) + i),i=1,mx)
                                do i=1,int(mx, 8)
                                    if (topo((j-1)*int(mx, 8) + i) == no_data_value) then
                                        missing = missing + 1
                                        topo((j-1)*int(mx, 8) + i) = topo_missing
                                        ! uncomment next line to print row j
                                        ! and element i that are missing.
                                        ! write(6,601) i,j
 601                                    format('*** missing data, i = ',i6, &
                                               '  j = ',i6)
                                    endif
                                enddo
                            enddo
                    end select
                end if

                ! Write a warning if we found any missing values
                if (missing > 0)  then
                    write(6,602) missing
 602                format('WARNING... ',i6, &
                           ' missing data values in this topofile')
                    write(6,603) topo_missing
 603                format('   These values have been set to topo_missing = ',&
                           f13.3, ' in read_topo_file')
                    if (topo_missing == 99999.d0) then
                        print *, 'ERROR... do not use this default value'
                        print *, 'Fix your topofile or set'
                        print *, '  rundata.topo_data.topo_missing in setrun.py'
                        stop
                        endif
                    print *, ' '
                endif

                close(unit=iunit)
            
            ! NetCDF
            case(4)
#ifdef NETCDF
                ! Open file
                call check_netcdf_error(nf90_open(fname, nf90_nowrite, nc_file))

                call check_netcdf_error(nf90_inquire(nc_file, num_dims_tot, num_vars))

                ! ----------------------------------------------------------------
                ! Dimension discovery: descriptor or fallback heuristic.
                ! ----------------------------------------------------------------
                if (present(topo_idx) .and. &
                        len_trim(nc_x_name(topo_idx)) > 0) then
                    call check_netcdf_error(nf90_inq_dimid(nc_file, &
                        trim(nc_x_name(topo_idx)), x_dim_id))
                    call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                        x_dim_id, x_dim_name, mx_tot))
                    call check_netcdf_error(nf90_inq_dimid(nc_file, &
                        trim(nc_y_name(topo_idx)), y_dim_id))
                    call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                        y_dim_id, y_dim_name, my_tot))
                else
                    call get_dim_info(nc_file, num_dims_tot, x_dim_id, &
                        x_dim_name, mx_tot, y_dim_id, y_dim_name, my_tot)
                end if

                ! Dimension IDs and variable IDs are separate ID spaces in NetCDF.
                ! Look up the coordinate variable IDs by name so nf90_get_var
                ! receives the correct IDs regardless of creation order in the file.
                call check_netcdf_error(nf90_inq_varid(nc_file, trim(x_dim_name), x_var_id))
                call check_netcdf_error(nf90_inq_varid(nc_file, trim(y_dim_name), y_var_id))

                allocate(xlocs(mx_tot), ylocs(my_tot))
                call check_netcdf_error(nf90_get_var(nc_file, x_var_id, xlocs, &
                    start=(/ 1 /), count=(/ mx_tot /)))
                call check_netcdf_error(nf90_get_var(nc_file, y_var_id, ylocs, &
                    start=(/ 1 /), count=(/ my_tot /)))

                ! Apply lon_wrap_offset then topo_x_shift to convert file coordinates
                ! to domain coordinates, so xstart matches the domain-coord xll
                ! that was computed by read_topo_header (which also has both
                ! offsets applied via read_topo_settings).
                if (present(topo_idx)) then
                    if (nc_lon_wrap_offset(topo_idx) /= 0.0d0) then
                        xlocs = xlocs + nc_lon_wrap_offset(topo_idx)
                    end if
                    if (topo_x_shift(topo_idx) /= 0.0d0) then
                        xlocs = xlocs + topo_x_shift(topo_idx)
                    end if
                    if (topo_y_shift(topo_idx) /= 0.0d0) then
                        ylocs = ylocs + topo_y_shift(topo_idx)
                    end if
                end if

                ! Coarsening factor: the kept points are read with a strided
                ! nf90_get_var, so mx/my count kept points and the spacing
                ! between them is cf times the file spacing.
                if (present(topo_idx)) then
                    cf = max(1, topo_coarsen(topo_idx))
                else
                    cf = 1
                end if

                xstart = minloc(xlocs, mask=(xlocs == xll))
                lat_south_to_north = (ylocs(1) < ylocs(my_tot))
                if (lat_south_to_north) then
                    ! S-to-N: southern boundary (yll) is at a low index.
                    ystart = minloc(ylocs, mask=(ylocs == yll))
                else
                    ! N-to-S: the read must start at the northern boundary (yhi),
                    ! which sits at a low index in the descending array.
                    ! Reconstruct yhi from yll, my, and the kept-point spacing.
                    y = yll + (my - 1) * cf * abs(ylocs(2) - ylocs(1))
                    ystart = minloc(ylocs, &
                        mask=(abs(ylocs - y) < 0.5d0 * abs(ylocs(2) - ylocs(1))))
                end if
                deallocate(xlocs, ylocs)

                ! ----------------------------------------------------------------
                ! Find the topo data variable: descriptor or first 2-D variable.
                ! ----------------------------------------------------------------
                if (present(topo_idx) .and. &
                        len_trim(nc_var_name(topo_idx)) > 0) then
                    call check_netcdf_error(nf90_inq_varid(nc_file, &
                        trim(nc_var_name(topo_idx)), z_var_id))
                    call check_netcdf_error(nf90_inquire_variable(nc_file, &
                        z_var_id, var_name, var_type, num_dims, z_dim_ids))
                else
                    z_var_id = -1
                    do n = 1, num_vars
                        call check_netcdf_error(nf90_inquire_variable(nc_file, &
                            n, var_name, var_type, num_dims, dim_ids))
                        if (var_name /= x_dim_name .and. &
                            var_name /= y_dim_name .and. num_dims == 2) then
                            z_var_id = n
                            z_dim_ids = dim_ids
                            exit
                        end if
                    end do
                    if (z_var_id == -1) then
                        print *, "ERROR: Unable to find topo variable in ", trim(fname)
                        stop
                    end if
                end if

                ! ----------------------------------------------------------------
                ! Load data into topo array (only if region overlaps domain).
                ! ----------------------------------------------------------------
                if ((mx > 0) .and. (my > 0)) then
                    if (z_dim_ids(1) == x_dim_id) then
                        allocate(nc_buffer(mx, my))
                    else if (z_dim_ids(1) == y_dim_id) then
                        allocate(nc_buffer(my, mx))
                    else
                        print *, "ERROR: NetCDF z variable dimensions do not align with x/y"
                        stop
                    end if

                    if (z_dim_ids(1) == x_dim_id) then
                        ! Variable stored (lon, lat): start/count already lon-first.
                        call check_netcdf_error(nf90_get_var(nc_file, z_var_id, &
                            nc_buffer, start=(/ xstart(1), ystart(1) /), &
                            count=(/ mx, my /), stride=(/ cf, cf /)))
                    else
                        ! Variable stored (lat, lon): swap start and count to match
                        ! the actual dimension order of the variable.
                        call check_netcdf_error(nf90_get_var(nc_file, z_var_id, &
                            nc_buffer, start=(/ ystart(1), xstart(1) /), &
                            count=(/ my, mx /), stride=(/ cf, cf /)))
                    end if

                    ! Transpose into GeoClaw topo array (N-to-S row order).
                    ! For S-to-N files ystart points to the southern end of the
                    ! domain, so nc_buffer row 1 = south, row my = north; reverse
                    ! with (my - j) to store north first.
                    ! For N-to-S files ystart points to the northern end, so
                    ! nc_buffer row 1 = north already; copy in order with (j + 1).
                    if (z_dim_ids(1) == x_dim_id) then
                        if (lat_south_to_north) then
                            do j = 0, int(my, 8) - 1
                                topo(j*int(mx,8)+1:(j+1)*int(mx,8)) = nc_buffer(:, my - j)
                            end do
                        else
                            do j = 0, int(my, 8) - 1
                                topo(j*int(mx,8)+1:(j+1)*int(mx,8)) = nc_buffer(:, j + 1)
                            end do
                        end if
                    else
                        if (lat_south_to_north) then
                            do j = 0, int(my, 8) - 1
                                topo(j*int(mx,8)+1:(j+1)*int(mx,8)) = nc_buffer(my - j, :)
                            end do
                        else
                            do j = 0, int(my, 8) - 1
                                topo(j*int(mx,8)+1:(j+1)*int(mx,8)) = nc_buffer(j + 1, :)
                            end do
                        end if
                    end if
                    deallocate(nc_buffer)

                    ! ----------------------------------------------------------------
                    ! Fill-value check (descriptor only).
                    ! Python has already verified no fill values in the crop region,
                    ! but we keep this as a safety net for edge-case mismatches.
                    ! ----------------------------------------------------------------
                    if (present(topo_idx) .and. nc_has_fill(topo_idx)) then
                        do i = 1, mtot
                            if (abs(topo(i) - nc_fill_value(topo_idx)) < &
                                    1.0d-6 * max(abs(nc_fill_value(topo_idx)), 1.0d0)) then
                                if (trim(nc_fill_action(topo_idx)) == 'abort') then
                                    print *, "ERROR: Fill value found in topo file ", &
                                        trim(fname), " at index ", i
                                    print *, "  fill_value = ", nc_fill_value(topo_idx)
                                    print *, "  Set fill_action = warn to replace with topo_missing."
                                    stop
                                else
                                    topo(i) = topo_missing
                                end if
                            end if
                        end do
                    end if

                    ! Unit conversion: multiply elevation to meters if the
                    ! descriptor recorded a non-unit scale_factor (Python
                    ! computed it from the file's 'units').  topo_missing
                    ! markers are left untouched; scale 1.0 is a no-op so
                    ! contract-unit (meters) files are bit-identical.
                    if (present(topo_idx)) then
                        if (nc_scale_factor(topo_idx) /= 1.0d0) then
                            where (topo(1:mtot) /= topo_missing) &
                                topo(1:mtot) = topo(1:mtot) &
                                               * nc_scale_factor(topo_idx)
                        end if
                    end if

                    ! Honour 'positive = down' attribute (flip sign for depth-positive files).
                    ! Only flip when topo_type > 0 to avoid double-flip for negative types.
                    ios = nf90_get_att(nc_file, z_var_id, 'positive', direction)
                    if (ios == NF90_NOERR) then
                        if (to_lower(direction) == "down" .and. topo_type > 0) then
                            topo(1:mtot) = -topo(1:mtot)
                        end if
                    end if
                end if

                call check_netcdf_error(nf90_close(nc_file))
#else
                print *, "ERROR:  NetCDF library was not included in this build"
                print *, "  of GeoClaw."
                stop
#endif
        end select

        ! Handle negative topo types
        if (topo_type < 0) then
            forall(i=1:mtot)
                topo(i) = -topo(i)
            end forall
        endif

        ! ====================================================================
        ! Per-file preprocessing applied in-memory after reading (types 2,3,4,5).
        ! Both Python (Topography.read()) and Fortran apply these independently
        ! so the original file on disk is never modified.
        ! ====================================================================
        if (present(topo_idx) .and. abs(topo_type) /= 1) then

            ! 1. negate_z: explicit Z sign flip, independent of topo_type sign.
            if (topo_negate_z(topo_idx)) then
                topo(1:mtot) = -topo(1:mtot)
            end if

            ! 2. z_shift: bulk datum adjustment.  Skip fill/missing cells.
            if (topo_z_shift(topo_idx) /= 0.0d0) then
                do i = 1, mtot
                    if (abs(topo(i) - topo_missing) > &
                            1.0d-6 * max(abs(topo_missing), 1.0d0)) then
                        topo(i) = topo(i) + topo_z_shift(topo_idx)
                    end if
                end do
            end if

            ! 3. x_shift: applied to xlowtopo/xhitopo in read_topo_settings
            !    (after read_topo_header) and to xlocs in the type-4 case above.
            !    No action needed here on the z array.

            ! 4. crop_extent/align/buffer/coarsen: index window computed in
            !    read_topo_settings (types 2/3, extracted from the full read
            !    above) and in read_topo_header (type 4, applied via strided
            !    NetCDF reads).  No action needed here on the z array.

        end if

        ! ====================================================================
        ! when topo_type=1 and data has x,y,z columns,
        ! set maketype2 to true to create a file new.topo_type2 with only z
        ! values, so next time it will take less time to read in.
        ! only works if dx = dy.
        ! Currently we don't have the right info in this routine to do this
!         if ((topo_type == 1).and.maketype2) then
!             open(unit=29,file='new.tt2',status='unknown',form='formatted')
!             write(29,*) mx, '       mx'
!             write(29,*) my, '       my'
!             write(29,*) xll, '     xllcorner'
!             write(29,*) yll, '     yllcorner'
!             write(29,*) dx, '     cellsize'
!             write(29,*) -9999, '     nodataval'
!             do i=topo_start,itopo
!                 write(29,'(d18.8)') topowork(i)
!             enddo
!             close(unit=29)
!             print *, 'New topo file new.tt2 created'
!             if (dx.ne.dy) then
!                 print *,  ' ** Warning, dx must equal dy for this'
!                 print *,  ' dx = ',dx,'  dy = ',dy
!             endif
!         endif
        ! ====================================================================

    end subroutine read_topo_file

    ! ========================================================================
    ! subroutine read_topo_header(fname,topo_type,mx,my,xll,yll,xhi,yhi,dx,dy)
    ! ========================================================================
    !  Read topo file header to determine space needed in allocatable array
    !
    !  :Input:
    !   - fname - (char) Name of file
    !   - topo_type - (int) Type of topography file (-3 < topo_type < 3)
    !
    !  :Output:
    !   - mx,my - (int) Number of grid points
    !   - xll,yll,xhi,yhi - (float) Lower and upper coordinates for grid
    !   - dx,dy - (float) Spatial resolution of grid
    ! ========================================================================
    subroutine read_topo_header(fname,topo_type,mx,my,xll,yll,xhi,yhi,dx,dy,topo_idx)
#ifdef NETCDF
        use netcdf
#endif

        use geoclaw_module
        use utility_module, only: parse_values, to_lower

        implicit none

        ! Input and Output
        character(len=*), intent(in) :: fname
        integer, intent(in) :: topo_type
        integer, intent(out) :: mx, my
        real(kind=8), intent(out) :: xll, yll, xhi, yhi, dx, dy
        integer, intent(in), optional :: topo_idx

        ! Local
        integer, parameter :: iunit = 19
        integer :: topo_size, status, n
        real(kind=8) :: x,y,z,nodata_value
        logical :: found_file
        real(kind=8) :: values(16)
        character(len=80) :: str
        logical :: verbose
        logical :: xll_registered, yll_registered
        ! Crop/align/buffer/coarsen locals (type 4 preprocessing pipeline)
        real(kind=8) :: x1_c, x2_c, y1_c, y2_c, al_x4, al_y4
        integer :: cf4, nbuf4, i_lo4, i_hi4, j_lo4, j_hi4
        logical :: has_al4

        ! NetCDF Support
        integer(kind=4) :: nc_file
        real(kind=8), allocatable :: xlocs(:),ylocs(:)
        logical, allocatable :: x_in_dom(:),y_in_dom(:)
        integer(kind=4) :: dim_ids(2), num_dims, var_type, num_vars, num_dims_tot
        integer(kind=4), allocatable :: var_ids(:)
        character(len=64) :: var_name, x_var_name, y_var_name, z_var_name
        character(len=64) :: x_dim_name, y_dim_name
        integer(kind=4) :: x_var_id, y_var_id, z_var_id, x_dim_id, y_dim_id

        verbose = .false.

        inquire(file=fname, exist=found_file)
        if (.not. found_file) then
            print *, 'Missing topography file:'
            print *, '   ', fname
            stop
        endif

        select case(abs(topo_type))
            ! ASCII file with 3 columns
            ! determine data size
            case(1)
                open(unit=iunit, file=fname, status='unknown',form='formatted')

                ! Initial size variables
                topo_size = 0
                mx = 0

                ! Read in first values, determines xlow and yhi
                read(iunit,*) xll,yhi
                topo_size = topo_size + 1
                mx = mx + 1

                ! Go through first row figuring out mx, continue to count
                y = yhi
                do while (yhi == y)
                    read(iunit,*) x,y,z
                    topo_size = topo_size + 1
                    mx = mx + 1
                enddo
                mx = mx - 1
                ! Continue to count the rest of the lines
                do
                    read(iunit,fmt=*,iostat=status) x,y,z
                    if (status /= 0) exit
                    topo_size = topo_size + 1
                enddo
                if (status > 0) then
                    print *,"ERROR:  Error reading header of topography file ",fname
                    stop
                endif

                ! Calculate remaining values
                my = topo_size / mx
                xhi = x
                yll = y
                dx = (xhi-xll) / (mx-1)
                dy = (yhi-yll) / (my-1)

            ! ASCII file with header followed by z data
            case(2:3)
                open(unit=iunit, file=fname, status='unknown',form='formatted')
                read(iunit,'(a)') str
                call parse_values(str, n, values)
                mx = nint(values(1))

                read(iunit,'(a)') str
                call parse_values(str, n, values)
                my = nint(values(1))

                read(iunit,'(a)') str
                call parse_values(str, n, values)
                xll = values(1)
                str = to_lower(str)  ! convert to lower case
                xll_registered = (index(str, 'xllcorner') > 0)

                read(iunit,'(a)') str
                call parse_values(str, n, values)
                yll = values(1)
                str = to_lower(str)  ! convert to lower case
                yll_registered = (index(str, 'yllcorner') > 0)

                read(iunit,'(a)') str
                call parse_values(str, n, values)
                dx = values(1)
                if (n == 2) then
                    dy = values(2)
                  else
                    dy = dx
                  endif

                read(iunit,'(a)') str
                call parse_values(str, n, values)
                nodata_value = values(1)

                if (xll_registered) then
                    xll = xll + 0.5d0*dx
                    write(6,*) '*** in file: ',trim(fname)
                    write(6,*) '    Shifting xllcorner by 0.5*dx to cell center'
                    endif 

                if (yll_registered) then
                    yll = yll + 0.5d0*dy
                    write(6,*) '*** in file: ',trim(fname)
                    write(6,*) '    Shifting yllcorner by 0.5*dy to cell center'
                    endif 


                xhi = xll + (mx-1)*dx
                yhi = yll + (my-1)*dy
                
            ! NetCDF
            case(4)
#ifdef NETCDF

                ! Open file
                call check_netcdf_error(nf90_open(fname, nf90_nowrite, nc_file))

                ! ----------------------------------------------------------------
                ! Discover spatial dimensions.
                ! When a descriptor was provided (topo_idx present, x_name set)
                ! look up dimension IDs by name directly.  Otherwise fall back to
                ! the name-heuristic in get_dim_info.
                ! ----------------------------------------------------------------
                call check_netcdf_error(nf90_inquire(nc_file, num_dims_tot, num_vars))

                if (present(topo_idx) .and. &
                        len_trim(nc_x_name(topo_idx)) > 0) then
                    ! Descriptor path: exact name look-up
                    call check_netcdf_error(nf90_inq_dimid(nc_file, &
                        trim(nc_x_name(topo_idx)), x_dim_id))
                    call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                        x_dim_id, x_dim_name, mx))
                    call check_netcdf_error(nf90_inq_dimid(nc_file, &
                        trim(nc_y_name(topo_idx)), y_dim_id))
                    call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                        y_dim_id, y_dim_name, my))
                else
                    ! Fallback: auto-discover by name matching
                    call get_dim_info(nc_file, num_dims_tot, x_dim_id, &
                        x_dim_name, mx, y_dim_id, y_dim_name, my)
                end if

                allocate(xlocs(mx), ylocs(my), x_in_dom(mx), y_in_dom(my))

                ! ----------------------------------------------------------------
                ! Look up coordinate variable IDs (CF convention: var name == dim name).
                ! ----------------------------------------------------------------
                call check_netcdf_error(nf90_inq_varid(nc_file, trim(x_dim_name), x_var_id))
                call check_netcdf_error(nf90_inq_varid(nc_file, trim(y_dim_name), y_var_id))

                ! ----------------------------------------------------------------
                ! Find the topo data variable.
                ! Descriptor path: look up by name.  Fallback: first 2-D variable
                ! that is not a coordinate variable.
                ! ----------------------------------------------------------------
                if (present(topo_idx) .and. &
                        len_trim(nc_var_name(topo_idx)) > 0) then
                    call check_netcdf_error(nf90_inq_varid(nc_file, &
                        trim(nc_var_name(topo_idx)), z_var_id))
                    ! The scale factor was derived from this attribute.
                    call check_units_unchanged(nc_file, z_var_id, &
                        nc_units(topo_idx), nc_has_units(topo_idx), &
                        fname, 'topo.data')
                else
                    z_var_id = -1
                    do n = 1, num_vars
                        call check_netcdf_error(nf90_inquire_variable(nc_file, &
                            n, var_name, var_type, num_dims, dim_ids))
                        if (var_name /= x_dim_name .and. &
                            var_name /= y_dim_name .and. num_dims == 2) then
                            z_var_id = n
                            exit
                        end if
                    end do
                    if (z_var_id == -1) then
                        print *, "ERROR: Cannot find a 2-D topo variable in ", trim(fname)
                        print *, "  Specify var_name in the topo descriptor block."
                        stop
                    end if
                end if

                ! ----------------------------------------------------------------
                ! Read coordinate arrays.
                ! ----------------------------------------------------------------
                call check_netcdf_error(nf90_get_var(nc_file, x_var_id, xlocs, &
                    start=(/ 1 /), count=(/ mx /)))
                call check_netcdf_error(nf90_get_var(nc_file, y_var_id, ylocs, &
                    start=(/ 1 /), count=(/ my /)))

                dx = abs(xlocs(2) - xlocs(1))
                dy = abs(ylocs(2) - ylocs(1))

                ! ----------------------------------------------------------------
                ! Select the subset of the file to load: topo_crop_extent if
                ! a crop was requested, else the AMR domain.
                ! ----------------------------------------------------------------
                nbuf4 = 0
                if (present(topo_idx) .and. &
                         any(topo_crop_extent(:,topo_idx) /= 0.0d0)) then
                    ! topo_crop_extent is in domain coordinates (after nc_lon_wrap_offset
                    ! and topo_x_shift), as for types 2/3.  Convert to file
                    ! coordinates for comparison against raw xlocs (which have
                    ! neither offset applied yet).  For one side of a crop split
                    ! across the antimeridian the converted crop runs past the
                    ! file, and the masks clip it to this entry's part.  The
                    ! CROP_TOL allowance, as for types 2/3, keeps an edge point
                    ! that round-off lands just outside.
                    ! topo_buffer is applied in index space below, mirroring
                    ! Python Topography.crop().
                    x1_c = topo_crop_extent(1,topo_idx) - nc_lon_wrap_offset(topo_idx) &
                           - topo_x_shift(topo_idx)
                    x2_c = topo_crop_extent(2,topo_idx) - nc_lon_wrap_offset(topo_idx) &
                           - topo_x_shift(topo_idx)
                    y1_c = topo_crop_extent(3,topo_idx) - topo_y_shift(topo_idx)
                    y2_c = topo_crop_extent(4,topo_idx) - topo_y_shift(topo_idx)
                    x_in_dom = (xlocs >= x1_c - CROP_TOL*dx) .and. &
                               (xlocs <= x2_c + CROP_TOL*dx)
                    y_in_dom = (ylocs >= y1_c - CROP_TOL*dy) .and. &
                               (ylocs <= y2_c + CROP_TOL*dy)
                    nbuf4 = topo_buffer(topo_idx)
                else
                    x_in_dom = (xlocs > (xlower - dx - hxposs(1)*nghost)) .and. &
                               (xlocs < (xupper + dx + hxposs(1)*nghost))
                    y_in_dom = (ylocs > (ylower - dy - hyposs(1)*nghost)) .and. &
                               (ylocs < (yupper + dy + hyposs(1)*nghost))
                end if

                ! Apply lon_wrap_offset AFTER the crop selection: converts file
                ! coordinates to domain coordinates.  The crop above was
                ! compared against file-coord xlocs; xll/xhi below will be in
                ! domain coordinates as GeoClaw expects.
                if (present(topo_idx)) then
                    if (nc_lon_wrap_offset(topo_idx) /= 0.0d0) then
                        xlocs = xlocs + nc_lon_wrap_offset(topo_idx)
                    end if
                end if

                if (count(x_in_dom) == 0 .or. count(y_in_dom) == 0) then
                    ! A requested crop that misses the file is an error, as
                    ! for types 2/3 (#760).  TopographyData.write rejects it,
                    ! so it only gets here from a stale or hand-edited
                    ! topo.data; an empty entry would otherwise stay in the
                    ! topo list with extents (0, 0).
                    if (present(topo_idx)) then
                        if (any(topo_crop_extent(:,topo_idx) /= 0.0d0)) then
                            print *, "ERROR: topo_crop_extent does not overlap topo file:"
                            print *, "  file = ", trim(fname)
                            print *, "  crop = ", topo_crop_extent(:,topo_idx)
                            stop 1
                        end if
                    end if
                    ! No crop requested and no overlap with the AMR domain:
                    ! report an empty topo; read_topo_file skips loading when
                    ! mx/my = 0.
                    mx = 0
                    my = 0
                    xll = 0.0d0
                    yll = 0.0d0
                    xhi = 0.0d0
                    yhi = 0.0d0
                else
                    ! Convert the selection masks to index windows (0-based)
                    ! and apply the align/buffer/coarsen pipeline, mirroring
                    ! Python Topography.crop().  The masks select contiguous
                    ! runs, so first/last true bound the window.
                    if (present(topo_idx)) then
                        cf4 = max(1, topo_coarsen(topo_idx))
                        has_al4 = topo_has_align(topo_idx)
                        ! Align targets are in domain coordinates; xlocs now
                        ! include lon_wrap_offset but not topo_x_shift, so shift the
                        ! x target into the same frame.
                        al_x4 = topo_align(1,topo_idx) - topo_x_shift(topo_idx)
                        al_y4 = topo_align(2,topo_idx) - topo_y_shift(topo_idx)
                    else
                        cf4 = 1
                        has_al4 = .false.
                        al_x4 = 0.0d0
                        al_y4 = 0.0d0
                    end if

                    i_lo4 = 0
                    do while (.not. x_in_dom(i_lo4 + 1))
                        i_lo4 = i_lo4 + 1
                    end do
                    i_hi4 = mx - 1
                    do while (.not. x_in_dom(i_hi4 + 1))
                        i_hi4 = i_hi4 - 1
                    end do
                    j_lo4 = 0
                    do while (.not. y_in_dom(j_lo4 + 1))
                        j_lo4 = j_lo4 + 1
                    end do
                    j_hi4 = my - 1
                    do while (.not. y_in_dom(j_hi4 + 1))
                        j_hi4 = j_hi4 - 1
                    end do

                    call apply_align_buffer_coarsen(i_lo4, i_hi4, mx, &
                        xlocs(1), xlocs(2) - xlocs(1), al_x4, has_al4, &
                        cf4, nbuf4, fname, 'x')
                    call apply_align_buffer_coarsen(j_lo4, j_hi4, my, &
                        ylocs(1), ylocs(2) - ylocs(1), al_y4, has_al4, &
                        cf4, nbuf4, fname, 'y')

                    ! Kept-lattice extents from the actual coordinate values
                    ! (min/max handles descending axes).  Spacings become the
                    ! kept-point spacings.
                    xll = min(xlocs(i_lo4 + 1), xlocs(i_hi4 + 1))
                    xhi = max(xlocs(i_lo4 + 1), xlocs(i_hi4 + 1))
                    yll = min(ylocs(j_lo4 + 1), ylocs(j_hi4 + 1))
                    yhi = max(ylocs(j_lo4 + 1), ylocs(j_hi4 + 1))
                    mx  = (i_hi4 - i_lo4)/cf4 + 1
                    my  = (j_hi4 - j_lo4)/cf4 + 1
                    dx  = dx*cf4
                    dy  = dy*cf4
                end if

                call check_netcdf_error(nf90_close(nc_file))
                deallocate(xlocs, ylocs, x_in_dom, y_in_dom)
#else
                print *, "ERROR:  NetCDF library was not included in this build"
                print *, "  of GeoClaw."
                stop
#endif

            case default
                print *, 'ERROR:  Unrecognized topo_type'
                print *, '    topo_type = ',topo_type
                print *, '  for topography file:'
                print *, '   ', fname
                stop
        end select

        close(iunit)
        write(GEO_PARM_UNIT,*) '  mx = ',mx,'  x = (',xll,',',xhi,')'
        write(GEO_PARM_UNIT,*) '  my = ',my,'  y = (',yll,',',yhi,')'
        write(GEO_PARM_UNIT,*) '  dx, dy (meters/degrees) = ', dx,dy

    end subroutine read_topo_header

    real(kind=8) pure function test_topo(x) result(topography)

        implicit none

        ! Arguments
        real(kind=8), intent(in) :: x

        if (test_topography == 1) then
            if (x < topo_location) then
                topography = topo_left
            else
                topography = topo_right
            endif
        else if (test_topography == 2) then
            if (x < topo_x0) then
                topography = topo_basin_depth
            else if (topo_x0 <= x .and. x < topo_x1) then
                topography = topo_shelf_slope * (x-topo_x0) + topo_basin_depth
            else if (topo_x1 <= x .and. x < topo_x2) then
                topography = topo_shelf_depth
            else
                topography = topo_beach_slope * (x-topo_x2) + topo_shelf_depth
            endif
        endif

    end function test_topo


    ! ========================================================================
    !  set_dtopo(fname)
    ! ========================================================================
    ! Read moving topography info from setdtopo.data
    ! Time-dependend topography is used to initiate tsunami, for example.
    !
    ! If num_dtopo = 0, no movement of topography specified.
    !
    ! If num_dtopo = 1, the topo changes dynamically.
    ! the topofile can then be formated in the following ways
    ! dtopotype > 1: file contains a header, with a line for each record
    ! my; mx; mt; xlower; ylower; t0; dx; dy; dt;
    ! dtopotype = 1:
    ! Then the dtopofile should have 4 columns:
    ! time,longitude,latitude,vertical displacement(m) since t0
    !
    ! Longitude and latitude advance in the standard GIS way from
    ! upper left corner across in x and then down in y.
    ! Time column advances most slowly.
    ! ========================================================================
    subroutine read_dtopo_settings(file_name)

        use geoclaw_module
        use utility_module, only: read_keyed_line, is_none

        implicit none

        ! Input arguments
        character(len=*), optional, intent(in) :: file_name

        ! Locals
        integer, parameter :: iunit = 79
        integer :: finer_than,rank
        real(kind=8) :: area_i,area_j
        integer :: i,j
        ! Unsupported preprocessing values: read, guarded, then discarded
        real(kind=8) :: dtopo_crop(4), dtopo_align_v(2)
        integer :: dtopo_coarsen_v, dtopo_buffer_v
        logical :: dtopo_has_crop, dtopo_has_align
        ! dtopo.data reading: every line is `value =: key` (read_keyed_line)
        character(len=256) :: data_file
        character(len=4096) :: val

        write(GEO_PARM_UNIT,*) ' '
        write(GEO_PARM_UNIT,*) '--------------------------------------------'
        write(GEO_PARM_UNIT,*) 'SETDTOPO:'
        write(GEO_PARM_UNIT,*) '-------------'

        if (present(file_name)) then
            data_file = file_name
        else
            data_file = 'dtopo.data'
        endif
        call opendatafile(iunit, trim(data_file))

        call read_keyed_line(iunit, data_file, 'mdtopofiles', val)
        read(val,*) num_dtopo
        write(GEO_PARM_UNIT,*) '   num dtopo files = ',num_dtopo
        if (num_dtopo == 0) then
            return
        endif

        ! Allocate and read in dtopo info
        allocate(dtopofname(num_dtopo))
        allocate(mxdtopo(num_dtopo))
        allocate(mydtopo(num_dtopo),mtdtopo(num_dtopo),mdtopo(num_dtopo))
        allocate(xlowdtopo(num_dtopo),ylowdtopo(num_dtopo),t0dtopo(num_dtopo))
        allocate(xhidtopo(num_dtopo),yhidtopo(num_dtopo),tfdtopo(num_dtopo))
        allocate(dtopotype(num_dtopo),i0dtopo(num_dtopo))
        allocate(dxdtopo(num_dtopo),dydtopo(num_dtopo),dtdtopo(num_dtopo))
        allocate(kdtopo1(num_dtopo),kdtopo2(num_dtopo))
        allocate(index0_dtopowork1(num_dtopo),index0_dtopowork2(num_dtopo))
        allocate(tdtopo1(num_dtopo),tdtopo2(num_dtopo),taudtopo(num_dtopo))
        allocate(mdtopoorder(num_dtopo),topoaltered(num_dtopo))
        allocate(dtopo_x_shift(num_dtopo),dtopo_y_shift(num_dtopo))
        allocate(dtopo_z_shift(num_dtopo),dtopo_negate_z(num_dtopo))
        dtopo_x_shift  = 0.0d0
        dtopo_y_shift  = 0.0d0
        dtopo_z_shift  = 0.0d0
        dtopo_negate_z = .false.

        allocate(dnc_var_name(num_dtopo),dnc_x_name(num_dtopo))
        allocate(dnc_y_name(num_dtopo),dnc_time_name(num_dtopo))
        allocate(dnc_units(num_dtopo),dnc_time_units(num_dtopo))
        allocate(dnc_has_units(num_dtopo),dnc_has_time_units(num_dtopo))
        allocate(dnc_lon_wrap_offset(num_dtopo))
        allocate(dnc_scale_factor(num_dtopo),dnc_time_scale(num_dtopo))
        allocate(dnc_time_offset(num_dtopo),dnc_has_time_offset(num_dtopo))
        allocate(dnc_has_descriptor(num_dtopo))
        dnc_var_name = ''
        dnc_x_name = ''
        dnc_y_name = ''
        dnc_time_name = ''
        dnc_units = ''
        dnc_time_units = ''
        dnc_has_units = .false.
        dnc_has_time_units = .false.
        dnc_lon_wrap_offset = 0.0d0
        dnc_scale_factor = 1.0d0
        dnc_time_scale = 1.0d0
        dnc_time_offset = 0.0d0
        dnc_has_time_offset = .false.
        dnc_has_descriptor = .false.

        do i=1,num_dtopo
            call read_keyed_line(iunit, data_file, 'dtopo_path', val)
            read(val,*) dtopofname(i)
            call read_keyed_line(iunit, data_file, 'dtopo_type', val)
            read(val,*) dtopotype(i)

            ! The per-file settings lines (same as topo.data, written by
            ! DTopoData.write()).  x_shift, y_shift, z_shift and negate_z are
            ! implemented for dtopography; fail loudly on the rest rather
            ! than silently ignoring them (mandli/geoclaw#15).
            call read_keyed_line(iunit, data_file, 'crop_extent', val)
            dtopo_has_crop = .not. is_none(val)
            if (dtopo_has_crop) read(val,*) dtopo_crop
            call read_keyed_line(iunit, data_file, 'coarsen', val)
            read(val,*) dtopo_coarsen_v
            call read_keyed_line(iunit, data_file, 'buffer', val)
            read(val,*) dtopo_buffer_v
            call read_keyed_line(iunit, data_file, 'align', val)
            dtopo_has_align = .not. is_none(val)
            if (dtopo_has_align) read(val,*) dtopo_align_v
            call read_keyed_line(iunit, data_file, 'x_shift', val)
            read(val,*) dtopo_x_shift(i)
            call read_keyed_line(iunit, data_file, 'y_shift', val)
            read(val,*) dtopo_y_shift(i)
            call read_keyed_line(iunit, data_file, 'z_shift', val)
            read(val,*) dtopo_z_shift(i)
            call read_keyed_line(iunit, data_file, 'negate_z', val)
            read(val,*) dtopo_negate_z(i)
            call read_keyed_line(iunit, data_file, 'lon_wrap_offset', val)
            read(val,*) dnc_lon_wrap_offset(i)

            if (dtopo_has_crop .or. dtopo_coarsen_v > 1 .or. &
                    dtopo_buffer_v /= 0 .or. dtopo_has_align) then
                print *, "ERROR: only x_shift, y_shift, z_shift and negate_z"
                print *, "  preprocessing are implemented for dtopography files"
                print *, "  (crop/coarsen: mandli/geoclaw#15)."
                print *, "  Unsupported attribute set for file: ", trim(dtopofname(i))
                stop 1
            end if
            if (abs(dtopotype(i)) /= 4 .and. dnc_lon_wrap_offset(i) /= 0.0d0) then
                print *, "ERROR in read_dtopo_settings: lon_wrap_offset is ", &
                    "only implemented for NetCDF dtopo (type 4); ", &
                    trim(dtopofname(i)), " has type ", dtopotype(i)
                stop 1
            end if

            ! For NetCDF files, read the descriptor lines that follow the
            ! settings lines (written by DTopoData.write()).
            if (abs(dtopotype(i)) == 4) then
                call read_dtopo_netcdf_descriptor(iunit, i, data_file)

                ! Authoritative coordinate-system gate (mirrors the topo gate in
                ! read_topo_settings): antimeridian longitude wrapping is only
                ! meaningful on a lon-lat sphere.  A non-zero lon_wrap_offset
                ! under a Cartesian run (coordinate_system == 1) is a mismatch --
                ! refuse rather than add +/-360 to projected coordinates.
                if (coordinate_system == 1 .and. &
                        dnc_lon_wrap_offset(i) /= 0.0d0) then
                    print *, "ERROR in read_dtopo_settings: NetCDF dtopo ", &
                        trim(dtopofname(i))
                    print *, "  requests longitude wrapping (lon_wrap_offset =", &
                        dnc_lon_wrap_offset(i), ")"
                    print *, "  but coordinate_system = 1 (Cartesian).  Longitude"
                    print *, "  wrapping is only valid for lon-lat ", &
                        "(coordinate_system = 2)."
                    stop 1
                end if
            end if

            write(GEO_PARM_UNIT,*) '   fname:',trim(dtopofname(i))
            write(GEO_PARM_UNIT,*) '   topo type:',dtopotype(i)

            ! Read in header data
            call read_dtopo_header(dtopofname(i),dtopotype(i),mxdtopo(i), &
                mydtopo(i),mtdtopo(i),xlowdtopo(i),ylowdtopo(i),t0dtopo(i), &
                xhidtopo(i),yhidtopo(i),tfdtopo(i),dxdtopo(i),dydtopo(i), &
                dtdtopo(i), i)
            mdtopo(i) = mxdtopo(i) * mydtopo(i) * mtdtopo(i)
            write(GEO_PARM_UNIT,*) '   t0, tf, dt:', t0dtopo(i), tfdtopo(i), &
                dtdtopo(i)

            ! Apply coordinate registration shifts to the stored domain
            ! extents (domain = file + shift), mirroring the topo handling
            ! and the Python DTopography.read() x/y_shift application.
            if (dtopo_x_shift(i) /= 0.0d0) then
                xlowdtopo(i) = xlowdtopo(i) + dtopo_x_shift(i)
                xhidtopo(i)  = xhidtopo(i)  + dtopo_x_shift(i)
            end if
            if (dtopo_y_shift(i) /= 0.0d0) then
                ylowdtopo(i) = ylowdtopo(i) + dtopo_y_shift(i)
                yhidtopo(i)  = yhidtopo(i)  + dtopo_y_shift(i)
            end if
        enddo

        call read_keyed_line(iunit, data_file, 'dt_max_dtopo', val)
        read(val,*) dt_max_dtopo
        !  largest allowable dt while dtopo is moving


        ! Indexing into work array
        i0dtopo(1) = 1
        if (num_dtopo > 1) then
            do i=2,num_dtopo
                i0dtopo(i) = i0dtopo(i-1) + mdtopo(i-1)
            enddo
        endif

            ! dtopo order..for updating topo from finest dtopo model
            ! The finest topography will be given priority in any region
            ! mtopoorder(rank) = i means that i'th topography file has rank rank,
            ! where the file with rank=1 is the finest and considered first.
            do i=1,num_dtopo
                finer_than = 0
                do j=1,num_dtopo
                    if (j /= i) then
                        area_i=dxdtopo(i)*dydtopo(i)
                        area_j=dxdtopo(j)*dydtopo(j)
                        if (area_i < area_j) finer_than = finer_than + 1
                        ! if two files have the same resolution, order is
                        ! arbitrarily chosen
                        if ((area_i == area_j).and.(j < i)) then
                            finer_than = finer_than + 1
                        endif
                    endif
                enddo
                ! ifinerthan tells how many other files, file i is finer than
                rank = num_dtopo - finer_than
                mdtopoorder(rank) = i
            enddo

        ! Allocate and read dtopo files
        allocate(dtopowork(sum(mdtopo)))

        do i=1,num_dtopo
            call read_dtopo(mxdtopo(i),mydtopo(i),mtdtopo(i),dtopotype(i), &
                dtopofname(i),dtopowork(i0dtopo(i):i0dtopo(i)+mdtopo(i)-1), i)

            ! Apply preprocessing in-memory (original file unchanged), same
            ! convention as read_topo_file.  No fill-cell guard: deformation
            ! grids have no no-data convention.
            if (dtopo_negate_z(i)) then
                dtopowork(i0dtopo(i):i0dtopo(i)+mdtopo(i)-1) = &
                    -dtopowork(i0dtopo(i):i0dtopo(i)+mdtopo(i)-1)
            end if
            if (dtopo_z_shift(i) /= 0.0d0) then
                dtopowork(i0dtopo(i):i0dtopo(i)+mdtopo(i)-1) = &
                    dtopowork(i0dtopo(i):i0dtopo(i)+mdtopo(i)-1) &
                    + dtopo_z_shift(i)
            end if
        enddo

    end subroutine read_dtopo_settings
    ! ========================================================================

    ! ========================================================================
    !  read_dtopo(fname)
    ! ========================================================================
    subroutine read_dtopo(mx,my,mt,dtopo_type,fname,dtopo,dtopo_idx)

#ifdef NETCDF
      use netcdf
#endif

      implicit none

      ! Arguments
      integer, intent(in) :: mx,my,mt,dtopo_type
      character(len=*), intent(in) :: fname
      real(kind=8), intent(inout) :: dtopo(1:int(mx, 8)*int(my, 8)*int(mt, 8))
      integer, intent(in), optional :: dtopo_idx

      ! Local
      integer, parameter :: iunit = 29
      integer :: status
      real(kind=8) :: t,x,y
      integer(kind=8) :: i, j, k, mtot

      ! NetCDF locals (type 4)
#ifdef NETCDF
      integer(kind=4) :: nc_file, x_dim_id, y_dim_id, x_var_id, y_var_id
      integer(kind=4) :: z_var_id, dim_ids(3), kk, jj, jf
      character(len=64) :: dim_name
      real(kind=8), allocatable :: nc_buffer(:,:), ylocs(:)
      logical :: south_to_north
#endif

      mtot = int(mx, 8) * int(my, 8)

      if (abs(dtopo_type) /= 4) then
          open(unit=iunit, file=fname, status = 'unknown',form='formatted')
      endif

      select case(abs(dtopo_type))
         case(1)
            ! ASCII file with 4 columns
            do i = 1,mtot*mt
               read(iunit,fmt=*,iostat=status) t,x,y, dtopo(i)
            enddo

         case(2)
            ! read header
            do i = 1,9
               read(iunit,*)
            enddo
            ! read the data
            do i = 1,mtot*mt
               read(iunit,*) dtopo(i)
            enddo
         case(3)
            ! read header
            do i = 1,9
               read(iunit,*)
            enddo
            do k = 1,int(mt, 8)
               do j = 1,int(my, 8)
                  read(iunit,*) (dtopo((k-1)*mtot + (j-1)*int(mx, 8) + i) , i=1,int(mx, 8))
               enddo
            enddo

         ! NetCDF
         case(4)
#ifdef NETCDF
            if (.not. present(dtopo_idx)) then
                print *, 'ERROR: dtopo_type=4 requires a dtopo index'
                stop 1
            end if

            call check_netcdf_error(nf90_open(fname, nf90_nowrite, nc_file))
            call check_netcdf_error(nf90_inq_dimid(nc_file, &
                trim(dnc_x_name(dtopo_idx)), x_dim_id))
            call check_netcdf_error(nf90_inq_dimid(nc_file, &
                trim(dnc_y_name(dtopo_idx)), y_dim_id))
            call check_netcdf_error(nf90_inq_varid(nc_file, &
                trim(dnc_var_name(dtopo_idx)), z_var_id))
            call check_netcdf_error(nf90_inquire_variable(nc_file, &
                z_var_id, dimids=dim_ids))

            ! The netCDF Fortran API reverses the file's C dimension order,
            ! so time-slowest files appear here with time as dim_ids(3).
            if (dim_ids(3) == x_dim_id .or. dim_ids(3) == y_dim_id) then
                print *, 'ERROR: dtopo variable in ', trim(fname)
                print *, '  must have time as its slowest dimension.'
                stop 1
            end if

            ! Latitude direction: in-memory dtopo rows run N-to-S.
            allocate(ylocs(my))
            call check_netcdf_error(nf90_inq_varid(nc_file, &
                trim(dnc_y_name(dtopo_idx)), y_var_id))
            call check_netcdf_error(nf90_get_var(nc_file, y_var_id, ylocs, &
                start=(/ 1 /), count=(/ my /)))
            south_to_north = (ylocs(1) < ylocs(my))
            deallocate(ylocs)

            if (dim_ids(1) == x_dim_id) then
                ! File C-order (time, lat, lon) -> API (lon, lat, time)
                allocate(nc_buffer(mx, my))
                do kk = 1, mt
                    call check_netcdf_error(nf90_get_var(nc_file, z_var_id, &
                        nc_buffer, start=(/ 1, 1, kk /), &
                        count=(/ mx, my, 1 /)))
                    do jj = 1, my
                        if (south_to_north) then
                            jf = my - jj + 1
                        else
                            jf = jj
                        end if
                        dtopo((kk-1)*mtot + (jj-1)*int(mx,8) + 1 : &
                              (kk-1)*mtot + int(jj,8)*int(mx,8)) = &
                            nc_buffer(:, jf)
                    end do
                end do
            else
                ! File C-order (time, lon, lat) -> API (lat, lon, time)
                allocate(nc_buffer(my, mx))
                do kk = 1, mt
                    call check_netcdf_error(nf90_get_var(nc_file, z_var_id, &
                        nc_buffer, start=(/ 1, 1, kk /), &
                        count=(/ my, mx, 1 /)))
                    do jj = 1, my
                        if (south_to_north) then
                            jf = my - jj + 1
                        else
                            jf = jj
                        end if
                        dtopo((kk-1)*mtot + (jj-1)*int(mx,8) + 1 : &
                              (kk-1)*mtot + int(jj,8)*int(mx,8)) = &
                            nc_buffer(jf, :)
                    end do
                end do
            end if
            deallocate(nc_buffer)

            ! Unit conversion: multiply deformation to meters if the descriptor
            ! recorded a non-unit scale_factor (Python computed it from the
            ! file's 'units').  Scale 1.0 is a no-op so contract-unit (meters)
            ! files are bit-identical.
            if (present(dtopo_idx)) then
                if (dnc_scale_factor(dtopo_idx) /= 1.0d0) then
                    dtopo(:) = dtopo(:) * dnc_scale_factor(dtopo_idx)
                end if
            end if

            call check_netcdf_error(nf90_close(nc_file))
#else
            print *, "ERROR:  NetCDF library was not included in this"
            print *, "  build of GeoClaw.  Cannot read dtopo file:"
            print *, '   ', trim(fname)
            stop 1
#endif
      end select

    end subroutine read_dtopo

    ! ========================================================================
    !  subroutine read_dtopo_header(fname,topo_type,mx,my,mt,xlow,ylow,t0,xhi,
    !                               yhi,tf,dx,dy,dt)
    ! ========================================================================

    !  Read in dtopo file header and either read or calculate the grid info
    !
    !  :Input:
    !   - fname - (char) Name of the dtopo file
    !   - topo_type - (int) Topography file type (1-3 are valid)
    !
    !  :Output:
    !   - mx,my,mt - (int) Number of grid point in space (mx,my) and time (mt)
    !   - xlow,ylow - (dp) Lower corner spatial coordinate of grid
    !   - xhi,yhi - (dp) Upper corner spatial coodinate of grid
    !   - t0,tf - (dp) Beginning and end times for the file
    !   - dx,dy,dt - (dp) Distance between space (dx,dy) and time (dt) points
    ! ========================================================================
    subroutine read_dtopo_header(fname,topo_type,mx,my,mt,xlow,ylow,t0,xhi, &
        yhi,tf,dx,dy,dt,dtopo_idx)

#ifdef NETCDF
        use netcdf
#endif

        implicit none

        ! Input Arguments
        character(len=*), intent(in) :: fname
        integer, intent(in) :: topo_type
        integer, intent(in), optional :: dtopo_idx

        ! Output Arguments
        integer, intent(out) :: mx,my,mt
        real(kind=8), intent(out) :: xlow,ylow,t0,xhi,yhi,tf,dx,dy,dt

        ! Locals
        integer, parameter :: iunit = 7
        integer :: topo_size,status
        real(kind=8) :: x,y,t,y_old
        logical :: found_file

        ! NetCDF locals (type 4)
#ifdef NETCDF
        integer(kind=4) :: nc_file, x_dim_id, y_dim_id, x_var_id, y_var_id
        integer(kind=4) :: z_var_id, num_dims, dim_ids(3), n
        integer(kind=4) :: t_var_id
        character(len=64) :: dim_name
        character(len=256) :: lower_units
        real(kind=8), allocatable :: xlocs(:), ylocs(:), tlocs(:)
        real(kind=8) :: t_offset, step
        integer :: k
#endif

        ! Open file
        inquire(file=fname,exist=found_file)
        if (.not.found_file) then
            print *, 'Missing dtopo file:'
            print *, '    ', trim(fname)
            stop
        endif
        if (abs(topo_type) /= 4) then
            open(unit=iunit,file=fname,status='unknown',form='formatted')
        endif

        select case(topo_type)
            ! Old style ASCII dtopo files
            case(1)
                ! Initial size variables
                topo_size = 0
                my = 1
                mt = 1

                ! Read in first values, determines xlow, yhi and t0
                read(iunit,*) t0,xlow,yhi
                topo_size = topo_size + 1
                t = t0
                y_old = yhi
                ! Go through entire file figuring out my, mt and topo_size
                status = 0
                do while (status == 0.and. t.eq.t0)
                    read(iunit,fmt=*,iostat=status) t,x,y
                    topo_size = topo_size + 1
                    if (y /= y_old .and. t.eq.t0 ) then
                        my = my + 1
                        y_old = y
                    endif
                enddo
                mx = (topo_size-1)/my
                do while (status == 0)
                    read(iunit,fmt=*,iostat=status) t,x,y
                    topo_size = topo_size + 1
                enddo


                if (status > 0) then
                    print *, "IO error occured in ",trim(fname),", aborting!"
                    stop
                endif

                ! Calculate remaining values
                mt = (topo_size-1)/ (my*mx)
                xhi = x
                ylow = y
                tf = t
                dx = (xhi-xlow) / (mx-1)
                dy = (yhi-ylow) / (my-1)
                dt = (tf - t0) / (mt-1)

            ! New ASCII headered dtopo files, similar to topography files type
            ! 2 and 3
            case(2:3)
                ! Read in header directly
                read(iunit,*) mx
                read(iunit,*) my
                read(iunit,*) mt
                read(iunit,*) xlow
                read(iunit,*) ylow
                read(iunit,*) t0
                read(iunit,*) dx
                read(iunit,*) dy
                read(iunit,*) dt

                xhi = xlow + dx*(mx-1)
                yhi = ylow + dy*(my-1)
                tf = t0 + dt*(mt-1)

            ! NetCDF
            case(4)
#ifdef NETCDF
                if (.not. present(dtopo_idx)) then
                    print *, 'ERROR: dtopo_type=4 requires a dtopo index'
                    stop 1
                end if
                if (.not. dnc_has_descriptor(dtopo_idx)) then
                    print *, 'ERROR: dtopo_type=4 requires the NetCDF'
                    print *, '  descriptor block in dtopo.data (written by'
                    print *, '  DTopoData.write()).  Missing for file:'
                    print *, '   ', trim(fname)
                    stop 1
                end if

                call check_netcdf_error(nf90_open(fname, nf90_nowrite, &
                                                  nc_file))

                ! Spatial dimensions by descriptor name
                call check_netcdf_error(nf90_inq_dimid(nc_file, &
                    trim(dnc_x_name(dtopo_idx)), x_dim_id))
                call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                    x_dim_id, dim_name, mx))
                call check_netcdf_error(nf90_inq_dimid(nc_file, &
                    trim(dnc_y_name(dtopo_idx)), y_dim_id))
                call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                    y_dim_id, dim_name, my))

                ! Time dimension: the deformation variable's dimension that
                ! is neither longitude nor latitude.
                call check_netcdf_error(nf90_inq_varid(nc_file, &
                    trim(dnc_var_name(dtopo_idx)), z_var_id))
                call check_netcdf_error(nf90_inquire_variable(nc_file, &
                    z_var_id, ndims=num_dims))
                if (num_dims /= 3) then
                    print *, 'ERROR: dtopo variable ', &
                        trim(dnc_var_name(dtopo_idx)), ' in ', trim(fname)
                    print *, '  must have 3 dimensions (time, lat, lon); ', &
                        'found ', num_dims
                    stop 1
                end if
                call check_netcdf_error(nf90_inquire_variable(nc_file, &
                    z_var_id, dimids=dim_ids))
                mt = -1
                do n = 1, 3
                    if (dim_ids(n) /= x_dim_id .and. &
                        dim_ids(n) /= y_dim_id) then
                        call check_netcdf_error(nf90_inquire_dimension( &
                            nc_file, dim_ids(n), dim_name, mt))
                    end if
                end do
                if (mt < 1) then
                    print *, 'ERROR: cannot find time dimension of dtopo ', &
                        'variable in ', trim(fname)
                    stop 1
                end if

                ! Coordinates (CF convention: coord var name == dim name)
                allocate(xlocs(mx), ylocs(my))
                call check_netcdf_error(nf90_inq_varid(nc_file, &
                    trim(dnc_x_name(dtopo_idx)), x_var_id))
                call check_netcdf_error(nf90_inq_varid(nc_file, &
                    trim(dnc_y_name(dtopo_idx)), y_var_id))
                call check_netcdf_error(nf90_get_var(nc_file, x_var_id, &
                    xlocs, start=(/ 1 /), count=(/ mx /)))
                call check_netcdf_error(nf90_get_var(nc_file, y_var_id, &
                    ylocs, start=(/ 1 /), count=(/ my /)))

                xlow = min(xlocs(1), xlocs(mx)) + dnc_lon_wrap_offset(dtopo_idx)
                xhi  = max(xlocs(1), xlocs(mx)) + dnc_lon_wrap_offset(dtopo_idx)
                ylow = min(ylocs(1), ylocs(my))
                yhi  = max(ylocs(1), ylocs(my))
                dx = abs(xlocs(2) - xlocs(1))
                dy = abs(ylocs(2) - ylocs(1))
                deallocate(xlocs, ylocs)

                ! Units were resolved in Python from these attributes.
                call check_units_unchanged(nc_file, z_var_id, &
                    dnc_units(dtopo_idx), dnc_has_units(dtopo_idx), &
                    fname, 'dtopo.data')
                call check_netcdf_error(nf90_inq_varid(nc_file, &
                    trim(dnc_time_name(dtopo_idx)), t_var_id))
                call check_units_unchanged(nc_file, t_var_id, &
                    dnc_time_units(dtopo_idx), dnc_has_time_units(dtopo_idx), &
                    fname, 'dtopo.data')

                ! Time axis from the file: t = offset + time_scale * raw
                ! (dev/design/topo_input_roadmap.md §2.8).  With no offset in
                ! dtopo.data the default applies: a duration axis is used as
                ! written; a dated axis ("<unit> since <date>") starts at its
                ! reference date if GeoClaw wrote it (geoclaw_time_reference),
                ! else at its first time.
                allocate(tlocs(mt))
                call check_netcdf_error(nf90_get_var(nc_file, t_var_id, &
                    tlocs, start=(/ 1 /), count=(/ mt /)))
                if (dnc_has_time_offset(dtopo_idx)) then
                    t_offset = dnc_time_offset(dtopo_idx)
                else
                    lower_units = dnc_time_units(dtopo_idx)
                    do k = 1, len_trim(lower_units)
                        if (lower_units(k:k) >= 'A' .and. &
                            lower_units(k:k) <= 'Z') lower_units(k:k) = &
                            achar(iachar(lower_units(k:k)) + 32)
                    end do
                    if (index(lower_units, ' since ') > 0 .and. &
                        nf90_inquire_attribute(nc_file, t_var_id, &
                            'geoclaw_time_reference') /= nf90_noerr) then
                        t_offset = -dnc_time_scale(dtopo_idx) * tlocs(1)
                    else
                        t_offset = 0.0d0
                    end if
                end if
                tlocs = t_offset + dnc_time_scale(dtopo_idx) * tlocs

                ! Frames are indexed as (t - t0)/dt in topo_update, so the
                ! spacing must be uniform (same tolerance as Python).
                t0 = tlocs(1)
                dt = 0.0d0
                if (mt > 1) dt = tlocs(2) - tlocs(1)
                do k = 2, mt
                    step = tlocs(k) - tlocs(k-1)
                    if (dt <= 0.0d0 .or. abs(step - dt) > 1.0d-6*abs(dt)) then
                        print *, 'ERROR: the time axis of dtopo file'
                        print *, '   ', trim(fname)
                        print *, '  is not uniformly increasing (step ', &
                            step, ' s after ', dt, ' s).  GeoClaw requires'
                        print *, '  uniform time spacing; resample the file.'
                        stop 1
                    end if
                end do
                deallocate(tlocs)
                tf = t0 + dt*(mt-1)

                call check_netcdf_error(nf90_close(nc_file))
#else
                print *, "ERROR:  NetCDF library was not included in this"
                print *, "  build of GeoClaw.  Cannot read dtopo file:"
                print *, '   ', trim(fname)
                stop 1
#endif

            case default
                print *, 'ERROR:  Unrecognized topography type'
                print *, '    topo_type = ',topo_type
                print *, '  for dtopo file:'
                print *, '   ', trim(fname)
                stop
        end select

        if (abs(topo_type) /= 4) then
            close(iunit)
        endif
    end subroutine read_dtopo_header


    recursive subroutine topoarea(x1,x2,y1,y2,m,area)

        ! Compute the area of overlap of topo with the rectangle (x1,x2) x (y1,y2)
        ! using topo arrays indexed mtopoorder(mtopofiles) through mtopoorder(m) 
        ! (coarse to fine).

        ! The main call to this subroutine has corners of a physical domain for
        ! the rectangle and m = 1 in order to compute the area of overlap of
        ! domain by all topo arrays.  Used to check inputs and insure topo
        ! covers domain.

        ! The recursive strategy is to first compute the area using only topo 
        ! arrays mtopoorder(mtopofiles) to mtopoorder(m+1), 
        ! and then apply corrections due to adding topo array mtopoorder(m).
        
        ! Corrections are needed if the new topo array intersects the grid cell.
        ! Let the intersection be (x1m,x2m) x (y1m,y2m).
        ! Two corrections are needed, first to subtract out the area over
        ! the rectangle (x1m,x2m) x (y1m,y2m) computed using
        ! topo arrays mtopoorder(mtopofiles) to mtopoorder(m+1),
        ! and then adding in the area over this same region using 
        ! topo array mtopoorder(m).

        ! Based on the recursive routine rectintegral that integrates
        ! topo over grid cells using a similar strategy.

        implicit none

        ! arguments
        real (kind=8), intent(in) :: x1,x2,y1,y2
        integer, intent(in) :: m
        real (kind=8), intent(out) :: area

        ! local
        real(kind=8) :: xmlo,xmhi,ymlo,ymhi,x1m,x2m, &
            y1m,y2m, area1,area2,area_m
        integer :: mfid, indicator
        integer(kind=8) :: i0
        real(kind=8), external :: topointegral  


        mfid = mtopoorder(m)
        i0=i0topo(mfid)

        if (m == mtopofiles) then
            ! innermost step of recursion reaches this point.
            ! only using coarsest topo grid -- compute directly...
            call intersection(indicator,area,xmlo,xmhi, &
                ymlo,ymhi, x1,x2,y1,y2, &
                xlowtopo(mfid),xhitopo(mfid),ylowtopo(mfid),yhitopo(mfid))

        else
            ! recursive call to compute area using one fewer topo grids:
            call topoarea(x1,x2,y1,y2,m+1,area1)

            ! region of intersection of cell with new topo grid:
            call intersection(indicator,area_m,x1m,x2m, &
                y1m,y2m, x1,x2,y1,y2, &
                xlowtopo(mfid),xhitopo(mfid),ylowtopo(mfid),yhitopo(mfid))

            
            if (area_m > 0) then
            
                ! correction to subtract out from previous set of topo grids:
                call topoarea(x1m,x2m,y1m,y2m,m+1,area2)
        
                ! adjust integral due to corrections for new topo grid:
                area = area1 - area2 + area_m
            else
                area = area1
            endif
        endif

    end subroutine topoarea


    recursive subroutine rectintegral(x1,x2,y1,y2,m,integral)

        ! Compute the integral of topo over the rectangle (x1,x2) x (y1,y2)
        ! using topo arrays indexed mtopoorder(mtopofiles) through mtopoorder(m) 
        ! (coarse to fine).

        ! The main call to this subroutine has corners of a grid cell for the 
        ! rectangle and m = 1 in order to compute the integral over the cell 
        ! using all topo arrays.

        ! The recursive strategy is to first compute the integral using only topo 
        ! arrays mtopoorder(mtopofiles) to mtopoorder(m+1), 
        ! and then apply corrections due to adding topo array mtopoorder(m).
        
        ! Corrections are needed if the new topo array intersects the grid cell.
        ! Let the intersection be (x1m,x2m) x (y1m,y2m).
        ! Two corrections are needed, first to subtract out the integral over
        ! the rectangle (x1m,x2m) x (y1m,y2m) computed using
        ! topo arrays mtopoorder(mtopofiles) to mtopoorder(m+1),
        ! and then adding in the integral over this same region using 
        ! topo array mtopoorder(m).

        ! Note that the function topointegral returns the integral over the 
        ! rectangle based on a single topo array, and that routine calls
        ! bilinearintegral.


        implicit none

        ! arguments
        real (kind=8), intent(in) :: x1,x2,y1,y2
        integer, intent(in) :: m
        real (kind=8), intent(out) :: integral

        ! local
        real(kind=8) :: xmlo,xmhi,ymlo,ymhi,area,x1m,x2m, &
            y1m,y2m, int1,int2,int3
        integer :: mfid, indicator
        integer(kind=8) :: i0
        real(kind=8), external :: topointegral  


        mfid = mtopoorder(m)
        i0=i0topo(mfid)

        if (m == mtopofiles) then
            ! innermost step of recursion reaches this point.
            ! only using coarsest topo grid -- compute directly...
            call intersection(indicator,area,xmlo,xmhi, &
                ymlo,ymhi, x1,x2,y1,y2, &
                xlowtopo(mfid),xhitopo(mfid),ylowtopo(mfid),yhitopo(mfid))

            if (indicator.eq.1) then
                ! cell overlaps the file
                ! integrate surface over intersection of grid and cell
                integral = topointegral( xmlo,xmhi,ymlo, &
                        ymhi,xlowtopo(mfid),ylowtopo(mfid),dxtopo(mfid), &
                        dytopo(mfid),mxtopo(mfid),mytopo(mfid),topowork(i0),1)
            else
                integral = 0.d0
            endif

        else
            ! recursive call to compute area using one fewer topo grids:
            call rectintegral(x1,x2,y1,y2,m+1,int1)

            ! region of intersection of cell with new topo grid:
            call intersection(indicator,area,x1m,x2m, &
                y1m,y2m, x1,x2,y1,y2, &
                xlowtopo(mfid),xhitopo(mfid),ylowtopo(mfid),yhitopo(mfid))

            
            if (area > 0) then
            
                ! correction to subtract out from previous set of topo grids:
                call rectintegral(x1m,x2m,y1m,y2m,m+1,int2)
        
                ! correction to add in for new topo grid:
                int3 = topointegral(x1m,x2m, y1m,y2m, &
                            xlowtopo(mfid),ylowtopo(mfid),dxtopo(mfid), &
                            dytopo(mfid),mxtopo(mfid),mytopo(mfid),topowork(i0),1)
        
                ! adjust integral due to corrections for new topo grid:
                integral = int1 - int2 + int3
            else
                integral = int1
            endif
        endif

    end subroutine rectintegral

    

    subroutine intersection(indicator,area,xintlo,xinthi, &
            yintlo,yinthi,x1lo,x1hi,y1lo,y1hi,x2lo,x2hi,y2lo,y2hi)

        ! find the intersection of two rectangles, return the intersection
        ! and it's area, and indicator =1
        ! if there is no intersection, indicator =0

        implicit none

        integer, intent(out) :: indicator

        real(kind=8), intent(in) ::  x1lo,x1hi,y1lo,y1hi,x2lo,x2hi,y2lo,y2hi
        real(kind=8), intent(out) :: area,xintlo,xinthi,yintlo,yinthi

        xintlo=dmax1(x1lo,x2lo)
        xinthi=dmin1(x1hi,x2hi)
        yintlo=dmax1(y1lo,y2lo)
        yinthi=dmin1(y1hi,y2hi)


        if (xinthi.gt.xintlo.and.yinthi.gt.yintlo) then
            area = (xinthi-xintlo)*(yinthi-yintlo)
            indicator = 1
        else
            area = 0.d0
            indicator = 0
        endif

    end subroutine intersection

! :TODO: Use the utility module's version of these
#ifdef NETCDF
    subroutine check_netcdf_error(ios)

        use netcdf

        implicit none

        integer, intent(in) :: ios

        if (ios /= NF90_NOERR) then
            print *, "NetCDF IO error: ", ios
            print *, trim(nf90_strerror(ios))
            stop
        end if

    end subroutine check_netcdf_error
#endif

    ! ========================================================================
    ! subroutine read_netcdf_descriptor(iunit, idx, data_file)
    !
    ! Read the descriptor lines that follow the settings lines of a type-4
    ! (NetCDF) entry in topo.data, in this order, checking each key:
    !
    !   'z'                  =: nc_var_name
    !   'lon'                =: nc_x_name
    !   'lat'                =: nc_y_name
    !   'm'                  =: nc_units           (None: no attribute)
    !   1.0                  =: nc_scale_factor
    !   None                 =: nc_fill_value      (None: the file has none)
    !   'abort'              =: nc_fill_action
    !
    ! Parsed values are stored in the module-level nc_* arrays at position
    ! idx.  The entry's lon_wrap_offset is read with the settings lines.  A
    ! file from an older GeoClaw (a key = value block, possibly with the
    ! crop_bounds line Fortran once preferred to crop_extent) stops in
    ! read_keyed_line.
    ! ========================================================================
    subroutine read_netcdf_descriptor(iunit, idx, data_file)

        use geoclaw_module, only: GEO_PARM_UNIT
        use utility_module, only: read_keyed_line, is_none

        implicit none

        integer, intent(in) :: iunit, idx
        character(len=*), intent(in) :: data_file

        character(len=4096) :: val

        call read_keyed_line(iunit, data_file, 'nc_var_name', val)
        read(val,*) nc_var_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_x_name', val)
        read(val,*) nc_x_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_y_name', val)
        read(val,*) nc_y_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_units', val)
        nc_has_units(idx) = .not. is_none(val)
        if (nc_has_units(idx)) read(val,*) nc_units(idx)
        call read_keyed_line(iunit, data_file, 'nc_scale_factor', val)
        read(val,*) nc_scale_factor(idx)
        call read_keyed_line(iunit, data_file, 'nc_fill_value', val)
        nc_has_fill(idx) = .not. is_none(val)
        if (nc_has_fill(idx)) read(val,*) nc_fill_value(idx)
        call read_keyed_line(iunit, data_file, 'nc_fill_action', val)
        read(val,*) nc_fill_action(idx)

        ! Log what was parsed
        write(GEO_PARM_UNIT, *) '  NetCDF descriptor for topo file ', idx, ':'
        write(GEO_PARM_UNIT, *) '    var_name        = ', trim(nc_var_name(idx))
        write(GEO_PARM_UNIT, *) '    x_name          = ', trim(nc_x_name(idx))
        write(GEO_PARM_UNIT, *) '    y_name          = ', trim(nc_y_name(idx))
        write(GEO_PARM_UNIT, *) '    lon_wrap_offset = ', nc_lon_wrap_offset(idx)
        write(GEO_PARM_UNIT, *) '    scale_factor    = ', nc_scale_factor(idx)
        write(GEO_PARM_UNIT, *) '    units           = ', trim(nc_units(idx))
        write(GEO_PARM_UNIT, *) '    fill_action     = ', trim(nc_fill_action(idx))
        if (nc_has_fill(idx)) &
            write(GEO_PARM_UNIT, *) '    fill_value     = ', nc_fill_value(idx)

    end subroutine read_netcdf_descriptor

    ! ========================================================================
    ! subroutine read_dtopo_netcdf_descriptor(iunit, idx, data_file)
    !
    ! Read the descriptor lines that follow the settings lines of a type-4
    ! (NetCDF) entry in dtopo.data, in this order, checking each key:
    !
    !   'dz'                 =: nc_var_name
    !   'lon'                =: nc_x_name
    !   'lat'                =: nc_y_name
    !   'time'               =: nc_time_name
    !   'm'                  =: nc_units        (None: no attribute)
    !   1.0                  =: nc_scale_factor
    !   'seconds'            =: nc_time_units   (None: no attribute)
    !   1.0                  =: nc_time_scale
    !   None                 =: nc_time_offset  (None: default t = 0 rule)
    !
    ! Parsed values are stored in the module-level dnc_* arrays at idx.  The
    ! entry's lon_wrap_offset is read with the settings lines.  The time axis
    ! itself is read from the file in read_dtopo_header; the y direction and
    ! the dimension order are detected from the file.
    ! ========================================================================
    subroutine read_dtopo_netcdf_descriptor(iunit, idx, data_file)

        use geoclaw_module, only: GEO_PARM_UNIT
        use utility_module, only: read_keyed_line, is_none

        implicit none

        integer, intent(in) :: iunit, idx
        character(len=*), intent(in) :: data_file

        character(len=4096) :: val

        call read_keyed_line(iunit, data_file, 'nc_var_name', val)
        read(val,*) dnc_var_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_x_name', val)
        read(val,*) dnc_x_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_y_name', val)
        read(val,*) dnc_y_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_time_name', val)
        read(val,*) dnc_time_name(idx)
        call read_keyed_line(iunit, data_file, 'nc_units', val)
        dnc_has_units(idx) = .not. is_none(val)
        if (dnc_has_units(idx)) read(val,*) dnc_units(idx)
        call read_keyed_line(iunit, data_file, 'nc_scale_factor', val)
        read(val,*) dnc_scale_factor(idx)
        call read_keyed_line(iunit, data_file, 'nc_time_units', val)
        dnc_has_time_units(idx) = .not. is_none(val)
        if (dnc_has_time_units(idx)) read(val,*) dnc_time_units(idx)
        call read_keyed_line(iunit, data_file, 'nc_time_scale', val)
        read(val,*) dnc_time_scale(idx)
        call read_keyed_line(iunit, data_file, 'nc_time_offset', val)
        dnc_has_time_offset(idx) = .not. is_none(val)
        if (dnc_has_time_offset(idx)) read(val,*) dnc_time_offset(idx)

        dnc_has_descriptor(idx) = .true.

        ! Log what was parsed
        write(GEO_PARM_UNIT, *) '  NetCDF descriptor for dtopo file ', idx, ':'
        write(GEO_PARM_UNIT, *) '    var_name        = ', trim(dnc_var_name(idx))
        write(GEO_PARM_UNIT, *) '    x_name          = ', trim(dnc_x_name(idx))
        write(GEO_PARM_UNIT, *) '    y_name          = ', trim(dnc_y_name(idx))
        write(GEO_PARM_UNIT, *) '    lon_wrap_offset = ', dnc_lon_wrap_offset(idx)
        write(GEO_PARM_UNIT, *) '    scale_factor    = ', dnc_scale_factor(idx)
        write(GEO_PARM_UNIT, *) '    time_name       = ', trim(dnc_time_name(idx))
        write(GEO_PARM_UNIT, *) '    time_units      = ', trim(dnc_time_units(idx))
        write(GEO_PARM_UNIT, *) '    time_scale      = ', dnc_time_scale(idx)
        if (dnc_has_time_offset(idx)) &
            write(GEO_PARM_UNIT, *) '    time_offset     = ', dnc_time_offset(idx)

    end subroutine read_dtopo_netcdf_descriptor

#ifdef NETCDF
    ! ========================================================================
    ! subroutine check_units_unchanged(nc_file, var_id, expected, has_expected,
    !                                  fname, data_file)
    !
    ! Stop if the 'units' attribute of var_id differs from the one Python
    ! resolved at make data (expected; has_expected false means "absent").
    ! Python derived a unit conversion from it, so a changed attribute means
    ! the conversion in the .data file is stale.  Fortran compares strings
    ! only; it never interprets a unit.
    ! ========================================================================
    subroutine check_units_unchanged(nc_file, var_id, expected, has_expected, &
                                     fname, data_file)
        use netcdf
        implicit none
        integer(kind=4), intent(in) :: nc_file, var_id
        character(len=*), intent(in) :: expected, fname, data_file
        logical, intent(in) :: has_expected

        integer(kind=4) :: alen, status
        character(len=256) :: found, var_name
        logical :: has_found
        integer :: k

        found = ''
        status = nf90_inquire_attribute(nc_file, var_id, 'units', len=alen)
        has_found = (status == nf90_noerr)
        if (has_found .and. alen > len(found)) then
            print *, 'ERROR: units attribute longer than 256 characters in'
            print *, '   ', trim(fname)
            stop 1
        end if
        if (has_found) then
            call check_netcdf_error(nf90_get_att(nc_file, var_id, 'units', &
                                                 found))
            do k = 1, len(found)
                if (found(k:k) == achar(0)) found(k:k) = ' '
            end do
        end if
        if ((has_found .neqv. has_expected) .or. (has_found .and. &
                trim(adjustl(found)) /= trim(adjustl(expected)))) then
            call check_netcdf_error(nf90_inquire_variable(nc_file, var_id, &
                                                          name=var_name))
            print *, 'ERROR: ', trim(fname)
            print *, '  changed since make data: units of ', trim(var_name), &
                ' are now ', trim(unit_text(has_found, found)), ', ', &
                trim(data_file), ' has ', trim(unit_text(has_expected, expected))
            print *, '  Regenerate ', trim(data_file), " with 'make data'."
            stop 1
        end if

    contains

        function unit_text(present_, text) result(out)
            logical, intent(in) :: present_
            character(len=*), intent(in) :: text
            character(len=258) :: out
            if (present_) then
                out = "'" // trim(adjustl(text)) // "'"
            else
                out = '(none)'
            end if
        end function unit_text

    end subroutine check_units_unchanged

    subroutine get_dim_info(nc_file, ndims, x_dim_id, x_dim_name, mx, &
        y_dim_id, y_dim_name, my)
        use netcdf
        implicit none
        integer, intent(in) :: nc_file, ndims
        integer, intent(out) :: x_dim_id, y_dim_id, mx, my
        character (len = *), intent(out) :: x_dim_name, y_dim_name
        integer :: m_tmp, n
        character(20) :: dim_name_tmp

        ! get indices to start at for reading netcdf within domain
        do n=1, ndims
            call check_netcdf_error(nf90_inquire_dimension(nc_file, &
                n, dim_name_tmp, m_tmp))
            if (ANY((/ 'LON      ','LONGITUDE','X        ' /) == Upper(dim_name_tmp))) then
                x_dim_name = dim_name_tmp
                mx = m_tmp
                x_dim_id = n
            else if (ANY((/ 'LAT     ','LATITUDE','Y       ' /) == Upper(dim_name_tmp))) then
                y_dim_name = dim_name_tmp
                my = m_tmp
                y_dim_id = n
            end if
        end do
    end subroutine get_dim_info
#endif

    function Upper(s1)  RESULT (s2)
        CHARACTER(*)       :: s1
        CHARACTER(LEN(s1)) :: s2
        CHARACTER          :: ch
        INTEGER,PARAMETER  :: DUC = ICHAR('A') - ICHAR('a')
        INTEGER            :: i

        DO i = 1,LEN(s1)
        ch = s1(i:i)
        IF (ch >= 'a'.AND.ch <= 'z') ch = CHAR(ICHAR(ch)+DUC)
        s2(i:i) = ch
        END DO
    END function Upper

end module topo_module
