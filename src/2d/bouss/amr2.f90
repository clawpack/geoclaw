!
!  Use adaptive mesh refinement to solve the hyperbolic 2-d equation:
!
!              u  +  f(u)    + g(u)   = 0
!               t         x        y
!
! or the more general non-conservation law form:
!              u  +  A u     + B u    = 0
!               t         x        y
!
!  using the wave propagation method as in CLAWPACK in combination
!  with the locally uniform embedded grids of AMR.
!
!  Estimate error with Richardson extrap. (in errest.f)
!  + gradient checking (in errsp.f).  Initial conditions set
!  in (qinit.f), b.c.'s in (physbd.f).
!
!  Specify rectangular domain from
!           (xlower,ylower) to (xupper,yupper).
!
!
! =========================================================================
!
!  This software is made available for research and instructional use only.
!  You may copy and use this software without charge for these non-commercial
!  purposes, provided that the copyright notice and associated text is
!  reproduced on all copies.  For all other uses (including distribution of
!  modified versions), please contact the author at the address given below.
!
!  *** This software is made available "as is" without any assurance that it
!  *** will work for your purposes.  The software may in fact have defects, so
!  *** use the software at your own risk.
!
!  --------------------------------------
!    AMRCLAW Version 5.0,  2012
!    Homepage: http://www.clawpack.org
!  --------------------------------------
!
!   Authors:
!
!             Marsha J. Berger
!             Courant Institute of Mathematical Sciences
!             New York University
!             251 Mercer St.
!             New York, NY 10012
!             berger@cims.nyu.edu
!
!             Randall J. LeVeque
!             Applied Mathematics
!             Box 352420
!             University of Washington,
!             Seattle, WA 98195-2420
!             rjl@uw.edu
!
! =========================================================================
program amr2

    use amr_module, only: dbugunit, parmunit, outunit, inunit, matunit
    use amr_module, only: mxnest, rinfinity, iinfinity
    use amr_module, only: xupper, yupper, xlower, ylower
    use amr_module, only: hxposs, hyposs, intratx, intraty, kratio
    use amr_module, only: cfl, cflv1, cflmax, evol

    use amr_module, only: checkpt_style, checkpt_interval, tchk, nchkpt
    use amr_module, only: rstfile

    use amr_module, only: max1d, maxvar, maxlv

    use amr_module, only: method, mthlim, use_fwaves, numgrids
    use amr_module, only: nghost, mwaves, mcapa, auxtype
    use amr_module, only: tol, tolsp, flag_richardson, flag_gradient

    use amr_module, only: nghost, mthbc
    use amr_module, only: xperdom, yperdom, spheredom

    use amr_module, only: nstop, nout, iout, tfinal, tout, output_style
    use amr_module, only: output_format, printout, verbosity_regrid
    use amr_module, only: output_q_components, output_aux_components
    use amr_module, only: output_aux_onlyonce, matlabu

    use amr_module, only: lfine, lentot, iregridcount, avenumgrids
    use amr_module, only: tvoll, tvollCPU, rvoll, rvol, mstart, possk, ibuff
    use amr_module, only: timeRegridding,timeUpdating, timeValout
    use amr_module, only: timeBound,timeStepgrid, timeFlagger,timeBufnst
    use amr_module, only: timeLinSolve, timeLinSolveCPU
    use amr_module, only: timePrepBuild, timePrepBuildCPU
    use amr_module, only: timeBoundCPU,timeStepGridCPU,timeRegriddingCPU
    use amr_module, only: timeValoutCPU,timeTick,timeTickCPU
    use amr_module, only: timelinedecomp
    use amr_module, only: timeCompress
    use amr_module, only: maxLineLen, maxLineLevel
    use bouss_gmres_module, only: gmres_orth, gmres_nreorth, cgs_reorth_tol,   &
                                  doubleCheck, gmres_ncheckfail,               &
                                  gmres_max_est_err, gmres_max_true_resid,     &
                                  gmres_use_guess, gmres_nguess, gmres_nguess_bad, &
                                  gmres_nguess_good,                           &
                                  gmres_sum_guess_ratio, gmres_max_guess_ratio, &
                                  gmres_t_pc, gmres_t_mv, gmres_t_orth,        &
                                  gmres_nsolve_k, gmres_iters_k, gmres_sum_ratio_k
    use bouss_tridiag_module, only: linecache_nreuse, linecache_nrebuild
    use amr_module, only: kcheck, iorder, lendim, lenmax, memsize

    use amr_module, only: dprint, eprint, edebug, gprint, nprint, pprint
    use amr_module, only: rprint, sprint, tprint, uprint

    use amr_module, only: t0, tstart_thisrun
    use amr_module, only: tick_clock_start, tick_cpu_start
    !! for pardiso initializations
#ifdef HAVE_PARDISO
    use bouss_module, only: pt,maxfct,mnum,mtype,phase,nn,ddum,idum
    use bouss_module, only: nrhs,iparm,msglvl,error,dparm
#endif
    use bouss_module, only: isolver, minLevelBouss, maxLevelBouss
    use bouss_module, only: itcount, numTimes


    ! Data modules
    use geoclaw_module, only: set_geo
    use topo_module, only: read_topo_settings, read_dtopo_settings
    use qinit_module, only: set_qinit
    use refinement_module, only: set_refinement
    use met_forcing_module, only: set_storm
    use friction_module, only: setup_variable_friction
    use gauges_module, only: set_gauges, num_gauges
    use regions_module, only: set_regions
    use fgmax_module, only: set_fgmax, FG_num_fgrids
    use fgout_module, only: set_fgout
    use multilayer_module, only: set_multilayer
    use adjoint_module, only: read_adjoint_data
    use bouss_module, only: set_bouss

#ifdef HAVE_PETSC
    !petsc libs and include
    use petscksp
#include <petsc/finclude/petscksp.h>
#endif

    implicit none

    ! Local variables
    integer :: i, iaux, mw, level
    integer :: ierr
    integer :: ndim, nvar, naux, mcapa1, mindim, dimensional_split
    integer :: nstart, nsteps, nv1, nx, ny, lentotsave, num_gauge_SAVE
    integer :: omp_get_max_threads, maxthreads
    real(kind=8) :: time, ratmet, cut, dtinit, dt_max
    logical :: vtime, rest, output_t0    

    ! Timing variables
    integer(kind=8) :: clock_start, clock_finish, clock_rate, ttotal, count_max
    real(kind=8) :: ttotalcpu
    integer(kind=8) :: tick_clock_finish
    integer, parameter :: timing_unit = 48
    character(len=512) :: timing_line, timing_substr
    character(len=*), parameter :: timing_base_name = "timing."
    character(len=*), parameter :: timing_header_format =                      &
                                                  "(' wall time (', i2,')," // &
                                                  " CPU time (', i2,'), "   // &
                                                  "cells updated (', i2,'),')"

    ! Common block variables
    real(kind=8) :: dxmin, dymin

    common /comfine/ dxmin,dymin

    character(len=364) :: format_string
    character(len=*), parameter :: clawfile = 'claw.data'
    character(len=*), parameter :: amrfile = 'amr.data'
    character(len=*), parameter :: outfile = 'fort.amr'
    character(len=*), parameter :: dbugfile = 'fort.debug'
    character(len=*), parameter :: matfile = 'fort.nplot'
    character(len=*), parameter :: parmfile = 'fort.parameters'

#ifdef HAVE_PETSC
!   needs to be very first line in main
      call PetscInitialize(ierr)
      CHKERRA(ierr);
#endif

    ! Open parameter and debug files
    open(dbugunit,file=dbugfile,status='unknown',form='formatted')
    open(parmunit,file=parmfile,status='unknown',form='formatted')

    maxthreads = 1    !! default, if no openmp

    ! Open AMRClaw primary parameter file
    call opendatafile(inunit,clawfile)

    ! Number of space dimensions, not really a parameter but we read it in and
    ! check to make sure everyone is on the same page. 
    read(inunit,"(i1)") ndim  
    if (ndim /= 2) then
        print *,'Error ***   ndim = 2 is required,  ndim = ',ndim
        print *,'*** Are you sure input has been converted'
        print *,'*** to Clawpack 5.x form?'
        stop
    endif
          
    ! Domain variables
    read(inunit,*) xlower, ylower
    read(inunit,*) xupper, yupper
    read(inunit,*) nx, ny
    read(inunit,*) nvar    ! meqn
    read(inunit,*) mwaves
    read(inunit,*) naux
    read(inunit,*) t0

    ! ==========================================================================
    ! Output Options
    ! Output style
    read(inunit,*) output_style
    if (output_style == 1) then
        read(inunit,*) nout
        read(inunit,*) tfinal
        read(inunit,*) output_t0

        iout = 0
    else if (output_style == 2) then
        read(inunit,*) nout
        allocate(tout(nout))
        read(inunit,*) (tout(i), i=1,nout)
        output_t0 = (abs(tout(1) - t0) < 1e-15)
        ! Move output times down one index
        if (output_t0) then
            nout = nout - 1
            do i=1,nout
                tout(i) = tout(i+1)
            enddo
        endif
        iout = 0
        tfinal = tout(nout)
    else if (output_style == 3) then
        read(inunit,*) iout
        read(inunit,*) nstop
        read(inunit,*) output_t0
        nout = 0
        tfinal = rinfinity
    else
        stop "Error ***   Invalid output style."
    endif

    ! Error checking
    if ((output_style == 1) .and. (nout > 0)) then
        allocate(tout(nout))
        do i=1,nout
            tout(i) = t0 + i * (tfinal - t0) / real(nout,kind=8)
        enddo
    endif

    ! What and how to output
    read(inunit,*) output_format
    allocate(output_q_components(nvar))
    read(inunit,*) (output_q_components(i),i=1,nvar)
    if (naux > 0) then
        allocate(output_aux_components(naux))
        read(inunit,*) (output_aux_components(i),i=1,naux)
        read(inunit,*) output_aux_onlyonce
    endif
    ! ==========================================================================

    ! ==========================================================================
    !  Algorithm parameters

    read(inunit,*) possk(1)   ! dt_initial
    read(inunit,*) dt_max     ! largest allowable dt
    read(inunit,*) cflv1      ! cfl_max
    read(inunit,*) cfl        ! clf_desired
    read(inunit,*) nv1        ! steps_max
      
    if (output_style /= 3) then
        nstop = nv1
    endif

    read(inunit,*) vtime      ! dt_variable
    if (vtime) then
        method(1) = 2
    else
        method(1) = 1
    endif

    read(inunit,*) method(2)  ! order
    iorder = method(2)
    read(inunit,*) method(3)  ! order_trans

    read(inunit,*) dimensional_split
    if (dimensional_split > 0) then
        print *, '*** ERROR ***  dimensional_split = ', dimensional_split
        print *, ' dimensional splitting not supported in amrclaw'
        stop
    endif

    read(inunit,*) method(4)   ! verbosity
    read(inunit,*) method(5)   ! src_split
    read(inunit,*) mcapa1
    
    read(inunit,*) use_fwaves
    allocate(mthlim(mwaves))
    read(inunit,*) (mthlim(mw), mw=1,mwaves)

    ! Boundary conditions
    read(inunit,*) nghost
    read(inunit,*) mthbc(1),mthbc(3)
    read(inunit,*) mthbc(2),mthbc(4)

    ! 1 = left, 2 = right 3 = bottom 4 = top boundary
    xperdom = (mthbc(1) == 2 .and. mthbc(2) == 2)
    yperdom =  (mthbc(3) == 2 .and. mthbc(4) == 2)
    spheredom =  (mthbc(3) == 5 .and. mthbc(4) == 5)

    if ((mthbc(1).eq.2 .and. mthbc(2).ne.2) .or. &
        (mthbc(2).eq.2 .and. mthbc(1).ne.2)) then
        
        print *, '*** ERROR ***  periodic boundary conditions: '
        print *, '  mthbc(1) and mthbc(2) must BOTH be set to 2'
        stop
    endif

    if ((mthbc(3).eq.2 .and. mthbc(4).ne.2) .or. &
        (mthbc(4).eq.2 .and. mthbc(3).ne.2)) then

        print *, '*** ERROR ***  periodic boundary conditions: '
        print *, '  mthbc(3) and mthbc(4) must BOTH be set to 2'
        stop
    endif

    if ((mthbc(3).eq.5 .and. mthbc(4).ne.5) .or. &
        (mthbc(4).eq.5 .and. mthbc(3).ne.5)) then
    
        print *, '*** ERROR ***  sphere bcs at top and bottom: '
        print *, '  mthbc(3) and mthbc(4) must BOTH be set to 5'
        stop
    endif

    if (spheredom .and. .not. xperdom) then

        print *,'*** ERROR ***  sphere bcs at top and bottom: '
        print *,'must go with periodic bcs at left and right  '
        stop
    endif

    ! ==========================================================================
    !  Restart and Checkpointing

    read(inunit,*) rest
    read(inunit,*) rstfile

    read(inunit,*) checkpt_style

    ! default value unless set by checkpt_style==3:
    checkpt_interval = iinfinity 

    if (abs(checkpt_style) == 2) then
        read(inunit,*) nchkpt
        allocate(tchk(nchkpt))
        read(inunit,*) (tchk(i), i=1,nchkpt)

    else if (abs(checkpt_style) == 3) then
        ! Checkpoint every checkpt_interval steps on coarse grid
        read(inunit,*) checkpt_interval
    endif

    close(inunit)

    ! ==========================================================================
    !  Refinement Control
    call opendatafile(inunit, amrfile)

    read(inunit,*) memsize  ! initialsize of alloc array
    read(inunit,*) max1d  ! max size of each grid patch

    read(inunit,*) mxnest
    if (mxnest <= 0) then
        stop 'Error ***   mxnest (amrlevels_max) <= 0 not allowed'
    endif
          
    if (mxnest > maxlv) then
        stop 'Error ***   mxnest > max. allowable levels (maxlv) in common'
    endif
      
    ! Anisotropic refinement always allowed in 5.x:
    read(inunit,*) (intratx(i),i=1,max(1,mxnest-1))
    read(inunit,*) (intraty(i),i=1,max(1,mxnest-1))
    read(inunit,*) (kratio(i), i=1,max(1,mxnest-1))
    read(inunit,*)

    do i=1,mxnest-1
        if ((intratx(i) > max1d) .or. (intraty(i) > max1d)) then 
            print *, ""
            format_string = "(' *** Error: Refinement ratios must be no " // &
                            "larger than max1d = ',i5,/,'     (set max1d" // &
                            " in amr_module.f90)')"
            print format_string, max1d
            stop
        endif
    enddo

    if (naux > 0) then
        allocate(auxtype(naux))
        read(inunit,*) (auxtype(iaux), iaux=1,naux)
    endif
    read(inunit,*)
              
    read(inunit,*) flag_richardson
    read(inunit,*) tol            ! for richardson
    read(inunit,*) flag_gradient
    read(inunit,*) tolsp          ! for gradient
    read(inunit,*) kcheck
    read(inunit,*) ibuff
    read(inunit,*) cut
    read(inunit,*) verbosity_regrid

    ! read verbose/debugging flags
    read(inunit,*) dprint
    read(inunit,*) eprint
    read(inunit,*) edebug
    read(inunit,*) gprint
    read(inunit,*) nprint
    read(inunit,*) pprint
    read(inunit,*) rprint
    read(inunit,*) sprint
    read(inunit,*) tprint
    read(inunit,*) uprint

    close(inunit)
    ! Finished with reading in parameters
    ! ==========================================================================

    ! Look for capacity function via auxtypes:
    mcapa = 0
    do iaux = 1, naux
        if (auxtype(iaux) == "capacity") then
            if (mcapa /= 0) then
                print *, " only 1 capacity allowed"
                stop
            else
                mcapa = iaux
            endif
        endif

        ! Change to Version 4.1 terminology:
        if (auxtype(iaux) == "leftface") auxtype(iaux) = "xleft"
        if (auxtype(iaux) == "bottomface") auxtype(iaux) = "yleft"
        if (.not. (auxtype(iaux) .eq."xleft" .or. &
                   auxtype(iaux) .eq. "yleft".or. &
                   auxtype(iaux) .eq. "capacity".or. &
                   auxtype(iaux) .eq. "center"))  then
            print *," unknown type for auxiliary variables"
            print *," use  xleft/yleft/center/capacity"
            stop
        endif
    enddo

    ! Error checking of input data
    if (mcapa /= mcapa1) then
        stop 'Error ***  mcapa does not agree with auxtype'
    endif
    if (nvar > maxvar) then
        stop 'Error ***   nvar > maxvar in common'
    endif
    if (2*nghost > min(nx,ny) .and. ny /= 1) then
        mindim = 2 * nghost
        print *, 'Error ***   need finer domain >', mindim, ' cells'
        stop
    endif
    if (mcapa > naux) then     
        stop 'Error ***   mcapa > naux in input file'
    endif

    if (.not. vtime .and. nout /= 0) then
        print *,        ' cannot specify output times with fixed dt'
        stop
    endif


    ! Write out parameters
    write(parmunit,*) ' '
    write(parmunit,*) 'Running amrclaw with parameter values:'
    write(parmunit,*) ' '


    print *, ' '
    print *, 'Running amrclaw ...  '
    print *, ' '

    hxposs(1) = (xupper - xlower) / nx
    hyposs(1) = (yupper - ylower) / ny

    ! initialize frame number for output.  
    ! Note: might be reset in restrt if this is a restart
    if (output_t0) then
        matlabu   = 0
    else 
        matlabu = 1
    endif

        ! Call user routine to set up problem parameters:
        call setprob()

    if (rest) then

        open(outunit, file=outfile, status='unknown', position='append', &
                      form='formatted')

        ! moved upt before restrt or won't properly initialize 
        call set_fgmax()   

        ! need these before set-gauges so num_out_vars set right for gauges
        call set_geo()                    ! sets basic parameters g and coord system
        call set_multilayer()             ! Set multilayer SWE parameters

        ! Set gauge output, note that restrt might reset x,y for lagrangian:
        call set_gauges(rest, nvar, naux) ! Set gauge output

        call restrt(nsteps,time,nvar,naux)

        nstart  = nsteps
        tstart_thisrun = time
        print *, ' '
        print *, 'Restarting from previous run'
        print *, '   at time = ',time
        print *, ' '

        ! Non-user defined setup routine
        call set_refinement()             ! sets refinement control parameters
        call read_dtopo_settings()        ! specifies file with dtopo from earthquake
        call read_topo_settings(rest)     ! specifies topography (bathymetry) files
        call set_qinit()                  ! specifies file with dh if this used instead
        call set_fgout(rest,nvar)         ! Fixed grid settings
        call setup_variable_friction()    ! Variable friction parameter
        call set_storm()                  ! Set storm parameters
        call set_regions()                ! Set refinement regions
        call read_adjoint_data()          ! Read adjoint solution
        call set_bouss(rest,time,naux)    ! Set Boussinesq parameters
        ! turn off initial stuff with SWE if a restart run

    else

        ! Create new timing file
        open(unit=timing_unit, file=timing_base_name//"csv",                &
             form='formatted', status='unknown', action='write')
        ! Construct header string
        timing_line = 'output_time,total_wall_time,total_cpu_time,'
        timing_substr = ""
        do level=1, mxnest
            write(timing_substr, timing_header_format) level, level, level
            timing_line = trim(timing_line) // trim(timing_substr)
        end do
        write(timing_unit, "(a)") timing_line
        close(timing_unit)

        open(outunit, file=outfile, status='unknown', form='formatted')

        tstart_thisrun = t0


        ! Non-user defined setup routine
        call set_geo()                    ! sets basic parameters g and coord system
        call set_refinement()             ! sets refinement control parameters
        call read_dtopo_settings()        ! specifies file with dtopo from earthquake
        call read_topo_settings(rest)     ! specifies topography (bathymetry) files
        call set_qinit()                  ! specifies file with dh if this used instead

        call set_fgout(rest,nvar)         ! Fixed grid settings
        call setup_variable_friction()    ! Variable friction parameter
        call set_multilayer()             ! Set multilayer SWE parameters
        call set_storm()                  ! Set storm parameters
        call set_regions()                ! Set refinement regions
        call set_gauges(rest, nvar, naux) ! Set gauge output
        call set_fgmax()
        call read_adjoint_data()          ! Read adjoint solution
        call set_bouss(rest,time,naux)    ! Set Boussinesq parameters

        cflmax = 0.d0   ! otherwise use previously heckpointed val

        lentot = 0
        lenmax = 0
        lendim = 0
        rvol   = 0.0d0
        do i   = 1, mxnest
            rvoll(i) = 0.0d0
        enddo
        evol = 0.0d0
        call stst1()


        ! changed 4/24/09: store dxmin,dymin for setaux before
        ! grids are made, in order to average up from finest grid.
        dxmin = hxposs(mxnest)
        dymin = hyposs(mxnest)

        call domain(nvar,vtime,nx,ny,naux,t0)

        ! Hold off on gauges until grids are set. 
        ! The fake call to advance at the very first timestep 
        ! looks at the gauge array but it is not yet built
        num_gauge_SAVE = num_gauges
        num_gauges = 0
        call setgrd(nvar,cut,naux,dtinit,t0)
        num_gauges = num_gauge_SAVE

! commented out to match 4-x version
!!$        if (possk(1) .gt. dtinit*cflv1/cfl .and. vtime) then
!!$            ! initial time step was too large. reset to dt from setgrd
!!$            print *, "*** Initial time step reset for desired cfl"
!!$            possk(1) = dtinit
!!$            do i = 2, mxnest-1
!!$                possk(i) = possk(i-1)*kratio(i-1)
!!$            end do
!!$        endif

        time = t0
        nstart = 0
    endif


    write(parmunit,*) ' '
    write(parmunit,*) '--------------------------------------------'
    write(parmunit,*) ' '
    write(parmunit,*) '   rest = ', rest, '   (restart?)'
    write(parmunit,*) '   start time = ',time
    write(parmunit,*) ' '

!$   maxthreads = omp_get_max_threads() 
     write(outunit,*)" max threads set to ",maxthreads
     print *," max threads set to ",maxthreads
    
    !
    !  print out program parameters for this run
    !
    format_string = "(/' amrclaw parameters:',//," // &
                      "' error tol            ',e12.5,/," // &
                      "' spatial error tol    ',e12.5,/," // &
                      "' order of integrator     ',i9,/," // &
                      "' error checking interval ',i9,/," // &
                      "' buffer zone size        ',i9,/," // &
                      "' nghost                  ',i9,/," // &
                      "' volume ratio cutoff  ',e12.5,/," // &
                      "' max. refinement level   ',i9,/," // &
                      "' user sub. calling times ',i9,/," // &
                      "' cfl # (if var. delt) ',e12.5,/)"
    write(outunit,format_string) tol,tolsp,iorder,kcheck,ibuff,nghost,cut, &
                                 mxnest,checkpt_interval,cfl
    format_string = "(' xupper(upper corner) ',e12.5,/," // &
                     "' yupper(upper corner) ',e12.5,/," // &
                     "' xlower(lower corner) ',e12.5,/," // &
                     "' ylower(lower corner) ',e12.5,/," // &
                     "' nx = no. cells in x dir.',i9,/," // &
                     "' ny = no. cells in y dir.',i9,/," // &
                     "' refinement ratios       ',6i5,/,/)"
    write(outunit,format_string) xupper,yupper,xlower,ylower,nx,ny
    write(outunit,"(' refinement ratios:       ',6i5,/)"  ) &
                                                        (intratx(i),i=1,mxnest)
    write(outunit,"(' refinement ratios:       ',6i5,/)"  ) &
                                                        (intraty(i),i=1,mxnest)
    write(outunit,"(' no. auxiliary vars.     ',i9)") naux
    write(outunit,"('       var ',i5,' of type ', a10)") &
                                                (iaux,auxtype(iaux),iaux=1,naux)
    if (mcapa > 0) write(outunit,"(' capacity fn. is aux. var',i9)") mcapa

    print *, ' '
    print *, 'Done reading data, starting computation ...  '
    print *, ' '

    ! initialize timers before calling valout:
    call system_clock(tick_clock_start, clock_rate)
    call cpu_time(tick_cpu_start)

    !printout = .true.
    printout = .false.
    call outtre (mstart,printout,nvar,naux)
    write(outunit,*) "  original total mass ..."
    call conck(1,nvar,naux,time,rest)
    if (output_t0) then
        call valout(1,lfine,time,nvar,naux)
    endif
    close(parmunit)


 

    ! --------------------------------------------------------
    !  Tick is the main routine which drives the computation:
    ! --------------------------------------------------------
    call tick(nvar,cut,nstart,vtime,time,naux,t0,rest,dt_max)
    ! --------------------------------------------------------

    ! Done with computation, cleanup:

    ! close pardiso
    if (isolver .eq. 2) then
#ifdef HAVE_PARDISO
      phase = -1  ! release internal memory
      do level = 1, mxnest
         if (level .le. maxLevelBouss .and. level .ge. minLevelBouss)    &
         CALL pardiso (pt(1,level),maxfct,mnum,mtype,phase,nn,ddum,idum, &
                       idum,idum,nrhs,iparm,msglvl,ddum,ddum,error,dparm)
      end do
#endif
    endif


    ! Print out the fgmax files
    if (FG_num_fgrids > 0) call fgmax_finalize()
    
    write(*,"('See fort.amr for more info on this run and memory usage')")

    ! call system_clock to get clock_finish and count_max for debug output:
    call system_clock(clock_finish,clock_rate,count_max)
    
    !output timing data
    open(timing_unit, file=timing_base_name//"txt", status='unknown',       &
         form='formatted')
    write(*,*)
    write(timing_unit,*)
    format_string="('============================== Timing Data ==============================')"
    write(timing_unit,format_string)
    write(*,format_string)

    write(*,*)
    write(timing_unit,*)
    
    !Integration time
    format_string="('Integration Time (stepgrid + BC + implicit solve + overhead)')"
    write(timing_unit,format_string)
    write(*,format_string)
    
    !Advanc time
    format_string="('Level           Wall Time (seconds)    CPU Time (seconds)   Total Cell Updates')"
    write(timing_unit,format_string)
    write(*,format_string)

    ! level counters are cumulative after restart, so initialize sums to zero 
    ! even after restart to sum up time over all levels
    ttotalcpu=0.d0
    ttotal=0
      
    do level=1,mxnest
        format_string="(i3,'           ',1f15.3,'        ',1f15.3,'    ', e17.3)"
        write(timing_unit,format_string) level, &
             real(tvoll(level),kind=8) / real(clock_rate,kind=8), tvollCPU(level), rvoll(level)
        write(*,format_string) level, &
             real(tvoll(level),kind=8) / real(clock_rate,kind=8), tvollCPU(level), rvoll(level)
        ttotalcpu=ttotalcpu+tvollCPU(level)
        ttotal=ttotal+tvoll(level)
    end do
    
    format_string="('total         ',1f15.3,'        ',1f15.3,'    ', e17.3)"
    write(timing_unit,format_string) &
             real(ttotal,kind=8) / real(clock_rate,kind=8), ttotalCPU, rvol
    write(*,format_string) &
             real(ttotal,kind=8) / real(clock_rate,kind=8), ttotalCPU, rvol
    
    write(*,*)
    write(timing_unit,*)
    
    
    format_string="('All levels:')"
    write(*,format_string)
    write(timing_unit,format_string)
    
    !stepgrid
    format_string="('Stepgrid      ',1f15.3,'        ',1f15.3,'    ',e17.3)"
    write(timing_unit,format_string) &
         real(timeStepgrid,kind=8) / real(clock_rate,kind=8), timeStepgridCPU
    write(*,format_string) &
         real(timeStepgrid,kind=8) / real(clock_rate,kind=8), timeStepgridCPU

    !Linear Solve
    !format_string="('linear solve  ',1f15.3,'        ',1f15.3,'    ',e17.3)"
    format_string="('Linear solve  ',1f15.3,'        ',1f15.3)"
    write(timing_unit,format_string) &
         real(timeLinSolve,kind=8) / real(clock_rate,kind=8), timeLinSolveCPU
    write(*,format_string) &
         real(timeLinSolve,kind=8) / real(clock_rate,kind=8), timeLinSolveCPU

    ! of which: serial line-decomposition rebuild (isolver=1 / OpenMP GMRES)
    format_string="('  line-decomp ',1f15.3)"
    write(timing_unit,format_string) real(timeLineDecomp,kind=8)/real(clock_rate,kind=8)
    write(*,format_string) real(timeLineDecomp,kind=8)/real(clock_rate,kind=8)

    !preparing/building for Linear Solver
    format_string="('Prep/Build    ',1f15.3,'        ',1f15.3)"
    write(timing_unit,format_string) &
         real(timePrepBuild,kind=8) / real(clock_rate,kind=8), timePrepBuildCPU
    write(*,format_string) &
         real(timePrepBuild,kind=8) / real(clock_rate,kind=8), timePrepBuildCPU

    ! of which: serial compressOut pass
    format_string="('  compressOut ',1f15.3)"
    write(timing_unit,format_string) real(timeCompress,kind=8)/real(clock_rate,kind=8)
    write(*,format_string) real(timeCompress,kind=8)/real(clock_rate,kind=8)
    
    !bound
    format_string="('BC/ghost cells',1f15.3,'        ',1f15.3)"
    write(timing_unit,format_string) &
         real(timeBound,kind=8) / real(clock_rate,kind=8), timeBoundCPU
    write(*,format_string) &
         real(timeBound,kind=8) / real(clock_rate,kind=8), timeBoundCPU
    
    !regridding time
    format_string="('Regridding    ',1f15.3,'        ',1f15.3,'  ')"
    write(timing_unit,format_string) &
            real(timeRegridding,kind=8) / real(clock_rate,kind=8), timeRegriddingCPU
    write(*,format_string) &
            real(timeRegridding,kind=8) / real(clock_rate,kind=8), timeRegriddingCPU
    
    !output time
    format_string="('Output (valout)',1f14.3,'        ',1f15.3,'  ')"
    write(timing_unit,format_string) &
            real(timeValout,kind=8) / real(clock_rate,kind=8), timeValoutCPU
    write(*,format_string) &
            real(timeValout,kind=8) / real(clock_rate,kind=8), timeValoutCPU
    
    write(*,*)
    write(timing_unit,*)
    
    !Total Time
    format_string="('Total time:   ',1f15.3,'        ',1f15.3,'  ')"

    write(*,format_string) real(timeTick,kind=8)/real(clock_rate,kind=8), &
            timeTickCPU
    write(timing_unit,format_string) real(timeTick,kind=8)/real(clock_rate,kind=8), &
            timeTickCPU

    write(*,*)
    write(timing_unit,*)
    if (isolver .eq. 1) then
       write(*,*)"Linear solver is stand-along GMRES, isolver = 1"
    else if (isolver .eq. 3) then
       write(*,*)"Linear solver is PETSc, isolver = 3"
    endif

    if (isolver .eq. 3 .or. isolver .eq. 1) then
       write(*,*)"Linear solver was called on this level:    Num Times  Avg Num Iters"
       write(timing_unit,*)"Linear solver was called on this level:    Num Times  Avg Num Iters"
       do level = 1, mxnest
         if (numTimes(level) .gt. 0) then
           write(*,989) level, numTimes(level), real(itcount(level))/real(numTimes(level))
           write(timing_unit,989) level, numTimes(level), real(itcount(level))/real(numTimes(level))
 989       format(27x, i10,4x,i10,3x,f10.2)
         else
           exit
         endif
       end do
    endif

    if (isolver .eq. 1) then
       write(*,991) maxLineLen, maxLineLevel
       write(timing_unit,991) maxLineLen, maxLineLevel
 991   format(' Longest tridiagonal line over run: ',i10,' cells (level ',i3,')')
       write(*,994) linecache_nrebuild, linecache_nreuse
       write(timing_unit,994) linecache_nrebuild, linecache_nreuse
 994   format(' Line decompositions: rebuilt ',i8,'  reused (values refreshed) ',i8)
       write(*,992) gmres_orth, gmres_nreorth, cgs_reorth_tol
       write(timing_unit,992) gmres_orth, gmres_nreorth, cgs_reorth_tol
 992   format(' GMRES orthogonalization mode ',i1,                        &
              ' (1 MGS omp, 2 MGS serial, 3 CGS); re-orthogonalizations: ',i8, &
              '  (CGS threshold ',es8.1,')')
       if (doubleCheck) then
          write(*,993) gmres_ncheckfail, gmres_max_est_err, gmres_max_true_resid
          write(timing_unit,993) gmres_ncheckfail, gmres_max_est_err, gmres_max_true_resid
 993      format(' GMRES doubleCheck: failed verifications ',i6,          &
                 '  max |est - true| rel resid ',es9.2,                    &
                 '  max true rel resid ',es9.2)
       endif
       write(*,996) gmres_t_pc, gmres_t_mv, gmres_t_orth
       write(timing_unit,996) gmres_t_pc, gmres_t_mv, gmres_t_orth
 996   format(' GMRES phases (wall s): preconditioner ',f10.3,            &
              '  matvec ',f10.3,'  orthogonalization ',f10.3)
       if (gmres_use_guess) then
          write(*,995) gmres_nguess,                                      &
                       gmres_sum_guess_ratio/dble(max(gmres_nguess,1_8)), &
                       gmres_nguess_good, gmres_nguess_bad
          write(timing_unit,995) gmres_nguess,                            &
                       gmres_sum_guess_ratio/dble(max(gmres_nguess,1_8)), &
                       gmres_nguess_good, gmres_nguess_bad
 995      format(' GMRES initial guess from q(4:5): ',i8,' solves,',      &
                 '  mean effective ||b - A x0||/||b|| ',es9.2,            &
                 '  (below 0.1 in ',i8,';  worse than zero, replaced by 0: ',i8,')')
       endif
       ! solves by kind: 1 = first solve of a step on a coarse level (guess =
       ! previous step's second solve, same time level), 2 = second solve on a
       ! coarse level (guess = this step's first solve), 3 = finest level
       write(*,997)
       write(timing_unit,997)
 997   format(' GMRES solves by kind (1 coarse-level 1st solve, 2 coarse-level', &
              ' 2nd solve, 3 finest level):',/,                                 &
              '      kind      solves   avg iters   mean effective ||b - A x0||/||b||')
       do i = 1, 3
          if (gmres_nsolve_k(i) > 0) then
             write(*,998) i, gmres_nsolve_k(i),                                 &
                   dble(gmres_iters_k(i))/dble(gmres_nsolve_k(i)),              &
                   gmres_sum_ratio_k(i)/dble(gmres_nsolve_k(i))
             write(timing_unit,998) i, gmres_nsolve_k(i),                       &
                   dble(gmres_iters_k(i))/dble(gmres_nsolve_k(i)),              &
                   gmres_sum_ratio_k(i)/dble(gmres_nsolve_k(i))
          endif
       end do
 998   format(6x,i4,2x,i10,2x,f10.2,8x,es9.2)
    endif

    write(*,*)
    write(timing_unit,*)
    format_string="('OpenMP is using',i3,' thread(s)')"
    write(timing_unit,format_string) maxthreads
    write(*,format_string) maxthreads    
    
    write(*,*)
    write(timing_unit,*)
    
    
    write(*,"('Note: The CPU times are summed over all threads.')")
    write(timing_unit,"('Note: The CPU times are summed over all threads.')")
    write(*,"('      Total time includes more than the subroutines listed above')")
    write(timing_unit,"('      Total time includes more than the subroutines listed above')")
    if (rest) then
      write(*,"('      Times for restart runs are cumulative')")
      write(timing_unit,"('      Times for restart runs are cumulative')")
    endif

    write(*, "('Note: timings are also recorded for each output step')")
    write(*, "('      in the file timing.csv.')")
    write(timing_unit, "('Note: timings are also recorded for each output step')")
    write(timing_unit, "('      in the file timing.csv.')")
    

    write(*,*)
    write(timing_unit,*)

    ! output clock_rate etc. useful in debugging or if negative time reported

    format_string="('clock_rate = ',i10, ' per second,  count_max = ',i23)"
    !write(*,format_string) clock_rate, count_max
    write(timing_unit,format_string) clock_rate, count_max

    format_string="('clock_start = ',i20, ',  clock_finish = ',i20)"
    !write(*,format_string) tick_clock_start, clock_finish
    write(timing_unit,format_string) tick_clock_start, clock_finish

    format_string="('=========================================================================')"
    write(timing_unit,format_string)
    write(*,format_string)
    write(*,*)
    write(timing_unit,*)

    if (isolver.eq. 2) then
!     if (countIterRef == 0) then
!         write(*,*) "No implicit solves performed"
!         write(*,*)
!     else
!         write(*,*)"avg # iterative refinements = ",avgIterRef/countIterRef
!         write(*,*)"max # iterative refinements = ",maxIterRef
!         write(*,format_string)
!         write(*,*)
!     endif
    endif

    ! Done with computation, cleanup:
    lentotsave = lentot
    call cleanup(nvar,naux)
    if (lentot /= 0) then
        write(outunit,*) lentot," words not accounted for in memory cleanup"
        print *,         lentot," words not accounted for in memory cleanup"
    endif
    
    !
    ! report on statistics
    !
    open(matunit,file=matfile,status='unknown',form='formatted')
    write(matunit,*) matlabu-1
    write(matunit,*) mxnest
    close(matunit)

    write(outunit,*)
    write(outunit,*)
    do i = 1, mxnest
      if (iregridcount(i) > 0) then
        write(outunit,801) i,avenumgrids(i)/iregridcount(i),iregridcount(i)
 801    format("for level ",i3, " average num. grids = ",f10.2," over ",i10,  &
               " regridding steps")
        write(outunit,802) i,numgrids(i)
 802    format("for level ",i3,"  current num. grids = ",i7)
      endif
    end do

    write(outunit,*)
    write(outunit,*)
    write(outunit,"('alloc array statistics:')")
    write(outunit,"('    current alloc usage = ',i12)") lentotsave
    write(outunit,"('    maximum alloc usage = ',i12)") lenmax
    write(outunit,"('required alloc memsize >= ',i12,/)") lendim

    write(outunit,"('number of cells advanced for time integration = ',f20.6)")&
                    rvol
    do level = 1,mxnest
        write(outunit,"(3x,'# cells advanced on level ',i4,' = ',f20.2)") &
                    level, rvoll(level)
    enddo

    write(outunit,"('number of cells advanced for error estimation = ',f20.6,/)") &
                     evol
    if (evol + rvol > 0.d0) then
        ratmet = rvol / (evol + rvol) * 100.0d0
    else
        ratmet = 0.0d0
    endif
    write(outunit,"(' percentage of cells advanced in time  = ', f10.2)") ratmet
    write(outunit,"(' maximum Courant number seen = ', f10.2)") cflmax

    write(outunit,"(//,' ------  end of AMRCLAW integration --------  ')")

    ! Close output and debug files.
    close(outunit)
    close(dbugunit)

#ifdef HAVE_PETSC
      call PetscViewerASCIIStdoutSetFileUnit(timing_unit,ierr)
      call PetscFinalize(ierr)
#endif

end program amr2
