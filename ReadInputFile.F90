!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ReadInputFile.F90                              !
!    CONTAINS: subroutine ReadInputFile                   !
!                                                         !
!    PURPOSE: Read the run parameters from input.nml      !
!     (Fortran namelist), or from the older bou.in        !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!     input.nml holds the groups below, in any order; inside a group
!     the entries are name = value, in any order, and "!" starts a
!     comment. Entries left out keep the default given here; only the
!     grid sizes, xlen, ylen, rayleigh and dt are required. A misspelt
!     name stops the run with a message.
!
!       &grid      nxm, nym, nzm, xlen, ylen, zlen, istr_z, str_z
!       &timestep  dt, ntst, tmax, walltimemax, tout, idtv, dtmax,
!                  cflmax, cfllim, resid, nsst
!       &physics   rayleigh, prandtl
!       &walls     noslip_lower, noslip_upper
!       &run       nread
!       &output    tframe, tsta, staread
!
!     Without input.nml the code reads bou.in in the old fixed layout.
!     Either way rank 0 writes the values used to input_used.nml, which
!     can be renamed to input.nml (this converts an old bou.in).
!     The particle parameters (&particles) are read by ReadPPartInput.

      subroutine ReadInputFile
      use param
      implicit none
      integer :: u, ios
      logical :: ex, missing
      character(len=4) :: dummy
      character(len=256) :: msg

!     namelist entries (names as the user sees them)
      integer :: nxm, nym, nzm, istr_z, noslip_lower, noslip_upper
      integer :: staread
      real(dp) :: xlen, ylen, zlen, str_z, rayleigh, prandtl, tout

      namelist /grid/ nxm, nym, nzm, xlen, ylen, zlen, istr_z, str_z
      namelist /timestep/ dt, ntst, tmax, walltimemax, tout, idtv, dtmax, &
                      cflmax, cfllim, resid, nsst
      namelist /physics/ rayleigh, prandtl
      namelist /walls/ noslip_lower, noslip_upper
      namelist /run/ nread
      namelist /output/ tframe, tsta, staread

!     defaults (-1: required)
      nxm = -1; nym = -1; nzm = -1
      xlen = -1.0d0; ylen = -1.0d0; zlen = 1.0d0
      istr_z = 0; str_z = 0.0d0
      dt = -1.0d0
      ntst = huge(1)/2
      tmax = 1.0d30
      walltimemax = 1.0d10       ! hours
      tout = 1.0d0
      idtv = 1
      dtmax = -1.0d0               ! -1: same as dt
      cflmax = 1.0d0
      cfllim = 1.0d0
      resid = 1.0d-2
      nsst = 3
      rayleigh = -1.0d0
      prandtl = 1.0d0
      noslip_lower = 1; noslip_upper = 1
      nread = 0
      tframe = 1.0d30
      tsta = 0.0d0
      staread = 0
      nwrit = 0
      tprint = 0.0d0

      inquire(file='input.nml', exist=ex)
      if(ex) then

       open(newunit=u, file='input.nml', status='old', action='read')
       missing = .false.
       call ReadGroup('grid'); if(ios.lt.0) missing = .true.
       call ReadGroup('timestep')
       call ReadGroup('physics')
       call ReadGroup('walls')
       call ReadGroup('run')
       call ReadGroup('output')
       close(u)
       if(missing .or. nxm.le.0 .or. nym.le.0 .or. nzm.le.0 .or. &
          xlen.le.0 .or. ylen.le.0 .or. zlen.le.0) then
        if(ismaster) write(6,*) 'input.nml: &grid needs nxm, nym, nzm, ', &
                                'xlen and ylen (zlen defaults to 1)'
        call MpiAbort
       endif
       if(rayleigh.le.0 .or. dt.le.0) then
        if(ismaster) write(6,*) 'input.nml: rayleigh (&physics) and ', &
                                'dt (&timestep) are required'
        call MpiAbort
       endif
       if(dtmax.le.0) dtmax = dt
       if(ismaster) write(6,*) 'Parameters read from input.nml'

      else

       inquire(file='bou.in', exist=ex)
       if(.not.ex) then
        if(ismaster) write(6,*) 'Neither input.nml nor bou.in found'
        call MpiAbort
       endif
       open(newunit=u, file='bou.in', status='old', action='read')
        read(u,301) dummy
        read(u,*) nxm,nym,nzm,nsst,nwrit,nread
        read(u,301) dummy
        read(u,*) ntst,tprint,tout,tmax,walltimemax
        read(u,301) dummy
        read(u,*) zlen,istr_z,str_z
        read(u,301) dummy
        read(u,*) xlen,ylen
        read(u,301) dummy
        read(u,*) rayleigh,prandtl,dt,resid,cflmax
        read(u,301) dummy
        read(u,*) tsta,staread
        read(u,301) dummy
        read(u,*) noslip_lower,noslip_upper
        read(u,301) dummy
        read(u,*) idtv,dtmax,cfllim
        read(u,301) dummy
        read(u,*) tframe
301     format(a4)
       close(u)
       if(ismaster) write(6,*) 'Parameters read from bou.in (old ', &
          'format); input_used.nml has them as a namelist'

      endif

!     copy to the internal names
      n1m = nxm; n2m = nym; n3m = nzm
      rext = xlen; rext2 = ylen; alx3 = zlen
      istr3 = istr_z; str3 = str_z
      ray = rayleigh; pra = prandtl
      tpin = tout
      inslws = noslip_lower; inslwn = noslip_upper
      starea = staread

!     record what was used
      if(ismaster) then
       open(newunit=u, file='input_used.nml', status='replace', &
            delim='apostrophe')
       write(u,'(a)') '! parameters of this run (rename to input.nml to reuse)'
       write(u, nml=grid)
       write(u, nml=timestep)
       write(u, nml=physics)
       write(u, nml=walls)
       write(u, nml=run)
       write(u, nml=output)
       close(u)
      endif

      call MpiBarrier

      ren = dsqrt(ray/pra)
      pec = dsqrt(pra*ray)

      pi=2.d0*dasin(1.d0)

      n1=n1m+1
      n2=n2m+1
      n3=n3m+1

      n1mh=n1m/2+1
      n1mp=n1mh+1
      n2mh=n2m/2+1
      n2mp=n2mh+1

      walltimemax=walltimemax*60.d0*60.d0

      return

      contains

!     read one group; a missing group keeps its defaults (ios<0), a
!     bad entry stops the run
      subroutine ReadGroup(name)
      character(*), intent(in) :: name
      rewind(u)
      msg = ' '
      select case(name)
       case('grid');     read(u, nml=grid,     iostat=ios, iomsg=msg)
       case('timestep'); read(u, nml=timestep, iostat=ios, iomsg=msg)
       case('physics');  read(u, nml=physics,  iostat=ios, iomsg=msg)
       case('walls');    read(u, nml=walls,    iostat=ios, iomsg=msg)
       case('run');      read(u, nml=run,      iostat=ios, iomsg=msg)
       case('output');   read(u, nml=output,   iostat=ios, iomsg=msg)
      end select
      if(ios.gt.0) then
       if(ismaster) write(6,*) 'input.nml, group &', name, ': ', trim(msg)
       call MpiAbort
      endif
      end subroutine ReadGroup

      end subroutine ReadInputFile
