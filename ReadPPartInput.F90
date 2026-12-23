!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: ReadPpartInput.F90                             !
!    CONTAINS: subroutine ReadPpartInput                  !
!                                                         !
!    PURPOSE: Read the point-particle parameters from the !
!     &particles group of input.nml, or from ppart.in     !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!
!     &particles  npart, ireset_part, tout_part, inv_froude,
!                 stokes_number, density_ratio, thermal_stokes,
!                 twoway, diameter, cp_ratio, seed_lo, seed_hi
!
!     Order of lookup: the &particles group of input.nml; if that
!     group is absent, ppart.in in the old fixed layout; if neither
!     exists, the run has no particles. With npart > 0,
!     stokes_number, thermal_stokes and diameter are required.
!     The values used are appended to input_used.nml.

      subroutine ReadPPartInput
      use param
      use mpih
      use pointparticle
      implicit none
      integer :: u, ios
      logical :: ex, found
      character(len=4) :: dummy
      character(len=256) :: msg

!     namelist entries (names as the user sees them)
      integer :: npart, ireset_part, twoway
      real(dp) :: tout_part, inv_froude, stokes_number, density_ratio
      real(dp) :: thermal_stokes, diameter, cp_ratio
      real(dp) :: seed_lo(3), seed_hi(3)

      namelist /particles/ npart, ireset_part, tout_part, inv_froude, &
                 stokes_number, density_ratio, thermal_stokes, &
                 twoway, diameter, cp_ratio, seed_lo, seed_hi

!     defaults (-1: required when npart > 0)
      npart = 0
      ireset_part = 1
      tout_part = 1.0d30
      inv_froude = 0.0d0
      stokes_number = -1.0d0
      density_ratio = 1.0d0
      thermal_stokes = -1.0d0
      twoway = 0
      diameter = -1.0d0
      cp_ratio = 1.0d0
      seed_lo = 0.0d0
      seed_hi = 1.0d0

      found = .false.
      inquire(file='input.nml', exist=ex)
      if(ex) then
       open(newunit=u, file='input.nml', status='old', action='read')
       msg = ' '
       read(u, nml=particles, iostat=ios, iomsg=msg)
       close(u)
       if(ios.gt.0) then
        if(ismaster) write(6,*) 'input.nml, group &particles: ', trim(msg)
        call MpiAbort
       endif
       found = (ios.eq.0)
      endif

      if(found) then

       if(npart.gt.0 .and. (stokes_number.le.0 .or. &
          thermal_stokes.le.0 .or. diameter.le.0)) then
        if(ismaster) write(6,*) 'input.nml, &particles: with npart > 0, ', &
           'stokes_number, thermal_stokes and diameter are required'
        call MpiAbort
       endif

      else

       inquire(file='ppart.in', exist=ex)
       if(ex) then
        open(newunit=u, file='ppart.in', status='old', action='read')
         read(u,301) dummy
         read(u,*) npart,ireset_part,tout_part
         read(u,301) dummy
         read(u,*) inv_froude,stokes_number,density_ratio,thermal_stokes
         read(u,301) dummy
         read(u,*) twoway,diameter,cp_ratio
         read(u,301) dummy
         read(u,*) seed_lo(1),seed_lo(2),seed_lo(3)
         read(u,301) dummy
         read(u,*) seed_hi(1),seed_hi(2),seed_hi(3)
301      format(a4)
        close(u)
        if(ismaster) write(6,*) 'Particle parameters read from ppart.in ', &
           '(old format)'
       else
        npart = 0
        if(ismaster) write(6,*) 'No &particles group or ppart.in: ', &
           'running without particles'
       endif

      endif

!     copy to the internal names
      Npointpart = npart
      iresetp = ireset_part
      toutpp = tout_part
      usfroude = inv_froude
      stokp = stokes_number
      rhohat = density_ratio
      thstokp = thermal_stokes
      twowayflag = twoway
      dbd0 = diameter
      cppcpf = cp_ratio
      cpi = seed_lo
      cpf = seed_hi

!     record what was used (ReadInputFile has just written the file)
      if(ismaster) then
       open(newunit=u, file='input_used.nml', status='old', &
            position='append', delim='apostrophe')
       write(u, nml=particles)
       close(u)
      endif

      if(Npointpart.gt.0) withppart = .true.
      if(twowayflag.gt.0) istwoway = .true.

      return
      end
