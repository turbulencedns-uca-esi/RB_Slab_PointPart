!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: TimeMarcher.F90                                !
!    CONTAINS: subroutine TimeMarcher                     !
!                                                         ! 
!    PURPOSE: Main time integrating routine, which calls  !
!     other subroutines for calculating the Navier-Stokes !
!     equations and advancing velocity and temperature in !
!     time                                                !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine TimeMarcher
      use param
      use local_arrays
      use mpih
      use local_aux
      use mpi_param, only: kstart,kend
      use pointparticle
      implicit none
      integer :: ns,i,j,k
      real(dp) :: cksum2, mck2

!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++
!     Point particle routines

!      First particle step: Euler (ONparticle=0) unless an AB2 history
!      was restored from parthist.h5; ONparticle is set afterwards
!      (skipped entirely without particles: InitPointP reads dbd(1))
       if(withppart) then
       if(ONparticle.eq.0)then
         call InitPointP
         if(pphist) ONparticle=1
       end if
       call UpdatePointParticlePosition
       ONparticle=1
       call storeold
       end if
!
!     ++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      
      do ns=1,nsst                                                 
        al=alm(ns)
        ga=gam(ns)
        ro=rom(ns)
!       each RK substep uses its own alpha (the old ntime<=1 branch
!       used alm(1) for all substeps of the first step)
        aldto = al*dt

        call DefineIBMObject

        call ExplicitTermsVX
        call ExplicitTermsVY
        call ExplicitTermsVZ
        call ExplicitTermsTemp

        call ImplicitAndUpdateVX
        call ImplicitAndUpdateVY
        call ImplicitAndUpdateVZ
        call ImplicitAndUpdateTemp

!       Two-way coupling: add the particle back-reaction computed at the
!       end of the previous step to the predicted fields BEFORE the
!       pressure projection, so the forced velocity is solenoidal
        if(ns.eq.1 .and. istwoway .and. ONparticle.eq.1) call PPForceVel

        call update_lower_ghost(n1,n2,vx)
        call update_upper_ghost(n1,n2,vz)
        call update_both_ghosts(n1,n2,temp,kstart,kend)

        call CalcLocalDivergence
        call SolvePressureCorrection

        call update_both_ghosts(n1,n2+1,dph,kstart,kend)

        call CorrectPressure
        call CorrectVelocity

!       CorrectVelocity only updates i<=n1m, j<=n2m: refresh the
!       periodic copies read via ic+1/jc+1 (ExplicitTermsTemp/VZ,
!       CalcMaxCFL, CentreVariables)
        vx(n1,:,:) = vx(1,:,:)
        vy(:,n2,:) = vy(:,1,:)

        call update_both_ghosts(n1,n2,vx,kstart,kend)
        call update_both_ghosts(n1,n2,vy,kstart,kend)
        call update_both_ghosts(n1,n2,vz,kstart,kend)
        call update_lower_ghost(n1,n2,pr)

       enddo

      if(withppart) then

!CS   Calculate material derivative at staggered location
      call CalcMaterialDerivative
      call update_both_ghosts(n1,n2,matderx,kstart,kend)
      call update_both_ghosts(n1,n2,matdery,kstart,kend)
      call update_both_ghosts(n1,n2,matderz,kstart,kend)

!CS   Center velocity and material derivative
      call CentreVariables

      call CalcVorticity
      call update_both_ghosts(n1,n2,vorx,kstart,kend)
      call update_both_ghosts(n1,n2,vory,kstart,kend)
      call update_both_ghosts(n1,n2,vorz,kstart,kend)

!CS   Now solve for velocity of particles
      if(ONparticle.eq.1) then
       call CalcPointPVel
!      (its forcing is applied in the first RK substep of the next step)
      end if 

      end if

!RO    Write to screen

        if(mod(time,tpin).lt.dt) then
        if(myid.eq.0) then
        write(6,*) ' ---------------------------------------- '
        write(6,*) ' T = ',time,' NTIME = ',ntime,' DT = ',dt
        endif
        endif

      return                                                            
      end                                                               
