!-----------------------------------------------------------------------
!     Initialization of particles by master node.
!     - Find grid positions of each particle and communicate to all procs.
!------------------------------------------------------------------------

      subroutine InitPointP

      USE param
      USE mpih
      USE mpi_param
      USE pointparticle
      USE local_aux, only: vorx,vory,vorz

      IMPLICIT NONE

      real(dp)      :: gp
      real(dp)      :: len_beg(3),len_end(3)
      real(dp)      :: pos(3),qInt(7)
      real(dp)      :: dbub,Volbub,Volcell,volfr
      integer   :: bubind(6)
      integer   :: inp,i,j,k,kendp,nseed
      integer, allocatable :: seedarr(:)
      real(dp)      :: rnd(3)
      real(dp), allocatable :: tempp0(:)

      call AllocatePointPArrays
      allocate(tempp0(Npointpart))

      gp = 3.d0/(1.d0+2.d0*rhohat)

      if(ismaster) write(*,*)'Number of particles: ',Npointpart

      if(ismaster)then
       do i=1,Npointpart
         gammap(i) = gp
         dbd(i) = dbd0
         stokes(i) = stokp
         temptime(i) = thstokp
       end do
      end if
 
      call MpiBcastReal1DArray(gammap,Npointpart)
      call MpiBcastReal1DArray(dbd,Npointpart)
      call MpiBcastReal1DArray(stokes,Npointpart)
      call MpiBcastReal1DArray(temptime,Npointpart)
      call MpiBarrier


      ! CS  Specificy Stokes number based on ratio of particle to gap width
      ! St = d_p^2/(12*gamma*\nu*\tau_s)
      !    where, \tau_s \equiv \tau_\eta = 1 (say)
!      do i=1,Npointpart
!       stokes(i)=(dbd12(i)*alx3)**2*(ren/12.d0)
!      end do


      ! CS  If loop to reset particles
      IF (iresetp.eq.1) then
!     -----------------------------------------------------
!     Master process initializing random particle positions
!     -----------------------------------------------------

      if(ismaster)then
       print*,'  --------------------------------------------'
       write(*,753)Npointpart 
       write(*,755)minval(stokes(:)),maxval(stokes(:))
       write(*,756)usfroude
       print*,'  --------------------------------------------'
753   format(4x,'Particle initiated in code --- No. of Bubbles: ',i8)

!     reproducible, portable seeding (replaces the nonstandard ran(seed))
      call random_seed(size=nseed)
      allocate(seedarr(nseed))
      do i=1,nseed
       seedarr(i)=361+7919*(i-1)
      end do
      call random_seed(put=seedarr)
      deallocate(seedarr)
      dbub=dbd(1)*alx3
      Volbub = real(Npointpart,dp)*4.d0/3.d0*pi*dbub**3/8.d0
      Volcell = rext*rext2*alx3
      volfr = Volbub/Volcell
      volfr = 100.0d0*volfr
      write(*,757)volfr

!     ------------------------------------------
      ! CS These 6 lines are for the range of seeding, nothing special
      len_end(1)=cpf(1)*rext
      len_end(2)=cpf(2)*rext2
      len_end(3)=cpf(3)*alx3

      len_beg(1)=cpi(1)*rext
      len_beg(2)=cpi(2)*rext2
      len_beg(3)=cpi(3)*alx3

!     -------------------Random Distribution------------------

      do inp=1,Npointpart

       call random_number(rnd)
       xp(inp,1) = len_beg(1) + rnd(1)*(len_end(1)-len_beg(1))
       xp(inp,2) = len_beg(2) + rnd(2)*(len_end(2)-len_beg(2))
       xp(inp,3) = len_beg(3) + rnd(3)*(len_end(3)-len_beg(3))

!      (old seed=seed+seed*inp update overflowed; random_number is used now)

       xpo(inp,1)=xp(inp,1)
       xpo(inp,2)=xp(inp,2)
       xpo(inp,3)=xp(inp,3) 

      end do

      print*,'   Bubbles initiated at random rositions by rank 0'
      end if

!     End of master process initializing

      call MpiBarrier

      call MpiBcastReal1DArray(xp, 4*Npointpart)
      call MpiBcastReal1DArray(xpo, 4*Npointpart)


!     -----------------------------------------------------------------
!     Initiate particle velocity and temperature with the local fluid
!     values.  The cell-centred fields used by interpol are only built
!     at the end of each time step, so build them here first (vxc etc.
!     were just allocated and are still zero).
!     -----------------------------------------------------------------
      call CentreVariables
      call CalcVorticity
      call update_both_ghosts(n1,n2,vorx,kstart,kend)
      call update_both_ghosts(n1,n2,vory,kstart,kend)
      call update_both_ghosts(n1,n2,vorz,kstart,kend)

!     same slab ownership rule as CalcPointPVel: each particle is
!     handled by exactly one rank
      if(kend.eq.n3m) then
       kendp=n3m+1
      else
       kendp=kend
      endif

      tempp0(:)=0.d0

      do inp=1,Npointpart

        pos(1)=xp(inp,1);pos(2)=xp(inp,2);pos(3)=xp(inp,3)

        ! CS Important routine to get particle index
        call indpos(pos,inp,bubind) ! CS now you have the index of particle inp

        if(bubind(6).ge.kstart-1.and.bubind(6).le.kendp-1)then

          ! CS Important routine to get interpolates particle velocities
          call interpol(pos,bubind,inp,qInt)

          vxp(inp)=qInt(1);vyp(inp)=qInt(2);vzp(inp)=qInt(3)
          qVal1(inp)=qInt(1);qVal2(inp)=qInt(2);qVal3(inp)=qInt(3)
          tempp0(inp)=qInt(4)

        else

          vxp  (inp)=0.d0; vyp  (inp)=0.d0; vzp  (inp)=0.d0
          qVal1(inp)=0.d0; qVal2(inp)=0.d0; qVal3(inp)=0.d0

        end if

      end do

      vort1(:)=0.d0 ; vort2(:)=0.d0 ; vort3(:)=0.d0
      kalb1(:)=0.d0 ; kalb2(:)=0.d0 ; kalb3(:)=0.d0

      call MpiBarrier
      call MpiAllSumReal1D(vxp,Npointpart)
      call MpiAllSumReal1D(vyp,Npointpart)
      call MpiAllSumReal1D(vzp,Npointpart)
      call MpiAllSumReal1D(qVal1,Npointpart)
      call MpiAllSumReal1D(qVal2,Npointpart)
      call MpiAllSumReal1D(qVal3,Npointpart)
      call MpiAllSumReal1D(tempp0,Npointpart)

!     particles start at the local fluid temperature
      xp(1:Npointpart,4)=tempp0(1:Npointpart)
      xpo(1:Npointpart,4)=tempp0(1:Npointpart)

!     --------------------------------------------------------------------
      ELSE
!     -----------------------------------------------------
!     Read previous particle positions
!     -----------------------------------------------------
      
      if(ismaster) then
     
       print*,'  --------------------------------------------'
       write(*,754)Npointpart 
       write(*,755)minval(stokes(:)),maxval(stokes(:))
       write(*,756)usfroude
       print*,'  --------------------------------------------'

754    format(4x,'Particle data from file --- No. of Bubbles: ',i5)
755    format(4x,'Particle time scale, min:',e10.3,' max:',e10.3)
756    format(4x,'Inverse Froude number: ',e10.3)

       dbub=dbd(1)*alx3

       Volbub = real(Npointpart,dp)*4.d0/3.d0*pi*dbub**3/8.d0
       Volcell = rext*rext2*alx3
       volfr = Volbub/Volcell
       volfr = 100.0d0*volfr
       write(*,757)volfr
757    format(4x,'Volume fraction of bubbles (%): ',e10.3)

      end if

      call part_read_continua

      END IF


      return
      end
