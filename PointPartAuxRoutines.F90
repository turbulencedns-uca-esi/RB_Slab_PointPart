!------------------------------------------------------------------
!	calculate tracer indices
!------------------------------------------------------------------

      subroutine indpos(pos,inp,bubind)

      USE param
      IMPLICIT NONE

      real(dp) :: pos(3)
      real(dp) :: a1, a2, alp, alp1
      integer bubind(6)
      integer i1,j1,k1,ist,jst,kst,inp

! CS  Just get i-j-k index (bubind) of particle (inp) using its position (pos)
!     bubind(1:3) = cell containing the particle
!     bubind(4:6) = lower node of the cell-centred interpolation stencil
!                   (ist/jst wrap periodically, kst=0 / kst=n3m flag the
!                    wall half-cells, see PartStencil)

!     Positions are kept in [0,rext)x[0,rext2)x[0,alx3] by
!     UpdatePointParticlePosition; anything else (incl. NaN) is fatal
      if(.not.(pos(1).ge.0.d0 .and. pos(1).le.rext  .and. &
               pos(2).ge.0.d0 .and. pos(2).le.rext2 .and. &
               pos(3).ge.0.d0 .and. pos(3).le.alx3)) then
       print*,'indpos: particle outside domain',inp,pos(1),pos(2),pos(3)
       stop
      end if

!     --------------------------------------------------------
!     X - indices
      i1=FLOOR(pos(1)*dx1) + 1
      i1=max(1,min(i1,n1m))

!     staggered
      if(pos(1).gt.tm(i1))ist=i1
      if(pos(1).le.tm(i1))ist=i1-1

      if(ist.eq.0)ist=n1m

!     --------------------------------------------------------
!     Y - indices
      j1=FLOOR(pos(2)*dx2) + 1
      j1=max(1,min(j1,n2m))

!     staggered
      if(pos(2).gt.rm(j1))jst=j1
      if(pos(2).le.rm(j1))jst=j1-1

      if(jst.eq.0)jst=n2m

!     --------------------------------------------------------
!     Z - indices

!     first guess
      k1=FLOOR(pos(3)*dx3) + 1

      if(istr3.eq.6)then
      a1=etazm(1+int(str3)); a2=etazm(n3+int(str3))
      alp=(pos(3))/(0.5d0*alx3)
      alp1=(1.0d0-alp)*(0.5d0*(a1-a2))
      alp1=max(-1.d0,min(1.d0,alp1))

      k1=0.5d0+((1/pi)*(real(n3,dp)+str3+str3)*acos(alp1))
      k1=int(k1-str3)
      endif

!     make sure zc(k1) <= pos(3) < zc(k1+1) on any grid (round-off at
!     the walls, and non-uniform grids other than istr3=6)
      k1=max(1,min(k1,n3m))
      do while(k1.gt.1 .and. pos(3).lt.zc(k1))
       k1=k1-1
      end do
      do while(k1.lt.n3m .and. pos(3).ge.zc(k1+1))
       k1=k1+1
      end do

!     staggered (kst=0: bottom half-cell, kst=n3m: top half-cell)
      if(pos(3).gt.zm(k1))kst=k1
      if(pos(3).le.zm(k1))kst=k1-1

!     -----------------------------------------------------
      bubind(1)=i1  ; bubind(2)=j1  ; bubind(3)=k1
      bubind(4)=ist ; bubind(5)=jst ; bubind(6)=kst
!     -------------------------------------------------------

      return
      end

!-----------------------------------------------------------------------
!     Trilinear stencil around a particle on the cell-centred grid.
!     w(d)      : weight of the lower node in direction d
!     ii,jj,kk  : node indices (periodic wrap in x and y)
!     kwall     : 0 interior; -1 lower node is the bottom wall (z=zc(1));
!                 +1 upper node is the top wall (z=zc(n3)).  For the
!                 wall half-cells kk(0)=kk(1)= the wall cell, so callers
!                 must substitute wall values for the wall plane.
!-----------------------------------------------------------------------

      subroutine PartStencil(pos,bubind,w,ii,jj,kk,kwall)

      USE param
      IMPLICIT NONE

      real(dp)    :: pos(3),w(3)
      integer :: bubind(6),ii(0:1),jj(0:1),kk(0:1),kwall
      integer :: ist,jst,kst
      real(dp)    :: xs,ys,zlo,zhi

      ist=bubind(4) ; jst=bubind(5) ; kst=bubind(6)

!     x (periodic): if ist=n1m and the particle lies left of tm(1),
!     its lower node is the periodic image of tm(n1m) at tm(n1m)-rext
      xs=pos(1)-tm(ist)
      if(xs.lt.0.d0) xs=xs+rext
      w(1)=1.d0-xs*dx1
      ii(0)=ist ; ii(1)=ist+1
      if(ii(1).gt.n1m) ii(1)=1

!     y (periodic)
      ys=pos(2)-rm(jst)
      if(ys.lt.0.d0) ys=ys+rext2
      w(2)=1.d0-ys*dx2
      jj(0)=jst ; jj(1)=jst+1
      if(jj(1).gt.n2m) jj(1)=1

!     z (walls)
      if(kst.le.0) then
       kwall=-1
       zlo=zc(1)   ; zhi=zm(1)
       kk(0)=1     ; kk(1)=1
      else if(kst.ge.n3m) then
       kwall=1
       zlo=zm(n3m) ; zhi=zc(n3)
       kk(0)=n3m   ; kk(1)=n3m
      else
       kwall=0
       zlo=zm(kst) ; zhi=zm(kst+1)
       kk(0)=kst   ; kk(1)=kst+1
      end if
      w(3)=1.d0-(pos(3)-zlo)/(zhi-zlo)

      return
      end

!-----------------------------------------------------------------------
!     Tri-linear interpolation of fluid velocity, temperature and
!     vorticity.  qInt = (vx,vy,vz,T,omx,omy,omz)
!-----------------------------------------------------------------------

      subroutine interpol(pos,bubind,inp,qInt)

      USE param
      use local_arrays, only : temp
      use local_aux
      USE pointparticle
      IMPLICIT NONE

      real(dp)      :: pos(3),qInt(7),w(3),wgt,qn(7)
      real(dp)      :: wx(0:1),wy(0:1),wz(0:1)
      integer   :: li,lj,lk,inp,i,j,k,kwall
      integer   :: bubind(6),ii(0:1),jj(0:1),kk(0:1)

      call PartStencil(pos,bubind,w,ii,jj,kk,kwall)

      wx(0)=w(1) ; wx(1)=1.d0-w(1)
      wy(0)=w(2) ; wy(1)=1.d0-w(2)
      wz(0)=w(3) ; wz(1)=1.d0-w(3)

      qInt(:)=0.d0

      do lk=0,1
       do lj=0,1
        do li=0,1

         i=ii(li) ; j=jj(lj) ; k=kk(lk)

         qn(1) = vxc(i,j,k)
         qn(2) = vyc(i,j,k)
         qn(3) = vzc(i,j,k)
         qn(4) = temp(i,j,k)
         qn(5) = vorx(i,j,k)
         qn(6) = vory(i,j,k)
         qn(7) = vorz(i,j,k)

!        wall plane: no-slip velocity, wall temperature (Dirichlet if
!        lwtb/uwtb=1, zero gradient if 0); vorticity extrapolated
         if(kwall.eq.-1 .and. lk.eq.0) then
          qn(1:3) = 0.d0
          qn(4) = lwtb(i,j)*denbs(i,j) + (1.d0-lwtb(i,j))*qn(4)
         else if(kwall.eq.1 .and. lk.eq.1) then
          qn(1:3) = 0.d0
          qn(4) = uwtb(i,j)*denbn(i,j) + (1.d0-uwtb(i,j))*qn(4)
         end if

         wgt = wx(li)*wy(lj)*wz(lk)
         qInt(:) = qInt(:) + wgt*qn(:)

        end do
       end do
      end do

      return
      end

        
!------------------------------------------------------------------
!     calculate values at the centre of cell volumes
!     used for interpolation
!------------------------------------------------------------------

      subroutine CentreVariables
      USE mpi_param, only: kstart, kend
      USE mpih
      USE local_aux
      USE local_arrays, only: vx, vy, vz
      USE param
      IMPLICIT NONE

      integer li,lj,lk
      integer lbk,ubk

      do lk=kstart-1,kend
       do lj=1,n2m
        do li=1,n1m

         vxc(li,lj,lk)=(vx(li,lj,lk)+vx(li+1,lj,lk))*0.5d0
         vyc(li,lj,lk)=(vy(li,lj,lk)+vy(li,lj+1,lk))*0.5d0
         vzc(li,lj,lk)=(vz(li,lj,lk)+vz(li,lj,lk+1))*0.5d0

        matderxc(li,lj,lk) = (matderx(li  ,lj  ,lk  ) &
                            + matderx(li+1,lj  ,lk  ))*0.5d0
        matderyc(li,lj,lk) = (matdery(li  ,lj  ,lk  ) &
                            + matdery(li  ,lj+1,lk  ))*0.5d0
        matderzc(li,lj,lk) = (matderz(li  ,lj  ,lk  ) &
                            + matderz(li  ,lj  ,lk+1))*0.5d0


        end do
       end do      
      end do

      return
      end

!	---------------------------------------------------------------

      subroutine storeold
      USE param
      USE mpih
      USE mpi_param, only: kstart, kend
      USE local_arrays, only: vx, vy, vz
      USE local_aux
      use pointparticle
      IMPLICIT NONE


      vxo(1:n1,1:n2,kstart:kend) = &
                vx(1:n1,1:n2,kstart:kend)
      vyo(1:n1,1:n2,kstart:kend) =  &
                vy(1:n1,1:n2,kstart:kend)
      vzo(1:n1,1:n2,kstart:kend) = &
                vz(1:n1,1:n2,kstart:kend)

      return
      end

!	---------------------------------------------------------------

      subroutine AllocatePointPArrays
      USE param
      USE mpih
      USE mpi_param, only: kstart, kend
      USE local_aux
      use pointparticle
      use AuxiliaryRoutines
      IMPLICIT NONE

      call AllocateReal3DArray(vxo,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(vyo,1,n1,1,n2,kstart,kend)
      call AllocateReal3DArray(vzo,1,n1,1,n2,kstart,kend)

      call AllocateReal3DArray(vxc,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vyc,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vzc,1,n1,1,n2,kstart-1,kend+1)

      call AllocateReal3DArray(vorx,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vory,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(vorz,1,n1,1,n2,kstart-1,kend+1)

      call AllocateReal3DArray(matderx,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(matdery,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(matderz,1,n1,1,n2,kstart-1,kend+1)

      call AllocateReal3DArray(matderxc,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(matderyc,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(matderzc,1,n1,1,n2,kstart-1,kend+1)

      call AllocateReal3DArray(for_xc_part,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(for_yc_part,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(for_zc_part,1,n1,1,n2,kstart-1,kend+1)
      call AllocateReal3DArray(for_tc_part,1,n1,1,n2,kstart-1,kend+1)

!     Allocate particle parameters

      !-------- Now allocate particle parameters ---------
      call AllocateReal2DArray(xp,1,Npointpart,1,4)
      call AllocateReal2DArray(xpo,1,Npointpart,1,4)

      call AllocateReal1DArray(vxp,1,Npointpart)
      call AllocateReal1DArray(vyp,1,Npointpart)
      call AllocateReal1DArray(vzp,1,Npointpart)
      call AllocateReal1DArray(dtempp,1,Npointpart)

      call AllocateReal1DArray(vxpo,1,Npointpart)
      call AllocateReal1DArray(vypo,1,Npointpart)
      call AllocateReal1DArray(vzpo,1,Npointpart)
      call AllocateReal1DArray(dtemppo,1,Npointpart)

      call AllocateReal2DArray(aap,1,Npointpart,1,3)

      call AllocateReal2DArray(facc_for,1,Npointpart,1,3)
      call AllocateReal2DArray(drag_for,1,Npointpart,1,3)
      call AllocateReal2DArray(lift_for,1,Npointpart,1,3)
      call AllocateReal2DArray(buoy_for,1,Npointpart,1,3)


      call AllocateReal1DArray(qVal1,1,Npointpart)
      call AllocateReal1DArray(qVal2,1,Npointpart)
      call AllocateReal1DArray(qVal3,1,Npointpart)

      call AllocateReal1DArray(qValo1,1,Npointpart)
      call AllocateReal1DArray(qValo2,1,Npointpart)
      call AllocateReal1DArray(qValo3,1,Npointpart)

      call AllocateReal1DArray(kalb1,1,Npointpart)
      call AllocateReal1DArray(kalb2,1,Npointpart)
      call AllocateReal1DArray(kalb3,1,Npointpart)

      call AllocateReal1DArray(kalbo1,1,Npointpart)
      call AllocateReal1DArray(kalbo2,1,Npointpart)
      call AllocateReal1DArray(kalbo3,1,Npointpart)

      call AllocateReal1DArray(vort1,1,Npointpart)
      call AllocateReal1DArray(vort2,1,Npointpart)
      call AllocateReal1DArray(vort3,1,Npointpart)

      call AllocateReal1DArray(vorto1,1,Npointpart)
      call AllocateReal1DArray(vorto2,1,Npointpart)
      call AllocateReal1DArray(vorto3,1,Npointpart)

      call AllocateReal1DArray(dbd,1,Npointpart)
      call AllocateReal1DArray(gammap,1,Npointpart)
      call AllocateReal1DArray(stokes,1,Npointpart)
      call AllocateReal1DArray(renp,1,Npointpart)
      call AllocateReal1DArray(temptime,1,Npointpart)

      return
      end

!----------------------------------------------------------------------------
!     Tri-linear interpolation of material derivative at particle position
!----------------------------------------------------------------------------

      subroutine interdmat(pos,bubind,inp,dmatInt)

      USE param
      USE local_aux, only: matderxc,matderyc,matderzc
      IMPLICIT NONE

      real(dp)      :: pos(3),dmatInt(3),w(3),wgt,mn(3)
      real(dp)      :: wx(0:1),wy(0:1),wz(0:1)
      integer   :: li,lj,lk,inp,i,j,k,kwall
      integer   :: bubind(6),ii(0:1),jj(0:1),kk(0:1)

      call PartStencil(pos,bubind,w,ii,jj,kk,kwall)

      wx(0)=w(1) ; wx(1)=1.d0-w(1)
      wy(0)=w(2) ; wy(1)=1.d0-w(2)
      wz(0)=w(3) ; wz(1)=1.d0-w(3)

      dmatInt(:)=0.d0

      do lk=0,1
       do lj=0,1
        do li=0,1

         i=ii(li) ; j=jj(lj) ; k=kk(lk)

         mn(1) = matderxc(i,j,k)
         mn(2) = matderyc(i,j,k)
         mn(3) = matderzc(i,j,k)

!        Du/Dt = 0 on a no-slip wall
         if((kwall.eq.-1 .and. lk.eq.0) .or. &
            (kwall.eq. 1 .and. lk.eq.1)) mn(:) = 0.d0

         wgt = wx(li)*wy(lj)*wz(lk)
         dmatInt(:) = dmatInt(:) + wgt*mn(:)

        end do
       end do
      end do

      return
      end
