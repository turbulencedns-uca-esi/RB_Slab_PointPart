!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcDissipationNu.F90                          !
!    CONTAINS: subroutine CalcDissipationNu               !
!                                                         ! 
!    PURPOSE: Calculate the Nusselt number through the    !
!     global balance equations relating dissipation and   !
!     heat transport.                                     !
!                                                         !
!     In free-fall units (nu=sqrt(Pr/Ra), kappa=          !
!     1/sqrt(Ra Pr)), with no-slip walls and periodic     !
!     sides <2 S:S> = <|grad u|^2>, and                   !
!        Nu_eps_u = 1 + Pr <|grad u|^2>                   !
!        Nu_eps_T =     <|grad T|^2>                      !
!     Every derivative is evaluated at its natural        !
!     staggered location with its own volume weight; the  !
!     wall-normal derivatives at the walls use the wall   !
!     values (no-slip; T from denbs/denbn for lwtb/uwtb=1,!
!     zero flux for 0).                                   !
!                                                         !
!     Profiles (x-averaged, accumulated per time step):   !
!        disste = nu    |grad u|^2  (kinetic dissipation) !
!        dissth = kappa |grad T|^2  (thermal dissipation) !
!     z-face terms are averaged onto the cell centres.    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcDissipationNu
      use mpih
      use param
      use local_arrays,only: vx,vy,vz,temp
      use mpi_param, only: kstart,kend
      use stat_arrays

      implicit none
      integer :: i,j,k,kf,kp
      integer :: imm,jmm
      real(dp) :: dzc,wfac
      real(dp) :: cu,ct,cuf,ctf,cuf2,ctf2
      real(dp) :: nu_th,nu_mu,volt,visc,diff
      real(dp) :: dissip1,dissip2

      nu_th = 0.0d0
      nu_mu = 0.0d0

      visc = sqrt(pra/ray)
      diff = 1.d0/sqrt(pra*ray)

!     ------------------------------------------------------------
!     cell-centred and z-centred terms (cells kstart..kend)
!     ------------------------------------------------------------
      do k=kstart,kend
       kp=k+1
       dzc=zc(kp)-zc(k)

       do j=1,n2m
        jmm=jmv(j)
        dissip1 = 0.d0
        dissip2 = 0.d0

        do i=1,n1m
         imm=imv(i)

!        terms located at height zm(k)
         cu = ((vx(i+1,j,k)-vx(i,j,k))*dx1)**2      &  ! dvx/dx (centre)
            + ((vx(i,j,k)-vx(i,jmm,k))*dx2)**2      &  ! dvx/dy (edge)
            + ((vy(i,j,k)-vy(imm,j,k))*dx1)**2      &  ! dvy/dx (edge)
            + ((vy(i,j+1,k)-vy(i,j,k))*dx2)**2      &  ! dvy/dy (centre)
            + ((vz(i,j,kp)-vz(i,j,k))/dzc)**2          ! dvz/dz (centre)

         ct = ((temp(i,j,k)-temp(imm,j,k))*dx1)**2  &
            + ((temp(i,j,k)-temp(i,jmm,k))*dx2)**2

         nu_mu = nu_mu + cu*dzc
         nu_th = nu_th + ct*dzc

!        z-face terms of the two faces bounding cell k, for the profile
         call FaceTerms(i,j,k ,cuf ,ctf ,wfac)
         call FaceTerms(i,j,kp,cuf2,ctf2,wfac)

         dissip1 = dissip1 + cu + 0.5d0*(cuf+cuf2)
         dissip2 = dissip2 + ct + 0.5d0*(ctf+ctf2)

        end do

        disste(j,k) = disste(j,k) + visc*dissip1/real(n1m,dp)
        dissth(j,k) = dissth(j,k) + diff*dissip2/real(n1m,dp)

       end do
      end do

!     ------------------------------------------------------------
!     z-face terms: faces kstart..kend (face k = bottom of cell k),
!     plus the top wall face n3 on the last rank
!     ------------------------------------------------------------
      do kf=kstart,kend+1
       if(kf.eq.kend+1 .and. kend.ne.n3m) cycle
       do j=1,n2m
        do i=1,n1m
         call FaceTerms(i,j,kf,cuf,ctf,wfac)
         nu_mu = nu_mu + cuf*wfac
         nu_th = nu_th + ctf*wfac
        end do
       end do
      end do

      call MpiSumRealScalar(nu_th)
      call MpiSumRealScalar(nu_mu)

      volt = 1.d0/(real(n1m,dp)*real(n2m,dp)*alx3)
      if(myid.eq.0) then
      nu_mu = pra*nu_mu*volt+1.d0
      nu_th = nu_th*volt 
      write(92,*) time,nu_mu,nu_th
      endif

      return   

      contains

!     Squared derivatives located on z-face kf (height zc(kf)) at
!     column (i,j): dvx/dz, dvy/dz, dvz/dx, dvz/dy and dT/dz, and the
!     dual-cell height wf of that face
      subroutine FaceTerms(i,j,kf,cuf,ctf,wf)
      integer, intent(in) :: i,j,kf
      real(dp), intent(out)   :: cuf,ctf,wf
      integer :: im,jm
      real(dp) :: udz

      im=imv(i) ; jm=jmv(j)

      if(kf.eq.1) then
       wf  = zm(1)-zc(1)
       udz = 1.d0/wf
       cuf = (vx(i,j,1)*udz)**2 + (vy(i,j,1)*udz)**2
       ctf = (lwtb(i,j)*(temp(i,j,1)-denbs(i,j))*udz)**2
      else if(kf.eq.n3) then
       wf  = zc(n3)-zm(n3m)
       udz = 1.d0/wf
       cuf = (vx(i,j,n3m)*udz)**2 + (vy(i,j,n3m)*udz)**2
       ctf = (uwtb(i,j)*(denbn(i,j)-temp(i,j,n3m))*udz)**2
      else
       wf  = zm(kf)-zm(kf-1)
       udz = 1.d0/wf
       cuf = ((vx(i,j,kf)-vx(i,j,kf-1))*udz)**2     &
           + ((vy(i,j,kf)-vy(i,j,kf-1))*udz)**2     &
           + ((vz(i,j,kf)-vz(im,j,kf))*dx1)**2      &
           + ((vz(i,j,kf)-vz(i,jm,kf))*dx2)**2
       ctf = ((temp(i,j,kf)-temp(i,j,kf-1))*udz)**2
      end if

      end subroutine FaceTerms

      end subroutine CalcDissipationNu
