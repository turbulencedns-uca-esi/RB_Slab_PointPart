!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: CalcVorticity.F90                              !
!    CONTAINS: subroutine CalcVorticity                   !
!                                                         ! 
!    PURPOSE: Calculates the vorticity components at the  !
!     cell centres (used for particle interpolation)      !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine CalcVorticity
      use mpih
      use param
      use local_arrays, only: vx,vy,vz
      use local_aux, only: vorx, vory, vorz
      use mpi_param, only: kstart,kend
      implicit none
      integer :: kc,kp,jp,jm,jc,ic,im,ip,km
      real(dp)    :: fkm,fkp,udz

      do kc=kstart,kend
      kp=kc+1
      km=kc-1

!     d/dz of the cell-centred vx, vy: central difference between the
!     neighbouring centres on the stretched grid; in the wall cells the
!     outer neighbour is the no-slip wall value (0) at zc(1) / zc(n3)
!     instead of the (unmaintained) ghost layer
      fkm=1.d0 ; fkp=1.d0
      if(kc.eq.1) then
       fkm=0.d0
       udz=1.d0/(zm(kp)-zc(1))
      else if(kc.eq.n3m) then
       fkp=0.d0
       udz=1.d0/(zc(n3)-zm(km))
      else
       udz=1.d0/(zm(kp)-zm(km))
      end if

       do jc=1,n2m
        jp=jpv(jc)
        jm=jmv(jc)
        do ic=1,n1m
         ip=ipv(ic)
         im=imv(ic)

         vorz(ic,jc,kc) =   & 
          ((vy(ip,jc,kc)+vy(ip,jp,kc)-vy(im,jc,kc)-vy(im,jp,kc))*dx1- &
           (vx(ip,jp,kc)+vx(ic,jp,kc)-vx(ip,jm,kc)-vx(ic,jm,kc))*dx2)*0.25d0

         vory(ic,jc,kc) =   &
           ((vx(ip,jc,kp)+vx(ic,jc,kp))*fkp                        &
           -(vx(ip,jc,km)+vx(ic,jc,km))*fkm)*0.5d0*udz -            &
            (vz(ip,jc,kc)+vz(ip,jc,kp)-vz(im,jc,kc)-vz(im,jc,kp))*dx1*0.25d0

          vorx(ic,jc,kc) =  & 
           (vz(ic,jp,kc)+vz(ic,jp,kp)-vz(ic,jm,kc)-vz(ic,jm,kp))*dx2*0.25d0- &
           ((vy(ic,jp,kp)+vy(ic,jc,kp))*fkp                        &
           -(vy(ic,jp,km)+vy(ic,jc,km))*fkm)*0.5d0*udz

          end do
        end do
      end do

      return
      end
