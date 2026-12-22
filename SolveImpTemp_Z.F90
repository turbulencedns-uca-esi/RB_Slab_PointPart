!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpTemp_Z.F90                             !
!    CONTAINS: subroutine SolveImpTemp_Z                  !
!                                                         ! 
!    PURPOSE: Solve the implicit equation in the Z        !
!     direction and update temperature                    !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpTemp_Z
      use param
      use local_arrays, only : temp,rhs
      use mpi_param
      implicit none
      real, dimension(n3) :: amkl,apkl,ackl, fkl
      integer :: jc,kc,info,ipkv(n3m),ic
      real :: betadx,ackl_b,ackl_a,apw,amw
      real :: delb1,delb2,fcb,fnb,delt1,delt2,fct,fnt
      real :: amkT(n3m-1),ackT(n3m),apkT(n3m-1),appk(n3-3)
      real, allocatable, dimension(:,:,:), save :: rhst

      if(.not.allocated(rhst)) allocate(rhst(1:n3,1:n1,jstart:jend))

!$OMP  PARALLEL
!$OMP  SINGLE
      call PackZ_UnpackR(rhs(:,:,kstart:kend),rhst(:,:,jstart:jend))
!$OMP  END SINGLE NOWAIT
!$OMP  SINGLE

      betadx=0.5d0*al*dt/pec

!     wall-cell stencil geometry (bottom: zc(1),zm(1),zm(2); top mirrored)
      delb1 = zm(1)-zc(1)
      delb2 = zm(2)-zm(1)
      fcb = 2.d0/(delb1*delb2*(delb1+delb2))
      fnb = 2.d0/(delb2*(2.d0*delb1+delb2))
      delt1 = zc(n3)-zm(n3m)
      delt2 = zm(n3m)-zm(n3m-1)
      fct = 2.d0/(delt1*delt2*(delt1+delt2))
      fnt = 2.d0/(delt2*(2.d0*delt1+delt2))
     

      do kc=2,n3m-1
        ackl_b=1.0d0/(1.-ac3ssk(kc)*betadx)
        amkl(kc)=-am3ssk(kc)*betadx*ackl_b
        ackl(kc)=1.0d0
        apkl(kc)=-ap3ssk(kc)*betadx*ackl_b
      enddo

!     Same wall condition everywhere (the usual case): one matrix for
!     all lines, factorised once and solved with one LAPACK call per y
!     index. Otherwise each line gets its own matrix (below).
      if(all(lwtb(1:n1m,jstart:jend).eq.lwtb(1,jstart)) .and. &
         all(uwtb(1:n1m,jstart:jend).eq.uwtb(1,jstart))) then

       ic=1
       jc=jstart
       apw = lwtb(ic,jc)*fcb*delb1 + (1.d0-lwtb(ic,jc))*fnb
       ackl_a = -lwtb(ic,jc)*fcb*(delb1+delb2) - (1.d0-lwtb(ic,jc))*fnb
       ackl_b=1.0d0/(1.-ackl_a*betadx)
       ackl(1)=1.0d0
       apkl(1)=-apw*betadx*ackl_b
       fkl(1)=ackl_b
       do kc=2,n3m-1
         fkl(kc)=1./(1.-ac3ssk(kc)*betadx)
       end do
       amw = uwtb(ic,jc)*fct*delt1 + (1.d0-uwtb(ic,jc))*fnt
       ackl_a = -uwtb(ic,jc)*fct*(delt1+delt2) - (1.d0-uwtb(ic,jc))*fnt
       ackl_b = 1.0d0/(1.-betadx*ackl_a)
       amkl(n3m)=-amw*ackl_b*betadx
       ackl(n3m)=1.0d0
       fkl(n3m)=ackl_b

       amkT=amkl(2:n3m)
       apkT=apkl(1:(n3m-1))
       ackT=ackl(1:n3m)
       call dgttrf(n3m,amkT,ackT,apkT,appk,ipkv,info)

!$OMP  PARALLEL DO DEFAULT(SHARED) PRIVATE(jc,ic,kc,info)
       do jc=jstart,jend
        do ic=1,n1m
         do kc=1,n3m
          rhst(kc,ic,jc)=rhst(kc,ic,jc)*fkl(kc)
         end do
        end do
        call dgttrs('N',n3m,n1m,amkT,ackT,apkT,appk,ipkv, &
                    rhst(1,1,jc),n3,info)
       end do
!$OMP  END PARALLEL DO

      else

      do jc=jstart,jend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(ic,kc,ackl_b,ackl_a,apw,amw,fkl,info)
!$OMP& PRIVATE(amkT,ackT,apkT,appk,ipkv)
!$OMP& FIRSTPRIVATE(amkl,apkl,ackl)
         do ic=1,n1m

!         wall rows use the same stencil as the explicit operator in
!         ImplicitAndUpdateTemp (3-point Dirichlet for lwtb=1, zero-flux
!         parabola for lwtb=0), so explicit and implicit parts agree
          apw = lwtb(ic,jc)*fcb*delb1 + (1.d0-lwtb(ic,jc))*fnb
          ackl_a = -lwtb(ic,jc)*fcb*(delb1+delb2) - (1.d0-lwtb(ic,jc))*fnb
          ackl_b=1.0d0/(1.-ackl_a*betadx)
          ackl(1)=1.0d0
          apkl(1)=-apw*betadx*ackl_b
          fkl(1)=rhst(1,ic,jc)*ackl_b

          do kc=2,n3m-1
            ackl_b=1./(1.-ac3ssk(kc)*betadx)
            fkl(kc)=rhst(kc,ic,jc)*ackl_b
          end do

          amw = uwtb(ic,jc)*fct*delt1 + (1.d0-uwtb(ic,jc))*fnt
          ackl_a = -uwtb(ic,jc)*fct*(delt1+delt2) - (1.d0-uwtb(ic,jc))*fnt
          ackl_b = 1.0d0/(1.-betadx*ackl_a)
          amkl(n3m)=-amw*ackl_b*betadx
          ackl(n3m)=1.0d0
          fkl(n3m)=rhst(n3m,ic,jc)*ackl_b

          amkT=amkl(2:n3m)
          apkT=apkl(1:(n3m-1))
          ackT=ackl(1:n3m)

          call dgttrf(n3m,amkT,ackT,apkT,appk,ipkv,info)
          
          call dgttrs('N',n3m,1,amkT,ackT,apkT,appk,ipkv,fkl,n3m,info)
          
          do kc=1,n3m
            rhst(kc,ic,jc)= fkl(kc)
          end do
         enddo
!$OMP  END PARALLEL DO
      end do

      endif

      call PackR_UnpackZ(rhst(:,:,jstart:jend),rhs(:,:,kstart:kend))

      do kc=kstart,kend
!$OMP  PARALLEL DO
!$OMP& DEFAULT(SHARED)
!$OMP& PRIVATE(jc,ic)
      do jc=1,n2m
      do ic=1,n1m
      temp(ic,jc,kc) = temp(ic,jc,kc) + rhs(ic,jc,kc)
      enddo
      enddo
!$OMP  END PARALLEL DO
      enddo


      return
      end
