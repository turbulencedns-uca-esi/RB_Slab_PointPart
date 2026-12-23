!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVXYZ_Y.F90                             !
!    CONTAINS: subroutine SolveImpVXYZ_Y                  !
!                                                         ! 
!    PURPOSE: Solve the implicit equation in the Y        !
!     direction                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


      subroutine SolveImpVXYZ_Y(betadx)
!EP   Solves tridiagonal system in j direction
!     (periodic, constant coefficients: factorised once per call by
!      TriPerConstSetup; all x-lines of a plane are swept together so
!      the inner loop runs over contiguous memory)
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,ic,n
      real(dp),intent(in) :: betadx
      real(dp), dimension(n2m) :: p,q,s
      real(dp), dimension(n1m) :: fn,xn
      real(dp) :: ackl_b,a,b,c,dninv

!     betadx=beta*al

      ackl_b = 1.0d0/(1.0d0+2.0d0*betadx)
      a = -betadx*ackl_b
      b = -betadx*ackl_b
      c = 1.0d0
      n = n2m
      call TriPerConstSetup(n,a,b,c,p,q,s,dninv)

!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(kc,jc,ic,fn,xn)
      do kc=kstart,kend
          do jc=1,n
             do ic=1,n1m
                rhs(ic,jc,kc)=rhs(ic,jc,kc)*ackl_b
             enddo
          enddo
          do ic=1,n1m
             fn(ic) = rhs(ic,n,kc)
             rhs(ic,1,kc) = rhs(ic,1,kc)*p(1)
          enddo
          do jc=2,n-1
             do ic=1,n1m
                rhs(ic,jc,kc) = (rhs(ic,jc,kc)-a*rhs(ic,jc-1,kc))*p(jc)
             enddo
          enddo
          do ic=1,n1m
             rhs(ic,n,kc) = 0.d0
          enddo
          do jc=n-1,1,-1
             do ic=1,n1m
                rhs(ic,jc,kc) = rhs(ic,jc,kc)+q(jc)*rhs(ic,jc+1,kc)
             enddo
          enddo
          do ic=1,n1m
             xn(ic) = (fn(ic)-b*rhs(ic,1,kc)-a*rhs(ic,n-1,kc))*dninv
          enddo
          do jc=1,n-1
             do ic=1,n1m
                rhs(ic,jc,kc) = xn(ic)*s(jc)+rhs(ic,jc,kc)
             enddo
          enddo
          do ic=1,n1m
             rhs(ic,n,kc) = xn(ic)
          enddo
      end do 
!$OMP  END PARALLEL DO

      return
      end
