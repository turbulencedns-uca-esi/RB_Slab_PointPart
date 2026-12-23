!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: SolveImpVXYZ_X.F90                             !
!    CONTAINS: subroutine SolveImpVXYZ_X                  !
!                                                         ! 
!    PURPOSE: Solve the implicit equation in the X        !
!     direction                                           !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine SolveImpVXYZ_X(betadx)
!EP   Solves tridiagonal system in i direction
!     (periodic, constant coefficients: the elimination is factorised
!      once per call by TriPerConstSetup instead of once per line)
      use param
      use local_arrays, only : rhs
      use mpi_param, only: kstart,kend
      implicit none
      integer :: jc,kc,ic,n,jb,je
      integer, parameter :: nb=16
      real(dp) :: fn(nb),xn(nb)
      real(dp),intent(in) :: betadx
      real(dp), dimension(n1m) :: p,q,s
      real(dp) :: ackl_b,a,b,c,dninv

      ackl_b = 1.0d0/(1.0d0+2.0d0*betadx)
      a = -betadx*ackl_b
      b = -betadx*ackl_b
      c = 1.0d0
      n = n1m
      call TriPerConstSetup(n,a,b,c,p,q,s,dninv)

!     The recurrence along x is serial for one line, so lines are swept
!     in blocks of nb (j inner) to give the CPU independent work.
!$OMP  PARALLEL DO &
!$OMP  DEFAULT(SHARED) &
!$OMP  PRIVATE(kc,jb,je,jc,ic,fn,xn)
      do kc=kstart,kend
        do jb=1,n2m,nb
          je=min(jb+nb-1,n2m)
          do jc=jb,je
             fn(jc-jb+1) = rhs(n,jc,kc)*ackl_b
             rhs(1,jc,kc) = rhs(1,jc,kc)*ackl_b*p(1)
          enddo
          do ic=2,n-1
             do jc=jb,je
                rhs(ic,jc,kc) = (rhs(ic,jc,kc)*ackl_b-a*rhs(ic-1,jc,kc))*p(ic)
             enddo
          enddo
          do jc=jb,je
             rhs(n,jc,kc) = 0.d0
          enddo
          do ic=n-1,1,-1
             do jc=jb,je
                rhs(ic,jc,kc) = rhs(ic,jc,kc)+q(ic)*rhs(ic+1,jc,kc)
             enddo
          enddo
          do jc=jb,je
             xn(jc-jb+1) = (fn(jc-jb+1)-b*rhs(1,jc,kc)-a*rhs(n-1,jc,kc))*dninv
          enddo
          do ic=1,n-1
             do jc=jb,je
                rhs(ic,jc,kc) = xn(jc-jb+1)*s(ic)+rhs(ic,jc,kc)
             enddo
          enddo
          do jc=jb,je
             rhs(n,jc,kc) = xn(jc-jb+1)
          enddo
        end do
      end do
!$OMP  END PARALLEL DO

      return
      end
