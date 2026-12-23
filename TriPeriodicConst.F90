!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         !
!    FILE: TriPeriodicConst.F90                           !
!    CONTAINS: subroutine TriPerConstSetup                !
!                                                         !
!    PURPOSE: Coefficient-only part of the periodic       !
!     (cyclic) tridiagonal elimination used by            !
!     tripvmy_line, for a system whose rows are all       !
!     a*x(i-1) + c*x(i) + b*x(i+1) = r(i), i=1..n,        !
!     x(0)=x(n), x(n+1)=x(1).                             !
!     All lines solved in one SolveImpVXYZ_X/Y call share !
!     the same a,b,c, so this is done once per call and   !
!     only the right-hand-side recurrences are done per   !
!     line (same arithmetic as tripvmy_line).             !
!                                                         !
!     Per line, with f(1:n) the right-hand side:          !
!       fn   = f(n)                                       !
!       f(1) = f(1)*p(1)                                  !
!       f(i) = (f(i)-a*f(i-1))*p(i)       i=2..n-1        !
!       f(n) = 0                                          !
!       f(i) = f(i)+q(i)*f(i+1)           i=n-1..1        !
!       xn   = (fn-b*f(1)-a*f(n-1))*dninv                 !
!       x(i) = xn*s(i)+f(i)  i=1..n-1,   x(n)=xn          !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine TriPerConstSetup(n,a,b,c,p,q,s,dninv)
      use precision_mod, only: dp
      implicit none
      integer, intent(in) :: n
      real(dp), intent(in)    :: a,b,c
      real(dp), intent(out)   :: p(n),q(n),s(n),dninv
      integer :: i

      p(1) = 1.d0/c
      q(1) = -b*p(1)
      s(1) = -a*p(1)
      do i=2,n-1
        p(i) = 1.d0/(c + a*q(i-1))
        q(i) = -b*p(i)
        s(i) = -a*s(i-1)*p(i)
      end do
      p(n) = 0.d0
      q(n) = 0.d0

      s(n) = 1.d0
      do i=n-1,1,-1
        s(i) = s(i) + q(i)*s(i+1)
      end do

      dninv = 1.d0/(b*s(1) + a*s(n-1) + c)

      return
      end subroutine TriPerConstSetup
