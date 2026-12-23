!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!                                                         ! 
!    FILE: HdfRoutines.F90                                !
!    CONTAINS: subroutines MPI*                           !
!                                                         ! 
!    PURPOSE: Wrappers for MPI Routines                   !
!                                                         !
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      subroutine MpiBcastInt(n)
      use mpih
      implicit none
      integer, intent(inout) :: n
      
      call MPI_BCAST(n,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastInt

!==============================================================================

      subroutine MpiBcastReal(n)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: n
      
      call MPI_BCAST(n,1,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal
!==============================================================================

      subroutine MpiBcastReal1DArray(var,sx)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx
      real(dp), dimension(1:sx), intent(inout) :: var
      
      call MPI_BCAST(var,sx,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal1DArray
!==============================================================================

      subroutine MpiBcastReal2DArray(var,sx,sy)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx,sy
      real(dp), dimension(1:sx,1:sy), intent(inout) :: var
      
      call MPI_BCAST(var,sx*sy,MDP,0,MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBcastReal2DArray
!==============================================================================

      subroutine MpiBarrier
      use mpih
      implicit none
      
      call MPI_BARRIER(MPI_COMM_WORLD,ierr)

      return
      end subroutine MpiBarrier

!==============================================================================

      subroutine MpiSumRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)

       var = buf

      return
      end subroutine MpiSumRealScalar
!==============================================================================

      subroutine MpiAllSumRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)

       var = buf

      return
      end subroutine MpiAllSumRealScalar
!==============================================================================

      subroutine MpiMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMaxRealScalar
!==============================================================================

      subroutine MpiAllMaxRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_ALLREDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiAllMaxRealScalar
!==============================================================================

      subroutine MpiMinRealScalar(var)
      use precision_mod, only: dp
      use mpih
      implicit none
      real(dp), intent(inout) :: var
      real(dp) :: buf
      
       call MPI_REDUCE(var,buf,1, &
        MPI_DOUBLE_PRECISION,MPI_MIN,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiMinRealScalar
!==============================================================================

      subroutine MpiSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      real(dp), dimension(1:sz) :: buf
      
       call MPI_REDUCE(var,buf,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
 
       var = buf

      return
      end subroutine MpiSumReal1D
!==============================================================================
      subroutine MpiAllSumReal1D(var,sz)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sz
      real(dp), intent(inout), dimension(1:sz) :: var
      
       call MPI_ALLREDUCE(MPI_IN_PLACE,var,sz, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 

      return
      end subroutine MpiAllSumReal1D
!==============================================================================
      subroutine MpiAllSumReal2D(var,sx,sy)
      use precision_mod, only: dp
      use mpih
      implicit none
      integer, intent(in) :: sx,sy
      real(dp), intent(inout), dimension(1:sx,1:sy) :: var
      
       call MPI_ALLREDUCE(MPI_IN_PLACE,var,sx*sy, &
        MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
 

      return
      end subroutine MpiAllSumReal2D
!==============================================================================

      subroutine MpiAbort
      use mpih
      implicit none
      call MPI_ABORT(MPI_COMM_WORLD,1,ierr)

      return
      end subroutine MpiAbort
!==============================================================================

      subroutine InitializeMPI
      use mpih
      use param, only: ismaster
      implicit none

      call MPI_INIT(ierr)
      call MPI_COMM_RANK(MPI_COMM_WORLD,myid,ierr)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,numtasks,ierr)

      if(myid.eq.0) ismaster = .true.

      return
      end subroutine InitializeMPI

!==============================================================================

      subroutine FinalizeMPI
      use mpih
      implicit none
      call MPI_FINALIZE(ierr)

      return
      end subroutine FinalizeMPI
!==============================================================================

      subroutine MpiAddGhosts(q,n1,n2)
      use precision_mod, only: dp
      use mpih
      use mpi_param, only: kstart,kend
      implicit none
      real(dp),intent(inout) :: q(n1,n2,kstart-1:kend+1)
      real(dp) :: buf(n1,n2,1), buf2(n1,n2,1)
      integer,intent(in) :: n1,n2
      integer :: mydata
      integer :: my_down, my_up,tag
      integer :: ic,jc

      mydata= n1*n2

      my_down= myid-1

      my_up= myid+1

      buf=0.0d0
      buf2=0.0d0

      if(myid .eq. 0) my_down= MPI_PROC_NULL
      if(myid .eq. numtasks-1) my_up= MPI_PROC_NULL

!     Fold ghost-layer contributions back onto the owning rank:
!     my lower ghost (kstart-1) is the kend plane of the rank below,
!     my upper ghost (kend+1) is the kstart plane of the rank above.
!     Ghosts are zeroed afterwards so a repeated call adds nothing;
!     call update_both_ghosts afterwards if ghost values are needed.

      tag=1

      call MPI_ISEND(q(1,1,kstart-1),mydata,MDP, &
       my_down, tag, MPI_COMM_WORLD, req(1), ierr)

      call MPI_IRECV(buf(1,1,1), mydata, MDP, &
       my_up,tag, MPI_COMM_WORLD, req(2), ierr)

      call MPI_Waitall(2,req,status,ierr)

      tag=2

      call MPI_ISEND(q(1,1,kend+1),mydata,MDP, &
       my_up, tag, MPI_COMM_WORLD, req(1), ierr)

      call MPI_IRECV(buf2(1,1,1), mydata, MDP, &
       my_down,tag, MPI_COMM_WORLD, req(2), ierr)

      call MPI_Waitall(2,req,status,ierr)

      q(:,:,kend) = q(:,:,kend) + buf(:,:,1)

      q(:,:,kstart) = q(:,:,kstart) + buf2(:,:,1)

      q(:,:,kstart-1) = 0.d0
      q(:,:,kend+1)   = 0.d0

      end subroutine MpiAddGhosts
