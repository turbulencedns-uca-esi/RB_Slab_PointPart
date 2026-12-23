!===========================================
!     Transposes between z-slabs (aa(i,j,k), k in kstart..kend) and
!     y-pencils (bb(k,i,j), j in jstart..jend) for the z solves.
!     The buffers are kept between calls (allocating them each time
!     cost a page fault per 4 kB), and the loops over the k-first
!     array run k innermost so that it is accessed contiguously.
!===========================================
      module transpose_bufs
      use precision_mod, only: dp
      implicit none
      real(dp), allocatable :: sbuf(:), rbuf(:)
      integer, allocatable :: cnts(:), cntr(:), disps(:), dispr(:)
      contains
      subroutine EnsureBufs(ns,nr,np)
      integer, intent(in) :: ns, nr, np
      if(allocated(sbuf)) then
        if(size(sbuf).lt.ns) deallocate(sbuf)
      endif
      if(.not.allocated(sbuf)) allocate(sbuf(0:max(ns,1)-1))
      if(allocated(rbuf)) then
        if(size(rbuf).lt.nr) deallocate(rbuf)
      endif
      if(.not.allocated(rbuf)) allocate(rbuf(0:max(nr,1)-1))
      if(.not.allocated(cnts)) then
        allocate(cnts(0:np-1),cntr(0:np-1))
        allocate(disps(0:np-1),dispr(0:np-1))
      endif
      end subroutine EnsureBufs
      end module transpose_bufs

!===========================================
!     z-slabs -> y-pencils. n2a is the y size of aa; cntj/offj give
!     the y split (countj/offsetj, or countjp/offsetjp).
      subroutine TransZR(aa,bb,n2a,jlo,jhi,cntj,offj)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n1,n3
      use transpose_bufs
      implicit none
      integer, intent(in) :: n2a,jlo,jhi
      integer, intent(in) :: cntj(0:numtasks-1),offj(0:numtasks-1)
      real(dp), intent(in) :: aa(1:n1,1:n2a,kstart:kend)
      real(dp), intent(out) :: bb(1:n3,1:n1,jlo:jhi)
      integer :: i,j,k,kk,nc,nc0,nd,dr,dz,offr,offz,ns,nr

      nd=jhi-jlo+1
      do i=0,numtasks-1
        cnts(i)= dk*cntj(i)*n1
        cntr(i)= nd*countk(i)*n1
      end do
      disps(0)=0
      dispr(0)=0
      do i=1,numtasks-1
        disps(i)= disps(i-1) + cnts(i-1)
        dispr(i)= dispr(i-1) + cntr(i-1)
      end do

      nc=0
      do kk = 0, numtasks-1
        dr= cntj(kk)
        offr = offj(kk)
        do k = kstart,kend
          do j=1,dr
            do i=1,n1
              sbuf(nc) = aa(i,j+offr,k)
              nc=nc+1
            enddo
          enddo
        enddo
      enddo
      call MPI_ALLTOALLV(sbuf, cnts,disps, MDP, &
                        rbuf, cntr,dispr, MDP, &
                        MPI_COMM_WORLD, ierr)

      nc0=0
      do kk = 0, numtasks-1
        dz= countk(kk)
        offz = offsetk(kk)
        do j=jlo,jhi
          do i=1,n1
            nc = nc0 + (j-jlo)*n1 + (i-1)
            do k = 1,dz
              bb(k+offz,i,j) = rbuf(nc+(k-1)*nd*n1)
            enddo
          enddo
        enddo
        nc0 = nc0 + dz*nd*n1
      enddo
      end subroutine TransZR

!===========================================
!     y-pencils -> z-slabs (inverse of TransZR)
      subroutine TransRZ(aa,bb,n2b,jlo,jhi,cntj,offj)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n1,n3
      use transpose_bufs
      implicit none
      integer, intent(in) :: n2b,jlo,jhi
      integer, intent(in) :: cntj(0:numtasks-1),offj(0:numtasks-1)
      real(dp), intent(in) :: aa(1:n3,1:n1,jlo:jhi)
      real(dp), intent(out) :: bb(1:n1,1:n2b,kstart:kend)
      integer :: i,j,k,kk,nc,nc0,nd,dr,dz,offr,offz

      nd=jhi-jlo+1
      do i=0,numtasks-1
        cnts(i)= nd*countk(i)*n1
        cntr(i)= dk*cntj(i)*n1
      end do
      disps(0)=0
      dispr(0)=0
      do i=1,numtasks-1
        disps(i)= disps(i-1) + cnts(i-1)
        dispr(i)= dispr(i-1) + cntr(i-1)
      end do

      nc0=0
      do kk = 0, numtasks-1
        dz= countk(kk)
        offz = offsetk(kk)
        do j=jlo,jhi
          do i=1,n1
            nc = nc0 + (j-jlo)*n1 + (i-1)
            do k = 1,dz
              sbuf(nc+(k-1)*nd*n1) = aa(k+offz,i,j)
            enddo
          enddo
        enddo
        nc0 = nc0 + dz*nd*n1
      enddo
      call MPI_ALLTOALLV(sbuf, cnts,disps, MDP, &
                        rbuf, cntr,dispr, MDP, &
                        MPI_COMM_WORLD, ierr)

      nc=0
      do kk = 0, numtasks-1
        dr= cntj(kk)
        offr = offj(kk)
        do k = kstart,kend
          do j=1,dr
            do i=1,n1
              bb(i,j+offr,k) = rbuf(nc)
              nc=nc+1
            enddo
          enddo
        enddo
      enddo
      end subroutine TransRZ

!===========================================
      subroutine PackZ_UnpackR(aa,bb)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n2m,n3m,n2,n3,n1
      use transpose_bufs
      implicit none
      real(dp), intent(in) :: aa(1:n1,1:n2,kstart:kend)
      real(dp), intent(out) :: bb(1:n3,1:n1,jstart:jend)
      call EnsureBufs(n1*n2m*dk,n1*n3m*dj,numtasks)
      call TransZR(aa,bb,n2,jstart,jend,countj,offsetj)
      end subroutine PackZ_UnpackR

!============================================
      subroutine PackR_UnpackZ(aa,bb)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n2m,n3m,n2,n3,n1
      use transpose_bufs
      implicit none
      real(dp), intent(in) :: aa(1:n3,1:n1,jstart:jend)
      real(dp), intent(out) :: bb(1:n1,1:n2,kstart:kend)
      call EnsureBufs(n1*n3m*dj,n1*n2m*dk,numtasks)
      call TransRZ(aa,bb,n2,jstart,jend,countj,offsetj)
      end subroutine PackR_UnpackZ

!============================================
      subroutine PackZ_UnpackRP(aa,bb)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n3m,n2,n3,n1
      use transpose_bufs
      implicit none
      real(dp), intent(in) :: aa(1:n1,1:n2+1,kstart:kend)
      real(dp), intent(out) :: bb(1:n3,1:n1,jstartp:jendp)
      call EnsureBufs(n1*(n2+1)*dk,n1*n3m*djp,numtasks)
      call TransZR(aa,bb,n2+1,jstartp,jendp,countjp,offsetjp)
      end subroutine PackZ_UnpackRP

!============================================
      subroutine PackR_UnpackZP(aa,bb)
      use precision_mod, only: dp
      use mpih
      use mpi_param
      use param, only: n3m,n2,n3,n1
      use transpose_bufs
      implicit none
      real(dp), intent(in) :: aa(1:n3,1:n1,jstartp:jendp)
      real(dp), intent(out) :: bb(1:n1,1:n2+1,kstart:kend)
      call EnsureBufs(n1*n3m*djp,n1*(n2+1)*dk,numtasks)
      call TransRZ(aa,bb,n2+1,jstartp,jendp,countjp,offsetjp)
      end subroutine PackR_UnpackZP
