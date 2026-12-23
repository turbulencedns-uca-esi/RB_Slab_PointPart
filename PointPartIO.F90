!----------------------------------------------------
!     Routine for reading in particle position 
!     and velocity data.
!     Besides xp and v[xyz]p, the time-stepping history
!     (old velocities/temperature rate, fluid velocity,
!     material derivative and vorticity at the particle)
!     is restored when present, so the first step after a
!     restart can use AB2 with the right history.  Files
!     written by older versions lack it: then pphist stays
!     .false. and the first step falls back to Euler.
!----------------------------------------------------

      subroutine part_read_continua

      USE hdf5
      USE param
      USE mpih
      USE pointparticle

      IMPLICIT NONE
      character*30 :: filename,dsetnam
      logical :: hashist, HdfDsetExists
      real(dp) :: hflag

      filename = trim('outputdir/parthist.h5')
 
      hflag = 0.d0

      if(ismaster) then

       dsetnam=trim('xp')
       call HdfSerialReadReal2D(dsetnam,filename,xp,Npointpart,4)
 
       dsetnam=trim('vxp')
       call HdfSerialReadReal1D(dsetnam,filename,vxp,Npointpart)
       dsetnam=trim('vyp')
       call HdfSerialReadReal1D(dsetnam,filename,vyp,Npointpart)
       dsetnam=trim('vzp')
       call HdfSerialReadReal1D(dsetnam,filename,vzp,Npointpart)

       dsetnam=trim('vxpo')
       hashist = HdfDsetExists(dsetnam,filename)
       if(hashist) then
        hflag = 1.d0
        call HdfReadPart1D('vxpo',vxpo)
        call HdfReadPart1D('vypo',vypo)
        call HdfReadPart1D('vzpo',vzpo)
        call HdfReadPart1D('dtempp',dtempp)
        call HdfReadPart1D('dtemppo',dtemppo)
        call HdfReadPart1D('qVal1',qVal1)
        call HdfReadPart1D('qVal2',qVal2)
        call HdfReadPart1D('qVal3',qVal3)
        call HdfReadPart1D('kalb1',kalb1)
        call HdfReadPart1D('kalb2',kalb2)
        call HdfReadPart1D('kalb3',kalb3)
        call HdfReadPart1D('vort1',vort1)
        call HdfReadPart1D('vort2',vort2)
        call HdfReadPart1D('vort3',vort3)
       else
        write(6,*) 'parthist.h5 has no particle time-stepping history:', &
                   ' first particle step will use Euler'
       end if

      end if

      call MpiBcastReal2DArray(xp,Npointpart,4)
      call MpiBcastReal1DArray(vxp,Npointpart)
      call MpiBcastReal1DArray(vyp,Npointpart)
      call MpiBcastReal1DArray(vzp,Npointpart)

      call MPI_BCAST(hflag,1,MDP,0,MPI_COMM_WORLD,ierr)
      pphist = (hflag.gt.0.5d0)

      if(pphist) then
       call MpiBcastReal1DArray(vxpo,Npointpart)
       call MpiBcastReal1DArray(vypo,Npointpart)
       call MpiBcastReal1DArray(vzpo,Npointpart)
       call MpiBcastReal1DArray(dtempp,Npointpart)
       call MpiBcastReal1DArray(dtemppo,Npointpart)
       call MpiBcastReal1DArray(qVal1,Npointpart)
       call MpiBcastReal1DArray(qVal2,Npointpart)
       call MpiBcastReal1DArray(qVal3,Npointpart)
       call MpiBcastReal1DArray(kalb1,Npointpart)
       call MpiBcastReal1DArray(kalb2,Npointpart)
       call MpiBcastReal1DArray(kalb3,Npointpart)
       call MpiBcastReal1DArray(vort1,Npointpart)
       call MpiBcastReal1DArray(vort2,Npointpart)
       call MpiBcastReal1DArray(vort3,Npointpart)
      end if

      call MpiBarrier

      return

      contains

       subroutine HdfReadPart1D(nam,var)
       character(len=*), intent(in) :: nam
       real(dp), dimension(:), intent(inout) :: var
       character*30 :: dn
       dn = nam
       call HdfSerialReadReal1D(dn,filename,var,Npointpart)
       end subroutine HdfReadPart1D

      end subroutine part_read_continua

!----------------------------------------------------
!     Routine for writing particle position 
!     and velocity data (plus time-stepping history,
!     see part_read_continua).
!----------------------------------------------------

      subroutine part_write_continua(ismidrun)

      USE hdf5
      USE param
      USE pointparticle

      IMPLICIT NONE
      character*50 :: filename,dsetnam
      character*7  :: ipfi
      integer hdf_error, itime
      real(dp) :: tprfi
      logical :: ismidrun

      if(ismaster) then 

      if(ismidrun) then 
        tprfi = 100.d0
        itime=nint(time*tprfi)
        write(ipfi,82)itime
   82   format(i7.7)
       filename = trim('outputdir/parthist_'//ipfi//'.h5')
      else 
       filename = trim('outputdir/parthist.h5')
      end if

      call HdfCreateBlankFile(filename)

      dsetnam=trim('xp')
      call HdfSerialWriteReal2D(dsetnam,filename,xp,Npointpart,4)
 
      dsetnam=trim('vxp')
      call HdfSerialWriteReal1D(dsetnam,filename,vxp,Npointpart)
      dsetnam=trim('vyp')
      call HdfSerialWriteReal1D(dsetnam,filename,vyp,Npointpart)
      dsetnam=trim('vzp')
      call HdfSerialWriteReal1D(dsetnam,filename,vzp,Npointpart)

      call HdfWritePart1D('vxpo',vxpo)
      call HdfWritePart1D('vypo',vypo)
      call HdfWritePart1D('vzpo',vzpo)
      call HdfWritePart1D('dtempp',dtempp)
      call HdfWritePart1D('dtemppo',dtemppo)
      call HdfWritePart1D('qVal1',qVal1)
      call HdfWritePart1D('qVal2',qVal2)
      call HdfWritePart1D('qVal3',qVal3)
      call HdfWritePart1D('kalb1',kalb1)
      call HdfWritePart1D('kalb2',kalb2)
      call HdfWritePart1D('kalb3',kalb3)
      call HdfWritePart1D('vort1',vort1)
      call HdfWritePart1D('vort2',vort2)
      call HdfWritePart1D('vort3',vort3)

      end if
      call MpiBarrier

      return

      contains

       subroutine HdfWritePart1D(nam,var)
       character(len=*), intent(in) :: nam
       real(dp), dimension(:), intent(in) :: var
       character*30 :: dn, fn
       dn = nam
       fn = filename
       call HdfSerialWriteReal1D(dn,fn,var,Npointpart)
       end subroutine HdfWritePart1D

      end subroutine part_write_continua

!====================================================================
!     .true. if dataset dsetname exists in (existing) file filename
      logical function HdfDsetExists(dsetname,filename)
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer(HID_T) :: file_id
      integer :: hdf_error

      call h5fopen_f(filename, H5F_ACC_RDONLY_F, file_id, hdf_error)
      call h5lexists_f(file_id,dsetname,HdfDsetExists,hdf_error)
      if(hdf_error.lt.0) HdfDsetExists = .false.
      call h5fclose_f(file_id, hdf_error)

      end function HdfDsetExists

!================================================================================

      subroutine HdfCreateBlankFile(filename)
      use hdf5
      implicit none
      character*30,intent(in) :: filename
      integer(HID_T) :: file_id
      integer :: hdf_error

      call h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfCreateBlankFile

!====================================================================
      subroutine HdfSerialWriteReal2D(dsetname,filename,var,sx,sy)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sx,sy
      real(dp), dimension(sx,sy), intent(in) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset, filespace
      integer :: hdf_error
      integer(HSIZE_T) :: dims(2)
      logical :: fileexists


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sx
      dims(2)=sy

      call h5screate_simple_f(2, dims, filespace, hdf_error)

      call h5lexists_f(file_id,dsetname,fileexists,hdf_error)

      if(fileexists) call h5ldelete_f(file_id,dsetname,hdf_error)

      call h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE,  &
                      filespace, dset, hdf_error)


       call h5dwrite_f(dset, H5T_NATIVE_DOUBLE,  &
         var(1:sx,1:sy), dims, hdf_error)


      call h5dclose_f(dset, hdf_error)

      call h5sclose_f(filespace, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialWriteReal2D

!====================================================================
      subroutine HdfSerialReadReal2D(dsetname,filename,var,sx,sy)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sx,sy
      real(dp), dimension(sx,sy), intent(out) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset
      integer :: hdf_error
      integer(HSIZE_T) :: dims(2)


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sx
      dims(2)=sy

      call h5dopen_f(file_id, dsetname, dset, hdf_error)

      call h5dread_f(dset, H5T_NATIVE_DOUBLE, var, dims, hdf_error)

      call h5dclose_f(dset, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialReadReal2D
!====================================================================

      subroutine HdfStart
      use hdf5
      implicit none
      integer :: hdf_error

      call h5open_f(hdf_error)

      end subroutine HdfStart

!====================================================================
      subroutine HdfClose
      use hdf5
      implicit none
      integer :: hdf_error

      call h5close_f(hdf_error)

      end subroutine HdfClose

!====================================================================
      subroutine HdfSerialWriteReal1D(dsetname,filename,var,sz)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sz
      real(dp), dimension(sz), intent(in) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset, filespace
      integer :: hdf_error
      integer(HSIZE_T) :: dims(1)
      logical :: fileexists


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sz

      call h5screate_simple_f(1, dims, &
     &                        filespace, hdf_error)

      call h5lexists_f(file_id,dsetname,fileexists,hdf_error)

      if(fileexists) call h5ldelete_f(file_id,dsetname,hdf_error)

      call h5dcreate_f(file_id, dsetname, H5T_NATIVE_DOUBLE, &
     &                filespace, dset, hdf_error)


       call h5dwrite_f(dset, H5T_NATIVE_DOUBLE, &
     &   var(1:sz), dims, hdf_error)


      call h5dclose_f(dset, hdf_error)

      call h5sclose_f(filespace, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialWriteReal1D
!====================================================================

      subroutine HdfSerialReadReal1D(dsetname,filename,var,sz)
      use precision_mod, only: dp
      use hdf5
      implicit none
      character*30,intent(in) :: dsetname,filename
      integer, intent(in) :: sz
      real(dp), dimension(sz), intent(out) :: var
      integer(HID_T) :: file_id
      integer(HID_T) :: dset
      integer :: hdf_error
      integer(HSIZE_T) :: dims(1)


      call h5fopen_f(filename, H5F_ACC_RDWR_F, file_id, hdf_error)

      dims(1)=sz

      call h5dopen_f(file_id, dsetname, dset, hdf_error)

      call h5dread_f(dset, H5T_NATIVE_DOUBLE, &
     &   var, dims, hdf_error)

      call h5dclose_f(dset, hdf_error)

      call h5fclose_f(file_id, hdf_error)
      
      end subroutine HdfSerialReadReal1D

!====================================================================
