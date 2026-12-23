!===========================================================
! Working precision. Everything is double precision, whatever the
! default kind of the compiler: declare real(dp), complex(dp), write
! constants as 1.d0 and convert integers with real(i,dp).
!***********************************************************
      module precision_mod
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none
        integer, parameter :: dp = real64
      end module precision_mod

!===========================================================
! Declaration of global variables
!***********************************************************      
      module param
      use precision_mod, only: dp
        implicit none

        integer   :: n2, n3,n1
        integer   :: nsst, nwrit, nread, ntst
        real(dp)      :: tprint,tpin,tmax
        real(dp)      :: alx3,str3
        integer   :: istr3
        real(dp)      :: rext,rext2
        real(dp)      :: ray,pra,dt,resid,cflmax
        integer   :: inslws,inslwn
        integer   :: starea
        real(dp)      :: tsta
        real(dp)      :: dtmax,cfllim ,walltimemax
        integer   :: nson,idtv
        real(dp)   :: tframe
        logical :: ismaster = .false.

        real(dp) :: time
        real(dp) :: dx2,dx3,dx1
        real(dp) :: dx2q,dx3q,dx1q

        real(dp), allocatable, dimension(:) :: tc,tm
        real(dp), allocatable, dimension(:) :: rc,rm
        real(dp), allocatable, dimension(:) :: zc,zm
        real(dp), allocatable, dimension(:) :: g3rc,g3rm
        real(dp), allocatable, dimension(:) :: udx3c, udx3m
        real(dp), allocatable, dimension(:) :: etaz, etazm

        integer, allocatable, dimension(:) :: imv,ipv
        integer, allocatable, dimension(:) :: jmv,jpv
        integer, allocatable, dimension(:) :: kmv,kpv
        integer, allocatable, dimension(:) :: jmhv
        integer, allocatable, dimension(:) :: kup,kum
        integer, allocatable, dimension(:) :: kmc,kpc

        real(dp), allocatable, dimension(:) :: ap3j,ac3j,am3j
        real(dp), allocatable, dimension(:) :: ap3ck,ac3ck,am3ck
        real(dp), allocatable, dimension(:) :: ap3sk,ac3sk,am3sk
        real(dp), allocatable, dimension(:) :: ap3ssk,ac3ssk,am3ssk   
        real(dp), dimension(13) :: ifx1
        real(dp), allocatable, dimension(:) :: ak1, ao
        real(dp), allocatable, dimension(:) :: ak2, ap
        real(dp), allocatable, dimension(:) :: amphk, acphk, apphk
        real(dp), allocatable, dimension(:) :: trigx1
        integer*8 :: fwd_plan,bck_plan
        
!===========================================================
!******* Other variables ***********************************
        integer  :: n2m, n3m, n1m
        integer  :: n1mh, n1mp, n2mh, n2mp
        integer  :: iaxsy
        real(dp) :: rint
        real(dp) :: ren, pec
        real(dp) :: pi
        real(dp) :: al,ga,ro
        real(dp) :: beta,aldto
        real(dp) :: qqmax,qqtot
        real(dp) :: re
        real(dp) :: anusslow,anussupp
        real(dp) :: denmax,denmin,tempm
        integer :: ntime
        integer, parameter:: ndv=3
        real(dp), dimension(1:3) :: vmax
        real(dp), dimension(1:3) :: gam,rom,alm
        real(dp), allocatable, dimension(:,:) :: denbs,denbn
        real(dp), allocatable, dimension(:,:) :: uwtb, lwtb
      end module param
      
!************* End of param module******************************
!===============================================================
!******* 2D arrays, dynamically allocated by each process*******
      module local_arrays
      use param
        implicit none
        real(dp),allocatable,dimension(:,:,:) :: vx,vy,vz
        real(dp),allocatable,dimension(:,:,:) :: pr,temp,hro,rhs
        real(dp),allocatable,dimension(:,:,:) :: ru1,ru2,ru3,ruro
        real(dp),allocatable,dimension(:,:,:) :: qcap
        real(dp),allocatable,dimension(:,:,:) :: dph,dq
      end module local_arrays

!===============================================================
      module stat_arrays
      use precision_mod, only: dp
       implicit none
       real(dp),allocatable, dimension(:,:) :: vx_me,vx_rms 
       real(dp),allocatable, dimension(:,:) :: vy_me,vz_me,vy_rms,vz_rms 
       real(dp),allocatable, dimension(:,:) :: temp_me,temp_rms 
       real(dp), allocatable,dimension(:,:) :: disste,dissth,tempvz_me
       integer :: timeint_cdsp
      end module stat_arrays
!=====================================================       
      module mpih
        implicit none
        include 'mpif.h'
        integer :: myid, numtasks, ierr
        integer, parameter :: master=0
        integer :: MDP = MPI_DOUBLE_PRECISION
        integer :: STATUS(MPI_STATUS_SIZE,4)
        integer :: req(1:4)
        integer(kind=MPI_OFFSET_KIND) :: disp, offset
      end module mpih
      
      module mpi_param
        implicit none
        integer :: istart,iend,jstart,jend, kstart,kend
        integer :: jstartp,jendp
        integer :: dj,dk,mydata,mydatam
        integer :: djp
        integer, allocatable, dimension(:) :: offsetj,offsetk
        integer, allocatable, dimension(:) :: offsetjp
        integer, allocatable, dimension(:) :: countj,countk
        integer, allocatable, dimension(:) :: countjp
        integer, allocatable, dimension(:) :: countf
        integer(8), allocatable, dimension(:) :: offsetf 
      end module mpi_param
!====================================================
!====================================================
      module ibm_param
        use param
        implicit none
        integer :: npunt,npunr,npunz,mpun,npund
        integer :: nbfx,mpugeo
        integer :: niix, nifx, njix, njfx, nkix, nkfx
        parameter (mpun=2084352)
        parameter (mpugeo=45000)
        real(dp),allocatable,dimension(:,:,:) :: forclo
        real(dp),dimension(mpugeo,9) :: xyzbfx
        real(dp),dimension(mpugeo,3) :: barfx, nxyzfx
        real(dp),dimension(mpugeo) :: areafx
        real(dp), dimension(4,mpun) :: vbfx, vbifx
        integer,dimension(4,mpun,3) :: indgeo, indgeoe, indgeoee
        integer,dimension(4) :: npunifx,npunfx
        real(dp),dimension(4,mpun) :: distb
        integer, dimension(4,mpun):: ntribfx
        real(dp),dimension(mpun) :: vxbo,vybo,vzbo,dnbo
        real(dp), dimension(mpun) :: vxpr, vypr, vzpr, dnpr

      end module ibm_param

      module local_aux
       use param
       implicit none
       real(dp), allocatable, dimension(:,:,:) :: vxc, vyc, vzc
       real(dp), allocatable, dimension(:,:,:) :: vxo, vyo, vzo
       real(dp), allocatable, dimension(:,:,:) :: matderxc, matderx
       real(dp), allocatable, dimension(:,:,:) :: matderyc, matdery
       real(dp), allocatable, dimension(:,:,:) :: matderzc, matderz
       real(dp),allocatable,dimension(:,:,:) :: vorx, vory, vorz

      end module local_aux

!====================================================
      module pointparticle
       use param
       implicit none
       logical :: withppart = .false.
       logical :: istwoway = .false.
       logical :: pphist = .false.   ! particle AB2 history restored from file
       integer :: Npointpart
       integer :: Onparticle = 0
       integer :: iresetp
       integer :: twowayflag
       real(dp)  :: timeONp,toutpp

       real(dp), allocatable, dimension(:,:,:) :: for_xc_part,for_yc_part,for_zc_part
       real(dp), allocatable, dimension(:,:,:) :: for_tc_part
       real(dp), dimension(:), allocatable :: qVal1,qVal2,qVal3      ! for timestepping
       real(dp), dimension(:), allocatable :: qValo1,qValo2,qValo3   ! for timestepping
       real(dp), dimension(:), allocatable :: kalb1,kalb2,kalb3
       real(dp), dimension(:), allocatable :: kalbo1,kalbo2,kalbo3
       real(dp), dimension(:), allocatable :: vort1,vort2,vort3
       real(dp), dimension(:), allocatable :: vorto1,vorto2,vorto3!
       real(dp), dimension(:,:), allocatable :: xp,xpo
       real(dp), dimension(:), allocatable :: vxp,vyp,vzp,dtempp    ! part vel new
       real(dp), dimension(:), allocatable :: vxpo,vypo,vzpo,dtemppo ! part vel old
       real(dp), dimension(:), allocatable :: renp       ! part Re number
       real(dp), dimension(:,:), allocatable :: aap      ! part acc
       real(dp), dimension(:,:), allocatable :: facc_for,drag_for,lift_for
       real(dp), dimension(:,:), allocatable :: buoy_for

       real(dp), dimension(:), allocatable :: dbd,stokes
       real(dp), dimension(:), allocatable :: gammap,temptime
       real(dp) :: cpi(3), cpf(3)

       real(dp) :: usfroude,dbd0,rhohat,stokp,thstokp,cppcpf
       

 
      end module pointparticle
