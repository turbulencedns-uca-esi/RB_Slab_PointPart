      subroutine PPForceVel
      USE param
      USE mpih
      USE mpi_param
      use pointparticle
      USE local_arrays

      IMPLICIT NONE
      integer :: ic,jc,kc,im,jm,km

!     Fold the ghost-layer deposits onto their owning ranks (once per
!     step), then refresh the ghosts: the vz face average below reads
!     for_zc_part at kstart-1.
      call MpiAddGhosts(for_xc_part,n1,n2)
      call MpiAddGhosts(for_yc_part,n1,n2)
      call MpiAddGhosts(for_zc_part,n1,n2)
      call MpiAddGhosts(for_tc_part,n1,n2)
      call update_both_ghosts(n1,n2,for_zc_part,kstart,kend)

      do kc=kstart,kend
       km=kc-1
       do jc=1,n2m
       jm=jmv(jc)
        do ic=1,n1m
         im=imv(ic)
         vx(ic,jc,kc)=vx(ic,jc,kc)+(for_xc_part(ic,jc,kc)+for_xc_part(im,jc,kc)) &
          *0.5d0
         vy(ic,jc,kc)=vy(ic,jc,kc)+(for_yc_part(ic,jc,kc)+for_yc_part(ic,jm,kc)) &
          *0.5d0
!        vz(:,:,1) is the bottom wall: no-penetration, leave it alone
         if(kc.gt.1) then
         vz(ic,jc,kc)=vz(ic,jc,kc)+(for_zc_part(ic,jc,kc)+for_zc_part(ic,jc,km)) &
          *0.5d0
         end if
         temp(ic,jc,kc)=temp(ic,jc,kc)+for_tc_part(ic,jc,kc)
        end do
       end do
      end do

!     Called from TimeMarcher after ImplicitAndUpdate* of the first RK
!     substep (before the projection): restore the periodic copies and
!     slab ghosts that CalcLocalDivergence and later code read.
      vx(n1,:,:) = vx(1,:,:)
      vy(:,n2,:) = vy(:,1,:)

      call update_both_ghosts(n1,n2,vx,kstart,kend)
      call update_both_ghosts(n1,n2,vy,kstart,kend)
      call update_both_ghosts(n1,n2,vz,kstart,kend)
      call update_both_ghosts(n1,n2,temp,kstart,kend)

      return
      end
