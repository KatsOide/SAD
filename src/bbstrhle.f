      subroutine bbstrhle(trans,cod,beam,srot,irad,pin,blist)
      use tspin
      use kradlib, only:tradke
      use ffs
      use ffs_pointer
      use sad_basics
      implicit none
      type (sad_comp), pointer,intent(in):: cmp
      integer*4 ,intent(in):: irad,l
      integer*4, parameter :: np=13
      real*8 ,intent(inout):: trans(6,12),cod(6),beam(42),srot(3,9)
      real*8 ,intent(in):: p_in(70),blist(nblist)
      real*8 x(np),px(np),y(np),py(np),z(np),g(np),dv(np),spx(np),spy(np),spz(np),flag(np)
      real*8 p,pa,ax,bx,ay,by,sigz,sige,xa,emx,emy,emz,bz,pa,fact(3),dc(3),dd(3)
      p=1.d0+cod(6)
      x=cod(1)
      px=cod(2)/p
      y=cod(3)
      py=cod(4)/p
      z=cod(5)
      g=cod(6)
      dv=0.d0
      ax=p_in(ky_AX_BEAM)
      bx=p_in(ky_BX_BEAM)
      ay=p_in(ky_AY_BEAM)
      by=p_in(ky_BY_BEAM)
      emx=p_in(ky_EMIX_BEAM)
      emy=p_in(ky_EMIY_BEAM)
      sigz=p_in(ky_SIGZ_BEAM)
      sige=p_in(ky_DP_BEAM)
      xa=p_in(ky_XANGLE_BEAM)
      emz=sigz*sige;
      bz=sigz**2/emz;
      sigx=sqrt(bx*emx)
      sigy=sqrt(by*emy)
      pa=max(1.d0,xa*sigz/sigx);
      fact=0.1d0/\(pa,pa,pa^2\);
      dc=\(sigx,sigy,sigz\)*fact;
      dd=dc/\(bx,by,bz\);
      return
      end





      
