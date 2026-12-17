      module temw
      use tffitcode
      implicit none

      private

      integer*4 , public, parameter ::
     $     ipdx=1,ipdpx=2,ipdy=3,ipdpy=4,ipdz=5,ipddp=6,
     $     ipnx=7,ipny=8,ipnz=9,
     $     ipu0=10,ipvceff=11,iptrf0=12,ipalphap=13,ipdleng=14,
     $     ipbh=15,ipdampx=16,ipdampy=17,ipdampz=18,
     $     ipjx=19,ipjy=20,ipjz=21,
     $     ipemx=22,ipemy=23,ipemz=24,ipsige=25,ipsigz=26,
     $     ipheff=27,ipdnux=28,ipdnuy=29,ipdnuz=30,
     $     iptwiss=31,iptws0=iptwiss-1,
     $     ipnnup=iptwiss+ntwissfun,iptaup=ipnnup+1,
     $     ippolx=iptaup+1,ippoly=ippolx+1,ippolz=ippoly+1,
     $     ipequpol=ippolz+1,ipequpol2=ipequpol+1,
     $     ipequpol4=ipequpol2+1,ipequpol6=ipequpol4+1,
     $     ipnup=ipequpol6+1,iprevf=ipnup+1,
     $     nparams=iprevf

c     inverse normal ccordinate at the origin (normal -> physical)
      real(8), public :: r(6, 6) = RESHAPE((/
     $     1.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 1.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 1.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 1.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 0.d0, 1.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 1.d0/),
     $     (/6, 6/))

c     Inverse matrix of r: NormalCoordinate (physical -> normal)
      real(8), public :: ri(6, 6) = RESHAPE((/
     $     1.d0, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 1.d0, 0.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 1.d0, 0.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 1.d0, 0.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 0.d0, 1.d0, 0.d0,
     $     0.d0, 0.d0, 0.d0, 0.d0, 0.d0, 1.d0/),
     $     (/6, 6/))

      real*8 , public::dsg(6)

      type iaemit
      sequence
      integer*8 iatr,iacod,iamat,iabmi
      end type

      type (iaemit) ,public,parameter::
     $     iaez=iaemit(int8(0),int8(0),int8(0),int8(0))
c     $     iaez%iatr=int8(0),iaez%iacod=int8(0),
c     $     iaez%iamat=int8(0),iaez%iabmi=int8(0)

      real*8 , public :: transr(6,6),codr0(6),bzhr0,bsir0
      real*8 , public :: gintd(3)
      real(8), public :: eemx,eemy,eemz,
     $     emxmin,emymin,emzmin,emxmax,emymax,emzmax,
     $     emxr,emyr,emzr,emx0,emy0,emz0,demin,
     $     equpol(3),spinmu,code(6)
      real(8), public :: bh,heff,phirf,omegaz,sige,sigz
      complex*16 , public :: ceig0(6)
      logical*4, public :: normali, initemip=.true.,
     $     initr,calint,caltouck,fndcod,synchm,epi,beamplt
      real*8 , parameter :: toln=0.1d0

      character*10, parameter ::
     $     label1(6)=['        X ','       Px ','        Y ',
     1                '       Py ','        Z ','       Pz '],
     $     label2(6)=['        x ','    px/p0 ','        y ',
     1                '    py/p0 ','        z ','    dp/p0 ']

      public :: tfetwiss,etwiss2ri,tfnormalcoord,toln,
     $     tfinitemip,tsetr0,ritmtwiss,tfpowermatr,tnorm,
     $     label1,label2,tfinibeam,tmulbs,iaemit

      contains

      subroutine tsetr0(trans,cod,bzh,bsi0)
      implicit none
      real*8 ,intent(in)::trans(6,6),cod(6),bzh,bsi0
c     cod are canonical momenta!
      codr0=cod
      transr=trans
      bzhr0=bzh
      bsir0=bsi0
      return
      end subroutine

      subroutine tfinitemip
      use tfstk
      implicit none
      type (sad_descriptor) kx
      integer*4 irtc
      character*2 strfromis
      if( .not. initemip)then
        return
      endif
      call tfevals('BeginPackage[emit$`];Begin[emit$`]',kx,irtc)
      call tfevals(
     $'nparams='//strfromis(nparams)//
     $';ipdx='//strfromis(ipdx)//
     $';ipdpx='//strfromis(ipdpx)//
     $';ipdy='//strfromis(ipdy)//
     $';ipdpy='//strfromis(ipdpy)//
     $';ipdz='//strfromis(ipdz)//
     $';ipddp='//strfromis(ipddp)//
     $';ipnx='//strfromis(ipnx)//
     $';ipny='//strfromis(ipny)//
     $';ipnz='//strfromis(ipnz)//
     $';ipu0='//strfromis(ipu0)//
     $';ipvceff='//strfromis(ipvceff)//
     $';iptrf0='//strfromis(iptrf0)//
     $';ipalphap='//strfromis(ipalphap)//
     $';ipdleng='//strfromis(ipdleng)//
     $';ipbh='//strfromis(ipbh)//
     $';ipheff='//strfromis(ipheff)//
     $';iptwiss='//strfromis(iptwiss)//
     $';iptws0='//strfromis(iptws0)//
     $';ipdampx='//strfromis(ipdampx)//
     $';ipdampy='//strfromis(ipdampy)//
     $';ipdampz='//strfromis(ipdampz)//
     $';ipdnux='//strfromis(ipdnux)//
     $';ipdnuy='//strfromis(ipdnuy)//
     $';ipdnuz='//strfromis(ipdnuz)//
     $';ipjx='//strfromis(ipjx)//
     $';ipjy='//strfromis(ipjy)//
     $';ipjz='//strfromis(ipjz)//
     $';ipemx='//strfromis(ipemx)//
     $';ipemy='//strfromis(ipemy)//
     $';ipemz='//strfromis(ipemz)//
     $';ipsige='//strfromis(ipsige)//
     $';ipsigz='//strfromis(ipsigz)//
     $';ipnnup='//strfromis(ipnnup)//
     $';iptaup='//strfromis(iptaup)//
     $';ippolx='//strfromis(ippolx)//
     $';ippoly='//strfromis(ippoly)//
     $';ippolz='//strfromis(ippolz)//
     $';ipequpol='//strfromis(ipequpol)//
     $';ipequpol2='//strfromis(ipequpol2)//
     $';ipequpol4='//strfromis(ipequpol4)//
     $';ipequpol6='//strfromis(ipequpol6)//
     $';ipnup='//strfromis(ipnup)//
     $';iprevf='//strfromis(iprevf)//
     $';SetAttributes[{'//
     $ 'nparams,ipdx,ipdpx,ipdy,ipdpy,ipdz,ipddp,'//
     $ 'ipnx,ipny,ipnz,'//
     $ 'ipu0,ipvceff,iptrf0,ipalphap,ipdleng,'//
     $ 'ipbh,ipheff,iptwiss,ipdampx,ipdampy,ipdampz,'//
     $ 'ipdnux,ipdnuy,ipdnuz,ipjx,ipjy,ipjz,'//
     $ 'ipemx,ipemy,ipemz,ipsige,ipsigz,iptaup,ipnup,'//
     $ 'ippolx,ippoly,ippolz,'//
     $ 'ipequpol,ipequpol2,ipequpol4,ipequpol6,'//
     $ 'ipnup,iprevf'//
     $ '},Constant];'//
     $ 'End[];EndPackage[];',kx,irtc)
c      call tfdebugprint(kx,'initemip',1)
      initemip=.false.
      return
      end subroutine

      function ritmtwiss(isp1,irtc) result(kx)
      use ffs
      use maloc, only:tfl2m
      use sad_basics
      implicit none
      type (sad_descriptor) kx
      integer*4 ,intent(in):: isp1
      integer*4 ,intent(out):: irtc
      type (sad_rlist),pointer :: kri,klx
      type (sad_dlist),pointer :: ktm
      real*8 trans(6,6),ri(6,6),cod(6)
      integer*4 n,m
      integer*4 itfmessage
      logical*4 cmplm,realm,vec,normal
c      write(*,*)'ritmtwiss ',isp-isp1
      irtc=0
      if(isp /= isp1+2)then
        go to 9000
      endif
      if(.not. tfreallistq(dtastk(isp1+1),kri))then
        go to 9100
      endif
      ri=etwiss2ri(kri%rbody(1:ntwissfun),normal)
      call tfmatrixmaybeq(dtastk(isp1+2),cmplm,realm,vec,n,m,ktm)
      if(n /= m .or. n /= 6 .or. .not. realm)then
        go to 9200
      endif
      call tfl2m(ktm,trans,6,6,.false.)
      trans=matmul(ri,tinv6(trans))
      cod=kri%rbody(mfitdx:mfitddp)
      kx=kxavaloc(-1,ntwissfun,klx)
      klx%rbody(1:ntwissfun)=tfetwiss(trans,cod,normal)
      klx%rbody(mfitnx)=klx%rbody(mfitnx)+kri%rbody(mfitnx)
      klx%rbody(mfitny)=klx%rbody(mfitny)+kri%rbody(mfitny)
      klx%rbody(mfitnz)=klx%rbody(mfitnz)+kri%rbody(mfitnz)
      return
 9000 irtc=itfmessage(9,'General::narg','"2"')
      return
 9100 irtc=itfmessage(9,'General::wrongval','"Initial optics param for #1"')
      return
 9200 irtc=itfmessage(9,'General::wrongval','"6 x 6 transfer matrix for #2"')
      return
      end function ritmtwiss

      real*8 function tfetwiss(r,cod,normi) result(twiss)
      use ffs
      implicit none
      real*8 , intent(in):: r(6,6),cod(6)
      dimension twiss(ntwissfun)
      real*8 hi(6,6)
      real*8 ax,ay,az,axy,f,detm,his(4),
     $     uz11,uz12,uz21,uz22,
     $     hx11,hx12,hx21,hx22,
     $     hy11,hy12,hy21,hy22,
     $     r11,r12,r21,r22,
     $     crx,cry,crz,cx,cy,cz,sx,sy,sz,
     $     bx21,bx22,by21,by22,bz21,bz22
      logical*4 normal
      logical*4 , intent(in) :: normi
c      write(*,'(a,1p5g15.7)')'tfetwiss ',r(5,5),r(5,6),r(6,5),r(6,6),
c     $     r(5,5)*r(6,6)-r(6,5)*r(5,6)
      az=sqrt(r(5,5)*r(6,6)-r(6,5)*r(5,6))
      uz11=r(5,5)/az
      uz12=r(5,6)/az
      uz21=r(6,5)/az
      uz22=r(6,6)/az
      hx11= r(6,2)*uz11-r(5,2)*uz21
      hx12= r(6,2)*uz12-r(5,2)*uz22
      hx21=-r(6,1)*uz11+r(5,1)*uz21
      hx22=-r(6,1)*uz12+r(5,1)*uz22
      hy11= r(6,4)*uz11-r(5,4)*uz21
      hy12= r(6,4)*uz12-r(5,4)*uz22
      hy21=-r(6,3)*uz11+r(5,3)*uz21
      hy22=-r(6,3)*uz12+r(5,3)*uz22
      f=1.d0/(1.d0+az)
      ax=1.d0-(hx11*hx22-hx21*hx12)*f
      ay=1.d0-(hy11*hy22-hy21*hy12)*f
      hi(2,2)=ax
      hi(1,2)=0.d0
      hi(4,2)= (hx12*hy21-hx11*hy22)*f
      hi(3,2)=-(-hx12*hy11+hx11*hy12)*f
      hi(6,2)=-hx11
      hi(5,2)= hx12
      hi(2,1)= 0.d0
      hi(1,1)= ax
      hi(4,1)=-(hx22*hy21-hx21*hy22)*f
      hi(3,1)=(-hx22*hy11+hx21*hy12)*f
      hi(6,1)= hx21
      hi(5,1)=-hx22
      hi(2,4)= hi(3,1)
      hi(1,4)=-hi(3,2)
      hi(4,4)= ay
      hi(3,4)= 0.d0
      hi(6,4)=-hy11
      hi(5,4)= hy12
      hi(2,3)=-hi(4,1)
      hi(1,3)= hi(4,2)
      hi(4,3)= 0.d0
      hi(3,3)= ay
      hi(6,3)= hy21
      hi(5,3)=-hy22
      hi(2,6)= hx22
      hi(1,6)= hx21
      hi(4,6)= hy22
      hi(3,6)= hy21
      hi(6,6)= az
      hi(5,6)= 0.d0
      hi(2,5)= hx12
      hi(1,5)= hx11
      hi(4,5)= hy12
      hi(3,5)= hy11
      hi(6,5)= 0.d0
      hi(5,5)= az
      hi=matmul(r,hi)
c      call tmultr(hi,r,6)
c      write(*,*)'tfetwiss-3'
      detm=(hi(1,1)*hi(2,2)-hi(2,1)*hi(1,2)
     $     +hi(3,3)*hi(4,4)-hi(4,3)*hi(3,4))*.5d0
c      write(*,'(a,1p6g15.7)')'tfetwiss-4 ',detm,ax,ay,az,f,xyth
      normal=detm > xyth
      if(.not. normal)then
        his=hi(1,1:4)
        hi(1,1:4)=hi(3,1:4)
        hi(3,1:4)=his
        his=hi(2,1:4)
        hi(2,1:4)=hi(4,1:4)
        hi(4,1:4)=his
        detm=(hi(1,1)*hi(2,2)-hi(2,1)*hi(1,2)
     $       +hi(3,3)*hi(4,4)-hi(4,3)*hi(3,4))*.5d0
      endif
      axy=sqrt(detm)
      r11=( hi(4,4)*hi(3,1)-hi(3,4)*hi(4,1))/axy
      r12=( hi(4,4)*hi(3,2)-hi(3,4)*hi(4,2))/axy
      r21=(-hi(4,3)*hi(3,1)+hi(3,3)*hi(4,1))/axy
      r22=(-hi(4,3)*hi(3,2)+hi(3,3)*hi(4,2))/axy
      crx=hypot(hi(1,2),hi(2,2))
c      crx=sqrt(hi(1,2)**2+hi(2,2)**2)
      cx= hi(2,2)/crx
      sx=-hi(1,2)/crx
      bx21=(-sx*hi(1,1)+cx*hi(2,1))/axy
      bx22=crx/axy
      cry=hypot(hi(3,4),hi(4,4))
c      cry=sqrt(hi(3,4)**2+hi(4,4)**2)
      cy= hi(4,4)/cry
      sy=-hi(3,4)/cry
      by21=(-sy*hi(3,3)+cy*hi(4,3))/axy
      by22=cry/axy
      crz=hypot(uz12,uz22)
c      crz=sqrt(uz12**2+uz22**2)
      cz= uz22/crz
      sz=-uz12/crz
      bz21=-sz*uz11+cz*uz21
      bz22=crz
      twiss(mfitr1)=r11
      twiss(mfitr2)=r12
      twiss(mfitr3)=r21
      twiss(mfitr4)=r22
      if(.not. normi)then
        normal=.not. normal
      endif
      if(normal)then
        twiss(mfitax)= bx21*bx22
        twiss(mfitbx)= bx22**2
        twiss(mfitnx)= atan2(sx,cx)
        twiss(mfitay)= by21*by22
        twiss(mfitby)= by22**2
        twiss(mfitny)= atan2(sy,cy)
        twiss(mfitex)= axy*hx12-r22*hy12+r12*hy22
        twiss(mfitepx)= axy*hx22+r21*hy12-r11*hy22
        twiss(mfitey) = axy*hy12+r11*hx12+r12*hx22
        twiss(mfitepy)=axy*hy22+r21*hx12+r22*hx22
        twiss(mfitdetr)=r11*r22-r12*r21
        twiss(mfitzx) =axy*hx11-r22*hy11+r12*hy21
        twiss(mfitzpx)=axy*hx21+r21*hy11-r11*hy21
        twiss(mfitzy) =axy*hy11+r11*hx11+r12*hx21
        twiss(mfitzpy)=axy*hy21+r21*hx11+r22*hx21
      else
        twiss(mfitay)= bx21*bx22
        twiss(mfitby)= bx22**2
        twiss(mfitny)= atan2(sx,cx)
        twiss(mfitax)= by21*by22
        twiss(mfitbx)= by22**2
        twiss(mfitnx)= atan2(sy,cy)
        twiss(mfitey)= axy*hx12-r22*hy12+r12*hy22
        twiss(mfitepy)= axy*hx22+r21*hy12-r11*hy22
        twiss(mfitex) = axy*hy12+r11*hx12+r12*hx22
        twiss(mfitepx)=axy*hy22+r21*hx12+r22*hx22
        twiss(mfitdetr)=1.d0+xyth-r11*r22+r12*r21
        twiss(mfitzy) =axy*hx11-r22*hy11+r12*hy21
        twiss(mfitzpy)=axy*hx21+r21*hy11-r11*hy21
        twiss(mfitzx) =axy*hy11+r11*hx11+r12*hx21
        twiss(mfitzpx)=axy*hy21+r21*hx11+r22*hx21
      endif
      twiss(mfitdx:mfitddp)=cod
      twiss(mfitaz)=bz21*bz22
      twiss(mfitbz)=bz22**2
      twiss(mfitnz)=atan2(sz,cz)
      return
      end function

      real*8 function etwiss2ri(twiss1,normal) result(ria)
      use ffs
      implicit none
      real*8 , intent(in)::twiss1(ntwissfun)
      logical*4 ,intent(out):: normal
      dimension ria(6,6)
      real*8 h(4,6),br(4,4),
     $     hx11,hx12,hx21,hx22,
     $     hy11,hy12,hy21,hy22,
     $     ex,epx,ey,epy,zx,zpx,zy,zpy,
     $     r1,r2,r3,r4,amu,detr,sqrbx,sqrby,sqrbz,aa,
     $     ax,ay,az,dethx,dethy,amux,amuy,azz
      r1=twiss1(mfitr1)
      r2=twiss1(mfitr2)
      r3=twiss1(mfitr3)
      r4=twiss1(mfitr4)
      detr=twiss1(mfitdetr)
      normal=detr < 1.d0
c      write(*,'(a,l2,1p10g12.4)')'etwiss2ri-1 ',normal,detr,r1,r2,r3,r4
      if(normal)then
        amu=sqrt(1.d0-detr)
        ex =twiss1(mfitex)
        epx=twiss1(mfitepx)
        ey =twiss1(mfitey)
        epy=twiss1(mfitepy)
        zx =twiss1(mfitzx)
        zpx=twiss1(mfitzpx)
        zy =twiss1(mfitzy)
        zpy=twiss1(mfitzpy)
        sqrbx=sqrt(twiss1(mfitbx))
        ax=twiss1(mfitax)
        sqrby=sqrt(twiss1(mfitby))
        ay=twiss1(mfitay)
      else
        amu=sqrt(1.d0-r1*r4+r2*r3)
        ey =twiss1(mfitex)
        epy=twiss1(mfitepx)
        ex =twiss1(mfitey)
        epx=twiss1(mfitepy)
        zy =twiss1(mfitzx)
        zpy=twiss1(mfitzpx)
        zx =twiss1(mfitzy)
        zpx=twiss1(mfitzpy)
        sqrby=sqrt(twiss1(mfitbx))
        ay=twiss1(mfitax)
        sqrbx=sqrt(twiss1(mfitby))
        ax=twiss1(mfitay)
      endif
      sqrbz=sqrt(twiss1(mfitbz))
      az=twiss1(mfitaz)
      hx11=amu*zx -r2*zpy+r4*zy
      hx12=amu*ex -r2*epy+r4*ey
      hx21=amu*zpx+r1*zpy-r3*zy
      hx22=amu*epx+r1*epy-r3*ey
      hy11=amu*zy -r2*zpx-r1*zx
      hy12=amu*ey -r2*epx-r1*ex
      hy21=amu*zpy-r4*zpx-r3*zx
      hy22=amu*epy-r4*epx-r3*ex
      dethx=hx11*hx22-hx21*hx12
      dethy=hy11*hy22-hy21*hy12
      azz=sqrt(1.d0-dethx-dethy)
      aa=1.d0/(1.d0+azz)
      amux=1.d0-dethx*aa
      amuy=1.d0-dethy*aa
c      write(*,'(a,l2,1p10g12.4)')'etwiss2ri ',normal,detr,r1,r2,r3,r4,amux,dethx,aa,azz
      h(1,1)=amux
      h(1,2)=0.d0
      h(1,3)=( hx12*hy21-hx11*hy22)*aa
      h(1,4)=(-hx12*hy11+hx11*hy12)*aa
      h(1,5)=-hx11
      h(1,6)=-hx12
      h(2,1)=0.d0
      h(2,2)=amux
      h(2,3)=( hx22*hy21-hx21*hy22)*aa
      h(2,4)=(-hx22*hy11+hx21*hy12)*aa
      h(2,5)=-hx21
      h(2,6)=-hx22
      h(3,1)= h(2,4)
      h(3,2)=-h(1,4)
      h(3,3)=amuy
      h(3,4)=0.d0
      h(3,5)=-hy11
      h(3,6)=-hy12
      h(4,1)=-h(2,3)
      h(4,2)= h(1,3)
      h(4,3)=0.d0
      h(4,4)=amuy
      h(4,5)=-hy21
      h(4,6)=-hy22
      ria(5,1)= hx22
      ria(5,2)=-hx12
      ria(5,3)= hy22
      ria(5,4)=-hy12
      ria(5,5)=azz
      ria(5,6)=0.d0
      ria(6,1)=-hx21
      ria(6,2)= hx11
      ria(6,3)=-hy21
      ria(6,4)= hy11
      ria(6,5)=0.d0
      ria(6,6)=azz
      br(1,1)= amu/sqrbx
      br(1,2)=0.d0
      br(1,3)=-r4/sqrbx
      br(1,4)= r2/sqrbx
      br(2,1)= amu*ax/sqrbx
      br(2,2)= amu*sqrbx
      br(2,3)= r3*sqrbx-r4*ax/sqrbx
      br(2,4)= r2*ax/sqrbx-r1*sqrbx
      br(3,1)= r1/sqrby
      br(3,2)= r2/sqrby
      br(3,3)= amu/sqrby
      br(3,4)=0.d0
      br(4,1)= r1*ay/sqrby+r3*sqrby
      br(4,2)= r2*ay/sqrby+r4*sqrby
      br(4,3)= amu*ay/sqrby
      br(4,4)= amu*sqrby
      ria(1,1)=br(1,1)*h(1,1)+br(1,2)*h(2,1)
     $       +br(1,3)*h(3,1)+br(1,4)*h(4,1)
      ria(1,2)=br(1,1)*h(1,2)+br(1,2)*h(2,2)
     $       +br(1,3)*h(3,2)+br(1,4)*h(4,2)
      ria(1,3)=br(1,1)*h(1,3)+br(1,2)*h(2,3)
     $       +br(1,3)*h(3,3)+br(1,4)*h(4,3)
      ria(1,4)=br(1,1)*h(1,4)+br(1,2)*h(2,4)
     $       +br(1,3)*h(3,4)+br(1,4)*h(4,4)
      ria(1,5)=br(1,1)*h(1,5)+br(1,2)*h(2,5)
     $       +br(1,3)*h(3,5)+br(1,4)*h(4,5)
      ria(1,6)=br(1,1)*h(1,6)+br(1,2)*h(2,6)
     $       +br(1,3)*h(3,6)+br(1,4)*h(4,6)
      ria(2,1)=br(2,1)*h(1,1)+br(2,2)*h(2,1)
     $       +br(2,3)*h(3,1)+br(2,4)*h(4,1)
      ria(2,2)=br(2,1)*h(1,2)+br(2,2)*h(2,2)
     $       +br(2,3)*h(3,2)+br(2,4)*h(4,2)
      ria(2,3)=br(2,1)*h(1,3)+br(2,2)*h(2,3)
     $       +br(2,3)*h(3,3)+br(2,4)*h(4,3)
      ria(2,4)=br(2,1)*h(1,4)+br(2,2)*h(2,4)
     $       +br(2,3)*h(3,4)+br(2,4)*h(4,4)
      ria(2,5)=br(2,1)*h(1,5)+br(2,2)*h(2,5)
     $       +br(2,3)*h(3,5)+br(2,4)*h(4,5)
      ria(2,6)=br(2,1)*h(1,6)+br(2,2)*h(2,6)
     $       +br(2,3)*h(3,6)+br(2,4)*h(4,6)
      ria(3,1)=br(3,1)*h(1,1)+br(3,2)*h(2,1)
     $       +br(3,3)*h(3,1)+br(3,4)*h(4,1)
      ria(3,2)=br(3,1)*h(1,2)+br(3,2)*h(2,2)
     $       +br(3,3)*h(3,2)+br(3,4)*h(4,2)
      ria(3,3)=br(3,1)*h(1,3)+br(3,2)*h(2,3)
     $       +br(3,3)*h(3,3)+br(3,4)*h(4,3)
      ria(3,4)=br(3,1)*h(1,4)+br(3,2)*h(2,4)
     $       +br(3,3)*h(3,4)+br(3,4)*h(4,4)
      ria(3,5)=br(3,1)*h(1,5)+br(3,2)*h(2,5)
     $       +br(3,3)*h(3,5)+br(3,4)*h(4,5)
      ria(3,6)=br(3,1)*h(1,6)+br(3,2)*h(2,6)
     $       +br(3,3)*h(3,6)+br(3,4)*h(4,6)
      ria(4,1)=br(4,1)*h(1,1)+br(4,2)*h(2,1)
     $       +br(4,3)*h(3,1)+br(4,4)*h(4,1)
      ria(4,2)=br(4,1)*h(1,2)+br(4,2)*h(2,2)
     $       +br(4,3)*h(3,2)+br(4,4)*h(4,2)
      ria(4,3)=br(4,1)*h(1,3)+br(4,2)*h(2,3)
     $       +br(4,3)*h(3,3)+br(4,4)*h(4,3)
      ria(4,4)=br(4,1)*h(1,4)+br(4,2)*h(2,4)
     $       +br(4,3)*h(3,4)+br(4,4)*h(4,4)
      ria(4,5)=br(4,1)*h(1,5)+br(4,2)*h(2,5)
     $       +br(4,3)*h(3,5)+br(4,4)*h(4,5)
      ria(4,6)=br(4,1)*h(1,6)+br(4,2)*h(2,6)
     $       +br(4,3)*h(3,6)+br(4,4)*h(4,6)
      ria(5,1:6)=ria(5,1:6)/sqrbz
      ria(6,1:6)=ria(6,1:6)*sqrbz+ria(5,1:6)*az
c      write(*,'(1p6g15.7)')ria
c      write(*,'(1p4g15.7)')br
c      write(*,'(1p4g15.7)')h
      return
      end function

      subroutine tfnormalcoord(isp1,kx,irtc)
      use tfstk
      use ffs
      implicit none
      type (sad_descriptor) ,intent(out):: kx
      integer*4 ,intent(in):: isp1
      integer*4 ,intent(out):: irtc
      integer*4 itfmessage
      logical*4 normal
      type (sad_rlist), pointer :: kl
      if(isp /= isp1+1)then
        irtc=itfmessage(9,'General::narg','"1"')
        return
      endif
      if(.not. tfnumlistqn(dtastk(isp),ntwissfun,kl))then
        irtc=itfmessage(9,'General::wrongtype',
     $       '"Real List of Length 28"')
        return
      endif
      kx=kxm2l(etwiss2ri(kl%rbody(1:ntwissfun),normal),6,6,6,.false.)
      irtc=0
      return
      end subroutine

      subroutine tmulbs(beam,trans1,beamr)
      use tfstk
      use ffs_flag
      use tmacro
      implicit none
      real*8 ,intent(inout):: beam(:)
      real*8 ,intent(in):: trans1(6,6)
c      real*8 ,intent(in),target:: trans(:,:)
c      real*8 , pointer:: trans1(:,:)
c      real*8 ,target::transs(6,6)
      real*8 s(6,6)
      logical*4 ,intent(in):: beamr
      if(irad < 12)then
        return
      endif
        s(1,1:6)=trans1(1:6,1)*beam(1) +trans1(1:6,2)*beam(2)
     1          +trans1(1:6,3)*beam(4) +trans1(1:6,4)*beam(7)
     1          +trans1(1:6,5)*beam(11)+trans1(1:6,6)*beam(16)
        s(2,1:6)=trans1(1:6,1)*beam(2) +trans1(1:6,2)*beam(3)
     1          +trans1(1:6,3)*beam(5) +trans1(1:6,4)*beam(8)
     1          +trans1(1:6,5)*beam(12)+trans1(1:6,6)*beam(17)
        s(3,1:6)=trans1(1:6,1)*beam(4) +trans1(1:6,2)*beam(5)
     1          +trans1(1:6,3)*beam(6) +trans1(1:6,4)*beam(9)
     1          +trans1(1:6,5)*beam(13)+trans1(1:6,6)*beam(18)
        s(4,1:6)=trans1(1:6,1)*beam(7) +trans1(1:6,2)*beam(8)
     1          +trans1(1:6,3)*beam(9) +trans1(1:6,4)*beam(10)
     1          +trans1(1:6,5)*beam(14)+trans1(1:6,6)*beam(19)
        s(5,1:6)=trans1(1:6,1)*beam(11)+trans1(1:6,2)*beam(12)
     1          +trans1(1:6,3)*beam(13)+trans1(1:6,4)*beam(14)
     1          +trans1(1:6,5)*beam(15)+trans1(1:6,6)*beam(20)
        s(6,1:6)=trans1(1:6,1)*beam(16)+trans1(1:6,2)*beam(17)
     1          +trans1(1:6,3)*beam(18)+trans1(1:6,4)*beam(19)
     1          +trans1(1:6,5)*beam(20)+trans1(1:6,6)*beam(21)
c      enddo
        beam(1) =dot_product(s(:,1),trans1(1,:))
        beam(2) =dot_product(s(:,1),trans1(2,:))
        beam(3) =dot_product(s(:,2),trans1(2,:))
        beam(4) =dot_product(s(:,1),trans1(3,:))
        beam(5) =dot_product(s(:,2),trans1(3,:))
        beam(6) =dot_product(s(:,3),trans1(3,:))
        beam(7) =dot_product(s(:,1),trans1(4,:))
        beam(8) =dot_product(s(:,2),trans1(4,:))
        beam(9) =dot_product(s(:,3),trans1(4,:))
        beam(10)=dot_product(s(:,4),trans1(4,:))
        beam(11)=dot_product(s(:,1),trans1(5,:))
        beam(12)=dot_product(s(:,2),trans1(5,:))
        beam(13)=dot_product(s(:,3),trans1(5,:))
        beam(14)=dot_product(s(:,4),trans1(5,:))
        beam(15)=dot_product(s(:,5),trans1(5,:))
        beam(16)=dot_product(s(:,1),trans1(6,:))
        beam(17)=dot_product(s(:,2),trans1(6,:))
        beam(18)=dot_product(s(:,3),trans1(6,:))
        beam(19)=dot_product(s(:,4),trans1(6,:))
        beam(20)=dot_product(s(:,5),trans1(6,:))
        beam(21)=dot_product(s(:,6),trans1(6,:))
       if(calint .and. beamr)then
c         do j=1,6
           s(1,1:6)=trans1(1:6,1)*beam(21+1) +trans1(1:6,2)*beam(21+2)
     1          +trans1(1:6,3)*beam(21+4) +trans1(1:6,4)*beam(21+7)
     1          +trans1(1:6,5)*beam(21+11)+trans1(1:6,6)*beam(21+16)
           s(2,1:6)=trans1(1:6,1)*beam(21+2) +trans1(1:6,2)*beam(21+3)
     1          +trans1(1:6,3)*beam(21+5) +trans1(1:6,4)*beam(21+8)
     1          +trans1(1:6,5)*beam(21+12)+trans1(1:6,6)*beam(21+17)
           s(3,1:6)=trans1(1:6,1)*beam(21+4) +trans1(1:6,2)*beam(21+5)
     1          +trans1(1:6,3)*beam(21+6) +trans1(1:6,4)*beam(21+9)
     1          +trans1(1:6,5)*beam(21+13)+trans1(1:6,6)*beam(21+18)
           s(4,1:6)=trans1(1:6,1)*beam(21+7) +trans1(1:6,2)*beam(21+8)
     1          +trans1(1:6,3)*beam(21+9) +trans1(1:6,4)*beam(21+10)
     1          +trans1(1:6,5)*beam(21+14)+trans1(1:6,6)*beam(21+19)
           s(5,1:6)=trans1(1:6,1)*beam(21+11)+trans1(1:6,2)*beam(21+12)
     1          +trans1(1:6,3)*beam(21+13)+trans1(1:6,4)*beam(21+14)
     1          +trans1(1:6,5)*beam(21+15)+trans1(1:6,6)*beam(21+20)
           s(6,1:6)=trans1(1:6,1)*beam(21+16)+trans1(1:6,2)*beam(21+17)
     1          +trans1(1:6,3)*beam(21+18)+trans1(1:6,4)*beam(21+19)
     1          +trans1(1:6,5)*beam(21+20)+trans1(1:6,6)*beam(21+21)
c         enddo
        beam(21+1) =dot_product(s(:,1),trans1(1,:))
        beam(21+2) =dot_product(s(:,1),trans1(2,:))
        beam(21+3) =dot_product(s(:,2),trans1(2,:))
        beam(21+4) =dot_product(s(:,1),trans1(3,:))
        beam(21+5) =dot_product(s(:,2),trans1(3,:))
        beam(21+6) =dot_product(s(:,3),trans1(3,:))
        beam(21+7) =dot_product(s(:,1),trans1(4,:))
        beam(21+8) =dot_product(s(:,2),trans1(4,:))
        beam(21+9) =dot_product(s(:,3),trans1(4,:))
        beam(21+10)=dot_product(s(:,4),trans1(4,:))
        beam(21+11)=dot_product(s(:,1),trans1(5,:))
        beam(21+12)=dot_product(s(:,2),trans1(5,:))
        beam(21+13)=dot_product(s(:,3),trans1(5,:))
        beam(21+14)=dot_product(s(:,4),trans1(5,:))
        beam(21+15)=dot_product(s(:,5),trans1(5,:))
        beam(21+16)=dot_product(s(:,1),trans1(6,:))
        beam(21+17)=dot_product(s(:,2),trans1(6,:))
        beam(21+18)=dot_product(s(:,3),trans1(6,:))
        beam(21+19)=dot_product(s(:,4),trans1(6,:))
        beam(21+20)=dot_product(s(:,5),trans1(6,:))
        beam(21+21)=dot_product(s(:,6),trans1(6,:))
       endif
       return
       end subroutine

      real*8 function tfinibeam(is) result(beam)
      use sad_main, only:iaidx
      use ffs
      use ffs_pointer,only:twiss
      use tffitcode,only:ntwissfun
      use ffs_flag, only:wspac,intra
      use sad_basics
      implicit none
      dimension beam(21)
      integer*4 ,intent(in):: is
      integer*4 ir
      real*8 ris(6,6),rgetgl1,emmin,emxm,emym
      logical*4 normal
      ris=etwiss2ri(twiss(is,0,1:ntwissfun),normal)
      beam=0.d0
      if(wspac .or. INTRA)then
        emmin=(emx+emy)*rgetgl1('MINCOUP')
        emxm=max(emmin,emx)
        emym=max(emmin,emy)
      else
        emxm=emx
        emym=emy
      endif
      beam(iaidx(1,1))=emxm
      beam(iaidx(2,2))=emxm
      beam(iaidx(3,3))=emym
      beam(iaidx(4,4))=emym
      beam(iaidx(5,5))=emz
      beam(iaidx(6,6))=emz
      ir=irad
      irad=12
      call tmulbs(beam,tinv6(ris),.false.)
      irad=ir
      if(is == 1)then
        ri=ris
        r=tinv6(ri)
      endif
      return
      end function

      subroutine tnorm(r,ceig,lfno)
      implicit none
      integer*4 i,j,jm
      integer*4 ,intent(in):: lfno
      real*8 ,intent(inout):: r(6,6)
      real*8 sa,sb,a,s,cost,sint,s1,s2,s3,v(6,2),ssm,ss,rs(6),ssa
      complex*16 ,intent(out):: ceig(6)
      complex*16 cc
      logical*4 pair
      pair=.true.
      do i=1,5
        if(pair)then
          if(imag(ceig(i)) == 0.d0)then
            ssm=0.d0
            jm=0
            do j=i+1,6
              if(imag(ceig(j)) == 0.d0)then
                ss=r(1,i)*r(2,j)-r(2,i)*r(1,j)+r(3,i)*r(4,j)-r(4,i)*r(3,j)+r(5,i)*r(6,j)-r(6,i)*r(5,j)
                if(abs(ss) > abs(ssm))then
                  ssm=ss
                  jm=j
                endif
              endif
            enddo
            ssa=sqrt(abs(ssm))
            if(jm /= i+1 .and. jm /= 0)then
              rs=r(:,jm)
              r(:,jm)=r(:,i+1)
              r(:,i+1)=rs/ssa
              cc=ceig(jm)
              ceig(jm)=ceig(i+1)
              ceig(i+1)=cc
            elseif(jm == i+1)then
              r(:,i+1)=r(:,i+1)/ssa
            endif
            r(:,i)=r(:,i)/ssa
c            write(*,'(a,2i5,1p10g12.4)')'ssa: ',i,jm,ssm,ssa
c            write(*,'(1p6g15.7)')transpose(r)
            if(ssm < 0.d0)then
c              rs=r(:,i)
c              r(:,i)=r(:,i+1)
c              r(:,i+1)=rs
c              cc=ceig(i)
c              ceig(i)=ceig(i+1)
c              ceig(i+1)=cc
              r(:,i+1)=-r(:,i+1)
            endif
            pair=.false.
          endif
        else
          pair=.true.
        endif
      enddo
      do i=1,5,2
        if(imag(ceig(i)) == 0.d0)then
          sa=sum(r(:,i)**2)
          sb=sum(r(:,i+1)**2)
          a=sqrt(sqrt(sa/sb))
          r(:,i  )=r(:,i  )/a
          r(:,i+1)=r(:,i+1)*a
c          write(*,'(a,i5,1p6g15.7)')'tnorm-a ',i,sa,sb,a
c          write(*,'(1p6g15.7)')transpose(r)
        endif
        s=0.d0
        do j=1,5,2
          s=s+r(j,i)*r(j+1,i+1)-r(j,i+1)*r(j+1,i)
        enddo
        sa=sqrt(abs(s))
        if(s > 0.d0)then
          sb=sa
        elseif(s == 0.d0)then
          if(lfno /= 0)then
            write(lfno,*)'???-tnorm-Unstable transfer matrix.'
          endif
          sa=1.d0
          sb=1.d0
        else
          sb=-sa
          ceig(i  )=conjg(ceig(i  ))
          ceig(i+1)=conjg(ceig(i+1))
        endif
        r(:,i  )=r(:,i  )/sa
        r(:,i+1)=r(:,i+1)/sb
c        write(*,'(a,i5,1p6g15.7)')'tnorm ',i,sa,sb
c        write(*,'(1p6g15.7)')transpose(r)
      enddo
      s1=(r(5,1)*r(6,2)-r(5,2)*r(6,1))**2
      s2=(r(5,3)*r(6,4)-r(5,4)*r(6,3))**2
      s3=(r(5,5)*r(6,6)-r(5,6)*r(6,5))**2
      j=maxloc((/s1,s2,s3/),1)*2-1
      if(j /= 5)then
        v=r(:,5:6)
        r(:,5:6)=r(:,j:j+1)
        r(:,j:j+1)=v
        cc=ceig(5)
        ceig(5)=ceig(j)
        ceig(j)=cc
        cc=ceig(6)
        ceig(6)=ceig(j+1)
        ceig(j+1)=cc
      endif
      s1=(r(1,1)*r(2,2)-r(1,2)*r(2,1))**2
      s2=(r(1,3)*r(2,4)-r(1,4)*r(2,3))**2
      if(s2 > s1)then
        v=r(:,1:2)
        r(:,1:2)=r(:,3:4)
        r(:,3:4)=v
        cc=ceig(1)
        ceig(1)=ceig(3)
        ceig(3)=cc
        cc=ceig(2)
        ceig(2)=ceig(4)
        ceig(4)=cc
      endif
      do i=1,5,2
        if(imag(ceig(i)) /= 0.d0)then
          a=hypot(r(i,i),r(i,i+1))
          cost=r(i,i  )/a
          sint=r(i,i+1)/a
          v(:,1)=r(:,i)
          r(:,i  )= v(:,1)*cost+r(:,i+1)*sint
          r(:,i+1)=-v(:,1)*sint+r(:,i+1)*cost
        else
          if(abs(r(i,i))<abs(r(i,i+1)))then
            rs=r(:,i)
            r(:,i)=r(:,i+1)
            r(:,i+1)=-rs
            cc=ceig(i)
            ceig(i)=ceig(i+1)
            ceig(i+1)=cc
          endif
c          a=r(i,i)
c          if(a /= 0.d0)then
cc            b=r(i,i+1)
cc            r(:,i+1)=r(:,i+1)*a-b*r(:,i)
c            r(:,i+1)=r(:,i+1)*a
c            r(:,i  )=r(:,i  )/a
c          endif
        endif
      enddo
c     call tsymp(r)
      return
      end subroutine

      function tfpowermatr(r0,p) result(x)
      use eeval
      use maloc
      use sad_basics
      use eigen
      use solv
      implicit none
      real*8 ,intent(in):: r0(6,6),p
      real*8 x(6,6)
      type (sad_descriptor) ,save::kpm
      type (sad_dlist) , pointer, save ::klpm
      type (sad_dlist) , pointer ::klx
      data kpm%k /0/
      integer*8 ,save :: ki(6)
      type (sad_descriptor) kx
      integer*4 level,irtc,i
      if(kpm%k == 0)then
        kpm=kxadaloc(0,2,klpm)
        klpm%head=dtfcopy(kxsymbolz('`System`PowerMatrix',19))
        klpm%dbody(1)=dtfcopy(kxm2l(r0,6,6,6,.false.))
        klpm%body(2)=0
        do i=1,6
          ki(i)=ktfaddr(klist(ktfaddr(klpm%body(1))+i))
        enddo
      else
        do i=1,6
c          write(*,'(1p6g15.7)')rlist(ki(i)+1:ki(i)+6)
          rlist(ki(i)+1:ki(i)+6)=r0(i,1:6)
        enddo
      endif
      klpm%rbody(2)=p
c      call tfdebugprint(kpm,'tfpm',7)
      levele=itfuplevel()
      kx=tfleval(klpm,.true.,irtc)
      call descr_dlist(kx,klx)
      call tfl2m(klx,x,6,6,.false.)
c      write(*,'(1p6g15.7)')x
      level=itfdownlevel()
      return
c$$$
c$$$      real*8 r(6,6),ri(6,6),x(6,6)
c$$$      complex*16 ce(6)
c$$$      integer*4 i,n2
c$$$      logical*4 con
c$$$      real*8 ,parameter :: eps=1.d-6
c$$$      r=r0
c$$$      write(*,*)'r0:'
c$$$      write(*,'(1p6g15.7)')transpose(r0)
c$$$      call teigenc(r,ri,ce,6,6)
c$$$c      r=transpose(r)
c$$$      write(*,*)'r:'
c$$$      write(*,'(1p6g15.7)')transpose(r)
c$$$      ce=ce**p
c$$$      write(*,*)'ce:'
c$$$      write(*,'(1p6g15.7)')ce
c$$$      con=.true.
c$$$      do i=1,6
c$$$        if(con)then
c$$$          if(imag(ce(i)) /= 0.d0)then
c$$$            ri(:,i  )=dble(ce(i))*r(:,i  )-imag(ce(i))*r(:,i+1)
c$$$            ri(:,i+1)=dble(ce(i))*r(:,i+1)+imag(ce(i))*r(:,  i)
c$$$            con=.false.
c$$$          else
c$$$            ri(:,i  )=dble(ce(i))*r(:,i)
c$$$          endif
c$$$        else
c$$$          con=.true.
c$$$        endif
c$$$      enddo
c$$$      write(*,*)'ri:'
c$$$      write(*,'(1p6g15.7)')transpose(ri)
c$$$      call tsolvm(r,ri,x,6,1.d-8,.false.)
c$$$      x=transpose(x)
c$$$      write(*,*)'x: '
c$$$      write(*,'(1p6g15.7)')transpose(x)
c$$$      return
      end function tfpowermatr

      end module temw
