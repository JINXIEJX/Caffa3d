subroutine gradfi(k,fi,dfx,dfy，DFZ)
!###############################################################
! c     this routine calculates the components of the gradient
! c     vector of a scalar fi at the cv center, using conservative
! c     scheme based on the gauss theorem; see sect. 8.6 for
! c     details. fie are values at east side, fin at north side.
! c     contributions from boundary faces are calculated in a
! c     separate loops...
! c===============================================================
include 'param.inc'
include 'indexc.inc'
include 'var.inc'
include 'logic.inc'
include 'geo.inc'
include 'bound.inc'
dimension fi(nxyZa),dfx(nxyZa),dfy(nxyZa),dfZ(nxyZa)
!
!.....set indices, initialize old gradient
!
ijst=1
ijen=nij
!

dfxo(ij)=0.; dfyo(ij)=0. ; dfZo(ij)=0.

!
!.....start iterative calculation of gradients
!
do lc=1,nigrad
!
!.......initialize new gradient
!
	dfx(ij)=0.; dfy(ij)=0.; dfZ(ij)=0.

!
!.......contribution from inner east sides
!
do i=2,nim-1
do ij=li(i+ist)+2,li(i+ist)+njm
call gradco(fi,dfx,dfy,fx(ij),ij,ij+nj,ij,ij-1)
end do
end do
!
!.......contribution from inner north sides
!
do i=2,nim
do ij=li(i+ist)+2,li(i+ist)+njm-1
call gradco(fi,dfx,dfy,fy(ij),ij,ij+1,ij-nj,ij)
end do
end do
!
!.......contribution from inlet boundaries
!
do i=1,ninl
call gradbc(ijpi(i),iji(i),iji1(i),iji2(i),dfx,dfy,fi)
end do

if(injection)then
do i=1,nhtm
	call gradbc(ijph(i),ijh(i),ijh1(i),ijh2(i),dfx,dfy,fi)
end do
endif
!
!.......contribution from outlet boundaries
!
do i=1,nout
call gradbc(ijpo(i),ijo(i),ijo1(i),ijo2(i),dfx,dfy,fi)
end do
!
!.......contribution from symmetry boundaries
!
do i=1,nsym
call gradbc(ijps(i),ijs(i),ijs1(i),ijs2(i),dfx,dfy,fi)
end do
!
!.......contribution from wall boundaries
!
do i=1,nwal
call gradbc(ijpw(i),ijw(i),ijw1(i),ijw2(i),dfx,dfy,fi)
end do
!
!.......axisymmetric contribution (front and rear cell face)
!
if(laxis) then
do i=2,nim
do ij=li(i+ist)+2,li(i+ist)+njm
area=0.5*((x(ij)-x(ij-nj-1))*(y(ij-nj)-y(ij-1))- &
&                  (y(ij)-y(ij-nj-1))*(x(ij-nj)-x(ij-1)))
dfy(ij)=dfy(ij)-fi(ij)*area
end do
end do
endif

!
!.......calculate gradient components at cv-centers
!
do i=2,nim
do ij=li(i+ist)+2,li(i+ist)+njm
dfx(ij)=dfx(ij)/vol(ij)
dfy(ij)=dfy(ij)/vol(ij)
end do
end do
!
!.......set old gradient = new gradient for the next iteration
!
if(lc.ne.nigrad) then
do ij=ijst,ijen
dfxo(ij)=dfx(ij)
dfyo(ij)=dfy(ij)
end do
endif
!
end do
!
return
end


!###############################################################
      SUBROUTINE GRADCOLOOP(KSTTT,ISTTT,MKM,MIM,MJM,NPN,
     *           FI,DFX,DFY,DFZ,FACV,XXC,YYC,ZZC,XCR,YCR,ZCR)
!###############################################################
!     This routine calculates contribution to the gradient
!     vector of a scalar FI at the CV center, arising from
!     inner cell faces (cell-face value of FI times the 
!     corresponding component of the surface vector).
!
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
!
!     This 'gradcoloop' routine substitutes gradco for the inner
!     cells. It incorporates de I,J,K loops, rather than being
!     called once for each node, so that it reduces the overhead
!     with significant savings ( gradient computations are 40%
!     faster this way ). G. Usera 29/Oct/2004      
!
!===============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'propcell3d.inc'
      INCLUDE 'gradold3d.inc'
      DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA),
     *          XXC(NXYZA),YYC(NXYZA),ZZC(NXYZA),
     *          XCR(NXYZA),YCR(NXYZA),ZCR(NXYZA),
     *          FACV(NXYZA)
!
!.....LOOP THROUGH NODES
!
      DO K=2,MKM
      DO I=2,MIM
      DO J=2,MJM
        IJP=LKBK(K+KSTTT)+LIBK(I+ISTTT)+J
        IJN=IJP+NPN
!
!.....COORDINATES OF POINT ON THE LINE CONNECTING CENTER AND NEIGHBOR,
!     OLD GRADIENT VECTOR COMPONENTS INTERPOLATED FOR THIS LOCATION
!
        FAC=FACV(IJP)
        FACP=1.-FAC
        XI=XC(IJN)*FAC+XC(IJP)*FACP
        YI=YC(IJN)*FAC+YC(IJP)*FACP
        ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
        DFXI=DFXO(IJN)*FAC+DFXO(IJP)*FACP
        DFYI=DFYO(IJN)*FAC+DFYO(IJP)*FACP
        DFZI=DFZO(IJN)*FAC+DFZO(IJP)*FACP
!
!.....VARIABLE VALUE AT THE CELL-FACE CENTER
!
        FIE=FI(IJN)*FAC+FI(IJP)*FACP
     *     +DFXI*(XXC(IJP)-XI)+DFYI*(YYC(IJP)-YI)
     *     +DFZI*(ZZC(IJP)-ZI)
!
!.....GRADIENT CONTRIBUTION FROM CELL FACE
!
        DFXE=FIE*XCR(IJP)
        DFYE=FIE*YCR(IJP)
        DFZE=FIE*ZCR(IJP)
!
!.....ACCUMULATE CONTRIBUTION AT CELL CENTER AND NEIGHBOR
!
        DFX(IJP)=DFX(IJP)+DFXE
        DFY(IJP)=DFY(IJP)+DFYE
        DFZ(IJP)=DFZ(IJP)+DFZE
        DFX(IJN)=DFX(IJN)-DFXE
        DFY(IJN)=DFY(IJN)-DFYE
        DFZ(IJN)=DFZ(IJN)-DFZE
!
      END DO
      END DO
      END DO
!
      RETURN
      END