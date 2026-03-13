subro tine gradfi(k,fi,dfx,dfy，DFZ) ##########################################################
! c   this routine calculates the components of the gradient
! c   vector of a scalar fi at the cv center, using conservative
! c   scheme based on the gauss theorem; see sect. 8.6 for
! c   details. fie are values at east side, fin at north side.
! c   contributions from boundary faces are calculated in a
! c   separate loops... ============================================================ e 'param.inc' e 'indexc.inc' e 'var.inc' e 'logic.inc' e 'geo.inc' e 'bound.inc' ion fi(nxyZa),dfx(nxyZa),dfy(nxyZa),dfZ(nxyZa)
  set indices, initialize old gradient
  ij
  

dfxo( j)=0.; dfyo(ij)=0. ; dfZo(ij)=0.

  start iterative calculation of gradients
  1,nigrad
  ..initialize new gradient
  j)=0.; dfy(ij)=0.; dfZ(ij)=0.

  ..contribution from inner east sides
  ,nim-1 li(i+ist)+2,li(i+ist)+njm
!all gradco(fi,dfx,dfy,fx(ij),ij,ij+nj,ij,ij-1)
end d 
  ..contribution from inner north sides
  ,nim li(i+ist)+2,li(i+ist)+njm-1
!all gradco(fi,dfx,dfy,fy(ij),ij,ij+1,ij-nj,ij)
end d 
  ..contribution from inlet boundaries
  ,ninl
!all gradbc(ijpi(i),iji(i),iji1(i),iji2(i),dfx,dfy,fi)
end d 

if(in ection)then ,nhtm
call  gradbc(ijph(i),ijh(i),ijh1(i),ijh2(i),dfx,dfy,fi)
endif 
  ..contribution from outlet boundaries
  ,nout
!all gradbc(ijpo(i),ijo(i),ijo1(i),ijo2(i),dfx,dfy,fi)
end d 
  ..contribution from symmetry boundaries
  ,nsym
!all gradbc(ijps(i),ijs(i),ijs1(i),ijs2(i),dfx,dfy,fi)
end d 
  ..contribution from wall boundaries
  ,nwal
!all gradbc(ijpw(i),ijw(i),ijw1(i),ijw2(i),dfx,dfy,fi)
end d 
  ..axisymmetric contribution (front and rear cell face)
  is) then ,nim li(i+ist)+2,li(i+ist)+njm
area= .5*((x(ij)-x(ij-nj-1))*(y(ij-nj)-y(ij-1))- &
&     (y(ij)-y(ij-nj-1))*(x(ij-nj)-x(ij-1))) )=dfy(ij)-fi(ij)*area
endif 

  ..calculate gradient components at cv-centers
  ,nim li(i+ist)+2,li(i+ist)+njm )=dfx(ij)/vol(ij) )=dfy(ij)/vol(ij)
  ..set old gradient = new gradient for the next iteration
  ne.nigrad) then ijst,ijen j)=dfx(ij) j)=dfy(ij)
endif 
  
  
  


!#### ##########################################################
  SUBROUTINE GRADCOLOOP(KSTTT,ISTTT,MKM,MIM,MJM,NPN, FI,DFX,DFY,DFZ,FACV,XXC,YYC,ZZC,XCR,YCR,  &
      ZCR) ##########################################################
  USE caffa3d_module
  IMPLICIT NONE
!     This routine calculates contribution to the gradient
!     vector of a scalar FI at the CV center, arising from
!     inner cell faces (cell-face value of FI times the
!     corresponding component of the surface vector).
  
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
  
!     This 'gradcoloop' routine substitutes gradco for the inner
!     cells. It incorporates de I,J,K loops, rather than being
!     called once for each node, so that it reduces the overhead
!     with significant savings ( gradient computations are 40%
!     faster this way ). G. Usera 29/Oct/2004
  ==========================================================
  DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA), XXC(NXYZA),YYC(NXYZA),ZZC(NXYZA),  &
      XCR(NXYZA),YCR(NXYZA),ZCR(NXYZA), FACV(NXYZA)
  LOOP THROUGH NODES
  
  DO K=2,MKM
  DO I=2,MIM
  DO J=2,MJM
  IJP=LKBK(K+KSTTT)+LIBK(I+ISTTT)+J
  IJN=IJP+NPN
  COORDINATES OF POINT ON THE LINE CONNECTING CENTER AND NEIGHBOR,
!     OLD GRADIENT VECTOR COMPONENTS INTERPOLATED FOR THIS LOCATION
  
  FAC=FACV(IJP)
  FACP=1.-FAC
  XI=XC(IJN)*FAC+XC(IJP)*FACP
  YI=YC(IJN)*FAC+YC(IJP)*FACP
  ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
  DFXI=DFXO(IJN)*FAC+DFXO(IJP)*FACP
  DFYI=DFYO(IJN)*FAC+DFYO(IJP)*FACP
  DFZI=DFZO(IJN)*FAC+DFZO(IJP)*FACP
  VARIABLE VALUE AT THE CELL-FACE CENTER
  
  FIE=FI(IJN)*FAC+FI(IJP)*FACP +DFXI*(XXC(IJP)-XI)+DFYI*(YYC(IJP)-YI) +DFZI*(ZZC(IJP)-ZI)
  GRADIENT CONTRIBUTION FROM CELL FACE
  
  DFXE=FIE*XCR(IJP)
  DFYE=FIE*YCR(IJP)
  DFZE=FIE*ZCR(IJP)
  ACCUMULATE CONTRIBUTION AT CELL CENTER AND NEIGHBOR
  
  DFX(IJP)=DFX(IJP)+DFXE
  DFY(IJP)=DFY(IJP)+DFYE
  DFZ(IJP)=DFZ(IJP)+DFZE
  DFX(IJN)=DFX(IJN)-DFXE
  DFY(IJN)=DFY(IJN)-DFYE
  DFZ(IJN)=DFZ(IJN)-DFZE
  
  END DO
  END DO
  END DO
  
  RETURN
END SUBROUTINE GRADCOLOOP
