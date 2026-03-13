!#########################################################
  SUBROUTINE SMAGOR
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Smagorinsky model for eddy visocosity
!     "Fluent's" RNG version
!=========================================================
!
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
!       G11=2.*DUX(IJK)**2
!       G12=(DUY(IJK)+DVX(IJK))*DUY(IJK)
!       G13=(DUZ(IJK)+DWX(IJK))*DUZ(IJK)
!       G21=(DVX(IJK)+DUY(IJK))*DVX(IJK)
!       G22=2.*DVY(IJK)**2
!       G23=(DVZ(IJK)+DWY(IJK))*DVZ(IJK)
!       G31=(DWX(IJK)+DUZ(IJK))*DWX(IJK)
!       G32=(DWY(IJK)+DVZ(IJK))*DWY(IJK)
!       G33=2.*DWZ(IJK)**2
!
  G11=4.*DUX(IJK)**2
  G12=(DUY(IJK)+DVX(IJK))**2
  G13=(DUZ(IJK)+DWX(IJK))**2
  G21=(DVX(IJK)+DUY(IJK))**2
  G22=4.*DVY(IJK)**2
  G23=(DVZ(IJK)+DWY(IJK))**2
  G31=(DWX(IJK)+DUZ(IJK))**2
  G32=(DWY(IJK)+DVZ(IJK))**2
  G33=4.*DWZ(IJK)**2
!
  ZFAC=0.1+MIN(0.9,ZC(IJK)/10.0)
  GBAS=((U(IJK)*0.15/0.2)*ZFAC)**2
!
  GEN(IJK)=.5*(G11+G12+G13+G21+G22+G23 +G31+G32+G33)+GBAS
  GEN(IJK)=MAX(GEN(IJK),ZERO)
  SGSD=VOL(IJK)**(1/3)
  GEN(IJK)=SGSD**2*GEN(IJK)**0.5
  SGSR=GEN(IJK)*DEN(IJK)/VISC
!.........Ferziger's Dammping
  SGSC=0.100/(1+24.5/(SGSR+SMALL))
  VSL=DEN(IJK)*GEN(IJK)*SGSC**2
  VIS(IJK)=VISC+VSL
  END DO
  END DO
  END DO
  END DO
!
!.....WALL BOUNDARIES
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IJP=IJPW(IW)
  IJQ=IJB+2*(IJP-IJB)
!
  VIS(IJP)=VIS(IJQ)
!
  ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
  VNP=U(IJP)*XNW(IW)+V(IJP)*YNW(IW)+W(IJP)*ZNW(IW)
  XTP=U(IJP)-VNP*XNW(IW)/(ARE+SMALL)
  YTP=V(IJP)-VNP*YNW(IW)/(ARE+SMALL)
  ZTP=W(IJP)-VNP*ZNW(IW)/(ARE+SMALL)
  VTP=SQRT(XTP**2+YTP**2+ZTP**2)
  XTP=XTP/(VTP+SMALL)
  YTP=YTP/(VTP+SMALL)
  ZTP=ZTP/(VTP+SMALL)
!
  UT2=ABS((U(IJB)-U(IJP))*XTP +(V(IJB)-V(IJP))*YTP +(W(IJB)-W(IJP))*ZTP)
  UT3=ABS((U(IJB)-U(IJQ))*XTP +(V(IJB)-V(IJQ))*YTP +(W(IJB)-W(IJQ))*ZTP)
!
  TAU=VISC*UT2/DN(IW)
  UTAU=SQRT(TAU)/DEN(IJB)
  YPLUS=DEN(IJB)*UTAU*DN(IW)/VISC
  VISCW=0.
  IF (YPLUS.GT.CTRANS) THEN
  UTAU=(UT3-UT2)*CAPPA/LOG(3.)
  YPLUS=DEN(IJB)*UTAU*DN(IW)/VISC
  YPLUS=MAX(YPLUS,ZERO)
  VISCW=YPLUS*VISC*CAPPA/LOG(ELOG*YPLUS+SMALL)
  ENDIF
  VISW(IW)=MAX(VISC,VISCW)
  VIS(IJB)=VISW(IW)
  END DO
!
  RXVISC=0.
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  RXVISC=MAX(RXVISC,VIS(IJK))
  END DO
  END DO
  END DO
  END DO
!
  RETURN
END SUBROUTINE SMAGOR
!
!
!############################################################### 
  SUBROUTINE KINE
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine assembles the source terms (volume integrals)
!     and applies wall boundary conditions for the turbulent
!     kinetic energy equation.
!===============================================================
!
!.....Compute temperature gradients for Bouyancy source. G.Usera 09/Feb/2003
!
  CALL  GRADFI(T,DPX,DPY,DPZ)
!
!.....VOLUMETRIC SOURCES OF THE MODELLED TURBULENT KINETIC ENERGY
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=1,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  G11=2.*DUX(IJK)**2
  G12=(DUY(IJK)+DVX(IJK))*DUY(IJK)
  G13=(DUZ(IJK)+DWX(IJK))*DUZ(IJK)
  G21=(DVX(IJK)+DUY(IJK))*DVX(IJK)
  G22=2.*DVY(IJK)**2
  G23=(DVZ(IJK)+DWY(IJK))*DVZ(IJK)
  G31=(DWX(IJK)+DUZ(IJK))*DWX(IJK)
  G32=(DWY(IJK)+DVZ(IJK))*DWY(IJK)
  G33=2.*DWZ(IJK)**2
!
  GEN(IJK)=G11+G12+G13+G21+G22+G23+ G31+G32+G33
!       GEN(IJK)=(VIS(IJK)-VISC)*GEN(IJK)
  GEN(IJK)=VIS(IJK)*GEN(IJK)
!
!.....Bouyancy effects on k-e production. G.Usera 08/Feb/2003
!
  GENB=BETA*(VIS(IJK)-VISC)/PRANL* (GRAVX*DPX(IJK)+GRAVY*DPY(IJK)+GRAVZ*DPZ(IJK))
!
  SU(IJK)=SU(IJK)+(GEN(IJK)+GENB*TGEN)*VOL(IJK)
  AP(IJK)=AP(IJK)+DEN(IJK)*VOL(IJK)*ED(IJK)/(TE(IJK)+SMALL)
  END DO
  END DO
  END DO
!
  END DO
!
!.....WALL BOUNDARIES
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IJP=IJPW(IW)
  IJQ=IJB+2*(IJP-IJB)
!
  VIS(IJP)=VIS(IJQ)
!
  SU(IJP)=SU(IJP)-GEN(IJP)*VOL(IJP)
  VISS=VISC
  IF(LCAL(ITE).AND.(YPL(IW)).GT.CTRANS) VISS=VISW(IW)
!
  ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
  VNP=U(IJP)*XNW(IW)+V(IJP)*YNW(IW)+W(IJP)*ZNW(IW)
  XTP=U(IJP)-VNP*XNW(IW)/(ARE+SMALL)
  YTP=V(IJP)-VNP*YNW(IW)/(ARE+SMALL)
  ZTP=W(IJP)-VNP*ZNW(IW)/(ARE+SMALL)
  VTP=SQRT(XTP**2+YTP**2+ZTP**2)
  XTP=XTP/(VTP+SMALL)
  YTP=YTP/(VTP+SMALL)
  ZTP=ZTP/(VTP+SMALL)
  UT2=ABS((U(IJB)-U(IJP))*XTP +(V(IJB)-V(IJP))*YTP +(W(IJB)-W(IJP))*ZTP)
!
  TAU=VISC*UT2/DN(IW)
  GEN(IJP)=ABS(TAU)*CMU25*SQRT(MAX(ZERO,TE(IJP)))/(DN(IW)*CAPPA)
  SU(IJP)=SU(IJP)+GEN(IJP)*VOL(IJP)
  END DO
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls TE modifications routine
!
  CALL INNWALLTE
!
  RETURN
END SUBROUTINE KINE
!
!
!############################################################### 
  SUBROUTINE DISE
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine assembles the source terms (volume integrals)
!     and applies wall boundary conditions for the dissipation
!     rate equation.
!===============================================================
!
!.....VOLUMETRIC SOURCES FOR THE MODELLED DISSIPATION RATE 
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  TMP=ED(IJK)*VOL(IJK)/(TE(IJK)+SMALL)
  SU(IJK)=SU(IJK)+CE1*TMP*GEN(IJK)
  AP(IJK)=AP(IJK)+CE2*TMP*DEN(IJK)
  END DO
  END DO
  END DO
!
  END DO
!
!.....WALL BOUNDARIES APPROXIMATED WITH WALL FUNCTIONS
!.....FOR CORRECT VALUES OF DISSIPATION ALL COEFFICIENTS HAVE
!.....TO BE ZERO, SU EQUAL THE DISSIPATION, AND AP = 1
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IJP=IJPW(IW)
  ED(IJP)=CMU75*(MAX(ZERO,TE(IJP)))**1.5/(CAPPA*DN(IW))
  SU(IJP)=ED(IJP)
  AP(IJP)=1.
  AS(IJP)=0.
  AN(IJP)=0.
  AW(IJP)=0.
  AE(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  END DO
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls ED modifications routine
!
  CALL INNWALLED
!
  RETURN
END SUBROUTINE DISE
!
!
!#############################################################
  SUBROUTINE MODVIS
  USE caffa3d_module
  IMPLICIT NONE
!#############################################################
!     This routine calculates the eddy viscosity and the
!     dimensionless distance from the wall; also, an effective
!     wall viscosity is calculated so that the shear stress
!     can be computed using the same approximation as for
!     laminar flows (see Eqs. (9.37), (8.74) and (8.73)).
!=============================================================
!
!.....Maximum turbulent viscosity monitor. Added by G.Usera 06/Feb/2003
!
  RXVISC=0.
!
!.....EDDY VISCOSITY,DIMENSIONLESS WALL DISTANCE AND LOCAL REYNOLDS-NUMBER
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  VISOLD=VIS(IJK)
  VIS(IJK)=(VISC+CMU*DEN(IJK)*TE(IJK)**2/ (ED(IJK)+SMALL))*URF(IVIS) +VISOLD*(1.-URF(IVIS))
!
!.....This line added by G.Usera 05/Feb/2003
!
  RXVISC=MAX(RXVISC,VIS(IJK))
!
  END DO
  END DO
  END DO
!
  END DO
!
!.....UPDATE THE DIMENSIONLESS DISTANCE FROM THE WALL
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IJP=IJPW(IW)
  CK=CMU25*SQRT(MAX(ZERO,TE(IJP)))
  YPL(IW)=DEN(IJB)*CK*DN(IW)/VISC
  VISCW=YPL(IW)*VISC*CAPPA/LOG(ELOG*YPL(IW)+SMALL)
  VISW(IW)=MAX(VISC,VISCW)
  VIS(IJB)=VISW(IW)
  END DO
!
  RETURN
END SUBROUTINE MODVIS
!
!
!########################################################
  SUBROUTINE MODDAT
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     In this routine some constants are assigned values.
!========================================================
!
!.....Parameters for Smagorinsky model, eq. N� 6. G.Usera Oct/2004
!
  ISMG=6
  SIGT  =0.9
  CAPPA =0.41
  ELOG  =8.342
!
!.....Equation number for K-e model. G.Usera Nov/2004
!
  ITE =7
  IED =8
  IVIS=9
!
!.....CONSTANTS OF STANDARD  K-EPSILON MODEL
!
  SIGTE =1.0
  SIGED =1.3
  CE1   =1.44
  CE2   =1.92
  CMU   =0.09
  CMU25=SQRT(SQRT(CMU))
  CMU75=CMU25**3
  CTRANS=11.63
!
!
  RETURN
END SUBROUTINE MODDAT
!
!
