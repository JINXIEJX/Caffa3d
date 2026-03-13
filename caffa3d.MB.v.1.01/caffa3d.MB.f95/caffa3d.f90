!##########################################################
  PROGRAM CAFFA
  USE caffa3d_module
  IMPLICIT NONE
!##########################################################
!     This version of CAFFA has been extended to 3D.
!     Please see below
!
!     Original Coments :
!
!     This code incorporates the Finite Volume Method using
!     SIMPLE algorithm on colocated body-fitted grids. For
!     a description of the solution method, see the book by
!     Ferziger and Peric (1996) or paper by Demirdzic,
!     Muzaferija and Peric (1996). Description of code 
!     features is provided in the acompanying README-file.
!     This version is based on the laminar code including 
!     the multiple pressure corrections and the effects of 
!     non-smoothness of grid lines when computing gradients
!     (see code caffac.f in directory 2dgl) and includes the 
!     k-eps turbulence model, which was implemented by 
!     Martin Schmid, PhD student at the Institute of
!     Shipbuilding in Hamburg.
!
!     This is Version 1.3 of the code, August 1997.
!
!     The user may modify the code and give it to third
!     parties, provided that an acknowledgement to the
!     source of the original version is retained.
!
!                M. Peric, Hamburg, 1996
!                peric@schiffbau.uni-hamburg.de
!                M. Schmid, Hamburg, 1997
!                schmid@schiffbau.uni-hamburg.de
!
!
!     Coments added by G.Usera Oct/2004 :
!
!     This version has been extended to 3D problems in
!     block-structured grids. The K-e model has been
!     retained and a simple Smagorinsky LES model
!     has been introduced as well.
!
!     However, the functionality of multiple grid
!     levels has been left out. A future
!     extension to multigrid is planed.
!
!     The 'K' index now refers to the third ('Z') direction,
!     and not to the grid level as before.
!
!     Also a new index 'M' has been introduced for the 
!     grid-block numbering. General interfaces, between
!     and within, grid blocks are treated now, in addition
!     to the original OC cuts. The domain is now block
!     structured then.
!
!     Otherwise, the original notation was kept wherever
!     possible, and the book by Ferziger & Peric has been
!     followed as closely as possible for the 3D extension,
!     as well as the multi-block treatment.
!
!     Also an option for the linear solver has been introduced.
!     The code can be compiled to run Stone's SIP Solver
!     or CGSTAB solver. Please see the read.me file
!
!     Optional compiler directives for OpenMP parallelization
!     at grid block level have been introduced. Please
!     see the readme file.
!
!     Please note that this version of the code is not
!     supported by the original authors. Therefore they
!     are not responsible for any mistakes I may have
!     made in this extension.
!
!               G. Usera, Montevideo/Tarragona, 2004
!
!               @ Universitat Rovira i Virgili, Catalunia
!                 gabusera@etseq.urv.es
!
!               @ Universidad de la Republica, Uruguay
!                 gusera@fing.edu.uy
!
!===========================================================
! NB: CAFFA stands for "Computer Aided Fluid Flow Analysis". 
!===========================================================
!
!.....SET SOME CONSTANTS
!
  CALL SETDAT
  CALL MODDAT
!
!.....READ PROBLEM NAME AND OPEN FILES
!
  PRINT *, ' ENTER PROBLEM NAME (SIX CHARACTERS):  '
  READ(*,'(A6)') NAME
  NCASE=INDEX(NAME,' ')
  IF(NCASE.NE.ZERO) STOP
  WRITE( FILIN,'(A6,4H.cin)') NAME
  WRITE(FILOUT,'(A6,4H.out)') NAME
  WRITE(FILBCK,'(A6,4H.bck)') NAME
!
  OPEN (UNIT=5,FILE=FILIN)
  OPEN (UNIT=2,FILE=FILOUT)
  OPEN (UNIT=4,FILE=FILBCK,FORM='binary')
  REWIND 2
  REWIND 5
  REWIND 4
!
!.....INPUT DATA AND INITIALIZATION
!
  CALL INIT
!
!.....INITIAL OUTPUT
!
  CALL OUTIN
  ITIM=0
  TIME=0.
!
!======================================================
!.....READ RESULTS OF PREVIOUS RUN IF REQUIRED
!======================================================
!
  IF(LREAD) THEN
  WRITE(FILRES,'(A6,4H.res)') NAME
  OPEN (UNIT=3,FILE=FILRES,FORM='binary')
  READ(3)ITIM,TIME,(F1(IJK),IJK=1,NIJKBKAL), (F2(IJK),IJK=1,NIJKBKAL),(F3(IJK),IJK=1,NIJKBKAL),  &
      (U(IJK), IJK=1,NIJKBKAL),(V(IJK), IJK=1,NIJKBKAL), (W(IJK), IJK=1,NIJKBKAL),(P(IJK),  &
      IJK=1,NIJKBKAL), (T(IJK), IJK=1,NIJKBKAL),(TE(IJK),IJK=1,NIJKBKAL), (ED(IJK),IJK=1,  &
      NIJKBKAL),(FMOC(I),I=1,NOCBKAL)
!
  IF(LTIME) READ(3) (UO(IJK),IJK=1,NIJKBKAL), (VO(IJK),IJK=1,NIJKBKAL),(WO(IJK),IJK=1,NIJKBKAL),  &
      (TO(IJK),IJK=1,NIJKBKAL),(TEO(IJK),IJK=1,NIJKBKAL), (EDO(IJK),IJK=1,NIJKBKAL)
  REWIND 3
  CLOSE(UNIT=3)
!
  ITIM=ITIM-1
  ENDIF
!
!======================================================
!.....START TIME LOOP
!======================================================
!
  INIBC=.TRUE.
  ICONT=0
  ITIMS=ITIM+1
  ITIME=ITIM+ITSTEP
!
  DO 400 ITIM=ITIMS,ITIME
  TIME=TIME+DT
!
!.....SHIFT SOLUTIONS IN TIME (OOLD = OLD, OLD = CURRENT)
!
  IF(LTIME) THEN
  UOO=UO; VOO=VO; WOO=WO
  UO= U;  VO= V;  WO= W
  TOO=TO;   TO= T
  TEOO=TEO; TEO=TE;
  EDOO=EDO; EDO=ED;
!
  WRITE(2,*) '  '
  WRITE(2,*) '  TIME = ',TIME
  WRITE(2,*) '  *****************************'
  ENDIF
!
!.....SET INLET BOUNDARY CONDITIONS
!
  IF(INIBC) CALL BCIN
!
!.....PRINT INITAL FIELDS
!
  IF(LOUTS.AND.(ITIM.EQ.ITIMS)) CALL OUTRES
!
!.....PRINT INDEX TO MONITORING LOCATION 
!
  WRITE(2,600) MMON,IMON,JMON,KMON
!
!======================================================
!.....START SIMPLE RELAXATIONS (OUTER ITERATIONS)
!======================================================
!
  DO LS=1,LSG
  IF(LCAL(IU))    CALL CALCUVW
  IF(LCAL(IP))    CALL CALCP(1)
  IF(LCAL(IEN))   CALL CALCSC(IEN,T,TO,TOO)
!
!.....Call to LES Smagorinsky routine. G.Usera Oct/2003
!
  IF(LCAL(ISMG))  CALL SMAGOR
!
!.....Call to K-e routines
!
  IF(LCAL(ITE))   CALL CALCSC(ITE,TE,TEO,TEOO)
  IF(LCAL(IED))   CALL CALCSC(IED,ED,EDO,EDOO)
  IF(LCAL(IVIS))  CALL MODVIS
!
!.....NORMALIZE RESIDUALS, PRINT RES. LEVELS AND MONITORING VALUES
!
  RESOR=RESOR*RNOR
!
  WRITE(2,606) LS,(RESOR(I),I=1,5),(RESOR(I),I=7,8), U(IJKMON),V(IJKMON),W(IJKMON),P(IJKMON),  &
      T(IJKMON),RXVISC
!
  IF (.NOT.LTIME) WRITE(*,606) LS,(RESOR(I),I=1,5), (RESOR(I),I=7,8), U(IJKMON),V(IJKMON),  &
      W(IJKMON),P(IJKMON), T(IJKMON),RXVISC
  SOURCE=MAX(RESOR(IU),RESOR(IV),RESOR(IWW),RESOR(IP), RESOR(IEN),RESOR(ITE),RESOR(IED))
  IF(SOURCE.GT.SLARGE) GO TO 510
  IF(SOURCE.LT.SORMAX) GO TO 250
  END DO
!
250   CONTINUE
!
!==========================================================
!.....SAVE SOLUTIONS FOR RE-START OR POSTPROCESSING; OUTPUT
!==========================================================
!
!.....UNSTEADY FLOW - INTERMEDIATE SOLUTIONS:
!
  IF(LTIME) THEN
  WRITE(*,606) LS,(RESOR(I),I=1,5),(RESOR(I),I=7,8), U(IJKMON),V(IJKMON),W(IJKMON),P(IJKMON),  &
      T(IJKMON),RXVISC
!
  IF(MOD(ITIM,NOTT).EQ.0.AND.LWRITE) THEN
  ICONT=ICONT+1
  CALL POST(ICONT)
  ENDIF
  ENDIF
!
400   CONTINUE
!
!.....STEADY FLOW, OR UNSTEADY FLOW - LAST TIME STEP: PRINT AND
!     SAVE RESULTS 
!
  ICONT=ICONT+1
  IF(LOUTE) CALL OUTRES
  CALL POST(ICONT)
  CALL SRES
  ITIM=0
  TIME=0.
!
!==========================================================
!.....CLOSE FILES, FORMATS
!==========================================================
!
  CLOSE(UNIT=8)
  CLOSE(UNIT=3)
  CLOSE(UNIT=4)
  CLOSE(UNIT=2)
  CLOSE(UNIT=5)
!
  PRINT *,'     *** CALCULATION FINISHED - SEE RESULTS ***'
  STOP
!
!.....MESSAGE FOR DIVERGENCE 
!
510   PRINT *,'     *** TERMINATED - OUTER ITERATIONS DIVERGING ***'
!
!.....FORMAT SPECIFICATIONS
!
600   FORMAT('IT',1X, 'I-------------ABSOLUTE RESIDUAL SOURCE SUMS------------I', 2X,  &
    'I--VALUES AT MONITOR POINT(',1X,I2,',',I3,',',I3,',',I3, ')--I',/, 'N�',1X,2X,'UMOM',4X,  &
    'VMOM',4X,'WMOM',4X,'MASS',4X, 'ENER',4X,'TKEN',4X,'TDIS',2X, 2X,3X,'U' ,7X,'V',7X,'W',7X,  &
    'P',7X,'T',5X,'RXVIS')
606   FORMAT(I2,1X,1P,7E8.1,2X,1P,6E8.1)
!
!
END PROGRAM CAFFA
!
!
!#########################################################
  SUBROUTINE CALCUVW
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     This routine discretizes and solves the linearized
!     equations for X and Y momentum componentS (U and V
!     Cartesian velocity components).
!
!     Extended to 3D by G. Usera Oct/2004
!
!=========================================================
!
!.....CALCULATE GRADIENT VECTOR COMPONENTS AT CV-CENTER FOR U, V W, & P
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls FIX modifications routine
!
  CALL INNWALLFIX
!
  CALL GRADFI(U,DUX,DUY,DUZ)
  CALL GRADFI(V,DVX,DVY,DVZ)
  CALL GRADFI(W,DWX,DWY,DWZ)
  CALL GRADFI(P,DPX,DPY,DPZ)
!
!.....INITIALIZE ARRAYS, SET BLENDING FACTOR
!
  SU=0.; SV=0.; SW=0.; AP=0.
  GU=GDS(1)
!
!.....OpenMP : Start parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
!$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT,SB,APT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
  NJT=NJMT+1
  NIJT=(NIMT+1)*NJT
!
!.....CALCULATE FLUXES THROUGH INNER CV-FACES: EAST
!
  DO K=2,NKMT
  DO I=2,NIMT-1
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXUVW(IJK,IJK+NJT,XEC(IJK),YEC(IJK),ZEC(IJK), XER(IJK),YER(IJK),ZER(IJK), F1(IJK),  &
      AW(IJK+NJT),AE(IJK),FX(IJK),GU,M)
  END DO
  END DO
  END DO
!
!.....CALCULATE FLUXES THROUGH INNER CV-FACES: NORTH
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT-1
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXUVW(IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK), XNR(IJK),YNR(IJK),ZNR(IJK), F2(IJK),  &
      AS(IJK+1),AN(IJK),FY(IJK),GU,M)
  END DO
  END DO
  END DO
!
!.....CALCULATE FLUXES THROUGH INNER CV-FACES: TOP
!
  DO K=2,NKMT-1
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXUVW(IJK,IJK+NIJT,XTC(IJK),YTC(IJK),ZTC(IJK), XTR(IJK),YTR(IJK),ZTR(IJK), F3(IJK),  &
      AB(IJK+NIJT),AT(IJK),FZ(IJK),GU,M)
  END DO
  END DO
  END DO
!
!.....BUOYANCY SOURCE CONTRIBUTION
!
  IF(LCAL(IEN)) THEN
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  SB=-BETA*DEN(IJK)*VOL(IJK)*(T(IJK)-TREF)
  SU(IJK)=SU(IJK)+GRAVX*SB
  SV(IJK)=SV(IJK)+GRAVY*SB
  SW(IJK)=SW(IJK)+GRAVZ*SB
  END DO
  END DO
  END DO
  ENDIF
!
!.....PRESSURE SOURCE CONTRIBUTION
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  SU(IJK)=SU(IJK)-DPX(IJK)*VOL(IJK)
  SV(IJK)=SV(IJK)-DPY(IJK)*VOL(IJK)
  SW(IJK)=SW(IJK)-DPZ(IJK)*VOL(IJK)
  END DO
  END DO
  END DO
!
!.....UNSTEADY TERM CONTRIBUTION (GAMT = 0 -> IMPLICIT EULER;
!.....GAMT = 1 -> THREE TIME LEVELS; BLENDING POSSIBLE)
!
  IF(LTIME) THEN
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  APT=DEN(IJK)*VOL(IJK)*DTR
  SU(IJK)=SU(IJK)+APT*((1.+GAMT)*UO(IJK)-0.5*GAMT*UOO(IJK))
  SV(IJK)=SV(IJK)+APT*((1.+GAMT)*VO(IJK)-0.5*GAMT*VOO(IJK))
  SW(IJK)=SW(IJK)+APT*((1.+GAMT)*WO(IJK)-0.5*GAMT*WOO(IJK))
  AP(IJK)=AP(IJK)+APT*(1.+0.5*GAMT)
  END DO
  END DO
  END DO
  ENDIF
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....INLET BOUNDARIES (CONSTANT GRADIENT BETWEEN BOUNDARY & CV-CENTER ASSUMED)
!
  DO II=1,NINLBKAL
  IJP=IJPI(II)
  IJB=IJI(II)
  DUX(IJB)=DUX(IJP)
  DUY(IJB)=DUY(IJP)
  DUZ(IJB)=DUZ(IJP)
  DVX(IJB)=DVX(IJP)
  DVY(IJB)=DVY(IJP)
  DVZ(IJB)=DVZ(IJP)
  DWX(IJB)=DWX(IJP)
  DWY(IJB)=DWY(IJP)
  DWZ(IJB)=DWZ(IJP)
  CALL FLUXUVW(IJP,IJB,XIC(II),YIC(II),ZIC(II), XIR(II),YIR(II),ZIR(II), FMI(II),CP,CB,ONE,ZERO,1)
  AP(IJP)=AP(IJP)-CB
  SU(IJP)=SU(IJP)-CB*U(IJB)
  SV(IJP)=SV(IJP)-CB*V(IJB)
  SW(IJP)=SW(IJP)-CB*W(IJB)
  END DO
!
!.....OUTLET BOUNDARIES (CONSTANT GRADIENT BETWEEN BOUNDARY & CV-CENTER ASSUMED)
!
  DO IO=1,NOUTBKAL
  IJP=IJPO(IO)
  IJB=IJO(IO)
  DUX(IJB)=DUX(IJP)
  DUY(IJB)=DUY(IJP)
  DUZ(IJB)=DUZ(IJP)
  DVX(IJB)=DVX(IJP)
  DVY(IJB)=DVY(IJP)
  DVZ(IJB)=DVZ(IJP)
  DWX(IJB)=DWX(IJP)
  DWY(IJB)=DWY(IJP)
  DWZ(IJB)=DWZ(IJP)
  CALL FLUXUVW(IJP,IJB,XOC(IO),YOC(IO),ZOC(IO), XUR(IO),YOR(IO),ZOR(IO), FMO(IO),CP,CB,ONE,ZERO,1)
  AP(IJP)=AP(IJP)-CB
  SU(IJP)=SU(IJP)-CB*U(IJB)
  SV(IJP)=SV(IJP)-CB*V(IJB)
  SW(IJP)=SW(IJP)-CB*W(IJB)
  END DO
!
!.....WALL BOUNDARIES
!
  DO IW=1,NWALBKAL
  IJP=IJPW(IW)
  IJB=IJW(IW)
  VISS=MAX(VISC,VISW(IW))
  COEF=VISS*SRDW(IW)
!
  ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
  UPB=U(IJP)-U(IJB)
  VPB=V(IJP)-V(IJB)
  WPB=W(IJP)-W(IJB)
  VNP=UPB*XNW(IW)+VPB*YNW(IW)+WPB*ZNW(IW)
  XTP=UPB-VNP*XNW(IW)/(ARE**2+SMALL)
  YTP=VPB-VNP*YNW(IW)/(ARE**2+SMALL)
  ZTP=WPB-VNP*ZNW(IW)/(ARE**2+SMALL)
!
  DPB=SQRT((XC(IJP)-XC(IJB))**2+(YC(IJP)-YC(IJB))**2 +(ZC(IJP)-ZC(IJB))**2)
  VISOL=VISS*ARE/DPB
!
  AP(IJP)=AP(IJP)+VISOL
  SU(IJP)=SU(IJP)+VISOL*U(IJP)-COEF*XTP
  SV(IJP)=SV(IJP)+VISOL*V(IJP)-COEF*YTP
  SW(IJP)=SW(IJP)+VISOL*W(IJP)-COEF*ZTP
  END DO
!
!.....SYMMETRY BOUNDARIES
!
  DO IS=1,NSYMBKAL
  IJP=IJPS(IS)
  IJB=IJS(IS)
  COEF=VIS(IJB)*SRDS(IS)
!
  ARE=SQRT(XNS(IS)**2+YNS(IS)**2+ZNS(IS)**2)
  XNP=XNS(IS)/(ARE+SMALL)
  YNP=YNS(IS)/(ARE+SMALL)
  ZNP=ZNS(IS)/(ARE+SMALL)
  FDE=2.*COEF*((U(IJP)-U(IJB))*XNP +(V(IJP)-V(IJB))*YNP +(W(IJP)-W(IJB))*ZNP)
!
  DPB=SQRT((XC(IJP)-XC(IJB))**2+(YC(IJP)-YC(IJB))**2 +(ZC(IJP)-ZC(IJB))**2)
  VISOL=VIS(IJB)*ARE/DPB
!
  AP(IJP)=AP(IJP)+VISOL
  SU(IJP)=SU(IJP)+VISOL*U(IJP)-FDE*XNP
  SV(IJP)=SV(IJP)+VISOL*V(IJP)-FDE*YNP
  SW(IJP)=SW(IJP)+VISOL*W(IJP)-FDE*ZNP
  END DO
!
!.....O- AND C-GRID CUTS (THESE ARE NOT BOUNDARIES!)
!
  DO I=1,NOCBKAL
  IJP=IJLPBK(I)
  IJN=IJRPBK(I)
  MIJ=IBLKOCBK(I)
  CALL FLUXUVW(IJP,IJN,XOCC(I),YOCC(I),ZOCC(I), XOCR(I),YOCR(I),ZOCR(I), FMOC(I),AL(I),AR(I),  &
      FOCBK(I),GU,MIJ)
  AP(IJP) =AP(IJP) -AR(I)
  AP(IJN) =AP(IJN) -AL(I)
  END DO
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls UVW modifications routine
!
  CALL INNWALLUVW
  CALL SOURCEUVW
!
!.....FINAL COEFFICIENT AND SOURCES MATRIX FOR U-EQUATION
!
!.....OpenMP : Here starts parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
!$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  APR(IJK)=AP(IJK)
  AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK) -AT(IJK)-AB(IJK))*URFU
  SU(IJK)=SU(IJK)+(1.-URF(IU))*AP(IJK)*U(IJK)
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....SOLVING EQUATION SYSTEM FOR U-VELOCITY USING SIP/CGSTAB SOLVER
!
  CALL SOLVER(U,IU)
!
!.....FINAL COEFFICIENT AND SOURCES MATRIX FOR V-EQUATION
!
!.....OpenMP : Here starts parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
!$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK) -AT(IJK)-AB(IJK))*URFV
  SU(IJK)=SV(IJK)+(1.-URF(IV))*AP(IJK)*V(IJK)
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....SOLVING EQUATION SYSTEM FOR V-VELOCITY USING SIP/CGSTAB SOLVER
!
  CALL SOLVER(V,IV)
!
!.....FINAL COEFFICIENT AND SOURCES MATRIX FOR W-EQUATION
!
!.....OpenMP : Here starts parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
!$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK) -AT(IJK)-AB(IJK))*URFW
  SU(IJK)=SW(IJK)+(1.-URF(IWW))*AP(IJK)*W(IJK)
  APR(IJK)=1./(AP(IJK)+SMALL)
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....SOLVING EQUATION SYSTEM FOR W-VELOCITY USING SIP/CGSTAB SOLVER
!
  CALL SOLVER(W,IWW)
!
  RETURN
END SUBROUTINE CALCUVW
!
!
!################################################################
  SUBROUTINE FLUXUVW(IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR, FM,CAP,CAN,FAC,G,MB)
  USE caffa3d_module
  IMPLICIT NONE
!################################################################
!     This routine calculates momentum fluxes (convective and
!     diffusive) through the cell face between nodes IJP and IJN. 
!     IJ1 and IJ2 are the indices of CV corners defining the cell 
!     face. FM is the mass flux through the face, and FAC is the 
!     interpolation factor (distance from node IJP to cell face 
!     center over the sum of this distance and the distance from 
!     cell face center to node IJN). CAP and CAN are the 
!     contributions to matrix coefficients in the momentum
!     equations at nodes IJP and IJN. Diffusive fluxes are
!     discretized using central differences; for convective
!     fluxes, linear interpolation can be blended with upwind
!     approximation; see Sect. 8.6 for details. Note: cell
!     face surface vector is directed from P to N.
!
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
!
!==============================================================
  REAL(KIND=IRLKIND) FM
!
!.....INTERPOLATE ALONG LINE P-N
!
  FACP=1.-FAC
  VISI=VIS(IJN)*FAC+VIS(IJP)*FACP
  DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
!
!.....COMPUTE FM CORRECTED FOR RELATIVE MOVEMENT
!
  FM=FM-DENI*((WROTY(MB)*ZZC-WROTZ(MB)*YYC)*XCR+ (WROTZ(MB)*XXC-WROTX(MB)*ZZC)*YCR+ (WROTX(MB)*YY  &
      C-WROTY(MB)*XXC)*ZCR)
  FMI=MIN(FM,ZERO)
  FMX=MAX(FM,ZERO)
!
!.....INTERPOLATE ALONG LINE P-N
!
  DUXI=DUX(IJN)*FAC+DUX(IJP)*FACP
  DVXI=DVX(IJN)*FAC+DVX(IJP)*FACP
  DWXI=DWX(IJN)*FAC+DWX(IJP)*FACP
  DUYI=DUY(IJN)*FAC+DUY(IJP)*FACP
  DVYI=DVY(IJN)*FAC+DVY(IJP)*FACP
  DWYI=DWY(IJN)*FAC+DWY(IJP)*FACP
  DUZI=DUZ(IJN)*FAC+DUZ(IJP)*FACP
  DVZI=DVZ(IJN)*FAC+DVZ(IJP)*FACP
  DWZI=DWZ(IJN)*FAC+DWZ(IJP)*FACP
  XI=XC(IJN)*FAC+XC(IJP)*FACP
  YI=YC(IJN)*FAC+YC(IJP)*FACP
  ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
!
!.....CALCULATE CELL-FACE VELOCITIES AND VISCOSITY
!
  UI=U(IJN)*FAC+U(IJP)*FACP+DUXI*(XXC-XI)+DUYI*(YYC-YI)+ DUZI*(ZZC-ZI)
  VI=V(IJN)*FAC+V(IJP)*FACP+DVXI*(XXC-XI)+DVYI*(YYC-YI)+ DVZI*(ZZC-ZI)
  WI=W(IJN)*FAC+W(IJP)*FACP+DWXI*(XXC-XI)+DWYI*(YYC-YI)+ DWZI*(ZZC-ZI)
!
!.....DISTANCE VECTOR COMPONENTS, DIFFUSION COEFFICIENT
!
  XPN=XC(IJN)-XC(IJP)
  YPN=YC(IJN)-YC(IJP)
  ZPN=ZC(IJN)-ZC(IJP)
  VSOL=VISI*SQRT((XCR**2+YCR**2+ZCR**2)/ (XPN**2+YPN**2+ZPN**2))
!
!.....EXPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
!
  FCUE=FM*UI
  FCVE=FM*VI
  FCWE=FM*WI
  FDUE=VISI*((DUXI+DUXI)*XCR+(DUYI+DVXI)*YCR+(DUZI+DWXI)*ZCR)
  FDVE=VISI*((DVXI+DUYI)*XCR+(DVYI+DVYI)*YCR+(DVZI+DWYI)*ZCR)
  FDWE=VISI*((DWXI+DUZI)*XCR+(DWYI+DVZI)*YCR+(DWZI+DWZI)*ZCR)
!
!.....IMPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
!
  FCUI=FMI*U(IJN)+FMX*U(IJP)
  FCVI=FMI*V(IJN)+FMX*V(IJP)
  FCWI=FMI*W(IJN)+FMX*W(IJP)
  FDUI=VSOL*(DUXI*XPN+DUYI*YPN+DUZI*ZPN)
  FDVI=VSOL*(DVXI*XPN+DVYI*YPN+DVZI*ZPN)
  FDWI=VSOL*(DWXI*XPN+DWYI*YPN+DWZI*ZPN)
!
!.....COEFFICIENTS, DEFERRED CORRECTION, SOURCE TERMS
!
  CAN=-VSOL+FMI
  CAP=-VSOL-FMX
  FUC=G*(FCUE-FCUI)
  FVC=G*(FCVE-FCVI)
  FWC=G*(FCWE-FCWI)
!
  SU(IJP)=SU(IJP)-FUC+FDUE-FDUI
  SV(IJP)=SV(IJP)-FVC+FDVE-FDVI
  SW(IJP)=SW(IJP)-FWC+FDWE-FDWI
  SU(IJN)=SU(IJN)+FUC-FDUE+FDUI
  SV(IJN)=SV(IJN)+FVC-FDVE+FDVI
  SW(IJN)=SW(IJN)+FWC-FDWE+FDWI
!
  RETURN
END SUBROUTINE FLUXUVW
!
!
!############################################################## 
  SUBROUTINE CALCP(INTMF)
  USE caffa3d_module
  IMPLICIT NONE
!############################################################## 
!     This routine assembles and solves the pressure-correction
!     equation using colocated grid. SIMPLE algorithm with one
!     corrector step (non-orthogonality effects neglected) is
!     applied.
!
!     Extended to 3D by G.Usera Oct/2004
!==============================================================
!
!.....INITIALIZE SUM AND COEFs
!
  SUM=0.
  SU=0.; AP=0.
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls FIX modifications routine
!
  CALL INNWALLFIX
!
!.....OpenMP : Start parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
!$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
  NJT=NJMT+1
  NIJT=(NIMT+1)*NJT
!
!.....CALCULATE FLUXES THROUGH INNER CV-FACES (EAST, NORTH & TOP)
!
  DO K=2,NKMT
  DO I=2,NIMT-1
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXM(IJK,IJK+NJT,XEC(IJK),YEC(IJK),ZEC(IJK), XER(IJK),YER(IJK),ZER(IJK), F1(IJK),  &
      AW(IJK+NJT),AE(IJK),FX(IJK))
  END DO
  END DO
  END DO
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT-1
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXM(IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK), XNR(IJK),YNR(IJK),ZNR(IJK), F2(IJK),  &
      AS(IJK+1),AN(IJK),FY(IJK))
  END DO
  END DO
  END DO
!
  DO K=2,NKMT-1
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  CALL FLUXM(IJK,IJK+NIJT,XTC(IJK),YTC(IJK),ZTC(IJK), XTR(IJK),YTR(IJK),ZTR(IJK), F3(IJK),  &
      AB(IJK+NIJT),AT(IJK),FZ(IJK))
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....O- AND C-GRID CUTS
!
  DO I=1,NOCBKAL
  IJP=IJLPBK(I)
  IJN=IJRPBK(I)
  CALL FLUXM(IJP,IJN,XOCC(I),YOCC(I),ZOCC(I), XOCR(I),YOCR(I),ZOCR(I), FMOC(I),AL(I),AR(I),FOCBK(I))
  AP(IJP)=AP(IJP)-AR(I)
  AP(IJN)=AP(IJN)-AL(I)
  SU(IJP)=SU(IJP)-FMOC(I)
  SU(IJN)=SU(IJN)+FMOC(I)
  END DO
!
!.....RETURN IF ONLY MASS FLUXES UPDATED !!!
!
  IF(INTMF.EQ.0) RETURN
!
!.....INLET BOUNDARIES (MASS FLUXES PRESCRIBED IN ROUTINE 'BCIN')
!
  FLOMAS=0.
  DO II=1,NINLBKAL
  FLOMAS=FLOMAS-FMI(II)
  SU(IJPI(II))=SU(IJPI(II))-FMI(II)
  END DO
!
!.....This loop added by G.Usera 04/Feb/2003
!.....Prescribed Outlet Velocity Profile
!
  FLOWO=0.
  DO IO=1,NOUTBKAL
  FLOWO=FLOWO+FMO(IO)
  SU(IJPO(IO))=SU(IJPO(IO))-FMO(IO)
  END DO
!
!.....These Calls added by G.Usera Oct/2004
!.....Call to Inner Walls modification routines
!
  CALL INNWALLFIX
  CALL INNWALLPP
  CALL SOURCEM
!
!.....OpenMP : Start parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
!$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT),
!$OMP*  REDUCTION(+:SUM)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
  NJT=NJMT+1
  NIJT=(NIMT+1)*NJT
!
!.....SOURCE TERM AND CENTRAL COEFFICIENT (F1 and F2 are ZERO at boundaries!)
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  PP(IJK)=0.
  SU(IJK)=SU(IJK)+F1(IJK-NJT)-F1(IJK)+F2(IJK-1)-F2(IJK) +F3(IJK-NIJT)-F3(IJK)
  AP(IJK)=AP(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK) -AT(IJK)-AB(IJK)
  SUM=SUM+SU(IJK)
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....TEST GLOBAL MASS CONSERVATION & SOLVE EQUATIONS SYSTEM FOR P'
!
  DO LC=1,NPCOR
!
  IF(LTEST) WRITE(2,*) '         SUM = ',SUM
  CALL SOLVER(PP,IP)
!
!.....UPDATE PRESSURE CORECTION AT BOUNDARIES
!
  CALL PRESB(PP)
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls FIX modifications routine
!
  CALL INNWALLFIX
!
!.....CALCULATE PRESSURE-CORRECTION GRADIENTS, REFERENCE P'
!
  CALL GRADFI(PP,DPX,DPY,DPZ)
  PPO=PP(IJKPR)
!
!.....CORRECT MASS FLUXES AT INNER CV-FACES (O-C CUTS)
!
  DO I=1,NOCBKAL
  FMOC(I)=FMOC(I)+AR(I)*(PP(IJRPBK(I))-PP(IJLPBK(I)))
  END DO
!
!.....OpenMP : Start parallel loop section
!$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
!$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
  NJT=NJMT+1
  NIJT=(NIMT+1)*NJT
!
!.....CORRECT MASS FLUXES AT INNER CV-FACES (COMMON INNER FACES)
!
  DO K=2,NKMT
  DO I=2,NIMT-1
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  F1(IJK)=F1(IJK)+AE(IJK)*(PP(IJK+NJT)-PP(IJK))
  END DO
  END DO
  END DO
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT-1
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  F2(IJK)=F2(IJK)+AN(IJK)*(PP(IJK+1)-PP(IJK))
  END DO
  END DO
  END DO
!
  DO K=2,NKMT-1
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  F3(IJK)=F3(IJK)+AT(IJK)*(PP(IJK+NIJT)-PP(IJK))
  END DO
  END DO
  END DO
!
!.....CORRECT PRESSURE AND VELOCITIES
!
  DO K=2,NKMT
  DO I=2,NIMT
  DO J=2,NJMT
  IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
  U(IJK)=U(IJK)-DPX(IJK)*VOL(IJK)*APR(IJK)
  V(IJK)=V(IJK)-DPY(IJK)*VOL(IJK)*APR(IJK)
  W(IJK)=W(IJK)-DPZ(IJK)*VOL(IJK)*APR(IJK)
  P(IJK)=P(IJK)+URF(IP)*(PP(IJK)-PPO)
  END DO
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop section
!
!.....SOURCE TERM MODIFICATION FOR THE SECOND CORRECTOR
!
  END DO
!
!.....UPDATE PRESSURE AT BOUNDARIES
!
  CALL PRESB(P)
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls FIX modifications routine
!
  CALL INNWALLFIX
!
!.....UPDATE VELOCITY COMPONENTS ALONG SYMMETRY BOUNDARIES
!
  DO IS=1,NSYMBKAL
  IJP=IJPS(IS)
  IJB=IJS(IS)
  UN=(U(IJP)*XNS(IS)+V(IJP)*YNS(IS)+W(IJP)*ZNS(IS)) /(XNS(IS)**2+YNS(IS)**2+ZNS(IS)**2)
  U(IJB)=U(IJP)-UN*XNS(IS)
  V(IJB)=V(IJP)-UN*YNS(IS)
  W(IJB)=W(IJP)-UN*ZNS(IS)
  END DO
!
!
  RETURN
END SUBROUTINE CALCP
!
!
!##############################################################
  SUBROUTINE FLUXM(IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR, FM,CAP,CAN,FAC)
  USE caffa3d_module
  IMPLICIT NONE
!##############################################################
!     This routine calculates mass flux through the cell face 
!     between nodes IJP and IJN. IJ1 and IJ2 are the indices of 
!     CV corners defining the cell face. FM is the mass flux 
!     through the face, and FAC is the interpolation
!     factor (distance from node IJP to cell face center over
!     the sum of this distance and the distance from cell face 
!     center to node IJN). CAP and CAN are the contributions to
!     matrix coefficients in the pressure-correction equation
!     at nodes IJP and IJN. Surface vector directed from P to N.
!
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
!
!==============================================================
!
!.....INTERPOLATE ALONG LINE P-N (COORDINATES, VELOCITY GRADIENTS)
!
  FACP=1.-FAC
  XI=XC(IJN)*FAC+XC(IJP)*FACP
  YI=YC(IJN)*FAC+YC(IJP)*FACP
  ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
  DUXI=DUX(IJN)*FAC+DUX(IJP)*FACP
  DVXI=DVX(IJN)*FAC+DVX(IJP)*FACP
  DWXI=DWX(IJN)*FAC+DWX(IJP)*FACP
  DUYI=DUY(IJN)*FAC+DUY(IJP)*FACP
  DVYI=DVY(IJN)*FAC+DVY(IJP)*FACP
  DWYI=DWY(IJN)*FAC+DWY(IJP)*FACP
  DUZI=DUZ(IJN)*FAC+DUZ(IJP)*FACP
  DVZI=DVZ(IJN)*FAC+DVZ(IJP)*FACP
  DWZI=DWZ(IJN)*FAC+DWZ(IJP)*FACP
!
!.....CALCULATE CELL-FACE VALUES (VELOCITIES AND DENSITY)
!
  UI=U(IJN)*FAC+U(IJP)*FACP+DUXI*(XXC-XI)+DUYI*(YYC-YI)+ DUZI*(ZZC-ZI)
  VI=V(IJN)*FAC+V(IJP)*FACP+DVXI*(XXC-XI)+DVYI*(YYC-YI)+ DVZI*(ZZC-ZI)
  WI=W(IJN)*FAC+W(IJP)*FACP+DWXI*(XXC-XI)+DWYI*(YYC-YI)+ DWZI*(ZZC-ZI)
  DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
!
!.....SURFACE AND DISTANCE VECTOR COMPONENTS
!
  XPN=XC(IJN)-XC(IJP)
  YPN=YC(IJN)-YC(IJP)
  ZPN=ZC(IJN)-ZC(IJP)
  SMDPN=(XCR**2+YCR**2+ZCR**2)/ (XCR*XPN+YCR*YPN+ZCR*ZPN+SMALL)
!
!.....MASS FLUX, COEFFICIENTS FOR THE P'-EQUATION
!
  CAP=-0.5*(VOL(IJP)*APR(IJP)+VOL(IJN)*APR(IJN))*DENI*SMDPN
  CAN=CAP
  DPXI=0.5*(DPX(IJN)+DPX(IJP))*XPN
  DPYI=0.5*(DPY(IJN)+DPY(IJP))*YPN
  DPZI=0.5*(DPZ(IJN)+DPZ(IJP))*ZPN
  FM=DENI*(UI*XCR+VI*YCR+WI*ZCR) +CAP*(P(IJN)-P(IJP)-DPXI-DPYI-DPZI)
!
  RETURN
END SUBROUTINE FLUXM
!
!
!###############################################################
  SUBROUTINE PRESB(FI)
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine extrapolates the pressure or pressure
!     correction from interior to the boundary. Linear 
!     extrapolation is used, but one can also linearly
!     extrapolate the gradient...
!
!     Extended to 3D by G.Usera Oct/2004
!
!==============================================================
  DIMENSION FI(NXYZA)
!
!.....SET INDICES
!
  DO M=1,NBLKS
  CALL SETIND(M)
!
!.....EXTRAPOLATE TO SOUTH AN NORTH BOUNDARIES
!
  DO K=2,NKM
  DO I=2,NIM
  IJK=LKBK(K+KST)+LIBK(I+IST)+1
  FI(IJK)=FI(IJK+1)+(FI(IJK+1)-FI(IJK+2))*FY(IJK+1)
  IJK=LKBK(K+KST)+LIBK(I+IST)+NJ
  FI(IJK)=FI(IJK-1)+(FI(IJK-1)-FI(IJK-2))*(1.-FY(IJK-2))
  END DO
  END DO
!
!.....EXTRAPOLATE TO WEST AND EAST BOUNDARIES
!
  DO K=2,NKM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(1+IST)+J
  FI(IJK)=FI(IJK+NJ)+(FI(IJK+NJ)-FI(IJK+NJ+NJ))*FX(IJK+NJ)
  IJK=LKBK(K+KST)+LIBK(NI+IST)+J
  FI(IJK)=FI(IJK-NJ)+(FI(IJK-NJ)-FI(IJK-NJ-NJ))* (1.-FX(IJK-NJ-NJ))
  END DO
  END DO
!
!.....EXTRAPOLATE TO BOTTOM AND TOP BOUNDARIES
!
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(1+KST)+LIBK(I+IST)+J
  FI(IJK)=FI(IJK+NIJ)+(FI(IJK+NIJ)-FI(IJK+NIJ+NIJ))*FZ(IJK+NIJ)
  IJK=LKBK(NK+KST)+LIBK(I+IST)+J
  FI(IJK)=FI(IJK-NIJ)+(FI(IJK-NIJ)-FI(IJK-NIJ-NIJ))* (1.-FZ(IJK-NIJ-NIJ))
  END DO
  END DO
!
  END DO
!
  RETURN
END SUBROUTINE PRESB
!
!
!###############################################################
  SUBROUTINE GRADFI(FI,DFX,DFY,DFZ)
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine calculates the components of the gradient
!     vector of a scalar FI at the CV center, using conservative
!     scheme based on the Gauss theorem; see Sect. 8.6 for 
!     details. FIE are values at east side, FIN at north side.
!     Contributions from boundary faces are calculated in a
!     separate loops...
!
!     Extended to 3D by G.Usera Oct/2004
!
!===============================================================
  DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
!
!
!.....INITIALIZE OLD GRADIENT
!
  DFXO=0.; DFYO=0.; DFZO=0.
!
!.....START ITERATIVE CALCULATION OF GRADIENTS
!
  DO LC=1,NIGRAD
!
!.......INITIALIZE NEW GRADIENT
!
  DFX=0.; DFY=0.; DFZ=0.
!
!.....OpenMP : Start parallel section
!$OMP   PARALLEL DEFAULT(SHARED)
!
!.....OpenMP : Start parallel loop
!$OMP   DO PRIVATE(M,NKMT,NIMT,NJMT,NJT,
!$OMP*       NIJT,KSTT,ISTT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
  NJT=NJMT+1
  NIJT=(NIMT+1)*NJT
!
!.......CONTRIBUTION FROM INNER EAST SIDES
!
  CALL GRADCOLOOP(KSTT,ISTT,NKMT,NIMT-1,NJMT,NJT, FI,DFX,DFY,DFZ,FX,XEC,YEC,ZEC,XER,YER,ZER)
!
!.......CONTRIBUTION FROM INNER NORTH SIDES
!
  CALL GRADCOLOOP(KSTT,ISTT,NKMT,NIMT,NJMT-1,1, FI,DFX,DFY,DFZ,FY,XNC,YNC,ZNC,XNR,YNR,ZNR)
!
!.......CONTRIBUTION FROM INNER TOP SIDES
!
  CALL GRADCOLOOP(KSTT,ISTT,NKMT-1,NIMT,NJMT,NIJT, FI,DFX,DFY,DFZ,FZ,XTC,YTC,ZTC,XTR,YTR,ZTR)
!
  END DO
!.....OpenMP : Here ends this parrallel do
!
!.....OpenMP : Here starts a single section
!$OMP   SINGLE
!
!.......CONTRIBUTION FROM O- AND C-GRID CUTS
!
  DO I=1,NOCBKAL
  CALL GRADCO(FI,DFX,DFY,DFZ,FOCBK(I),IJLPBK(I),IJRPBK(I), XOCC(I),YOCC(I),ZOCC(I), XOCR(I),  &
      YOCR(I),ZOCR(I))
  END DO
!
!.......CONTRIBUTION FROM INLET BOUNDARIES
!
  DO II=1,NINLBKAL
  CALL GRADBC(IJPI(II),IJI(II),XIR(II),YIR(II),ZIR(II), DFX,DFY,DFZ,FI)
  END DO
!
!.......CONTRIBUTION FROM OUTLET BOUNDARIES
!
  DO IO=1,NOUTBKAL
  CALL GRADBC(IJPO(IO),IJO(IO),XUR(IO),YOR(IO),ZOR(IO), DFX,DFY,DFZ,FI)
  END DO
!
!.......CONTRIBUTION FROM SYMMETRY BOUNDARIES
!
  DO IS=1,NSYMBKAL
  CALL GRADBC(IJPS(IS),IJS(IS),XNS(IS),YNS(IS),ZNS(IS), DFX,DFY,DFZ,FI)
  END DO
!
!.......CONTRIBUTION FROM WALL BOUNDARIES
!
  DO IW=1,NWALBKAL
  CALL GRADBC(IJPW(IW),IJW(IW),XNW(IW),YNW(IW),ZNW(IW), DFX,DFY,DFZ,FI)
  END DO
!
!.....OpenMP : Here ends this single section
!$OMP   END SINGLE
!
!.......CALCULATE GRADIENT COMPONENTS AT CV-CENTERS
!
!.....OpenMP : Here starts a parallel do
!$OMP   DO PRIVATE(M,NKMT,NIMT,NJMT,NJT,
!$OMP*       NIJT,KSTT,ISTT)
!
  DO M=1,NBLKS
!
  NKMT=NKBK(M)-1
  NIMT=NIBK(M)-1
  NJMT=NJBK(M)-1
  KSTT=KBK(M)
  ISTT=IBK(M)
!
  DO K=2,NKMT
  LKK=LKBK(K+KSTT)
  DO I=2,NIMT
  LKI=LKK+LIBK(I+ISTT)
  JP=LKI+2
  JPL=LKI+NJMT
  DFX(JP:JPL)=DFX(JP:JPL)/VOL(JP:JPL)
  DFY(JP:JPL)=DFY(JP:JPL)/VOL(JP:JPL)
  DFZ(JP:JPL)=DFZ(JP:JPL)/VOL(JP:JPL)
  END DO
  END DO
!
  END DO
!.....OpenMP : Here ends this parallel loop
!
!.....OpenMP : Here ends this parallel section
!$OMP   END PARALLEL
!
!.......SET OLD GRADIENT = NEW GRADIENT FOR THE NEXT ITERATION
!
  IF(LC.NE.NIGRAD) THEN
  DFXO=DFX
  DFYO=DFY
  DFZO=DFZ
  ENDIF
!
  END DO
!
  RETURN
END SUBROUTINE GRADFI
!
!
!###############################################################
  SUBROUTINE GRADCO(FI,DFX,DFY,DFZ,FAC,IJP,IJN, XXC,YYC,ZZC,XCR,YCR,ZCR)
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine calculates contribution to the gradient
!     vector of a scalar FI at the CV center, arising from
!     an inner cell face (cell-face value of FI times the 
!     corresponding component of the surface vector).
!
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
!
!     For inner cells we use now gradcoloop. Gradco is used
!     only for interfaces now. G. Usera 29/Oct/2004.
!
!===============================================================
  DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
!
!.....COORDINATES OF POINT ON THE LINE CONNECTING CENTER AND NEIGHBOR,
!     OLD GRADIENT VECTOR COMPONENTS INTERPOLATED FOR THIS LOCATION
!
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
  FIE=FI(IJN)*FAC+FI(IJP)*FACP+DFXI*(XXC-XI)+DFYI*(YYC-YI)+ DFZI*(ZZC-ZI)
!
!.....GRADIENT CONTRIBUTION FROM CELL FACE
!
  DFXE=FIE*XCR
  DFYE=FIE*YCR
  DFZE=FIE*ZCR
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
  RETURN
END SUBROUTINE GRADCO
!
!
!###############################################################
  SUBROUTINE GRADCOLOOP(KSTTT,ISTTT,MKM,MIM,MJM,NPN, FI,DFX,DFY,DFZ,FACV,XXC,YYC,ZZC,XCR,YCR,ZCR)
  USE caffa3d_module
  IMPLICIT NONE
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
  DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA), XXC(NXYZA),YYC(NXYZA),ZZC(NXYZA),  &
      XCR(NXYZA),YCR(NXYZA),ZCR(NXYZA), FACV(NXYZA)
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
  FIE=FI(IJN)*FAC+FI(IJP)*FACP +DFXI*(XXC(IJP)-XI)+DFYI*(YYC(IJP)-YI) +DFZI*(ZZC(IJP)-ZI)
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
END SUBROUTINE GRADCOLOOP
!
!
!########################################################
  SUBROUTINE GRADBC(IJP,IJB,XCR,YCR,ZCR, DFX,DFY,DFZ,FI)
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine calculates the contribution of a 
!     boundary cell face to the gradient at CV-center.
!
!     Extended to 3D by G.Usera Oct/2004
!
!########################################################
  DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
!
  DFX(IJP)=DFX(IJP)+FI(IJB)*XCR
  DFY(IJP)=DFY(IJP)+FI(IJB)*YCR
  DFZ(IJP)=DFZ(IJP)+FI(IJB)*ZCR
!
  RETURN
END SUBROUTINE GRADBC
!
!
!#############################################################
  SUBROUTINE CALCSC(IFI,FI,FIO,FIOO)
  USE caffa3d_module
  IMPLICIT NONE
!#############################################################
!     This routine discretizes and solves the scalar transport
!     equations (temperature, turbulent kinetic energy, diss.).
!
!     Extended to 3D by G.Usera Oct/2004
!
!=============================================================
  DIMENSION FI(NXYZA),FIO(NXYZA),FIOO(NXYZA)
!
!.....CALCULATE GRADIENTS OF FI
!
  CALL GRADFI(FI,DPX,DPY,DPZ)
!
!.....INITIALIZE ARRAYS, SET BLENDING AND UNDER_RELAXATION COEFF.
!
  SU=0.; AP=0.
!
  GFI=GDS(IFI)
  URFFI=1./URF(IFI)
!
!.....CALCULATE FLUXES THROUGH INNER CV-FACES (EAST, NORTH & TOP)
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM-1
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL FLUXSC(IFI,IJK,IJK+NJ,XEC(IJK),YEC(IJK),ZEC(IJK), XER(IJK),YER(IJK),ZER(IJK), F1(IJK),  &
      AW(IJK+NJ),AE(IJK),FX(IJK),GFI,M,FI)
  END DO
  END DO
  END DO
  END DO
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM-1
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL FLUXSC(IFI,IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK), XNR(IJK),YNR(IJK),ZNR(IJK), F2(IJK),  &
      AS(IJK+1),AN(IJK),FY(IJK),GFI,M,FI)
  END DO
  END DO
  END DO
  END DO
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM-1
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL FLUXSC(IFI,IJK,IJK+NIJ,XTC(IJK),YTC(IJK),ZTC(IJK), XTR(IJK),YTR(IJK),ZTR(IJK), F3(IJK),  &
      AB(IJK+NIJ),AT(IJK),FZ(IJK),GFI,M,FI)
  END DO
  END DO
  END DO
  END DO
!
!.....CONTRIBUTION FROM O- AND C-GRID CUTS
!
  DO I=1,NOCBKAL
  IJP=IJLPBK(I)
  IJN=IJRPBK(I)
  MIJ=IBLKOCBK(I)
  CALL FLUXSC(IFI,IJP,IJN,XOCC(I),YOCC(I),ZOCC(I), XOCR(I),YOCR(I),ZOCR(I), FMOC(I),AL(I),AR(I),  &
      FOCBK(I),GFI,MIJ,FI)
  AP(IJP)=AP(IJP)-AR(I)
  AP(IJN)=AP(IJN)-AL(I)
  END DO
!
!.....UNSTEADY TERM CONTRIBUTION
!
  IF(LTIME) THEN
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  APT=DEN(IJK)*VOL(IJK)*DTR
  SU(IJK)=SU(IJK)+APT*((1.+GAMT)*FIO(IJK)-0.5*GAMT*FIOO(IJK))
  AP(IJK)=AP(IJK)+APT*(1.+0.5*GAMT)
  END DO
  END DO
  END DO
  END DO
  ENDIF
!
!.....INLET BOUNDARIES
!
  DO II=1,NINLBKAL
  IJP=IJPI(II)
  IJB=IJI(II)
  DPX(IJB)=DPX(IJP)
  DPY(IJB)=DPY(IJP)
  DPZ(IJB)=DPZ(IJP)
  CALL FLUXSC(IFI,IJP,IJB,XIC(II),YIC(II),ZIC(II), XIR(II),YIR(II),ZIR(II), FMI(II),CP,CB,ONE,  &
      ZERO,1,FI)
  AP(IJP)=AP(IJP)-CB
  SU(IJP)=SU(IJP)-CB*FI(IJB)
  END DO
!
!.....OUTLET BOUNDARIES
!
  DO IO=1,NOUTBKAL
  IJP=IJPO(IO)
  IJB=IJO(IO)
  DPX(IJB)=DPX(IJP)
  DPY(IJB)=DPY(IJP)
  DPZ(IJB)=DPZ(IJP)
  CALL FLUXSC(IFI,IJP,IJB,XOC(IO),YOC(IO),ZOC(IO), XUR(IO),YOR(IO),ZOR(IO), FMO(IO),CP,CB,ONE,  &
      ZERO,1,FI)
  AP(IJP)=AP(IJP)-CB
  SU(IJP)=SU(IJP)-CB*FI(IJB)
  END DO
!
!.....WALL BOUNDARY CONDITIONS AND SOURCES FOR TEMPERATURE
!
  IF(IFI.EQ.IEN) CALL TEMP
!
!.....WALL BOUNDARY CONDITIONS AND SOURCE FOR K-e
!
  IF(IFI.EQ.ITE) CALL KINE
  IF(IFI.EQ.IED) CALL DISE
!
!.....GENERIC SOURCE TERM MODIFICATIONS
!
  CALL SOURCESC(IFI,FI)
!
!.....FINAL COEFFICIENT AND SOURCE MATRIX FOR FI-EQUATION
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  AP(IJK)=(AP(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK) -AB(IJK)-AT(IJK))*URFFI
  SU(IJK)=SU(IJK)+(1.-URF(IFI))*AP(IJK)*FI(IJK)
  END DO
  END DO
  END DO
  END DO
!
!.....SOLVING EQUATION SYSTEM FOR FI-EQUATION
!
  CALL SOLVER(FI,IFI)
!
!.....SYMMETRY AND OUTLET BOUNDARIES
!
  DO IS=1,NSYMBKAL
  FI(IJS(IS))=FI(IJPS(IS))
  END DO
!
  DO IO=1,NOUTBKAL
  FI(IJO(IO))=FI(IJPO(IO))
  END DO
!
  RETURN
END SUBROUTINE CALCSC
!
!
!################################################################
  SUBROUTINE FLUXSC(IFI,IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR, FM,CAP,CAN,FAC,G,MB,FI)
  USE caffa3d_module
  IMPLICIT NONE
!################################################################
!     This routine calculates scalar fluxes (convective and
!     diffusive) through the cell face between nodes IJP and IJN.
!     It is analogous to the routine FLUXUV, see above. 
!
!     Modified by G.Usera for 3D treatment. Oct/2004
!     XXC, YYC, ZZC are the coordinates of the face center
!     while XCR, YCR, ZCR are the surface normal vector
!     components (aligned with the direction P->N so that
!     the normal vector is pointing outwards from the P cell)
!
!================================================================
  DIMENSION FI(NXYZA)
  REAL(KIND=IRLKIND) FM
!
!.....INTERPOLATE ALONG LINE P-N
!
  FACP=1.-FAC
  DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
!
!.....COMPUTE FM CORRECTED FOR RELATIVE MOVEMENT
!
  FM=FM-DENI*((WROTY(MB)*ZZC-WROTZ(MB)*YYC)*XCR+ (WROTZ(MB)*XXC-WROTX(MB)*ZZC)*YCR+ (WROTX(MB)*YY  &
      C-WROTY(MB)*XXC)*ZCR)
  FMI=MIN(FM,ZERO)
  FMX=MAX(FM,ZERO)
!
!.....INTERPOLATE ALONG LINE P-N
!
  FII=FI(IJN)*FAC+FI(IJP)*FACP
  VISI=VIS(IJN)*FAC+VIS(IJP)*FACP-VISC
  DFXI=DPX(IJN)*FAC+DPX(IJP)*FACP
  DFYI=DPY(IJN)*FAC+DPY(IJP)*FACP
  DFZI=DPZ(IJN)*FAC+DPZ(IJP)*FACP
!
!.....DIFFUSION COEFFICIENT
!
!.....Term DIFBAS added by G.Usera 04/Feb/2003
!.....Changed to field XDBF(IJP) by G.USera 31/May/2003
!
  IF(IFI.EQ.IEN) DCOEF=(VISC+VISI/SIGT)/PRANL
!
  IF(IFI.EQ.ITE) DCOEF=VISC+VISI/SIGTE
  IF(IFI.EQ.IED) DCOEF=VISC+VISI/SIGED
!
!.....DISTANCE VECTOR COMPONENTS, DIFFUSION COEFFICIENT
!
  XPN=XC(IJN)-XC(IJP)
  YPN=YC(IJN)-YC(IJP)
  ZPN=ZC(IJN)-ZC(IJP)
  VSOL=DCOEF*SQRT((XCR**2+YCR**2+ZCR**2)/ (XPN**2+YPN**2+ZPN**2))
!
!.....EXPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
!
  FCFIE=FM*FII
  FDFIE=DCOEF*(DFXI*XCR+DFYI*YCR+DFZI*ZCR)
!
!.....IMPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
!
  FCFII=FMI*FI(IJN)+FMX*FI(IJP)
  FDFII=VSOL*(DFXI*XPN+DFYI*YPN+DFZI*ZPN)
!
!.....COEFFICIENTS, DEFERRED CORRECTION, SOURCE TERMS
!
  CAN=-VSOL+FMI
  CAP=-VSOL-FMX
  FFIC=G*(FCFIE-FCFII)
  SU(IJP)=SU(IJP)-FFIC+FDFIE-FDFII
  SU(IJN)=SU(IJN)+FFIC-FDFIE+FDFII
!
  RETURN
END SUBROUTINE FLUXSC
!
!
!############################################################### 
  SUBROUTINE TEMP
  USE caffa3d_module
  IMPLICIT NONE
!###############################################################
!     This routine assembles the source terms (volume integrals)
!     and applies wall boundary conditions for the temperature
!     (energy) equation.
!
!     Extended to 3D by G.Usera Oct/2004
!
!===============================================================
!
!.....NO VOLUMETRIC SOURCES OF THERMAL ENERGY 
!
!.....ISOTHERMAL WALL BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO IW=IWST+1,IWST+NWALI
  IJP=IJPW(IW)
  IJB=IJW(IW)
  COEF=DCOEF*SRDW(IW)
  AP(IJP)=AP(IJP)+COEF
  SU(IJP)=SU(IJP)+COEF*T(IJB)
  END DO
  END DO
!
!.....ADIABATIC WALL BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO IW=IWAT+1,IWAT+NWALA
  T(IJW(IW))=T(IJPW(IW))
  END DO
  END DO
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls TT modifications routine
!
  CALL INNWALLTT
!
  RETURN
END SUBROUTINE TEMP
!
!########################################################
  SUBROUTINE SETIND(M)
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine sets the indices for the current grid
!     block.
!
!     Extended to 3D by G.Usera Oct/2004
!
!========================================================     
!
  NI=NIBK(M)
  NJ=NJBK(M)
  NK=NKBK(M)
  IST=IBK(M)
  JST=JBK(M)
  KST=KBK(M)
  IJKST=IJKBK(M)
  NIJK=NIJKBK(M)
!
  NINL=NINLBK(M)
  NOUT=NOUTBK(M)
  NSYM=NSYMBK(M)
  NWAL=NWALBK(M)
  NWALA=NWALABK(M)
  NWALI=NWALIBK(M)
  IIST=IIBK(M)
  IOST=IOBK(M)
  ISST=ISBK(M)
  IWST=IWBK(M)
  IWAT=IWABK(M)
!
  NIM=NI-1
  NJM=NJ-1
  NKM=NK-1
  NIJ=NI*NJ
!
  RETURN
END SUBROUTINE SETIND
!
!
!########################################################
  SUBROUTINE INIT
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine reads input parameters, grid data etc.
!
!     Extended to 3D and block-structured grids 
!     by G.Usera Oct/2004
!========================================================
!
!.....READ INPUT DATA IN THE FOLLOWING ORDER OF RECORDS:
!
!   1.  TITLE FOR THE PROBLEM SOLVED;
!   2.  LOGICAL CONTROL PARAMETERS;
!   3.  INDICES OF MONITORING LOCATION AND PRESSURE REFERENCE POINT,
!       NUMBER OF PRESSURE CORRECTIONS AND ITERATIONS ON GRADIENT;
!   4.  CONVERGENCE AND DIVERGENCE CRITERION, SIP-PARAMETER;
!   5.  DENSITY, DYNAMIC VISCOSITY AND PRANDTL NUMBER;
!   6.  GRAVITY COMP., EXPANSION COEF., HOT, COLD AND REFERENCE TEMP.;
!   7.  FIELD INITIALIZATION (UIN,VIN,WIN,PIN,TIN,TEIN,EDIN);
!   8.  LID VELOCITY AND PHYSICAL PARAMETERS;
!   9.  NO. OF TIME STEPS, OUTPUT CONTROL, TIME STEP, BLENDING FACTOR;
!  10.  LOGICAL CONTROL VARIABLES (EQ. TO BE SOLVED: U,V,W,PP,T,SMG,TE,ED,VIS);
!  11.  UNDER-RELAXATION FACTORS;
!  12.  CONVERGENCE CRITERION FOR INNER ITERATIONS;
!  13.  MAXIMUM ALLOWED NUMBER OF INNER ITERATIONS;
!  14.  BLENDING FACTOR FOR CONVECTIVE FLUXES;
!  15.  NUMBER OF OUTER ITERATIONS PER TIME STEP
!  16.  NUMBER OF GRID BLOCKS
!
  READ(5,'(A50)') TITLE
  READ(5,*) LREAD,LWRITE,LTEST,LOUTS,LOUTE,LTIME,LGRAD
  READ(5,*) IMON,JMON,KMON,MMON,IPR,JPR,KPR,MPR,NPCOR,NIGRAD
  READ(5,*) SORMAX,SLARGE,ALFA
  READ(5,*) DENS,VISC,PRANL
  READ(5,*) GRAVX,GRAVY,GRAVZ,BETA,TH,TC,TREF
  READ(5,*) UIN,VIN,WIN,PIN,TIN,TEIN,EDIN
  READ(5,*) ULID,TPER,TGEN
  READ(5,*) ITSTEP,NOTT,DT,GAMT
  READ(5,*) (LCAL(I),I=1,NFI)
  READ(5,*) (URF(I),I=1,NFI)
  READ(5,*) (SOR(I),I=1,NFI)
  READ(5,*) (NSW(I),I=1,NFI)
  READ(5,*) (GDS(I),I=1,NFI)
  READ(5,*) LSG
  READ(5,*) NBLKS
!
!     Steady lid-driven cavity flow                     TITLE
!     F T F F F T F                                     LREAD,LWRITE,LTEST,LOUTS,LOUTE,LTIME,LGRAD
!     10 18 05 01 2 2 2 01 1 1                          IMON,JMON,KMON,MMON,IPR,JPR,KPR,MPR,NPCOR,NIGRAD
!     1.e-6 1.e30 0.92                                  SORMAX,SLARGE,ALFA
!     1.00E+0 1.00E-3 1.00                              DENSIT,VISC,PRANL
!     +0.0 +0.0 +0.0 +0.0 283.0 283.0 283.0             GRAVX,GRAVY,GRAVZ,BETA,TH,TC,TREF
!     +0.0 +0.0 +0.0 +0.0 278.0 +0.0 +0.0               UIN,VIN,WIN,PIN,TIN,TEIN,EDIN
!     1.00   0.0   0.0                                  ULID,TPER,TGEN
!     100 10  1.  0.                                    ITSTEP,NOTT,DT,GAMT
!     T    T    T    T     F     F    F    F    F       (LCAL(I),I=1,NFI)
!     0.8  0.8  0.8  0.2   0.8   1.0  0.5  0.5  0.5     (URF(I),I=1,NFI)
!     0.1  0.1  0.1  0.02  0.1   0.0  0.1  0.1  0.0     (SOR(I),I=1,NFI)
!     5    5    5    10    3     1    3    3    1       (NSW(I),I=1,NFI)
!     1.0  1.0  1.0  0.6   0.7   0.0  0.0  0.0  0.0     (GDS(I),I=1,NFI)
!     10                                                LSG
!     2
!
!     cavmpA
!     cavmpB
!     0
!
!.....READ BLOCK AND GRID DATA, GEOMETRY 
!
  CALL READGRIDS
!
!.....OFFSET B.C. INDEXES
!
  CALL OFFSETBC
!
!.....CHECK IF MONITORING POINT IS OK.
!
  IF(IMON.GT.NIBK(MMON)-1) IMON=NIBK(MMON)/2
  IF(JMON.GT.NJBK(MMON)-1) JMON=NJBK(MMON)/2
  IF(KMON.GT.NKBK(MMON)-1) KMON=NKBK(MMON)/2
!
!.....SET MONITORING LOCATION 
!
  IJKMON=LKBK(KBK(MMON)+KMON)+LIBK(IBK(MMON)+IMON)+JMON
!
!.....SET PRESSURE REFERENCE LOCATION
!
  IJKPR=LKBK(KBK(MPR)+KPR)+LIBK(IBK(MPR)+IPR)+JPR
!
!.....RECIPROCAL VALUES OF URF & TIME STEP
!
  URFU=1./(URF(IU)+SMALL)
  URFV=1./(URF(IV)+SMALL)
  URFW=1./(URF(IWW)+SMALL)
  DTR=1./DT
!
!.....INITIALIZE VISCOSITY AND DENSITY AT ALL NODES
!
  VIS=VISC
  DEN=DENS
!
!.....INITIALIZE VARIABLES AT INNER NODES OF ALL GRID BLOCKS
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  U(IJK) =UIN
  V(IJK) =VIN
  W(IJK) =WIN
  P(IJK) =PIN
  T(IJK) =TIN
  UO(IJK)=UIN
  VO(IJK)=VIN
  WO(IJK)=WIN
  TO(IJK)=TIN
  TE(IJK)=TEIN
  ED(IJK)=EDIN
  TEO(IJK)=TEIN
  EDO(IJK)=EDIN
  END DO
  END DO
  END DO
  END DO
!
!.....Initialize Geometry. Added by G.Usera Oct/2004
!
  CALL INITGEO
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Inner Walls Initialization Routine
!
  CALL INNWALLS
!
!.....This Call added by G.Usera Oct/2004
!.....Call to Special I.C. Routine           
!
  CALL INITCOND
!
  RETURN
END SUBROUTINE INIT
!
!
!###########################################################
  SUBROUTINE READGRIDS
  USE caffa3d_module
  IMPLICIT NONE
!###########################################################
!     This routine reads the block and grid files where
!     information about topology, geometry and boundary
!     is stored.
!
!     First the 'block' file ('name'.bck) file is read
!     and then each grid block is read through a loop.
!
!     This routine was added by G.Usera to acomodate the
!     extension to 3D and, specially, block structured grids
!
!===========================================================
!
!
!.....READ BLOCK FILE (UNIT=4)
!
  READ(4)  NBLKS,NIBKAL,NJBKAL,NKBKAL,NIJKBKAL, NINLBKAL,NOUTBKAL,NSYMBKAL,NWALBKAL, NOCBKAL,  &
      NIABK,NOABK,NSABK,NWABK,NOCABK
!
  READ(4) (LIBK(I) ,I=1,NIBKAL),( LKBK(I),I=1,NKBKAL), (NIBK(I) ,I=1,NBLKS) ,( NJBK(I),I=1,  &
      NBLKS), (NKBK(I) ,I=1,NBLKS) ,(  IBK(I),I=1,NBLKS), ( JBK(I) ,I=1,NBLKS) ,(  KBK(I),I=1,  &
      NBLKS), (IJKBK(I),I=1,NBLKS),(NIJKBK(I),I=1,NBLKS)
!
  READ(4) (NINLBK(I),I=1,NBLKS),(IIBK(I),I=1,NBLKS), (NOUTBK(I),I=1,NBLKS),(IOBK(I),I=1,NBLKS),  &
      (NWALBK(I),I=1,NBLKS),(IWBK(I),I=1,NBLKS), (NSYMBK(I),I=1,NBLKS),(ISBK(I),I=1,NBLKS),  &
      (NWALABK(I),I=1,NBLKS),(IWABK(I),I=1,NBLKS), (NWALIBK(I),I=1,NBLKS)
!
  READ(4) (IJLPBK(I) ,I=1,NOCABK),(IJLBBK(I) ,I=1,NOCABK), (IJRPBK(I) ,I=1,NOCABK),(IJRBBK(I) ,  &
      I=1,NOCABK), (IJOC1BK(I),I=1,NOCABK),(IJOC2BK(I),I=1,NOCABK), (IJOC3BK(I),I=1,NOCABK),  &
      (IJOC4BK(I),I=1,NOCABK), (FOCBK(I)  ,I=1,NOCABK),(ITAGOCBK(I),I=1,NOCABK), (IBLKOCBK(I),  &
      I=1,NOCABK)
!
!.....LOOP THROUGH BLOCKS READING EACH GRID BLOCK FILE INTO THE ARRAYS
!
  DO M=1,NBLKS
!
  CALL SETIND(M)
!
!.....READ FILE NAME FOR THIS GRID BLOCK, OPEN FILE
!
  READ(5,'(A6)') NAMEGRD
  WRITE(FILGRD,'(A6,4H.grd)') NAMEGRD
  OPEN (UNIT=8,FILE=FILGRD,FORM='binary')
  REWIND(8)
!
  READ(8) NI,NJ,NK,NIJK,NIABK,NOABK,NSABK,NWABK,NOCABK, NWAISBK,NWAADBK,NINX,NOUX,NSYX,NWAX,NOCX
!
!.....ARRAY XEC IS USED HERE FOR 'dummy' READING
!
  READ(8) (XEC(I),I=1,NI),(XEC(K),K=1,NK)
!
  READ(8) (IJI(I),I=IIST+1,IIST+NINX),(IJPI(I),I=IIST+1,IIST+NINX), (IJI1(I) ,I=IIST+1,  &
      IIST+NINX),(IJI2(I),I=IIST+1,IIST+NINX), (IJI3(I) ,I=IIST+1,IIST+NINX),(IJI4(I),I=IIST+1,  &
      IIST+NINX), (ITAGI(I),I=IIST+1,IIST+NINX)
!
  READ(8) (IJO(I),I=IOST+1,IOST+NOUX),(IJPO(I),I=IOST+1,IOST+NOUX), (IJO1(I) ,I=IOST+1,  &
      IOST+NOUX),(IJO2(I),I=IOST+1,IOST+NOUX), (IJO3(I) ,I=IOST+1,IOST+NOUX),(IJO4(I),I=IOST+1,  &
      IOST+NOUX), (ITAGO(I),I=IOST+1,IOST+NOUX)
!
  READ(8) (IJW(I),I=IWST+1,IWST+NWAX),(IJPW(I),I=IWST+1,IWST+NWAX), (IJW1(I) ,I=IWST+1,  &
      IWST+NWAX),(IJW2(I),I=IWST+1,IWST+NWAX), (IJW3(I) ,I=IWST+1,IWST+NWAX),(IJW4(I),I=IWST+1,  &
      IWST+NWAX), (ITAGW(I),I=IWST+1,IWST+NWAX)
!
  READ(8) (IJS(I),I=ISST+1,ISST+NSYX),(IJPS(I),I=ISST+1,ISST+NSYX), (IJS1(I) ,I=ISST+1,  &
      ISST+NSYX),(IJS2(I),I=ISST+1,ISST+NSYX), (IJS3(I) ,I=ISST+1,ISST+NSYX),(IJS4(I),I=ISST+1,  &
      ISST+NSYX), (ITAGS(I),I=ISST+1,ISST+NSYX)
!
!
!.....ARRAY XEC IS USED HERE FOR 'dummy' READING
!
  READ(8) (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX), (XEC(I),  &
      I=1,NOCX), (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX)
!
  READ(8) (X(I),I=IJKST+1,IJKST+NIJK),(Y(I),I=IJKST+1,IJKST+NIJK), (Z(I) ,I=IJKST+1,IJKST+NIJK),  &
      (XC(I),I=IJKST+1,IJKST+NIJK), (YC(I),I=IJKST+1,IJKST+NIJK), (ZC(I),I=IJKST+1,IJKST+NIJK),  &
      (FX(I),I=IJKST+1,IJKST+NIJK), (FY(I),I=IJKST+1,IJKST+NIJK), (FZ(I),I=IJKST+1,IJKST+NIJK),  &
      (VOL(I),I=IJKST+1,IJKST+NIJK), (SRDW(I),I=IWST+1,IWST+NWAX),(XNW(I),I=IWST+1,IWST+NWAX),  &
      (YNW(I) ,I=IWST+1,IWST+NWAX),(ZNW(I),I=IWST+1,IWST+NWAX), (SRDS(I),I=ISST+1,ISST+NSYX),  &
      (XNS(I),I=ISST+1,ISST+NSYX), (YNS(I),I=ISST+1,ISST+NSYX),(ZNS(I),I=ISST+1,ISST+NSYX),
!
!.....ARRAY XEC IS USED HERE FOR 'dummy' READING
!
  (XEC(I),I=1,NOCX)
!
  REWIND 8
  CLOSE(UNIT=8)
!
  END DO
!
!
  RETURN
END SUBROUTINE READGRIDS
!
!
!###########################################################
  SUBROUTINE OUTIN
  USE caffa3d_module
  IMPLICIT NONE
!###########################################################
!     This routine prints title and parameters used in
!     computation.
!
!     Extended to 3D by G.Usera Oct/2004
!
!===========================================================
!
!.....PRINT TITLE, DENSITY, VISCOSITY, CONV. CRITERION, SIP-PARAMETER
!
  WRITE(2,'(A50)') TITLE
  WRITE(2,*) '====================================================='
  WRITE(2,*) '  '
  WRITE(2,*) '     FLUID DENSITY     : ',DENS
  WRITE(2,*) '     DYNAMIC VISCOSITY : ',VISC
  WRITE(2,*) '     CONVERGENCE CRIT. : ',SORMAX
  WRITE(2,*) '     SIP-PARAMETER     : ',ALFA
  WRITE(2,*) '    '
  WRITE(2,*) '    '
!
!
!
!.....PRINT PARAMETERS FOR ENERGY EQUATION
!
  IF(LCAL(IEN)) THEN
  WRITE(2,*) '     PRANDTL NUMBER        : ',PRANL
  WRITE(2,*) '     HOT WALL TEMPERATURE  : ',TH
  WRITE(2,*) '     COLD WALL TEMPERATURE : ',TC
  WRITE(2,*) '     REFERENCE TEMPERATURE : ',TREF
  WRITE(2,*) '     '
  ENDIF
!
!.....PRINT UNDER-RELAXATION FACTORS
!
  IF(LCAL(IU))  WRITE(2,*) '     UNDER-RELAXATION FOR U: ',URF(IU)
  IF(LCAL(IV))  WRITE(2,*) '     UNDER-RELAXATION FOR V: ',URF(IV)
  IF(LCAL(IWW)) WRITE(2,*) '     UNDER-RELAXATION FOR W: ',URF(IWW)
  IF(LCAL(IP))  WRITE(2,*) '     UNDER-RELAXATION FOR P: ',URF(IP)
  IF(LCAL(IEN)) WRITE(2,*) '     UNDER-RELAXATION FOR T: ',URF(IEN)
  IF(LCAL(ITE)) WRITE(2,*) '     UNDER-RELAXATION FOR TE:',URF(ITE)
  IF(LCAL(IED)) WRITE(2,*) '     UNDER-RELAXATION FOR ED:',URF(IED)
  WRITE(2,*) '     '
!
!.....PRINT BLENDING FACTORS FOR CONVECTIVE FLUXES (CDS-PART)
!
  WRITE(2,*) '     DIFFUSIVE FLUXES DISCRETIZED USING CDS '
  WRITE(2,*) '     CONTRIBUTION OF CDS VS. UDS IN CONV. FLUXES: '
  IF(LCAL(IU))  WRITE(2,*) '     BLENDING FACTOR FOR U: ',GDS(IU)
  IF(LCAL(IV))  WRITE(2,*) '     BLENDING FACTOR FOR V: ',GDS(IV)
  IF(LCAL(IWW)) WRITE(2,*) '     BLENDING FACTOR FOR W: ',GDS(IWW)
  IF(LCAL(IEN)) WRITE(2,*) '     BLENDING FACTOR FOR T: ',GDS(IEN)
  IF(LCAL(ITE)) WRITE(2,*) '     BLENDING FACTOR FOR TE:',GDS(ITE)
  IF(LCAL(IED)) WRITE(2,*) '     BLENDING FACTOR FOR ED:',GDS(IED)
  WRITE(2,*) '     '
!
!.....PRINT CONVERGENCE CRITERION FOR INNER ITERATIONS
!
  IF(LCAL(IU))  WRITE(2,*) '     CONV. CRIT. FOR U: ',SOR(IU)
  IF(LCAL(IV))  WRITE(2,*) '     CONV. CRIT. FOR V: ',SOR(IV)
  IF(LCAL(IWW)) WRITE(2,*) '     CONV. CRIT. FOR W: ',SOR(IWW)
  IF(LCAL(IP))  WRITE(2,*) '     CONV. CRIT. FOR P: ',SOR(IP)
  IF(LCAL(IEN)) WRITE(2,*) '     CONV. CRIT. FOR T: ',SOR(IEN)
  IF(LCAL(ITE)) WRITE(2,*) '     CONV. CRIT. FOR TE:',SOR(ITE)
  IF(LCAL(IED)) WRITE(2,*) '     CONV. CRIT. FOR ED:',SOR(IED)
  WRITE(2,*) '     '
!
!.....PRINT MAXIMUM NUMBER OF INNER ITERATIONS
!
  IF(LCAL(IU))  WRITE(2,*) '     MAX. INNER ITER. FOR U: ',NSW(IU)
  IF(LCAL(IV))  WRITE(2,*) '     MAX. INNER ITER. FOR V: ',NSW(IV)
  IF(LCAL(IWW)) WRITE(2,*) '     MAX. INNER ITER. FOR W: ',NSW(IWW)
  IF(LCAL(IP))  WRITE(2,*) '     MAX. INNER ITER. FOR P: ',NSW(IP)
  IF(LCAL(IEN)) WRITE(2,*) '     MAX. INNER ITER. FOR T: ',NSW(IEN)
  IF(LCAL(ITE)) WRITE(2,*) '     MAX. INNER ITER. FOR TE:',NSW(ITE)
  IF(LCAL(IED)) WRITE(2,*) '     MAX. INNER ITER. FOR ED:',NSW(IED)
  WRITE(2,*) '     '
!
!.....PRINT TIME STEP SIZE, OUTPUT CONTROL, BLENDING FACTOR
!
  IF(LTIME) THEN
  OMGT=1.-GAMT
  WRITE(2,*) '     TIME STEP SIZE:                  ',DT
  WRITE(2,*) '     NUMBER OF TIME STEPS TO PERFORM: ',ITSTEP
  WRITE(2,*) '     SAVE RESULTS EVERY   ',NOTT,' TIME STEPS'
  WRITE(2,*) '     BLENDING ',GAMT,' OF THREE TIME LEVEL SCHEME'
  WRITE(2,*) '         WITH ',OMGT,' OF IMPLICIT EULER SCHEME '
  WRITE(2,*) '     '
  ENDIF
!
  RETURN
END SUBROUTINE OUTIN
!
!
!###########################################################
  SUBROUTINE OUTRES
  USE caffa3d_module
  IMPLICIT NONE
!###########################################################
!     This routine prints out the variable fields.
!
!     Extended to 3D by G.Usera Oct/2004
!
!===========================================================
!
!.....PRINT VELOCITIES, PRESSURE AND TEMPERATURE
!
  DO M=1,NBLKS
  IF(LCAL(IU))  CALL PRINT(M,U,'U VEL.')
  IF(LCAL(IV))  CALL PRINT(M,V,'V VEL.')
  IF(LCAL(IP))  CALL PRINT(M,P,'PRESS.')
  IF(LCAL(IEN)) CALL PRINT(M,T,'TEMPER')
  IF(LCAL(ITE)) CALL PRINT(M,TE,'TKENE.')
  IF(LCAL(IED)) CALL PRINT(M,ED,'EDISI.')
  END DO
!
!.....PRINT MASS FLUXES IF TESTING
!
  IF(LTEST.AND.LCAL(IU)) CALL PRINT(F1,'MASS_E')
  IF(LTEST.AND.LCAL(IU)) CALL PRINT(F2,'MASS_N')
!
  RETURN
!
END SUBROUTINE OUTRES
!
!
!##########################################################
  SUBROUTINE PRINT(M,FI,HEDFI)
  USE caffa3d_module
  IMPLICIT NONE
!##########################################################
!     This routine prints the field variables in an easy to
!     read form.
!
!     Extended to 3D by G.Usera Oct/2004
!
!==========================================================
  DIMENSION FI(NXYZA)
  CHARACTER(LEN=6) HEDFI
!
!.....SET INDICES, PRINT HEADER, FIND HOW MANY 12-COLUMN BLOCKS
!
  CALL SETIND(M)
  WRITE(2,20) HEDFI
!
  NL=NI/12+1
  IF(MOD(NI,12).EQ.0) NL=NL-1
!
!.....PRINT THE ARRAY FI
!
  DO K=1,NK
  LKK=LKBK(K+KST)
  WRITE(2,21) K
  IEND=0
!
  DO L=1,NL
  IBEG=IEND+1
  IEND=MIN(IBEG+11,NI)
  WRITE(2,'(3X,4HI = ,I3,11I10)') (I,I=IBEG,IEND)
  WRITE(2,*) '  J'
  DO J=NJ,1,-1
  WRITE(2,'(1X,I3,1P12E10.2)') J,(FI(LKK+LIBK(I+IST)+J),I=IBEG,IEND)
  END DO
  END DO
!
  END DO
!
20    FORMAT(2X,26('*-'),6X,A6,6X,26('-*'))
21    FORMAT(2X,26('*-'),6X,'K=',I4,6X,26('-*'))
!
  RETURN
END SUBROUTINE PRINT
!
!
!########################################################
  SUBROUTINE SETDAT
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     In this routine some constants are assigned values.
!
!     Extended to 3D by G.Usera Oct/2004
!
!========================================================
!
  IU=1
  IV=2
  IWW=3
  IP=4
  IEN=5
!
  SMALL=1.E-20
  GREAT=1.E+20
  ONE=1.0
  ZERO=0.
  PII=3.14159265358979
!
!
  RETURN
END SUBROUTINE SETDAT
!
!
!###################################################################
  SUBROUTINE POST(ICOUNT)
  USE caffa3d_module
  IMPLICIT NONE
!###################################################################
!     This routine prepares and saves data for post-processing, in
!     the format required by the post-processor. Since the post-
!     processor knows nothing about the grid type, variable values
!     at boundary nodes along C- and O-grid cuts must be calculated
!     (they are never used in the calculation). Also, block corner
!     values are never used in the computation but are needed in the
!     post-processor (they are simply set equal to the values at
!     the node next to corner). Also, mass fluxes through boundary 
!     faces need to be calculated and stored in arrays F1
!     and F2, for consistency with post-processor.
!
!     Extended to 3D by G.Usera Oct/2004
!
!===================================================================
  CHARACTER DSN*3
!
!.....SET 'BOUNDARY VALUES' AT O- AND C-GRID CUTS
!
  DO I=1,NOCBKAL
  IJBL=IJLBBK(I)
  IJBR=IJRBBK(I)
  U(IJBL)=0.
  V(IJBL)=0.
  W(IJBL)=0.
  P(IJBL)=0.
  T(IJBL)=0.
  TE(IJBL)=0.
  ED(IJBL)=0.
  U(IJBR)=0.
  V(IJBR)=0.
  W(IJBR)=0.
  P(IJBR)=0.
  T(IJBR)=0.
  TE(IJBR)=0.
  ED(IJBR)=0.
  END DO
!
  DO I=1,NOCBKAL
  IJP=IJLPBK(I)
  IJN=IJRPBK(I)
  IJBL=IJLBBK(I)
  IJBR=IJRBBK(I)
  FACA=SQRT(XOCR(I)**2+YOCR(I)**2+ZOCR(I)**2)/ SQRT(XBCR(I)**2+YBCR(I)**2+ZBCR(I)**2)
  FACN=FACA*FOCBK(I)
  FACP=FACA*(1.-FOCBK(I))
!
  U(IJBL) = U(IJBL)+ U(IJN)*FACN+ U(IJP)*FACP
  V(IJBL) = V(IJBL)+ V(IJN)*FACN+ V(IJP)*FACP
  W(IJBL) = W(IJBL)+ W(IJN)*FACN+ W(IJP)*FACP
  P(IJBL) = P(IJBL)+ P(IJN)*FACN+ P(IJP)*FACP
  T(IJBL) = T(IJBL)+ T(IJN)*FACN+ T(IJP)*FACP
  TE(IJBL)=TE(IJBL)+TE(IJN)*FACN+TE(IJP)*FACP
  ED(IJBL)=ED(IJBL)+ED(IJN)*FACN+ED(IJP)*FACP
!
  U(IJBR) = U(IJBR)+ U(IJN)*FACN+ U(IJP)*FACP
  V(IJBR) = V(IJBR)+ V(IJN)*FACN+ V(IJP)*FACP
  W(IJBR) = W(IJBR)+ W(IJN)*FACN+ W(IJP)*FACP
  P(IJBR) = P(IJBR)+ P(IJN)*FACN+ P(IJP)*FACP
  T(IJBR) = T(IJBR)+ T(IJN)*FACN+ T(IJP)*FACP
  TE(IJBR)=TE(IJBR)+TE(IJN)*FACN+TE(IJP)*FACP
  ED(IJBR)=ED(IJBR)+ED(IJN)*FACN+ED(IJP)*FACP
  END DO
!
!.....CALCULATE WEST AND EAST BOUNDARY MASS FLUXES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(1+IST)+J
  F1(IJK)=-DEN(IJK)*(U(IJK)*XER(IJK)+V(IJK)*YER(IJK)+ W(IJK)*ZER(IJK))
!
  IJK=LKBK(K+KST)+LIBK(NIM+IST)+J
  F1(IJK)=DEN(IJK+NJ)*(U(IJK+NJ)*XER(IJK)+V(IJK+NJ)*YER(IJK)+ W(IJK+NJ)*ZER(IJK))
  END DO
  END DO
  END DO
!
!.....CALCULATE SOUTH AND NORTH BOUNDARY MASS FLUXES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  IJK=LKBK(K+KST)+LIBK(I+IST)+1
  F2(IJK)=-DEN(IJK)*(U(IJK)*XNR(IJK)+V(IJK)*YNR(IJK)+ W(IJK)*ZNR(IJK))
!
  IJK=LKBK(K+KST)+LIBK(I+IST)+NJM
  F2(IJK)=DEN(IJK+1)*(U(IJK+1)*XNR(IJK)+V(IJK+1)*YNR(IJK)+ W(IJK+1)*ZNR(IJK))
  END DO
  END DO
  END DO
!
!.....CALCULATE BOTTOM AND TOP BOUNDARY MASS FLUXES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(1+KST)+LIBK(I+IST)+J
  F3(IJK)=-DEN(IJK)*(U(IJK)*XTR(IJK)+V(IJK)*YTR(IJK)+ W(IJK)*ZTR(IJK))
!
  IJK=LKBK(NKM+KST)+LIBK(I+IST)+J
  F3(IJK)=DEN(IJK+NIJ)*(U(IJK+NIJ)*XTR(IJK)+V(IJK+NIJ)*YTR(IJK)+ W(IJK+NIJ)*ZTR(IJK))
  END DO
  END DO
  END DO
!
!.....LOOP THROUGH BLOCKS
!
  DO M=1,NBLKS
  CALL SETIND(M)
!
!.....COMPUTE EDGE VALUES
!
  DO K=2,NKM
!.....South-West Edge
  IJKP=LKBK(K+KST)+LIBK(1+IST)+1
  U(IJKP)=U(IJKP+1)
  V(IJKP)=V(IJKP+1)
  W(IJKP)=W(IJKP+1)
  P(IJKP)=P(IJKP+1)
  T(IJKP)=T(IJKP+1)
  VIS(IJKP)=VIS(IJKP+1)
  TE(IJKP)=TE(IJKP+1)
  ED(IJKP)=ED(IJKP+1)
!.....South-East Edge
  IJKP=LKBK(K+KST)+LIBK(NI+IST)+1
  U(IJKP)=U(IJKP+1)
  V(IJKP)=V(IJKP+1)
  W(IJKP)=W(IJKP+1)
  P(IJKP)=P(IJKP+1)
  T(IJKP)=T(IJKP+1)
  VIS(IJKP)=VIS(IJKP+1)
  TE(IJKP)=TE(IJKP+1)
  ED(IJKP)=ED(IJKP+1)
!.....North-West Edge
  IJKP=LKBK(K+KST)+LIBK(1+IST)+NJ
  U(IJKP)=U(IJKP-1)
  V(IJKP)=V(IJKP-1)
  W(IJKP)=W(IJKP-1)
  P(IJKP)=P(IJKP-1)
  T(IJKP)=T(IJKP-1)
  VIS(IJKP)=VIS(IJKP-1)
  TE(IJKP)=TE(IJKP-1)
  ED(IJKP)=ED(IJKP-1)
!.....North-East Edge
  IJKP=LKBK(K+KST)+LIBK(NI+IST)+NJ
  U(IJKP)=U(IJKP-1)
  V(IJKP)=V(IJKP-1)
  W(IJKP)=W(IJKP-1)
  P(IJKP)=P(IJKP-1)
  T(IJKP)=T(IJKP-1)
  VIS(IJKP)=VIS(IJKP-1)
  TE(IJKP)=TE(IJKP-1)
  ED(IJKP)=ED(IJKP-1)
  END DO
!
  DO I=2,NIM
!.....Bottom-South Edge
  IJKP=LKBK(1+KST)+LIBK(I+IST)+1
  U(IJKP)=U(IJKP+1)
  V(IJKP)=V(IJKP+1)
  W(IJKP)=W(IJKP+1)
  P(IJKP)=P(IJKP+1)
  T(IJKP)=T(IJKP+1)
  VIS(IJKP)=VIS(IJKP+1)
  TE(IJKP)=TE(IJKP+1)
  ED(IJKP)=ED(IJKP+1)
!.....Bottom-North Edge
  IJKP=LKBK(1+KST)+LIBK(I+IST)+NJ
  U(IJKP)=U(IJKP-1)
  V(IJKP)=V(IJKP-1)
  W(IJKP)=W(IJKP-1)
  P(IJKP)=P(IJKP-1)
  T(IJKP)=T(IJKP-1)
  VIS(IJKP)=VIS(IJKP-1)
!.....Top-South Edge
  IJKP=LKBK(NK+KST)+LIBK(I+IST)+1
  U(IJKP)=U(IJKP+1)
  V(IJKP)=V(IJKP+1)
  W(IJKP)=W(IJKP+1)
  P(IJKP)=P(IJKP+1)
  T(IJKP)=T(IJKP+1)
  VIS(IJKP)=VIS(IJKP+1)
  TE(IJKP)=TE(IJKP+1)
  ED(IJKP)=ED(IJKP+1)
!.....Top-North Edge
  IJKP=LKBK(NK+KST)+LIBK(I+IST)+NJ
  U(IJKP)=U(IJKP-1)
  V(IJKP)=V(IJKP-1)
  W(IJKP)=W(IJKP-1)
  P(IJKP)=P(IJKP-1)
  T(IJKP)=T(IJKP-1)
  VIS(IJKP)=VIS(IJKP-1)
  TE(IJKP)=TE(IJKP-1)
  ED(IJKP)=ED(IJKP-1)
  END DO
!
  DO J=1,NJ
!.....Bottom-West Edge (and corners)
  IJKP=LKBK(1+KST)+LIBK(1+IST)+J
  U(IJKP)=U(IJKP+NI)
  V(IJKP)=V(IJKP+NI)
  W(IJKP)=W(IJKP+NI)
  P(IJKP)=P(IJKP+NI)
  T(IJKP)=T(IJKP+NI)
  VIS(IJKP)=VIS(IJKP+NI)
  TE(IJKP)=TE(IJKP+NI)
  ED(IJKP)=ED(IJKP+NI)
!.....Bottom-East Edge (and corners)
  IJKP=LKBK(1+KST)+LIBK(NI+IST)+J
  U(IJKP)=U(IJKP-NI)
  V(IJKP)=V(IJKP-NI)
  W(IJKP)=W(IJKP-NI)
  P(IJKP)=P(IJKP-NI)
  T(IJKP)=T(IJKP-NI)
  VIS(IJKP)=VIS(IJKP-NI)
  TE(IJKP)=TE(IJKP-NI)
  ED(IJKP)=ED(IJKP-NI)
!.....Top-West Edge (and corners)
  IJKP=LKBK(NK+KST)+LIBK(1+IST)+J
  U(IJKP)=U(IJKP+NI)
  V(IJKP)=V(IJKP+NI)
  W(IJKP)=W(IJKP+NI)
  P(IJKP)=P(IJKP+NI)
  T(IJKP)=T(IJKP+NI)
  VIS(IJKP)=VIS(IJKP+NI)
  TE(IJKP)=TE(IJKP+NI)
  ED(IJKP)=ED(IJKP+NI)
!.....Top-East Edge (and corners)
  IJKP=LKBK(NK+KST)+LIBK(NI+IST)+J
  U(IJKP)=U(IJKP-NI)
  V(IJKP)=V(IJKP-NI)
  W(IJKP)=W(IJKP-NI)
  P(IJKP)=P(IJKP-NI)
  T(IJKP)=T(IJKP-NI)
  VIS(IJKP)=VIS(IJKP-NI)
  TE(IJKP)=TE(IJKP-NI)
  ED(IJKP)=ED(IJKP-NI)
  END DO
!
!.....CLOSE LOOP THROUGH BLOCKS
!
  END DO
!
!.....WRITE SOLUTION ON A FILE FOR POST-PROCESSING
!
  IF(ICOUNT.LT.10) WRITE(DSN,'(I1,2H  )') ICOUNT
  IF(ICOUNT.GE.10.AND.ICOUNT.LT.100) WRITE(DSN,'(I2,1H )') ICOUNT
  IF(ICOUNT.GE.100) WRITE(DSN,'(I3)') ICOUNT
  WRITE(FILPOS,'(A6,1H.,A3)') NAME,DSN
!
!.....Here changed by G.Usera to write binary files Oct/2004
!
  OPEN (UNIT=8,FILE=FILPOS,FORM='binary')
  REWIND 8
!
  WRITE(8) ITIM,TIME,NBLKS,NIJKBKAL
  WRITE(8) (NIBK(I), I=1,NBLKS),(NJBK(I),I=1,NBLKS)
  WRITE(8) (NKBK(I), I=1,NBLKS),(IBK(I) ,I=1,NBLKS)
  WRITE(8) (JBK(I),  I=1,NBLKS),(KBK(I) ,I=1,NBLKS)
  WRITE(8) (IJKBK(I),I=1,NBLKS),(NIJKBK(I),I=1,NBLKS)
  WRITE(8) (X(IJ), IJ=1,NIJKBKAL),(Y(IJ), IJ=1,NIJKBKAL)
  WRITE(8) (Z(IJ), IJ=1,NIJKBKAL),(XC(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (YC(IJ),IJ=1,NIJKBKAL),(ZC(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (F1(IJ),IJ=1,NIJKBKAL),(F2(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (F3(IJ),IJ=1,NIJKBKAL),(U(IJ), IJ=1,NIJKBKAL)
  WRITE(8) (V(IJ), IJ=1,NIJKBKAL),(W(IJ), IJ=1,NIJKBKAL)
  WRITE(8) (P(IJ), IJ=1,NIJKBKAL),(T(IJ), IJ=1,NIJKBKAL)
  WRITE(8) (VIS(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (TE(IJ), IJ=1,NIJKBKAL),(ED(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (RESMON(IJ),IJ=1,NIJKBKAL)
!
!.....WRITE OUT VELOCITY GRADIENTS ALSO ?
!
  IF(LGRAD) THEN
  WRITE(8) (DUX(IJ),IJ=1,NIJKBKAL),(DUY(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (DUZ(IJ),IJ=1,NIJKBKAL),(DVX(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (DVY(IJ),IJ=1,NIJKBKAL),(DVZ(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (DWX(IJ),IJ=1,NIJKBKAL),(DWY(IJ),IJ=1,NIJKBKAL)
  WRITE(8) (DWZ(IJ),IJ=1,NIJKBKAL)
  ENDIF
!
  CLOSE(UNIT=8)
!
!.....RESET WEST AND EAST BOUNDARY MASS FLUXES TO ZERO
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO J=2,NJM
  F1(LKBK(K+KST)+LIBK(1+IST)+J)=0.
  F1(LKBK(K+KST)+LIBK(NIM+IST)+J)=0.
  END DO
  END DO
  END DO
!
!.....RESET SOUTH AND NORTH BOUNDARY MASS FLUXES TO ZERO
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  F2(LKBK(K+KST)+LIBK(I+IST)+1)=0.
  F2(LKBK(K+KST)+LIBK(I+IST)+NJM)=0.
  END DO
  END DO
  END DO
!
!.....RESET BOTTOM AND TOP BOUNDARY MASS FLUXES TO ZERO
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO I=2,NIM
  DO J=2,NJM
  F3(LKBK(1+KST)+LIBK(I+IST)+J)=0.
  F3(LKBK(NKM+KST)+LIBK(I+IST)+J)=0.
  END DO
  END DO
  END DO
!
  RETURN
END SUBROUTINE POST
!
!
!###################################################################
  SUBROUTINE SRES
  USE caffa3d_module
  IMPLICIT NONE
!###################################################################
!     This routine writes out the results onto a file
!     so that re-start is possible at a later stage.
!
!     Extended to 3D by G.Usera Oct/2004
!
!===================================================================
!
  WRITE(FILRES,'(A6,4H.res)') NAME
  OPEN (UNIT=3,FILE=FILRES,FORM='binary')
  REWIND 3
!
  WRITE(3)ITIM,TIME,(F1(IJK),IJK=1,NIJKBKAL), (F2(IJK),IJK=1,NIJKBKAL),(F3(IJK),IJK=1,NIJKBKAL),  &
      (U(IJK), IJK=1,NIJKBKAL),(V(IJK), IJK=1,NIJKBKAL), (W(IJK), IJK=1,NIJKBKAL),(P(IJK),  &
      IJK=1,NIJKBKAL), (T(IJK), IJK=1,NIJKBKAL),(TE(IJK), IJK=1,NIJKBKAL), (ED(IJK), IJK=1,  &
      NIJKBKAL),(FMOC(I),I=1,NOCBKAL)
!
  IF(LTIME) WRITE(3) (UO(IJK),IJK=1,NIJKBKAL), (VO (IJK),IJK=1,NIJKBKAL),(WO (IJK),IJK=1,  &
      NIJKBKAL), (TO (IJK),IJK=1,NIJKBKAL),(TEO(IJK), IJK=1,NIJKBKAL), (EDO(IJK),IJK=1,NIJKBKAL)
!
  CLOSE(UNIT=3)
!
  RETURN
END SUBROUTINE SRES
!
!
!########################################################
  SUBROUTINE INITGEO
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine initializes geometry arrays
!
!     Added by G.Usera (12/Oct/2004) to acomodate 3D
!     flow computations.
!========================================================
!
!.....Loop through nodes. East faces
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=1,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL CALCFACE(IJK,IJK-1,IJK-1-NIJ,IJK-NIJ, XEC(IJK),YEC(IJK),ZEC(IJK), XER(IJK),YER(IJK),ZER(IJK))
  END DO
  END DO
  END DO
  END DO
!
!.....Loop through nodes. North faces
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=2,NKM
  DO I=2,NIM
  DO J=1,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL CALCFACE(IJK-NJ,IJK,IJK-NIJ,IJK-NIJ-NJ, XNC(IJK),YNC(IJK),ZNC(IJK), XNR(IJK),YNR(IJK),  &
      ZNR(IJK))
!
  END DO
  END DO
  END DO
  END DO
!
!.....Loop through nodes. Top faces
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO K=1,NKM
  DO I=2,NIM
  DO J=2,NJM
  IJK=LKBK(K+KST)+LIBK(I+IST)+J
  CALL CALCFACE(IJK,IJK-NJ,IJK-NJ-1,IJK-1, XTC(IJK),YTC(IJK),ZTC(IJK), XTR(IJK),YTR(IJK),ZTR(IJK))
!
  END DO
  END DO
  END DO
  END DO
!
!.....Loop through Inlet faces
!
  DO II=1,NINLBKAL
  CALL CALCFACE(IJI1(II),IJI2(II),IJI3(II),IJI4(II), XIC(II),YIC(II),ZIC(II), XIR(II),YIR(II),  &
      ZIR(II))
  END DO
!
!.....Loop through Outlet faces
!
  DO IO=1,NOUTBKAL
  CALL CALCFACE(IJO1(IO),IJO2(IO),IJO3(IO),IJO4(IO), XOC(IO),YOC(IO),ZOC(IO), XUR(IO),YOR(IO),  &
      ZOR(IO))
  END DO
!
!.....Loop through OC faces
!
  DO I=1,NOCBKAL
  CALL CALCFACE(IJOC1BK(I),IJOC2BK(I),IJOC3BK(I),IJOC4BK(I), XOCC(I),YOCC(I),ZOCC(I), XOCR(I),  &
      YOCR(I),ZOCR(I))
  END DO
!
  RETURN
!
END SUBROUTINE INITGEO
!
!
!########################################################
  SUBROUTINE CALCFACE(IJK1,IJK2,IJK3,IJK4, XXXC,YYYC,ZZZC,XXCR,YYCR,ZZCR)
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine calculates the surface vector and
!     centre of cell IJK.
!
!     Added by G.Usera (12/Oct/2004) to acomodate 3D
!     flow computations.
!
!     IJK1,IJK2,IJK3,IJK4 define a face by its four corners
!     in clockwise order ( so that the normal vector points out)
!     XXXC,YYYC,ZZZC are the coord of baricenter of the face
!     XXCR,YYCR,ZZCR are the components of the (normal) surface
!     vector (pointing out)
!
!     See 8.6.4 for details
!
!========================================================
!
!.....Vectors to vertices ( from IJK1 to IJK2, IJK3 and IJK4 )
  DX12=X(IJK2)-X(IJK1)
  DY12=Y(IJK2)-Y(IJK1)
  DZ12=Z(IJK2)-Z(IJK1)
!
  DX13=X(IJK3)-X(IJK1)
  DY13=Y(IJK3)-Y(IJK1)
  DZ13=Z(IJK3)-Z(IJK1)
!
  DX14=X(IJK4)-X(IJK1)
  DY14=Y(IJK4)-Y(IJK1)
  DZ14=Z(IJK4)-Z(IJK1)
!
!.....Cross Products for triangle surface vectors 
!.....This is (IJK1,IJK2,IJK3)
  XR23=DY12*DZ13-DZ12*DY13
  YR23=DZ12*DX13-DX12*DZ13
  ZR23=DX12*DY13-DY12*DX13
!
!.....This is (IJK1,IJK3,IJK4)
  XR34=DY13*DZ14-DZ13*DY14
  YR34=DZ13*DX14-DX13*DZ14
  ZR34=DX13*DY14-DY13*DX14
!
!.....Face surface vectors (add both triangles)
  XXCR=0.5*(XR23+XR34)
  YYCR=0.5*(YR23+YR34)
  ZZCR=0.5*(ZR23+ZR34)
!
!.....Baricenters of each triangle
  DX12=(X(IJK1)+X(IJK2)+X(IJK3))/3
  DY12=(Y(IJK1)+Y(IJK2)+Y(IJK3))/3
  DZ12=(Z(IJK1)+Z(IJK2)+Z(IJK3))/3
!
  DX14=(X(IJK1)+X(IJK3)+X(IJK4))/3
  DY14=(Y(IJK1)+Y(IJK3)+Y(IJK4))/3
  DZ14=(Z(IJK1)+Z(IJK3)+Z(IJK4))/3
!
!.....Area of each triangle
  S23=SQRT(XR23**2+YR23**2+ZR23**2)
  S34=SQRT(XR34**2+YR34**2+ZR34**2)
!
!.....Baricenter of face (weighted average)
  XXXC=(DX12*S23+DX14*S34)/(S23+S34+SMALL)
  YYYC=(DY12*S23+DY14*S34)/(S23+S34+SMALL)
  ZZZC=(DZ12*S23+DZ14*S34)/(S23+S34+SMALL)
!
  RETURN
END SUBROUTINE CALCFACE
!
!
!########################################################
  SUBROUTINE OFFSETBC
  USE caffa3d_module
  IMPLICIT NONE
!########################################################
!     This routine modifies the index arrays of B.C.s
!     so that they include the inter-block offsets
!
!     Added by G.Usera (Oct/2004) to acomodate 3D
!     flow computations in block structures grids.
!========================================================
!
!.....INLET BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO II=IIST+1,IIST+NINL
  IJI(II) =IJI(II) +IJKST
  IJPI(II)=IJPI(II)+IJKST
  IJI1(II)=IJI1(II)+IJKST
  IJI2(II)=IJI2(II)+IJKST
  IJI3(II)=IJI3(II)+IJKST
  IJI4(II)=IJI4(II)+IJKST
  END DO
  END DO
!
!.....OUTLET BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO IO=IOST+1,IOST+NOUT
  IJO(IO) =IJO(IO) +IJKST
  IJPO(IO)=IJPO(IO)+IJKST
  IJO1(IO)=IJO1(IO)+IJKST
  IJO2(IO)=IJO2(IO)+IJKST
  IJO3(IO)=IJO3(IO)+IJKST
  IJO4(IO)=IJO4(IO)+IJKST
  END DO
  END DO
!
!.....SYMETRY BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO IS=ISST+1,ISST+NSYM
  IJS(IS) =IJS(IS) +IJKST
  IJPS(IS)=IJPS(IS)+IJKST
  IJS1(IS)=IJS1(IS)+IJKST
  IJS2(IS)=IJS2(IS)+IJKST
  IJS3(IS)=IJS3(IS)+IJKST
  IJS4(IS)=IJS4(IS)+IJKST
  END DO
  END DO
!
!.....WALL BOUNDARIES
!
  DO M=1,NBLKS
  CALL SETIND(M)
  DO IW=IWST+1,IWST+NWAL
  IJW(IW) =IJW(IW) +IJKST
  IJPW(IW)=IJPW(IW)+IJKST
  IJW1(IW)=IJW1(IW)+IJKST
  IJW2(IW)=IJW2(IW)+IJKST
  IJW3(IW)=IJW3(IW)+IJKST
  IJW4(IW)=IJW4(IW)+IJKST
  END DO
  END DO
!
!
  RETURN
!
END SUBROUTINE OFFSETBC
!
!
!---------------------------------------------------------------
!     Here come the routines with user-programmed input data and
!     user-programmed interpretation of results.
!     For each case, create separate user-files,
!     and copy them prior to compilation to the file 'user.f'
!     (routine BCIN provides boundary conditions)
!---------------------------------------------------------------
  INCLUDE 'user.f'
  INCLUDE 'innwalls.user.f'
  INCLUDE 'turbulence.models.f'
!---------------------------------------------------------------
!     Next lines incorporate the optional solvers. 
!     Only one file should contain the chosen solver in a 
!     subroutine of the form :
!
!     SUBROUTINE SOLVER(FI,IFI)
!
!     The other file should be left empty. It is convenient
!     to set up subdirectories with the desired combination
!     and use the -I<subdir> flag when compiling
!---------------------------------------------------------------
  INCLUDE 'cgstab3d.f'
  INCLUDE 'sipsol3d.f'
!---------------------------------------------------------------
!
