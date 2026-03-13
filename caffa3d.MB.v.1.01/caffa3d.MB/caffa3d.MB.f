C##########################################################
      PROGRAM CAFFA
C##########################################################
C     This version of CAFFA has been extended to 3D.
C     Please see below
C
C     Original Coments :
C 
C     This code incorporates the Finite Volume Method using
C     SIMPLE algorithm on colocated body-fitted grids. For
C     a description of the solution method, see the book by
C     Ferziger and Peric (1996) or paper by Demirdzic,
C     Muzaferija and Peric (1996). Description of code 
C     features is provided in the acompanying README-file.
C     This version is based on the laminar code including 
C     the multiple pressure corrections and the effects of 
C     non-smoothness of grid lines when computing gradients
C     (see code caffac.f in directory 2dgl) and includes the 
C     k-eps turbulence model, which was implemented by 
C     Martin Schmid, PhD student at the Institute of
C     Shipbuilding in Hamburg.
C
C     This is Version 1.3 of the code, August 1997.
C
C     The user may modify the code and give it to third
C     parties, provided that an acknowledgement to the
C     source of the original version is retained.
C
C                M. Peric, Hamburg, 1996
C                peric@schiffbau.uni-hamburg.de
C                M. Schmid, Hamburg, 1997
C                schmid@schiffbau.uni-hamburg.de
C
C
C     Coments added by G.Usera Oct/2004 :
C     
C     This version has been extended to 3D problems in
C     block-structured grids. The K-e model has been
C     retained and a simple Smagorinsky LES model
C     has been introduced as well.
C
C     However, the functionality of multiple grid
C     levels has been left out. A future
C     extension to multigrid is planed.
C
C     The 'K' index now refers to the third ('Z') direction,
C     and not to the grid level as before.
C
C     Also a new index 'M' has been introduced for the 
C     grid-block numbering. General interfaces, between
C     and within, grid blocks are treated now, in addition
C     to the original OC cuts. The domain is now block
C     structured then.
C
C     Otherwise, the original notation was kept wherever
C     possible, and the book by Ferziger & Peric has been
C     followed as closely as possible for the 3D extension,
C     as well as the multi-block treatment.
C
C     Also an option for the linear solver has been introduced.
C     The code can be compiled to run Stone's SIP Solver
C     or CGSTAB solver. Please see the read.me file
C
C     Optional compiler directives for OpenMP parallelization
C     at grid block level have been introduced. Please
C     see the readme file.
C       
C     Please note that this version of the code is not
C     supported by the original authors. Therefore they
C     are not responsible for any mistakes I may have
C     made in this extension.
C
C               G. Usera, Montevideo/Tarragona, 2004
C               
C               @ Universitat Rovira i Virgili, Catalunia
C                 gabusera@etseq.urv.es
C
C               @ Universidad de la Republica, Uruguay
C                 gusera@fing.edu.uy
C
C===========================================================
C NB: CAFFA stands for "Computer Aided Fluid Flow Analysis". 
C===========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'charac3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'grad3d.inc'
C
C.....SET SOME CONSTANTS
C
      CALL SETDAT
      CALL MODDAT
C
C.....READ PROBLEM NAME AND OPEN FILES
C
      PRINT *, ' ENTER PROBLEM NAME (SIX CHARACTERS):  '
      READ(*,'(A6)') NAME
      NCASE=INDEX(NAME,' ')
      IF(NCASE.NE.ZERO) STOP
      WRITE( FILIN,'(A6,4H.cin)') NAME
      WRITE(FILOUT,'(A6,4H.out)') NAME
      WRITE(FILBCK,'(A6,4H.bck)') NAME
C
      OPEN (UNIT=5,FILE=FILIN)
      OPEN (UNIT=2,FILE=FILOUT)
      OPEN (UNIT=4,FILE=FILBCK,FORM='binary')
      REWIND 2
      REWIND 5
      REWIND 4
C
C.....INPUT DATA AND INITIALIZATION
C
      CALL INIT
C
C.....INITIAL OUTPUT
C
      CALL OUTIN
      ITIM=0
      TIME=0.
C
C======================================================
C.....READ RESULTS OF PREVIOUS RUN IF REQUIRED
C======================================================
C
      IF(LREAD) THEN
          WRITE(FILRES,'(A6,4H.res)') NAME
          OPEN (UNIT=3,FILE=FILRES,FORM='binary')
          READ(3)ITIM,TIME,(F1(IJK),IJK=1,NIJKBKAL),
     *        (F2(IJK),IJK=1,NIJKBKAL),(F3(IJK),IJK=1,NIJKBKAL),
     *        (U(IJK), IJK=1,NIJKBKAL),(V(IJK), IJK=1,NIJKBKAL),
     *        (W(IJK), IJK=1,NIJKBKAL),(P(IJK), IJK=1,NIJKBKAL),
     *        (T(IJK), IJK=1,NIJKBKAL),(TE(IJK),IJK=1,NIJKBKAL),
     *        (ED(IJK),IJK=1,NIJKBKAL),(FMOC(I),I=1,NOCBKAL)
C
          IF(LTIME) READ(3) (UO(IJK),IJK=1,NIJKBKAL),
     *        (VO(IJK),IJK=1,NIJKBKAL),(WO(IJK),IJK=1,NIJKBKAL),
     *        (TO(IJK),IJK=1,NIJKBKAL),(TEO(IJK),IJK=1,NIJKBKAL),
     *        (EDO(IJK),IJK=1,NIJKBKAL)
          REWIND 3
          CLOSE(UNIT=3)
C
        ITIM=ITIM-1
      ENDIF
C
C======================================================
C.....START TIME LOOP
C======================================================
C
      INIBC=.TRUE.
      ICONT=0
      ITIMS=ITIM+1
      ITIME=ITIM+ITSTEP
C
      DO 400 ITIM=ITIMS,ITIME
      TIME=TIME+DT
C
C.....SHIFT SOLUTIONS IN TIME (OOLD = OLD, OLD = CURRENT)
C
      IF(LTIME) THEN
        UOO=UO; VOO=VO; WOO=WO
        UO= U;  VO= V;  WO= W
        TOO=TO;   TO= T
        TEOO=TEO; TEO=TE;
        EDOO=EDO; EDO=ED;
C
        WRITE(2,*) '  '
        WRITE(2,*) '  TIME = ',TIME
        WRITE(2,*) '  *****************************'
      ENDIF
C
C.....SET INLET BOUNDARY CONDITIONS
C
      IF(INIBC) CALL BCIN
C
C.....PRINT INITAL FIELDS
C
      IF(LOUTS.AND.(ITIM.EQ.ITIMS)) CALL OUTRES
C
C.....PRINT INDEX TO MONITORING LOCATION 
C
      WRITE(2,600) MMON,IMON,JMON,KMON
C
C======================================================
C.....START SIMPLE RELAXATIONS (OUTER ITERATIONS)
C======================================================
C
      DO LS=1,LSG
        IF(LCAL(IU))    CALL CALCUVW
        IF(LCAL(IP))    CALL CALCP(1)
        IF(LCAL(IEN))   CALL CALCSC(IEN,T,TO,TOO)
C
C.....Call to LES Smagorinsky routine. G.Usera Oct/2003
C
        IF(LCAL(ISMG))  CALL SMAGOR
C
C.....Call to K-e routines
C
        IF(LCAL(ITE))   CALL CALCSC(ITE,TE,TEO,TEOO)
        IF(LCAL(IED))   CALL CALCSC(IED,ED,EDO,EDOO)
        IF(LCAL(IVIS))  CALL MODVIS
C
C.....NORMALIZE RESIDUALS, PRINT RES. LEVELS AND MONITORING VALUES
C
        RESOR=RESOR*RNOR
C
        WRITE(2,606) LS,(RESOR(I),I=1,5),(RESOR(I),I=7,8),
     *         U(IJKMON),V(IJKMON),W(IJKMON),P(IJKMON),
     *         T(IJKMON),RXVISC
C
        IF (.NOT.LTIME) WRITE(*,606) LS,(RESOR(I),I=1,5),
     *          (RESOR(I),I=7,8),
     *          U(IJKMON),V(IJKMON),W(IJKMON),P(IJKMON),
     *          T(IJKMON),RXVISC
        SOURCE=MAX(RESOR(IU),RESOR(IV),RESOR(IWW),RESOR(IP),
     *             RESOR(IEN),RESOR(ITE),RESOR(IED))
        IF(SOURCE.GT.SLARGE) GO TO 510
        IF(SOURCE.LT.SORMAX) GO TO 250
      END DO
C
  250 CONTINUE
C
C==========================================================
C.....SAVE SOLUTIONS FOR RE-START OR POSTPROCESSING; OUTPUT
C==========================================================
C
C.....UNSTEADY FLOW - INTERMEDIATE SOLUTIONS:
C
      IF(LTIME) THEN
        WRITE(*,606) LS,(RESOR(I),I=1,5),(RESOR(I),I=7,8),
     *          U(IJKMON),V(IJKMON),W(IJKMON),P(IJKMON),
     *          T(IJKMON),RXVISC
C
        IF(MOD(ITIM,NOTT).EQ.0.AND.LWRITE) THEN
          ICONT=ICONT+1
          CALL POST(ICONT)
        ENDIF
      ENDIF
C
  400 CONTINUE
C
C.....STEADY FLOW, OR UNSTEADY FLOW - LAST TIME STEP: PRINT AND
C     SAVE RESULTS 
C
      ICONT=ICONT+1
      IF(LOUTE) CALL OUTRES
      CALL POST(ICONT)
      CALL SRES
      ITIM=0
      TIME=0.
C
C==========================================================
C.....CLOSE FILES, FORMATS
C==========================================================
C
      CLOSE(UNIT=8)
      CLOSE(UNIT=3)
      CLOSE(UNIT=4)
      CLOSE(UNIT=2)
      CLOSE(UNIT=5)
C
      PRINT *,'     *** CALCULATION FINISHED - SEE RESULTS ***'
      STOP
C
C.....MESSAGE FOR DIVERGENCE 
C
  510 PRINT *,'     *** TERMINATED - OUTER ITERATIONS DIVERGING ***'
C
C.....FORMAT SPECIFICATIONS
C
  600 FORMAT('IT',1X,
     * 'I-------------ABSOLUTE RESIDUAL SOURCE SUMS------------I',
     * 2X,
     * 'I--VALUES AT MONITOR POINT(',1X,I2,',',I3,',',I3,',',I3,
     * ')--I',/,
     * 'Nº',1X,2X,'UMOM',4X,'VMOM',4X,'WMOM',4X,'MASS',4X,
     *            'ENER',4X,'TKEN',4X,'TDIS',2X,
     * 2X,3X,'U' ,7X,'V',7X,'W',7X,'P',7X,'T',5X,'RXVIS')
  606 FORMAT(I2,1X,1P,7E8.1,2X,1P,6E8.1)
C
C
      END
C
C
C#########################################################
      SUBROUTINE CALCUVW
C#########################################################
C     This routine discretizes and solves the linearized
C     equations for X and Y momentum componentS (U and V
C     Cartesian velocity components).
C
C     Extended to 3D by G. Usera Oct/2004
C
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'model3d.inc'
C
C.....CALCULATE GRADIENT VECTOR COMPONENTS AT CV-CENTER FOR U, V W, & P
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls FIX modifications routine
C
      CALL INNWALLFIX
C
      CALL GRADFI(U,DUX,DUY,DUZ)
      CALL GRADFI(V,DVX,DVY,DVZ)
      CALL GRADFI(W,DWX,DWY,DWZ)
      CALL GRADFI(P,DPX,DPY,DPZ)
C
C.....INITIALIZE ARRAYS, SET BLENDING FACTOR
C
      SU=0.; SV=0.; SW=0.; AP=0.
      GU=GDS(1)
C
c.....OpenMP : Start parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
c$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT,SB,APT)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
      NJT=NJMT+1
      NIJT=(NIMT+1)*NJT
C
C.....CALCULATE FLUXES THROUGH INNER CV-FACES: EAST
C
      DO K=2,NKMT
      DO I=2,NIMT-1
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXUVW(IJK,IJK+NJT,XEC(IJK),YEC(IJK),ZEC(IJK),
     *                           XER(IJK),YER(IJK),ZER(IJK),
     *               F1(IJK),AW(IJK+NJT),AE(IJK),FX(IJK),GU,M)
      END DO
      END DO
      END DO
C
C.....CALCULATE FLUXES THROUGH INNER CV-FACES: NORTH
C
      DO K=2,NKMT
      DO I=2,NIMT
      DO J=2,NJMT-1
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXUVW(IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK),
     *                         XNR(IJK),YNR(IJK),ZNR(IJK),
     *               F2(IJK),AS(IJK+1),AN(IJK),FY(IJK),GU,M)
      END DO
      END DO
      END DO
C
C.....CALCULATE FLUXES THROUGH INNER CV-FACES: TOP
C
      DO K=2,NKMT-1
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXUVW(IJK,IJK+NIJT,XTC(IJK),YTC(IJK),ZTC(IJK),
     *                            XTR(IJK),YTR(IJK),ZTR(IJK),
     *               F3(IJK),AB(IJK+NIJT),AT(IJK),FZ(IJK),GU,M)
      END DO
      END DO
      END DO
C
C.....BUOYANCY SOURCE CONTRIBUTION
C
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
C
C.....PRESSURE SOURCE CONTRIBUTION
C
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
C
C.....UNSTEADY TERM CONTRIBUTION (GAMT = 0 -> IMPLICIT EULER;
C.....GAMT = 1 -> THREE TIME LEVELS; BLENDING POSSIBLE)
C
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
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....INLET BOUNDARIES (CONSTANT GRADIENT BETWEEN BOUNDARY & CV-CENTER ASSUMED)
C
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
        CALL FLUXUVW(IJP,IJB,XIC(II),YIC(II),ZIC(II),
     *                       XIR(II),YIR(II),ZIR(II),
     *               FMI(II),CP,CB,ONE,ZERO,1)
        AP(IJP)=AP(IJP)-CB
        SU(IJP)=SU(IJP)-CB*U(IJB)
        SV(IJP)=SV(IJP)-CB*V(IJB)
        SW(IJP)=SW(IJP)-CB*W(IJB)
      END DO
C
C.....OUTLET BOUNDARIES (CONSTANT GRADIENT BETWEEN BOUNDARY & CV-CENTER ASSUMED)
C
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
        CALL FLUXUVW(IJP,IJB,XOC(IO),YOC(IO),ZOC(IO),
     *                       XUR(IO),YOR(IO),ZOR(IO),
     *               FMO(IO),CP,CB,ONE,ZERO,1)
        AP(IJP)=AP(IJP)-CB
        SU(IJP)=SU(IJP)-CB*U(IJB)
        SV(IJP)=SV(IJP)-CB*V(IJB)
        SW(IJP)=SW(IJP)-CB*W(IJB)
      END DO
C
C.....WALL BOUNDARIES
C
      DO IW=1,NWALBKAL
        IJP=IJPW(IW)
        IJB=IJW(IW)
        VISS=MAX(VISC,VISW(IW))
        COEF=VISS*SRDW(IW)
C
        ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
        UPB=U(IJP)-U(IJB)
        VPB=V(IJP)-V(IJB)
        WPB=W(IJP)-W(IJB)
        VNP=UPB*XNW(IW)+VPB*YNW(IW)+WPB*ZNW(IW)
        XTP=UPB-VNP*XNW(IW)/(ARE**2+SMALL)
        YTP=VPB-VNP*YNW(IW)/(ARE**2+SMALL)
        ZTP=WPB-VNP*ZNW(IW)/(ARE**2+SMALL)
C
        DPB=SQRT((XC(IJP)-XC(IJB))**2+(YC(IJP)-YC(IJB))**2
     *          +(ZC(IJP)-ZC(IJB))**2)
        VISOL=VISS*ARE/DPB
C
        AP(IJP)=AP(IJP)+VISOL
        SU(IJP)=SU(IJP)+VISOL*U(IJP)-COEF*XTP
        SV(IJP)=SV(IJP)+VISOL*V(IJP)-COEF*YTP
        SW(IJP)=SW(IJP)+VISOL*W(IJP)-COEF*ZTP
      END DO
C
C.....SYMMETRY BOUNDARIES
C
      DO IS=1,NSYMBKAL
        IJP=IJPS(IS)
        IJB=IJS(IS)
        COEF=VIS(IJB)*SRDS(IS)
C
        ARE=SQRT(XNS(IS)**2+YNS(IS)**2+ZNS(IS)**2)
        XNP=XNS(IS)/(ARE+SMALL)
        YNP=YNS(IS)/(ARE+SMALL)
        ZNP=ZNS(IS)/(ARE+SMALL)
        FDE=2.*COEF*((U(IJP)-U(IJB))*XNP
     *             +(V(IJP)-V(IJB))*YNP
     *             +(W(IJP)-W(IJB))*ZNP)
C
        DPB=SQRT((XC(IJP)-XC(IJB))**2+(YC(IJP)-YC(IJB))**2
     *          +(ZC(IJP)-ZC(IJB))**2)
        VISOL=VIS(IJB)*ARE/DPB
C
        AP(IJP)=AP(IJP)+VISOL
        SU(IJP)=SU(IJP)+VISOL*U(IJP)-FDE*XNP
        SV(IJP)=SV(IJP)+VISOL*V(IJP)-FDE*YNP
        SW(IJP)=SW(IJP)+VISOL*W(IJP)-FDE*ZNP
      END DO
C
C.....O- AND C-GRID CUTS (THESE ARE NOT BOUNDARIES!)
C
      DO I=1,NOCBKAL
        IJP=IJLPBK(I)
        IJN=IJRPBK(I)
        MIJ=IBLKOCBK(I)
        CALL FLUXUVW(IJP,IJN,XOCC(I),YOCC(I),ZOCC(I),
     *                       XOCR(I),YOCR(I),ZOCR(I),
     *              FMOC(I),AL(I),AR(I),FOCBK(I),GU,MIJ)
        AP(IJP) =AP(IJP) -AR(I)
        AP(IJN) =AP(IJN) -AL(I)
      END DO
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls UVW modifications routine
C
      CALL INNWALLUVW
      CALL SOURCEUVW
C
C.....FINAL COEFFICIENT AND SOURCES MATRIX FOR U-EQUATION
C
c.....OpenMP : Here starts parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
c$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
C
      DO K=2,NKMT 
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        APR(IJK)=AP(IJK)
        AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK)
     *                   -AT(IJK)-AB(IJK))*URFU
        SU(IJK)=SU(IJK)+(1.-URF(IU))*AP(IJK)*U(IJK)
      END DO
      END DO
      END DO
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....SOLVING EQUATION SYSTEM FOR U-VELOCITY USING SIP/CGSTAB SOLVER
C
      CALL SOLVER(U,IU)
C
C.....FINAL COEFFICIENT AND SOURCES MATRIX FOR V-EQUATION
C
c.....OpenMP : Here starts parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
c$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
C
      DO K=2,NKMT 
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK)
     *                   -AT(IJK)-AB(IJK))*URFV
        SU(IJK)=SV(IJK)+(1.-URF(IV))*AP(IJK)*V(IJK)
      END DO
      END DO
      END DO
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....SOLVING EQUATION SYSTEM FOR V-VELOCITY USING SIP/CGSTAB SOLVER
C
      CALL SOLVER(V,IV)
C
C.....FINAL COEFFICIENT AND SOURCES MATRIX FOR W-EQUATION
C
c.....OpenMP : Here starts parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,
c$OMP*  K,I,J,IJK,NKMT,NIMT,NJMT)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
C
      DO K=2,NKMT 
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        AP(IJK)=(APR(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK)
     *                   -AT(IJK)-AB(IJK))*URFW
        SU(IJK)=SW(IJK)+(1.-URF(IWW))*AP(IJK)*W(IJK)
        APR(IJK)=1./(AP(IJK)+SMALL)
      END DO
      END DO
      END DO
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....SOLVING EQUATION SYSTEM FOR W-VELOCITY USING SIP/CGSTAB SOLVER
C
      CALL SOLVER(W,IWW)
C
      RETURN
      END 
C
C
C################################################################
      SUBROUTINE FLUXUVW(IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR,
     *                   FM,CAP,CAN,FAC,G,MB)
C################################################################
C     This routine calculates momentum fluxes (convective and
C     diffusive) through the cell face between nodes IJP and IJN. 
C     IJ1 and IJ2 are the indices of CV corners defining the cell 
C     face. FM is the mass flux through the face, and FAC is the 
C     interpolation factor (distance from node IJP to cell face 
C     center over the sum of this distance and the distance from 
C     cell face center to node IJN). CAP and CAN are the 
C     contributions to matrix coefficients in the momentum
C     equations at nodes IJP and IJN. Diffusive fluxes are
C     discretized using central differences; for convective
C     fluxes, linear interpolation can be blended with upwind
C     approximation; see Sect. 8.6 for details. Note: cell
C     face surface vector is directed from P to N.
C
C     Modified by G.Usera for 3D treatment. Oct/2004
C     XXC, YYC, ZZC are the coordinates of the face center
C     while XCR, YCR, ZCR are the surface normal vector
C     components (aligned with the direction P->N so that
C     the normal vector is pointing outwards from the P cell)
C
C==============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'propcell3d.inc'
      REAL(KIND=IRLKIND) FM
C
C.....INTERPOLATE ALONG LINE P-N
C
      FACP=1.-FAC
      VISI=VIS(IJN)*FAC+VIS(IJP)*FACP
      DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
C
C.....COMPUTE FM CORRECTED FOR RELATIVE MOVEMENT
C
      FM=FM-DENI*((WROTY(MB)*ZZC-WROTZ(MB)*YYC)*XCR+
     *            (WROTZ(MB)*XXC-WROTX(MB)*ZZC)*YCR+
     *            (WROTX(MB)*YYC-WROTY(MB)*XXC)*ZCR)
      FMI=MIN(FM,ZERO)
      FMX=MAX(FM,ZERO)
C
C.....INTERPOLATE ALONG LINE P-N
C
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
C
C.....CALCULATE CELL-FACE VELOCITIES AND VISCOSITY
C
      UI=U(IJN)*FAC+U(IJP)*FACP+DUXI*(XXC-XI)+DUYI*(YYC-YI)+
     *                          DUZI*(ZZC-ZI)
      VI=V(IJN)*FAC+V(IJP)*FACP+DVXI*(XXC-XI)+DVYI*(YYC-YI)+
     *                          DVZI*(ZZC-ZI)
      WI=W(IJN)*FAC+W(IJP)*FACP+DWXI*(XXC-XI)+DWYI*(YYC-YI)+
     *                          DWZI*(ZZC-ZI)
C
C.....DISTANCE VECTOR COMPONENTS, DIFFUSION COEFFICIENT
C
      XPN=XC(IJN)-XC(IJP)
      YPN=YC(IJN)-YC(IJP)
      ZPN=ZC(IJN)-ZC(IJP)
      VSOL=VISI*SQRT((XCR**2+YCR**2+ZCR**2)/
     *               (XPN**2+YPN**2+ZPN**2))
C
C.....EXPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
C
      FCUE=FM*UI
      FCVE=FM*VI
      FCWE=FM*WI
      FDUE=VISI*((DUXI+DUXI)*XCR+(DUYI+DVXI)*YCR+(DUZI+DWXI)*ZCR)
      FDVE=VISI*((DVXI+DUYI)*XCR+(DVYI+DVYI)*YCR+(DVZI+DWYI)*ZCR)
      FDWE=VISI*((DWXI+DUZI)*XCR+(DWYI+DVZI)*YCR+(DWZI+DWZI)*ZCR)
C
C.....IMPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
C
      FCUI=FMI*U(IJN)+FMX*U(IJP)
      FCVI=FMI*V(IJN)+FMX*V(IJP)
      FCWI=FMI*W(IJN)+FMX*W(IJP)
      FDUI=VSOL*(DUXI*XPN+DUYI*YPN+DUZI*ZPN)
      FDVI=VSOL*(DVXI*XPN+DVYI*YPN+DVZI*ZPN)
      FDWI=VSOL*(DWXI*XPN+DWYI*YPN+DWZI*ZPN)
C
C.....COEFFICIENTS, DEFERRED CORRECTION, SOURCE TERMS
C
      CAN=-VSOL+FMI
      CAP=-VSOL-FMX
      FUC=G*(FCUE-FCUI)
      FVC=G*(FCVE-FCVI)
      FWC=G*(FCWE-FCWI)
C
      SU(IJP)=SU(IJP)-FUC+FDUE-FDUI
      SV(IJP)=SV(IJP)-FVC+FDVE-FDVI
      SW(IJP)=SW(IJP)-FWC+FDWE-FDWI
      SU(IJN)=SU(IJN)+FUC-FDUE+FDUI
      SV(IJN)=SV(IJN)+FVC-FDVE+FDVI
      SW(IJN)=SW(IJN)+FWC-FDWE+FDWI
C
      RETURN
      END
C
C
C############################################################## 
      SUBROUTINE CALCP(INTMF) 
C############################################################## 
C     This routine assembles and solves the pressure-correction
C     equation using colocated grid. SIMPLE algorithm with one
C     corrector step (non-orthogonality effects neglected) is
C     applied.
C
C     Extended to 3D by G.Usera Oct/2004
C==============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'varold3d.inc'
C
C.....INITIALIZE SUM AND COEFs
C
      SUM=0.
      SU=0.; AP=0.
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls FIX modifications routine
C
      CALL INNWALLFIX
C
c.....OpenMP : Start parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
c$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
      NJT=NJMT+1
      NIJT=(NIMT+1)*NJT
C
C.....CALCULATE FLUXES THROUGH INNER CV-FACES (EAST, NORTH & TOP)
C
      DO K=2,NKMT 
      DO I=2,NIMT-1
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXM(IJK,IJK+NJT,XEC(IJK),YEC(IJK),ZEC(IJK),
     *                         XER(IJK),YER(IJK),ZER(IJK),
     *             F1(IJK),AW(IJK+NJT),AE(IJK),FX(IJK))
      END DO
      END DO
      END DO
C
      DO K=2,NKMT
      DO I=2,NIMT
      DO J=2,NJMT-1
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXM(IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK),
     *                       XNR(IJK),YNR(IJK),ZNR(IJK),
     *             F2(IJK),AS(IJK+1),AN(IJK),FY(IJK))
      END DO
      END DO
      END DO
C
      DO K=2,NKMT-1
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        CALL FLUXM(IJK,IJK+NIJT,XTC(IJK),YTC(IJK),ZTC(IJK),
     *                          XTR(IJK),YTR(IJK),ZTR(IJK),
     *             F3(IJK),AB(IJK+NIJT),AT(IJK),FZ(IJK))
      END DO
      END DO
      END DO
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....O- AND C-GRID CUTS
C
      DO I=1,NOCBKAL
        IJP=IJLPBK(I)
        IJN=IJRPBK(I)
        CALL FLUXM(IJP,IJN,XOCC(I),YOCC(I),ZOCC(I),
     *                     XOCR(I),YOCR(I),ZOCR(I),
     *             FMOC(I),AL(I),AR(I),FOCBK(I))
        AP(IJP)=AP(IJP)-AR(I)
        AP(IJN)=AP(IJN)-AL(I)
        SU(IJP)=SU(IJP)-FMOC(I)
        SU(IJN)=SU(IJN)+FMOC(I)
      END DO
C
C.....RETURN IF ONLY MASS FLUXES UPDATED !!!
C
      IF(INTMF.EQ.0) RETURN
C
C.....INLET BOUNDARIES (MASS FLUXES PRESCRIBED IN ROUTINE 'BCIN')
C
      FLOMAS=0.
      DO II=1,NINLBKAL
        FLOMAS=FLOMAS-FMI(II)
        SU(IJPI(II))=SU(IJPI(II))-FMI(II)
      END DO
C
C.....This loop added by G.Usera 04/Feb/2003
C.....Prescribed Outlet Velocity Profile
C
      FLOWO=0.
      DO IO=1,NOUTBKAL
        FLOWO=FLOWO+FMO(IO)
        SU(IJPO(IO))=SU(IJPO(IO))-FMO(IO)
      END DO
C
C.....These Calls added by G.Usera Oct/2004
C.....Call to Inner Walls modification routines
C
      CALL INNWALLFIX
      CALL INNWALLPP
      CALL SOURCEM
C
c.....OpenMP : Start parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
c$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT),
C$OMP*  REDUCTION(+:SUM)
C
      DO M=1,NBLKS
C
      NKMT=NKBK(M)-1
      NIMT=NIBK(M)-1
      NJMT=NJBK(M)-1
      KSTT=KBK(M)
      ISTT=IBK(M)
      NJT=NJMT+1
      NIJT=(NIMT+1)*NJT
C
C.....SOURCE TERM AND CENTRAL COEFFICIENT (F1 and F2 are ZERO at boundaries!)
C
      DO K=2,NKMT
      DO I=2,NIMT
      DO J=2,NJMT
        IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
        PP(IJK)=0.
        SU(IJK)=SU(IJK)+F1(IJK-NJT)-F1(IJK)+F2(IJK-1)-F2(IJK)
     *                 +F3(IJK-NIJT)-F3(IJK)
        AP(IJK)=AP(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK)
     *                 -AT(IJK)-AB(IJK)
        SUM=SUM+SU(IJK)
      END DO
      END DO
      END DO
C
      END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....TEST GLOBAL MASS CONSERVATION & SOLVE EQUATIONS SYSTEM FOR P'
C
      DO LC=1,NPCOR
C
        IF(LTEST) WRITE(2,*) '         SUM = ',SUM
        CALL SOLVER(PP,IP)
C
C.....UPDATE PRESSURE CORECTION AT BOUNDARIES
C
        CALL PRESB(PP)
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls FIX modifications routine
C
        CALL INNWALLFIX
C
C.....CALCULATE PRESSURE-CORRECTION GRADIENTS, REFERENCE P'
C
        CALL GRADFI(PP,DPX,DPY,DPZ)
        PPO=PP(IJKPR)
C
C.....CORRECT MASS FLUXES AT INNER CV-FACES (O-C CUTS)
C
        DO I=1,NOCBKAL
          FMOC(I)=FMOC(I)+AR(I)*(PP(IJRPBK(I))-PP(IJLPBK(I)))
        END DO
C
c.....OpenMP : Start parallel loop section
c$OMP PARALLEL DO DEFAULT(SHARED), PRIVATE(M,K,I,J,
c$OMP*  IJK,NKMT,NIMT,NJMT,NJT,NIJT,KSTT,ISTT)
C
        DO M=1,NBLKS
C
        NKMT=NKBK(M)-1
        NIMT=NIBK(M)-1
        NJMT=NJBK(M)-1
        KSTT=KBK(M)
        ISTT=IBK(M)
        NJT=NJMT+1
        NIJT=(NIMT+1)*NJT
C
C.....CORRECT MASS FLUXES AT INNER CV-FACES (COMMON INNER FACES)
C
        DO K=2,NKMT
        DO I=2,NIMT-1
        DO J=2,NJMT
          IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
          F1(IJK)=F1(IJK)+AE(IJK)*(PP(IJK+NJT)-PP(IJK))
        END DO
        END DO
        END DO
C
        DO K=2,NKMT
        DO I=2,NIMT
        DO J=2,NJMT-1
          IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
          F2(IJK)=F2(IJK)+AN(IJK)*(PP(IJK+1)-PP(IJK))
        END DO
        END DO
        END DO
C
        DO K=2,NKMT-1
        DO I=2,NIMT
        DO J=2,NJMT
          IJK=LKBK(K+KSTT)+LIBK(I+ISTT)+J
          F3(IJK)=F3(IJK)+AT(IJK)*(PP(IJK+NIJT)-PP(IJK))
        END DO
        END DO
        END DO
C
C.....CORRECT PRESSURE AND VELOCITIES
C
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
C
        END DO
c.....OpenMP : Here ends this parallel loop section
C
C.....SOURCE TERM MODIFICATION FOR THE SECOND CORRECTOR
C
      END DO
C
C.....UPDATE PRESSURE AT BOUNDARIES
C
      CALL PRESB(P)
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls FIX modifications routine
C
      CALL INNWALLFIX
C
C.....UPDATE VELOCITY COMPONENTS ALONG SYMMETRY BOUNDARIES
C
      DO IS=1,NSYMBKAL
        IJP=IJPS(IS)
        IJB=IJS(IS)
        UN=(U(IJP)*XNS(IS)+V(IJP)*YNS(IS)+W(IJP)*ZNS(IS))
     *    /(XNS(IS)**2+YNS(IS)**2+ZNS(IS)**2)
        U(IJB)=U(IJP)-UN*XNS(IS)
        V(IJB)=V(IJP)-UN*YNS(IS)
        W(IJB)=W(IJP)-UN*ZNS(IS)
      END DO
C
C
      RETURN
      END
C
C
C##############################################################
      SUBROUTINE FLUXM(IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR,
     *                 FM,CAP,CAN,FAC)
C##############################################################
C     This routine calculates mass flux through the cell face 
C     between nodes IJP and IJN. IJ1 and IJ2 are the indices of 
C     CV corners defining the cell face. FM is the mass flux 
C     through the face, and FAC is the interpolation
C     factor (distance from node IJP to cell face center over
C     the sum of this distance and the distance from cell face 
C     center to node IJN). CAP and CAN are the contributions to
C     matrix coefficients in the pressure-correction equation
C     at nodes IJP and IJN. Surface vector directed from P to N.
C
C     Modified by G.Usera for 3D treatment. Oct/2004
C     XXC, YYC, ZZC are the coordinates of the face center
C     while XCR, YCR, ZCR are the surface normal vector
C     components (aligned with the direction P->N so that
C     the normal vector is pointing outwards from the P cell)
C
C==============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'propcell3d.inc'
C
C.....INTERPOLATE ALONG LINE P-N (COORDINATES, VELOCITY GRADIENTS)
C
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
C
C.....CALCULATE CELL-FACE VALUES (VELOCITIES AND DENSITY)
C
      UI=U(IJN)*FAC+U(IJP)*FACP+DUXI*(XXC-XI)+DUYI*(YYC-YI)+
     *                          DUZI*(ZZC-ZI)
      VI=V(IJN)*FAC+V(IJP)*FACP+DVXI*(XXC-XI)+DVYI*(YYC-YI)+
     *                          DVZI*(ZZC-ZI)
      WI=W(IJN)*FAC+W(IJP)*FACP+DWXI*(XXC-XI)+DWYI*(YYC-YI)+
     *                          DWZI*(ZZC-ZI)
      DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
C
C.....SURFACE AND DISTANCE VECTOR COMPONENTS
C
      XPN=XC(IJN)-XC(IJP)
      YPN=YC(IJN)-YC(IJP)
      ZPN=ZC(IJN)-ZC(IJP)
      SMDPN=(XCR**2+YCR**2+ZCR**2)/
     *      (XCR*XPN+YCR*YPN+ZCR*ZPN+SMALL)
C
C.....MASS FLUX, COEFFICIENTS FOR THE P'-EQUATION
C
      CAP=-0.5*(VOL(IJP)*APR(IJP)+VOL(IJN)*APR(IJN))*DENI*SMDPN
      CAN=CAP
      DPXI=0.5*(DPX(IJN)+DPX(IJP))*XPN
      DPYI=0.5*(DPY(IJN)+DPY(IJP))*YPN
      DPZI=0.5*(DPZ(IJN)+DPZ(IJP))*ZPN
      FM=DENI*(UI*XCR+VI*YCR+WI*ZCR)
     *   +CAP*(P(IJN)-P(IJP)-DPXI-DPYI-DPZI)
C
      RETURN
      END
C
C
C###############################################################
      SUBROUTINE PRESB(FI)
C###############################################################
C     This routine extrapolates the pressure or pressure
C     correction from interior to the boundary. Linear 
C     extrapolation is used, but one can also linearly
C     extrapolate the gradient...
C
C     Extended to 3D by G.Usera Oct/2004
C
C==============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'model3d.inc'
      DIMENSION FI(NXYZA)
C
C.....SET INDICES
C
      DO M=1,NBLKS 
      CALL SETIND(M)
C
C.....EXTRAPOLATE TO SOUTH AN NORTH BOUNDARIES
C
      DO K=2,NKM
      DO I=2,NIM
        IJK=LKBK(K+KST)+LIBK(I+IST)+1
        FI(IJK)=FI(IJK+1)+(FI(IJK+1)-FI(IJK+2))*FY(IJK+1)
        IJK=LKBK(K+KST)+LIBK(I+IST)+NJ
        FI(IJK)=FI(IJK-1)+(FI(IJK-1)-FI(IJK-2))*(1.-FY(IJK-2))
      END DO
      END DO
C
C.....EXTRAPOLATE TO WEST AND EAST BOUNDARIES
C
      DO K=2,NKM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(1+IST)+J
        FI(IJK)=FI(IJK+NJ)+(FI(IJK+NJ)-FI(IJK+NJ+NJ))*FX(IJK+NJ)
        IJK=LKBK(K+KST)+LIBK(NI+IST)+J
        FI(IJK)=FI(IJK-NJ)+(FI(IJK-NJ)-FI(IJK-NJ-NJ))*
     *          (1.-FX(IJK-NJ-NJ))
      END DO
      END DO
C
C.....EXTRAPOLATE TO BOTTOM AND TOP BOUNDARIES
C
      DO I=2,NIM
      DO J=2,NJM
        IJK=LKBK(1+KST)+LIBK(I+IST)+J
        FI(IJK)=FI(IJK+NIJ)+(FI(IJK+NIJ)-FI(IJK+NIJ+NIJ))*FZ(IJK+NIJ)
        IJK=LKBK(NK+KST)+LIBK(I+IST)+J
        FI(IJK)=FI(IJK-NIJ)+(FI(IJK-NIJ)-FI(IJK-NIJ-NIJ))*
     *         (1.-FZ(IJK-NIJ-NIJ))
      END DO
      END DO
C
      END DO
C
      RETURN
      END
C
C
C###############################################################
      SUBROUTINE GRADFI(FI,DFX,DFY,DFZ)
C###############################################################
C     This routine calculates the components of the gradient
C     vector of a scalar FI at the CV center, using conservative
C     scheme based on the Gauss theorem; see Sect. 8.6 for 
C     details. FIE are values at east side, FIN at north side.
C     Contributions from boundary faces are calculated in a
C     separate loops...
C
C     Extended to 3D by G.Usera Oct/2004
C
C===============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'gradold3d.inc'
      DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
C
C
C.....INITIALIZE OLD GRADIENT
C
      DFXO=0.; DFYO=0.; DFZO=0.
C
C.....START ITERATIVE CALCULATION OF GRADIENTS
C
      DO LC=1,NIGRAD
C
C.......INITIALIZE NEW GRADIENT
C
        DFX=0.; DFY=0.; DFZ=0.
C
c.....OpenMP : Start parallel section
c$OMP   PARALLEL DEFAULT(SHARED)
c
c.....OpenMP : Start parallel loop
c$OMP   DO PRIVATE(M,NKMT,NIMT,NJMT,NJT,
c$OMP*       NIJT,KSTT,ISTT)
C
        DO M=1,NBLKS
C
        NKMT=NKBK(M)-1
        NIMT=NIBK(M)-1
        NJMT=NJBK(M)-1
        KSTT=KBK(M)
        ISTT=IBK(M)
        NJT=NJMT+1
        NIJT=(NIMT+1)*NJT
C        
C.......CONTRIBUTION FROM INNER EAST SIDES
C
        CALL GRADCOLOOP(KSTT,ISTT,NKMT,NIMT-1,NJMT,NJT,
     *       FI,DFX,DFY,DFZ,FX,XEC,YEC,ZEC,XER,YER,ZER)
C
C.......CONTRIBUTION FROM INNER NORTH SIDES
C
        CALL GRADCOLOOP(KSTT,ISTT,NKMT,NIMT,NJMT-1,1,
     *       FI,DFX,DFY,DFZ,FY,XNC,YNC,ZNC,XNR,YNR,ZNR)
C
C.......CONTRIBUTION FROM INNER TOP SIDES
C
        CALL GRADCOLOOP(KSTT,ISTT,NKMT-1,NIMT,NJMT,NIJT,
     *       FI,DFX,DFY,DFZ,FZ,XTC,YTC,ZTC,XTR,YTR,ZTR)
C
        END DO
c.....OpenMP : Here ends this parrallel do
c
c.....OpenMP : Here starts a single section
c$OMP   SINGLE
C
C.......CONTRIBUTION FROM O- AND C-GRID CUTS
C
        DO I=1,NOCBKAL
          CALL GRADCO(FI,DFX,DFY,DFZ,FOCBK(I),IJLPBK(I),IJRPBK(I),
     *                XOCC(I),YOCC(I),ZOCC(I),
     *                XOCR(I),YOCR(I),ZOCR(I))
        END DO
C
C.......CONTRIBUTION FROM INLET BOUNDARIES
C
        DO II=1,NINLBKAL
          CALL GRADBC(IJPI(II),IJI(II),XIR(II),YIR(II),ZIR(II),
     *                DFX,DFY,DFZ,FI)
        END DO
C
C.......CONTRIBUTION FROM OUTLET BOUNDARIES
C
        DO IO=1,NOUTBKAL
          CALL GRADBC(IJPO(IO),IJO(IO),XUR(IO),YOR(IO),ZOR(IO),
     *                DFX,DFY,DFZ,FI)
        END DO
C
C.......CONTRIBUTION FROM SYMMETRY BOUNDARIES
C
        DO IS=1,NSYMBKAL
          CALL GRADBC(IJPS(IS),IJS(IS),XNS(IS),YNS(IS),ZNS(IS),
     *                DFX,DFY,DFZ,FI)
        END DO
C
C.......CONTRIBUTION FROM WALL BOUNDARIES
C
        DO IW=1,NWALBKAL
          CALL GRADBC(IJPW(IW),IJW(IW),XNW(IW),YNW(IW),ZNW(IW),
     *                DFX,DFY,DFZ,FI)
        END DO
C
c.....OpenMP : Here ends this single section
c$OMP   END SINGLE
C
C.......CALCULATE GRADIENT COMPONENTS AT CV-CENTERS
C
c.....OpenMP : Here starts a parallel do
c$OMP   DO PRIVATE(M,NKMT,NIMT,NJMT,NJT,
c$OMP*       NIJT,KSTT,ISTT)
C
        DO M=1,NBLKS
C
        NKMT=NKBK(M)-1
        NIMT=NIBK(M)-1
        NJMT=NJBK(M)-1
        KSTT=KBK(M)
        ISTT=IBK(M)
C        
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
C
        END DO
c.....OpenMP : Here ends this parallel loop
c
c.....OpenMP : Here ends this parallel section
c$OMP   END PARALLEL
C
C.......SET OLD GRADIENT = NEW GRADIENT FOR THE NEXT ITERATION
C
        IF(LC.NE.NIGRAD) THEN
          DFXO=DFX
          DFYO=DFY
          DFZO=DFZ
        ENDIF
C
      END DO
C
      RETURN
      END
C
C
C###############################################################
      SUBROUTINE GRADCO(FI,DFX,DFY,DFZ,FAC,IJP,IJN,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
C###############################################################
C     This routine calculates contribution to the gradient
C     vector of a scalar FI at the CV center, arising from
C     an inner cell face (cell-face value of FI times the 
C     corresponding component of the surface vector).
C
C     Modified by G.Usera for 3D treatment. Oct/2004
C     XXC, YYC, ZZC are the coordinates of the face center
C     while XCR, YCR, ZCR are the surface normal vector
C     components (aligned with the direction P->N so that
C     the normal vector is pointing outwards from the P cell)
C
C     For inner cells we use now gradcoloop. Gradco is used
C     only for interfaces now. G. Usera 29/Oct/2004.
C
C===============================================================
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
      DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
C
C.....COORDINATES OF POINT ON THE LINE CONNECTING CENTER AND NEIGHBOR,
C     OLD GRADIENT VECTOR COMPONENTS INTERPOLATED FOR THIS LOCATION
C
      FACP=1.-FAC
      XI=XC(IJN)*FAC+XC(IJP)*FACP
      YI=YC(IJN)*FAC+YC(IJP)*FACP
      ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
      DFXI=DFXO(IJN)*FAC+DFXO(IJP)*FACP
      DFYI=DFYO(IJN)*FAC+DFYO(IJP)*FACP
      DFZI=DFZO(IJN)*FAC+DFZO(IJP)*FACP
C
C.....VARIABLE VALUE AT THE CELL-FACE CENTER
C
      FIE=FI(IJN)*FAC+FI(IJP)*FACP+DFXI*(XXC-XI)+DFYI*(YYC-YI)+
     *                             DFZI*(ZZC-ZI)
C
C.....GRADIENT CONTRIBUTION FROM CELL FACE
C
      DFXE=FIE*XCR
      DFYE=FIE*YCR
      DFZE=FIE*ZCR
C
C.....ACCUMULATE CONTRIBUTION AT CELL CENTER AND NEIGHBOR
C
      DFX(IJP)=DFX(IJP)+DFXE
      DFY(IJP)=DFY(IJP)+DFYE
      DFZ(IJP)=DFZ(IJP)+DFZE
      DFX(IJN)=DFX(IJN)-DFXE
      DFY(IJN)=DFY(IJN)-DFYE
      DFZ(IJN)=DFZ(IJN)-DFZE
C
      RETURN
      END
C
C
C###############################################################
      SUBROUTINE GRADCOLOOP(KSTTT,ISTTT,MKM,MIM,MJM,NPN,
     *           FI,DFX,DFY,DFZ,FACV,XXC,YYC,ZZC,XCR,YCR,ZCR)
C###############################################################
C     This routine calculates contribution to the gradient
C     vector of a scalar FI at the CV center, arising from
C     inner cell faces (cell-face value of FI times the 
C     corresponding component of the surface vector).
C
C     Modified by G.Usera for 3D treatment. Oct/2004
C     XXC, YYC, ZZC are the coordinates of the face center
C     while XCR, YCR, ZCR are the surface normal vector
C     components (aligned with the direction P->N so that
C     the normal vector is pointing outwards from the P cell)
C
C     This 'gradcoloop' routine substitutes gradco for the inner
C     cells. It incorporates de I,J,K loops, rather than being
C     called once for each node, so that it reduces the overhead
C     with significant savings ( gradient computations are 40%
C     faster this way ). G. Usera 29/Oct/2004      
C
C===============================================================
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
C
C.....LOOP THROUGH NODES
C
      DO K=2,MKM
      DO I=2,MIM
      DO J=2,MJM
        IJP=LKBK(K+KSTTT)+LIBK(I+ISTTT)+J
        IJN=IJP+NPN
C
C.....COORDINATES OF POINT ON THE LINE CONNECTING CENTER AND NEIGHBOR,
C     OLD GRADIENT VECTOR COMPONENTS INTERPOLATED FOR THIS LOCATION
C
        FAC=FACV(IJP)
        FACP=1.-FAC
        XI=XC(IJN)*FAC+XC(IJP)*FACP
        YI=YC(IJN)*FAC+YC(IJP)*FACP
        ZI=ZC(IJN)*FAC+ZC(IJP)*FACP
        DFXI=DFXO(IJN)*FAC+DFXO(IJP)*FACP
        DFYI=DFYO(IJN)*FAC+DFYO(IJP)*FACP
        DFZI=DFZO(IJN)*FAC+DFZO(IJP)*FACP
C
C.....VARIABLE VALUE AT THE CELL-FACE CENTER
C
        FIE=FI(IJN)*FAC+FI(IJP)*FACP
     *     +DFXI*(XXC(IJP)-XI)+DFYI*(YYC(IJP)-YI)
     *     +DFZI*(ZZC(IJP)-ZI)
C
C.....GRADIENT CONTRIBUTION FROM CELL FACE
C
        DFXE=FIE*XCR(IJP)
        DFYE=FIE*YCR(IJP)
        DFZE=FIE*ZCR(IJP)
C
C.....ACCUMULATE CONTRIBUTION AT CELL CENTER AND NEIGHBOR
C
        DFX(IJP)=DFX(IJP)+DFXE
        DFY(IJP)=DFY(IJP)+DFYE
        DFZ(IJP)=DFZ(IJP)+DFZE
        DFX(IJN)=DFX(IJN)-DFXE
        DFY(IJN)=DFY(IJN)-DFYE
        DFZ(IJN)=DFZ(IJN)-DFZE
C
      END DO
      END DO
      END DO
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE GRADBC(IJP,IJB,XCR,YCR,ZCR,
     *                  DFX,DFY,DFZ,FI)
C########################################################
C     This routine calculates the contribution of a 
C     boundary cell face to the gradient at CV-center.
C
C     Extended to 3D by G.Usera Oct/2004
C
C########################################################
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      DIMENSION FI(NXYZA),DFX(NXYZA),DFY(NXYZA),DFZ(NXYZA)
C
      DFX(IJP)=DFX(IJP)+FI(IJB)*XCR
      DFY(IJP)=DFY(IJP)+FI(IJB)*YCR
      DFZ(IJP)=DFZ(IJP)+FI(IJB)*ZCR
C
      RETURN
      END
C
C
C#############################################################
      SUBROUTINE CALCSC(IFI,FI,FIO,FIOO)
C#############################################################
C     This routine discretizes and solves the scalar transport
C     equations (temperature, turbulent kinetic energy, diss.).
C
C     Extended to 3D by G.Usera Oct/2004
C
C=============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'model3d.inc'
      DIMENSION FI(NXYZA),FIO(NXYZA),FIOO(NXYZA)
C
C.....CALCULATE GRADIENTS OF FI
C
      CALL GRADFI(FI,DPX,DPY,DPZ)
C
C.....INITIALIZE ARRAYS, SET BLENDING AND UNDER_RELAXATION COEFF.
C
      SU=0.; AP=0.
C
      GFI=GDS(IFI)
      URFFI=1./URF(IFI)
C
C.....CALCULATE FLUXES THROUGH INNER CV-FACES (EAST, NORTH & TOP)
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=2,NIM-1
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL FLUXSC(IFI,IJK,IJK+NJ,XEC(IJK),YEC(IJK),ZEC(IJK),
     *                             XER(IJK),YER(IJK),ZER(IJK),
     *               F1(IJK),AW(IJK+NJ),AE(IJK),FX(IJK),GFI,M,FI)
      END DO
      END DO
      END DO
      END DO
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=2,NIM
      DO J=2,NJM-1
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL FLUXSC(IFI,IJK,IJK+1,XNC(IJK),YNC(IJK),ZNC(IJK),
     *                            XNR(IJK),YNR(IJK),ZNR(IJK),
     *               F2(IJK),AS(IJK+1),AN(IJK),FY(IJK),GFI,M,FI)
      END DO
      END DO
      END DO
      END DO
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM-1
      DO I=2,NIM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL FLUXSC(IFI,IJK,IJK+NIJ,XTC(IJK),YTC(IJK),ZTC(IJK),
     *                              XTR(IJK),YTR(IJK),ZTR(IJK),
     *               F3(IJK),AB(IJK+NIJ),AT(IJK),FZ(IJK),GFI,M,FI)
      END DO
      END DO
      END DO
      END DO
C
C.....CONTRIBUTION FROM O- AND C-GRID CUTS
C
      DO I=1,NOCBKAL
        IJP=IJLPBK(I)
        IJN=IJRPBK(I)
        MIJ=IBLKOCBK(I)
        CALL FLUXSC(IFI,IJP,IJN,XOCC(I),YOCC(I),ZOCC(I),
     *                          XOCR(I),YOCR(I),ZOCR(I),
     *              FMOC(I),AL(I),AR(I),FOCBK(I),GFI,MIJ,FI)
        AP(IJP)=AP(IJP)-AR(I)
        AP(IJN)=AP(IJN)-AL(I)
      END DO
C
C.....UNSTEADY TERM CONTRIBUTION
C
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
C
C.....INLET BOUNDARIES
C
      DO II=1,NINLBKAL
        IJP=IJPI(II)
        IJB=IJI(II)
        DPX(IJB)=DPX(IJP)
        DPY(IJB)=DPY(IJP)
        DPZ(IJB)=DPZ(IJP)
        CALL FLUXSC(IFI,IJP,IJB,XIC(II),YIC(II),ZIC(II),
     *                          XIR(II),YIR(II),ZIR(II),
     *               FMI(II),CP,CB,ONE,ZERO,1,FI)
        AP(IJP)=AP(IJP)-CB
        SU(IJP)=SU(IJP)-CB*FI(IJB)
      END DO
C
C.....OUTLET BOUNDARIES
C
      DO IO=1,NOUTBKAL
        IJP=IJPO(IO)
        IJB=IJO(IO)
        DPX(IJB)=DPX(IJP)
        DPY(IJB)=DPY(IJP)
        DPZ(IJB)=DPZ(IJP)
        CALL FLUXSC(IFI,IJP,IJB,XOC(IO),YOC(IO),ZOC(IO),
     *                          XUR(IO),YOR(IO),ZOR(IO),
     *              FMO(IO),CP,CB,ONE,ZERO,1,FI)
        AP(IJP)=AP(IJP)-CB
        SU(IJP)=SU(IJP)-CB*FI(IJB)
      END DO
C
C.....WALL BOUNDARY CONDITIONS AND SOURCES FOR TEMPERATURE
C
      IF(IFI.EQ.IEN) CALL TEMP
C
C.....WALL BOUNDARY CONDITIONS AND SOURCE FOR K-e
C
      IF(IFI.EQ.ITE) CALL KINE
      IF(IFI.EQ.IED) CALL DISE
C
C.....GENERIC SOURCE TERM MODIFICATIONS
C
      CALL SOURCESC(IFI,FI)
C
C.....FINAL COEFFICIENT AND SOURCE MATRIX FOR FI-EQUATION
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=2,NIM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        AP(IJK)=(AP(IJK)-AE(IJK)-AW(IJK)-AN(IJK)-AS(IJK)
     *                  -AB(IJK)-AT(IJK))*URFFI
        SU(IJK)=SU(IJK)+(1.-URF(IFI))*AP(IJK)*FI(IJK)
      END DO
      END DO
      END DO
      END DO
C
C.....SOLVING EQUATION SYSTEM FOR FI-EQUATION
C
      CALL SOLVER(FI,IFI)
C
C.....SYMMETRY AND OUTLET BOUNDARIES
C
      DO IS=1,NSYMBKAL
        FI(IJS(IS))=FI(IJPS(IS))
      END DO
C
      DO IO=1,NOUTBKAL
        FI(IJO(IO))=FI(IJPO(IO))
      END DO
C
      RETURN
      END 
C
C
C################################################################
      SUBROUTINE FLUXSC(IFI,IJP,IJN,XXC,YYC,ZZC,XCR,YCR,ZCR,
     *                  FM,CAP,CAN,FAC,G,MB,FI)
C################################################################
C     This routine calculates scalar fluxes (convective and
C     diffusive) through the cell face between nodes IJP and IJN.
C     It is analogous to the routine FLUXUV, see above. 
C
C     Modified by G.Usera for 3D treatment. Oct/2004
C     XXC, YYC, ZZC are the coordinates of the face center
C     while XCR, YCR, ZCR are the surface normal vector
C     components (aligned with the direction P->N so that
C     the normal vector is pointing outwards from the P cell)
C
C================================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'grad3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
      DIMENSION FI(NXYZA)
      REAL(KIND=IRLKIND) FM
C
C.....INTERPOLATE ALONG LINE P-N
C
      FACP=1.-FAC
      DENI=DEN(IJN)*FAC+DEN(IJP)*FACP
C
C.....COMPUTE FM CORRECTED FOR RELATIVE MOVEMENT
C
      FM=FM-DENI*((WROTY(MB)*ZZC-WROTZ(MB)*YYC)*XCR+
     *            (WROTZ(MB)*XXC-WROTX(MB)*ZZC)*YCR+
     *            (WROTX(MB)*YYC-WROTY(MB)*XXC)*ZCR)
      FMI=MIN(FM,ZERO)
      FMX=MAX(FM,ZERO)
C
C.....INTERPOLATE ALONG LINE P-N
C
      FII=FI(IJN)*FAC+FI(IJP)*FACP
      VISI=VIS(IJN)*FAC+VIS(IJP)*FACP-VISC
      DFXI=DPX(IJN)*FAC+DPX(IJP)*FACP
      DFYI=DPY(IJN)*FAC+DPY(IJP)*FACP
      DFZI=DPZ(IJN)*FAC+DPZ(IJP)*FACP
C
C.....DIFFUSION COEFFICIENT
C
C.....Term DIFBAS added by G.Usera 04/Feb/2003
C.....Changed to field XDBF(IJP) by G.USera 31/May/2003
C
      IF(IFI.EQ.IEN) DCOEF=(VISC+VISI/SIGT)/PRANL
C
      IF(IFI.EQ.ITE) DCOEF=VISC+VISI/SIGTE
      IF(IFI.EQ.IED) DCOEF=VISC+VISI/SIGED
C
C.....DISTANCE VECTOR COMPONENTS, DIFFUSION COEFFICIENT
C
      XPN=XC(IJN)-XC(IJP)
      YPN=YC(IJN)-YC(IJP)
      ZPN=ZC(IJN)-ZC(IJP)
      VSOL=DCOEF*SQRT((XCR**2+YCR**2+ZCR**2)/
     *               (XPN**2+YPN**2+ZPN**2))
C
C.....EXPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
C
      FCFIE=FM*FII
      FDFIE=DCOEF*(DFXI*XCR+DFYI*YCR+DFZI*ZCR)
C
C.....IMPLICIT CONVECTIVE AND DIFFUSIVE FLUXES
C
      FCFII=FMI*FI(IJN)+FMX*FI(IJP)
      FDFII=VSOL*(DFXI*XPN+DFYI*YPN+DFZI*ZPN)
C
C.....COEFFICIENTS, DEFERRED CORRECTION, SOURCE TERMS
C
      CAN=-VSOL+FMI
      CAP=-VSOL-FMX
      FFIC=G*(FCFIE-FCFII)
      SU(IJP)=SU(IJP)-FFIC+FDFIE-FDFII
      SU(IJN)=SU(IJN)+FFIC-FDFIE+FDFII
C
      RETURN
      END
C
C
C############################################################### 
      SUBROUTINE TEMP
C###############################################################
C     This routine assembles the source terms (volume integrals)
C     and applies wall boundary conditions for the temperature
C     (energy) equation.
C
C     Extended to 3D by G.Usera Oct/2004
C
C===============================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'model3d.inc'
C
C.....NO VOLUMETRIC SOURCES OF THERMAL ENERGY 
C
C.....ISOTHERMAL WALL BOUNDARIES
C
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
C
C.....ADIABATIC WALL BOUNDARIES
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO IW=IWAT+1,IWAT+NWALA
        T(IJW(IW))=T(IJPW(IW))
      END DO
      END DO
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls TT modifications routine
C
      CALL INNWALLTT
C
      RETURN
      END
C
C########################################################
      SUBROUTINE SETIND(M)
C########################################################
C     This routine sets the indices for the current grid
C     block.
C
C     Extended to 3D by G.Usera Oct/2004
C
C========================================================     
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'bound3d.inc'
C
      NI=NIBK(M)
      NJ=NJBK(M)
      NK=NKBK(M)
      IST=IBK(M)
      JST=JBK(M)
      KST=KBK(M)
      IJKST=IJKBK(M)
      NIJK=NIJKBK(M)
C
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
C
      NIM=NI-1
      NJM=NJ-1
      NKM=NK-1
      NIJ=NI*NJ
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE INIT
C########################################################
C     This routine reads input parameters, grid data etc.
C
C     Extended to 3D and block-structured grids 
C     by G.Usera Oct/2004
C========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
C
C.....READ INPUT DATA IN THE FOLLOWING ORDER OF RECORDS:
C
C   1.  TITLE FOR THE PROBLEM SOLVED;
C   2.  LOGICAL CONTROL PARAMETERS;
C   3.  INDICES OF MONITORING LOCATION AND PRESSURE REFERENCE POINT,
C       NUMBER OF PRESSURE CORRECTIONS AND ITERATIONS ON GRADIENT;
C   4.  CONVERGENCE AND DIVERGENCE CRITERION, SIP-PARAMETER;
C   5.  DENSITY, DYNAMIC VISCOSITY AND PRANDTL NUMBER;
C   6.  GRAVITY COMP., EXPANSION COEF., HOT, COLD AND REFERENCE TEMP.;
C   7.  FIELD INITIALIZATION (UIN,VIN,WIN,PIN,TIN,TEIN,EDIN);
C   8.  LID VELOCITY AND PHYSICAL PARAMETERS;
C   9.  NO. OF TIME STEPS, OUTPUT CONTROL, TIME STEP, BLENDING FACTOR;
C  10.  LOGICAL CONTROL VARIABLES (EQ. TO BE SOLVED: U,V,W,PP,T,SMG,TE,ED,VIS);
C  11.  UNDER-RELAXATION FACTORS;
C  12.  CONVERGENCE CRITERION FOR INNER ITERATIONS;
C  13.  MAXIMUM ALLOWED NUMBER OF INNER ITERATIONS;
C  14.  BLENDING FACTOR FOR CONVECTIVE FLUXES;
C  15.  NUMBER OF OUTER ITERATIONS PER TIME STEP
C  16.  NUMBER OF GRID BLOCKS
C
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
C
C     Steady lid-driven cavity flow                     TITLE
C     F T F F F T F                                     LREAD,LWRITE,LTEST,LOUTS,LOUTE,LTIME,LGRAD
C     10 18 05 01 2 2 2 01 1 1                          IMON,JMON,KMON,MMON,IPR,JPR,KPR,MPR,NPCOR,NIGRAD
C     1.e-6 1.e30 0.92                                  SORMAX,SLARGE,ALFA
C     1.00E+0 1.00E-3 1.00                              DENSIT,VISC,PRANL
C     +0.0 +0.0 +0.0 +0.0 283.0 283.0 283.0             GRAVX,GRAVY,GRAVZ,BETA,TH,TC,TREF
C     +0.0 +0.0 +0.0 +0.0 278.0 +0.0 +0.0               UIN,VIN,WIN,PIN,TIN,TEIN,EDIN
C     1.00   0.0   0.0                                  ULID,TPER,TGEN
C     100 10  1.  0.                                    ITSTEP,NOTT,DT,GAMT
C     T    T    T    T     F     F    F    F    F       (LCAL(I),I=1,NFI)
C     0.8  0.8  0.8  0.2   0.8   1.0  0.5  0.5  0.5     (URF(I),I=1,NFI)
C     0.1  0.1  0.1  0.02  0.1   0.0  0.1  0.1  0.0     (SOR(I),I=1,NFI)
C     5    5    5    10    3     1    3    3    1       (NSW(I),I=1,NFI)
C     1.0  1.0  1.0  0.6   0.7   0.0  0.0  0.0  0.0     (GDS(I),I=1,NFI)
C     10                                                LSG
C     2
C
C     cavmpA
C     cavmpB
C     0
C
C.....READ BLOCK AND GRID DATA, GEOMETRY 
C
      CALL READGRIDS
C
C.....OFFSET B.C. INDEXES
C
      CALL OFFSETBC
C
C.....CHECK IF MONITORING POINT IS OK.
C
      IF(IMON.GT.NIBK(MMON)-1) IMON=NIBK(MMON)/2
      IF(JMON.GT.NJBK(MMON)-1) JMON=NJBK(MMON)/2
      IF(KMON.GT.NKBK(MMON)-1) KMON=NKBK(MMON)/2
C
C.....SET MONITORING LOCATION 
C
      IJKMON=LKBK(KBK(MMON)+KMON)+LIBK(IBK(MMON)+IMON)+JMON
C
C.....SET PRESSURE REFERENCE LOCATION
C
      IJKPR=LKBK(KBK(MPR)+KPR)+LIBK(IBK(MPR)+IPR)+JPR
C
C.....RECIPROCAL VALUES OF URF & TIME STEP
C
      URFU=1./(URF(IU)+SMALL)
      URFV=1./(URF(IV)+SMALL)
      URFW=1./(URF(IWW)+SMALL)
      DTR=1./DT
C
C.....INITIALIZE VISCOSITY AND DENSITY AT ALL NODES
C
      VIS=VISC
      DEN=DENS
C
C.....INITIALIZE VARIABLES AT INNER NODES OF ALL GRID BLOCKS
C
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
C
C.....Initialize Geometry. Added by G.Usera Oct/2004
C
      CALL INITGEO
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Inner Walls Initialization Routine
C
      CALL INNWALLS
C
C.....This Call added by G.Usera Oct/2004
C.....Call to Special I.C. Routine           
C
      CALL INITCOND
C
      RETURN
      END
C
C
C###########################################################
      SUBROUTINE READGRIDS
C###########################################################
C     This routine reads the block and grid files where
C     information about topology, geometry and boundary
C     is stored.
C
C     First the 'block' file ('name'.bck) file is read
C     and then each grid block is read through a loop.
C
C     This routine was added by G.Usera to acomodate the
C     extension to 3D and, specially, block structured grids
C
C===========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'charac3d.inc'
C
C
C.....READ BLOCK FILE (UNIT=4)
C
      READ(4)  NBLKS,NIBKAL,NJBKAL,NKBKAL,NIJKBKAL,
     *         NINLBKAL,NOUTBKAL,NSYMBKAL,NWALBKAL,
     *         NOCBKAL,NIABK,NOABK,NSABK,NWABK,NOCABK
C
      READ(4) (LIBK(I) ,I=1,NIBKAL),( LKBK(I),I=1,NKBKAL),
     *        (NIBK(I) ,I=1,NBLKS) ,( NJBK(I),I=1,NBLKS),
     *        (NKBK(I) ,I=1,NBLKS) ,(  IBK(I),I=1,NBLKS),
     *        ( JBK(I) ,I=1,NBLKS) ,(  KBK(I),I=1,NBLKS),
     *        (IJKBK(I),I=1,NBLKS),(NIJKBK(I),I=1,NBLKS)
C
      READ(4) (NINLBK(I),I=1,NBLKS),(IIBK(I),I=1,NBLKS),
     *        (NOUTBK(I),I=1,NBLKS),(IOBK(I),I=1,NBLKS),
     *        (NWALBK(I),I=1,NBLKS),(IWBK(I),I=1,NBLKS),
     *        (NSYMBK(I),I=1,NBLKS),(ISBK(I),I=1,NBLKS),
     *        (NWALABK(I),I=1,NBLKS),(IWABK(I),I=1,NBLKS),
     *        (NWALIBK(I),I=1,NBLKS)
C
      READ(4) (IJLPBK(I) ,I=1,NOCABK),(IJLBBK(I) ,I=1,NOCABK),
     *        (IJRPBK(I) ,I=1,NOCABK),(IJRBBK(I) ,I=1,NOCABK),
     *        (IJOC1BK(I),I=1,NOCABK),(IJOC2BK(I),I=1,NOCABK),
     *        (IJOC3BK(I),I=1,NOCABK),(IJOC4BK(I),I=1,NOCABK),
     *        (FOCBK(I)  ,I=1,NOCABK),(ITAGOCBK(I),I=1,NOCABK),
     *        (IBLKOCBK(I),I=1,NOCABK)
C
C.....LOOP THROUGH BLOCKS READING EACH GRID BLOCK FILE INTO THE ARRAYS
C
      DO M=1,NBLKS
C
      CALL SETIND(M)
C
C.....READ FILE NAME FOR THIS GRID BLOCK, OPEN FILE
C
      READ(5,'(A6)') NAMEGRD
      WRITE(FILGRD,'(A6,4H.grd)') NAMEGRD
      OPEN (UNIT=8,FILE=FILGRD,FORM='binary')
      REWIND(8)
C
      READ(8) NI,NJ,NK,NIJK,NIABK,NOABK,NSABK,NWABK,NOCABK,
     *        NWAISBK,NWAADBK,NINX,NOUX,NSYX,NWAX,NOCX
C
C.....ARRAY XEC IS USED HERE FOR 'dummy' READING
C
      READ(8) (XEC(I),I=1,NI),(XEC(K),K=1,NK)
C
      READ(8) (IJI(I),I=IIST+1,IIST+NINX),(IJPI(I),I=IIST+1,IIST+NINX),
     *   (IJI1(I) ,I=IIST+1,IIST+NINX),(IJI2(I),I=IIST+1,IIST+NINX),
     *   (IJI3(I) ,I=IIST+1,IIST+NINX),(IJI4(I),I=IIST+1,IIST+NINX),
     *   (ITAGI(I),I=IIST+1,IIST+NINX)
C
      READ(8) (IJO(I),I=IOST+1,IOST+NOUX),(IJPO(I),I=IOST+1,IOST+NOUX),
     *   (IJO1(I) ,I=IOST+1,IOST+NOUX),(IJO2(I),I=IOST+1,IOST+NOUX),
     *   (IJO3(I) ,I=IOST+1,IOST+NOUX),(IJO4(I),I=IOST+1,IOST+NOUX),
     *   (ITAGO(I),I=IOST+1,IOST+NOUX)
C
      READ(8) (IJW(I),I=IWST+1,IWST+NWAX),(IJPW(I),I=IWST+1,IWST+NWAX),
     *   (IJW1(I) ,I=IWST+1,IWST+NWAX),(IJW2(I),I=IWST+1,IWST+NWAX),
     *   (IJW3(I) ,I=IWST+1,IWST+NWAX),(IJW4(I),I=IWST+1,IWST+NWAX),
     *   (ITAGW(I),I=IWST+1,IWST+NWAX)
C
      READ(8) (IJS(I),I=ISST+1,ISST+NSYX),(IJPS(I),I=ISST+1,ISST+NSYX),
     *   (IJS1(I) ,I=ISST+1,ISST+NSYX),(IJS2(I),I=ISST+1,ISST+NSYX),
     *   (IJS3(I) ,I=ISST+1,ISST+NSYX),(IJS4(I),I=ISST+1,ISST+NSYX),
     *   (ITAGS(I),I=ISST+1,ISST+NSYX)
C
C
C.....ARRAY XEC IS USED HERE FOR 'dummy' READING
C
      READ(8) (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX),
     *        (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX),
     *        (XEC(I),I=1,NOCX), (XEC(I),I=1,NOCX),
     *        (XEC(I),I=1,NOCX)
C
      READ(8) (X(I),I=IJKST+1,IJKST+NIJK),(Y(I),I=IJKST+1,IJKST+NIJK),
     *   (Z(I) ,I=IJKST+1,IJKST+NIJK), (XC(I),I=IJKST+1,IJKST+NIJK),
     *   (YC(I),I=IJKST+1,IJKST+NIJK), (ZC(I),I=IJKST+1,IJKST+NIJK),
     *   (FX(I),I=IJKST+1,IJKST+NIJK), (FY(I),I=IJKST+1,IJKST+NIJK),
     *   (FZ(I),I=IJKST+1,IJKST+NIJK),(VOL(I),I=IJKST+1,IJKST+NIJK),
     *   (SRDW(I),I=IWST+1,IWST+NWAX),(XNW(I),I=IWST+1,IWST+NWAX),
     *   (YNW(I) ,I=IWST+1,IWST+NWAX),(ZNW(I),I=IWST+1,IWST+NWAX),
     *   (SRDS(I),I=ISST+1,ISST+NSYX),(XNS(I),I=ISST+1,ISST+NSYX),
     *   (YNS(I),I=ISST+1,ISST+NSYX),(ZNS(I),I=ISST+1,ISST+NSYX),
C
C.....ARRAY XEC IS USED HERE FOR 'dummy' READING
C
     *   (XEC(I),I=1,NOCX)
C
      REWIND 8
      CLOSE(UNIT=8)
C
      END DO
C
C
      RETURN
      END
C
C
C###########################################################
      SUBROUTINE OUTIN
C###########################################################
C     This routine prints title and parameters used in
C     computation.
C
C     Extended to 3D by G.Usera Oct/2004
C
C===========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
C
C.....PRINT TITLE, DENSITY, VISCOSITY, CONV. CRITERION, SIP-PARAMETER
C    
      WRITE(2,'(A50)') TITLE
      WRITE(2,*) '====================================================='
      WRITE(2,*) '  '
      WRITE(2,*) '     FLUID DENSITY     : ',DENS
      WRITE(2,*) '     DYNAMIC VISCOSITY : ',VISC
      WRITE(2,*) '     CONVERGENCE CRIT. : ',SORMAX
      WRITE(2,*) '     SIP-PARAMETER     : ',ALFA
      WRITE(2,*) '    '
      WRITE(2,*) '    '
C
C
C
C.....PRINT PARAMETERS FOR ENERGY EQUATION
C
      IF(LCAL(IEN)) THEN
        WRITE(2,*) '     PRANDTL NUMBER        : ',PRANL
        WRITE(2,*) '     HOT WALL TEMPERATURE  : ',TH
        WRITE(2,*) '     COLD WALL TEMPERATURE : ',TC
        WRITE(2,*) '     REFERENCE TEMPERATURE : ',TREF
        WRITE(2,*) '     '
      ENDIF
C
C.....PRINT UNDER-RELAXATION FACTORS
C
      IF(LCAL(IU))  WRITE(2,*) '     UNDER-RELAXATION FOR U: ',URF(IU)
      IF(LCAL(IV))  WRITE(2,*) '     UNDER-RELAXATION FOR V: ',URF(IV)
      IF(LCAL(IWW)) WRITE(2,*) '     UNDER-RELAXATION FOR W: ',URF(IWW)
      IF(LCAL(IP))  WRITE(2,*) '     UNDER-RELAXATION FOR P: ',URF(IP)
      IF(LCAL(IEN)) WRITE(2,*) '     UNDER-RELAXATION FOR T: ',URF(IEN)
      IF(LCAL(ITE)) WRITE(2,*) '     UNDER-RELAXATION FOR TE:',URF(ITE)
      IF(LCAL(IED)) WRITE(2,*) '     UNDER-RELAXATION FOR ED:',URF(IED)
      WRITE(2,*) '     '
C
C.....PRINT BLENDING FACTORS FOR CONVECTIVE FLUXES (CDS-PART)
C
      WRITE(2,*) '     DIFFUSIVE FLUXES DISCRETIZED USING CDS '
      WRITE(2,*) '     CONTRIBUTION OF CDS VS. UDS IN CONV. FLUXES: '
      IF(LCAL(IU))  WRITE(2,*) '     BLENDING FACTOR FOR U: ',GDS(IU)
      IF(LCAL(IV))  WRITE(2,*) '     BLENDING FACTOR FOR V: ',GDS(IV)
      IF(LCAL(IWW)) WRITE(2,*) '     BLENDING FACTOR FOR W: ',GDS(IWW)
      IF(LCAL(IEN)) WRITE(2,*) '     BLENDING FACTOR FOR T: ',GDS(IEN)
      IF(LCAL(ITE)) WRITE(2,*) '     BLENDING FACTOR FOR TE:',GDS(ITE)
      IF(LCAL(IED)) WRITE(2,*) '     BLENDING FACTOR FOR ED:',GDS(IED)
      WRITE(2,*) '     '
C
C.....PRINT CONVERGENCE CRITERION FOR INNER ITERATIONS
C
      IF(LCAL(IU))  WRITE(2,*) '     CONV. CRIT. FOR U: ',SOR(IU)
      IF(LCAL(IV))  WRITE(2,*) '     CONV. CRIT. FOR V: ',SOR(IV)
      IF(LCAL(IWW)) WRITE(2,*) '     CONV. CRIT. FOR W: ',SOR(IWW)
      IF(LCAL(IP))  WRITE(2,*) '     CONV. CRIT. FOR P: ',SOR(IP)
      IF(LCAL(IEN)) WRITE(2,*) '     CONV. CRIT. FOR T: ',SOR(IEN)
      IF(LCAL(ITE)) WRITE(2,*) '     CONV. CRIT. FOR TE:',SOR(ITE)
      IF(LCAL(IED)) WRITE(2,*) '     CONV. CRIT. FOR ED:',SOR(IED)
      WRITE(2,*) '     '
C
C.....PRINT MAXIMUM NUMBER OF INNER ITERATIONS
C
      IF(LCAL(IU))  WRITE(2,*) '     MAX. INNER ITER. FOR U: ',NSW(IU)
      IF(LCAL(IV))  WRITE(2,*) '     MAX. INNER ITER. FOR V: ',NSW(IV)
      IF(LCAL(IWW)) WRITE(2,*) '     MAX. INNER ITER. FOR W: ',NSW(IWW)
      IF(LCAL(IP))  WRITE(2,*) '     MAX. INNER ITER. FOR P: ',NSW(IP)
      IF(LCAL(IEN)) WRITE(2,*) '     MAX. INNER ITER. FOR T: ',NSW(IEN)
      IF(LCAL(ITE)) WRITE(2,*) '     MAX. INNER ITER. FOR TE:',NSW(ITE)
      IF(LCAL(IED)) WRITE(2,*) '     MAX. INNER ITER. FOR ED:',NSW(IED)
      WRITE(2,*) '     '
C
C.....PRINT TIME STEP SIZE, OUTPUT CONTROL, BLENDING FACTOR
C
      IF(LTIME) THEN
        OMGT=1.-GAMT
        WRITE(2,*) '     TIME STEP SIZE:                  ',DT
        WRITE(2,*) '     NUMBER OF TIME STEPS TO PERFORM: ',ITSTEP
        WRITE(2,*) '     SAVE RESULTS EVERY   ',NOTT,' TIME STEPS'
        WRITE(2,*) '     BLENDING ',GAMT,' OF THREE TIME LEVEL SCHEME'
        WRITE(2,*) '         WITH ',OMGT,' OF IMPLICIT EULER SCHEME '
        WRITE(2,*) '     '
      ENDIF
C
      RETURN
      END
C
C
C###########################################################
      SUBROUTINE OUTRES
C###########################################################
C     This routine prints out the variable fields.
C
C     Extended to 3D by G.Usera Oct/2004
C
C===========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'model3d.inc'
C
C.....PRINT VELOCITIES, PRESSURE AND TEMPERATURE
C
      DO M=1,NBLKS
      IF(LCAL(IU))  CALL PRINT(M,U,'U VEL.')
      IF(LCAL(IV))  CALL PRINT(M,V,'V VEL.')
      IF(LCAL(IP))  CALL PRINT(M,P,'PRESS.')
      IF(LCAL(IEN)) CALL PRINT(M,T,'TEMPER')
      IF(LCAL(ITE)) CALL PRINT(M,TE,'TKENE.')
      IF(LCAL(IED)) CALL PRINT(M,ED,'EDISI.')
      END DO
C
C.....PRINT MASS FLUXES IF TESTING
C
      IF(LTEST.AND.LCAL(IU)) CALL PRINT(F1,'MASS_E')
      IF(LTEST.AND.LCAL(IU)) CALL PRINT(F2,'MASS_N')
C
      RETURN
C
      END
C
C
C##########################################################
      SUBROUTINE PRINT(M,FI,HEDFI)
C##########################################################
C     This routine prints the field variables in an easy to
C     read form.
C
C     Extended to 3D by G.Usera Oct/2004
C
C==========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      DIMENSION FI(NXYZA)
      CHARACTER(LEN=6) HEDFI
C
C.....SET INDICES, PRINT HEADER, FIND HOW MANY 12-COLUMN BLOCKS
C
      CALL SETIND(M)
      WRITE(2,20) HEDFI
C
      NL=NI/12+1
      IF(MOD(NI,12).EQ.0) NL=NL-1
C
C.....PRINT THE ARRAY FI
C
      DO K=1,NK
        LKK=LKBK(K+KST)
        WRITE(2,21) K
        IEND=0
C
        DO L=1,NL
          IBEG=IEND+1
          IEND=MIN(IBEG+11,NI)
          WRITE(2,'(3X,4HI = ,I3,11I10)') (I,I=IBEG,IEND)
          WRITE(2,*) '  J'
          DO J=NJ,1,-1
            WRITE(2,'(1X,I3,1P12E10.2)')
     *            J,(FI(LKK+LIBK(I+IST)+J),I=IBEG,IEND)
          END DO
        END DO
C
      END DO
C
   20 FORMAT(2X,26('*-'),6X,A6,6X,26('-*'))
   21 FORMAT(2X,26('*-'),6X,'K=',I4,6X,26('-*'))
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE SETDAT
C########################################################
C     In this routine some constants are assigned values.
C
C     Extended to 3D by G.Usera Oct/2004
C
C========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'model3d.inc'
C
      IU=1
      IV=2
      IWW=3
      IP=4
      IEN=5
C
      SMALL=1.E-20
      GREAT=1.E+20
      ONE=1.0
      ZERO=0.
      PII=3.14159265358979
C
C
      RETURN
      END
C
C
C###################################################################
      SUBROUTINE POST(ICOUNT)
C###################################################################
C     This routine prepares and saves data for post-processing, in
C     the format required by the post-processor. Since the post-
C     processor knows nothing about the grid type, variable values
C     at boundary nodes along C- and O-grid cuts must be calculated
C     (they are never used in the calculation). Also, block corner
C     values are never used in the computation but are needed in the
C     post-processor (they are simply set equal to the values at
C     the node next to corner). Also, mass fluxes through boundary 
C     faces need to be calculated and stored in arrays F1
C     and F2, for consistency with post-processor.
C
C     Extended to 3D by G.Usera Oct/2004
C
C===================================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'charac3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'grad3d.inc'
      CHARACTER DSN*3
C
C.....SET 'BOUNDARY VALUES' AT O- AND C-GRID CUTS
C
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
C
      DO I=1,NOCBKAL
        IJP=IJLPBK(I)
        IJN=IJRPBK(I)
        IJBL=IJLBBK(I)
        IJBR=IJRBBK(I)
        FACA=SQRT(XOCR(I)**2+YOCR(I)**2+ZOCR(I)**2)/
     *       SQRT(XBCR(I)**2+YBCR(I)**2+ZBCR(I)**2)
        FACN=FACA*FOCBK(I)
        FACP=FACA*(1.-FOCBK(I))
C
        U(IJBL) = U(IJBL)+ U(IJN)*FACN+ U(IJP)*FACP
        V(IJBL) = V(IJBL)+ V(IJN)*FACN+ V(IJP)*FACP
        W(IJBL) = W(IJBL)+ W(IJN)*FACN+ W(IJP)*FACP
        P(IJBL) = P(IJBL)+ P(IJN)*FACN+ P(IJP)*FACP
        T(IJBL) = T(IJBL)+ T(IJN)*FACN+ T(IJP)*FACP
        TE(IJBL)=TE(IJBL)+TE(IJN)*FACN+TE(IJP)*FACP
        ED(IJBL)=ED(IJBL)+ED(IJN)*FACN+ED(IJP)*FACP
C
        U(IJBR) = U(IJBR)+ U(IJN)*FACN+ U(IJP)*FACP
        V(IJBR) = V(IJBR)+ V(IJN)*FACN+ V(IJP)*FACP
        W(IJBR) = W(IJBR)+ W(IJN)*FACN+ W(IJP)*FACP
        P(IJBR) = P(IJBR)+ P(IJN)*FACN+ P(IJP)*FACP
        T(IJBR) = T(IJBR)+ T(IJN)*FACN+ T(IJP)*FACP
        TE(IJBR)=TE(IJBR)+TE(IJN)*FACN+TE(IJP)*FACP
        ED(IJBR)=ED(IJBR)+ED(IJN)*FACN+ED(IJP)*FACP
      END DO
C
C.....CALCULATE WEST AND EAST BOUNDARY MASS FLUXES
C
      DO M=1,NBLKS
      CALL SETIND(M)       
      DO K=2,NKM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(1+IST)+J
        F1(IJK)=-DEN(IJK)*(U(IJK)*XER(IJK)+V(IJK)*YER(IJK)+
     *                     W(IJK)*ZER(IJK))
C
        IJK=LKBK(K+KST)+LIBK(NIM+IST)+J
        F1(IJK)=DEN(IJK+NJ)*(U(IJK+NJ)*XER(IJK)+V(IJK+NJ)*YER(IJK)+
     *                       W(IJK+NJ)*ZER(IJK))
      END DO
      END DO
      END DO
C
C.....CALCULATE SOUTH AND NORTH BOUNDARY MASS FLUXES
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=2,NIM
        IJK=LKBK(K+KST)+LIBK(I+IST)+1
        F2(IJK)=-DEN(IJK)*(U(IJK)*XNR(IJK)+V(IJK)*YNR(IJK)+
     *                     W(IJK)*ZNR(IJK))
C
        IJK=LKBK(K+KST)+LIBK(I+IST)+NJM
        F2(IJK)=DEN(IJK+1)*(U(IJK+1)*XNR(IJK)+V(IJK+1)*YNR(IJK)+
     *                      W(IJK+1)*ZNR(IJK))
      END DO
      END DO
      END DO
C
C.....CALCULATE BOTTOM AND TOP BOUNDARY MASS FLUXES
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO I=2,NIM
      DO J=2,NJM
        IJK=LKBK(1+KST)+LIBK(I+IST)+J
        F3(IJK)=-DEN(IJK)*(U(IJK)*XTR(IJK)+V(IJK)*YTR(IJK)+
     *                     W(IJK)*ZTR(IJK))
C
        IJK=LKBK(NKM+KST)+LIBK(I+IST)+J
        F3(IJK)=DEN(IJK+NIJ)*(U(IJK+NIJ)*XTR(IJK)+V(IJK+NIJ)*YTR(IJK)+
     *                        W(IJK+NIJ)*ZTR(IJK))
      END DO
      END DO
      END DO
C
C.....LOOP THROUGH BLOCKS
C
      DO M=1,NBLKS
      CALL SETIND(M)
C
C.....COMPUTE EDGE VALUES
C
      DO K=2,NKM
C.....South-West Edge
        IJKP=LKBK(K+KST)+LIBK(1+IST)+1
        U(IJKP)=U(IJKP+1)
        V(IJKP)=V(IJKP+1)
        W(IJKP)=W(IJKP+1)
        P(IJKP)=P(IJKP+1)
        T(IJKP)=T(IJKP+1)
        VIS(IJKP)=VIS(IJKP+1)
        TE(IJKP)=TE(IJKP+1)
        ED(IJKP)=ED(IJKP+1)
C.....South-East Edge
        IJKP=LKBK(K+KST)+LIBK(NI+IST)+1
        U(IJKP)=U(IJKP+1)
        V(IJKP)=V(IJKP+1)
        W(IJKP)=W(IJKP+1)
        P(IJKP)=P(IJKP+1)
        T(IJKP)=T(IJKP+1)
        VIS(IJKP)=VIS(IJKP+1)
        TE(IJKP)=TE(IJKP+1)
        ED(IJKP)=ED(IJKP+1)
C.....North-West Edge
        IJKP=LKBK(K+KST)+LIBK(1+IST)+NJ
        U(IJKP)=U(IJKP-1)
        V(IJKP)=V(IJKP-1)
        W(IJKP)=W(IJKP-1)
        P(IJKP)=P(IJKP-1)
        T(IJKP)=T(IJKP-1)
        VIS(IJKP)=VIS(IJKP-1)
        TE(IJKP)=TE(IJKP-1)
        ED(IJKP)=ED(IJKP-1)
C.....North-East Edge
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
C
      DO I=2,NIM
C.....Bottom-South Edge
        IJKP=LKBK(1+KST)+LIBK(I+IST)+1
        U(IJKP)=U(IJKP+1)
        V(IJKP)=V(IJKP+1)
        W(IJKP)=W(IJKP+1)
        P(IJKP)=P(IJKP+1)
        T(IJKP)=T(IJKP+1)
        VIS(IJKP)=VIS(IJKP+1)
        TE(IJKP)=TE(IJKP+1)
        ED(IJKP)=ED(IJKP+1)
C.....Bottom-North Edge
        IJKP=LKBK(1+KST)+LIBK(I+IST)+NJ
        U(IJKP)=U(IJKP-1)
        V(IJKP)=V(IJKP-1)
        W(IJKP)=W(IJKP-1)
        P(IJKP)=P(IJKP-1)
        T(IJKP)=T(IJKP-1)
        VIS(IJKP)=VIS(IJKP-1)
C.....Top-South Edge
        IJKP=LKBK(NK+KST)+LIBK(I+IST)+1
        U(IJKP)=U(IJKP+1)
        V(IJKP)=V(IJKP+1)
        W(IJKP)=W(IJKP+1)
        P(IJKP)=P(IJKP+1)
        T(IJKP)=T(IJKP+1)
        VIS(IJKP)=VIS(IJKP+1)
        TE(IJKP)=TE(IJKP+1)
        ED(IJKP)=ED(IJKP+1)
C.....Top-North Edge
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
C
      DO J=1,NJ
C.....Bottom-West Edge (and corners)
        IJKP=LKBK(1+KST)+LIBK(1+IST)+J
        U(IJKP)=U(IJKP+NI)
        V(IJKP)=V(IJKP+NI)
        W(IJKP)=W(IJKP+NI)
        P(IJKP)=P(IJKP+NI)
        T(IJKP)=T(IJKP+NI)
        VIS(IJKP)=VIS(IJKP+NI)
        TE(IJKP)=TE(IJKP+NI)
        ED(IJKP)=ED(IJKP+NI)
C.....Bottom-East Edge (and corners)
        IJKP=LKBK(1+KST)+LIBK(NI+IST)+J
        U(IJKP)=U(IJKP-NI)
        V(IJKP)=V(IJKP-NI)
        W(IJKP)=W(IJKP-NI)
        P(IJKP)=P(IJKP-NI)
        T(IJKP)=T(IJKP-NI)
        VIS(IJKP)=VIS(IJKP-NI)
        TE(IJKP)=TE(IJKP-NI)
        ED(IJKP)=ED(IJKP-NI)
C.....Top-West Edge (and corners)
        IJKP=LKBK(NK+KST)+LIBK(1+IST)+J
        U(IJKP)=U(IJKP+NI)
        V(IJKP)=V(IJKP+NI)
        W(IJKP)=W(IJKP+NI)
        P(IJKP)=P(IJKP+NI)
        T(IJKP)=T(IJKP+NI)
        VIS(IJKP)=VIS(IJKP+NI)
        TE(IJKP)=TE(IJKP+NI)
        ED(IJKP)=ED(IJKP+NI)
C.....Top-East Edge (and corners)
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
C
C.....CLOSE LOOP THROUGH BLOCKS
C
      END DO
C
C.....WRITE SOLUTION ON A FILE FOR POST-PROCESSING
C
      IF(ICOUNT.LT.10) WRITE(DSN,'(I1,2H  )') ICOUNT
      IF(ICOUNT.GE.10.AND.ICOUNT.LT.100) WRITE(DSN,'(I2,1H )') ICOUNT
      IF(ICOUNT.GE.100) WRITE(DSN,'(I3)') ICOUNT
      WRITE(FILPOS,'(A6,1H.,A3)') NAME,DSN
C
C.....Here changed by G.Usera to write binary files Oct/2004
C
      OPEN (UNIT=8,FILE=FILPOS,FORM='binary')
      REWIND 8
C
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
C
C.....WRITE OUT VELOCITY GRADIENTS ALSO ?
C
      IF(LGRAD) THEN
        WRITE(8) (DUX(IJ),IJ=1,NIJKBKAL),(DUY(IJ),IJ=1,NIJKBKAL)
        WRITE(8) (DUZ(IJ),IJ=1,NIJKBKAL),(DVX(IJ),IJ=1,NIJKBKAL)
        WRITE(8) (DVY(IJ),IJ=1,NIJKBKAL),(DVZ(IJ),IJ=1,NIJKBKAL)
        WRITE(8) (DWX(IJ),IJ=1,NIJKBKAL),(DWY(IJ),IJ=1,NIJKBKAL)
        WRITE(8) (DWZ(IJ),IJ=1,NIJKBKAL)
      ENDIF
C
      CLOSE(UNIT=8)
C
C.....RESET WEST AND EAST BOUNDARY MASS FLUXES TO ZERO
C
      DO M=1,NBLKS
      CALL SETIND(M)       
      DO K=2,NKM
      DO J=2,NJM
        F1(LKBK(K+KST)+LIBK(1+IST)+J)=0.
        F1(LKBK(K+KST)+LIBK(NIM+IST)+J)=0.
      END DO
      END DO
      END DO
C
C.....RESET SOUTH AND NORTH BOUNDARY MASS FLUXES TO ZERO
C
      DO M=1,NBLKS
      CALL SETIND(M)       
      DO K=2,NKM
      DO I=2,NIM
        F2(LKBK(K+KST)+LIBK(I+IST)+1)=0.
        F2(LKBK(K+KST)+LIBK(I+IST)+NJM)=0.
      END DO
      END DO
      END DO
C
C.....RESET BOTTOM AND TOP BOUNDARY MASS FLUXES TO ZERO
C
      DO M=1,NBLKS
      CALL SETIND(M)       
      DO I=2,NIM
      DO J=2,NJM
        F3(LKBK(1+KST)+LIBK(I+IST)+J)=0.
        F3(LKBK(NKM+KST)+LIBK(I+IST)+J)=0.
      END DO
      END DO
      END DO
C
      RETURN
      END
C 
C
C###################################################################
      SUBROUTINE SRES
C###################################################################
C     This routine writes out the results onto a file
C     so that re-start is possible at a later stage.
C
C     Extended to 3D by G.Usera Oct/2004
C
C===================================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'charac3d.inc'
      INCLUDE 'model3d.inc'
C
      WRITE(FILRES,'(A6,4H.res)') NAME
      OPEN (UNIT=3,FILE=FILRES,FORM='binary')
      REWIND 3
C
      WRITE(3)ITIM,TIME,(F1(IJK),IJK=1,NIJKBKAL),
     *        (F2(IJK),IJK=1,NIJKBKAL),(F3(IJK),IJK=1,NIJKBKAL),
     *        (U(IJK), IJK=1,NIJKBKAL),(V(IJK), IJK=1,NIJKBKAL),
     *        (W(IJK), IJK=1,NIJKBKAL),(P(IJK), IJK=1,NIJKBKAL),
     *        (T(IJK), IJK=1,NIJKBKAL),(TE(IJK), IJK=1,NIJKBKAL),
     *        (ED(IJK), IJK=1,NIJKBKAL),(FMOC(I),I=1,NOCBKAL)
C
      IF(LTIME) WRITE(3) (UO(IJK),IJK=1,NIJKBKAL),
     *        (VO (IJK),IJK=1,NIJKBKAL),(WO (IJK),IJK=1,NIJKBKAL),
     *        (TO (IJK),IJK=1,NIJKBKAL),(TEO(IJK), IJK=1,NIJKBKAL),
     *        (EDO(IJK),IJK=1,NIJKBKAL)
C
      CLOSE(UNIT=3)
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE INITGEO
C########################################################
C     This routine initializes geometry arrays
C
C     Added by G.Usera (12/Oct/2004) to acomodate 3D
C     flow computations.
C========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'bound3d.inc'
C
C.....Loop through nodes. East faces
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=1,NIM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL CALCFACE(IJK,IJK-1,IJK-1-NIJ,IJK-NIJ,
     *                XEC(IJK),YEC(IJK),ZEC(IJK),
     *                XER(IJK),YER(IJK),ZER(IJK))
      END DO
      END DO
      END DO
      END DO
C
C.....Loop through nodes. North faces
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=2,NKM
      DO I=2,NIM
      DO J=1,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL CALCFACE(IJK-NJ,IJK,IJK-NIJ,IJK-NIJ-NJ,
     *                XNC(IJK),YNC(IJK),ZNC(IJK),
     *                XNR(IJK),YNR(IJK),ZNR(IJK))
C
      END DO
      END DO
      END DO
      END DO
C
C.....Loop through nodes. Top faces
C
      DO M=1,NBLKS
      CALL SETIND(M)
      DO K=1,NKM
      DO I=2,NIM
      DO J=2,NJM
        IJK=LKBK(K+KST)+LIBK(I+IST)+J
        CALL CALCFACE(IJK,IJK-NJ,IJK-NJ-1,IJK-1,
     *                XTC(IJK),YTC(IJK),ZTC(IJK),
     *                XTR(IJK),YTR(IJK),ZTR(IJK))
C
      END DO
      END DO
      END DO
      END DO
C
C.....Loop through Inlet faces
C
      DO II=1,NINLBKAL
        CALL CALCFACE(IJI1(II),IJI2(II),IJI3(II),IJI4(II),
     *                XIC(II),YIC(II),ZIC(II),
     *                XIR(II),YIR(II),ZIR(II))
      END DO
C
C.....Loop through Outlet faces
C
      DO IO=1,NOUTBKAL
        CALL CALCFACE(IJO1(IO),IJO2(IO),IJO3(IO),IJO4(IO),
     *                XOC(IO),YOC(IO),ZOC(IO),
     *                XUR(IO),YOR(IO),ZOR(IO))
      END DO
C
C.....Loop through OC faces
C
      DO I=1,NOCBKAL
        CALL CALCFACE(IJOC1BK(I),IJOC2BK(I),IJOC3BK(I),IJOC4BK(I),
     *                XOCC(I),YOCC(I),ZOCC(I),
     *                XOCR(I),YOCR(I),ZOCR(I))
      END DO
C
      RETURN
C
      END
C
C
C########################################################
      SUBROUTINE CALCFACE(IJK1,IJK2,IJK3,IJK4,
     *                    XXXC,YYYC,ZZZC,XXCR,YYCR,ZZCR)
C########################################################
C     This routine calculates the surface vector and
C     centre of cell IJK.
C
C     Added by G.Usera (12/Oct/2004) to acomodate 3D
C     flow computations.
C
C     IJK1,IJK2,IJK3,IJK4 define a face by its four corners
C     in clockwise order ( so that the normal vector points out)
C     XXXC,YYYC,ZZZC are the coord of baricenter of the face
C     XXCR,YYCR,ZZCR are the components of the (normal) surface
C     vector (pointing out)
C
C     See 8.6.4 for details
C
C========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
C
C.....Vectors to vertices ( from IJK1 to IJK2, IJK3 and IJK4 )
      DX12=X(IJK2)-X(IJK1)
      DY12=Y(IJK2)-Y(IJK1)
      DZ12=Z(IJK2)-Z(IJK1)
C
      DX13=X(IJK3)-X(IJK1)
      DY13=Y(IJK3)-Y(IJK1)
      DZ13=Z(IJK3)-Z(IJK1)
C
      DX14=X(IJK4)-X(IJK1)
      DY14=Y(IJK4)-Y(IJK1)
      DZ14=Z(IJK4)-Z(IJK1)
C
C.....Cross Products for triangle surface vectors 
C.....This is (IJK1,IJK2,IJK3)
      XR23=DY12*DZ13-DZ12*DY13
      YR23=DZ12*DX13-DX12*DZ13
      ZR23=DX12*DY13-DY12*DX13
C
C.....This is (IJK1,IJK3,IJK4)
      XR34=DY13*DZ14-DZ13*DY14
      YR34=DZ13*DX14-DX13*DZ14
      ZR34=DX13*DY14-DY13*DX14
C
C.....Face surface vectors (add both triangles)
      XXCR=0.5*(XR23+XR34)
      YYCR=0.5*(YR23+YR34)
      ZZCR=0.5*(ZR23+ZR34)
C
C.....Baricenters of each triangle
      DX12=(X(IJK1)+X(IJK2)+X(IJK3))/3
      DY12=(Y(IJK1)+Y(IJK2)+Y(IJK3))/3
      DZ12=(Z(IJK1)+Z(IJK2)+Z(IJK3))/3
C
      DX14=(X(IJK1)+X(IJK3)+X(IJK4))/3
      DY14=(Y(IJK1)+Y(IJK3)+Y(IJK4))/3
      DZ14=(Z(IJK1)+Z(IJK3)+Z(IJK4))/3
C
C.....Area of each triangle
      S23=SQRT(XR23**2+YR23**2+ZR23**2)
      S34=SQRT(XR34**2+YR34**2+ZR34**2)
C
C.....Baricenter of face (weighted average)
      XXXC=(DX12*S23+DX14*S34)/(S23+S34+SMALL)
      YYYC=(DY12*S23+DY14*S34)/(S23+S34+SMALL)
      ZZZC=(DZ12*S23+DZ14*S34)/(S23+S34+SMALL)
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE OFFSETBC
C########################################################
C     This routine modifies the index arrays of B.C.s
C     so that they include the inter-block offsets
C
C     Added by G.Usera (Oct/2004) to acomodate 3D
C     flow computations in block structures grids.
C========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'bound3d.inc'
C
C.....INLET BOUNDARIES
C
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
C
C.....OUTLET BOUNDARIES
C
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
C
C.....SYMETRY BOUNDARIES
C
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
C
C.....WALL BOUNDARIES
C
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
C
C
      RETURN
C
      END
C
C
C---------------------------------------------------------------
C     Here come the routines with user-programmed input data and
C     user-programmed interpretation of results.
C     For each case, create separate user-files,
C     and copy them prior to compilation to the file 'user.f'
C     (routine BCIN provides boundary conditions)
C---------------------------------------------------------------
      INCLUDE 'user.f'
      INCLUDE 'innwalls.user.f'
      INCLUDE 'turbulence.models.f'
C---------------------------------------------------------------
C     Next lines incorporate the optional solvers. 
C     Only one file should contain the chosen solver in a 
C     subroutine of the form :
C
C     SUBROUTINE SOLVER(FI,IFI)
C
C     The other file should be left empty. It is convenient
C     to set up subdirectories with the desired combination
C     and use the -I<subdir> flag when compiling
C---------------------------------------------------------------
      INCLUDE 'cgstab3d.f'
      INCLUDE 'sipsol3d.f'
C---------------------------------------------------------------
C