C#########################################################
      PROGRAM GRGEN
C#########################################################
C     This version of GRGEN has been extended to 3D,
C     please see below.
C
C     Original coments :
C
C     This code generates non-orthogonal body-fitted grids
C     (one block only). The grid is automatically refined
C     up to the number of grid levels prescribed. This
C     version includes C- and O-type grids. See 
C     readme-file for a description.
C
C     This is Version 1.3 of the code, December 1996.
C
C     The user may modify the code and give it to third
C     parties, provided that an acknowledgement to the
C     source of the original version is retained.
C
C                M. Peric, Hamburg, 1996
C                peric@schiffbau.uni-hamburg.de
C
C
C     Coments added by G.Usera Oct/2004 :
C
C     This version has been addapted for generation of
C     3D grids for the 3D version of Caffa.
C     Multiple grid levels have been disabled and the notation
C     was removed. 
C     The treatment of OC cuts is now done by the grid
C     postprocessor 'block3d.MB.f', where treatment has been
C     generalized to multi-block structured grids.
C     Each grid block should be generated separately with this
C     grid generator.
C     Please note that the solver accepts general 
C     curvilinear structured grid blocks. However this grid
C     generator currently is only able to 'extrude' a 2D grid
C     in the third ( 'K' or 'Z' ) direction. Pleas see the
C     documentation
C     Also input is now only from text file (not keyboard)
C     and there are no plotting options
C
C               G. Usera, Montevideo/Tarragona, 2004
C               
C               @ Universitat Rovira i Virgili, Catalunia
C                 gabusera@etseq.urv.es
C
C               @ Universidad de la Republica, Uruguay
C                 gusera@fing.edu.uy
C
C=========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'logico3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'bound3d.ing'
      INCLUDE 'lines3d.ing'
      CHARACTER*10 FILIN,FILTO,FILOUT,FILGRD,NAME*6
C
C.....DEFINE FILES
C
      PRINT *, ' ENTER PROBLEM NAME (SIX CHARACTERS):  '
      READ(*,'(A6)') NAME
C
      WRITE( FILIN,'(A6,4H.gin)') NAME
      OPEN (UNIT=5,FILE=FILIN)
      REWIND 5
C
      WRITE(FILGRD,'(A6,4H.grd)') NAME
C
      OPEN (UNIT=7,FILE=FILGRD,FORM='binary')
      REWIND 7
C
C.....GENERATE THE GRID AND SMOOTH IT
C
      CALL GRIDGN
      CALL SMOG
C
C.....Extension to 3D ( in z ) (Added by G.Usera 12/Oct/2004)
C
      CALL GRIDZ
      CALL READBC
C
C.....CALCULATE GRID DATA AND COLLECT BOUNDARY DATA
C
      CALL CALCG
      CALL SETBC
C
C.....CALCULATE BOUND. CELL FACE AREA DIVIDED BY DISTANCE AND UNIT VECTORS
C
      CALL SODW
      CALL SODS
C
C.....SET SOME MINIMUM B.C. ARRAY DIMENSIONS TO 1.
C
      NINX=MAX(NINL,1)
      NOUX=MAX(NOUT,1)
      NSYX=MAX(NSYM,1)
      NWAX=MAX(NWAL,1)
      NOCX=MAX(NOC,1)
C
C.....STORE GRID DATA
C
      IUNIT=7
C
      WRITE(IUNIT)
     *         NI,NJ,NK,NIJK,NINL,NOUT,NSYM,NWAL,NOC,
     *         NWALI,NWALA,NINX,NOUX,NSYX,NWAX,NOCX
C
      WRITE(IUNIT)
     *        (LI(I),I=1,NI),(LK(K),K=1,NK)
C      
      WRITE(IUNIT)
     *        (IJI(I)  ,I=1,NINX),(IJPI(I) ,I=1,NINX),
     *        (IJI1(I) ,I=1,NINX),(IJI2(I) ,I=1,NINX),
     *        (IJI3(I) ,I=1,NINX),(IJI4(I) ,I=1,NINX),
     *        (ITAGI(I),I=1,NINX)
      WRITE(IUNIT)
     *        (IJO(I)  ,I=1,NOUX),(IJPO(I) ,I=1,NOUX),
     *        (IJO1(I) ,I=1,NOUX),(IJO2(I) ,I=1,NOUX),
     *        (IJO3(I) ,I=1,NOUX),(IJO4(I) ,I=1,NOUX),
     *        (ITAGO(I),I=1,NOUX)
      WRITE(IUNIT)
     *        (IJW(I)  ,I=1,NWAX),(IJPW(I) ,I=1,NWAX),
     *        (IJW1(I) ,I=1,NWAX),(IJW2(I) ,I=1,NWAX),
     *        (IJW3(I) ,I=1,NWAX),(IJW4(I) ,I=1,NWAX),
     *        (ITAGW(I),I=1,NWAX)
      WRITE(IUNIT)
     *        (IJS(I)  ,I=1,NSYX),(IJPS(I) ,I=1,NSYX),
     *        (IJS1(I) ,I=1,NSYX),(IJS2(I) ,I=1,NSYX),
     *        (IJS3(I) ,I=1,NSYX),(IJS4(I) ,I=1,NSYX),
     *        (ITAGS(I),I=1,NSYX)
      WRITE(IUNIT)
     *        (IJL(I)  ,I=1,NOCX),(IJR(I)  ,I=1,NOCX),
     *        (IJOC1(I),I=1,NOCX),(IJOC2(I),I=1,NOCX),
     *        (IJOC3(I),I=1,NOCX),(IJOC4(I),I=1,NOCX),
     *        (ITAGOC(I),I=1,NOCX)
C
      WRITE(IUNIT)
     *        (X(I) ,I=1,NIJK),(Y(I) ,I=1,NIJK),(Z(I) ,I=1,NIJK),
     *        (XC(I),I=1,NIJK),(YC(I),I=1,NIJK),(ZC(I),I=1,NIJK),
     *        (FX(I),I=1,NIJK),(FY(I),I=1,NIJK),(FZ(I),I=1,NIJK),
     *        (VOL(I),I=1,NIJK),
     *        (SRDW(I),I=1,NWAX),
     *        (XNW(I),I=1,NWAX),(YNW(I),I=1,NWAX),(ZNW(I),I=1,NWAX),
     *        (SRDS(I),I=1,NSYX),
     *        (XNS(I),I=1,NSYX),(YNS(I),I=1,NSYX),(ZNS(I),I=1,NSYX),
     *        (FOC(I),I=1,NOCX)
C
      CLOSE(UNIT=5)
      CLOSE(UNIT=7)
C
      STOP
      END
C
C
C######################################################
      SUBROUTINE GRIDGN
C######################################################
C     This routine generates the grid.
C======================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'logico3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'bound3d.ing'
C
C.....READ CONTROL PARAMETERS
C
      PRINT *,' ENTER> LSTORE, LCALG, LPRINT, LPLOT :  '
      READ(5,*) LSTORE,LCALG,LPRINT,LPLOT
      PRINT *,' SELECTION OF STRAIGHT LINES: 0 -> S-N, 1 -> W-E:  '
      READ(5,*) IDIR 
C
C.....GENERATE GRID POINTS ALONG BOUNDARY
C
      CALL BGRID
C
C.....CALCULATE GRID POINTS IN THE INTERIOR
C
      CALL CALXY(IDIR)
C
      RETURN                                   
      END
C
C
C##########################################################
      BLOCK DATA
C##########################################################
      COMMON /CHCS/ CHS(4)
      CHARACTER CHS*5
      DATA CHS /'SOUTH','NORTH','WEST ','EAST '/
      END
C
C
C##########################################################
      SUBROUTINE BGRID 
C##########################################################
C     This routine generates grid points along solution
C     domain boundaries. Boundaries are subdivided into
C     line segments (straight, circle, or arbitrary); data
C     is provided for each line interactivly.
C==========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'lines3d.ing'
      LOGICAL LREPT
C
C.....NUMBER OF CONTROL VOLUMES IN I AND J DIRECTION
C
      PRINT *,' ENTER NO. OF CVs IN I AND J DIRECTION:  '
      READ(5,*) NICV,NJCV
C
C.....INDEX CONTROL AND CONVERSION
C
      NI=NICV+2
      NJ=NJCV+2
      NIM=NI-1
      NJM=NJ-1
      DO I=1,NI
        LI(I)=(I-1)*NJ
      END DO
C
   10 CONTINUE
      NCIR=0
      NARB=0
C
C.....LINES ALONG BOUNDARY; COORD. OF BEGIN OF LINE 1
C
      DO L=1,4
        NCF(L)=0
        PRINT *,' NO. OF LINES ON ',CHS(L),' SIDE:  '
        READ(5,*) NLINES(L)
        PRINT *,' COORDINATES OF BEGIN OF LINE 1:  '
        READ(5,*) XLS,YLS
C
C.....COORD. OF LINE END 
C
        DO LL=1,NLINES(L)
          PRINT *,' COORDINATES OF LINE ',LL,'  END:  '
          READ(5,*) XLE,YLE
C
C.....READ LINE SPECIFICATIONS
C
   50     PRINT *,' NUMBER OF SEGMENTS, LINE TYPE :  '
          READ(5,*) NSEG,LTYP
          NCF(L)=NCF(L)+NSEG
          IF((L.LE.2.AND.NCF(L).GT.NICV).OR.
     *       (L.GT.2.AND.NCF(L).GT.NJCV)) THEN
            PRINT *,' TOO MANY SEGMENTS - MORE THAN NICV OR NJCV !!! '
            PRINT *,' REDUCE NSEG TO MATCH NICV OR NJCV AND RE-TYPE!!'
            GO TO 50
          ENDIF
          PRINT *,' SIZE OF SEGMENT AT LINE BEGIN, EXPANSION FACTOR:  '
          READ(5,*) DX1,EXP
C
C.....STRAIGHT LINE: CALCULATE COORD. OF BOUNDARY GRID POINTS
C
          IF(LTYP.EQ.1) CALL STRLINE(L)
C
C.....CIRCLE LINES: DEFINE CIRCLE SEGMENT AND CALCULATE GRID COORD. 
C
          IF(LTYP.EQ.2) THEN
            PRINT *,' ENTER COORDINATES OF A THIRD POINT ON CIRCLE;'
            PRINT *,' IF FULL CIRCLE, COORD. OF CENTER INSTEAD:  '
            READ(5,*) XLM,YLM
            PRINT *,' ENTER ANGLES AT LINE BEGIN AND END:  '
            READ(5,*) FIS,FIE
C
            CALL CIRCLIN(L)
          ENDIF
C
C.....ARBITRARY LINE: READ COORDINATES OF GRID POINTS
C
          IF(LTYP.EQ.3) CALL ARBLINE(L)
C
C.....SET COORD. OF THE BEGIN OF NEXT LINE
C
          XLS=XLE
          YLS=YLE
        END DO
C
      END DO
C
C.....CHECK NUMBERS OF CELL FACES ON OPOSITE BLOCK SIDES
C
      LREPT=.FALSE.
C
      DO NL=1,3,2
        IF(NCF(NL).NE.NCF(NL+1)) THEN
          PRINT *,' ERROR: NUMBER OF CV-FACES ON SIDES ',CHS(NL),
     *            ' AND ',CHS(NL+1),' DO NOT MATCH  '
          PRINT *,' REPEAT DATA INPUT!!! '
          LREPT=.TRUE.
        ENDIF
      END DO
C
      IF(NCF(1).NE.NICV.OR.NCF(3).NE.NJCV) THEN
        PRINT *,' NUMBER OF SEGMENTS ON BOUNDARIES DOES NOT MATCH'
        PRINT *,' SPECIFIED NICV AND NJCV; ADJUST EITHER AND RE-TYPE'
        LREPT=.TRUE.
      ENDIF
C
      IF(LREPT) GO TO 10
C
      RETURN
      END
C
C
C############################################################
      SUBROUTINE STRLINE(L)
C############################################################
C     This routine deals with straight lines.
C============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'lines3d.ing'
C
C.....CALCULATE COORDINATES OF GRID POINTS ALONG THE LINE
C
      XYL=SQRT((XLE-XLS)**2+(YLE-YLS)**2)
C
      CALL DIVLINE(XYL)
C
C.....ASSIGN LINE POINTS TO GRID POINTS
C
      CALL SETPT(L,IE,IS,JE,JS)
C
      RETURN
      END
C
C
C##########################################################
      SUBROUTINE SETPT(L,IE,IS,JE,JS)
C##########################################################
C     This routine assignes line points to boundary points.
C==========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'lines3d.ing'
      INCLUDE 'grid3d.ing'
C
C.....ASSIGN LINE POINTS TO GRID POINTS FOR SOUTH AND NORTH BOUND.
C
      IF(L.LE.2) THEN
        JS=1
        IF(L.EQ.2) JS=NJ-1
        IE=NCF(L)+1
        IS=IE-NSEG
        JE=JS
C
        DO I=IS,IE
          IJ=LI(I)+JS
          X(IJ)=XPT(I-IS+1)
          Y(IJ)=YPT(I-IS+1)
        END DO
C
      ELSE
C
C.....ASSIGN LINE POINTS TO GRID POINTS FOR WEST AND EAST BOUND.
C
        IS=1
        IF(L.EQ.4) IS=NI-1
        JE=NCF(L)+1
        JS=JE-NSEG
        IE=IS
        IND=L-2
C
        DO J=JS,JE
          IJ=LI(IS)+J
          X(IJ)=XPT(J-JS+1)
          Y(IJ)=YPT(J-JS+1)
        END DO
C
      ENDIF
C
      RETURN
      END
C
C
C############################################################
      SUBROUTINE CIRCLIN(L)
C############################################################
C     This routine deals with lines which are circle segments.
C============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'lines3d.ing'
      INCLUDE 'circl3d.ing'
C
C.....CHECK IF FULL CIRCLE, SET CENTER COORDINATES AND RADIUS
C
      XYL=SQRT((XLE-XLS)**2+(YLE-YLS)**2)
      IF(XYL.LT.1.E-20) THEN
        XCC=XLM
        YCC=YLM
        RCC=SQRT((XLM-XLS)**2+(YLM-YLS)**2)
      ELSE
C
C.....FIND CIRCLE CENTER AND RADIUS
C
        C1=(XLM-XLS)/(YLM-YLS+1.E-20)
        C2=(XLE-XLM)/(YLE-YLM+1.E-20)
        X1=0.5*(XLS+XLM)
        Y1=0.5*(YLS+YLM)
        X2=0.5*(XLE+XLM)
        Y2=0.5*(YLE+YLM)
        XCC=(Y1-Y2+C1*X1-C2*X2)/(C1-C2+1.E-20)
        IF(ABS(C1).LT.ABS(C2)) THEN
          YCC=Y1-C1*(XCC-X1)
        ELSE
          YCC=Y2-C2*(XCC-X2)
        ENDIF
C
        RCC=SQRT((XCC-XLS)**2+(YCC-YLS)**2)
      ENDIF
C
      XYL=ABS(FIE-FIS)      
C
C.....CALCULATE COORDINATES OF GRID POINTS ALONG THE LINE
C
      CALL DIVLINE(XYL)
C
C.....ASSIGN LINE POINTS TO GRID POINTS 
C
      CALL SETPT(L,IE,IS,JE,JS)
C
C.....STORE CIRCLE DATA FOR GRID REFINEMENT
C
      NCIR=NCIR+1
      JSCIR(NCIR)=JS
      ISCIR(NCIR)=IS
      JECIR(NCIR)=JE
      IECIR(NCIR)=IE
      RCIR(NCIR)=RCC     
      XCCIR(NCIR)=XCC
      YCCIR(NCIR)=YCC
C
      RETURN
      END
C
C
C############################################################
      SUBROUTINE ARBLINE(L)
C############################################################
C     This routine deals with arbitrary lines which are 
C     defined by specifying coordinates of each point.
C============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'lines3d.ing'
      INCLUDE 'circl3d.ing'
C
C.....READ COORDINATES OF GRID POINTS ALONG THE LINE
C
      DO I=1,NSEG+1
        PRINT*,' ENTER COORD. (X,Y) OF POINT NO.',I,' :  '
        READ(5,*) XPT(I),YPT(I)
      END DO
C
C.....ASSIGN LINE POINTS TO GRID POINTS
C
      CALL SETPT(L,IE,IS,JE,JS)
C
C.....STORE LINE DATA FOR SMOOTHING OF REFINED GRIDS
C
      NARB=NARB+1
      ISARB(NARB)=IS
      JSARB(NARB)=JS
      JEARB(NARB)=JE
      IEARB(NARB)=IE
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE DIVLINE(XYL)
C#########################################################
C     This routine subdivides a line into a specified
C     number of segments and creates coordinates of points
C     along the line.
C=========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'lines3d.ing'
      INCLUDE 'circl3d.ing'
      DIMENSION DL(NXA),FD(NXA)
C
C.....UNIFORM SUBDIVISION (ZERO INPUT FOR BOTH DX1 AND EXP)
C
      IF(DX1.LT.1.E-20.AND.EXP.LT.1.E-20) THEN
        DX1=XYL/REAL(NSEG)
        EXP=1.0
C
C.....SPECIFIED SIZE OF THE FIRST SEGMENT
C
      ELSEIF(DX1.GT.1.E-20) THEN
        CALL EXPAND(XYL)
C
C.....SPECIFIED EXPANSION RATIO
C
      ELSEIF(EXP.GT.1.E-20) THEN
        IF(ABS(EXP-1.0).LT.0.001) THEN
          DX1=XYL/REAL(NSEG)
        ELSE
          DX1=XYL*(1.-EXP)/(1.-EXP**NSEG)
        ENDIF
      ENDIF
C
C.....CALCULATE SIZE OF INTERVALS AND SCALE TO THE RANGE (0 ... 1)
C
      XYLR=1./(XYL+1.E-20)
      DL(1)=DX1
      FD(1)=0.
      SUML=0.
C
      DO I=2,NSEG
        DL(I)=DL(I-1)*EXP
        SUML=SUML+DL(I-1)
        FD(I)=SUML*XYLR
      END DO
      FD(NSEG+1)=1.0 
C
C.....CALCULATE COORDINATES OF GRID POINTS FOR STRAIGHT LINES
C
      IF(LTYP.EQ.1) THEN
        DO I=1,NSEG+1
          XPT(I)=XLS+FD(I)*(XLE-XLS)
          YPT(I)=YLS+FD(I)*(YLE-YLS)
        END DO
C
C.....CALCULATE COORDINATES OF GRID POINTS FOR CIRCLE LINES 
C
      ELSEIF(LTYP.EQ.2) THEN
        FIP=ATAN(1.)/45.
        XPT(1)=XLS
        YPT(1)=YLS
        XPT(NSEG+1)=XLE
        YPT(NSEG+1)=YLE
        DO I=2,NSEG
          ANGLE=(FIS+FD(I)*(FIE-FIS))*FIP
          XPT(I)=XCC+RCC*COS(ANGLE)
          YPT(I)=YCC+RCC*SIN(ANGLE)
        ENDDO
      ENDIF
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE EXPAND(XYL)
C########################################################
C     This routine calculates the expansion factor along
C     a line when the size of the first segment is 
C     specified.
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'lines3d.ing'
      FI(A,B,G,N)=A*G**N-B*G+B-A
C
C.....TOLERANCE, RANGE
C
      EPS=1.E-4
      EMAX=2.
      EMIN=.5
      I=0
C 
C.....CALC. AVERAGE DX AND DETERMINE WHETHER SUBDIVISION IS UNIFORM
C
      AR=XYL/REAL(NSEG)
      IF(ABS(DX1-AR)/AR.LT.0.01) THEN
        EXP=1.0
        DX1=AR
C
C.....NON-UNIFORM DISTRIBUTION, FIND WHETHER EXPANSION OR CONTRACTION
C
      ELSE
        IF(DX1.LT.AR) THEN
          E2=EMAX
          E1=1.0001
        ELSE
          E1=EMIN
          E2=0.9999
        ENDIF
C
C.....CALCULATE EXPANSION RATIO USING INTERVAL HALVING METHOD
C
        FI1=FI(DX1,XYL,E1,NSEG)
        FI2=FI(DX1,XYL,E2,NSEG)
        IF(SIGN(1.,FI1).NE.SIGN(1.,FI2)) THEN
C
C.....ITERATE UNTIL EXP IS FOUND WHICH FITS SPECIFIED DX1 AND XYL
C
   10     I=I+1
          E=0.5*(E1+E2)
          FIP=FI(DX1,XYL,E,NSEG)
          IF(SIGN(1.,FIP).EQ.SIGN(1.,FI2)) THEN
            E2=E
            FI2=FIP
          ELSE
            E1=E
            FI1=FIP
          ENDIF
          IF(ABS(FI2-FI1).GT.EPS.AND.I.LT.200) GO TO 10
C
C.....PRINT MESSAGE (EXP OR OUT OF RANGE)
C
          EXP=E
          PRINT *, '   EXP. FACTOR FOR THIS LINE:  EXP = ',EXP
          PRINT *, '     ',I,'  ITERATIONS PERFORMED '
        ELSE
          PRINT *, '  *** ERROR: EXPANSION FACTOR > 2 OR < 0.5 ***'
          PRINT *, '  I TAKE EXP=1.0; CHANGE DATA FOR THIS LINE?  '
          EXP=1.0
          DX1=AR
        ENDIF
C
      ENDIF
C
      RETURN
      END
C
C
C###########################################################
      SUBROUTINE CALXY(IDD) 
C###########################################################
C     This routine calculates the coordinates of grid points
C     in the interior of the solution domain once the 
C     coordinates of grid points along boundaries are known.
C===========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
      DIMENSION FL(NXA),FR(NXA)
C
C.....OFFSETS AT WEST AND EAST BOUNDARY
C
      IIE=LI(NIM)
      IIW=LI(1)
C
C==================================================================
C.....CALCULATE COORDINATES OF INTERIOR POINTS (STRAIGHT LINES N-S)
C==================================================================
C
      IF(IDD.EQ.0) THEN
C
C.....DISTANCE BETWEEN CORNER POINTS (NORTH - SOUTH)
C
        DLR=1./SQRT((X(IIE+NJM)-X(IIE+1))**2+(Y(IIE+NJM)-Y(IIE+1))**2)
        DLL=1./SQRT((X(IIW+NJM)-X(IIW+1))**2+(Y(IIW+NJM)-Y(IIW+1))**2)
C
C.....DISTRIBUTION FUNCTION ON WEST AND EAST SIDE
C
        DO J=1,NJM
          FL(J)=SQRT((X(IIW+J)-X(IIW+1))**2+(Y(IIW+J)-Y(IIW+1))**2)*DLL
          FR(J)=SQRT((X(IIE+J)-X(IIE+1))**2+(Y(IIE+J)-Y(IIE+1))**2)*DLR
        END DO
C
C.....DISTANCE BETWEEN OPOSITE POINTS ON SOUTH AND NORTH SIDE
C
        RNIM=1./REAL(NIM-1)
        DO I=2,NIM-1
          II=LI(I)
          DX=X(II+NJM)-X(II+1)
          DY=Y(II+NJM)-Y(II+1)
C
C.....DISTRIBUTE POINTS USING INTERPOLATED WEST AND EAST DISTRIBUTIONS
C
          DO J=2,NJM-1
            FAC=(REAL(I-1)*FR(J)+REAL(NIM-I)*FL(J))*RNIM
            X(II+J)=X(II+1)+FAC*DX
            Y(II+J)=Y(II+1)+FAC*DY
          END DO
        END DO
C
C==================================================================
C.....CALCULATE COORDINATES OF INTERIOR POINTS (STRAIGHT LINES E-W)
C==================================================================
C
      ELSEIF(IDD.EQ.1) THEN
C
C.....DISTANCE BETWEEN CORNERS (EAST - WEST)
C
        DLR=1./SQRT((X(IIE+NJM)-X(IIW+NJM))**2+
     *              (Y(IIE+NJM)-Y(IIW+NJM))**2)
        DLL=1./SQRT((X(IIE+1)-X(IIW+1))**2+(Y(IIE+1)-Y(IIW+1))**2)
C
C.....DISTRIBUTION FUNCTION ALONG SOUTH AND NORTH BOUNDARY
C
        DO I=1,NIM
          II=LI(I)
          FL(I)=SQRT((X(II+1)-X(IIW+1))**2+(Y(II+1)-Y(IIW+1))**2)*DLL
          FR(I)=SQRT((X(II+NJM)-X(IIW+NJM))**2+
     *            (Y(II+NJM)-Y(IIW+NJM))**2)*DLR
        END DO
C
C.....DISTANCE BETWEEN OPOSITE POINTS ON EAST AND WEST BOUNDARY
C
        RNJM=1./REAL(NJM-1)
        DO J=2,NJM-1
          DX=X(IIE+J)-X(IIW+J)
          DY=Y(IIE+J)-Y(IIW+J)
C
C.....DISTRIBUTE POINTS USING INTERPOLATED NORTH AND SOUTH DISTRIBUTIONS
C
          DO I=2,NIM-1
            IJ=LI(I)+J
            FAC=(REAL(J-1)*FR(I)+REAL(NJM-J)*FL(I))*RNJM
            X(IJ)=X(IIW+J)+FAC*DX
            Y(IJ)=Y(IIW+J)+FAC*DY
          END DO
        END DO
C
      ENDIF
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE SMOG
C########################################################
C     This routine smooths grid in the interior.
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
C
C.....SMOOTH WEST-EAST LINES
C
      CALL SMOGP(NJ)

C.....SMOOTH SOUTH-NORTH LINES
C
      IND=1
      CALL SMOGP(IND)
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE SMOGP(IND)
C########################################################
C     This routine adjusts coordinates of interior grid
C     points to make the grid smoother. Two neighbor grid
C     points (L and R) of point P are connected and an 
C     auxilliary point is set on this line at a location
C     corresponding to the position of P between L and R.
C     The new grid point is put midway between the old
C     location P and the auxilliary point. The points are
C     moving inwards towards center of curvature.
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'indexg3d.ing'
      DIMENSION XN(NXYA),YN(NXYA)
C
C.....COPY OLD COORDINATES
C
      DO I=2,NIM-1
        DO J=2,NJM-1
          IJ=LI(I)+J
          XN(IJ)=X(IJ)
          YN(IJ)=Y(IJ)
        END DO
      END DO
C
C.....SMOOTH LINES
C
       DO I=2,NIM-1
        DO J=2,NJM-1
          IJ=LI(I)+J
          IJL=IJ-IND
          IJR=IJ+IND
C
C.....CONNECTIONS IJ <--> IJL AND IJ <--> IJR
C
          TL=SQRT((X(IJ)-X(IJL))**2+(Y(IJ)-Y(IJL))**2)
          TR=SQRT((X(IJ)-X(IJR))**2+(Y(IJ)-Y(IJR))**2)
C
C.....Auxilliary point on line IJL - IJR, modified grid node
C
          FL=TL/(TL+TR)
          XP=X(IJL)+FL*(X(IJR)-X(IJL))
          YP=Y(IJL)+FL*(Y(IJR)-Y(IJL))
          XN(IJ)=0.5*(X(IJ)+XP)
          YN(IJ)=0.5*(Y(IJ)+YP)
        END DO
      END DO
C
C.....RESET COORDINATES OF GRID NODES
C
      DO I=2,NIM-1
        DO J=2,NJM-1
          IJ=LI(I)+J
          X(IJ)=XN(IJ)
          Y(IJ)=YN(IJ)
        END DO
      END DO
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE GRIDZ
C########################################################
C     This routine was added by G.Usera (12/Oct/2004) for
C     extension of the grid to 3D ( in z direction ).
C
C     The 3D grid is constructed from the bottom IJ plane
C     extending vertical lines in the Z (K) direction
C     The bottom plane is also assigned a distribution of
C     Z coordinates ( topography )
C     Vertical distribution of CVs is specified for the
C     (I=1,J=1) corner and extended to the rest of the
C     domain.
C     
C     Three steps are performed : 
C     1. Read input, compute vertical CVs distribution
C     2. Read input, compute Z coord. at bottom IJ plane 
C     3. Compute (X,Y,Z) for all nodes extending 1. & 2.
C      
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'lines3d.ing'
C
C.....****************************************************
C.....1. Read input and compute vertical CVs distribution
C.....****************************************************
C
C.....Number of control volumes in K direction
C
      PRINT *,' ENTER NO. OF CVs IN K DIRECTION:  '
      READ(5,*) NKCV
C
C.....Index control and coversion
C
      NK=NKCV+2
      NKM=NK-1
      NIJ=NI*NJ
      NIJK=NI*NJ*NK
      DO K=1,NK
        LK(K)=(K-1)*NIJ
      END DO
C
C.....Lines along vertical edge through SW corner
C.....Begin of Line # 1
C
      L=5
      NCF(L)=0      
      PRINT *,' NO. OF LINES ON VERTICAL EDGE:  '
      READ(5,*) NLINES(L)
      PRINT *,' COORDINATES OF BEGIN OF LINE 1:  '
      READ(5,*) XLS
C
C.....Coord. of line end, for each line
C
      DO LL=1,NLINES(L)
        PRINT *,' COORDINATES OF LINE ',LL,'  END:  '
        READ(5,*) XLE
C
C.....Read line specifications
C
   50   PRINT *,' NUMBER OF SEGMENTS, LINE TYPE, BOUNDARY TYPE:  '
        READ(5,*) NSEG,LTYP
        NCF(L)=NCF(L)+NSEG
        IF(NCF(L).GT.NKCV) THEN
          PRINT *,' TOO MANY SEGMENTS - MORE THAN NKCV !!!  '
          PRINT *,' REDUCE NSEG TO MATCH NKCV AND RE-TYPE !!'
          GO TO 50
        ENDIF
        PRINT *,' SIZE OF SEGMENT AT LINE BEGIN, EXPANSION FACTOR:  '
        READ(5,*) DX1,EXP
C
C.....Force line type to straight line (LTYP=1)
C
        LTYP=1
        YLS=0
        YLE=0
C
C.....Vertical edge made only of straight lines. Compute coord. of
C.....grid points along line. XYL=Length(Line) and call DIVLINE
C
        XYL=SQRT((XLE-XLS)**2)
        CALL DIVLINE(XYL)
C
C.....Assign line points to grid points in SW edge
C
        I=1
        J=1
        KE=NCF(L)+1
        KS=KE-NSEG
        DO K=KS,KE
          IJK=LK(K)+LI(I)+J
          Z(IJK)=XPT(K-KS+1)
        END DO
C
        XLS=XLE
        YLS=YLE
      END DO
C
C.....***************************************************
C.....2. Read input, compute Z coord. at bottom IJ plane 
C.....***************************************************
C
      PRINT *,' NO. OF REGIONS FOR BOTTOM Z COORD. SPECIFICATION:  '
      READ(5,*) NZREGIONS
      DO LL=1,NZREGIONS
        PRINT *,' INDEXES FOR REGION ',LL,'  :  '
        READ(5,*) IS,IE,JS,JE
        READ(5,*) A0,A1,A2,A3,A4,A5,A6
        READ(5,*) B0,B1,B2,B3,B4,B5,B6
C
C.....Compute values of Z within region
C
        DO I=IS,IE
        DO J=JS,JE
          IJB=LK(1)+LI(I)+J
          IJT=LK(NKM)+LI(I)+J
          XX=X(IJB)
          YY=Y(IJT)
          Z(IJB)=A0+A1*XX+A2*YY+A3*XX**2+A4*YY**2+A5*XX**3+A6*YY**3
          Z(IJT)=B0+B1*XX+B2*YY+B3*XX**2+B4*YY**2+B5*XX**3+B6*YY**3
        END DO
        END DO
C
      END DO
C
C.....***************************************
C.....3. Compute (X,Y,Z) for all grid points
C.....***************************************
C
      ZB=Z(LK(1)+LI(1)+1)
      ZT=Z(LK(NKM)+LI(1)+1)
      DO K=1,NKM
        ZK=Z(LK(K)+LI(1)+1)
        FZK=(ZK-ZB)/(ZT-ZB+1.E-20)
        DO I=1,NIM
          DO J=1,NJM
            IJB=LK(1)+LI(I)+J
            IJK=LK(K)+LI(I)+J
            IJT=LK(NKM)+LI(I)+J
            X(IJK)=X(IJB)
            Y(IJK)=Y(IJB)
            Z(IJK)=(1.-FZK)*Z(IJB)+FZK*Z(IJT)
          END DO
        END DO
      END DO
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE READBC
C########################################################
C     This routine was added by G.Usera (12/Oct/2004) for
C     extension of the grid to 3D ( in z direction ).
C
C     It reads the boundary condition types.
C
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'lines3d.ing'
C
      PRINT *,' NO. OF REGIONS FOR BOUNDARY CONDITION SPECIFICATION:  '
      READ(5,*) NBREGIONS
      DO LL=1,NBREGIONS
        PRINT *,' INDEXES FOR REGION ',LL,'  :  '
        READ(5,*) IS,IE,JS,JE,KS,KE
        READ(5,*) LBTYP,LBTAG
C
C.....Assign boundary types...West and East
C
        DO K=KS,KE
        DO J=JS,JE
          KJ=(K-1)*NJ+J
          IF(IS.EQ.IE.AND.IS.EQ.1) THEN
            BTYW(KJ)=LBTYP
            BTAW(KJ)=LBTAG
          ENDIF
          IF(IS.EQ.IE.AND.IS.GT.1) THEN
            BTYE(KJ)=LBTYP
            BTAE(KJ)=LBTAG
          ENDIF
        END DO
        END DO
C
C.....Assign boundary types...South and North
C
        DO K=KS,KE
        DO I=IS,IE
          KI=(K-1)*NI+I
          IF(JS.EQ.JE.AND.JS.EQ.1) THEN
            BTYS(KI)=LBTYP
            BTAS(KI)=LBTAG
          ENDIF
          IF(JS.EQ.JE.AND.JS.GT.1) THEN
            BTYN(KI)=LBTYP
            BTAN(KI)=LBTAG
          ENDIF
        END DO
        END DO
C
C.....Assign boundary types...Bottom and Top
C
        DO I=IS,IE
        DO J=JS,JE
          IJ=(I-1)*NJ+J
          IF(KS.EQ.KE.AND.KS.EQ.1) THEN
            BTYB(IJ)=LBTYP
            BTAB(IJ)=LBTAG
          ENDIF
          IF(KS.EQ.KE.AND.KS.GT.1) THEN
            BTYT(IJ)=LBTYP
            BTAT(IJ)=LBTAG
          ENDIF
        END DO
        END DO
C
      END DO
C
      RETURN
      END
C
C
C########################################################
      SUBROUTINE CALCG
C########################################################
C     This routine calculates grid data for flow solver.
C
C     Modified by G.Usera (12/Oct/2004) to acomodate 3D
C     grid data computations.
C
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'logico3d.ing'
      INCLUDE 'propcell3d.ing'
C
C.....Compute cell volumes in 3D. See 8.6.4
C
      DO K=2,NKM
      DO I=2,NIM
      DO J=2,NJM
        IJK=LK(K)+LI(I)+J
        CALL CALCVOL(IJK,VOL(IJK))
      END DO
      END DO
      END DO
C
C.....Compute node coordinates : Corner (dummy) nodes
C
C.....Bottom-West-South corner
      IJK=LK(1)+LI(1)+1
      XC(IJK)=X(IJK)
      YC(IJK)=Y(IJK)
      ZC(IJK)=Z(IJK)
C
C.....Bottom-West-North corner
      IJK=LK(1)+LI(1)+NJM
      XC(IJK+1)=X(IJK)
      YC(IJK+1)=Y(IJK)
      ZC(IJK+1)=Z(IJK)
C
C.....Bottom-East-South corner
      IJK=LK(1)+LI(NIM)+1
      XC(IJK+NJ)=X(IJK)
      YC(IJK+NJ)=Y(IJK)
      ZC(IJK+NJ)=Z(IJK)
C
C.....Bottom-East-North corner
      IJK=LK(1)+LI(NIM)+NJM
      XC(IJK+NJ+1)=X(IJK)
      YC(IJK+NJ+1)=Y(IJK)
      ZC(IJK+NJ+1)=Z(IJK)
C
C.....Top-West-South corner
      IJK=LK(NKM)+LI(1)+1
      XC(IJK+NIJ)=X(IJK)
      YC(IJK+NIJ)=Y(IJK)
      ZC(IJK+NIJ)=Z(IJK)
C
C.....Top-West-North corner
      IJK=LK(NKM)+LI(1)+NJM
      XC(IJK+NIJ+1)=X(IJK)
      YC(IJK+NIJ+1)=Y(IJK)
      ZC(IJK+NIJ+1)=Z(IJK)
C
C.....Top-East-South corner
      IJK=LK(NKM)+LI(NIM)+1
      XC(IJK+NIJ+NJ)=X(IJK)
      YC(IJK+NIJ+NJ)=Y(IJK)
      ZC(IJK+NIJ+NJ)=Z(IJK)
C
C.....Top-East-North corner
      IJK=LK(NKM)+LI(NIM)+NJM
      XC(IJK+NIJ+NJ+1)=X(IJK)
      YC(IJK+NIJ+NJ+1)=Y(IJK)
      ZC(IJK+NIJ+NJ+1)=Z(IJK)
C
C.....Compute node coordinates : Edge (dummy) nodes
C
      DO K=2,NKM
C.....South-West Edge
        IJKP=LK(K)+LI(1)+1
        IJKB=IJKP
        XC(IJKP)=0.5*(X(IJKB-NIJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NIJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NIJ)+Z(IJKB))
C.....South-East Edge
        IJKP=LK(K)+LI(NI)+1
        IJKB=IJKP-NJ
        XC(IJKP)=0.5*(X(IJKB-NIJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NIJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NIJ)+Z(IJKB))
C.....North-West Edge
        IJKP=LK(K)+LI(1)+NJ
        IJKB=IJKP-1
        XC(IJKP)=0.5*(X(IJKB-NIJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NIJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NIJ)+Z(IJKB))
C.....North-East Edge
        IJKP=LK(K)+LI(NI)+NJ
        IJKB=IJKP-NJ-1
        XC(IJKP)=0.5*(X(IJKB-NIJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NIJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NIJ)+Z(IJKB))
      END DO
C
      DO I=2,NIM
C.....Bottom-South Edge
        IJKP=LK(1)+LI(I)+1
        IJKB=IJKP
        XC(IJKP)=0.5*(X(IJKB-NJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NJ)+Z(IJKB))
C.....Bottom-North Edge
        IJKP=LK(1)+LI(I)+NJ
        IJKB=IJKP-1
        XC(IJKP)=0.5*(X(IJKB-NJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NJ)+Z(IJKB))
C.....Top-South Edge
        IJKP=LK(NK)+LI(I)+1
        IJKB=IJKP-NIJ
        XC(IJKP)=0.5*(X(IJKB-NJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NJ)+Z(IJKB))
C.....Top-North Edge
        IJKP=LK(NK)+LI(I)+NJ
        IJKB=IJKP-NIJ-1
        XC(IJKP)=0.5*(X(IJKB-NJ)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-NJ)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-NJ)+Z(IJKB))
      END DO
C
      DO J=2,NJM
C.....Bottom-West Edge
        IJKP=LK(1)+LI(1)+J
        IJKB=IJKP
        XC(IJKP)=0.5*(X(IJKB-1)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-1)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-1)+Z(IJKB))
C.....Bottom-East Edge
        IJKP=LK(1)+LI(NI)+J
        IJKB=IJKP-NJ
        XC(IJKP)=0.5*(X(IJKB-1)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-1)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-1)+Z(IJKB))
C.....Top-West Edge
        IJKP=LK(NK)+LI(1)+J
        IJKB=IJKP-NIJ
        XC(IJKP)=0.5*(X(IJKB-1)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-1)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-1)+Z(IJKB))
C.....Top-East Edge
        IJKP=LK(NK)+LI(NI)+J
        IJKB=IJKP-NIJ-NJ
        XC(IJKP)=0.5*(X(IJKB-1)+X(IJKB))
        YC(IJKP)=0.5*(Y(IJKB-1)+Y(IJKB))
        ZC(IJKP)=0.5*(Z(IJKB-1)+Z(IJKB))
      END DO
C
C.....Compute node coordinates : Boundary faces
C
C.....East and West Boundaries
      DO K=2,NKM
      DO J=2,NJM
        IJK=LK(K)+LI(NIM)+J
        CALL CALCFACE(IJK,IJK-1,IJK-NIJ-1,IJK-NIJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK+NJ)=XXC
        YC(IJK+NJ)=YYC
        ZC(IJK+NJ)=ZZC
C
        IJK=LK(K)+LI(1)+J
        CALL CALCFACE(IJK,IJK-NIJ,IJK-NIJ-1,IJK-1,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK)=XXC
        YC(IJK)=YYC
        ZC(IJK)=ZZC
      END DO
      END DO
C
C.....North and South Boundaries
      DO K=2,NKM
      DO I=2,NIM
        IJK=LK(K)+LI(I)+NJM
        CALL CALCFACE(IJK,IJK-NIJ,IJK-NIJ-NJ,IJK-NJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK+1)=XXC
        YC(IJK+1)=YYC
        ZC(IJK+1)=ZZC
C
        IJK=LK(K)+LI(I)+1
        CALL CALCFACE(IJK,IJK-NJ,IJK-NIJ-NJ,IJK-NIJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK)=XXC
        YC(IJK)=YYC
        ZC(IJK)=ZZC
      END DO
      END DO
C
C.....Top and Bottom Boundaries
      DO I=2,NIM
      DO J=2,NJM
        IJK=LK(NKM)+LI(I)+J
        CALL CALCFACE(IJK,IJK-NJ,IJK-NJ-1,IJK-1,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK+NIJ)=XXC
        YC(IJK+NIJ)=YYC
        ZC(IJK+NIJ)=ZZC
C
        IJK=LK(1)+LI(I)+J
        CALL CALCFACE(IJK,IJK-1,IJK-NJ-1,IJK-NJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
        XC(IJK)=XXC
        YC(IJK)=YYC
        ZC(IJK)=ZZC
      END DO
      END DO
C
C.....Compute node coordinates : cell centers
C
      DO K=2,NKM
      DO I=2,NIM
      DO J=2,NJM
        IJK=LK(K)+LI(I)+J
C
        XC(IJK)=0.125*(X(IJK)+X(IJK-1)+X(IJK-NJ)+X(IJK-NJ-1)+
     *      X(IJK-NIJ)+X(IJK-NIJ-1)+X(IJK-NIJ-NJ)+X(IJK-NIJ-NJ-1))
C
        YC(IJK)=0.125*(Y(IJK)+Y(IJK-1)+Y(IJK-NJ)+Y(IJK-NJ-1)+
     *      Y(IJK-NIJ)+Y(IJK-NIJ-1)+Y(IJK-NIJ-NJ)+Y(IJK-NIJ-NJ-1))  
C
        ZC(IJK)=0.125*(Z(IJK)+Z(IJK-1)+Z(IJK-NJ)+Z(IJK-NJ-1)+
     *      Z(IJK-NIJ)+Z(IJK-NIJ-1)+Z(IJK-NIJ-NJ)+Z(IJK-NIJ-NJ-1))  
      END DO
      END DO
      END DO
C
C 
C==========================================================     
C.....Compute interpolation factors       
C==========================================================     
C
      DO K=2,NKM
      DO I=2,NIM
      DO J=2,NJM
        IJK=LK(K)+LI(I)+J
C
C.....Interpolation in I-direction : FX = Pe/PE
C
        CALL CALCFACE(IJK,IJK-1,IJK-NIJ-1,IJK-NIJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
C
        DLPE=SQRT((XXC-XC(IJK))**2+(YYC-YC(IJK))**2+(ZZC-ZC(IJK))**2)
        DLEE=SQRT((XXC-XC(IJK+NJ))**2+(YYC-YC(IJK+NJ))**2
     *           +(ZZC-ZC(IJK+NJ))**2)
        FX(IJK)=DLPE/(DLPE+DLEE+1.E-20)
C
C.....Interpolation in J-direction : FY = Pn/PN
C
        CALL CALCFACE(IJK,IJK-NIJ,IJK-NIJ-NJ,IJK-NJ,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
C
        DLPN=SQRT((XXC-XC(IJK))**2+(YYC-YC(IJK))**2+(ZZC-ZC(IJK))**2)
        DLNN=SQRT((XXC-XC(IJK+1))**2+(YYC-YC(IJK+1))**2
     *           +(ZZC-ZC(IJK+1))**2)
        FY(IJK)=DLPN/(DLPN+DLNN+1.E-20)
C
C.....Interpolation in K-direction : FZ = Pt/PT
C
        CALL CALCFACE(IJK,IJK-NJ,IJK-NJ-1,IJK-1,
     *                XXC,YYC,ZZC,XCR,YCR,ZCR)
C
        DLPT=SQRT((XXC-XC(IJK))**2+(YYC-YC(IJK))**2+(ZZC-ZC(IJK))**2)
        DLTT=SQRT((XXC-XC(IJK+NIJ))**2+(YYC-YC(IJK+NIJ))**2
     *           +(ZZC-ZC(IJK+NIJ))**2)
        FZ(IJK)=DLPT/(DLPT+DLTT+1.E-20)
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
      SUBROUTINE CALCVOL(IJK,XVOL)
C########################################################
C     This routine calculates the volume of cell IJK.
C
C     Added by G.Usera (12/Oct/2004) to acomodate 3D
C     grid data computations.
C
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'propcell3d.ing'
C
      XVOL=0.
C
C.....Compute volume as in 8.6.4.
C
C.....East Face
      IJKB=IJK
      CALL CALCFACE(IJKB,IJKB-1,IJKB-NIJ-1,IJKB-NIJ,
     *              XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
C.....West Face
      IJKB=IJK-NJ
      CALL CALCFACE(IJKB,IJKB-NIJ,IJKB-NIJ-1,IJKB-1,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
C.....North Face
      IJKB=IJK
      CALL CALCFACE(IJKB,IJKB-NIJ,IJKB-NIJ-NJ,IJKB-NJ,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
C.....South Face
      IJKB=IJK-1
      CALL CALCFACE(IJKB,IJKB-NJ,IJKB-NIJ-NJ,IJKB-NIJ,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
C.....Top Face
      IJKB=IJK
      CALL CALCFACE(IJKB,IJKB-NJ,IJKB-NJ-1,IJKB-1,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
C.....Bottom Face
      IJKB=IJK-NIJ
      CALL CALCFACE(IJKB,IJKB-1,IJKB-NJ-1,IJKB-NJ,
     *                  XXC,YYC,ZZC,XCR,YCR,ZCR)
      XVOL=XVOL+XXC*XCR
C
      RETURN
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
C     grid data computations.
C
C========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'grid3d.ing'
C
C.....Vectors to vertices 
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
      XR23=DY12*DZ13-DZ12*DY13
      YR23=DZ12*DX13-DX12*DZ13
      ZR23=DX12*DY13-DY12*DX13
C
      XR34=DY13*DZ14-DZ13*DY14
      YR34=DZ13*DX14-DX13*DZ14
      ZR34=DX13*DY14-DY13*DX14
C
C.....Face surface vectors
      XXCR=0.5*(XR23+XR34)
      YYCR=0.5*(YR23+YR34)
      ZZCR=0.5*(ZR23+ZR34)
C
C.....Baricenters of triangles
      DX12=(X(IJK1)+X(IJK2)+X(IJK3))/3
      DY12=(Y(IJK1)+Y(IJK2)+Y(IJK3))/3
      DZ12=(Z(IJK1)+Z(IJK2)+Z(IJK3))/3
C
      DX14=(X(IJK1)+X(IJK3)+X(IJK4))/3
      DY14=(Y(IJK1)+Y(IJK3)+Y(IJK4))/3
      DZ14=(Z(IJK1)+Z(IJK3)+Z(IJK4))/3
C
C.....Area of triangles
      S23=SQRT(XR23**2+YR23**2+ZR23**2)
      S34=SQRT(XR34**2+YR34**2+ZR34**2)
C
C.....Baricenter of face
      XXXC=(DX12*S23+DX14*S34)/(S23+S34+1.E-20)
      YYYC=(DY12*S23+DY14*S34)/(S23+S34+1.E-20)
      ZZZC=(DZ12*S23+DZ14*S34)/(S23+S34+1.E-20)
C
      RETURN
      END
C
C
C############################################################
      SUBROUTINE SETBC
C############################################################
C     This routine collects information about boundary cell
C     faces of the same type.
C============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'bound3d.ing'
C
C.....SEARCH GRID FOR BOUNDARIES OF GIVEN TYPE
C
      NINL=0
      NOUT=0
      NSYM=0
      NWAL=0
      NOC=0
      NWALI=0
      NWALA=0
C
C.....INLET BOUNDARIES
C
      CALL DEFBC(1,NINL,ITAGI,IJI,IJPI,IJI1,IJI2,IJI3,IJI4)
C
C.....OUTLET BOUNDARIES
C
      CALL DEFBC(2,NOUT,ITAGO,IJO,IJPO,IJO1,IJO2,IJO3,IJO4)
C
C.....SYMMETRIY BOUNDARIES
C
      CALL DEFBC(3,NSYM,ITAGS,IJS,IJPS,IJS1,IJS2,IJS3,IJS4)
C
C.....ISOTHERMAL WALLS
C
      CALL DEFBC(4,NWAL,ITAGW,IJW,IJPW,IJW1,IJW2,IJW3,IJW4)
      NWALI=NWAL
C
C.....ADIABATIC WALLS
C
      CALL DEFBC(5,NWAL,ITAGW,IJW,IJPW,IJW1,IJW2,IJW3,IJW4)
      NWALA=NWAL-NWALI
C
C.....INTERFACE BOUNDARIES  ( Intra-Block or Inter-block )
C
      CALL DEFBC(10,NOC,ITAGOC,IJR,IJL,IJOC1,IJOC2,IJOC3,IJOC4)
C
      RETURN
      END
C
C
C############################################################
      SUBROUTINE DEFBC(LT,NB,IBTAG,IJB,IJBP,IJ1,IJ2,IJ3,IJ4)
C############################################################
C     This routine prepares data about boundary conditions
C     as required by the flow solver.
C
C     Modified by G.Usera (12/Oct/2004) for extension to 3D
C
C============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'indexg3d.ing'
      INCLUDE 'bound3d.ing'
      INCLUDE 'lines3d.ing'
C
      DIMENSION IBTAG(50000),IJB(50000),IJBP(50000),
     *          IJ1(50000),IJ2(50000),IJ3(50000),IJ4(50000)
C
C.....COLLECT BOUNDARY CELL FACES OF TYPE 'LT' IN A LIST 
C
C.....West side
      DO K=2,NKM
      DO J=2,NJM
        KJ=(K-1)*NJ+J
        IF(BTYW(KJ).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(K)+LI(1)+J
          IJBP(NB)=IJB(NB)+NJ
          IJ1(NB) =IJB(NB)-1
          IJ2(NB) =IJ1(NB)+1
          IJ3(NB) =IJ2(NB)-NIJ
          IJ4(NB) =IJ3(NB)-1
          IBTAG(NB)=BTAW(KJ)
        ENDIF
      END DO
      END DO
C
C.....East side
      DO K=2,NKM
      DO J=2,NJM
        KJ=(K-1)*NJ+J
        IF(BTYE(KJ).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(K)+LI(NI)+J
          IJBP(NB)=IJB(NB)-NJ
          IJ1(NB) =IJB(NB)-NJ
          IJ2(NB) =IJ1(NB)-1
          IJ3(NB) =IJ2(NB)-NIJ
          IJ4(NB) =IJ3(NB)+1
          IBTAG(NB)=BTAE(KJ)
        ENDIF
      END DO
      END DO
C
C.....South side
      DO K=2,NKM
      DO I=2,NIM
        KI=(K-1)*NI+I
        IF(BTYS(KI).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(K)+LI(I)+1
          IJBP(NB)=IJB(NB)+1
          IJ1(NB) =IJB(NB)
          IJ2(NB) =IJ1(NB)-NJ
          IJ3(NB) =IJ2(NB)-NIJ
          IJ4(NB) =IJ3(NB)+NJ
          IBTAG(NB)=BTAS(KI)
        ENDIF
      END DO
      END DO
C
C.....North side
      DO K=2,NKM
      DO I=2,NIM
        KI=(K-1)*NI+I
        IF(BTYN(KI).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(K)+LI(I)+NJ
          IJBP(NB)=IJB(NB)-1
          IJ1(NB) =IJB(NB)-NJ-1
          IJ2(NB) =IJ1(NB)+NJ
          IJ3(NB) =IJ2(NB)-NIJ
          IJ4(NB) =IJ3(NB)-NJ
          IBTAG(NB)=BTAN(KI)
        ENDIF
      END DO
      END DO
C
C.....Bottom side
      DO I=2,NIM
      DO J=2,NJM
        IJ=(I-1)*NJ+J
        IF(BTYB(IJ).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(1)+LI(I)+J
          IJBP(NB)=IJB(NB)+NIJ
          IJ1(NB) =IJB(NB)-NJ
          IJ2(NB) =IJ1(NB)+NJ
          IJ3(NB) =IJ2(NB)-1
          IJ4(NB) =IJ3(NB)-NJ
          IBTAG(NB)=BTAB(IJ)
        ENDIF
      END DO
      END DO
C
C.....Top side
      DO I=2,NIM
      DO J=2,NJM
        IJ=(I-1)*NJ+J
        IF(BTYT(IJ).EQ.LT) THEN
          NB=NB+1
          IJB(NB) =LK(NK)+LI(I)+J
          IJBP(NB)=IJB(NB)-NIJ
          IJ1(NB) =IJB(NB)-NIJ
          IJ2(NB) =IJ1(NB)-NJ
          IJ3(NB) =IJ2(NB)-1
          IJ4(NB) =IJ3(NB)+NJ
          IBTAG(NB)=BTAT(IJ)
        ENDIF
      END DO
      END DO
C
      RETURN
      END
C
C               
C###########################################################
      SUBROUTINE SODW
C###########################################################
C     This routine calculates components of the unit vector
C     normal to wall boundary faces and area of that face
C     divided by the distance of cell center to the wall.
C
C     Modified by G.Usera (13/Oct/2004) for extension to 3D
C
C===========================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'bound3d.ing'
      INCLUDE 'logico3d.ing'
      INCLUDE 'propcell3d.ing'
C
      DO IW=1,NWAL
        IJB=IJW(IW)
        IJP=IJPW(IW)
        IJ1=IJW1(IW)
        IJ2=IJW2(IW)
        IJ3=IJW3(IW)
        IJ4=IJW4(IW)
C
C.....Compute components of the surface normal vector
C
        CALL CALCFACE(IJ1,IJ2,IJ3,IJ4,XXC,YYC,ZZC,XCR,YCR,ZCR)
        XNW(IW)=XCR
        YNW(IW)=YCR
        ZNW(IW)=ZCR
        AR=SQRT(XCR**2+YCR**2+ZCR**2)
C
C.....Compute face normal distance from face center to cell center
C
        DN=(XC(IJB)-XC(IJP))*XCR+(YC(IJB)-YC(IJP))*YCR+               
     *     (ZC(IJB)-ZC(IJP))*ZCR
C
C.....Cell face area divided by distance to the cell center
C
        SRDW(IW)=(AR**2)/(DN+1.E-20)
C
      END DO
C
      RETURN
      END
C
C
C#############################################################
      SUBROUTINE SODS
C#############################################################
C     This routine calculates components of the unit vector
C     parallel to symmetry boundary faces and area of that 
C     face divided by the distance of cell center to boundary.
C
C     Modified by G.Usera (13/Oct/2004) for extension to 3D
C
C=============================================================
      INCLUDE 'param3d.ing'
      INCLUDE 'grid3d.ing'
      INCLUDE 'bound3d.ing'
      INCLUDE 'logico3d.ing'
      INCLUDE 'propcell3d.ing'
C
      DO IS=1,NSYM
        IJB=IJS(IS)
        IJP=IJPS(IS)
        IJ1=IJS1(IS)
        IJ2=IJS2(IS)
        IJ3=IJS3(IS)
        IJ4=IJS4(IS)
C
C.....Compute components of the surface normal vector
C
        CALL CALCFACE(IJ1,IJ2,IJ3,IJ4,XXC,YYC,ZZC,XCR,YCR,ZCR)
        XNS(IS)=XCR
        YNS(IS)=YCR
        ZNS(IS)=ZCR
        AR=SQRT(XCR**2+YCR**2+ZCR**2)
C
C.....Compute face normal distance from face center to cell center
C
        DN=(XC(IJB)-XC(IJP))*XCR+(YC(IJB)-YC(IJP))*YCR+               
     *     (ZC(IJB)-ZC(IJP))*ZCR
C
C.....Cell face area divided by distance to the cell center
C
        SRDS(IS)=(AR**2)/(DN+1.E-20)
C
      END DO
C
      RETURN
      END
C
C
