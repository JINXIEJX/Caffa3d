C#########################################################
      PROGRAM GBLOCK
C#########################################################
C     This code assembles block-structured grid, from
C     grid blocks produced by 'grid3dMB.f'.
C     The interfaces must be 'matching' (rather than
C     'non-matching')
C
C     Each block is read and global indexes are calculated.
C
C     Information about the boundary interfaces is collected,
C     and matching interface CVs are found.
C
C     Finally, a master grid file is generated with the 
C     required global information about the grid.
C     This file is used by the flow solver 'caffa3dMB.f'
C     to know how to read each grid block, and to treat
C     interface boundaries. 
C
C     Also a 'param3d.inc' file is produced with appropiate
C     dimensions for the flow solver
C
C               G. Usera, Montevideo/Tarragona, 2004
C               
C               @ Universitat Rovira i Virgili, Catalunia
C                 gabusera@etseq.urv.es
C
C               @ Universidad de la Republica, Uruguay
C                 gusera@fing.edu.uy
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'logico3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'bound3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
      CHARACTER*10 FILIN,FILGRD,FILBCK,NAME*6
C
C.....THIS FLAG KEEPS TRACK OF 'OK' STATUS.
C
      LOK=.TRUE.      
C
C.....DEFINE FILES
C
      PRINT *, ' ENTER PROBLEM NAME (SIX CHARACTERS):  '
      READ(*,'(A6)') NAME
C
      WRITE(FILIN ,'(A6,4H.kin)') NAME
      WRITE(FILBCK,'(A6,4H.bck)') NAME
C
C.....OPEN FILES
C
      OPEN (UNIT=5,FILE=FILIN)
      OPEN (UNIT=8,FILE=FILBCK,FORM='binary')
C
C.....READ NBLOCKS (number of blocks) FROM INPUT FILE
C
      READ(5,*) NBLKS
C
C.....LOOP THROUGH GRID BLOCKS
C
      DO L=1,NBLKS
C
C.....READ FILE NAME FOR THIS BLOCK FROM INPUT FILE
C
        READ(5,'(A6)') NAME
        WRITE( FILGRD,'(A6,4H.grd)') NAME
C
C.....OPEN FILE FOR THIS GRID BLOCK
C
        OPEN (UNIT=4,FILE=FILGRD,FORM='binary')

        REWIND(4)
C
C.....READ NEXT BLOCK
C
        CALL READGRD(L)
        CLOSE(UNIT=4)
C
C.....BUILD INDEXES
C  
        CALL BUILDINDX(L)
C
C.....ACCUMULATE X,Y,X,NOC,IOCS,IJL,IJOC1,IJOC2,IJOC3,IJOC4
C.....FOR GLOBAL INTERFACE SEARCH AND MATCHING
C
        CALL KEEPOCDATA(L)
C
      END DO
C
C.....MATCH MANY-TO-ONE INTERFACES (USER GUIDED)
C
      CALL MATCHGROUP
C
C.....MATCH ONE-TO-ONE INTERFACES (AUTOMATIC)
C
      CALL INTFIND
C
C.....SET SOME MINIMUM DIMENSION TO 1.
C
      NIABK= MAX(NINLBKAL,1)
      NOABK= MAX(NOUTBKAL,1)
      NSABK= MAX(NSYMBKAL,1)
      NWABK= MAX(NWALBKAL,1)
      NOCABK=MAX(NOCBKAL ,1)
C
C.....WRITE MASTER BLOCK-GRID AND 'param3d.inc' FILES
C
      IF(LOK) CALL MASTEROUT(8)
      CLOSE(UNIT=8)
      IF(LOK) CALL PARAMOUT
C
      CLOSE(UNIT=5)     
C
C
      STOP
      END
C
C
C#########################################################
      SUBROUTINE READGRD(L)
C#########################################################
C     This routin reads the next grid block listed 
C     in the input file
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'bound3d.inb'
      INCLUDE 'indexb3d.inb'
C
C.....READ GRID BLOCK DATA
C
      READ(4) NI,NJ,NK,NIJK,NIABK,NOABK,NSABK,NWABK,NOCABK,
     *        NWAISBK,NWAADBK,NINX,NOUX,NSYX,NWAX,NOCX
C
      READ(4) (LI(I),I=1,NI),(LK(K),K=1,NK)
C
      READ(4) (IJI(I)  ,I=1,NINX), (IJPI(I) ,I=1,NINX),
     *        (IJI1(I) ,I=1,NINX), (IJI2(I) ,I=1,NINX),
     *        (IJI3(I) ,I=1,NINX), (IJI4(I) ,I=1,NINX),
     *        (ITAGI(I),I=1,NINX)
      READ(4) (IJO(I)  ,I=1,NOUX), (IJPO(I) ,I=1,NOUX),
     *        (IJO1(I) ,I=1,NOUX), (IJO2(I) ,I=1,NOUX),
     *        (IJO3(I) ,I=1,NOUX), (IJO4(I) ,I=1,NOUX),
     *        (ITAGO(I),I=1,NOUX)
      READ(4) (IJW(I)  ,I=1,NWAX), (IJPW(I) ,I=1,NWAX),
     *        (IJW1(I) ,I=1,NWAX), (IJW2(I) ,I=1,NWAX),
     *        (IJW3(I) ,I=1,NWAX), (IJW4(I) ,I=1,NWAX), 
     *        (ITAGW(I),I=1,NWAX)
      READ(4) (IJS(I)  ,I=1,NSYX), (IJPS(I) ,I=1,NSYX),
     *        (IJS1(I) ,I=1,NSYX), (IJS2(I) ,I=1,NSYX),
     *        (IJS3(I) ,I=1,NSYX), (IJS4(I) ,I=1,NSYX),
     *        (ITAGS(I),I=1,NSYX)
      READ(4) (IJL(I)  ,I=1,NOCX), (IJR(I)  ,I=1,NOCX),
     *        (IJOC1(I),I=1,NOCX), (IJOC2(I),I=1,NOCX),
     *        (IJOC3(I),I=1,NOCX), (IJOC4(I),I=1,NOCX),
     *        (ITAGOC(I),I=1,NOCX)
C
      READ(4) (X(I) ,I=1,NIJK),(Y(I) ,I=1,NIJK),(Z(I) ,I=1,NIJK),
     *        (XC(I),I=1,NIJK),(YC(I),I=1,NIJK),(ZC(I),I=1,NIJK),
     *        (FX(I),I=1,NIJK),(FY(I),I=1,NIJK),(FZ(I),I=1,NIJK),
     *        (VOL(I),I=1,NIJK),
     *        (SRDW(I),I=1,NWAX),
     *        (XNW(I),I=1,NWAX),(YNW(I),I=1,NWAX),(ZNW(I),I=1,NWAX),
     *        (SRDS(I),I=1,NSYX),
     *        (XNS(I),I=1,NSYX),(YNS(I),I=1,NSYX),(ZNS(I),I=1,NSYX),
     *        (FOC(I),I=1,NOCX)
C
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE BUILDINDX(L)
C#########################################################
C     This routine builds the global indexes for dealing
C     with the block structured grid.
C     The order for the indexes is : J,I,K,L where L is
C     the block index.
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'logico3d.inb'
      INCLUDE 'bound3d.inb'
      INCLUDE 'indexb3d.inb'
C
C
C.....COPY DATA FROM CURRENT BLOCK
C
      NIJ=NI*NJ
C
C.....GLOBAL INDEXES TO CVs
C
      IF(L.EQ.1) THEN
        IBK(1)=0
        JBK(1)=0
        KBK(1)=0
        IJKBK(1)=0
      ELSE
        IBK(L)=IBK(L-1)+NIBK(L-1)
        JBK(L)=JBK(L-1)+NJBK(L-1)
        KBK(L)=KBK(L-1)+NKBK(L-1)
        IJKBK(L)=IJKBK(L-1)+NIJKBK(L-1)
      ENDIF
C
      NIBK(L)=NI
      NJBK(L)=NJ
      NKBK(L)=NK
      NIJKBK(L)=NIJK
C
      DO I=1,NI
        LIBK(I+IBK(L))=(I-1)*NJ
      END DO
C
      DO K=1,NK
        LKBK(K+KBK(L))=(K-1)*NIJ+IJKBK(L)
      END DO
C
C.....GLOBAL INDEXES TO BCs ARRAYS
C
      IF (L.EQ.1) THEN
        IIBK(1)=0
        IOBK(1)=0
        IWBK(1)=0
        IWABK(1)=NWAISBK
        ISBK(1)=0
        IOCBK(1)=0
      ELSE
        IIBK(L)=IIBK(L-1)+NINLBK(L-1)
        IOBK(L)=IOBK(L-1)+NOUTBK(L-1)
        IWBK(L)=IWBK(L-1)+NWALBK(L-1)
        IWABK(L)=IWBK(L)+NWAISBK
        ISBK(L)=ISBK(L-1)+NSYMBK(L-1)
        IOCBK(L)=IOCBK(L-1)+NOCBK(L-1)
      ENDIF
C
      NINLBK(L)=NIABK
      NOUTBK(L)=NOABK
      NWALBK(L)=NWABK
      NWALIBK(L)=NWAISBK
      NWALABK(L)=NWAADBK
      NSYMBK(L)=NSABK
      NOCBK(L)=NOCABK
C
C.....TOTAL NUMBER OF EVERYTHING
C
      IF(L.EQ.NBLKS) THEN
        NIBKAL=IBK(L)+NIBK(L)
        NJBKAL=JBK(L)+NJBK(L)
        NKBKAL=KBK(L)+NKBK(L)
        NIJKBKAL=IJKBK(L)+NIJKBK(L)
        NINLBKAL=IIBK(L)+NINLBK(L)
        NOUTBKAL=IOBK(L)+NOUTBK(L)
        NWALBKAL=IWBK(L)+NWALBK(L)
        NSYMBKAL=ISBK(L)+NSYMBK(L)
        NOCBKAL=IOCBK(L)+NOCBK(L)
      ENDIF
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE KEEPOCDATA(L)
C#########################################################
C     For processing the Interface Boundaries we only
C     need to keep for grid blocks : X, Y, Z, XC, YC, ZC
C     and the OC data
C
C     This routine accumulates this arrays into global
C     indexed arrays for later use
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'bound3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
C
C.....COPY X,Y,Z
C
      DO K=1,NK
      DO I=1,NI
      DO J=1,NJ
        IJK=LK(K)+LI(I)+J
        IJKGL=LKBK(K+KBK(L))+LIBK(I+IBK(L))+J
        XGL(IJKGL)=X(IJK)
        YGL(IJKGL)=Y(IJK)
        ZGL(IJKGL)=Z(IJK)
        XCGL(IJKGL)=XC(IJK)
        YCGL(IJKGL)=YC(IJK)
        ZCGL(IJKGL)=ZC(IJK)
      END DO
      END DO
      END DO
C
C.....COPY OC DATA
C
      DO IOC=1,NOCA
        IJLPBM(IOC+IOCBK(L))=IJL(IOC)
        IJLBBM(IOC+IOCBK(L))=IJR(IOC)
        IJOC1BM(IOC+IOCBK(L))=IJOC1(IOC)
        IJOC2BM(IOC+IOCBK(L))=IJOC2(IOC)
        IJOC3BM(IOC+IOCBK(L))=IJOC3(IOC)
        IJOC4BM(IOC+IOCBK(L))=IJOC4(IOC)
        ITAGOCBM(IOC+IOCBK(L))=ITAGOC(IOC)
      END DO
C
C
      RETURN 
      END
C
C
C#########################################################
      SUBROUTINE MATCHGROUP
C#########################################################
C     This routine matches CV faces implicated in
C     many-to-one interface boundaries. User guided
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'logico3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
      COMMON /OCB/ FLAGOC(MXINTF),LNOMATCH,LCOH,LFREE
      LOGICAL FLAGOC,LNOMATCH,LCOH,LFREE
C
C.....INITIALIZE FLAGS IN ALL INTERFACE FACES
C
      DO IOCL=1,NOCBKAL
        FLAGOC(IOCL)=.TRUE.
      END DO
C
C.....SET UP CONTROL FLAGS
C
      LCOH=.TRUE.
      LFREE=.TRUE.
C
C.....INITIALIZE COUNTER FOR MATCHED INTERFACES
C
      NEWOC=0
C
C.....READ DATA FROM INPUT FILE
C
      READ(5,*) NGROUPS
C
      DO N=1,NGROUPS
C
      READ(5,*) M1,IS1,IE1,JS1,JE1,KS1,KE1,DI,DJ,DK
      READ(5,*) M2,IS2,IE2,JS2,JE2,KS2,KE2
C
C.....CHECK COHERENCE
C
      IF(((IE1-IS1+1)/DI).NE.(IE2-IS2+1)) LCOH=.FALSE.
      IF(((JE1-JS1+1)/DJ).NE.(JE2-JS2+1)) LCOH=.FALSE.
      IF(((KE1-KS1+1)/DK).NE.(KE2-KS2+1)) LCOH=.FALSE.
C
      PRINT *,'LCOH',LCOH
C
      KSTM2=KBK(M2)
      ISTM2=IBK(M2)
      KSTM1=KBK(M1)
      ISTM1=IBK(M1)
C
C.....LOOP THROUGH TARGET FACES
C     
      DO K2=KS2,KE2
      DO I2=IS2,IE2
      DO J2=JS2,JE2
C     
        IJB2=LKBK(K2+KSTM2)+LIBK(I2+ISTM2)+J2
        CALL FINDFACE(M2,IJB2,IO2,IJP2,IJ12,IJ22,IJ32,IJ42,ITAG2)
C
        IF(.NOT.FLAGOC(IO2)) LFREE=.FALSE.
        FLAGOC(IO2)=.FALSE.
        KST1=(K2-KS2)*DK+KS1-1
        IST1=(I2-IS2)*DI+IS1-1
        JST1=(J2-JS2)*DJ+JS1-1
C
C.....LOOP THROUGH GROUPED FACES
C
        DO K1=KST1+1,KST1+INT(DK)
        DO I1=IST1+1,IST1+INT(DI)
        DO J1=JST1+1,JST1+INT(DJ)
C
          IJB1=LKBK(K1+KSTM1)+LIBK(I1+ISTM1)+J1
          CALL FINDFACE(M1,IJB1,IO1,IJP1,IJ11,IJ21,IJ31,IJ41,ITAG1)
C
          IF(.NOT.FLAGOC(IO1)) LFREE=.FALSE.
          FLAGOC(IO1)=.FALSE.
          CALL CALCFACE(IJ11,IJ21,IJ31,IJ41,
     *         XCC1,YCC1,ZCC1,XCR1,YCR1,ZCR1)
C
          NEWOC=NEWOC+1
          IF(MOD(NEWOC,1000).EQ.0) PRINT *,'NEWOC',NEWOC
          IJLPBK(NEWOC)=IJP1
          IJRPBK(NEWOC)=IJP2
          IJLBBK(NEWOC)=IJB1
          IJRBBK(NEWOC)=IJB2
          IJOC1BK(NEWOC)=IJ11
          IJOC2BK(NEWOC)=IJ21
          IJOC3BK(NEWOC)=IJ31
          IJOC4BK(NEWOC)=IJ41
C
          DL1=SQRT((XCC1-XCGL(IJP1))**2+
     *             (YCC1-YCGL(IJP1))**2+
     *             (ZCC1-ZCGL(IJP1))**2)
          DL2=SQRT((XCGL(IJP1)-XCGL(IJP2))**2+
     *             (YCGL(IJP1)-YCGL(IJP2))**2+
     *             (ZCGL(IJP1)-ZCGL(IJP2))**2)
C
          FOCBK(NEWOC)=DL1/DL2
          ITAGOCBK(NEWOC)=ITAG1
          IBLKOCBK(NEWOC)=M1
C
        END DO
        END DO
        END DO
C
      END DO
      END DO
      END DO
C
      END DO
C
C.....FINISH THE SETUP OF UNIFIED OC DATA
C
      NOCBKAL=NEWOC
C
C.....WARNING IF SOMETHING WENT WRONG
C
      IF((.NOT.LFREE).OR.(.NOT.LCOH)) THEN
        PRINT *,'WARNING MANY-TO-ONE FAILED'
        PRINT *,LFREE,LCOH
      ENDIF
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE FINDFACE(M,IJB,IO,IJP,IJ1,IJ2,IJ3,IJ4,ITAG)
C#########################################################
C     This routine finds the interface face with given
C     IJB in block M, and retrieves the values of
C     IO,IJP,IJ1,IJ2,IJ3,IJ4,ITAG
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'logico3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
      DO IO=IOCBK(M)+1,IOCBK(M)+NOCBK(M)
        IJBIO=IJLBBM(IO)+IJKBK(M)    
        IF(IJB.EQ.IJBIO) GOTO 100
      END DO
C
  100 CONTINUE
C
      IF(IJB.EQ.IJBIO) THEN
        IJP=IJLPBM(IO) +IJKBK(M)
        IJ1=IJOC1BM(IO)+IJKBK(M)
        IJ2=IJOC2BM(IO)+IJKBK(M)
        IJ3=IJOC3BM(IO)+IJKBK(M)
        IJ4=IJOC4BM(IO)+IJKBK(M)
        ITAG=ITAGOCBM(IO)
      ELSE
        PRINT *,'WARNING FACE NOT FOUND'
      ENDIF
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE INTFIND
C#########################################################
C     This routine matches all CV faces implicated in
C     one-to-one interface boundaries.
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'logico3d.inb'
      INCLUDE 'grid3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
      COMMON /OCB/ FLAGOC(MXINTF),LNOMATCH,LCOH,LFREE
      LOGICAL FLAGOC,LNOMATCH,LCOH,LFREE
C
      EPSREL=1.E-1
      LNOMATCH=.FALSE.
      NEWOC=NOCBKAL
C
C.....LOOP THROUGH ALL INTERFACE FACES
C
      DO LL=1,NBLKS
      DO IOL=IOCBK(LL)+1,IOCBK(LL)+NOCBK(LL)
        IF(FLAGOC(IOL)) THEN
          LNOMATCH=.TRUE.
          FLAGOC(IOL)=.FALSE.
          ERRMIN=999.
          IJPL=IJLPBM(IOL) +IJKBK(LL)
          IJBL=IJLBBM(IOL) +IJKBK(LL)
          IJ1L=IJOC1BM(IOL)+IJKBK(LL)
          IJ2L=IJOC2BM(IOL)+IJKBK(LL)
          IJ3L=IJOC3BM(IOL)+IJKBK(LL)
          IJ4L=IJOC4BM(IOL)+IJKBK(LL)
          CALL CALCFACE(IJ1L,IJ2L,IJ3L,IJ4L,
     *         XCCL,YCCL,ZCCL,XCRL,YCRL,ZCRL)
          XYZL=SQRT(XCRL**2+YCRL**2+ZCRL**2)
C
C.....LOOP SEARCHING FOR A MATCH WITHIN UNPAIRED FACES
C
          DO LR=LL,NBLKS
          DO IOR=IOCBK(LR)+1,IOCBK(LR)+NOCBK(LR)
            IF(FLAGOC(IOR)) THEN
              IJPR=IJLPBM(IOR) +IJKBK(LR)
              IJBR=IJLBBM(IOR) +IJKBK(LR)
              IJ1R=IJOC1BM(IOR)+IJKBK(LR)
              IJ2R=IJOC2BM(IOR)+IJKBK(LR)
              IJ3R=IJOC3BM(IOR)+IJKBK(LR)
              IJ4R=IJOC4BM(IOR)+IJKBK(LR)
              CALL CALCFACE(IJ1R,IJ2R,IJ3R,IJ4R,
     *             XCCR,YCCR,ZCCR,XCRR,YCRR,ZCRR)
              XYZE=SQRT((XCCL-XCCR)**2+(YCCL-YCCR)**2+
     *                  (ZCCL-ZCCR)**2) 
              ERR=XYZE/XYZL
C
C.....CHECK IF THERE IS A MATCH
C
              IF(ERR.LT.EPSREL) THEN
                FLAGOC(IOR)=.FALSE.
                LNOMATCH=.FALSE.
                NEWOC=NEWOC+1
                IJLPBK(NEWOC)=IJPL
                IJRPBK(NEWOC)=IJPR
                IJLBBK(NEWOC)=IJBL
                IJRBBK(NEWOC)=IJBR
                IJOC1BK(NEWOC)=IJ1L
                IJOC2BK(NEWOC)=IJ2L
                IJOC3BK(NEWOC)=IJ3L
                IJOC4BK(NEWOC)=IJ4L
                DL1=SQRT((XCCL-XCGL(IJPL))**2+
     *                   (YCCL-YCGL(IJPL))**2+
     *                   (ZCCL-ZCGL(IJPL))**2)
                DL2=SQRT((XCGL(IJPL)-XCGL(IJPR))**2+
     *                   (YCGL(IJPL)-YCGL(IJPR))**2+
     *                   (ZCGL(IJPL)-ZCGL(IJPR))**2)
                FOCBK(NEWOC)=DL1/DL2
                ITAGOCBK(NEWOC)=ITAGOCBM(IOL)
                IBLKOCBK(NEWOC)=LL
C
C.....SUPPORT FOR SLIDING INTERFACES (NEEDS USER PROGRAMMING!!)
C
                IF(ITAGOCBM(IOL).GT.99) THEN
                  NEWOC=NEWOC+1
                  IJLPBK(NEWOC)=IJPL
                  IJRPBK(NEWOC)=IJPR
                  IJLBBK(NEWOC)=IJBL
                  IJRBBK(NEWOC)=IJBR
                  IJOC1BK(NEWOC)=IJ1L
                  IJOC2BK(NEWOC)=IJ2L
                  IJOC3BK(NEWOC)=IJ3L
                  IJOC4BK(NEWOC)=IJ4L
                  FOCBK(NEWOC)=DL1/DL2
                  ITAGOCBK(NEWOC)=-ITAGOCBM(IOL)
                  IBLKOCBK(NEWOC)=LL
                ENDIF
C
C.....SHORT-CUT THE LOOP IF MATCH FOUND
C
                GOTO 100
              ELSE
                ERRMIN=MIN(ERRMIN,ERR)
              ENDIF
C
C.....CLOSE BACK ALL LOOPs AND IFs
C
            ENDIF
          END DO
          END DO

  100     CONTINUE
C
C.....PRINT WARNING IF MATCH NOT FOUND FOR THIS (IOL) FACE
C
          IF(LNOMATCH) THEN
            PRINT *,' WARNING : INTERFACE PAIR NOT FOUND....'
            PRINT *,' ......FILES WILL NOT BE CREATED.......'
            LOK=.FALSE.
            PRINT *,LL,IOL,NEWOC,IJBL,XCCL,YCCL,ZCCL,
     *              XCRL,YCRL,ZCRL,ERRMIN
          ENDIF
C
        ENDIF
      END DO
      END DO
C
C.....FINISH THE SETUP OF UNIFIED OC DATA
C
      NOCBKAL=NEWOC
C
C
      RETURN 
      END
C
C
C#########################################################
      SUBROUTINE MASTEROUT(IU)
C#########################################################
C     This routine writes out the Master Block Structured
C     grid file.
C
C     This file contains the global index arrays.
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
C
C.....WRITE BLOCK-GRID DATA TO FILE
C
      WRITE(IU) NBLKS,NIBKAL,NJBKAL,NKBKAL,NIJKBKAL,
     *          NINLBKAL,NOUTBKAL,NSYMBKAL,NWALBKAL,
     *          NOCBKAL,NIABK,NOABK,NSABK,NWABK,NOCABK
C
      WRITE(IU) (LIBK(I) ,I=1,NIBKAL),( LKBK(I),I=1,NKBKAL),
     *          (NIBK(I) ,I=1,NBLKS) ,( NJBK(I),I=1,NBLKS),
     *          (NKBK(I) ,I=1,NBLKS) ,(  IBK(I),I=1,NBLKS),
     *          ( JBK(I) ,I=1,NBLKS) ,(  KBK(I),I=1,NBLKS),
     *          (IJKBK(I),I=1,NBLKS),(NIJKBK(I),I=1,NBLKS)
C
      WRITE(IU) (NINLBK(I),I=1,NBLKS),(IIBK(I),I=1,NBLKS),
     *          (NOUTBK(I),I=1,NBLKS),(IOBK(I),I=1,NBLKS),
     *          (NWALBK(I),I=1,NBLKS),(IWBK(I),I=1,NBLKS),
     *          (NSYMBK(I),I=1,NBLKS),(ISBK(I),I=1,NBLKS),
     *          (NWALABK(I),I=1,NBLKS),(IWABK(I),I=1,NBLKS),
     *          (NWALIBK(I),I=1,NBLKS)

C
      WRITE(IU) (IJLPBK(I) ,I=1,NOCABK),(IJLBBK(I) ,I=1,NOCABK),
     *          (IJRPBK(I) ,I=1,NOCABK),(IJRBBK(I) ,I=1,NOCABK),
     *          (IJOC1BK(I),I=1,NOCABK),(IJOC2BK(I),I=1,NOCABK),
     *          (IJOC3BK(I),I=1,NOCABK),(IJOC4BK(I),I=1,NOCABK),
     *          (FOCBK(I)  ,I=1,NOCABK),(ITAGOCBK(I),I=1,NOCABK),
     *          (IBLKOCBK(I),I=1,NOCABK)
C
C
      RETURN 
      END
C
C
C#########################################################
      SUBROUTINE PARAMOUT
C#########################################################
C     This routine writes out the 'param3d.inc' file
C     with appropiate dimensions for the flow solver
C
C=============================================================
      INCLUDE 'param3d.inb'
      INCLUDE 'indexb3d.inb'
      INCLUDE 'gridb3d.inb'
C
C.....ALLOW ONE EXTRA ELEMENT FOR DIMENSIONS OF BC. ARRAYS      
C
      NIABK=NIABK+1
      NOABK=NOABK+1
      NSABK=NSABK+1
      NWABK=NWABK+1
      NOCABK=NOCABK+1
C
C.....OPEN FILE     
C
      OPEN(UNIT=9,FILE='param3d.inc')
      REWIND 9
C
      WRITE(9,99) ' PARAMETER (NBK=  ',NBLKS,    ',NXA= ',NIBKAL,','          
      WRITE(9,99) '*           NYA=  ',NJBKAL,   ',NZA= ',NKBKAL,','          
      WRITE(9,99) '*           NXYZA=',NIJKBKAL, ',NIA= ',NIABK, ','          
      WRITE(9,99) '*           NOA=  ',NOABK,    ',NSA= ',NSABK, ','          
      WRITE(9,99) '*           NWA=  ',NWABK,    ',NOCA=',NOCABK,','          
      WRITE(9,99) '*           NFI=9)'
   99 FORMAT(A23,I7,A7,I7,A1)
C
      CLOSE(UNIT=9)
C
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
      INCLUDE 'param3d.inb'
      INCLUDE 'gridb3d.inb'
C
C.....Vectors to vertices 
      DX12=XGL(IJK2)-XGL(IJK1)
      DY12=YGL(IJK2)-YGL(IJK1)
      DZ12=ZGL(IJK2)-ZGL(IJK1)
C
      DX13=XGL(IJK3)-XGL(IJK1)
      DY13=YGL(IJK3)-YGL(IJK1)
      DZ13=ZGL(IJK3)-ZGL(IJK1)
C
      DX14=XGL(IJK4)-XGL(IJK1)
      DY14=YGL(IJK4)-YGL(IJK1)
      DZ14=ZGL(IJK4)-ZGL(IJK1)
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
      DX12=(XGL(IJK1)+XGL(IJK2)+XGL(IJK3))/3
      DY12=(YGL(IJK1)+YGL(IJK2)+YGL(IJK3))/3
      DZ12=(ZGL(IJK1)+ZGL(IJK2)+ZGL(IJK3))/3
C
      DX14=(XGL(IJK1)+XGL(IJK3)+XGL(IJK4))/3
      DY14=(YGL(IJK1)+YGL(IJK3)+YGL(IJK4))/3
      DZ14=(ZGL(IJK1)+ZGL(IJK3)+ZGL(IJK4))/3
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
