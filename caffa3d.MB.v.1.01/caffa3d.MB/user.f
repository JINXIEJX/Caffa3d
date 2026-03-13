C#########################################################
      SUBROUTINE BCIN
C#########################################################
C     This routine sets inlet boundary conditions (which 
C     may also change in time in an unsteady problem; in
C     that case, set the logical variable INIBC to 'true'.)
C     It is called once at the begining of calculations on 
C     each grid level, unles INIBC=.TRUE. forces calls in
C     each time step.
C     This routine includes several options which are most
C     often required and serves the test cases provided with
C     the code; it may require adaptation to the problem
C     being solved, especially regarding velocity or
C     temperature distribution at boundaries.
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
C
C.....SET INDICES, INITIALIZE MOMENTUM AND MASS FLOW RATE
C
      INIBC=.TRUE.
      FLOMOM=0.
      FLOMAS=0.
      FLOWO=0.
      FLOWEN=0.      
C
C.....SET LID VELOCITY
C
      DO IW=1,NWALBKAL
        IJB=IJW(IW)
        IF(ITAGW(IW).EQ.2) THEN
          U(IJB)=ULID
          V(IJB)=0
          W(IJB)=0
        ENDIF
      END DO
C
C.....SET RESIDUAL NORMALISATION FACTORS
C
      DO L=1,NFI
        RNOR(L)=1.
        RESOR(L)=0.0
      END DO
C
      IF(FLOMAS.LT.SMALL) FLOMAS=1.
      IF(FLOMOM.LT.SMALL) FLOMOM=1.
C
C.....These five lines added by G.Usera 04/Feb/2003
C
      FLOMOM=1.
      FLOMAS=1.
      FLOWEN=1.
C
      RNOR(IU) =1./(FLOMOM+SMALL)
      RNOR(IV) =RNOR(IU)
      RNOR(IWW) =RNOR(IU)
      RNOR(IP) =1./(FLOMAS+SMALL)
      RNOR(IEN)=1./(FLOWEN+SMALL)
C
      DO IW=1,NWALBKAL
        IJB=IJW(IW)
        IJP=IJPW(IW)
        ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
C
C.....NORMAL DISTANBE FROM CELL FACE CENTER TO CELL CENTER
C
        DN(IW)=((XC(IJB)-XC(IJP))*XNW(IW)+
     *          (YC(IJB)-XC(IJP))*YNW(IW)+
     *          (ZC(IJB)-ZC(IJP))*ZNW(IW))/(ARE+SMALL)
C
      END DO
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE INITCOND
C#########################################################
C     Routine added by G.Usera 10/Feb/2003.             
C     Special intial conditions.                      
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
C
C
      IJRBBKO=IJRBBK
      IJRPBKO=IJRPBK
      XBCC=XOCC
      YBCC=YOCC
      ZBCC=ZOCC
      XBCR=XOCR
      YBCR=YOCR
      ZBCR=ZOCR
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE SOURCEUVW
C#########################################################
C     Routine added by G.Usera 07/Nov/2004.             
C     Special intial conditions.                      
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'grad3d.inc'
C
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE SOURCEM
C#########################################################
C     Routine added by G.Usera 07/Nov/2004.             
C     Special intial conditions.                      
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'grad3d.inc'
C
C
      RETURN
      END
C
C
C#########################################################
      SUBROUTINE SOURCESC(IFI,FI)
C#########################################################
C     Routine added by G.Usera 07/Nov/2004.             
C     Special intial conditions.                      
C=========================================================
      INCLUDE 'param3d.inc'
      INCLUDE 'partype3d.inc'
      INCLUDE 'parinw3d.inc'
      INCLUDE 'indexc3d.inc'
      INCLUDE 'rcont3d.inc'
      INCLUDE 'geo3d.inc'
      INCLUDE 'var3d.inc'
      INCLUDE 'bound3d.inc'
      INCLUDE 'bcinw3d.inc'
      INCLUDE 'logic3d.inc'
      INCLUDE 'varold3d.inc'
      INCLUDE 'model3d.inc'
      INCLUDE 'propcell3d.inc'
      INCLUDE 'coef3d.inc'
      INCLUDE 'grad3d.inc'
      DIMENSION FI(NXYZA)
C
C
      RETURN
      END
C
C