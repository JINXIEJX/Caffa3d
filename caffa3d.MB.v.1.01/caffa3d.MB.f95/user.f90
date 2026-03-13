!#########################################################
  SUBROUTINE BCIN
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     This routine sets inlet boundary conditions (which 
!     may also change in time in an unsteady problem; in
!     that case, set the logical variable INIBC to 'true'.)
!     It is called once at the begining of calculations on 
!     each grid level, unles INIBC=.TRUE. forces calls in
!     each time step.
!     This routine includes several options which are most
!     often required and serves the test cases provided with
!     the code; it may require adaptation to the problem
!     being solved, especially regarding velocity or
!     temperature distribution at boundaries.
!=========================================================
!
!.....SET INDICES, INITIALIZE MOMENTUM AND MASS FLOW RATE
!
  INIBC=.TRUE.
  FLOMOM=0.
  FLOMAS=0.
  FLOWO=0.
  FLOWEN=0.
!
!.....SET LID VELOCITY
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IF(ITAGW(IW).EQ.2) THEN
  U(IJB)=ULID
  V(IJB)=0
  W(IJB)=0
  ENDIF
  END DO
!
!.....SET RESIDUAL NORMALISATION FACTORS
!
  DO L=1,NFI
  RNOR(L)=1.
  RESOR(L)=0.0
  END DO
!
  IF(FLOMAS.LT.SMALL) FLOMAS=1.
  IF(FLOMOM.LT.SMALL) FLOMOM=1.
!
!.....These five lines added by G.Usera 04/Feb/2003
!
  FLOMOM=1.
  FLOMAS=1.
  FLOWEN=1.
!
  RNOR(IU) =1./(FLOMOM+SMALL)
  RNOR(IV) =RNOR(IU)
  RNOR(IWW) =RNOR(IU)
  RNOR(IP) =1./(FLOMAS+SMALL)
  RNOR(IEN)=1./(FLOWEN+SMALL)
!
  DO IW=1,NWALBKAL
  IJB=IJW(IW)
  IJP=IJPW(IW)
  ARE=SQRT(XNW(IW)**2+YNW(IW)**2+ZNW(IW)**2)
!
!.....NORMAL DISTANBE FROM CELL FACE CENTER TO CELL CENTER
!
  DN(IW)=((XC(IJB)-XC(IJP))*XNW(IW)+ (YC(IJB)-XC(IJP))*YNW(IW)+ (ZC(IJB)-ZC(IJP))*ZNW(IW))/(ARE+S  &
      MALL)
!
  END DO
!
  RETURN
END SUBROUTINE BCIN
!
!
!#########################################################
  SUBROUTINE INITCOND
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 10/Feb/2003.             
!     Special intial conditions.                      
!=========================================================
!
!
  IJRBBKO=IJRBBK
  IJRPBKO=IJRPBK
  XBCC=XOCC
  YBCC=YOCC
  ZBCC=ZOCC
  XBCR=XOCR
  YBCR=YOCR
  ZBCR=ZOCR
!
  RETURN
END SUBROUTINE INITCOND
!
!
!#########################################################
  SUBROUTINE SOURCEUVW
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 07/Nov/2004.             
!     Special intial conditions.                      
!=========================================================
!
!
  RETURN
END SUBROUTINE SOURCEUVW
!
!
!#########################################################
  SUBROUTINE SOURCEM
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 07/Nov/2004.             
!     Special intial conditions.                      
!=========================================================
!
!
  RETURN
END SUBROUTINE SOURCEM
!
!
!#########################################################
  SUBROUTINE SOURCESC(IFI,FI)
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 07/Nov/2004.             
!     Special intial conditions.                      
!=========================================================
  DIMENSION FI(NXYZA)
!
!
  RETURN
END SUBROUTINE SOURCESC
!
!
