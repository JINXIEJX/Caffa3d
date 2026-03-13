!#########################################################
  SUBROUTINE INNWALLS
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Oct/2004
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Computes grid data for inner walls treatment
!=========================================================
!
!.....Initialize wall faces counters
!
  NEWA=0
  NNWA=0
  NTWA=0
!
!.....Read from '.cin' number of walls
!
  READ(5,*) NWALLS
!
!.....Loop reading wall specifications and initializing
!
  DO IWALL=1,NWALLS
  READ(5,*) M,IS,IE,JS,JE,KS,KE
  CALL SETIND(M)
!
!.....Initialize KJ Wall Sections ("East Walls")
!
  IF(IS.EQ.IE) THEN
  DO K=KS,KE
  DO J=JS,JE
  NEWA=NEWA+1
  IW=NEWA
  IJEW(IW)=LKBK(K+KST)+LIBK(IS+IST)+J
  IJPEW(IW)= IJEW(IW)-NJ
  IJEW1(IW)= IJEW(IW)-NJ
  IJEW2(IW)=IJEW1(IW)-1
  IJEW3(IW)=IJEW2(IW)-NIJ
  IJEW4(IW)=IJEW3(IW)+1
  CALL CALCFACE(IJEW1(IW),IJEW2(IW),IJEW3(IW),IJEW4(IW), XEWC(IW),YEWC(IW),ZEWC(IW), XEWR(IW),  &
      YEWR(IW),ZEWR(IW))
  END DO
  END DO
  END IF
!
!.....Initialize KI Wall Sections ("North Walls")
!
  IF(JS.EQ.JE) THEN
  DO K=KS,KE
  DO I=IS,IE
  NNWA=NNWA+1
  IW=NNWA
  IJNW(IW)=LKBK(K+KST)+LIBK(I+IST)+JS
  IJPNW(IW)= IJNW(IW)-1
  IJNW1(IW)= IJNW(IW)-NJ-1
  IJNW2(IW)=IJNW1(IW)+NJ
  IJNW3(IW)=IJNW2(IW)-NIJ
  IJNW4(IW)=IJNW3(IW)-NJ
  CALL CALCFACE(IJNW1(IW),IJNW2(IW),IJNW3(IW),IJNW4(IW), XNWC(IW),YNWC(IW),ZNWC(IW), XNWR(IW),  &
      YNWR(IW),ZNWR(IW))
  END DO
  END DO
  END IF
!
!.....Initialize IJ Wall Sections ("Top Walls")
!
  IF(KS.EQ.KE) THEN
  DO I=IS,IE
  DO J=JS,JE
  NTWA=NTWA+1
  IW=NTWA
  IJTW(IW)=LKBK(KS+KST)+LIBK(I+IST)+J
  IJPTW(IW)= IJTW(IW)-NIJ
  IJTW1(IW)= IJTW(IW)-NIJ
  IJTW2(IW)=IJTW1(IW)-NJ
  IJTW3(IW)=IJTW2(IW)-1
  IJTW4(IW)=IJTW3(IW)+NJ
  CALL CALCFACE(IJTW1(IW),IJTW2(IW),IJTW3(IW),IJTW4(IW), XTWC(IW),YTWC(IW),ZTWC(IW), XTWR(IW),  &
      YTWR(IW),ZTWR(IW))
  END DO
  END DO
  END IF
!
  END DO
!
!
  RETURN
END SUBROUTINE INNWALLS
!
!#########################################################
  SUBROUTINE INNWALLFIX
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 02/Oct/2004
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Force values for U,V,P at inner wall nodes
!=========================================================
!
!.....TREATMENT OF EAST WALLS
!
  DO IW=1,NEWA
  IJB=IJEW(IW)
  IJP=IJPEW(IW)
  IJV=IJP-(IJB-IJP)
  IJE=IJB+(IJB-IJP)
!
!.....Force values for U,V,W,F1,F2,F3
!
  F1(IJV)=0
  U(IJP)=0
  V(IJP)=0
  W(IJP)=0
  F1(IJP)=0
  F2(IJP)=0
  F3(IJP)=0
  U(IJB)=0
  V(IJB)=0
  W(IJB)=0
  F1(IJB)=0
  F2(IJB)=0
  F3(IJB)=0
!
!.....Extrapolate pressure, pressure correction,
!.....and temperature to nodes IJP and IJB
!
  P(IJP)=P(IJV)
  PP(IJP)=0
  T(IJP)=T(IJV)
!
  P(IJB)=P(IJE)
  PP(IJB)=0
  T(IJB)=T(IJE)
!
  END DO
!
!
!.....TREATMENT OF NORTH WALLS
!
  DO IW=1,NNWA
  IJB=IJNW(IW)
  IJP=IJPNW(IW)
  IJZ=IJP-(IJB-IJP)
  IJN=IJB+(IJB-IJP)
!
!.....Force values for U,V,W,F1,F2,F3
!
  F2(IJZ)=0
  U(IJP)=0
  V(IJP)=0
  W(IJP)=0
  F1(IJP)=0
  F2(IJP)=0
  F3(IJP)=0
  U(IJB)=0
  V(IJB)=0
  W(IJB)=0
  F1(IJB)=0
  F2(IJB)=0
  F3(IJB)=0
!
!.....Extrapolate pressure, pressure correction,
!.....and temperature to nodes IJP and IJB
!
  P(IJP)=P(IJZ)
  PP(IJP)=0
  T(IJP)=T(IJZ)
!
  P(IJB)=P(IJN)
  PP(IJB)=0
  T(IJB)=T(IJN)
!
  END DO
!
!
!.....TREATMENT OF TOP WALLS
!
  DO IW=1,NTWA
  IJB=IJTW(IW)
  IJP=IJPTW(IW)
  IJZ=IJP-(IJB-IJP)
  IJT=IJB+(IJB-IJP)
!
!.....Force values for U,V,W,F1,F2,F3
!
  F3(IJZ)=0
  U(IJP)=0
  V(IJP)=0
  W(IJP)=0
  F1(IJP)=0
  F2(IJP)=0
  F3(IJP)=0
  U(IJB)=0
  V(IJB)=0
  W(IJB)=0
  F1(IJB)=0
  F2(IJB)=0
  F3(IJB)=0
!
!.....Extrapolate pressure, pressure correction,
!.....and temperature to nodes IJP and IJB
!
  P(IJP)=P(IJZ)
  PP(IJP)=0
  T(IJP)=T(IJZ)
!
  P(IJB)=P(IJT)
  PP(IJB)=0
  T(IJB)=T(IJT)
!
  END DO
!
!
  RETURN
END SUBROUTINE INNWALLFIX
!
!
!#########################################################
  SUBROUTINE INNWALLUVW
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Oct/2004
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to UV equations for
!     inner walls treatment.
!=========================================================
!
!
  GU=GDS(1)
!
!.....TREATMENT OF EAST WALLS
!
  DO IW=1,NEWA
  IJB=IJEW(IW)
  IJP=IJPEW(IW)
  IJV=IJP-(IJB-IJP)
  IJE=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  SU(IJP)=0.
  SV(IJP)=0.
  SW(IJP)=0.
  AW(IJP)=0.
  AE(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  SU(IJB)=0.
  SV(IJB)=0.
  SW(IJB)=0.
  AW(IJB)=0.
  AE(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1.
!
!.....Modify equations for IJE and IJV ( IJW )
!.....Undo Inner EastWard Fluxes Contribution
!
  SUPREM=SU(IJV)
  SVPREM=SV(IJV)
  SWPREM=SW(IJV)
  CALL FLUXUVW(IJV,IJP,XEWC(IJV),YEWC(IJV),ZEWC(IJV), XEWR(IJV),YEWR(IJV),ZEWR(IJV), F1(IJV),CP,  &
      CB,FX(IJV),GU)
  SU(IJV)=2*SUPREM-SU(IJV)
  SV(IJV)=2*SVPREM-SV(IJV)
  SW(IJV)=2*SWPREM-SW(IJV)
  AE(IJV)=0.
!
  SUPREM=SU(IJE)
  SVPREM=SV(IJE)
  SWPREM=SW(IJE)
  CALL FLUXUVW(IJB,IJE,XEWC(IJB),YEWC(IJB),ZEWC(IJB), XEWR(IJB),YEWR(IJB),ZEWR(IJB), F1(IJB),CP,  &
      CB,FX(IJB),GU)
  SU(IJE)=2*SUPREM-SU(IJE)
  SV(IJE)=2*SVPREM-SV(IJE)
  SW(IJE)=2*SWPREM-SW(IJE)
  AW(IJE)=0.
!
  END DO
!
!.....TREATMENT OF NORTH WALLS
!
  DO IW=1,NNWA
  IJB=IJNW(IW)
  IJP=IJPNW(IW)
  IJZ=IJP-(IJB-IJP)
  IJN=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  SU(IJP)=0.
  SV(IJP)=0.
  SW(IJP)=0.
  AW(IJP)=0.
  AE(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  SU(IJB)=0.
  SV(IJB)=0.
  SW(IJB)=0.
  AW(IJB)=0.
  AE(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1
!
!.....Modify equations for IJN and IJZ
!.....Undo Inner NortWard Fluxes Contribution
!
  SUPREM=SU(IJZ)
  SVPREM=SV(IJZ)
  SWPREM=SW(IJZ)
  CALL FLUXUVW(IJZ,IJP,XNWC(IJZ),YNWC(IJZ),ZNWC(IJZ), XNWR(IJZ),YNWR(IJZ),ZNWR(IJZ), F2(IJZ),CP,  &
      CB,FY(IJZ),GU)
  SU(IJZ)=2*SUPREM-SU(IJZ)
  SV(IJZ)=2*SVPREM-SV(IJZ)
  SW(IJZ)=2*SWPREM-SW(IJZ)
  AN(IJZ)=0.
!
  SUPREM=SU(IJN)
  SVPREM=SV(IJN)
  SWPREM=SW(IJN)
  CALL FLUXUVW(IJB,IJN,XNWC(IJB),YNWC(IJB),ZNWC(IJB), XNWR(IJB),YNWR(IJB),ZNWR(IJB), F2(IJB),CP,  &
      CB,FY(IJB),GU)
  SU(IJN)=2*SUPREM-SU(IJN)
  SV(IJN)=2*SVPREM-SV(IJN)
  SW(IJN)=2*SWPREM-SW(IJN)
  AS(IJN)=0.
!
  END DO
!
!.....TREATMENT OF TOP WALLS
!
  DO IW=1,NTWA
  IJB=IJTW(IW)
  IJP=IJPTW(IW)
  IJZ=IJP-(IJB-IJP)
  IJT=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  SU(IJP)=0.
  SV(IJP)=0.
  SW(IJP)=0.
  AW(IJP)=0.
  AE(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  SU(IJB)=0.
  SV(IJB)=0.
  SW(IJB)=0.
  AW(IJB)=0.
  AE(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1
!
!.....Modify equations for IJT and IJZ
!.....Undo Inner NortWard Fluxes Contribution
!
  SUPREM=SU(IJZ)
  SVPREM=SV(IJZ)
  SWPREM=SW(IJZ)
  CALL FLUXUVW(IJZ,IJP,XTWC(IJZ),YTWC(IJZ),ZTWC(IJZ), XTWR(IJZ),YTWR(IJZ),ZTWR(IJZ), F3(IJZ),CP,  &
      CB,FZ(IJZ),GU)
  SU(IJZ)=2*SUPREM-SU(IJZ)
  SV(IJZ)=2*SVPREM-SV(IJZ)
  SW(IJZ)=2*SWPREM-SW(IJZ)
  AT(IJZ)=0.
!
  SUPREM=SU(IJT)
  SVPREM=SV(IJT)
  SWPREM=SW(IJT)
  CALL FLUXUVW(IJB,IJT,XTWC(IJB),YTWC(IJB),ZTWC(IJB), XTWR(IJB),YTWR(IJB),ZTWR(IJB), F3(IJB),CP,  &
      CB,FZ(IJB),GU)
  SU(IJT)=2*SUPREM-SU(IJT)
  SV(IJT)=2*SVPREM-SV(IJT)
  SW(IJT)=2*SWPREM-SW(IJT)
  AB(IJT)=0.
!
  END DO
!
  RETURN
END SUBROUTINE INNWALLUVW
!
!#########################################################
  SUBROUTINE INNWALLPP
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Oct/2004
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to P equation for
!     inner walls treatment.
!=========================================================
!
!
!.....TREATMENT OF EAST WALLS
!
  DO IW=1,NEWA
  IJB=IJEW(IW)
  IJP=IJPEW(IW)
  IJV=IJP-(IJB-IJP)
  IJE=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  AE(IJP)=0.
  AW(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  AE(IJB)=0.
  AW(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1.
!
!.....Modify equations for IJE and IJV   ( IJW )
!
  F1(IJV)=0
  AE(IJV)=0
  F1(IJB)=0
  AW(IJE)=0
!
  END DO
!
!.....TREATMENT OF NORTH WALLS
!
  DO IW=1,NNWA
  IJB=IJNW(IW)
  IJP=IJPNW(IW)
  IJZ=IJP-(IJB-IJP)
  IJN=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  AE(IJP)=0.
  AW(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  AE(IJB)=0.
  AW(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1.
!
!.....Modify equations for IJN and IJZ
!
  F2(IJZ)=0
  AN(IJZ)=0
  F2(IJB)=0
  AS(IJN)=0
!
  END DO
!
!
!.....TREATMENT OF TOP WALLS
!
  DO IW=1,NTWA
  IJB=IJTW(IW)
  IJP=IJPTW(IW)
  IJZ=IJP-(IJB-IJP)
  IJT=IJB+(IJB-IJP)
!
!.....Modify equations for IJP and IJB
!
  AE(IJP)=0.
  AW(IJP)=0.
  AS(IJP)=0.
  AN(IJP)=0.
  AB(IJP)=0.
  AT(IJP)=0.
  AP(IJP)=1.
!
  AE(IJB)=0.
  AW(IJB)=0.
  AS(IJB)=0.
  AN(IJB)=0.
  AB(IJB)=0.
  AT(IJB)=0.
  AP(IJB)=1.
!
!.....Modify equations for IJN and IJZ
!
  F3(IJZ)=0
  AT(IJZ)=0
  F3(IJB)=0
  AB(IJT)=0
!
  END DO
!
  RETURN
END SUBROUTINE INNWALLPP
!
!#########################################################
  SUBROUTINE INNWALLPC
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 02/Feb/2003
!     Modified by G.Usera 02/Oct/2004
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to P corrections for
!     inner walls treatment.
!=========================================================
!
!
  RETURN
END SUBROUTINE INNWALLPC
!
!
!#########################################################
  SUBROUTINE INNWALLTT
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to T equations for
!     inner walls treatment.
!=========================================================
!
!
  RETURN
END SUBROUTINE INNWALLTT
!
!
!#########################################################
  SUBROUTINE INNWALLTE
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to T equations for
!     inner walls treatment.
!=========================================================
!
!
  RETURN
END SUBROUTINE INNWALLTE
!
!
!#########################################################
  SUBROUTINE INNWALLED
  USE caffa3d_module
  IMPLICIT NONE
!#########################################################
!     Routine added by G.Usera 01/Feb/2003
!     Modified by G.Usera 02/Nov/2004 for 3D
!     Modifications to T equations for
!     inner walls treatment.
!=========================================================
!
!
  RETURN
END SUBROUTINE INNWALLED
!
!
