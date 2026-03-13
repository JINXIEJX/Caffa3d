!=============================================================
! CAFFA3D Global Variables Module
!
! This module consolidates all data previously distributed
! across COMMON blocks and INCLUDE files into a single Fortran 95
! module. All program units should USE this module instead of
! the old INCLUDE/COMMON approach.
!
! Replaces: param3d.inc, partype3d.inc, parinw3d.inc,
!           indexc3d.inc, logic3d.inc, bound3d.inc, bcinw3d.inc,
!           rcont3d.inc, var3d.inc, geo3d.inc, varold3d.inc,
!           charac3d.inc, model3d.inc, grad3d.inc, gradold3d.inc,
!           coef3d.inc, propcell3d.inc
!=============================================================
MODULE caffa3d_module
  IMPLICIT NONE

  !-----------------------------------------------------------
  ! KIND parameters  (from partype3d.inc)
  !-----------------------------------------------------------
  INTEGER, PARAMETER :: IRLKIND = SELECTED_REAL_KIND(P=6,  R=10)
  INTEGER, PARAMETER :: INTKIND = SELECTED_INT_KIND(7)

  !-----------------------------------------------------------
  ! Array-dimension parameters  (from param3d.inc)
  !-----------------------------------------------------------
  INTEGER, PARAMETER :: NBK   =     2
  INTEGER, PARAMETER :: NXA   =    54
  INTEGER, PARAMETER :: NYA   =   104
  INTEGER, PARAMETER :: NZA   =   104
  INTEGER, PARAMETER :: NXYZA = 146016
  INTEGER, PARAMETER :: NIA   =     2
  INTEGER, PARAMETER :: NOA   =     2
  INTEGER, PARAMETER :: NSA   =     2
  INTEGER, PARAMETER :: NWA   = 15001
  INTEGER, PARAMETER :: NOCA  =  2501
  INTEGER, PARAMETER :: NFI   =     6

  !-----------------------------------------------------------
  ! Inner-wall dimension parameters  (from parinw3d.inc)
  !-----------------------------------------------------------
  INTEGER, PARAMETER :: NEWMX = 1024
  INTEGER, PARAMETER :: NNWMX = 1024
  INTEGER, PARAMETER :: NTWMX = 1024

  !-----------------------------------------------------------
  ! Index / control integers  (from indexc3d.inc / ICONTRO)
  !-----------------------------------------------------------
  INTEGER(KIND=INTKIND) :: NI, NJ, NK, NIJ, NIJK, NIM, NJM, NKM
  INTEGER(KIND=INTKIND) :: IST, JST, KST, IJKST

  INTEGER(KIND=INTKIND), DIMENSION(NBK) :: &
      NIBK, NJBK, NKBK, IBK, JBK, KBK, IJKBK, NIJKBK

  INTEGER(KIND=INTKIND) :: &
      NBLKS, NIBKAL, NKBKAL, NIJKBKAL, &
      NINLBKAL, NOUTBKAL, NSYMBKAL, NOCBKAL, NWALBKAL

  INTEGER(KIND=INTKIND), DIMENSION(NZA) :: LKBK, LK
  INTEGER(KIND=INTKIND), DIMENSION(NXA) :: LIBK, LI

  INTEGER(KIND=INTKIND), DIMENSION(NFI) :: NSW
  INTEGER(KIND=INTKIND) :: &
      IU, IV, IWW, IP, IEN, &
      IPR, JPR, KPR, MPR, IJKPR, &
      IMON, JMON, KMON, MMON, IJKMON, &
      LSG, NOTT, ITIM, ITIMS, ITIME, ITSTEP, NPCOR, NIGRAD

  !-----------------------------------------------------------
  ! Logical flags  (from logic3d.inc / LOGIC)
  !-----------------------------------------------------------
  LOGICAL(KIND=4), DIMENSION(NFI) :: LCAL
  LOGICAL(KIND=4) :: &
      LWRITE, LREAD, LTEST, LOUTS, LOUTE, LTIME, &
      LCONT, INIBC, LGRAD

  !-----------------------------------------------------------
  ! Problem title  (from logic3d.inc / TEXT)
  !-----------------------------------------------------------
  CHARACTER(LEN=50) :: TITLE

  !-----------------------------------------------------------
  ! File / case names  (from charac3d.inc / NAMES)
  !-----------------------------------------------------------
  CHARACTER(LEN=10) :: FILIN, FILOUT, FILRES, FILGRD, FILPOS, FILTO, FILBCK
  CHARACTER(LEN=6)  :: NAME, NAMEGRD

  !-----------------------------------------------------------
  ! Boundary-condition integer arrays  (from bound3d.inc / IBOUND)
  !-----------------------------------------------------------
  INTEGER(KIND=INTKIND), DIMENSION(NIA) :: IJI, IJPI, IJI1, IJI2, IJI3, IJI4, ITAGI
  INTEGER(KIND=INTKIND), DIMENSION(NOA) :: IJO, IJPO, IJO1, IJO2, IJO3, IJO4, ITAGO
  INTEGER(KIND=INTKIND), DIMENSION(NSA) :: IJS, IJPS, IJS1, IJS2, IJS3, IJS4, ITAGS
  INTEGER(KIND=INTKIND), DIMENSION(NWA) :: IJW, IJPW, IJW1, IJW2, IJW3, IJW4, ITAGW

  INTEGER(KIND=INTKIND), DIMENSION(NOCA) :: &
      IJLPBK, IJLBBK, IJRPBK, IJRBBK, &
      IJOC1BK, IJOC2BK, IJOC3BK, IJOC4BK, &
      ITAGOCBK, IBLKOCBK, IJRPBKO, IJRBBKO

  INTEGER(KIND=INTKIND), DIMENSION(NBK) :: &
      NINLBK, IIBK, NOUTBK, IOBK, NSYMBK, ISBK, &
      NWALBK, IWBK, NWALABK, IWABK, NWALIBK

  INTEGER(KIND=INTKIND) :: &
      NINL, NOUT, NSYM, NWAL, NWALA, NWALI, &
      IIST, IOST, ISST, IWST, IWAT

  !-----------------------------------------------------------
  ! Boundary-condition real arrays  (from bound3d.inc / RBOUND)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NIA)  :: FMI
  REAL(KIND=IRLKIND), DIMENSION(NOA)  :: FMO
  REAL(KIND=IRLKIND), DIMENSION(NOCA) :: FMOC, FOCBK
  REAL(KIND=IRLKIND), DIMENSION(NSA)  :: SRDS, XNS, YNS, ZNS
  REAL(KIND=IRLKIND), DIMENSION(NWA)  :: SRDW, XNW, YNW, ZNW

  !-----------------------------------------------------------
  ! Inner-wall boundary integers  (from bcinw3d.inc / IBCINW)
  !-----------------------------------------------------------
  INTEGER(KIND=INTKIND), DIMENSION(NEWMX) :: IJEW, IJPEW, IJEW1, IJEW2, IJEW3, IJEW4
  INTEGER(KIND=INTKIND), DIMENSION(NNWMX) :: IJNW, IJPNW, IJNW1, IJNW2, IJNW3, IJNW4
  INTEGER(KIND=INTKIND), DIMENSION(NTWMX) :: IJTW, IJPTW, IJTW1, IJTW2, IJTW3, IJTW4
  INTEGER(KIND=INTKIND) :: NEWA, NNWA, NTWA

  !-----------------------------------------------------------
  ! Inner-wall geometry  (from bcinw3d.inc / RBCINEW,RBCINNW,RBCINTW)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NEWMX) :: XEWC, YEWC, ZEWC, XEWR, YEWR, ZEWR
  REAL(KIND=IRLKIND), DIMENSION(NNWMX) :: XNWC, YNWC, ZNWC, XNWR, YNWR, ZNWR
  REAL(KIND=IRLKIND), DIMENSION(NTWMX) :: XTWC, YTWC, ZTWC, XTWR, YTWR, ZTWR

  !-----------------------------------------------------------
  ! Real control parameters  (from rcont3d.inc / RCONTRO, RBLOCK)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NFI) :: SOR, RESOR, URF, GDS, RNOR, RPR
  REAL(KIND=IRLKIND) :: &
      URFU, URFV, URFW, URFT, SORMAX, SLARGE, ALFA, &
      GREAT, SMALL, ZERO, ONE, &
      DENS, VISC, PRANL, GRAVX, GRAVY, GRAVZ, &
      BETA, TH, TC, TREF, FLOMAS, FLOMOM, &
      UIN, VIN, WIN, PIN, TIN, ULID, USIS, TPER, &
      XDIFBAS, XDBA, XDBB, RXVISC, PII, TITAZ, DTITZ

  REAL(KIND=IRLKIND), DIMENSION(NBK) :: WROTX, WROTY, WROTZ

  !-----------------------------------------------------------
  ! Main flow variables  (from var3d.inc / VAR)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: &
      DEN, U, V, W, VIS, T, P, PP, F1, F2, F3, XDBF

  !-----------------------------------------------------------
  ! Geometry arrays  (from geo3d.inc / GEO)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: &
      X, Y, Z, XC, YC, ZC, FX, FY, FZ, VOL, &
      XEC, YEC, ZEC, XNC, YNC, ZNC, XTC, YTC, ZTC, &
      XER, YER, ZER, XNR, YNR, ZNR, XTR, YTR, ZTR

  REAL(KIND=IRLKIND), DIMENSION(NIA)  :: XIC, YIC, ZIC, XIR, YIR, ZIR
  REAL(KIND=IRLKIND), DIMENSION(NOA)  :: XOC, YOC, ZOC, XUR, YOR, ZOR
  REAL(KIND=IRLKIND), DIMENSION(NOCA) :: &
      XOCC, YOCC, ZOCC, XOCR, YOCR, ZOCR, &
      XBCC, YBCC, ZBCC, XBCR, YBCR, ZBCR

  !-----------------------------------------------------------
  ! Old-time flow variables  (from varold3d.inc / VAROLD, VAROLDSC)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: &
      UO, VO, WO, UOO, VOO, WOO, TO, TOO

  REAL(KIND=IRLKIND) :: TIME, DT, DTR, GAMT

  !-----------------------------------------------------------
  ! Turbulence model variables  (from model3d.inc / VARTUR, RCOTUR, ITURB)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: TE, ED, TEO, EDO, TEOO, EDOO, GEN
  REAL(KIND=IRLKIND), DIMENSION(NWA)   :: DN, YPL, VISW

  REAL(KIND=IRLKIND) :: &
      DCOEF, SIGT, CAPPA, ELOG, &
      TEIN, EDIN, SIGTE, SIGED, &
      CE1, CE2, CMU, CMU25, CMU75, CTRANS, TGEN

  INTEGER(KIND=INTKIND) :: ISMG, ITE, IED, IVIS

  !-----------------------------------------------------------
  ! Gradient arrays  (from grad3d.inc / GRAD)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: &
      DPX, DPY, DPZ, &
      DUX, DUY, DUZ, &
      DVX, DVY, DVZ, &
      DWX, DWY, DWZ

  !-----------------------------------------------------------
  ! Old gradient arrays  (from gradold3d.inc / GROLD)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: DFXO, DFYO, DFZO

  !-----------------------------------------------------------
  ! Equation coefficients  (from coef3d.inc / COEF, COEFINT)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND), DIMENSION(NXYZA) :: &
      AE, AW, AN, AS, AT, AB, SU, SV, SW, AP, APR, RESMON
  REAL(KIND=IRLKIND), DIMENSION(NOCA)  :: AL, AR

  !-----------------------------------------------------------
  ! Face property scalars  (from propcell3d.inc / RFACES)
  !-----------------------------------------------------------
  REAL(KIND=IRLKIND) :: XTP, YTP, ZTP, VNP, VTP, ARE, XNP, YNP, ZNP, VISOL

END MODULE caffa3d_module
