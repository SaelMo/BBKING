      INCLUDE 'radial.f'  ! File included to simplify compilation.
C
C  NB: RADIAL must be compiled first to make global parameters available
C      to other subprograms.
C

C     PROGRAM ELECTRONSCAT
C
C     This program calculates differential cross sections for scattering
C  of electrons and positrons in the screened Coulomb potential of
C  neutral atoms. It uses the partial-wave expansion method, with phase
C  shifts obtained by solving the Schrodinger and the Dirac equations
C  (useful to reveal relativistic and spin effects).
C
C  *********************************************************************
C                       MAIN PROGRAM
C  *********************************************************************
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (PI=3.1415926535897932D0)
C  ****  Input-output.
      PARAMETER (NGT=1200)
      COMMON/ANGLES/TH(NGT),XT(NGT),NTAB
C
C  ****  Angular grid (TH in deg).
C
      TH(1)=0.0D0
      TH(2)=1.0D-4
      I=2
 1    CONTINUE
      I=I+1
      IF(TH(I-1).LT.0.9999D-3) THEN
        TH(I)=TH(I-1)+2.5D-5
      ELSE IF(TH(I-1).LT.0.9999D-2) THEN
        TH(I)=TH(I-1)+2.5D-4
      ELSE IF(TH(I-1).LT.0.9999D-1) THEN
        TH(I)=TH(I-1)+2.5D-3
      ELSE IF(TH(I-1).LT.0.9999D+0) THEN
        TH(I)=TH(I-1)+2.5D-2
      ELSE IF(TH(I-1).LT.0.9999D+1) THEN
        TH(I)=TH(I-1)+1.0D-1
      ELSE IF(TH(I-1).LT.2.4999D+1) THEN
        TH(I)=TH(I-1)+2.5D-1
      ELSE
        TH(I)=TH(I-1)+5.0D-1
      ENDIF
      IF(I.GT.NGT) STOP 'The parameter NGT is too small.'
      IF(TH(I).LT.180.0D0) GO TO 1
      NTAB=I
C
      DO I=1,NTAB
        THR=TH(I)*PI/180.0D0
        XT(I)=SIN(0.5D0*THR)**2
      ENDDO
C
C  ****  Projectile particle.
C
 100  CONTINUE
      WRITE(6,'(/1X,'' Projectile particle (IELEC)?'')')
      WRITE(6,'(5X,''-1=electron,  +1=positron'')')
      READ(5,*) IELEC
      IF(IELEC.NE.1) IELEC=-1
C
C  ****  Scattering potential.
C
      WRITE(6,'(/1X,'' Scattering potential.'')')
      WRITE(6,*)
     1  '   1: Analytical DHFS potential of neutral atoms,'
      WRITE(6,*)
     1  '   2: Thomas-Fermi-Moliere potential,'
      WRITE(6,*)
     1  '   3: Numerical potential read from a file.'
      WRITE(6,*) ' Select one option ...'
      READ(5,*) IPOT
C
      CALL VSCAT(IPOT,IELEC)  ! Defines the scattering potential.
C
C  ****  Kinetic energy.
C
      ELOW=100.0D0
 200  CONTINUE
      WRITE(6,'(/1X,'' Kinetic energy (in eV) ...'')')
      READ(5,*) EV
      IF(EV.LT.0.0D0) GO TO 100
      IF(EV.LT.ELOW) THEN
        WRITE(6,'(A,1P,E14.6,A)')
     1    '  The energy should be larger than ',ELOW,' eV'
        WRITE(6,'(/2X,''Press any key to continue...'')')
        READ(5,*)
        GO TO 200
      ENDIF
      E=EV/HREV  ! Initial energy of the projectile in atomic units.
      WRITE(6,'('' '')')
C
      CALL SPWA0(E,2)
      CALL DPWA0(E,2)
      GO TO 200
C
      END


C  *********************************************************************
C                      SUBROUTINE SPWA0
C  *********************************************************************
      SUBROUTINE SPWA0(E,ISCH)
C
C     This subroutine computes Schrodinger phase shifts, and generates
C  tables of the differential cross section and the scattering amplitude
C  for scattering of electrons and positrons in screened Coulomb
C  potentials such that R*V(R) vanishes when R tends to infinity.
C
C  Input arguments:
C     E ........ kinetic energy of the projectile.
C     ISCH ..... =1: all phase shifts are computed by solving the radial
C                    equation.
C                =2: only phase shifts of selected orders are computed
C                    from the solution of the radial equation, the
C                    others are obtained by lin-log natural cubic spline
C                    interpolation. For high energies, ISCH=2 leads to a
C                    considerable reduction of the calculation time.
C
C  Input (through common /FIELD/):
C     R(I) .... radial grid points (radii in increasing order). The
C               first point in the grid must be the origin, i.e. R(1)=0.
C     RV(I).... R(I) times the potential energy at R=R(I).
C     NP ...... number of input grid points.
C
C  The DCS is tabulated at the angles of the grid defined in common
C  /ANGLES/ with NGT=1200:
C     TH(1:NGT) .... scattering angles (in deg),
C     XT(1:NGT) .... XT(I)=SIN(TH(I)/2)^2,
C     NTAB ......... number of angles in the grid.
C
C  Output (through common /SCSTAB/):
C     ECS ........ total cross section (cm**2).
C     TCS ........ transport cross section (cm**2).
C     DCST(I) .... differential cross section per unit solid angle at
C                    TH(I) (cm**2/sr).
C     ERROR(I) ... estimated relative uncertainty of the computed DCS
C                    value.
C
C  NOTE: The values of ECS and TCS are computed from the DCS table. This
C  may introduce a small error.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-B,D-H,O-Z), COMPLEX*16 (C),
     1   INTEGER*4 (I-N)
      PARAMETER (A0B2=A0B*A0B)
      PARAMETER (PI=3.1415926535897932D0,FOURPI=4.0D0*PI)
C  ****  Input-output.
      PARAMETER (NGT=1200)
      COMMON/ANGLES/TH(NGT),XT(NGT),NTAB
      COMMON/SCSTAB/ECS,TCS,DCST(NGT),SPOL(NGT),ERROR(NGT)
      COMMON/SSAMPT/CF(NGT)
C  ****  Potential table.
      COMMON/FIELD/R(NDIM),RV(NDIM),NP
C  ****  Link with the RADIAL package.
      COMMON/RADWF/RRR(NDIM),P(NDIM),Q(NDIM),NGP,ILAST,IER
C  ****  Phase shifts and partial-wave series coefficients.
      PARAMETER (NDM=25000)
      COMMON/CSPWA1/DP(NDM)
      COMMON/CSPWA2/CFL(NDM),CFM(NDM),NPH,NTR
      DIMENSION XL(NDM),DPI(NDM),YL(NDM),
     1  SA(NDM),SB(NDM),SC(NDM),SD(NDM)
C
      CI=DCMPLX(0.0D0,1.0D0)
      EPS=1.0D-15
      EPSCUT=1.0D-9
      ISCH0=ISCH
      IND=0
C
      WRITE(6,1001) E*HREV
 1001 FORMAT(/2X,'Kinetic energy =',1P,E12.5,' eV',/)
      IF(E.LT.0.0D0) THEN
        WRITE(6,1002)
 1002   FORMAT(//2X,'Negative energy. Stop.')
        STOP 'Negative energy.'
      ENDIF
      RK=SQRT(2.0D0*E)
C
C  ****  Initialization of the RADIAL package.
C
      CALL VINT(R,RV,NP)
      NGP=NP
      DO I=1,NGP
        RRR(I)=R(I)
      ENDDO
C
C  ************  Calculation of phase shifts.
C
      IF(ISCH0.EQ.2.AND.E*HREV.GT.1000.0D0) GO TO 20
C
C  ****  ISCH0=1, all phase shifts are computed by solving the radial
C        equation.
C
      L=0
      CALL SFREE(E,EPS,PHP,0,0)
      IF(IER.NE.0) STOP 'Error in SFREE (1).'
      WRITE(6,1003) L,PHP
 1003 FORMAT(3X,I5,4X,1P,E16.8)
      DP(1)=PHP
C
 10   CONTINUE
      TST=0.0D0
      DO I=2,NDM
        L=I-1
        CALL SFREE(E,EPS,PHP,L,0)
        IF(IER.NE.0) STOP 'Error in SFREE (2).'
        DP(I)=PHP
        NPH=I
        WRITE(6,1003) L,PHP
        TST=MAX(ABS(PHP),ABS(DP(I-1)))
        IF(TST.LT.EPSCUT) GO TO 30
C  ****  When the last phase shift (spin up) differs in more than 20 per
C  cent from the quadratic extrapolation, accumulated roundoff errors
C  may be important and the calculation of phase shifts is discontinued.
        IF(I.GT.500) THEN
          DPEXT=DP(I-3)+3.0D0*(DP(I-1)-DP(I-2))
          DPMAX=MAX(ABS(DP(I-3)),ABS(DP(I-2)),ABS(DP(I-1)),ABS(DP(I)))
          IF(ABS(DP(I)-DPEXT).GT.0.20D0*DPMAX) THEN
            NPH=I-1
            WRITE(6,1004)
 1004 FORMAT(/2X,'WARNING: Possible accumulation of round-off errors.')
            GO TO 30
          ENDIF
        ENDIF
      ENDDO
      WRITE(6,1005) TST
 1005 FORMAT(/2X,'WARNING: TST =',1P,E11.4,'. Check convergence.')
      GO TO 30
C
C  ****  ISCH0=2, only inner phase shifts of orders L in a given grid
C        are computed from the solution of the radial equation. Phase
C        shifts of orders not included in this grid are obtained by
C        lin-log cubic spline interpolation.
C          The adopted grid is: 0(1)100(5)300(10) ...
C
C        This is a somewhat risky procedure, which is based on the
C        observed variation of the calculated phase shifts with L for
C        atomic scattering fields. When a change of sign is found, all
C        the phases are recalculated.
C
 20   CONTINUE
      L=0
      CALL SFREE(E,EPS,PHP,0,0)
      IF(IER.NE.0) STOP 'Error in SFREE (3).'
      WRITE(6,1003) L,PHP
      DP(1)=PHP
C
      LMAX=NDM-1
      IADD=1
      LPP=1
 21   CONTINUE
      L=LPP
      CALL SFREE(E,EPS,PHP,L,0)
      IF(IER.NE.0) STOP 'Error in SFREE (4).'
C
      DP(L+1)=PHP
      WRITE(6,1003) L,PHP
C
      IF(L.GT.95) THEN
        IF(ABS(PHP).LT.EPSCUT) GO TO 22
        IND=IND+1
        XL(IND)=L
        DPI(IND)=PHP
        IF(IND.GT.1) THEN
          S1=SIGN(PI,DPI(IND))
          S0=SIGN(PI,DPI(IND-1))
          IF(S1*S0.LT.0.0D0.AND.L.LT.500) THEN
            IF(ABS(DPI(IND-1)).LT.1.0D-6.AND.L.GT.300) THEN
              IND=IND-1
              L=XL(IND)+0.5D0
              GO TO 22
            ENDIF
            ISCH0=1
            GO TO 10
          ENDIF
C
          IF(L.GT.800.AND.ABS(DPI(IND-1)).LT.1.0D-5) THEN
            I=IND
            DPEXT=DPI(I-3)+3.0D0*(DPI(I-1)-DPI(I-2))
            DPMAX=MAX(ABS(DPI(I-3)),ABS(DPI(I-2)),ABS(DPI(I-1)),
     1            ABS(DPI(I)))
            IF(ABS(DPI(I)-DPEXT).GT.0.20D0*DPMAX) THEN
              IND=I-1
              WRITE(6,1004)
              GO TO 22
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      TST=ABS(PHP)
      IF(TST.LT.EPSCUT.AND.L.GT.3) GO TO 22
      IF(L.GE.LMAX) GO TO 22
C
      IF(L.GT.99) IADD=5
      IF(L.GT.299) IADD=10
      IF(L.GT.599) IADD=20
      IF(L.GT.1199) IADD=50
      IF(L.GT.2999) IADD=100
      IF(L.GT.9999) IADD=250
      LPP=L+IADD
      IF(LPP.GT.LMAX) LPP=LMAX
      GO TO 21
C
C  ****  Check consistency of sparsely tabulated phase shifts.
C        A discontinuity larger than 0.25*PI is considered as
C        a symptom of numerical inconsistencies.
C
 22   CONTINUE
      NPH=L+1
      TST=0.0D0
      DO I=2,IND
        TST=MAX(TST,ABS(DPI(I)-DPI(I-1)))
      ENDDO
      IF(IND.LT.4.OR.IADD.EQ.1) GO TO 30
      IF(TST.GT.0.25D0*PI) THEN
        WRITE(6,1105)
 1105   FORMAT(/2X,'ERROR SPWA0: Directly computed phase shifts show',
     1    ' large discontinuities.')
        STOP 'Phase shifts do not vary continuously with L.'
      ENDIF
C
C  ****  Interpolated phase shifts (lin-log cubic spline).
C
      IF(DPI(IND).GT.0.0D0) THEN
        ITRAN=+1
      ELSE
        ITRAN=-1
      ENDIF
      DO I=1,IND
        YL(I)=LOG(ABS(DPI(I)))
      ENDDO
      CALL SPLINE(XL,YL,SA,SB,SC,SD,0.0D0,0.0D0,IND)
      DO 23 I=2,NPH
        L=I-1
        IF(L.LT.96) GO TO 23
        RL=L
        CALL FINDI(RL,XL,IND,J)
        DP(I)=ITRAN*EXP(SA(J)+RL*(SB(J)+RL*(SC(J)+RL*SD(J))))
 23   CONTINUE
      TST=ABS(DP(NPH))
      IF(TST.GT.10.0D0*EPSCUT) THEN
        WRITE(6,1004)
      ENDIF
C
C  ************  Coefficients in the partial-wave expansion.
C
 30   CONTINUE
      CFACT=1.0D0/(2.0D0*CI*RK)
      CXP=CDEXP(2*CI*DP(1))
      CFL(1)=(CXP-1.0D0)*CFACT
      DO I=2,NPH
        L=I-1
        CXP=CDEXP(2.0D0*CI*DP(I))
        CFL(I)=(2*L+1)*(CXP-1)*CFACT
      ENDDO
C
C  ****  Reduced series method.
C
      NTR=2
      NSH=NPH
      DO I=1,NSH
        CFM(I)=CFL(I)
      ENDDO
      DO ITR=1,NTR
        NSH=NSH-1
        CFC=0.0D0
        CFP=CFM(1)
        DO I=1,NSH
          L=I-1
          CFA=CFC
          CFC=CFP
          CFP=CFM(I+1)
          CFM(I)=CFC-CFP*(L+1)/(L+L+3.0D0)-CFA*L/(L+L-1.0D0)
        ENDDO
      ENDDO
C
C  ****  Scattering amplitudes and DCS.
C
      DO I=1,NTAB
        THR=TH(I)*PI/180.0D0
        XT(I)=(1.0D0-COS(THR))/2.0D0
        CALL SPWA(THR,CF(I),DCS,ERR)
        DCST(I)=DCS
        ERROR(I)=MAX(ERR,1.0D-7)
        SPOL(I)=0.0D0
      ENDDO
C
C  ************  Total and momentum transfer cross sections.
C                Convergence test.
C
      TST1=0.0D0
      TST2=0.0D0
      ECS=CFL(1)*DCONJG(CFL(1))
      TCS=0.0D0
      ECSO=ECS
      TCSO=TCS
      DO I=2,NPH
        L=I-1
        DECS=CFL(I)*DCONJG(CFL(I))/(L+L+1.0D0)
        ECS=ECS+DECS
        DTCS=L*SIN(DP(I)-DP(L))**2
        TCS=TCS+DTCS
C  *** Convergence test.
        IF(MOD(L,5).EQ.0) THEN
          TST1=ABS(ECS-ECSO)/(ABS(ECS)+1.0D-35)
          TST2=ABS(TCS-TCSO)/(ABS(TCS)+1.0D-35)
          ECSO=ECS
          TCSO=TCS
        ENDIF
      ENDDO
      TST=MAX(TST1,TST2)
      IF(TST.GT.1.0D-5.AND.NPH.GT.40) THEN
        WRITE(6,1005) TST
      ENDIF
      ECSA=FOURPI*ECS*A0B2
      TCSA=TCS*(FOURPI/RK**2)*A0B2
C
C  ****  The ECS and TCS are evaluated from the DCS table.
C
      CALL SPLINE(XT,DCST,SA,SB,SC,SD,0.0D0,0.0D0,NTAB)
      ECS=FOURPI*SPLINT(XT,SA,SB,SC,SD,0.0D0,1.0D0,NTAB,0)
      TCS=2.0D0*FOURPI*SPLINT(XT,SA,SB,SC,SD,0.0D0,1.0D0,NTAB,1)
      RDIF1=ABS(ECSA-ECS)/(DABS(ECS)+1.0D-35)
      WRITE(6,1010) ECSA,ECS,RDIF1
 1010 FORMAT(/1X,'# Total elastic cross section =',1P,E13.6,' cm**2',
     1       /1X,'#              from DCS table =',E13.6,
     2       '  (rel. dif. =',E9.2,')',/1X,'#')
      RDIF2=ABS(TCSA-TCS)/(ABS(TCS)+1.0D-35)
      WRITE(6,1011) TCSA,TCS,RDIF2
 1011 FORMAT(1X,'#     Transport cross section =',1P,E13.6,' cm**2',
     1       /1X,'#              from DCS table =',E13.6,
     2       '  (rel. dif. =',E9.2,')',/1X,'#')
      TST=MAX(RDIF1,RDIF2)
      IF(TST.GT.2.0D-3) THEN
        WRITE(6,1013)
      ENDIF
 1013 FORMAT(/1X,'# WARNING: Relative differences are too large.',
     1       /11X,'The dcs table is not consistent.')
C
C  ****  Print tables.
C
      OPEN(33,FILE='spwa.dat')
      WRITE(33,2101)
 2101 FORMAT(2X,'**** Schrodinger partial-wave analysis (SPWA0) ',
     1  12('*'))
      WRITE(33,2102) E*HREV
 2102 FORMAT(/2X,'Kinetic energy =',1P,E12.5,' eV')
      WRITE(33,2103)
 2103 FORMAT(/6X,'L',11X,'Phase',/2X,27('-'))
C
      IF(ISCH0.EQ.2) THEN
        DO I=1,MIN(96,NPH)
          WRITE(33,2104) I-1,DP(I)
        ENDDO
        IF(IND.GT.0) THEN
          DO I=1,IND
            L=XL(I)+0.55D0
            WRITE(33,2104) L,DPI(I)
          ENDDO
        ENDIF
      ELSE
        DO I=1,NPH
          WRITE(33,2104) I-1,DP(I)
        ENDDO
      ENDIF
 2104 FORMAT(3X,I5,4X,1P,E16.8)
C  ****  Scattering amplitudes and DCS.
      WRITE(33,2105)
 2105 FORMAT(//2X,'*** Scattering amplitude and different',
     1  'ial cross section ***')
      WRITE(33,2106)
 2106 FORMAT(/4X,'Angle',8X,'DCS',8X,'Scattering amplitude',
     1  4X,'Error',/4X,'(deg)',4X,
     2  '(cm**2/sr)',12X,'(cm)',/2X,58('-'))
      DO I=1,NTAB
        WRITE(33,2107) TH(I),DCST(I),CF(I),ERROR(I)
 2107   FORMAT(1X,1P,E10.3,E13.5,2X,'(',E10.3,',',
     1    E10.3,')',E10.2)
      ENDDO
      WRITE(33,2108)
 2108 FORMAT(/2X,'**** SPWA0 ended ',42('*')/)
      CLOSE(33)
C
      OPEN(33,FILE='sdcs.dat')
      WRITE(33,2201)
 2201 FORMAT(1X,'# **** Schrodinger partial-wave analysis (SPWA0) ',
     1  20('*'))
      WRITE(33,'(1X,''#'')')
      WRITE(33,2202) E*HREV
 2202 FORMAT(1X,'# Kinetic energy =',1P,E12.5,' eV')
      WRITE(33,'(1X,''#'')')
      WRITE(33,'(1X,''#'')')
      WRITE(33,'(1X,''# Differential cross section:'',15X,
     1  ''MU=(1-COS(THETA))/2'')')
      WRITE(33,'(1X,''#'',/1X,''#  THETA'',8X,''MU'',10X,''DCS'',
     1  10X,''DCS'',/1X,''#  (deg)'',
     2  17X,''(cm**2/sr)'',3X,''(a0**2/sr)'',/1X,''#'',49(''-''))')
      DO I=1,NTAB
        ERRM=MAX(ERRM,ERROR(I))
        WRITE(33,2203) TH(I),XT(I),DCST(I),DCST(I)/A0B2
 2203   FORMAT(1X,1P,E10.3,E13.5,3E13.5,E9.1)
      ENDDO
      WRITE(33,1010) ECSA,ECS,RDIF1
      WRITE(33,1011) TCSA,TCS,RDIF2
      WRITE(33,2201)
      CLOSE(33)
C
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE SPWA
C  *********************************************************************
      SUBROUTINE SPWA(TH,CF,DCS,ERR)
C
C    This subroutine gives various elastic-scattering functions at the
C  scattering angle TH (in radians) computed from the Schrodinger phase
C  shifts.
C  It should be previously initialized by calling subroutine SPWA0.
C
C  Input argument:
C     TH ....... scattering angle (in rad)
C
C  Output arguments:
C     CF ....... scattering amplitude (cm).
C     DCS ...... differential cross section per unit solid angle at TH,
C                in cm**2/sr.
C     ERR ...... relative uncertainty of CF.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-B,D-H,O-Z),COMPLEX*16 (C),
     1   INTEGER*4 (I-N)
      LOGICAL LRED
      PARAMETER (TOL=5.0D-8)
C  ****  Phase shifts and partial-wave series coefficients.
      PARAMETER (NDM=25000)
      COMMON/CSPWA2/CFL(NDM),CFM(NDM),NPH,NTR
C
      X=COS(TH)
      RMU=SIN(0.5D0*TH)**2
      IF(RMU.LT.7.6D-5.OR.NPH.LT.200) THEN
        LRED=.FALSE.
        FACT=1.0D0
        NTERMS=NPH
      ELSE
        LRED=.TRUE.
        FACT=1.0D0/(2.0D0*RMU)**NTR
        NTERMS=NPH-NTR
      ENDIF
      TST=1.0D6
C
C  ****  Scattering amplitude.
C
      P2=1.0D0
      P3=X
      IF(LRED) THEN
        CF=CFM(1)*P2+CFM(2)*P3
      ELSE
        CF=CFL(1)*P2+CFL(2)*P3
      ENDIF
      CFO=CF
      IF(NTERMS.GT.2) THEN
        DO I=3,NTERMS
          L=I-1
          P1=P2
          P2=P3
          P3=((L+L-1)*X*P2-(L-1)*P1)/DBLE(L)
          IF(LRED) THEN
            CF=CF+CFM(I)*P3
          ELSE
            CF=CF+CFL(I)*P3
          ENDIF
C  ****  Convergence test.
          IF(MOD(L,3).EQ.0) THEN
            TST=CDABS(CF-CFO)/MAX(CDABS(CF),1.0D-45)
            IF(TST.LT.TOL.AND.L.GT.200) GO TO 1
            CFO=CF
          ENDIF
        ENDDO
      ELSE
        TST=0.0D0
      ENDIF
 1    CONTINUE
      CF=CF*FACT*A0B
C
      DCS=CDABS(CF)**2
      ERR=TST
      IF(ERR.GT.0.10D0) THEN
        CF=0.0D0
        ERR=1.0D0
        DCS=1.0D-45
        RETURN
      ENDIF
      RETURN
      END


C  *********************************************************************
C                      SUBROUTINE DPWA0
C  *********************************************************************
      SUBROUTINE DPWA0(E,ISCH)
C
C     This subroutine computes Dirac phase shifts, and generates tables
C  of the differential cross section and the scattering amplitudes for
C  scattering of electrons and positrons in screened Coulomb potentials.
C
C  Input arguments:
C     E ........ kinetic energy of the projectile.
C     ISCH ..... =1: all phase shifts are computed by solving the radial
C                    equation.
C                =2: only phase shifts of selected orders are computed
C                    from the solution of the radial equation, the
C                    others are obtained by lin-log natural cubic spline
C                    interpolation. For high energies, ISCH=2 leads to a
C                    considerable reduction of the calculation time.
C
C  Input (through common /FIELD/):
C     R(I) .... radial grid points (radii in increasing order). The
C               first point in the grid must be the origin, i.e. R(1)=0.
C     RV(I).... R(I) times the potential energy at R=R(I).
C     NP ...... number of input grid points.
C
C  The DCS is tabulated at the angles of the grid defined in common
C  /ANGLES/ with NGT=1200:
C     TH(1:NGT) .... scattering angles (in deg),
C     XT(1:NGT) .... XT(I)=SIN(TH(I)/2)^2,
C     NTAB ......... number of angles in the grid.
C
C  Output (through common /DCSTAB/):
C     ECS ........ total cross section (cm**2).
C     TCS ........ transport cross section (cm**2).
C     DCST(I) .... differential cross section per unit solid angle at
C                    TH(I) (cm**2/sr).
C     SPOL(I) .... Sherman spin-polarization function at TH(I).
C     ERROR(I) ... estimated relative uncertainty of the computed DCS
C                    value.
C
C  NOTE: The values of ECS and TCS are computed from the DCS table. This
C  may introduce a small error.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-B,D-H,O-Z), COMPLEX*16 (C),
     1   INTEGER*4 (I-N)
      PARAMETER (A0B2=A0B*A0B)
      PARAMETER (PI=3.1415926535897932D0,FOURPI=4.0D0*PI)
C  ****  Input-output.
      PARAMETER (NGT=1200)
      COMMON/ANGLES/TH(NGT),XT(NGT),NTAB
      COMMON/DCSTAB/ECS,TCS,DCST(NGT),SPOL(NGT),ERROR(NGT)
      COMMON/DSAMPT/CF(NGT),CG(NGT)
C  ****  Potential table.
      COMMON/FIELD/R(NDIM),RV(NDIM),NP
C  ****  Link with the RADIAL package.
      COMMON/RADWF/RRR(NDIM),P(NDIM),Q(NDIM),NGP,ILAST,IER
C  ****  Phase shifts and partial-wave series coefficients.
      PARAMETER (NDM=25000)
      COMMON/CDPWA1/DP(NDM),DM(NDM)
      COMMON/CDPWA2/CFL(NDM),CGL(NDM),CFM(NDM),CGM(NDM),NPH,NTR
      DIMENSION XL(NDM),DPI(NDM),DMI(NDM),YL(NDM),
     1  SA(NDM),SB(NDM),SC(NDM),SD(NDM)
C
      CI=DCMPLX(0.0D0,1.0D0)
      EPS=1.0D-15
      EPSCUT=1.0D-9
      ISCH0=ISCH
      IND=0
C
      WRITE(6,1001) E*HREV
 1001 FORMAT(/2X,'Kinetic energy =',1P,E12.5,' eV',/)
      IF(E.LT.0.0D0) THEN
        WRITE(6,1002)
 1002   FORMAT(//2X,'Negative energy. Stop.')
        STOP 'Negative energy.'
      ENDIF
      RK=SQRT(E*(E+2.0D0*SL*SL))/SL
C
C  ****  Initialization of the RADIAL package.
C
      CALL VINT(R,RV,NP)
      NGP=NP
      DO I=1,NGP
        RRR(I)=R(I)
      ENDDO
C
C  ************  Calculation of phase shifts.
C
      IF(ISCH0.EQ.2.AND.E*HREV.GT.1000.0D0) GO TO 20
C
C  ****  ISCH0=1, all phase shifts are computed by solving the radial
C        equation.
C
      L=0
      CALL DFREE(E,EPS,PHP,-1,0)
      IF(IER.NE.0) STOP 'Error in DFREE (1).'
      PHM=0.0D0
      WRITE(6,1003) L,PHP,PHM
 1003 FORMAT(3X,I5,4X,1P,E16.8,4X,E16.8)
      DP(1)=PHP
      DM(1)=0.0D0
C
 10   CONTINUE
      TST=0.0D0
      DO I=2,NDM
        L=I-1
        CALL DFREE(E,EPS,PHP,-L-1,0)
        IF(IER.NE.0) STOP 'Error in DFREE (2).'
        CALL DFREE(E,EPS,PHM,L,0)
        IF(IER.NE.0) STOP 'Error in DFREE (3).'
        DP(I)=PHP
        DM(I)=PHM
        NPH=I
        WRITE(6,1003) L,PHP,PHM
        TST=MAX(ABS(PHP),ABS(PHM),ABS(DP(I-1)),ABS(DM(I-1)))
        IF(TST.LT.EPSCUT) GO TO 30
C  ****  When the last phase shift (spin up) differs in more than 20 per
C  cent from the quadratic extrapolation, accumulated roundoff errors
C  may be important and the calculation of phase shifts is discontinued.
        IF(I.GT.500) THEN
          DPEXT=DP(I-3)+3.0D0*(DP(I-1)-DP(I-2))
          DPMAX=MAX(ABS(DP(I-3)),ABS(DP(I-2)),ABS(DP(I-1)),ABS(DP(I)))
          IF(ABS(DP(I)-DPEXT).GT.0.20D0*DPMAX) THEN
            NPH=I-1
            WRITE(6,1004)
 1004 FORMAT(/2X,'WARNING: Possible accumulation of round-off errors.')
            GO TO 30
          ENDIF
        ENDIF
      ENDDO
      WRITE(6,1005) TST
 1005 FORMAT(/2X,'WARNING: TST =',1P,E11.4,'. Check convergence.')
      GO TO 30
C
C  ****  ISCH0=2, only inner phase shifts of orders L in a given grid
C        are computed from the solution of the radial equation. Phase
C        shifts of orders not included in this grid are obtained by
C        lin-log cubic spline interpolation.
C          The adopted grid is: 0(1)100(5)300(10) ...
C
C        This is a somewhat risky procedure, which is based on the
C        observed variation of the calculated phase shifts with L for
C        atomic scattering fields. When a change of sign is found, all
C        the phases are recalculated.
C
 20   CONTINUE
      L=0
      CALL DFREE(E,EPS,PHP,-1,0)
      IF(IER.NE.0) STOP 'Error in DFREE (4).'
      WRITE(6,1003) L,PHP,PHM
      DP(1)=PHP
      DM(1)=0.0D0
C
      LMAX=NDM-1
      IADD=1
      LPP=1
 21   CONTINUE
      L=LPP
      CALL DFREE(E,EPS,PHP,-L-1,0)
      IF(IER.NE.0) STOP 'Error in DFREE (5).'
      CALL DFREE(E,EPS,PHM,L,0)
      IF(IER.NE.0) STOP 'Error in DFREE (6).'
C
      DP(L+1)=PHP
      DM(L+1)=PHM
      WRITE(6,1003) L,PHP,PHM
C
      IF(L.GT.95) THEN
        IF(MAX(ABS(PHP),ABS(PHM)).LT.EPSCUT) GO TO 22
        IND=IND+1
        XL(IND)=L
        DPI(IND)=PHP
        DMI(IND)=PHM
        IF(IND.GT.1) THEN
          S1=SIGN(PI,DPI(IND))
          S0=SIGN(PI,DPI(IND-1))
          IF(S1*S0.LT.0.0D0.AND.L.LT.500) THEN
            IF(ABS(DPI(IND-1)).LT.1.0D-6.AND.L.GT.300) THEN
              IND=IND-1
              L=XL(IND)+0.5D0
              GO TO 22
            ENDIF
            ISCH0=1
            GO TO 10
          ENDIF
          S1=SIGN(PI,DMI(IND))
          S0=SIGN(PI,DMI(IND-1))
          IF(S1*S0.LT.0.0D0.AND.L.LT.500) THEN
            IF(ABS(DMI(IND-1)).LT.1.0D-6.AND.L.GT.300) THEN
              IND=IND-1
              L=XL(IND)+0.5D0
              GO TO 22
            ENDIF
            ISCH0=1
            GO TO 10
          ENDIF
C
          IF(L.GT.800.AND.ABS(DPI(IND-1)).LT.1.0D-5) THEN
            I=IND
            DPEXT=DPI(I-3)+3.0D0*(DPI(I-1)-DPI(I-2))
            DPMAX=MAX(ABS(DPI(I-3)),ABS(DPI(I-2)),ABS(DPI(I-1)),
     1            ABS(DPI(I)))
            IF(ABS(DPI(I)-DPEXT).GT.0.20D0*DPMAX) THEN
              IND=I-1
              WRITE(6,1004)
              GO TO 22
            ENDIF
            DMEXT=DMI(I-3)+3.0D0*(DMI(I-1)-DMI(I-2))
            DMMAX=MAX(ABS(DMI(I-3)),ABS(DMI(I-2)),ABS(DMI(I-1)),
     1            ABS(DMI(I)))
            IF(ABS(DMI(I)-DMEXT).GT.0.20D0*DMMAX) THEN
              IND=I-1
              WRITE(6,1004)
              GO TO 22
            ENDIF
          ENDIF
        ENDIF
      ENDIF
      TST=MAX(ABS(PHP),DABS(PHM))
      IF(TST.LT.EPSCUT.AND.L.GT.3) GO TO 22
      IF(L.GE.LMAX) GO TO 22
C
      IF(L.GT.99) IADD=5
      IF(L.GT.299) IADD=10
      IF(L.GT.599) IADD=20
      IF(L.GT.1199) IADD=50
      IF(L.GT.2999) IADD=100
      IF(L.GT.9999) IADD=250
      LPP=L+IADD
      IF(LPP.GT.LMAX) LPP=LMAX
      GO TO 21
C
C  ****  Check consistency of sparsely tabulated phase shifts.
C        A discontinuity larger than 0.25*PI is considered as
C        a symptom of numerical inconsistencies.
C
 22   CONTINUE
      NPH=L+1
      TST=0.0D0
      DO I=2,IND
        TST=MAX(TST,ABS(DPI(I)-DPI(I-1)),ABS(DMI(I)-DMI(I-1)))
      ENDDO
      IF(IND.LT.4.OR.IADD.EQ.1) GO TO 30
      IF(TST.GT.0.25D0*PI) THEN
        WRITE(6,1105)
 1105   FORMAT(/2X,'ERROR DPWA0: Directly computed phase shifts show',
     1    ' large discontinuities.')
        STOP 'Phase shifts do not vary continuously with L.'
      ENDIF
C
C  ****  Interpolated phase shifts (lin-log cubic spline).
C
      IF(DPI(IND).GT.0.0D0) THEN
        ITRAN=+1
      ELSE
        ITRAN=-1
      ENDIF
      DO I=1,IND
        YL(I)=LOG(ABS(DPI(I)))
      ENDDO
      CALL SPLINE(XL,YL,SA,SB,SC,SD,0.0D0,0.0D0,IND)
      DO 23 I=2,NPH
        L=I-1
        IF(L.LT.96) GO TO 23
        RL=L
        CALL FINDI(RL,XL,IND,J)
        DP(I)=ITRAN*EXP(SA(J)+RL*(SB(J)+RL*(SC(J)+RL*SD(J))))
 23   CONTINUE
C
      IF(DMI(IND).GT.0.0D0) THEN
        ITRAN=+1
      ELSE
        ITRAN=-1
      ENDIF
      DO I=1,IND
        YL(I)=LOG(ABS(DMI(I)))
      ENDDO
      CALL SPLINE(XL,YL,SA,SB,SC,SD,0.0D0,0.0D0,IND)
      DO 24 I=2,NPH
        L=I-1
        IF(L.LT.96) GO TO 24
        RL=L
        CALL FINDI(RL,XL,IND,J)
        DM(I)=ITRAN*EXP(SA(J)+RL*(SB(J)+RL*(SC(J)+RL*SD(J))))
 24   CONTINUE
      TST=DMAX1(ABS(DP(NPH)),ABS(DM(NPH)))
      IF(TST.GT.10.0D0*EPSCUT) THEN
        WRITE(6,1004)
      ENDIF
C
C  ************  Coefficients in the partial-wave expansion.
C
 30   CONTINUE
      CFACT=1.0D0/(2.0D0*CI*RK)
      CXP=CDEXP(2*CI*DP(1))
      CFL(1)=(CXP-1.0D0)*CFACT
      CGL(1)=0.0D0
      DO I=2,NPH
        L=I-1
        CXP=CDEXP(2.0D0*CI*DP(I))
        CXM=CDEXP(2.0D0*CI*DM(I))
        CFL(I)=((L+1)*(CXP-1)+L*(CXM-1))*CFACT
        CGL(I)=(CXM-CXP)*CFACT
      ENDDO
C
C  ****  Reduced series method.
C
      NTR=2
      NSH=NPH
      DO I=1,NSH
        CFM(I)=CFL(I)
        CGM(I)=CGL(I)
      ENDDO
      DO ITR=1,NTR
        NSH=NSH-1
        CFC=0.0D0
        CFP=CFM(1)
        CGC=0.0D0
        CGP=CGM(1)
        DO I=1,NSH
          L=I-1
          CFA=CFC
          CFC=CFP
          CFP=CFM(I+1)
          CFM(I)=CFC-CFP*(L+1)/(L+L+3.0D0)-CFA*L/(L+L-1.0D0)
          CGA=CGC
          CGC=CGP
          CGP=CGM(I+1)
          CGM(I)=CGC-CGP*(L+2)/(L+L+3.0D0)-CGA*(L-1)/(L+L-1.0D0)
        ENDDO
      ENDDO
C
C  ****  Scattering amplitudes and DCS.
C
      DO I=1,NTAB
        THR=TH(I)*PI/180.0D0
        XT(I)=(1.0D0-COS(THR))/2.0D0
        CALL DPWA(THR,CF(I),CG(I),DCS,SPL,ERRF,ERRG)
        IF(MAX(ERRF,ERRG).GT.0.95D0) THEN
          ERR=1.0D0
        ELSE
          ACF=CDABS(CF(I))**2
          ACG=CDABS(CG(I))**2
          ERR=2.0D0*(ACF*ERRF+ACG*ERRG)/MAX(DCS,1.0D-45)
        ENDIF
        DCST(I)=DCS
        ERROR(I)=MAX(ERR,1.0D-7)
        SPOL(I)=SPL
      ENDDO
C
C  ************  Total and momentum transfer cross sections.
C                Convergence test.
C
      TST1=0.0D0
      TST2=0.0D0
      ECS=CFL(1)*DCONJG(CFL(1))
      TCS=(1.0D0/6.0D0)*SIN(DM(2)-DP(1))**2
     1   +(2.0D0/3.0D0)*SIN(DP(1)-DP(2))**2
     2   +(1.0D0/6.0D0)*SIN(DP(1)-DM(2))**2
      ECSO=ECS
      TCSO=TCS
      DO I=2,NPH-1
        L=I-1
        DECS=(CFL(I)*DCONJG(CFL(I))+L*(L+1)*CGL(I)*DCONJG(CGL(I)))
     1    /(L+L+1.0D0)
        ECS=ECS+DECS
        DTCS=I*(((I-1)/(2*I-1.0D0))*SIN(DM(I+1)-DM(I))**2
     1     +(0.5D0/(4*I**2-1.0D0))*SIN(DM(I+1)-DP(I))**2)
     2     +I*(((I+1)/(2*I+1.0D0))*SIN(DP(I)-DP(I+1))**2
     3     +(0.5D0/(4*I**2-1.0D0))*SIN(DP(I)-DM(I+1))**2)
        TCS=TCS+DTCS
C  *** Convergence test.
        IF(MOD(L,5).EQ.0) THEN
          TST1=ABS(ECS-ECSO)/(ABS(ECS)+1.0D-35)
          TST2=ABS(TCS-TCSO)/(ABS(TCS)+1.0D-35)
          ECSO=ECS
          TCSO=TCS
        ENDIF
      ENDDO
      TST=MAX(TST1,TST2)
      IF(TST.GT.1.0D-5.AND.NPH.GT.40) THEN
        WRITE(6,1005) TST
      ENDIF
      ECSA=FOURPI*ECS*A0B2
      TCSA=TCS*(FOURPI/RK**2)*A0B2
C
C  ****  The ECS and TCS are evaluated from the DCS table.
C
      CALL SPLINE(XT,DCST,SA,SB,SC,SD,0.0D0,0.0D0,NTAB)
      ECS=FOURPI*SPLINT(XT,SA,SB,SC,SD,0.0D0,1.0D0,NTAB,0)
      TCS=2.0D0*FOURPI*SPLINT(XT,SA,SB,SC,SD,0.0D0,1.0D0,NTAB,1)
      RDIF1=ABS(ECSA-ECS)/(DABS(ECS)+1.0D-35)
      WRITE(6,1010) ECSA,ECS,RDIF1
 1010 FORMAT(/1X,'# Total elastic cross section =',1P,E13.6,' cm**2',
     1       /1X,'#              from DCS table =',E13.6,
     2       '  (rel. dif. =',E9.2,')',/1X,'#')
      RDIF2=ABS(TCSA-TCS)/(ABS(TCS)+1.0D-35)
      WRITE(6,1011) TCSA,TCS,RDIF2
 1011 FORMAT(1X,'#     Transport cross section =',1P,E13.6,' cm**2',
     1       /1X,'#              from DCS table =',E13.6,
     2       '  (rel. dif. =',E9.2,')',/1X,'#')
      TST=MAX(RDIF1,RDIF2)
      IF(TST.GT.2.0D-3) THEN
        WRITE(6,1012)
      ENDIF
 1012 FORMAT(/1X,'# WARNING: Relative differences are too large.',
     1       /11X,'The dcs table is not consistent.')
C
C  ****  Print tables.
C
      OPEN(33,FILE='dpwa.dat')
      WRITE(33,2101)
 2101 FORMAT(2X,'**** Dirac partial-wave analysis (DPWA0) ',50('*'))
      WRITE(33,2102) E*HREV
 2102 FORMAT(/2X,'Kinetic energy =',1P,E12.5,' eV')
      WRITE(33,2103)
 2103 FORMAT(/6X,'L',7X,'Phase(spin UP)',5X,'Phase(spin DOWN)',
     1  /15X,'delta(-L-1)',11X,'delta(L)',/2X,47('-'))
C
      IF(ISCH0.EQ.2) THEN
        DO I=1,MIN(96,NPH)
          WRITE(33,2104) I-1,DP(I),DM(I)
        ENDDO
        IF(IND.GT.0) THEN
          DO I=1,IND
            L=XL(I)+0.55D0
            WRITE(33,2104) L,DPI(I),DMI(I)
          ENDDO
        ENDIF
      ELSE
        DO I=1,NPH
          WRITE(33,2104) I-1,DP(I),DM(I)
        ENDDO
      ENDIF
 2104 FORMAT(3X,I5,4X,1P,E16.8,4X,E16.8)
C  ****  Scattering amplitudes and DCS.
      WRITE(33,2105)
 2105 FORMAT(//2X,'*** Scattering amplitudes and different',
     1  'ial cross section ***')
      WRITE(33,2106)
 2106 FORMAT(/4X,'Angle',6X,'DCS',7X,'Asymmetry',4X,'Direct amplitu',
     1  'de',7X,'Spin-flip amplitude',5X,'Error',/4X,'(deg)',3X,
     2  '(cm**2/sr)',22X,'(cm)',20X,'(cm)',/2X,91('-'))
      DO I=1,NTAB
        WRITE(33,2107) TH(I),DCST(I),SPOL(I),CF(I),CG(I),ERROR(I)
 2107   FORMAT(1X,1P,E10.3,E12.5,1X,E10.3,2(1X,'(',E10.3,',',
     1    E10.3,')'),E10.2)
      ENDDO
      WRITE(33,2108)
 2108 FORMAT(/2X,'**** DPWA0 ended ',74('*')/)
      CLOSE(33)
C
      OPEN(33,FILE='ddcs.dat')
      WRITE(33,2201)
 2201 FORMAT(1X,'# **** Dirac partial-wave analysis (DPWA0) ',27('*'))
      WRITE(33,'(1X,''#'')')
      WRITE(33,2202) E*HREV
 2202 FORMAT(1X,'# Kinetic energy =',1P,E12.5,' eV')
      WRITE(33,'(1X,''#'')')
      WRITE(33,'(1X,''#'')')
      WRITE(33,'(1X,''# Differential cross section:'',15X,
     1  ''MU=(1-COS(THETA))/2'')')
      WRITE(33,'(1X,''#'',/1X,''#  THETA'',8X,''MU'',10X,''DCS'',
     1  10X,''DCS'',8X,''Sherman''/1X,''#  (deg)'',
     2  17X,''(cm**2/sr)'',3X,''(a0**2/sr)'',4X,''function'',
     3  /1X,''#'',62(''-''))')
      DO I=1,NTAB
        ERRM=MAX(ERRM,ERROR(I))
        WRITE(33,2203) TH(I),XT(I),DCST(I),DCST(I)/A0B2,SPOL(I)
 2203   FORMAT(1X,1P,E10.3,E13.5,3E13.5,E9.1)
      ENDDO
      WRITE(33,1010) ECSA,ECS,RDIF1
      WRITE(33,1011) TCSA,TCS,RDIF2
      WRITE(33,2201)
      CLOSE(33)
C
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE DPWA
C  *********************************************************************
      SUBROUTINE DPWA(TH,CF,CG,DCS,SPL,ERRF,ERRG)
C
C    This subroutine gives various elastic-scattering functions at the
C  scattering angle TH (in radians) computed from the Dirac phase
C  shifts.
C  It should be previously initialized by calling subroutine DPWA0.
C
C  Input argument:
C     TH ....... scattering angle (in rad)
C
C  Output arguments:
C     CF ....... F scattering amplitude (cm).
C     CG ....... G scattering amplitude (cm).
C     DCS ...... differential cross section per unit solid angle for
C                unpolarized beams.
C     SPL ...... spin asymmetry function.
C     ERRF ..... relative uncertainty of CF.
C     ERRG ..... relative uncertainty of CG.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-B,D-H,O-Z),COMPLEX*16 (C),
     1   INTEGER*4 (I-N)
      LOGICAL LRED
      PARAMETER (TOL=5.0D-8)
C  ****  Phase shifts and partial-wave series coefficients.
      PARAMETER (NDM=25000)
      COMMON/CDPWA2/CFL(NDM),CGL(NDM),CFM(NDM),CGM(NDM),NPH,NTR
C
      X=COS(TH)
      Y=SIN(TH)
      RMU=SIN(0.5D0*TH)**2
      IF(RMU.LT.7.6D-5.OR.NPH.LT.200) THEN
        LRED=.FALSE.
        FACT=1.0D0
        NTERMS=NPH
      ELSE
        LRED=.TRUE.
        FACT=1.0D0/(2.0D0*RMU)**NTR
        NTERMS=NPH-NTR
      ENDIF
      TST=1.0D6
C
C  ****  F scattering amplitude.
C
      P2=1.0D0
      P3=X
      IF(LRED) THEN
        CF=CFM(1)
        CFO=CF
        CF=CF+CFM(2)*P3
      ELSE
        CF=CFL(1)
        CFO=CF
        CF=CF+CFL(2)*P3
      ENDIF
      IF(NTERMS.GT.2) THEN
        DO I=3,NTERMS
          L=I-1
          P1=P2
          P2=P3
          P3=((L+L-1)*X*P2-(L-1)*P1)/DBLE(L)
          IF(LRED) THEN
            CF=CF+CFM(I)*P3
          ELSE
            CF=CF+CFL(I)*P3
          ENDIF
C  ****  Convergence test.
          IF(MOD(L,3).EQ.0) THEN
            TST=CDABS(CF-CFO)/MAX(CDABS(CF),1.0D-45)
            IF(TST.LT.TOL.AND.L.GT.100) GO TO 1
            CFO=CF
          ENDIF
        ENDDO
      ELSE
        TST=0.0D0
      ENDIF
 1    CONTINUE
      CF=CF*FACT*A0B
      ERRF=TST
C
C  ****  G scattering amplitude.
C
      IF(Y.LT.1.0D-30) THEN
        CG=0.0D0
        ERRG=0.0D0
      ELSE
        P2=1.0D0
        P3=3*X
        IF(LRED) THEN
          CG=CGM(2)
          CGO=CG
          CG=CG+CGM(3)*P3
        ELSE
          CG=CGL(2)
          CGO=CG
          CG=CG+CGL(3)*P3
        ENDIF
        IF(NTERMS.GT.3) THEN
          DO I=4,NTERMS
            L=I-1
            P1=P2
            P2=P3
            P3=((L+L-1)*X*P2-L*P1)/(L-1.0D0)
            IF(LRED) THEN
              CG=CG+CGM(I)*P3
            ELSE
              CG=CG+CGL(I)*P3
            ENDIF
C  ****  Convergence test.
            IF(MOD(L,3).EQ.0) THEN
              TST=CDABS(CG-CGO)/MAX(CDABS(CG),1.0D-45)
              IF(TST.LT.TOL.AND.L.GT.100) GO TO 2
              CGO=CG
            ENDIF
          ENDDO
        ELSE
          TST=0.0D0
        ENDIF
 2      CONTINUE
        CG=Y*CG*FACT*A0B
        ERRG=TST
      ENDIF
C
      ACF=CDABS(CF)**2
      ACG=CDABS(CG)**2
      DCS=ACF+ACG
C
      ERR=2.0D0*(ACF*ERRF+ACG*ERRG)/MAX(DCS,1.0D-45)
      IF(ERR.GT.0.10D0) THEN
        CF=0.0D0
        CG=0.0D0
        ERRF=1.0D0
        ERRG=1.0D0
        DCS=1.0D-45
        SPL=0.0D0
        RETURN
      ENDIF
C
C  ****  Asymmetry function.
C
      CSPL1=DCMPLX(0.0D0,1.0D0)*CF*DCONJG(CG)
      CSPL2=DCMPLX(0.0D0,1.0D0)*CG*DCONJG(CF)
      TST=CDABS(CSPL1-CSPL2)/MAX(CDABS(CSPL1),1.0D-45)
      IF(TST.GT.1.0D-3.AND.ERR.LT.0.01D0) THEN
        SPL=(CSPL1-CSPL2)/DCS
      ELSE
        SPL=0.0D0
      ENDIF
      RETURN
      END


C  *********************************************************************
C                       SUBROUTINE VSCAT
C  *********************************************************************
      SUBROUTINE VSCAT(IPOT,IELEC)
C
C     This subroutine sets the table of the scattering potential that is
C  passed to RADIAL.
C
C  Input parameters:
C     IPOT ..... potential type:
C                  1= analytical DHFS potential,
C                  2= Thomas-Fermi-Moliere potential,
C                  3= numerical potential read from a file.
C     IELEC .... projectile: -1= electron, +1= positron.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      CHARACTER VFNAME*20
      COMMON/CPOTA1/Z,A(3),AL(3)
C  ****  Potential table.
      COMMON/FIELD/R0(NDIM),RV0(NDIM),NV
      EXTERNAL RVSCT
C
      IF(IPOT.LT.3) THEN
 100    CONTINUE
        WRITE(6,'(/1X,'' Screened potential of neutral atoms.'')')
        WRITE(6,'(1X,''    Enter the atomic number (1 to 99)...'')')
        READ(5,*) IZ
        IF(IZ.LT.1.OR.IZ.GT.99) THEN
          WRITE(6,'(/1X,'' Wrong atomic number!'')')
          GO TO 100
        ENDIF
        WRITE(6,'(''  Target atom:'')')
        WRITE(6,'(''     IZ ='',I5)') IZ
C
C  ****  Analytical potential parameters.
C
        Z=DBLE(IZ)
        DO I=1,3
          A(I)=0.0D0
          AL(I)=1.0D0
        ENDDO
        IF(IPOT.EQ.1) THEN
          CALL DHFS(IZ,A(1),A(2),A(3),AL(1),AL(2),AL(3))
        ELSE
          CALL TFM(IZ,A(1),A(2),A(3),AL(1),AL(2),AL(3))
        ENDIF
C
        IF(IELEC.EQ.-1) THEN
          WRITE(6,2001) IZ
        ELSE
          WRITE(6,2002) IZ
        ENDIF
        IF(IPOT.LT.3) THEN
          WRITE(6,2003) A(1),AL(1)
          WRITE(6,2004) A(2),AL(2)
          WRITE(6,2005) A(3),AL(3)
        ELSE
          WRITE(6,'(/A,A)') '# Input potential file: ',VFNAME
          IF(IELEC.EQ.1)
     1      WRITE(6,'(/A,A)') '#    with reversed sign for positrons.'
        ENDIF
C
        RANGE=1.0D0
        DO I=1,100
          RANGE=2.0D0*RANGE
          IF(RVSCT(RANGE).LT.1.0D-16*Z) GO TO 101
        ENDDO
 101    CONTINUE
C
        NV=1000
        TOL=1.0D-7
        NFIX=0
        NU=40
        CALL SPLSET(RVSCT,0.0D0,RANGE,R0,RV0,TOL,ERR,NDIM,NFIX,NU,NV)
        WRITE(6,'(/A,I5)') ' # Potential grid. Number of radii =',NV
        WRITE(6,'(A,1P,E9.1)') ' # Spline interpolation error =',ERR
        IF(IELEC.EQ.-1) THEN
          DO I=1,NV
            RV0(I)=-RV0(I)
          ENDDO
        ENDIF
      ELSE
C
C  ****  Numerical potential.
C
        WRITE(6,'(/2X,2A)') 'Enter the (path-)filename of the input',
     1    ' potential file ...'
        WRITE(6,'(4X,2A)') '(2 columns with values of R and R*V(R),',
     1    ' free format)'
        READ(5,'(A20)') VFNAME
        WRITE(6,'(A,A)') ' # Input potential file: ',VFNAME
        WRITE(6,'(A,A)') ' #    assumed to correspond to electrons.'
C
        OPEN(3,FILE=VFNAME)
        DO I=1,NDIM
 1        CONTINUE
          READ(3,*,ERR=1,END=10) R0(I),RV0(I)
          IF(IELEC.EQ.1) RV0(I)=-RV0(I)
          NV=I
        ENDDO
 10     CONTINUE
        CLOSE(3)
        WRITE(6,'(/A,I5)') ' # Potential grid. Number of radii =',NV
        CALL SPLERR(R0,RV0,0.0D0,0.0D0,ERR,NV,1)
        WRITE(6,'(A,1P,E9.1)') ' # Spline interpolation error =',ERR
      ENDIF
C
      IF(ABS(RV0(NV)).LT.1.0D-1) THEN
        RNV=R0(NV)
        NV=NV+1
        R0(NV)=RNV
        RV0(NV)=0.0D0
        NV=NV+1
        R0(NV)=RNV+0.1D0
        RV0(NV)=0.0D0
      ENDIF
C
C  ****  Spline interpolation of the potential.
C
      CALL VINT(R0,RV0,NV)
C
C -\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-
C  ****  Print tables of the potential function and its interpolating
C        spline.
C
      OPEN(8,FILE='potential.dat')
      IF(IELEC.EQ.-1) THEN
        WRITE(8,2001) IZ
 2001   FORMAT('#  Z =',I4,',   projectile: electron')
      ELSE
        WRITE(8,2002) IZ
 2002   FORMAT('#  Z =',I4,',   projectile: positron')
      ENDIF
      IF(IPOT.LT.3) THEN
        WRITE(8,2003) A(1),AL(1)
 2003   FORMAT('# A1 = ',1P,D14.7,' ,   alpha1 =',D14.7)
        WRITE(8,2004) A(2),AL(2)
 2004   FORMAT('# A2 = ',1P,D14.7,' ,   alpha2 =',D14.7)
        WRITE(8,2005) A(3),AL(3)
 2005   FORMAT('# A3 = ',1P,D14.7,' ,   alpha3 =',D14.7)
      ELSE
        WRITE(8,'(/A,A)') '# Input potential file: ',VFNAME
        IF(IELEC.EQ.1)
     1    WRITE(8,'(/A,A)') '#    with reversed sign for positrons.'
      ENDIF
      WRITE(8,'(''#'')')
      WRITE(8,'(A)') '# Potential function.'
      WRITE(8,'(''#'',2X,''r'',13X,''r*V(r)'')')
      DO I=1,NV
        WRITE(8,'(1X,1P,3E14.6,2E10.1)') R0(I),RV0(I)
      ENDDO
      CLOSE(8)
C
      OPEN(8,FILE='pot-spline.dat')
      WRITE(8,'(A)') '# Interpolated potential function.'
      WRITE(8,'(''#'',2X,''r'',13X,''r*V(r)'')')
      NINT=4
      DO I=1,NV
        IF(I.LT.NV) THEN
          DR=(R0(I+1)-R0(I))/DBLE(NINT)
        ELSE
          DR=(R0(NV)-R0(NV-1))/DBLE(NINT)
        ENDIF
        IF(DR.GT.1.0D-12*ABS(R0(I))) THEN
          DO J=1,NINT
            RINT=R0(I)+(J-1)*DR
            IF(J.EQ.1.AND.I.GT.1) THEN
              IF(R0(I)-R0(I-1).LT.1.0D-12*ABS(R0(I)))
     1          RINT=R0(I)*(1.0D0+1.0D-12)
            ENDIF
            RVS=RVSPL(RINT)
            WRITE(8,'(1X,1P,2E14.6)') RINT,RVS
          ENDDO
        ELSE
          RINT=R0(I)*(1.0D0-1.0D-12)
          RVS=RVSPL(RINT)
          WRITE(8,'(1X,1P,2E14.6,''  #'')') RINT,RVS
        ENDIF
      ENDDO
      CLOSE(8)
C -/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-
C
      RETURN
      END
C  *********************************************************************
C                       FUNCTION RVSCT
C  *********************************************************************
      FUNCTION RVSCT(R)
C
C     Analytical scattering potential at R, times R.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/CPOTA1/Z,A(3),AL(3)
C
      SCR=0.0D0
      DO IA=1,3
        SCR=SCR+A(IA)*EXP(-AL(IA)*R)
      ENDDO
      RVSCT=Z*SCR
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE TFM
C  *********************************************************************
      SUBROUTINE TFM(IZ,A1,A2,A3,AL1,AL2,AL3)
C
C     Parameters in Moliere's analytical approximation (three Yukawa
C  terms) to the Thomas-Fermi field.
C     Ref.: G. Moliere, Z. Naturforsch. 2a (1947) 133-145.
C
      IMPLICIT REAL*8 (A-H,O-Z), INTEGER*4 (I-N)
      Z=DBLE(IZ)
      RTF=0.88534D0/Z**0.33333333333D0
      AL1=6.0D0/RTF
      AL2=1.2D0/RTF
      AL3=0.3D0/RTF
      A1=0.10D0
      A2=0.55D0
      A3=0.35D0
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE DHFS
C  *********************************************************************
      SUBROUTINE DHFS(IZ,A1,A2,A3,AL1,AL2,AL3)
C
C     DHFS analytical screening function parameters for free neutral
C  atoms. The input argument is the atomic number.
C
C     Ref.: F. Salvat et al., Phys. Rev. A36 (1987) 467-474.
C     Elements from Z=93 to 103 added in march 1992.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      DIMENSION B1(103),B2(103),BL1(103),BL2(103),BL3(103)
      DATA B1/-7.05665D-6,-2.25920D-1,6.04537D-1,3.27766D-1,
     1   2.32684D-1,1.53676D-1,9.95750D-2,6.25130D-2,3.68040D-2,
     2   1.88410D-2,7.44440D-1,6.42349D-1,6.00152D-1,5.15971D-1,
     3   4.38675D-1,5.45871D-1,7.24889D-1,2.19124D+0,4.85607D-2,
     4   5.80017D-1,5.54340D-1,1.11950D-2,3.18350D-2,1.07503D-1,
     5   4.97556D-2,5.11841D-2,5.00039D-2,4.73509D-2,7.70967D-2,
     6   4.00041D-2,1.08344D-1,6.09767D-2,2.11561D-2,4.83575D-1,
     7   4.50364D-1,4.19036D-1,1.73438D-1,3.35694D-2,6.88939D-2,
     8   1.17552D-1,2.55689D-1,2.69313D-1,2.20138D-1,2.75057D-1,
     9   2.71053D-1,2.78363D-1,2.56210D-1,2.27100D-1,2.49215D-1,
     A   2.15313D-1,1.80560D-1,1.30772D-1,5.88293D-2,4.45145D-1,
     B   2.70796D-1,1.72814D-1,1.94726D-1,1.91338D-1,1.86776D-1,
     C   1.66461D-1,1.62350D-1,1.58016D-1,1.53759D-1,1.58729D-1,
     D   1.45327D-1,1.41260D-1,1.37360D-1,1.33614D-1,1.29853D-1,
     E   1.26659D-1,1.28806D-1,1.30256D-1,1.38420D-1,1.50030D-1,
     F   1.60803D-1,1.72164D-1,1.83411D-1,2.23043D-1,2.28909D-1,
     G   2.09753D-1,2.70821D-1,2.37958D-1,2.28771D-1,1.94059D-1,
     H   1.49995D-1,9.55262D-2,3.19155D-1,2.40406D-1,2.26579D-1,
     I   2.17619D-1,2.41294D-1,2.44758D-1,2.46231D-1,2.55572D-1,
     J   2.53567D-1,2.43832D-1,2.41898D-1,2.44050D-1,2.40237D-1,
     K   2.34997D-1,2.32114D-1,2.27937D-1,2.29571D-1/
      DATA B2/-1.84386D+2,1.22592D+0,3.95463D-1,6.72234D-1,
     1   7.67316D-1,8.46324D-1,9.00425D-1,9.37487D-1,9.63196D-1,
     2   9.81159D-1,2.55560D-1,3.57651D-1,3.99848D-1,4.84029D-1,
     3  5.61325D-1,-5.33329D-1,-7.54809D-1,-2.2852D0,7.75935D-1,
     4   4.19983D-1,4.45660D-1,6.83176D-1,6.75303D-1,7.16172D-1,
     5   6.86632D-1,6.99533D-1,7.14201D-1,7.29404D-1,7.95083D-1,
     6   7.59034D-1,7.48941D-1,7.15671D-1,6.70932D-1,5.16425D-1,
     7   5.49636D-1,5.80964D-1,7.25336D-1,7.81581D-1,7.20203D-1,
     8   6.58088D-1,5.82051D-1,5.75262D-1,5.61797D-1,5.94338D-1,
     9   6.11921D-1,6.06653D-1,6.50520D-1,6.15496D-1,6.43990D-1,
     A   6.11497D-1,5.76688D-1,5.50366D-1,5.48174D-1,5.54855D-1,
     B   6.52415D-1,6.84485D-1,6.38429D-1,6.46684D-1,6.55810D-1,
     C   7.05677D-1,7.13311D-1,7.20978D-1,7.28385D-1,7.02414D-1,
     D   7.42619D-1,7.49352D-1,7.55797D-1,7.61947D-1,7.68005D-1,
     E   7.73365D-1,7.52781D-1,7.32428D-1,7.09596D-1,6.87141D-1,
     F   6.65932D-1,6.46849D-1,6.30598D-1,6.17575D-1,6.11402D-1,
     G   6.00426D-1,6.42829D-1,6.30789D-1,6.21959D-1,6.10455D-1,
     H   6.03147D-1,6.05994D-1,6.23324D-1,6.56665D-1,6.42246D-1,
     I   6.24013D-1,6.30394D-1,6.29816D-1,6.31596D-1,6.49005D-1,
     J   6.53604D-1,6.43738D-1,6.48850D-1,6.70318D-1,6.76319D-1,
     K   6.65571D-1,6.88406D-1,6.94394D-1,6.82014D-1/
      DATA BL1/ 4.92969D+0,5.52725D+0,2.81741D+0,4.54302D+0,
     1   5.99006D+0,8.04043D+0,1.08122D+1,1.48233D+1,2.14001D+1,
     2   3.49994D+1,4.12050D+0,4.72663D+0,5.14051D+0,5.84918D+0,
     3   6.67070D+0,6.37029D+0,6.21183D+0,5.54701D+0,3.02597D+1,
     4   6.32184D+0,6.63280D+0,9.97569D+1,4.25330D+1,1.89587D+1,
     5   3.18642D+1,3.18251D+1,3.29153D+1,3.47580D+1,2.53264D+1,
     6   4.03429D+1,2.01922D+1,2.91996D+1,6.24873D+1,8.78242D+0,
     7   9.33480D+0,9.91420D+0,1.71659D+1,5.52077D+1,3.13659D+1,
     8   2.20537D+1,1.42403D+1,1.40442D+1,1.59176D+1,1.43137D+1,
     9   1.46537D+1,1.46455D+1,1.55878D+1,1.69141D+1,1.61552D+1,
     A   1.77931D+1,1.98751D+1,2.41540D+1,3.99955D+1,1.18053D+1,
     B   1.65915D+1,2.23966D+1,2.07637D+1,2.12350D+1,2.18033D+1,
     C   2.39492D+1,2.45984D+1,2.52966D+1,2.60169D+1,2.54973D+1,
     D   2.75466D+1,2.83460D+1,2.91604D+1,2.99904D+1,3.08345D+1,
     E   3.16806D+1,3.13526D+1,3.12166D+1,3.00767D+1,2.86302D+1,
     F   2.75684D+1,2.65861D+1,2.57339D+1,2.29939D+1,2.28644D+1,
     G   2.44080D+1,2.09409D+1,2.29872D+1,2.37917D+1,2.66951D+1,
     H   3.18397D+1,4.34890D+1,2.00150D+1,2.45012D+1,2.56843D+1,
     I   2.65542D+1,2.51930D+1,2.52522D+1,2.54271D+1,2.51526D+1,
     J   2.55959D+1,2.65567D+1,2.70360D+1,2.72673D+1,2.79152D+1,
     K   2.86446D+1,2.93353D+1,3.01040D+1,3.02650D+1/
      DATA BL2/ 2.00272D+0,2.39924D+0,6.62463D-1,9.85154D-1,
     1   1.21347D+0,1.49129D+0,1.76868D+0,2.04035D+0,2.30601D+0,
     2   2.56621D+0,8.71798D-1,1.00247D+0,1.01529D+0,1.17314D+0,
     3   1.34102D+0,2.55169D+0,3.38827D+0,4.56873D+0,3.12426D+0,
     4   1.00935D+0,1.10227D+0,4.12865D+0,3.94043D+0,3.06375D+0,
     5   3.78110D+0,3.77161D+0,3.79085D+0,3.82989D+0,3.39276D+0,
     6   3.94645D+0,3.47325D+0,4.12525D+0,4.95015D+0,1.69671D+0,
     7   1.79002D+0,1.88354D+0,3.11025D+0,4.28418D+0,4.24121D+0,
     8   4.03254D+0,2.97020D+0,2.86107D+0,3.36719D+0,2.73701D+0,
     9   2.71828D+0,2.61549D+0,2.74124D+0,3.08408D+0,2.88189D+0,
     A   3.29372D+0,3.80921D+0,4.61191D+0,5.91318D+0,1.79673D+0,
     B   2.69645D+0,3.45951D+0,3.46574D+0,3.48193D+0,3.50982D+0,
     C   3.51987D+0,3.55603D+0,3.59628D+0,3.63834D+0,3.73639D+0,
     D   3.72882D+0,3.77625D+0,3.82444D+0,3.87344D+0,3.92327D+0,
     E   3.97271D+0,4.09040D+0,4.20492D+0,4.24918D+0,4.24261D+0,
     F   4.23412D+0,4.19992D+0,4.14615D+0,3.73461D+0,3.69138D+0,
     G   3.96429D+0,3.24563D+0,3.62172D+0,3.77959D+0,4.25824D+0,
     H   4.92848D+0,5.85205D+0,2.90906D+0,3.55241D+0,3.79223D+0,
     I   4.00437D+0,3.67795D+0,3.63966D+0,3.61328D+0,3.43021D+0,
     J   3.43474D+0,3.59089D+0,3.59411D+0,3.48061D+0,3.50331D+0,
     K   3.61870D+0,3.55697D+0,3.58685D+0,3.64085D+0/
      DATA BL3/ 1.99732D+0,1.00000D+0,1.00000D+0,1.00000D+0,
     1   1.00000D+0,1.00000D+0,1.00000D+0,1.00000D+0,1.00000D+0,
     2   1.00000D+0,1.00000D+0,1.00000D+0,1.00000D+0,1.00000D+0,
     3   1.00000D+0,1.67534D+0,1.85964D+0,2.04455D+0,7.32637D-1,
     4   1.00000D+0,1.00000D+0,1.00896D+0,1.05333D+0,1.00137D+0,
     5   1.12787D+0,1.16064D+0,1.19152D+0,1.22089D+0,1.14261D+0,
     6   1.27594D+0,1.00643D+0,1.18447D+0,1.35819D+0,1.00000D+0,
     7   1.00000D+0,1.00000D+0,7.17673D-1,8.57842D-1,9.47152D-1,
     8   1.01806D+0,1.01699D+0,1.05906D+0,1.15477D+0,1.10923D+0,
     9   1.12336D+0,1.43183D+0,1.14079D+0,1.26189D+0,9.94156D-1,
     A   1.14781D+0,1.28288D+0,1.41954D+0,1.54707D+0,1.00000D+0,
     B   6.81361D-1,8.07311D-1,8.91057D-1,9.01112D-1,9.10636D-1,
     C   8.48620D-1,8.56929D-1,8.65025D-1,8.73083D-1,9.54998D-1,
     D   8.88981D-1,8.96917D-1,9.04803D-1,9.12768D-1,9.20306D-1,
     E   9.28838D-1,1.00717D+0,1.09456D+0,1.16966D+0,1.23403D+0,
     F   1.29699D+0,1.35350D+0,1.40374D+0,1.44284D+0,1.48856D+0,
     G   1.53432D+0,1.11214D+0,1.23735D+0,1.25338D+0,1.35772D+0,
     H   1.46828D+0,1.57359D+0,7.20714D-1,8.37599D-1,9.33468D-1,
     I   1.02385D+0,9.69895D-1,9.82474D-1,9.92527D-1,9.32751D-1,
     J   9.41671D-1,1.01827D+0,1.02554D+0,9.66447D-1,9.74347D-1,
     K   1.04137D+0,9.90568D-1,9.98878D-1,1.04473D+0/
C
      IF(IZ.LE.0) THEN
        WRITE(6,100)
 100    FORMAT(5X,'*** DHFS: Negative atomic number. STOP.')
        STOP 'DHFS: Negative atomic number.'
      ENDIF
C
      IF(IZ.GT.103) THEN
        WRITE(6,101)
 101    FORMAT(5X,'*** DHFS: The atomic number is too large. STOP.')
        STOP 'DHFS: The atomic number is too large.'
      ENDIF
C
      A1=B1(IZ)
      A2=B2(IZ)
      AL1=BL1(IZ)
      AL2=BL2(IZ)
      AL3=BL3(IZ)
      A3=1.0D0-(A1+A2)
      IF(ABS(A3).LT.1.0D-15) A3=0.0D0
      RETURN
      END
