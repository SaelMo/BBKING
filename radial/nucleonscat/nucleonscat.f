      INCLUDE 'radial.f'  ! File included to simplify compilation.
C
C  NB: RADIAL must be compiled first to make global parameters available
C      to other subprograms.
C

C     PROGRAM NUCLEONSCAT
C
C     This program calculates differential cross sections for elastic
C  collisions of protons and neutrons with nuclei. It uses the partial-
C  wave expansion method with an optical model potential.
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
      TH(2)=1.0D-10
      I=2
 1    CONTINUE
      I=I+1
      IF(TH(I-1).LT.0.9999D-9) THEN
        TH(I)=TH(I-1)+3.0D-10
      ELSE IF(TH(I-1).LT.0.9999D-8) THEN
        TH(I)=TH(I-1)+1.0D-9
      ELSE IF(TH(I-1).LT.0.9999D-7) THEN
        TH(I)=TH(I-1)+0.5D-8
      ELSE IF(TH(I-1).LT.0.9999D-6) THEN
        TH(I)=TH(I-1)+0.5D-7
      ELSE IF(TH(I-1).LT.0.9999D-5) THEN
        TH(I)=TH(I-1)+0.5D-6
      ELSE IF(TH(I-1).LT.0.9999D-4) THEN
        TH(I)=TH(I-1)+0.5D-5
      ELSE IF(TH(I-1).LT.0.9999D-3) THEN
        TH(I)=TH(I-1)+0.25D-4
      ELSE IF(TH(I-1).LT.0.9999D-2) THEN
        TH(I)=TH(I-1)+2.5D-4
      ELSE IF(TH(I-1).LT.0.9999D-1) THEN
        TH(I)=TH(I-1)+2.5D-3
      ELSE IF(TH(I-1).LT.0.9999D+0) THEN
        TH(I)=TH(I-1)+2.5D-2
      ELSE IF(TH(I-1).LT.0.9999D+1) THEN
        TH(I)=TH(I-1)+1.0D-1
      ELSE
        TH(I)=TH(I-1)+2.0D-1
      ENDIF
      IF(I.GT.NGT) STOP 'The parameter NGT is too small.'
      IF(TH(I).LT.1.799D2) GO TO 1
      NTAB=I
C
      DO I=1,NTAB
        THR=TH(I)*PI/180.0D0
        XT(I)=SIN(0.5D0*THR)**2
      ENDDO
C
C  ****  Projectile particle.
C
      WRITE(6,'(/1X,'' Projectile particle (IPROJ)?'')')
      WRITE(6,'(5X,''0=neutron, 1=proton'')')
      READ(5,*) IPROJ
      IF(IPROJ.LT.0.OR.IPROJ.GT.1) THEN
        STOP 'Wrong projectile type.'
      ENDIF
C
C  ****  Target nucleus.
C
 100  CONTINUE
      WRITE(6,'(/1X,'' Define the target nucleus (2 integers):'')')
      WRITE(6,'(1X,''    IZ: Atomic number (1 to 99),'')')
      WRITE(6,'(1X,''    IA: Mass number (average abundance if'',
     1  '' <0).'')')
      READ(5,*) IZ,IA
      IF(IZ.LT.1.OR.IZ.GT.99) THEN
        WRITE(6,'(/1X,'' Wrong atomic number'')')
        GO TO 100
      ENDIF
      IF(IA.GT.0) THEN
        IF(IA.LT.1.OR.IA.GT.300) THEN
          WRITE(6,'(/1X,'' Wrong mass number'')')
          GO TO 100
        ENDIF
      ENDIF
C
C  ****  Kinetic energy.
C
 200  CONTINUE
      WRITE(6,'(/1X,'' Kinetic energy in the L frame (in eV) ...'')')
      READ(5,*,ERR=200,END=300) EV
      IF(EV.LT.1.0D3) THEN
        WRITE(6,'(1X,A)') ' The energy must be higher than 1.0E3 eV.'
        GO TO 200
      ENDIF
      WRITE(6,'('' '')')
C
      CALL NUCSC(IZ,IA,IPROJ,EV)
      GO TO 200
C
 300  CONTINUE
      END


C  *********************************************************************
C                       SUBROUTINE NUCSC
C  *********************************************************************
      SUBROUTINE NUCSC(IZ,IAA,IPROJ,EV)
C
C     This subroutine calculates differential cross sections (DCSs) for
C  elastic collisions of neutrons and protons with nuclei by means of
C  partial-wave analysis with an optical-model potential. It uses the
C  subroutine package RADIAL. Calculations are performed in generalized
C  atomic units.
C
C  Input arguments:
C     IZ ........... atomic number of the target nucleus,
C     IAA .......... mass number of the target nucleus,
C     IPROJ ........ type of projectile: 0-neutron, 1-proton,
C     EV ........... kinetic energy of the projectile in the laboratory
C                    frame (in eV).
C
C  The DCSs are tabulated at the angles of the grid defined in common
C  /ANGLES/ with NGT=1200:
C     TH(1:NGT) .... scattering angles (in deg),
C     XT(1:NGT) .... XT(I)=SIN(TH(I)/2)^2,
C     NTAB ......... number of angles in the grid.
C
C  Output (through common /CPWNUC/):
C     ECS .......... nuclear-elastic total cross section (in cm^2),
C     RCS .......... reaction cross section (in cm^2),
C     DCST(1:NTAB) ... elastic DCS (CM frame, in cm^2/sr),
C     DCSC(1:NTAB) ... Rutherford DCS (in cm^2/sr),
C     SPOL(1:NTAB) ... spin polarization,
C     ERROR(1:NTAB) ... numerical uncertainty in the summation of
C                    the partial-wave series.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (RENMEV=939.5654133D0)   ! Neutron rest energy (MeV).
      PARAMETER (REPMEV=938.2720813D0)   ! Proton rest energy (MeV).
C  ****  Input-output.
      PARAMETER (NGT=1200)
      COMMON/ANGLES/TH(NGT),XT(NGT),NTAB
      COMMON/NCSTAB/SECS,RCS,DCST(NGT),DCSC(NGT),SPOL(NGT),ERROR(NGT)
C  ****  Generalized atomic units.
      COMMON/UNITSN/EMEV,PMASS,RMASS,AUL,AUE,RAUL,RAUE
C  ****  Potential table.
      COMMON/FIELDI/R(NDIM),RV(NDIM),RW(NDIM),RVSO(NDIM),RWSO(NDIM),NV
C
      EXTERNAL OPR
C
C  ****  Masses and energies in MeV.
C
C  ----  Kinetic energy.
      IF(EV.LT.1.0D3) THEN
        WRITE(6,*) ' EV=',EV
        STOP ' NUCSC: The kinetic energy EV is too small.'
      ENDIF
      EMEV=1.0D-6*EV
C  ----  Projectile particle.
      IF(IPROJ.EQ.0) THEN  ! Neutron.
        IZ0=0
        CALL SEMF(1,RENUC,REAT)
        PMASS=RENUC*1.0D-6
      ELSE IF(IPROJ.EQ.1) THEN  ! Proton.
        IZ0=1
        CALL SEMF(1001,RENUC,REAT)
        PMASS=RENUC*1.0D-6
      ELSE
        WRITE(6,*) ' IPROJ=',IPROJ
        STOP ' NUCSC: Wrong projectile type.'
      ENDIF
C  ----  Target atom.
      IF(IAA.GT.0) THEN
        IA=IAA
        CALL SEMF(1000*IZ+IA,RENUC,REAT)
        AMASS=REAT
      ELSE
        WRITE(6,*) ' IA=',IAA
        STOP ' NUCSC: Wrong mass number.'
      ENDIF
C
C  ****  CM momentum and reduced mass.
C
      CP1=SQRT(EMEV*(EMEV+2.0D0*PMASS))
      SE=SQRT((PMASS+AMASS)**2+2.0D0*AMASS*EMEV)
      PRELC=AMASS*CP1/SE
      W01=SQRT(PMASS**2+PRELC**2)
      W02=SQRT(AMASS**2+PRELC**2)
      RMASS=W01*W02/(W01+W02)
C
C  ****  Generalized atomic units.
C
      RMRE=RMASS/(1.0D-6*REV)
      AUL=(A0B/RMRE)*1.0D13   ! a.u. of length in fm
      AUE=(HREV*RMRE)*1.0D-6  ! a.u. of energy in MeV
      RAUL=1.0D0/AUL
      RAUE=1.0D0/AUE
C
C  ****  Potential parameters.
C
      CALL KDOMP(EMEV,IZ0,IZ,IA)  ! Koning-Delaroche parameterization.
      CALL PROPAR(6)
C
C  ****  Set the potential table using the real potential only.
C
      NV=1000
      ROUT=100.0D0*DBLE(IA)**0.3333333333333D0
      TOL=1.0D-7
      NFIX=0
      NU=-25
      CALL SPLSET(OPR,0.0D0,ROUT,R,RV,TOL,ERR,NDIM,NFIX,NU,NV)
      WRITE(6,'(/A,I5)') '# Potential grid. Number of radii =',NV
      WRITE(6,'(A,1P,E9.1)') '# Spline interpolation error =',ERR
C
      OPEN(8,FILE='voptical.dat')
      CALL PROPAR(8)
      WRITE(8,'(''#'')')
      WRITE(8,'(''# Potential times R (lengths in fm, energies in'',
     1  '' MeV):'')')
      WRITE(8,'(''#'',/''#       r'',10X,''Real V(r)'',6X,
     1  ''Imag V(r)'',5X,''Real Vso(r)'',4X,''Imag Vso(r)'',
     2  /''#'',75(''-''))')
      DO I=1,NV  ! Potential in generalized atomic units.
        RW(I)=OPI(R(I))
        RVSO(I)=OPSOR(R(I))
        RWSO(I)=OPSOI(R(I))
        WRITE(8,1001) R(I),RV(I),RW(I),RVSO(I),RWSO(I)
 1001   FORMAT(1P,10E15.7)
        R(I)=R(I)*RAUL
        RV(I)=RV(I)*RAUL*RAUE
        RW(I)=RW(I)*RAUL*RAUE
        RVSO(I)=RVSO(I)*RAUL*RAUE
        RWSO(I)=RWSO(I)*RAUL*RAUE
      ENDDO
      CLOSE(8)
C
      ECM=PRELC**2/(2.0D0*RMASS)  ! Non-relativistic kinetic energy
      CALL NPWA0(ECM)
C
      RETURN
      END


C  *********************************************************************
C                       SUBROUTINE NPWA0
C  *********************************************************************
      SUBROUTINE NPWA0(ECM)
C
C     Elastic scattering of nucleons by nuclei. Non-relativistic
C  partial-wave analysis for an optical model potential. This subroutine
C  computes phase shifts, and generates tables of the differential cross
C  section and the scattering amplitudes.
C
C  Input arguments:
C     ECM ........ CM kinetic energy of the projectile (in MeV).
C
C     Various unit conversion factors and the potential tables are
C  entered through the named common blocks /UNITSN/ and /FIELDI/,
C  respectively.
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
      COMMON/NCSTAB/SECS,RCS,DCST(NGT),DCSC(NGT),SPOL(NGT),ERROR(NGT)
      DIMENSION DCSSE(NGT),SA(NGT),SB(NGT),SC(NGT),SD(NGT)
C  ****  Generalized atomic units.
      COMMON/UNITSN/EMEV,PMASS,RMASS,AUL,AUE,RAUL,RAUE
C  ****  Potential table.
      COMMON/FIELDI/R(NDIM),RV(NDIM),RW(NDIM),RVSO(NDIM),RWSO(NDIM),NV
      DIMENSION RVT(NDIM),RWT(NDIM)
C  ****  Link with the RADIAL package.
      COMMON/RADWF/RAD(NDIM),P(NDIM),Q(NDIM),NGP,ILAST,IER
      COMMON/RADWFI/PIM(NDIM),QIM(NDIM)
      COMMON/OCOUL/RKR,ETAR,DELTA
C  ****  Phase shifts and partial-wave series coefficients.
      PARAMETER (NDM=25000)
      DIMENSION CXP(NDM),CXM(NDM)
      COMMON/CNPWA1/DP(NDM),DM(NDM),DPJ(NDM),DMJ(NDM)
      COMMON/CNPWA2/CFL(NDM),CGL(NDM),CFM(NDM),CGM(NDM),NPH,NTR
      COMMON/PHCOUL/DELC(NDM),ETA,RK
C
      CI=DCMPLX(0.0D0,1.0D0)
      EPS=1.0D-15
      IF(ECM.LT.10.0D0) THEN
        EPSCUT=1.0D-11
      ELSE
        EPSCUT=1.0D-9
      ENDIF
C
      NGP=NV
      DO I=1,NV
        RAD(I)=R(I)
      ENDDO
C
      WRITE(6,1000) EMEV
 1000 FORMAT(/2X,'Kinetic energy (in LAB) =',1P,E12.5,' MeV')
      E=ECM*RAUE
      IF(E.LT.0.0D0) THEN
        WRITE(6,'(//2X,''Negative energy. Stop.'')')
        STOP 'SPWA0. Negative energy.'
      ENDIF
C
C  ************  Calculation of phase shifts.
C
      L=0
      FSO=DBLE(L)
      DO J=1,NV
        RVT(J)=RV(J)+FSO*RVSO(J)
        RWT(J)=RW(J)+FSO*RWSO(J)
      ENDDO
      CALL ZVINT(R,RVT,RWT,NV)
C
      CALL ZSFREE(E,EPS,PHASER,PHASEI,L,0)
      RK=RKR
      ETA=ETAR
      DP(1)=PHASER
      DPJ(1)=PHASEI
      CXP(1)=EXP(2.0D0*(CI*PHASER-PHASEI))
      DM(1)=0.0D0
      DMJ(1)=0.0D0
      CXM(1)=1.0D0
      WRITE(6,'(3X,I5,1P,3(2X,E13.5,1X,E13.5))')
     1  L,DP(1),DPJ(1),DM(1),DMJ(1)
      DELC(1)=DELTA  ! Coulomb phase shift.
C
      TST=0.0D0
      DO I=2,NDM
        L=I-1
C  ****  J=L+1/2.
        FSO=DBLE(L)
        DO J=1,NV
          RVT(J)=RV(J)+FSO*RVSO(J)
          RWT(J)=RW(J)+FSO*RWSO(J)
        ENDDO
        CALL ZVINT(R,RVT,RWT,NV)
C
        CALL ZSFREE(E,EPS,PHASER,PHASEI,L,0)
        DP(I)=PHASER
        DPJ(I)=PHASEI
        CXP(I)=EXP(2.0D0*(CI*PHASER-PHASEI))
        DELC(I)=DELTA  ! Coulomb phase shift.
C  ****  J=L-1/2.
        FSO=DBLE(-L-1)
        DO J=1,NV
          RVT(J)=RV(J)+FSO*RVSO(J)
          RWT(J)=RW(J)+FSO*RWSO(J)
        ENDDO
        CALL ZVINT(R,RVT,RWT,NV)
        CALL ZSFREE(E,EPS,PHASER,PHASEI,L,0)
        DM(I)=PHASER
        DMJ(I)=PHASEI
        CXM(I)=EXP(2.0D0*(CI*PHASER-PHASEI))
        TST=MAX(ABS(DP(I)),ABS(DM(I)),ABS(DP(I-1)),ABS(DM(I-1)))
        NPH=I
        WRITE(6,'(3X,I5,1P,3(2X,E13.5,1X,E13.5))')
     1    L,DP(I),DPJ(I),DM(I),DMJ(I)
        IF(TST.LT.EPSCUT) GO TO 1
C  ****  When the last phase shift (spin up) differs in more than 20 per
C  cent from the quadratic extrapolation, accumulated roundoff errors
C  may be important and the calculation of phase shifts is discontinued.
        IF(I.GT.500) THEN
          DPEXT=DP(I-3)+3.0D0*(DP(I-1)-DP(I-2))
          DPMAX=MAX(ABS(DP(I-3)),ABS(DP(I-2)),ABS(DP(I-1)),ABS(DP(I)))
          IF(ABS(DP(I)-DPEXT).GT.0.20D0*DPMAX) THEN
            NPH=I-1
            WRITE(6,1704)
 1704 FORMAT(/2X,'WARNING: Possible accumulation of round-off errors.')
            GO TO 1
          ENDIF
          DPEXT=DM(I-3)+3.0D0*(DM(I-1)-DM(I-2))
          DPMAX=MAX(ABS(DM(I-3)),ABS(DM(I-2)),ABS(DM(I-1)),ABS(DM(I)))
          IF(ABS(DM(I)-DPEXT).GT.0.20D0*DPMAX) THEN
            NPH=I-1
            WRITE(6,1004)
            GO TO 1
          ENDIF
        ENDIF
      ENDDO
C
C  ************  Coefficients in the partial-wave expansion.
C
 1    CONTINUE
      OPEN(UNIT=98,FILE='npwa.dat')
      WRITE(98,1001)
 1001 FORMAT('#',/'# Subroutine NPWA0. Elastic collisions of ',
     1  'nucleons and nuclei')
      CALL PROPAR(98)
      WRITE(98,1101) ETA
 1101 FORMAT('# Sommerfeld''s parameter (eta) =',1P,E13.5)
C
      WRITE(98,1002)
 1002 FORMAT('#',/'# Calculated phase shifts:',/'#')
      WRITE(98,1003)
 1003 FORMAT('#',7X,'------- Spin UP -------',4X,
     1  '------ Spin DOWN ------',6X,'Coulomb',/'#',3X,'L',4X,
     2  'Re(phase)    Im(phase)',5X,'Re(phase)    Im(phase)',
     3  /'#',73('-'))

      CFACT=1.0D0/(2.0D0*CI*RK)
      CXPC=CDEXP(2.0D0*CI*DELC(1))
      CFL(1)=CXPC*(CXP(1)-1.0D0)*CFACT
      CGL(1)=0.0D0
      WRITE(98,1004) 0,DP(1),DPJ(1),DM(1),DMJ(1),DELC(1)
      DO I=2,NPH
        L=I-1
        CXPC=CDEXP(2.0D0*CI*DELC(I))
        CFL(I)=CXPC*((L+1)*(CXP(I)-1.0D0)+L*(CXM(I)-1.0D0))*CFACT
        CGL(I)=CXPC*(CXM(I)-CXP(I))*CFACT
        WRITE(98,1004) L,DP(I),DPJ(I),DM(I),DMJ(I),DELC(I)
      ENDDO
 1004 FORMAT(I5,1P,3(1X,E13.5,E13.5))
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
      WRITE(98,1005)
 1005 FORMAT('#',/'#',/'# Scattering amplitudes:',30X,
     1  'MU=(1-COS(THETA))/2',/'#')
      WRITE(98,1006)
 1006 FORMAT('#   Angle',8X,'MU',11X,'Direct ampli',
     1  'tude',10X,'Spin-flip amplitude',6X,'Error',/'#',3X,'(deg)',
     2  28X,'(fm)',23X,'(fm)',/'#',87('-'))
C
      OPEN(88,FILE='ndcs.dat')
      WRITE(88,'(''# **** Partial-wave analysis (NPWA0) '',43(''*''))')
      CALL PROPAR(88)
      WRITE(88,'(''#'')')
      WRITE(88,'(''# Differential cross sections (in CM):'',17X,
     1  ''MU=(1-COS(THETA))/2'')')
      WRITE(88,'(''#'',/''#   THETA'',9X,''MU'',11X,''DCS'',
     1  7X,''DCS-Ruth'',7X,''Spin'',
     2  7X,''Error'',/''#   (deg)'',20X,''(mb/sr)'',6X,''(mb/sr)'',
     3  5X,''polarizat.'',/''#'',73(''-''))')
      FACT=AUL**2*1.0D1  ! (a.u. of length)^2 to milibarn (mb).
C
      DO I=1,NTAB
        THR=TH(I)*PI/180.0D0
        CALL NPWA(THR,CF,CG,CFCOUL,DCS,SPL,ERRF,ERRG)
        IF(MAX(ERRF,ERRG).GT.0.95D0) THEN
          ERR=1.0D0
        ELSE
          ACF=ABS(CF+CFCOUL)**2
          ACG=ABS(CG)**2
          ERR=2.0D0*(ACF*ERRF+ACG*ERRG)/MAX(DCS,1.0D-45)
        ENDIF
        DCST(I)=DCS
        DCSSE(I)=CDABS(CF)**2+CDABS(CG)**2
        DCSC(I)=CDABS(CFCOUL)**2
        ERROR(I)=MAX(ERR,1.0D-7)
        SPOL(I)=SPL
        IF(XT(I).GT.7.5D-11.OR.ABS(ETA).LT.1.0D-35) THEN
          WRITE(98,1007) TH(I),XT(I),(CF+CFCOUL)*AUL,CG*AUL,ERROR(I)
          WRITE(88,1008) TH(I),XT(I),DCST(I)*FACT,
     1      DCSC(I)*FACT,SPOL(I),ERROR(I)
 1007     FORMAT(1X,1P,E11.4,E13.5,2(1X,E13.5,E13.5),E9.1)
 1008     FORMAT(1X,1P,E11.4,E13.5,3E13.5,E9.1)
        ENDIF
      ENDDO
C
C  ************  Total nuclear-elastic and reaction cross sections.
C
      SECS=ABS(1.0D0-CXP(1))**2
      RCS=1.0D0-ABS(CXP(1))**2
      SECSO=0.0D0
      RCSO=0.0D0
      TST1=0.0D0
      TST2=0.0D0
      INC=3
      DO I=2,NPH
        L=I-1
        DECS=(L+1)*ABS(1.0D0-CXP(I))**2+L*ABS(1.0D0-CXM(I))**2
        DRCS=(L+1)*(1.0D0-ABS(CXP(I))**2)+L*(1.0D0-ABS(CXM(I))**2)
        SECS=SECS+DECS
        RCS=RCS+DRCS
C  ****  Convergence test.
        IF(MOD(L,INC).EQ.0) THEN
          TST1=ABS(SECS-SECSO)/(ABS(SECS)+1.0D-35)
          TST2=ABS(RCS-RCSO)/(ABS(RCS)+1.0D-35)
          SECSO=SECS
          RCSO=RCS
        ENDIF
      ENDDO
      TST=MAX(TST1,TST2)
      IF(TST.GT.1.0D-5.AND.NPH.GT.40) THEN
        WRITE(98,1009) TST
        WRITE(6,1009) TST
 1009   FORMAT(/2X,'WARNING (in SPWA0): TST =',1P,E11.4,
     1    '. Check convergence.')
      ENDIF
      SECS=(PI/RK**2)*SECS*FACT
      RCS=(PI/RK**2)*RCS*FACT
C
C  ****  The SE DCS is evaluated from the DCS table.
C
      CALL SPLINE(XT,DCSSE,SA,SB,SC,SD,0.0D0,0.0D0,NTAB)
      SECS0=FOURPI*SPLINT(XT,SA,SB,SC,SD,0.0D0,1.0D0,NTAB,0)*FACT
      TST1=ABS(SECS-SECS0)/(ABS(SECS)+1.0D-35)
      WRITE(98,1010) SECS,SECS0,TST1
      WRITE(88,1010) SECS,SECS0,TST1
      WRITE(6,1010) SECS,SECS0,TST1
 1010 FORMAT('#',/'# Nuclear elastic cross section =',1P,E12.5,' mb',
     1       /'#                From DCS table =',E12.5,
     2       ' (Rel. dif. =',E8.1,')')
      IF(TST1.GT.0.1D0) SECS=0.0D0
      WRITE(6,1011) RCS
      WRITE(98,1011) RCS
      WRITE(88,1011) RCS
 1011 FORMAT('#',/'#        Reaction cross section =',1P,E12.5,' mb')
C
      WRITE(88,'(''#'')')
      WRITE(88,'(''# **** Partial-wave analysis (NPWA0) '',43(''*''))')
      CLOSE(UNIT=88)
      WRITE(98,1012)
 1012 FORMAT('#',/'# **** NPWA0 ended ')
      CLOSE(UNIT=98)
C
C  ****  Output cross sections and DCSs in cm^2.
C
      AUCM2=(AUL*1.0D-13)**2  ! (a.u. of length)^2 in cm^2.
      SECS=SECS*AUCM2
      RCS=RCS*AUCM2
      DO I=1,NTAB
        DCST(I)=DCST(I)*AUCM2
        DCSC(I)=DCSC(I)*AUCM2
      ENDDO
C
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE NPWA
C  *********************************************************************
      SUBROUTINE NPWA(TH,CF,CG,CFCOUL,DCS,SPL,ERRF,ERRG)
C
C     This subroutine gives various elastic scattering functions at the
C  scattering angle TH (in radians) computed from the phase shifts.
C  It should be previously initialized by calling subroutine NPWA0.
C
C  Input argument:
C     TH ....... scattering angle (in rad)
C
C  Output arguments:
C     CF ....... F scattering amplitude.
C     CG ....... G scattering amplitude.
C     CFCOUL ... Coulomb scattering amplitude.
C     DCS ...... differential cross section.
C     SPL ...... spin polarization, Sherman function.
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
      COMMON/CNPWA1/DP(NDM),DM(NDM),DPJ(NDM),DMJ(NDM)
      COMMON/CNPWA2/CFL(NDM),CGL(NDM),CFM(NDM),CGM(NDM),NPH,NTR
      COMMON/PHCOUL/DELC(NDM),ETA,RK
C
      CI=DCMPLX(0.0D0,1.0D0)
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
C  ****  Coulomb scattering amplitude.
C
      IF(ABS(ETA).LT.1.0D-35) THEN
        CFCOUL=0.0D0
      ELSE
        IF(RMU.GT.7.5D-11) THEN
          CFCOUL=-ETA*EXP(2*CI*DELC(1)-CI*ETA*LOG(RMU))
     1      /(2.0D0*RK*RMU)
        ELSE  ! Protection against divergence at TH=0.
          CFCOUL=-ETA*EXP(2*CI*DELC(1)-CI*ETA*LOG(1.0D-9))
     1      /(2.0D0*RK*1.0D-9)
        ENDIF
      ENDIF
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
          P3=((L+L-1)*X*P2-(L-1)*P1)/L
          IF(LRED) THEN
            CF=CF+CFM(I)*P3
          ELSE
            CF=CF+CFL(I)*P3
          ENDIF
C  ****  Convergence test.
          IF(L.LT.40) THEN
            INC=2
          ELSE IF(L.LT.100) THEN
            INC=4
          ELSE
            INC=8
          ENDIF
          IF(MOD(L,INC).EQ.0) THEN
            TST=ABS(CF-CFO)/MAX(ABS(CF),1.0D-45)
            IF(TST.LT.TOL.AND.L.GT.100) GO TO 1
            CFO=CF
          ENDIF
        ENDDO
      ELSE
        TST=0.0D0
      ENDIF
 1    CONTINUE
      CF=CF*FACT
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
            P3=((L+L-1)*X*P2-L*P1)/(L-1)
            IF(LRED) THEN
              CG=CG+CGM(I)*P3
            ELSE
              CG=CG+CGL(I)*P3
            ENDIF
C  ****  Convergence test.
            IF(L.LT.10) THEN
              INC=2
            ELSE IF(L.LT.200) THEN
              INC=4
            ELSE
              INC=16
            ENDIF
            IF(MOD(L,INC).EQ.0) THEN
              TST=ABS(CG-CGO)/MAX(ABS(CG),1.0D-45)
              IF(TST.LT.TOL.AND.L.GT.10) GO TO 2
              CGO=CG
            ENDIF
          ENDDO
        ELSE
          TST=0.0D0
        ENDIF
 2      CONTINUE
        CG=Y*CG*FACT
        ERRG=TST
      ENDIF
C
C  ****  Differential cross section (unpolarized beam).
C
      ACF=ABS(CF+CFCOUL)**2
      ACG=ABS(CG)**2
      DCS=ACF+ACG
C
      ERR=2.0D0*(ACF*ERRF+ACG*ERRG)/MAX(DCS,1.0D-45)
      IF(LRED) THEN
        IF(ERR.GT.0.10D0) THEN
          CF=0.0D0
          CG=0.0D0
          ERRF=1.0D0
          ERRG=1.0D0
          DCS=1.0D-45
          SPL=1.0D-45
          RETURN
        ENDIF
      ENDIF
C
C  ****  Asymmetry function.
C
      CSPL1=CI*(CF+CFCOUL)*DCONJG(CG)
      CSPL2=CI*CG*DCONJG(CF+CFCOUL)
      TST=ABS(CSPL1-CSPL2)/MAX(ABS(CSPL1),1.0D-45)
      IF(TST.GT.1.0D-3.AND.ERR.LT.0.01D0) THEN
        SPL=(CSPL1-CSPL2)/DCS
      ELSE
        SPL=0.0D0
      ENDIF
      RETURN
      END


C  *********************************************************************
C                       OPTICAL-MODEL POTENTIAL
C  *********************************************************************
C  The following subroutines define a phenomenological optical-model
C  potential for interactions of neutrons and protons with nuclei. The
C  functions OPR(R), OPI(R), OPSOR(R), and OPSOI(R) give the values of
C  the various components of the potential at R.
C
C  ****  Energies in MeV, and lengths in fermis (1 fm = 1.0E-13 cm).
C
C  Reference:
C  - A.J. Koning and J.P. Delaroche, 'Local and global nucleon optical
C    models from 1 keV to 200 MeV", Nucl. Phys. A 713 (2003) 231–310.
C
C  *********************************************************************
C                       SUBROUTINE KDOMP
C  *********************************************************************
      SUBROUTINE KDOMP(E,IZ0,IZ,IA)
C
C  Global optical-model potential for scattering of nucleons by nuclei.
C
C  Input parameters:
C     E ............. kinetic energy (in MeV) of the projectile in LAB,
C     IZ0 ........... charge number of the projectile,
C     IZ ............ atomic number of the target nucleus,
C     IA ............ mass number of the target nucleus.
C
C  Output values (through common /COMPAR/):
C     ZT ............ product of charges of projectile and target,
C     RC ............ Coulomb radius,
C     VV,RV,AV ...... real volume pot., radius, diffusness,
C     VD,RVD,AVD .... real surface pot., radius, diffusness,
C     WV,RW,AW ...... imaginary volume pot., radius, diffusness,
C     WD,RWD,AWD .... imaginary surface pot., radius, diffusness,
C     VSO,RVSO,AVSO ... real spin-orbit pot., radius, diffusness,
C     WSO,RWSO,AWSO ... imaginary spin-orbit pot., radius, diffusness.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (A0B=5.2917721092D-9)  ! Bohr radius (cm)
      PARAMETER (HREV=27.21138505D0)  ! Hartree energy (eV)
C  ****  Potential parameters.
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
      COMMON/COMPAI/EI,A13,JZ0,JZ,JA
C
      IF(IZ0.NE.0.AND.IZ0.NE.1) THEN
        WRITE(6,*) ' IZ0=',IZ0
        STOP ' KDOMP: Wrong projectile type.'
      ENDIF
C
      ECH2=(HREV*1.0D-6)*(A0B*1.0D13)  ! e^2 in MeV*fm.
      EI=E
      ET=MAX(0.001D0,MIN(EI,300.0D0))
      JZ0=IZ0
      JZ=IZ
      JA=IA
      A=IA
      IN=IA-IZ
      A13=A**(1.0D0/3.0D0)
      ANZ=DBLE(IN-IZ)/A
      ZT=DBLE(IZ0*IZ)*ECH2
C  ****  Initialization and common parameters.
      RV=1.3039D0-0.4054D0/A13
      AV=0.6778D0-1.487D-4*A
      RW=RV
      AW=AV
      EF=0.0D0
      V1=0.0D0
      V2=0.0D0
      V3=0.0D0
      V4=7.0D-9
      W1=0.0D0
      W2=73.55D0+0.0795D0*A
      RVD=1.3424D0-0.01585D0*A13
      RWD=RVD
      VD=0.0D0
      D1=0.0D0
      D2=0.0180D0+3.802D-3/(1.0D0+EXP((A-156.D0)/8.D0))
      D3=11.5D0
      VSO1=5.922D0+0.0030D0*A
      VSO2=0.0040D0
      RVSO=1.1854D0-0.647D0/A13
      RWSO=RVSO
      AVSO=0.59D0
      AWSO=AVSO
      WSO1=-3.1D0
      WSO2=160.0D0
C
C  ****  Neutrons.
C
      IF (IZ0.EQ.0) THEN
        EF=-11.2814D0+0.02646D0*A
        V1=59.30D0-21.0D0*ANZ-0.024D0*A
        V2=7.228D-3-1.48D-6*A
        V3=1.994D-5-2.0D-8*A
        W1=12.195D0+0.0167D0*A
        D1=16.0D0-16.0D0*ANZ
        AVD=0.5446D0-1.656D-4*A
        AWD=AVD
        RC=0.0D0
      ENDIF
C
C  ****  Protons.
C
      IF (IZ0.EQ.1) THEN
        EF=-8.4075D0+0.01378D0*A
        V1=59.30D0+21.0D0*ANZ-0.024D0*A
        V2=7.067D-3+4.23D-6*A
        V3=1.729D-5+1.136D-8*A
        W1=14.667D0+0.009629D0*A
        AVD=0.5187D0+5.205D-4*A
        AWD=AVD
        D1=16.0D0+16.0*ANZ
        RC=1.198D0+0.697D0/A13**2+12.994D0/A13**5
      ENDIF
C
      F=ET-EF
      IF (IZ0.EQ.0) THEN
        VCOUL=0.0D0
      ELSE
        VC=1.73D0*DBLE(IZ)/(RC*A13)
        VCOUL=VC*V1*(V2-2.0D0*V3*F+3.0D0*V4*F*F)
      ENDIF
      VV=-(V1*(1.0D0-V2*F+V3*F**2-V4*F**3)+VCOUL)
      WV=-W1*F**2/(F**2+W2**2)
      VD=0.0D0
      WD=D1*F**2*EXP(-D2*F)/(F**2+D3**2)
      VSO=VSO1*EXP(-VSO2*F)
      WSO=WSO1*F**2/(F**2+WSO2**2)
C
      RC=RC*A13
      RV=RV*A13
      RVD=RVD*A13
      RW=RW*A13
      RWD=RWD*A13
      RVSO=RVSO*A13
      RWSO=RWSO*A13
      RETURN
      END
C  *********************************************************************
C                       SUBROUTINE PROPAR
C  *********************************************************************
      SUBROUTINE PROPAR(IW)
C     Prints the potential parameters.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
      COMMON/COMPAI/EI,A13,JZ0,JZ,JA
C
      F=1.0D0/A13
      WRITE(IW,'(A)') '#'
      IF(JZ0.EQ.0) THEN
        WRITE(IW,'(A)') '# Projectile: neutron'
      ELSE IF(JZ0.EQ.1) THEN
        WRITE(IW,'(A)') '# Projectile: proton'
      ELSE
        WRITE(IW,'(1X,A)') '# Projectile not defined.'
        STOP 'The projectile must be a proton or a neutron.'
      ENDIF
      WRITE(IW,'(A,1P,E12.5,A)') '# Kinetic energy (in LAB) =',EI,
     1 ' MeV'
C
      IF(EI.LT.0.001D0.OR.EI.GT.200.0D0) THEN
        ET=MAX(0.001D0,MIN(EI,300.0D0))
        WRITE(IW,'(A)') '#'
        WRITE(IW,'(A,A)') '# Warning KDOMP: The optical-model poten',
     1    'tial should only be used for'
        WRITE(IW,'(A,16X,A,A)') '#','nucleons with energies from ',
     1    '1 keV to 200 MeV.'
        WRITE(IW,'(A,16X,A,A,1P,E12.5,A)') '#','Potential parameters ',
     1    'evaluated at E =',ET,' MeV.'
      ENDIF
      WRITE(IW,'(A)') '#'
      WRITE(IW,'(A,I3,A,I4)') '# Target nucleus: Z =',JZ,',  A =',JA
      WRITE(IW,'(A)') '#'
      WRITE(IW,'(A)') '# Optical potential parameters (in MeV and fm):'
      WRITE(IW,'(A,1P,3E13.5)') '#            ZT, rc =',ZT,RC*F
      WRITE(IW,'(A,1P,3E13.5)') '#        Vv, rv, av =',VV,RV*F,AV
      WRITE(IW,'(A,1P,3E13.5)') '#      Vd, rvd, avd =',VD,RVD*F,AVD
      WRITE(IW,'(A,1P,3E13.5)') '#        Wv, rw, aw =',WV,RW*F,AW
      WRITE(IW,'(A,1P,3E13.5)') '#      Wd, rwd, awd =',WD,RWD*F,AWD
      WRITE(IW,'(A,1P,3E13.5)') '#   Vso, rvso, avso =',VSO,RVSO*F,AVSO
      WRITE(IW,'(A,1P,3E13.5)') '#   Wso, rwso, awso =',WSO,RWSO*F,AWSO
      WRITE(IW,'(A)') '#'
      RETURN
      END
C  *********************************************************************
C                       OPTICAL POTENTIAL AT R
C  *********************************************************************
      FUNCTION OPR(R)
C     Real (non spin-orbit) potential, multiplied by R.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
C  ****  Coulomb.
      IF(R.LT.RC) THEN
        OPR=ZT*(0.5D0*R/RC)*(3.0D0-(R/RC)**2)
      ELSE
        OPR=ZT
      ENDIF
C  ****  Volume.
      X=(R-RV)/AV
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPR=OPR+R*VV*WSX
C  ****  Surface.
      X=(R-RVD)/AVD
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPR=OPR+R*VD*4.0D0*WSX*(WSX-1.0D0)
      IF(ABS(OPR).LT.1.0D-50) OPR=0.0D0
      RETURN
      END
C  *********************************************************************
      FUNCTION OPI(R)
C     Imaginary (non spin-orbit) potential, multiplied by R.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
C  ****  Volume.
      X=(R-RW)/AW
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPI=R*WV*WSX
C  ****  Surface.
      X=(R-RWD)/AWD
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPI=OPI+R*WD*4.0D0*WSX*(WSX-1.0D0)
      IF(ABS(OPI).LT.1.0D-50) OPI=0.0D0
      RETURN
      END
C  *********************************************************************
      FUNCTION OPSOR(R)
C     Real spin-orbit potential, multiplied by R.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
      RLP2=1.429502D0**2  ! Pion reduced wavelength squared.
C
      X=(R-RVSO)/AVSO
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPSOR=VSO*RLP2*WSX*(WSX-1.0D0)/AVSO
      IF(ABS(OPSOR).LT.1.0D-50) OPSOR=0.0D0
      RETURN
      END
C  *********************************************************************
      FUNCTION OPSOI(R)
C     Imaginary spin-orbit potential, multiplied by R.
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      COMMON/COMPAR/ZT,RC,VV,RV,AV,VD,RVD,AVD,WV,RW,AW,WD,RWD,AWD,
     1  VSO,RVSO,AVSO,WSO,RWSO,AWSO
      RLP2=1.429502D0**2  ! Pion reduced wavelength squared.
C
      X=(R-RWSO)/AWSO
      IF(X.LT.85.0D0) THEN
        WSX=1.0D0/(1.0D0+EXP(X))
      ELSE
        WSX=EXP(-X)
      ENDIF
      OPSOI=WSO*RLP2*WSX*(WSX-1.0D0)/AWSO
      IF(ABS(OPSOI).LT.1.0D-50) OPSOI=0.0D0
      RETURN
      END


C  *********************************************************************
C                       SUBROUTINE SEMF
C  *********************************************************************
      SUBROUTINE SEMF(IZA,RENUC,REAT)
C
C     This subroutine gives the rest energies (masses times c^2) of the
C  nucleus (RENUC) and of the neutral atom (REAT) of the isotope with
C  atomic number IZ and mass number IA, IZA=1000*IZ+IA. Output energies
C  in eV.
C
C  References:
C  - G. Royer and C. Gautier, 'Coefficients and terms of the liquid
C    drop model and the mass formula', Phys. Rev. C 73 (2006) 067302.
C  - D. Lunney, J.M. Pearson, and C. Thibault, 'Recent trends in the
C    determination of nuclear masses', Revs. Mod. Phys. 75 (2003)
C    1021-1082.
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (HREV=27.21138505D0)  ! Hartree energy (eV).
      PARAMETER (A0B=5.2917721092D-9)  ! Bohr radius (cm).
      PARAMETER (AMU=9.314940023D8)  ! Unified atomic mass unit (eV).
      PARAMETER (UMP=1.007276466812D0)  ! Proton mass (AMU).
      PARAMETER (UMN=1.00866491600D0)  ! Neutron mass (AMU).
      PARAMETER (UME=5.4857990946D-4)  ! Electron mass (AMU).
C
      IF(IZA.LT.0.OR.IZA.GT.99999) THEN
        WRITE(6,*) ' IZA =',IZA
        WRITE(6,'(A)') ' Wrong atomic&mass number.'
        STOP 'SEMF: Wrong atomic&mass number.'
      ENDIF
C
      IF(IZA.EQ.0) THEN  ! Gamma.
        RENUC=0.0D0
        REAT=0.0D0
        RETURN
      ELSE IF(IZA.EQ.1) THEN  ! Neutron.
        RENUC=UMN*AMU
        REAT=RENUC
        RETURN
      ELSE IF(IZA.EQ.1001) THEN  ! Proton.
        RENUC=UMP*AMU
        REAT=RENUC+UME*AMU-13.5981D0
        RETURN
      ELSE IF(IZA.EQ.1002) THEN  ! Deuteron.
        RENUC=2.01355321271D0*AMU
        REAT=RENUC+UME*AMU-13.5981D0
        RETURN
      ELSE IF(IZA.EQ.1003) THEN  ! Triton.
        RENUC=3.015500713D0*AMU
        REAT=RENUC+UME*AMU-13.5981D0
        RETURN
      ELSE IF(IZA.EQ.2003) THEN  !  3He.
        RENUC=3.01493223469D0*AMU
        REAT=RENUC+2.0D0*UME*AMU-24.588D0
        RETURN
      ELSE IF(IZA.EQ.2004) THEN  ! Alpha.
        RENUC=4.0015061747D0*AMU
        REAT=RENUC+2.0D0*UME*AMU-24.588D0
        RETURN
      ENDIF
C
      IZ=IZA/1000
      IA=IZA-IZ*1000
C
      IF(IZ.LT.1.OR.IZ.GT.99) THEN
        WRITE(6,*) ' IZA =',IZA
        WRITE(6,*) ' IZ =',IZ
        WRITE(6,'(A)') ' Wrong atomic number.'
        STOP 'SEMF: Wrong atomic number.'
      ENDIF
      IF(IA.LT.1.OR.IA.GT.295) THEN
        WRITE(6,*) ' IZA =',IZA
        WRITE(6,*) ' IA =',IA
        WRITE(6,'(A)') ' Wrong mass number'
        STOP 'SEMF: Wrong mass number.'
      ENDIF
C
      Z=IZ
      A=IA
      RN=IA-IZ
      RI=(RN-Z)/A
      A13=A**(1.0D0/3.0D0)
      R0=1.2181D-13*A13
      BENUC=15.7335D6*(1.0D0-1.6949D0*RI**2)*A
     1  -17.8048D6*(1.0D0-1.0884D0*RI**2)*A13**2
     2  -0.6D0*(HREV*A0B/R0)*Z**2
      IF(MOD(IA,2).EQ.0) THEN  ! Epair.
        IF(MOD(IZ,2).EQ.0) THEN
          BENUC=BENUC+11.0D6/SQRT(A)
        ELSE
          BENUC=BENUC-11.0D6/SQRT(A)
        ENDIF
      ENDIF
      RENUC=(Z*UMP+(A-Z)*UMN)*AMU-BENUC
C
      BEZ=14.4381D0*Z**2.39D0+1.55468D-6*Z**5.35D0
      REAT=RENUC+Z*UME*AMU-BEZ
      RETURN
      END
