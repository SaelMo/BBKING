C
C   PROGRAM ZDEMORAD (demo for subroutine package RADIAL)
C
C     This program solves the radial wave equations for free states
C  (E>0) of a complex optical potential.
C
      INCLUDE 'radial.f'  ! File included to simplify compilation.
C
C  NB: RADIAL must be compiled first to make global parameters available
C      to other subprograms.
C
C  *********************************************************************
C                       MAIN PROGRAM
C  *********************************************************************
C
C     Solves the radial wave equations for the analytical potentials
C  defined by functions VPOTR and VPOTI.
C
      USE CONSTANTS
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      CHARACTER*16 FILEN
      PARAMETER (PI=3.1415926535897932D0)
      DIMENSION DR0(NDIM)  ! Outout from SGRID.
C  ****  Input potentials.
      DIMENSION R0(NDIM),RV0(NDIM),RW0(NDIM)
C  ****  Output radial functions.
      COMMON/RADWF/RAD(NDIM),P(NDIM),Q(NDIM),NGP,ILAST,IER
      COMMON/RADWFI/PIM(NDIM),QIM(NDIM)
C  ****  Coulomb wave function parameters.
      COMMON/OCOUL/WAVNUM,ETA,DELTA
C
      EXTERNAL VPOTR
C
C  ****  Set the potential grid using the real potential only.
      NV=500
      ROUT=5.0D0
      TOL=1.0D-7
      NFIX=0
      NU=-25
      CALL SPLSET(VPOTR,0.0D0,ROUT,R0,RV0,TOL,ERR,NDIM,NFIX,NU,NV)
      WRITE(6,'(/A,I5)') ' # Potential grid. Number of radii =',NV
      WRITE(6,'(A,1P,E9.1)') ' # Spline interpolation error =',ERR
      DO I=1,NV  ! Complex potential.
        RW0(I)=VPOTI(R0(I))
      ENDDO
C
C  ****  Spline interpolation of the potentials.
      CALL ZVINT(R0,RV0,RW0,NV)
      RANGE=VRANGE()
      WRITE(6,'(A,1P,E9.1)') ' # Range of the potential =',RANGE
C
C
C -\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-\/-
C  ****  Print tables of the potential functions and their interpolating
C        splines.
C
      OPEN(8,FILE='potential.dat')
      WRITE(8,'(A)') '# Potential function.'
      WRITE(8,'(''#'',2X,''r'',13X,''r*V(r)'',8X,''r*W(r)'')')
      DO I=1,NV
        WRITE(8,'(1X,1P,3E14.6,2E10.1)') R0(I),RV0(I),RW0(I)
      ENDDO
      CLOSE(8)
C
      OPEN(8,FILE='pot-spline.dat')
      WRITE(8,'(A)') '# Interpolated potential function.'
      WRITE(8,'(''#'',2X,''r'',13X,''r*V(r)'',8X,''r*W(r)'')')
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
            CALL ZRVSPL(RINT,RVS,RWS)
            WRITE(8,'(1X,1P,3E14.6)') RINT,RVS,RWS
          ENDDO
        ELSE
          RINT=R0(I)*(1.0D0-1.0D-12)
          CALL ZRVSPL(RINT,RVS,RWS)
          WRITE(8,'(1X,1P,3E14.6,''  #'')') RINT,RVS,RWS
        ENDIF
      ENDDO
      CLOSE(8)
C -/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-/\-
C
C
C  ************  Calculation of radial functions.
C
 10   CONTINUE
      WRITE(6,*) '  '
      WRITE(6,*) ' Select one option ...'
      WRITE(6,*) '   1: Schrodinger free state,'
      WRITE(6,*) '   2: Dirac free state.'
      READ(5,*,ERR=10) IOPT
      IF(IOPT.LT.0) STOP
      IF(IOPT.GT.2) GO TO 10
      WRITE(6,*) '  '
C
C  ****  Schrodinger equation. Free state.
C
      IF(IOPT.EQ.1) THEN
        WRITE(6,*) ' Enter E, L and EPS ...'
        READ(5,*,ERR=10) E,L,EPS
        EPS=MAX(EPS,1.0D-15)
        IF(E.LT.0.0D0) THEN
          WRITE(6,'(A,1P,E14.6)') '  E =',E
          WRITE(6,'(A)') '  The energy must be positive.'
          WRITE(6,'(/2X,''Press any key to continue...'')')
          READ(5,*)
          GO TO 10
        ENDIF
        IF(L.LT.0) THEN
          WRITE(6,'(A,I5)') '  L =',L
          WRITE(6,'(A)') '  L must be a non-negative integer.'
          WRITE(6,'(/2X,''Press any key to continue...'')')
          READ(5,*)
          GO TO 10
        ENDIF
C
        NGP=2000
        R2=1.0D-4
        WAVEL=2.0D0*PI/SQRT(E+E)
        DRN=WAVEL/40.0D0
        RN=RANGE+10.0D0*WAVEL
        CALL SGRID(RAD,DR0,RN,R2,DRN,NGP,NDIM,IERS)
        IF(IERS.NE.0) STOP 'Error in the grid definition (SF).'
C
        CALL ZSFREE(E,EPS,PHASER,PHASEI,L,1)
        IF(IER.NE.0) THEN
          WRITE(6,'(A,I3)') 'Error in ZSFREE. IER =',IER
          GO TO 10
        ENDIF
        WRITE(6,1100)
 1100   FORMAT(' # **** Schrodinger equation, complex potentials.')
        WRITE(6,1101) E,L,EPS,PHASER,PHASEI,DELTA,ETA
 1101   FORMAT(1P,
     1     ' #',6X,'Free state: E=',E13.6,', L=',I4,'  (EPS=',E8.1,')',
     2    /' #',6X,'  Inner phase shift=',E22.15,' + CI*',E22.15,
     3    /' #',6X,'Coulomb phase shift=',E22.15,'  (ETA=',E13.6,')')
        WRITE(6,1102) ILAST,RAD(ILAST)
 1102   FORMAT(' #',6X,'Matching radius: RAD(',I5,')=',1P,E22.15)
        FILEN='schrodinger.dat'
C
C  ****  Dirac equation. Free state.
C
      ELSE IF(IOPT.EQ.2) THEN
        WRITE(6,*) ' Enter E, K and EPS ...'
        READ(5,*,ERR=10) E,K,EPS
        EPS=MAX(EPS,1.0D-15)
        IF(E.LT.0.0D0) THEN
          WRITE(6,'(A,1P,E14.6)') '  E =',E
          WRITE(6,'(A)') '  The energy must be positive.'
          WRITE(6,'(/2X,''Press any key to continue...'')')
          READ(5,*)
          GO TO 10
        ENDIF
        IF(K.EQ.0) THEN
          WRITE(6,'(A,I5)') '  K =',K
          WRITE(6,'(A)') '  K must be an integer different from 0.'
          WRITE(6,'(/2X,''Press any key to continue...'')')
          READ(5,*)
          GO TO 10
        ENDIF
C
        IF(K.LT.0) THEN
          L=-K-1
        ELSE
          L=K
        ENDIF
C
        NGP=2000
        R2=1.0D-4
        WAVEL=2.0D0*PI/SQRT(E*(2.0D0+E/SL**2))
        DRN=WAVEL/40.0D0
        RN=RANGE+10.0D0*WAVEL
        CALL SGRID(RAD,DR0,RN,R2,DRN,NGP,NDIM,IERS)
        IF(IERS.NE.0) STOP 'Error in the grid definition (DF).'
C
        CALL ZDFREE(E,EPS,PHASER,PHASEI,K,1)
        IF(IER.NE.0) THEN
          WRITE(6,'(A,I3)') 'Error in ZSFREE. IER =',IER
          GO TO 10
        ENDIF
        WRITE(6,1200)
 1200   FORMAT(' # **** Dirac equation, complex potentials. ')
        WRITE(6,1201) E,K,EPS,PHASER,PHASEI,DELTA,ETA
 1201   FORMAT(1P,
     1     ' #',6X,'Free state: E=',E13.6,', K=',I4,'  (EPS=',E8.1,')',
     2    /' #',6X,'  Inner phase shift=',E22.15,' + CI*',E22.15,
     3    /' #',6X,'Coulomb phase shift=',E22.15,'  (ETA=',E13.6,')')
        WRITE(6,1102) ILAST,RAD(ILAST)
        FILEN='dirac.dat'
      ELSE
        GO TO 10
      ENDIF
C
C  ****  Radial wave functions printed in output file.
C
*     READ(5,'(A)') FILEN  ! Uncomment to select the output filename.
      OPEN(10,FILE=FILEN)
 1301 FORMAT(1X,'# Radial wave functions calculated by RADIAL.')
      WRITE(10,1301)
      IF(IOPT.EQ.1) THEN
        WRITE(10,1100)
        WRITE(10,1101) E,L,EPS,PHASER,PHASEI,DELTA,ETA
      ELSE
        WRITE(10,1200)
        WRITE(10,1201) E,L,EPS,PHASER,PHASEI,DELTA,ETA
      ENDIF
      WRITE(10,1102) ILAST,RAD(ILAST)
C
      WRITE(10,1302)
 1302 FORMAT(1X,'#',7X,'R',17X,'P(R)+CI*PIM(R)',18X,'Q(R)+CI*QIM(R)')
      DO I=1,NGP
C  ----  Do not print values less than 1.0D-99  ------------------------
        IF(ABS(P(I)).LT.1.0D-98) P(I)=0.0D0
        IF(ABS(PIM(I)).LT.1.0D-98) PIM(I)=0.0D0
        IF(ABS(Q(I)).LT.1.0D-98) Q(I)=0.0D0
        IF(ABS(QIM(I)).LT.1.0D-98) QIM(I)=0.0D0
C  ---------------------------------------------------------------------
        WRITE(10,'(1X,1P,5E16.8)') RAD(I),P(I),PIM(I),Q(I),QIM(I)
      ENDDO
      CLOSE(10)
C
      GO TO 10
      END


C  *********************************************************************
C                       FUNCTIONS VPOTR AND VPOTI
C  *********************************************************************
C     These two functions give the real and imaginary parts of a complex
C  optical potential, respectively, both multiplied by R. The present
C  example imitates the potentials used in the scattering of nucleons by
C  nuclei: Woods-Saxon potentials combined with the Coulomb field of a
C  uniformly charged sphere.
C
      FUNCTION VPOTR(R)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (V1=-100.0D0,R1=1.0D0,A1=0.025D0)
      PARAMETER (Z=20.0D0,R0=1.0D0)
      VN=V1/(1.0D0+EXP((R-R1)/A1))
      IF(R.GT.R0) THEN
        VC=Z/R
      ELSE
        VC=(Z/(2.0D0*R0))*(3.0D0-(R/R0)**2)
      ENDIF
      VPOTR=R*(VN+VC)
      IF(ABS(VPOTR).LT.1.0D-99) VPOTR=0.0D0
      RETURN
      END
C  *********************************************************************
      FUNCTION VPOTI(R)
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      PARAMETER (V2=-100.0D0,R2=0.9D0,A2=0.045D0)
      VPOTI=R*(V2/(1.0D0+EXP((R-R2)/A2)))
      IF(ABS(VPOTI).LT.1.0D-99) VPOTI=0.0D0
      RETURN
      END
C  *********************************************************************
