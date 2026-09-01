C  This program builds the DHFS input data files for the ground state
C  configuration of neutral atoms with atomic number Z=1 to 103.

      INCLUDE 'elemnt.f'  ! File included to simplify compilation.

C  *********************************************************************
C                       MAIN PROGRAM
C  *********************************************************************
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      CHARACTER*20 FILEN*20,EUNIT*2,LIT10(10)*1,LIT1*1,LIT2*1,LIT3*1
      DATA LIT10/'0','1','2','3','4','5','6','7','8','9'/

      DO IZ=1,103
        NS=IZ
        IF(NS.GT.999) NS=999
        NS1=NS-10*(NS/10)
        NS=(NS-NS1)/10
        NS2=NS-10*(NS/10)
        NS=(NS-NS2)/10
        NS3=NS-10*(NS/10)
        LIT1=LIT10(NS1+1)
        LIT2=LIT10(NS2+1)
        LIT3=LIT10(NS3+1)
        FILEN='Z'//LIT3//LIT2//LIT1//'.in'
C
        ALPHA=1.50D0
        RMAX=75.0D0
        NRP=1000
        EUNIT='Eh'
C
        CALL INFILE(IZ,ALPHA,RMAX,NRP,EUNIT,FILEN)
      ENDDO
      END

C  *********************************************************************
C                       SUBROUTINE INFILE
C  *********************************************************************
      SUBROUTINE INFILE(IZ,ALPHA,RMAX,NRP,EUNIT,FNAME)
C
C     This subroutine builds the DHFS input data file for the ground
C  state configuration of neutral atoms.
C
C...+....1....+....2....+....3....+....4....+....5....+....6....+....7..
C1 (                          15A4                              )  Title
C2 (A2, I3, I3)       Chemical symbol, atomic number Z, number of shells
C3+(I2,I2,I2, F6.3 )                         n, l, 2j, occupation number
C4 (   F9.6  )                                 Aw (atomic weight, g/mol)
C5 (   F9.6  )          Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)
C6 (   F9.6  )                                          RN, outer radius
C7 ( I4 ,Eh)        Number of radial grid points, energy unit (Eh or Ry)
C...+....1....+....2....+....3....+....4....+....5....+....6....+....7..
C
      IMPLICIT DOUBLE PRECISION (A-H,O-Z), INTEGER*4 (I-N)
      CHARACTER SYMBOL*2,EUNIT*2,ELNAME*12,TITLE*60,FNAME*(*)
      PARAMETER (NCHM=200)
      CHARACTER CS0*200,CS1*200
C  ****  Ground-state configuration (output from subroutine ELEMNT).
      COMMON/GSCONF/NC(30),LC(30),JJC(30),KC(30),IQC(30),NSC
C
      CALL ELEMNT(IZ,SYMBOL,ELNAME,ATWGHT)
C
      TITLE=' '
      WRITE(TITLE,100) ELNAME,IZ
  100 FORMAT(A12,',Z=',I3,'. Neutral atom.')
C
C  ****  Remove blanks from character strings.
C
      NCH=LEN(TITLE)
      IF(NCH.GT.NCHM) STOP 'INFILE: NCHM is too small.'
      CS0=TITLE
      CS1=' '
      I=1
      DO J=1,NCH
        IF(CS0(J:J).NE.' ') THEN
          I=I+1
          CS1(I:I)=CS0(J:J)
        ELSE IF(CS0(J:J).EQ.' ' .AND. CS1(I:I).NE.' ') THEN
          I=I+1
          CS1(I:I)=' '
        ENDIF
        IF( CS1(I:I).EQ.'.' .OR. CS1(I:I).EQ.',' .OR.
     1      CS1(I:I).EQ.':' .OR. CS1(I:I).EQ.':' ) THEN
          IF(CS1(I-1:I-1).EQ.' ') THEN
            CS1(I-1:I-1)=CS1(I:I)
            I=I-1
          ENDIF
          I=I+1
          CS1(I:I)=' '
        ENDIF
      ENDDO
      CS1(1:NCH)=CS1(2:NCH)
C
      OPEN(7,FILE=FNAME)
      WRITE(7,1000) CS1(1:60)
 1000 FORMAT('C1 (',A60,')  Title')
C1 (                          15A4                              )  Title
      WRITE(7,2000) SYMBOL,IZ,NSC
 2000 FORMAT('C2 (',A2,',',I3,',',I3,')',7X,
     1  'Chemical symbol, atomic number Z, number of shells')
C2 (A2, I3, I3)       Chemical symbol, atomic number Z, number of shells
      NT=0
      DO IS=1,NSC
        NT=NT+IQC(IS)
        IF(IS.EQ.1.AND.IQC(IS).EQ.2) THEN
      WRITE(7,3001) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3001 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'He',17X,
     1  'n, l, 2j, occupation number')
        ELSE IF(IS.EQ.4.AND.IQC(IS).EQ.4) THEN
      WRITE(7,3002) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3002 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'Ne',17X,
     1  'n, l, 2j, occupation number')
        ELSE IF(IS.EQ.7.AND.IQC(IS).EQ.4) THEN
      WRITE(7,3003) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3003 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'Ar',17X,
     1  'n, l, 2j, occupation number')
        ELSE IF(IS.EQ.12.AND.IQC(IS).EQ.4) THEN
      WRITE(7,3004) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3004 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'Kr',17X,
     1  'n, l, 2j, occupation number')
        ELSE IF(IS.EQ.17.AND.IQC(IS).EQ.4) THEN
      WRITE(7,3005) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3005 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'Xe',17X,
     1  'n, l, 2j, occupation number')
        ELSE IF(IS.EQ.24.AND.IQC(IS).EQ.4) THEN
      WRITE(7,3006) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3006 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,2X,'Rn',17X,
     1  'n, l, 2j, occupation number')
        ELSE
      WRITE(7,3000) NC(IS),LC(IS),JJC(IS),DBLE(IQC(IS)),NT
 3000 FORMAT('C3 (',I2,',',I2,',',I2,',',F6.3,')',I4,21X,
     1  'n, l, 2j, occupation number')
        ENDIF
C3+(I2,I2,I2, F6.3 )                         n, l, 2j, occupation number
      ENDDO

      WRITE(7,4000) ATWGHT
 4000 FORMAT('C4 (',F9.4,')',33X,
     1  'Aw (atomic weight, g/mol)')
C4 (   F9.6  )                                 Aw (atomic weight, g/mol)

      WRITE(7,5000) ALPHA
 5000 FORMAT('C5 (',F9.4,')',10X,
     1  'Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)')
C5 (   F9.6  )          Exchange parameter (1.5, Slater; 1.0, Kohn-Sham)

      WRITE(7,6000) RMAX
 6000 FORMAT('C6 (',F9.4,')',13X,'RN, outer radius; -Rws for ',
     1  'Wigner-Seitz atoms')
C6 (   F9.6  )             RN, outer radius; -Rws for Wigner-Seitz atoms

      WRITE(7,7000) NRP,EUNIT
 7000 FORMAT('C7 (',I4,',',A2,')',8X,
     1  'Number of radial grid points, energy unit (Eh or Ry)')
C7 ( I4 ,Eh)        Number of radial grid points, energy unit (Eh or Ry)

      CLOSE(7)
      RETURN
      END
