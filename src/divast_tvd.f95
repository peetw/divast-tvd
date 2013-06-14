!>     DR. DONGFANG LIANG, PROF. R.A. FALCONER, DR. BINLIANG LIN
!!     SCHOOL OF ENGINEERING,
!!     CARDIFF UNIVERSITY
!!
!!     MATHEMATICAL MODEL "DIVAST_TVD": - (C) COPYRIGHT 2005-2006
!!     (DIVAST - DEPTH INTEGRATED VELOCITIES AND SOLUTE TRANSPORT)
!!     (TVD - TOTAL VARIATION DIMINISHING)
!!
!! ---------------------------------------------------------------------------------------------
!!        LIST OF MAJOR VARIABLES (ALL IN THE UNIT OF M, S, KG)
!!
!!        IMAX      :MAX NO. OF GRID POINTS IN X - DIRECTION
!!        JMAX      :MAX NO. OF GRID POINTS IN Y - DIRECTION
!!        IWET      :DOMAIN DESCRIPTION (THE OUTER EDGES HAVE TO BE ZERO)
!!              1/T -WATER WHERE THE COMPUTATION SHOULD BE CARRIED OUT
!!              0/F -LAND OR BOUNDARY WHERE THE NORMAL COMPUTATION IS NOT NEEDED
!!
!! ---------------------------------------------------------------------------------------------
!!
PROGRAM DIVAST_TVD ! (ALL CHANGES FROM ORIGINAL CODE MARKED WITH: !!!)

        USE variables       ! Contains all of the variables
        USE input           ! Read input data
        USE boundary        ! Boundary condition calculations
        USE chezy_bed       ! Bed roughness and shear stress
        USE vegetation      ! Vegetative drag
        USE hydmod          ! Main hydrodynamics
        USE tvd             ! TVD step

        IMPLICIT NONE


        ! Begin timing
        CALL SYSTEM_CLOCK( MSEC_START )

        ! Get input filename from command line
        IF( COMMAND_ARGUMENT_COUNT() .EQ. 1 ) THEN
            CALL GET_COMMAND_ARGUMENT(1, filnam)
        ELSE
            WRITE (*,*) 'SYNTAX: ./PROGRAM_NAME <INPUT_FILENAME>'
            STOP
        END IF

        ! Open input files
        CALL read_filenames( filnam )

        ! OPEN FILES FOR OUTPUT
        N = LEN_TRIM(FILNAM)
        IF(N .GT. 4) THEN
            IF(FILNAM((N-3):(N-3)).EQ.'.') THEN
                FILNAM = FILNAM(:N-4)
                N = INDEX(FILNAM, '/', .TRUE.)
                FILNAM = FILNAM(N:)
            END IF
        END IF

        OPEN(UNIT = 13, FILE='out/'//TRIM(FILNAM)//'_UVE.dat', ACCESS='SEQUENTIAL')       !MAIN OUTPUT FILE


! ------------------------------------------------------------------------------
!     READ IN COMPUTATIONAL PARAMETERS
! ------------------------------------------------------------------------------

        ! READ IN CONTROL PARAMETERS
        CALL read_params( 21, IMAX,JMAX,NFLTVD,NFLALT,NFLCHZ,NFLEDV, &
    &                     PRESET,PRESES,SSLOPE,TIMESM,TPRINT, &
    &                     DTMIN,DTMAX,CRANT,DX,ANGLAT,BETA,EDCOEF )


        ! READ IN TIME SERIES DATA, E.G. TIDAL CURVE
        CALL read_tidal( 22, NDATASET, NUMDATAM, NUMDATA, TDATA, VDATA )


        ! READ BOUNDARY CONDITIONS
        CALL read_boundary( 23, NET1, NET2, NET3, NET4, NET8, NET9, &
    &                       NQX1, NQX2, NQX8, NQX9, NQY1, NQY2, NQY8, NQY9, &
    &                       NQM9, NCUL, &
    &                       IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T, &
    &                       IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF, &
    &                       IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF, &
    &                       IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR, &
    &                       IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF, &
    &                       IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA, &
    &                       IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1, &
    &                       IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF, &
    &                       IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF, &
    &                       IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA, &
    &                       IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1, &
    &                       IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF, &
    &                       IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF, &
    &                       IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA, &
    &                       IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA, &
    &                       IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA )

        ! READ IN OBSERVATION POINTS
        CALL read_monit( 24, NMONIT, TMONIT, IMONIT, JMONIT )

        IF( nmonit .NE. 0 ) THEN
            OPEN(UNIT = 12, FILE='out/'//TRIM(FILNAM)//'_LST.dat', STATUS = 'UNKNOWN')
        END IF


        ! READ IN INNER DOMAIN SPECIFICATIONS
        CALL read_domain( 25, imax, jmax, iwet, iwettmp )


        ! DETERMINE IALL(:,:), WHICH INCLUDES BOTH INNER DOMAIN AND BOUNDARY
        ALLOCATE( IALL(IMAX,JMAX) )
        DO J = 1, JMAX
        DO I = 1, IMAX
            IM1 = MAX( 1, I-1 )
            IP1 = MIN( IMAX, I+1 )
            JM1 = MAX( 1, J-1 )
            JP1 = MIN( JMAX, J+1 )
            IF( IWET(I,J) .OR. IWET(IM1,J) .OR. IWET(IP1,J) .OR. IWET(I,JM1) .OR. IWET(I,JP1) )  THEN
                IALL(I, J) = .TRUE.
            ELSE
                IALL(I, J) = .FALSE.
            END IF
        END DO
        END DO


        ! READ IN HEIGHTS BELOW PRESCRIBED DATUM (BED LEVEL), ABOVE DATUM AND DISCHARGES (INITIAL VALUES)
        CALL read_initial( 26, IMAX, JMAX, H, ETU, QXU, QYU, VARCHZ, QM, ETMAX, UVMAX )


        ! READ IN VEGETATION ZONES AND PROPERTIES
        CALL read_trees( 27, imax, jmax, vegzone, vegfol, vegrelflg, vegdensity, vegprop )


        WRITE(*,'(1X,A,/)') 'COMPLETED READING INPUT FILES'


        ! TIME - PRESENT TIME; TOUTPUT - NEXT TIME TO OUTPUT; TMONITOR - NEXT TIME TO MONITOR.
        ALLOCATE( IACT(IMAX,JMAX), ETL(IMAX,JMAX), QXL(IMAX,JMAX), QYL(IMAX,JMAX) )
        IACT(:,:) = .FALSE.
        NUMTSTEP = 0
        TIME = 0.0
        TOUTPUT = 0.0
        TMONITOR = 0.0
        numout = 0
        totalout = INT(TIMESM/TPRINT) + 1
        ALTER = .FALSE.
        PRESET2 = PRESET * 2.0  !THRESHOLD FOR CHANGING FROM DRY TO WET
        IF( nmonit .NE. 0 ) THEN
            WRITE(12,'(A10,A16,6X,100(5(A2,I3.2,8X),A2,I3.2,11X))') 'TIME (s)','VOLUME (m3)', &
    &                 ('H',N,'E',N,'QX',N,'QY',N,'TX',N,'TY',N, N=1,NMONIT)
        END IF

        ! allocate and initialize bed shear stress arrays
        ALLOCATE( taux(imax,jmax), tauy(imax,jmax), taumax(imax,jmax) )
        taux = 0.0
        tauy = 0.0
        taumax = 0.0

! ==============================================================================
!
!       COMMENCE TIME MARCHING
!
! ==============================================================================
        DO 1000 WHILE (TIME .LT. TIMESM)

        ! LABEL ALL THE ACTIVE CELLS (OR FIRST DRYING JUDGEMENT)
        DO J = 1, JMAX
        DO I = 1, IMAX
            IF( IALL(I,J) ) THEN
                IF( (H(I,J)+ETU(I,J)) .GT. PRESET ) THEN
                    IACT(I, J) = .TRUE.
                ELSE
                    IACT(I, J) = .FALSE.
                END IF
            END IF
        END DO
        END DO

        ! DETERMINE TIME STEP (DEPTHS ON ACTIVE CELLS SHOULD BE POSITIVE)
        IF( (DTMAX-DTMIN) .LT. 0.00001 ) THEN
            DT = DTMIN
        ELSE
            VELMAX = 0.0
            DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IACT(I,J) ) THEN
                    TTMP = H(I,J) + ETU(I,J)
                    TTMP = SQRT(9.81*TTMP) + SQRT(QXU(I,J)**2+QYU(I,J)**2)/TTMP
                    IF(TTMP .GT. VELMAX) THEN
                        VELMAX = TTMP
                    END IF
                END IF
            END DO
            END DO
                DT = CRANT * DX / ( 1.0E-10 + VELMAX )
                IF(DT .LT. DTMIN) THEN
                    DT = DTMIN
                END IF
                IF(DT .GT. DTMAX) THEN
                    DT = DTMAX
                END IF
        END IF

        ! CURRENT TIME AND TIME STEP LEVEL
        NUMTSTEP = NUMTSTEP + 1
        TIME = TIME + DT

        ! WETTING JUDGEMENT
        DO J = 2, JMAX-1
        DO I = 2, IMAX-1
            IM1 = I - 1
            IP1 = I + 1
            IF( IWET(I,J) .AND. (.NOT.IACT(I,J)) )  THEN
                JM1 = J - 1
                JP1 = J + 1
                !SEARCH FOR THE NEIGHBOURING WET CELL WITH HIGHEST WATER LEVEL
                TTMP = ETU(I,J)
                IF( IACT(IP1,J) .AND. ETU(IP1,J).GT.TTMP ) THEN
                    TTMP = ETU(IP1,J)
                    ITMP = IP1
                    JTMP = J
                END IF
                IF( IACT(IM1,J) .AND. ETU(IM1,J).GT.TTMP ) THEN
                    TTMP = ETU(IM1,J)
                    ITMP = IM1
                    JTMP = J
                END IF
                IF( IACT(I,JP1) .AND. ETU(I,JP1).GT.TTMP ) THEN
                    TTMP = ETU(I,JP1)
                    ITMP = I
                    JTMP = JP1
                END IF
                IF( IACT(I,JM1) .AND. ETU(I,JM1).GT.TTMP ) THEN
                    TTMP = ETU(I,JM1)
                    ITMP = I
                    JTMP = JM1
                END IF

                IF( (TTMP-ETU(I,J)) .GT. PRESET2 ) THEN
                    ETU(I,J) = ETU(I,J) + PRESET
                    ETU(ITMP,JTMP) = ETU(ITMP,JTMP) - PRESET
                END IF
            END IF
        END DO
        END DO

        ! ALTERNATE THE OPERATORS
        IF( NFLALT.NE.0 ) THEN
            ALTER = .NOT. ALTER
        END IF

        IF( ALTER ) THEN
            GOTO 1290
        END IF
! ------------------------------------------------------------------------------
!       COMMENCE CALCULATIONS OF HYDRODYNAMIC MODEL IN THE FIRST STEP: X DIRECTION
!       INPUT:  ETU, QXU, QYU - OF THE OLD VALUE
!       OUTPUT: ETU, QXU, QYU - AT THE NEW VALUE
! ------------------------------------------------------------------------------
!       INTRODUCE B.C.
1190    CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM,             &
    &                NET1,IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T,            &
    &                NET2,IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF,           &
    &                NET3,IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF,           &
    &                NET4,IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR,                   &
    &                NET8,IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF,           &
    &                NET9,IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA,                  &
    &                NQX1,IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1,                       &
    &                NQX2,IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF,           &
    &                NQX8,IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF,           &
    &                NQX9,IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA,                  &
    &                NQY1,IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1,                       &
    &                NQY2,IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF,           &
    &                NQY8,IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF,           &
    &                NQY9,IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA,                  &
    &                NQM9,IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA,                  &
    &                NCUL,IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA,           &
    &                NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA )


        ! RESET VARAIBLES (ETU,QXU,QYU ARE INITIAL VALUES IF IALL=T, IWET=F AND HYDBND DOES NOT CHANGE THEM)
        DO J = 1, JMAX
        DO I = 1, IMAX
            IF( IALL(I,J) ) THEN
                ETL(I,J) = ETU(I,J)
                QXL(I,J) = QXU(I,J)
                QYL(I,J) = QYU(I,J)
            END IF
        END DO
        END DO


        ! STANDARD MACCORMACK SCHEME IN X DIRECTION
        CALL HYDMODX( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                 IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )


        ! TVD STEP IN X DIRECTION
        IF(NFLTVD .NE. 0) THEN
            CALL TVDX(IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX)

            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IP1 = I + 1
                IF( IWET(I,J).AND.IACT(I,J) ) THEN
                    ETU(I, J) = ETU(I, J) + ETL(IP1,J)-ETL(I,J)
                    QXU(I, J) = QXU(I, J) + QXL(IP1,J)-QXL(I,J)
                    QYU(I, J) = QYU(I, J) + QYL(IP1,J)-QYL(I,J)
                END IF
            END DO
            END DO
        END IF


        IF( ALTER ) THEN
            GOTO 1990
        END IF
! ------------------------------------------------------------------------------
!       COMMENCE THE SECOND STEP CALCULATION: Y DIRECTION
!       INPUT:  ETU, QXU, QYU - OF THE OLD VALUE
!       OUTPUT: ETU, QXU, QYU - OF THE NEW VALUE
! ------------------------------------------------------------------------------
!       INTRODUCE B.C.
1290    CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM,             &
    &                NET1,IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T,            &
    &                NET2,IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF,           &
    &                NET3,IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF,           &
    &                NET4,IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR,                   &
    &                NET8,IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF,           &
    &                NET9,IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA,                  &
    &                NQX1,IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1,                       &
    &                NQX2,IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF,           &
    &                NQX8,IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF,           &
    &                NQX9,IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA,                  &
    &                NQY1,IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1,                       &
    &                NQY2,IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF,           &
    &                NQY8,IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF,           &
    &                NQY9,IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA,                  &
    &                NQM9,IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA,                  &
    &                NCUL,IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA,           &
    &                NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA )


        ! RESET VARIABLES (ETU,QXU,QYU ARE INITIAL VALUES IF IALL=T, IWET=F AND HYDBND DOES NOT CHANGE THEM)
        DO J = 1, JMAX
        DO I = 1, IMAX
            IF( IALL(I,J) ) THEN
                ETL(I,J) = ETU(I,J)
                QXL(I,J) = QXU(I,J)
                QYL(I,J) = QYU(I,J)
            END IF
        END DO
        END DO


        ! STANDARD MACCORMACK SCHEME IN Y DIRECTION
        CALL HYDMODY( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                 IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )


        ! TVD STEP IN Y DIRECTION
        IF(NFLTVD .NE. 0) THEN
            CALL TVDY(IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX)
            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J).AND.IACT(I,J) ) THEN
                    JP1 = J + 1
                    ETU(I, J) = ETU(I, J) + ETL(I,JP1)-ETL(I,J)
                    QXU(I, J) = QXU(I, J) + QXL(I,JP1)-QXL(I,J)
                    QYU(I, J) = QYU(I, J) + QYL(I,JP1)-QYL(I,J)
                END IF
            END DO
            END DO
        END IF


        IF( ALTER ) THEN
            GOTO 1190
        END IF
! ------------------------------------------------------------------------------
!       CHECK FOR PRINTING INSTRUCTIONS
!       AND RECORD THE MAXIMUM WATER LEVEL AND TOTAL VOLUME OF WATER IN DOMAIN
! ------------------------------------------------------------------------------

1990    DO J = 1, JMAX
        DO I = 1, IMAX
            IF( ETU(I,J).GT.ETMAX(I,J) ) THEN
                ETMAX(I,J) = ETU(I,J)
            END IF

            IF( IACT(I,J) ) THEN
                VELMAX = sqrt(QXU(I,J)*QXU(I,J) + QYU(I,J)*QYU(I,J)) / (H(I,J)+ETU(I,J))
                IF( VELMAX .GT. UVMAX(I,J) ) THEN
                    UVMAX(I,J) = VELMAX
                END IF
            END IF
        END DO
        END DO

        ! calculate bed shear stresses
        CALL bed_shear( imax, jmax, nflchz, preset, h, etu, qxu, qyu, varchz, taux, tauy, taumax ) !!!


        ! output data for monitoring points to 'filename'_LST.dat
        IF( nmonit .NE. 0 ) THEN
            IF(TIME .GE. TMONITOR) THEN
                TMONITOR = TMONITOR + TMONIT
                TTMP = 0.0          !CHECK TOTAL MASS(VOLUME)
                DO J = 2, JMAX-1
                DO I = 2, IMAX-1
                    TTMP = TTMP + H(I,J) + ETU(I,J)
                END DO
                END DO
                TTMP = TTMP * DX*DX
                WRITE(12,'(2(2X,ES11.4),100(3X,6(2X,ES11.4)))') TIME, TTMP, &
    &                ( H(IMONIT(N),JMONIT(N)), &
    &                ETU(IMONIT(N),JMONIT(N)), &
    &                QXU(IMONIT(N),JMONIT(N)), &
    &                QYU(IMONIT(N),JMONIT(N)), &
    &                taux(IMONIT(N),JMONIT(N)), &
    &                tauy(IMONIT(N),JMONIT(N)), N=1,NMONIT )
            END IF
        END IF

        ! output data for whole domain to 'filename'_UVE.dat
        IF(TIME .GE. TOUTPUT) THEN
            TOUTPUT = TOUTPUT + TPRINT
            numout = numout + 1
            CALL DATE_AND_TIME(VALUES=timevals)
            WRITE(*,'(1X,2(I2.2,":"),I2.2,4X,I3.3,A,I3.3,8X,A,I8,4X,A,ES11.3)') &
                     (timevals(N),N=5,7), numout, ' / ', totalout, 'TIME STEP:', NUMTSTEP, 'TIME(s):', TIME
            CALL SYSTEM_CLOCK( MSEC_STOP )
            ITOTAL = MSEC_STOP - MSEC_START
            WRITE(13,'(A,ES11.4,A,2(I8,A))') ' Time: ', TIME, ' sec  Time step: ', NUMTSTEP, '  Duration: ', ITOTAL, ' msec'
            WRITE(13,*)'VARIABLES="X","Y","ZB","E","QX","QY","TXB","TYB"'
            WRITE(13,'(A,ES11.4,A,I7,A,I7,A)') ' ZONE T="', TIME/60.0, ' MIN",I=', IMAX, 'J=', JMAX, 'F=POINT'
            DO J = 1, JMAX
                WRITE(13,*) !!!
                DO I = 1, IMAX
                    WRITE(13,'(8(ES11.4,1X),I3)') (I-1)*DX, (J-1)*DX, H(I,J), ETU(I,J), &
    &                        QXU(I,J), QYU(I,J), TAUX(I,J), TAUY(I,J), IWETTMP(I,J) !!!
                END DO
            END DO
        END IF
! ==============================================================================
!
!       END OF TIME MARCHING
!
! ==============================================================================
1000    CONTINUE


        ! Output max elevation data
        WRITE(13,*) ' Max water elevation'
!       WRITE(13,*) 'VARIABLES="X","Y","ZB","E","QX","QY","IWET"'
        WRITE(13,*) 'VARIABLES="X","Y","H","E","IWET"' !!!
        WRITE(13,*) 'ZONE T="MaxE",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO J = 1, JMAX
        DO I = 1, IMAX
!           WRITE(13,'(6ES11.4,I3)') (I-1)*DX,(J-1)*DX,-H(I,J),ETMAX(I,J),0.0,0.0,IWET(I,J)
            WRITE(13,'(4(2X,ES11.4),I4)') (i-1)*dx, (j-1)*dx, h(i,j), etmax(i,j), iwettmp(i,j) !!!
        END DO
        END DO

        ! Output max bed shear stress
        WRITE(13,*) ' Max bed shear stress'
        WRITE(13,*) 'VARIABLES="X","Y","H","BS","IWET"'
        WRITE(13,*) 'ZONE T="MaxTau",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO j = 1, jmax
        DO i = 1, imax
            WRITE(13,'(3(2X,ES11.4),I4)') (i-1)*dx, (j-1)*dx, taumax(i,j), iwettmp(i,j)
        END DO
        END DO

        ! Output max velocity data
        WRITE(13,*) ' Max velocity'
        WRITE(13,*) 'VARIABLES="X","Y","H","UV","IWET"'
        WRITE(13,*) 'ZONE T="MaxVel",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO j = 1, jmax
        DO i = 1, imax
            WRITE(13,'(3(2X,ES11.4),I4)') (i-1)*dx, (j-1)*dx, uvmax(i,j), iwettmp(i,j)
        END DO
        END DO

        ! Close monitoring and main output files
        IF( nmonit .NE. 0 ) THEN
            CLOSE(12)
        END IF

        CLOSE(13)

        ! Output timing info
        CALL SYSTEM_CLOCK( MSEC_STOP )
        ITOTAL = MSEC_STOP - MSEC_START
        IHOUR = ITOTAL / (3600*1000)
        IMINUTE = (ITOTAL - 3600*1000*IHOUR) / (60*1000)
        ISEC = (ITOTAL - 3600*1000*IHOUR - 60*1000*IMINUTE) / 1000
        WRITE(*,'(//A,I3,A,I2,A,I2,A//)') ' MODELLING COMPLETED - TIME TAKEN: ', IHOUR, ' (h) ', IMINUTE, ' (m) ', ISEC, ' (s)'

END PROGRAM DIVAST_TVD
