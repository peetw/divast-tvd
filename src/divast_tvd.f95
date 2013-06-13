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
        USE output          ! Timing output formatting

        USE debug           ! Debugging

        IMPLICIT NONE


        ! Get input filename from command line
        IF( iargc() .EQ. 1 ) THEN
            CALL getarg(1, filnam)
        ELSE
            WRITE (*,*) 'SYNTAX: ./PROGRAM_NAME <INPUT_FILENAME>'
            STOP
        END IF

        ! Open input files
        CALL read_filenames( filnam )

        ! OPEN FILES FOR OUTPUT
        N = LEN_TRIM(FILNAM)
        IF(N .GT. 4) THEN
            IF(FILNAM((N-3):(N-3)).EQ.'.')   N = N - 4
        END IF

        OPEN(UNIT = 13, FILE='out/'//FILNAM(:N)//'_UVE.dat', ACCESS='SEQUENTIAL')       !MAIN OUTPUT FILE


! ------------------------------------------------------------------------------
!     READ IN COMPUTATIONAL PARAMETERS
! ------------------------------------------------------------------------------

        ! OPEN TIMING LOG FILE
        OPEN(20, FILE = 'out/'//FILNAM(:N)//'_TIMING.dat')
        CALL FDATE(DAYTIME)
        WRITE(20,'(A)') '*******************************************************************'
        WRITE(20,'(1X,A,A)') 'START DATE AND TIME: ', DAYTIME
        WRITE(20,'(A//)') '*******************************************************************'

        CALL system_clock( MSEC_START )

        !start timing input file reading
        CALL system_clock( MSEC_INPUT_START )


        ! READ IN CONTROL PARAMETERS
        CALL read_params(   21, IMAX,JMAX,NFLTVD,NFLALT,NFLCHZ,NFLEDV, &
        &                   PRESET,PRESES,SSLOPE,TIMESM,TPRINT, &
        &                   DTMIN,DTMAX,CRANT,DX,ANGLAT,BETA,EDCOEF )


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
            OPEN(UNIT = 12, FILE='out/'//FILNAM(:N)//'_LST.dat', STATUS = 'UNKNOWN')        !LIST FILE
        END IF


        ! READ IN INNER DOMAIN SPECIFICATIONS
        CALL read_domain( 25, imax, jmax, iwet, iwettmp )


        ! DETERMINE IALL(:,:), WHICH INCLUDES BOTH INNER DOMAIN AND BOUNDARY
        ALLOCATE( IALL(IMAX,JMAX) )
        DO 200 J = 1, JMAX
        DO 200 I = 1, IMAX
            IM1 = MAX( 1, I-1 )
            IP1 = MIN( IMAX, I+1 )
            JM1 = MAX( 1, J-1 )
            JP1 = MIN( JMAX, J+1 )
            IF( IWET(I,J) .OR. IWET(IM1,J) .OR. IWET(IP1,J) .OR. IWET(I,JM1) .OR. IWET(I,JP1) )  THEN
                IALL(I, J) = .TRUE.
            ELSE
                IALL(I, J) = .FALSE.
            END IF
200     CONTINUE


        ! READ IN HEIGHTS BELOW PRESCRIBED DATUM (BED LEVEL), ABOVE DATUM AND DISCHARGES (INITIAL VALUES)
        CALL read_initial( 26, IMAX, JMAX, H, ETU, QXU, QYU, VARCHZ, QM, ETMAX, UVMAX )

        ! Convert Manning's n to roughness height, ks
!       IF( nflchz .EQ. 3 .OR. nflchz .EQ. 4 ) THEN
!           CALL convert_nk_strickler( imax, jmax, varchz )
!
!           ! IMPORTANT: To ensure that C >= 0, the minimum depth must be greater than k/12
!           ! To ensure that C >= 1, the minimum depth must be greater than (k/12)*10^(1/18)
!           preset = max(preset,(maxval(varchz)*10**0.055556)/12.0)
!           write(*,*) 'Preset: ', preset
!       END IF


        ! READ IN VEGETATION ZONES AND PROPERTIES
        CALL read_trees( 27, imax, jmax, vegzone, vegfol, vegrelflg, vegdensity, vegprop )


        WRITE(*,'(1X,A,/)') 'COMPLETED READING INPUT FILES'


        !stop timing input file reading and write to file
        CALL system_clock( MSEC_INPUT_STOP )
        MSEC_INPUT = (MSEC_INPUT_STOP - MSEC_INPUT_START)

        CALL OUTPUT_TIMING( 'READING INPUT:', MSEC_INPUT, CTOUT )
        WRITE(20,'(A///)') TRIM(ADJUSTL(CTOUT))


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
    &                                                               ('H',N,'E',N,'QX',N,'QY',N,'TX',N,'TY',N, N=1,NMONIT)
        END IF

        ! timing variables
        MSEC_MISC = 0
        MSEC_HYDBNDX = 0
        MSEC_RESETX = 0
        MSEC_HYDMODX = 0
        MSEC_TVDX = 0
        MSEC_HYDBNDY = 0
        MSEC_RESETY = 0
        MSEC_HYDMODY = 0
        MSEC_TVDY = 0

        ! remove previous debug results
        CALL system("rm -f debug/*");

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

        CALL system_clock( MSEC_MISC_START )

        ! LABEL ALL THE ACTIVE CELLS (OR FIRST DRYING JUDGEMENT)
        DO 1020 J = 1, JMAX
        DO 1020 I = 1, IMAX
            IF( IALL(I,J) ) THEN
                IF( (H(I,J)+ETU(I,J)) .GT. PRESET ) THEN
                    IACT(I, J) = .TRUE.
                ELSE
                    IACT(I, J) = .FALSE.
                END IF
            END IF
1020    CONTINUE

        ! DETERMINE TIME STEP (DEPTHS ON ACTIVE CELLS SHOULD BE POSITIVE)
        IF( (DTMAX-DTMIN) .LT. 0.00001 ) THEN
            DT = DTMIN
        ELSE
            VELMAX = 0.0
            DO 1050 J = 1, JMAX
            DO 1050 I = 1, IMAX
                IF( IACT(I,J) ) THEN
                    TTMP = H(I,J) + ETU(I,J)
                    TTMP = SQRT(9.81*TTMP) + SQRT(QXU(I,J)**2+QYU(I,J)**2)/TTMP
                    IF(TTMP .GT. VELMAX)  VELMAX = TTMP
                END IF
1050            CONTINUE
                DT = CRANT * DX / ( 1.0E-10 + VELMAX )
                IF(DT .LT. DTMIN)  DT = DTMIN
                IF(DT .GT. DTMAX)  DT = DTMAX
!               write(*,*) "DT: ", DT
        END IF

        ! CURRENT TIME AND TIME STEP LEVEL
        NUMTSTEP = NUMTSTEP + 1
        TIME = TIME + DT

        ! WETTING JUDGEMENT
        DO 1080 J = 2, JMAX-1
        DO 1080 I = 2, IMAX-1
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
1080    CONTINUE

        CALL system_clock( MSEC_MISC_STOP )
        MSEC_MISC = MSEC_MISC + (MSEC_MISC_STOP - MSEC_MISC_START)


        ! ALTERNATE THE OPERATORS
        IF( NFLALT.NE.0 )  ALTER = .NOT. ALTER
        IF( ALTER )  GOTO 1290
! ------------------------------------------------------------------------------
!       COMMENCE CALCULATIONS OF HYDRODYNAMIC MODEL IN THE FIRST STEP: X DIRECTION
!       INPUT:  ETU, QXU, QYU - OF THE OLD VALUE
!       OUTPUT: ETU, QXU, QYU - AT THE NEW VALUE
! ------------------------------------------------------------------------------
!       INTRODUCE B.C.
1190    CALL system_clock( MSEC_HYDBNDX_START )

        CALL HYDBND(IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM,             &
    &               NET1,IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T,            &
    &               NET2,IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF,           &
    &               NET3,IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF,           &
    &               NET4,IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR,                   &
    &               NET8,IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF,           &
    &               NET9,IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA,                  &
    &               NQX1,IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1,                       &
    &               NQX2,IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF,           &
    &               NQX8,IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF,           &
    &               NQX9,IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA,                  &
    &               NQY1,IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1,                       &
    &               NQY2,IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF,           &
    &               NQY8,IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF,           &
    &               NQY9,IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA,                  &
    &               NQM9,IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA,                  &
    &               NCUL,IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA,           &
    &               NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA)

        CALL system_clock( MSEC_HYDBNDX_STOP )
        MSEC_HYDBNDX = MSEC_HYDBNDX + (MSEC_HYDBNDX_STOP - MSEC_HYDBNDX_START)


        ! RESET VARAIBLES (ETU,QXU,QYU ARE INITIAL VALUES IF IALL=T, IWET=F AND HYDBND DOES NOT CHANGE THEM)
        CALL system_clock( MSEC_RESETX_START )

        DO 1100 J = 1, JMAX
        DO 1100 I = 1, IMAX
            IF( IALL(I,J) ) THEN
                ETL(I,J) = ETU(I,J)
                QXL(I,J) = QXU(I,J)
                QYL(I,J) = QYU(I,J)
            END IF
1100    CONTINUE

        CALL system_clock( MSEC_RESETX_STOP )
        MSEC_RESETX = MSEC_RESETX + (MSEC_RESETX_STOP - MSEC_RESETX_START)


        ! STANDARD MACCORMACK SCHEME IN X DIRECTION
        CALL system_clock( MSEC_HYDMODX_START )

        CALL HYDMODX(   IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        CALL system_clock( MSEC_HYDMODX_STOP )
        MSEC_HYDMODX = MSEC_HYDMODX + (MSEC_HYDMODX_STOP - MSEC_HYDMODX_START)


        ! TVD STEP IN X DIRECTION
        CALL system_clock( MSEC_TVDX_START )

        IF(NFLTVD .NE. 0) THEN
            CALL TVDX(IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX)

!           CALL DEBUG_CODE( IMAX, JMAX, DX, NUMTSTEP, TIME, ETL, QXL, QYL, ETU, QXU, QYU )

            DO 1130 J = 2, JMAX - 1
            DO 1130 I = 2, IMAX - 1
                IP1 = I + 1
                IF( IWET(I,J).AND.IACT(I,J) ) THEN
                    ETU(I, J) = ETU(I, J) + ETL(IP1,J)-ETL(I,J)
                    QXU(I, J) = QXU(I, J) + QXL(IP1,J)-QXL(I,J)
                    QYU(I, J) = QYU(I, J) + QYL(IP1,J)-QYL(I,J)
                END IF
1130        CONTINUE
        END IF

!       CALL DEBUG_CODE( IMAX, JMAX, DX, NUMTSTEP, TIME, ETL, QXL, QYL, ETU, QXU, QYU )

        CALL system_clock( MSEC_TVDX_STOP )
        MSEC_TVDX = MSEC_TVDX + (MSEC_TVDX_STOP - MSEC_TVDX_START)


        IF( ALTER )  GOTO 1990
! ------------------------------------------------------------------------------
!       COMMENCE THE SECOND STEP CALCULATION: Y DIRECTION
!       INPUT:  ETU, QXU, QYU - OF THE OLD VALUE
!       OUTPUT: ETU, QXU, QYU - OF THE NEW VALUE
! ------------------------------------------------------------------------------
!       INTRODUCE B.C.
1290    CALL system_clock( MSEC_HYDBNDY_START )

        CALL HYDBND(IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM,             &
    &               NET1,IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T,            &
    &               NET2,IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF,           &
    &               NET3,IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF,           &
    &               NET4,IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR,                   &
    &               NET8,IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF,           &
    &               NET9,IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA,                  &
    &               NQX1,IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1,                       &
    &               NQX2,IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF,           &
    &               NQX8,IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF,           &
    &               NQX9,IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA,                  &
    &               NQY1,IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1,                       &
    &               NQY2,IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF,           &
    &               NQY8,IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF,           &
    &               NQY9,IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA,                  &
    &               NQM9,IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA,                  &
    &               NCUL,IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA,           &
    &               NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA)

        CALL system_clock( MSEC_HYDBNDY_STOP )
        MSEC_HYDBNDY = MSEC_HYDBNDY + (MSEC_HYDBNDY_STOP - MSEC_HYDBNDY_START)


        ! RESET VARIABLES (ETU,QXU,QYU ARE INITIAL VALUES IF IALL=T, IWET=F AND HYDBND DOES NOT CHANGE THEM)
        CALL system_clock( MSEC_RESETY_START )

        DO 1200 J = 1, JMAX
        DO 1200 I = 1, IMAX
            IF( IALL(I,J) ) THEN
                ETL(I,J) = ETU(I,J)
                QXL(I,J) = QXU(I,J)
                QYL(I,J) = QYU(I,J)
            END IF
1200    CONTINUE

        CALL system_clock( MSEC_RESETY_STOP )
        MSEC_RESETY = MSEC_RESETY + (MSEC_RESETY_STOP - MSEC_RESETY_START)


        ! STANDARD MACCORMACK SCHEME IN Y DIRECTION
        CALL system_clock( MSEC_HYDMODY_START )

        CALL HYDMODY(   IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        CALL system_clock( MSEC_HYDMODY_STOP )
        MSEC_HYDMODY = MSEC_HYDMODY + (MSEC_HYDMODY_STOP - MSEC_HYDMODY_START)


        ! TVD STEP IN Y DIRECTION
        CALL system_clock( MSEC_TVDY_START )

        IF(NFLTVD .NE. 0) THEN
            CALL TVDY(IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX)
            DO 1230 J = 2, JMAX - 1
            DO 1230 I = 2, IMAX - 1
                IF( IWET(I,J).AND.IACT(I,J) ) THEN
                    JP1 = J + 1
                    ETU(I, J) = ETU(I, J) + ETL(I,JP1)-ETL(I,J)
                    QXU(I, J) = QXU(I, J) + QXL(I,JP1)-QXL(I,J)
                    QYU(I, J) = QYU(I, J) + QYL(I,JP1)-QYL(I,J)
                END IF
1230        CONTINUE
        END IF

        CALL system_clock( MSEC_TVDY_STOP )
        MSEC_TVDY = MSEC_TVDY + (MSEC_TVDY_STOP - MSEC_TVDY_START)


        IF( ALTER )  GOTO 1190
! ------------------------------------------------------------------------------
!       CHECK FOR PRINTING INSTRUCTIONS
!       AND RECORD THE MAXIMUM WATER LEVEL AND TOTAL VOLUME OF WATER IN DOMAIN
! ------------------------------------------------------------------------------

1990    DO 1920 J = 1, JMAX
        DO 1920 I = 1, IMAX
            IF( ETU(I,J).GT.ETMAX(I,J) )  ETMAX(I,J) = ETU(I,J)

            IF( IACT(I,J) ) THEN
                VELMAX = sqrt(QXU(I,J)*QXU(I,J) + QYU(I,J)*QYU(I,J)) / (H(I,J)+ETU(I,J))
                IF( VELMAX .GT. UVMAX(I,J) ) UVMAX(I,J) = VELMAX
            END IF
1920    CONTINUE

        ! calculate bed shear stresses
        CALL bed_shear( imax, jmax, nflchz, preset, h, etu, qxu, qyu, varchz, taux, tauy, taumax ) !!!

        CALL system_clock( MSEC_OUTPUT_START )

        ! output data for monitoring points to 'filename'_LST.dat
        IF( nmonit .NE. 0 ) THEN
        IF(TIME .GE. TMONITOR) THEN
            TMONITOR = TMONITOR + TMONIT
            TTMP = 0.0          !CHECK TOTAL MASS(VOLUME)
            DO 1950 J = 2, JMAX-1
            DO 1950 I = 2, IMAX-1
                TTMP = TTMP + H(I,J) + ETU(I,J)
1950        CONTINUE
            TTMP = TTMP * DX*DX
            WRITE(12,'(2(2X,ES11.4),100(3X,6(2X,ES11.4)))') TIME, TTMP, &
    &                                       ( H(IMONIT(N),JMONIT(N)), &
    &                                       ETU(IMONIT(N),JMONIT(N)), &
    &                                       QXU(IMONIT(N),JMONIT(N)), &
    &                                       QYU(IMONIT(N),JMONIT(N)), &
    &                                       taux(IMONIT(N),JMONIT(N)), &
    &                                       tauy(IMONIT(N),JMONIT(N)), N=1,NMONIT )
        END IF
        END IF

        ! output data for whole domain to 'filename'_UVE.dat
        IF(TIME .GE. TOUTPUT) THEN
            TOUTPUT = TOUTPUT + TPRINT
            numout = numout + 1
            CALL itime(hms)
            WRITE(*,'(1X,2(I2.2,":"),I2.2,4X,I3.3,A,I3.3,8X,A,I8,4X,A,ES11.3)') hms,numout,' / ',totalout, &
    &               'TIME STEP:',NUMTSTEP,'TIME(s):',TIME
            WRITE(13,'(A,ES11.4,A)') ' Time: ', time, ' sec'
            WRITE(13,*)'VARIABLES="X","Y","ZB","E","QX","QY","TXB","TYB"'
            WRITE(13,1902) TIME/60.0, IMAX, JMAX
            DO 1960 J = 1, JMAX
                WRITE(13,*) !!!
            DO 1960 I = 1, IMAX
                WRITE(13,'(8(ES11.4,1X),I3)') (I-1)*DX, (J-1)*DX, H(I,J), ETU(I,J), &
    &            QXU(I,J), QYU(I,J), TAUX(I,J), TAUY(I,J), IWETTMP(I,J) !!!
1960        CONTINUE
1902        FORMAT(1X,'ZONE T="', ES11.4,' MIN",I=', I7,',J=', I7,',F=POINT')
        END IF

        CALL system_clock( MSEC_OUTPUT_STOP)
        MSEC_OUTPUT = MSEC_OUTPUT + (MSEC_OUTPUT_STOP - MSEC_OUTPUT_START)

! ==============================================================================
!
!       END OF TIME MARCHING
!
! ==============================================================================
1000    CONTINUE

        CALL system_clock( MSEC_STOP )
        MSEC_MAIN = (MSEC_STOP - MSEC_START)


        CALL system_clock( MSEC_OUTPUT_START )

        MSEC_CALCS = MSEC_MAIN - MSEC_INPUT - MSEC_OUTPUT

        CALL OUTPUT_TIMING( 'HYDRO CALCS:', MSEC_CALCS, CTOUT )
        WRITE(20,'(A//)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'MISC:', MSEC_MISC, CTOUT )
        WRITE(20,'(A//)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'HYDBNDX:', MSEC_HYDBNDX, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'RESETX:', MSEC_RESETX, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'HYDMODX:', MSEC_HYDMODX, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'TVDX:', MSEC_TVDX, CTOUT )
        WRITE(20,'(A//)') TRIM(ADJUSTL(CTOUT))


        CALL OUTPUT_TIMING( 'HYDBNDY:', MSEC_HYDBNDY, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'RESETY:', MSEC_RESETY, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'HYDMODY:', MSEC_HYDMODY, CTOUT )
        WRITE(20,'(A/)') TRIM(ADJUSTL(CTOUT))

        CALL OUTPUT_TIMING( 'TVDY:', MSEC_TVDY, CTOUT )
        WRITE(20,'(A///)') TRIM(ADJUSTL(CTOUT))


        ! Output max elevation data
        WRITE(13,*) ' Max water elevation'
!       WRITE(13,*) 'VARIABLES="X","Y","ZB","E","QX","QY","IWET"'
        WRITE(13,*) 'VARIABLES="X","Y","H","E","IWET"' !!!
        WRITE(13,*) 'ZONE T="MaxE",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO 2000 J = 1, JMAX
        DO 2000 I = 1, IMAX
!           WRITE(13,'(6ES11.4,I3)') (I-1)*DX,(J-1)*DX,-H(I,J),ETMAX(I,J),0.0,0.0,IWET(I,J)
            WRITE(13,'(4(2X,ES11.4),I4)') (i-1)*dx, (j-1)*dx, h(i,j), etmax(i,j), iwettmp(i,j) !!!
2000    CONTINUE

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

        CALL system_clock( MSEC_OUTPUT_STOP )
        MSEC_OUTPUT = MSEC_OUTPUT + (MSEC_OUTPUT_STOP - MSEC_OUTPUT_START)

        CALL OUTPUT_TIMING( 'WRITING OUTPUT:', MSEC_OUTPUT, CTOUT )
        WRITE(20,'(A///)') TRIM(ADJUSTL(CTOUT))


        MSEC_TOTAL = MSEC_MAIN + (MSEC_OUTPUT_STOP - MSEC_OUTPUT_START)

        CALL OUTPUT_TIMING( 'TOTAL TIME:', MSEC_TOTAL, CTOUT )
        WRITE(20,'(A///)') TRIM(ADJUSTL(CTOUT))


        CALL FDATE(DAYTIME)
        WRITE(20,'(A)') '*******************************************************************'
        WRITE(20,'(1X,A,A)') 'FINISH DATE AND TIME: ', DAYTIME
        WRITE(20,'(A)') '*******************************************************************'
        CLOSE(20)


        ITOTAL = MSEC_TOTAL
        IHOUR = ITOTAL / (3600*1000)
        IMINUTE = (ITOTAL - 3600*1000*IHOUR) / (60*1000)
        ISEC = (ITOTAL - 3600*1000*IHOUR - 60*1000*IMINUTE) / 1000
        WRITE(*,'(//A,I3,A,I2,A,I2,A//)') ' MODELLING COMPLETED - TIME TAKEN: ', IHOUR, ' (h) ', IMINUTE, ' (m) ', ISEC, ' (s)'


        ! Close monitoring and main output files
        IF( nmonit .NE. 0 ) THEN
            CLOSE(12)
        END IF

        CLOSE(13)


        ! Write completion date to Dropbox
!       N = LEN_TRIM(FILNAM)
!
!       OPEN(UNIT = 99, FILE = '/home/peet/Programs/Dropbox/mactvd-record.dat', ACCESS = 'APPEND')
!       WRITE(99,'(A)') '*******************************************************************'
!       WRITE(99,'(1X,A/)') 'Uni main: '//FILNAM(:N)
!       WRITE(99,'(1X,A,A)') 'FINISH DATE AND TIME: ', DAYTIME
!       WRITE(99,'(A//)') '*******************************************************************'
!       CLOSE(99)

        STOP

END PROGRAM DIVAST_TVD
