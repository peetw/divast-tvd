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
PROGRAM DIVAST_TVD

        USE INPUT           ! READ INPUT DATA
        USE BOUNDARY        ! BOUNDARY CONDITION CALCULATIONS
        USE CHEZY_BED       ! BED ROUGHNESS AND SHEAR STRESS
        USE VEGETATION      ! VEGETATIVE DRAG
        USE HYDMOD          ! MAIN HYDRODYNAMICS
        USE TVD             ! TVD STEP
        USE OUTPUT          ! OUTPUT TO FILE / TERMINAL

        IMPLICIT NONE

        ! MAIN VARIABLES
        CHARACTER(128) :: FILNAM

        LOGICAL(1) :: ALTER
        LOGICAL(1), DIMENSION(:,:), ALLOCATABLE :: IWET, IALL, IACT

        INTEGER :: I, J, IM1, IP1, JM1, JP1, IMAX, JMAX, &
        &          N, NFLALT, NFLCHZ, NFLEDV, NFLTVD, NUMTSTEP, NUMOUT
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: IWETTMP

        REAL :: DX, DT, DTMIN, DTMAX, PRESET, PRESES, SSLOPE, ANGLAT, CRANT, BETA, EDCOEF, &
        &       TIME, TIMESM, TTMP, VELMAX
        REAL, DIMENSION(:,:), ALLOCATABLE :: VARCHZ, H, ETL, ETMAX, QXL, QXU, QYL, QYU, UVMAX, QM, &
        &                                    TAUX, TAUY, TAUMAX
        REAL, DIMENSION(:,:), ALLOCATABLE, TARGET :: ETU
        REAL, POINTER :: PTR


        ! BEGIN TIMING
        CALL SYSTEM_CLOCK( MSEC_START )

        ! GET INPUT FILENAME FROM COMMAND LINE
        IF( COMMAND_ARGUMENT_COUNT() .EQ. 1 ) THEN
            CALL GET_COMMAND_ARGUMENT(1, FILNAM)
        ELSE
            WRITE (*,*) 'SYNTAX: ./PROGRAM_NAME <INPUT_FILENAME>'
            STOP
        END IF

        ! OPEN INPUT FILES
        CALL READ_FILENAMES( FILNAM )

        ! OPEN FILES FOR OUTPUT
        N = LEN_TRIM(FILNAM)
        IF(N .GT. 4) THEN
            IF(FILNAM((N-3):(N-3)).EQ.'.') THEN
                FILNAM = FILNAM(:N-4)
                N = INDEX(FILNAM, '/', .TRUE.)
                FILNAM = FILNAM(N:)
            END IF
        END IF

        ! MAIN OUTPUT FILE
        OPEN(UNIT = 13, FILE='out/'//TRIM(FILNAM)//'_UVE.dat', ACCESS='SEQUENTIAL')


! ------------------------------------------------------------------------------
!     READ IN COMPUTATIONAL PARAMETERS
! ------------------------------------------------------------------------------

        ! READ IN CONTROL PARAMETERS
        CALL READ_PARAMS( 21, IMAX,JMAX,NFLTVD,NFLALT,NFLCHZ,NFLEDV, &
    &                     PRESET,PRESES,SSLOPE,TIMESM,TPRINT, &
    &                     DTMIN,DTMAX,CRANT,DX,ANGLAT,BETA,EDCOEF )

        ! ALLOCATE AND INITIALIZE ARRAYS
        ALLOCATE( IACT(IMAX,JMAX), ETL(IMAX,JMAX), QXL(IMAX,JMAX), QYL(IMAX,JMAX), &
        &         TAUX(IMAX,JMAX), TAUY(IMAX,JMAX), TAUMAX(IMAX,JMAX) )
        IACT = .FALSE.
        TAUX = 0.0
        TAUY = 0.0
        TAUMAX = 0.0

        ! INITIALIZE TIME STEPPING VARIABLES
        NUMTSTEP = 0
        TIME = 0.0
        NUMOUT = INT(TIMESM/TPRINT) + 1
        ALTER = .FALSE.


        ! READ IN TIME SERIES DATA, E.G. TIDAL CURVE
        CALL READ_TIDAL( 22, NDATASET, NUMDATAM, NUMDATA, TDATA, VDATA )


        ! READ BOUNDARY CONDITIONS
        CALL READ_BOUNDARY( 23, NET1, NET2, NET3, NET4, NET8, NET9, &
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
        CALL READ_MONIT( 24, NMONIT, TMONIT, IMONIT, JMONIT )

        IF( NMONIT .NE. 0 ) THEN
            OPEN(UNIT = 12, FILE='out/'//TRIM(FILNAM)//'_LST.dat', STATUS = 'UNKNOWN')
            CALL OUTPUT_MONIT(12, IMAX, JMAX, TIME, H, ETU, QXU, QYU, TAUX, TAUY)
        END IF


        ! READ IN INNER DOMAIN SPECIFICATIONS
        CALL READ_DOMAIN( 25, IMAX, JMAX, IWET, IWETTMP )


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
        CALL READ_INITIAL( 26, IMAX, JMAX, H, ETU, QXU, QYU, VARCHZ, QM, ETMAX, UVMAX )


        ! READ IN VEGETATION ZONES AND PROPERTIES
!        CALL READ_TREES( 27, IMAX, JMAX, VEGZONE, VEGFOL, VEGRELFLG, VEGDENSITY, VEGPROP )


        WRITE(*,'(1X,A,/)') 'COMPLETED READING INPUT FILES'

! ==============================================================================
!
!       COMMENCE TIME MARCHING
!
! ==============================================================================
        DO WHILE (TIME .LT. TIMESM)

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
                    ! SEARCH FOR THE NEIGHBOURING WET CELL WITH HIGHEST WATER LEVEL
                    PTR => ETU(I,J)
                    IF( IACT(IP1,J) .AND. ETU(IP1,J).GT.PTR ) THEN
                        PTR => ETU(IP1,J)
                    END IF
                    IF( IACT(IM1,J) .AND. ETU(IM1,J).GT.PTR ) THEN
                        PTR => ETU(IM1,J)
                    END IF
                    IF( IACT(I,JP1) .AND. ETU(I,JP1).GT.PTR ) THEN
                        PTR => ETU(I,JP1)
                    END IF
                    IF( IACT(I,JM1) .AND. ETU(I,JM1).GT.PTR ) THEN
                        PTR => ETU(I,JM1)
                    END IF

                    IF( (PTR-ETU(I,J)) .GT. PRESET*2.0 ) THEN
                        ETU(I,J) = ETU(I,J) + PRESET
                        PTR = PTR - PRESET
                    END IF
                END IF
            END DO
        END DO

        ! ALTERNATE THE OPERATORS
        IF( NFLALT.NE.0 ) THEN
            ALTER = .NOT. ALTER
        END IF

        IF( ALTER ) THEN
            ! Y DIRECTION
            CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM )

            CALL HYDMODY( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                     IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

            IF(NFLTVD .NE. 0) THEN
                CALL TVDY(IMAX, JMAX, IWET, IACT, H, ETL, QXL, QYL, ETU, QXU, QYU, DT/DX)
            END IF

            ! X DIRECTION
            CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM )

            CALL HYDMODX( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                     IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

            IF(NFLTVD .NE. 0) THEN
                CALL TVDX(IMAX, JMAX, IWET, IACT, H, ETL, QXL, QYL, ETU, QXU, QYU, DT/DX)
            END IF
        ELSE
            ! X DIRECTION
            CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM )

            CALL HYDMODX( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                     IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

            IF(NFLTVD .NE. 0) THEN
                CALL TVDX(IMAX, JMAX, IWET, IACT, H, ETL, QXL, QYL, ETU, QXU, QYU, DT/DX)
            END IF

            ! Y DIRECTION
            CALL HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ETU, QXU, QYU, QM )

            CALL HYDMODY( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                     IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

            IF(NFLTVD .NE. 0) THEN
                CALL TVDY(IMAX, JMAX, IWET, IACT, H, ETL, QXL, QYL, ETU, QXU, QYU, DT/DX)
            END IF
        END IF

        ! CALCULATE BED SHEAR STRESSES
        CALL BED_SHEAR( IMAX, JMAX, NFLCHZ, PRESET, H, ETU, QXU, QYU, VARCHZ, TAUX, TAUY, TAUMAX )

        ! RECORD THE MAXIMUM WATER LEVELS AND VELOCITIES
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IACT(I,J) ) THEN
                    IF( ETU(I,J).GT.ETMAX(I,J) ) THEN
                        ETMAX(I,J) = ETU(I,J)
                    END IF

                    VELMAX = SQRT(QXU(I,J)*QXU(I,J) + QYU(I,J)*QYU(I,J)) / (H(I,J)+ETU(I,J))
                    IF( VELMAX .GT. UVMAX(I,J) ) THEN
                        UVMAX(I,J) = VELMAX
                    END IF
                END IF
            END DO
        END DO

        ! OUTPUT MONITORING POINT DATA
        IF( NMONIT .GT. 0 ) THEN
            IF(TIME .GE. TMONITOR) THEN
                CALL OUTPUT_MONIT(12, IMAX, JMAX, TIME, H, ETU, QXU, QYU, TAUX, TAUY)
            END IF
        END IF

        ! OUTPUT DATA FOR WHOLE DOMAIN
        IF(TIME .GE. TOUTPUT) THEN
            CALL OUTPUT_DOMAIN( 13, IMAX, JMAX, NUMOUT, NUMTSTEP, TIME, DX, &
    &                           IWETTMP, H, ETU, QXU, QYU, TAUX, TAUY )
        END IF
! ==============================================================================
!
!       END OF TIME MARCHING
!
! ==============================================================================
        END DO


        ! OUTPUT MAXIMUM VALUES OVER SIMULATION DURATION
        CALL OUTPUT_MAXVALS(13, IMAX, JMAX, DX, IWETTMP, H, ETMAX, UVMAX, TAUMAX)

        ! DISPLAY PROGRAM DURATION
        CALL OUTPUT_DURATION()

END PROGRAM DIVAST_TVD
