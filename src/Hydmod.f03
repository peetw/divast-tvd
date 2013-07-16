MODULE HYDMOD

    USE ADVECTION
    USE TURBULENCE
    USE ROUGHNESS
    USE VEGETATION

    IMPLICIT NONE

    REAL, DIMENSION(:,:), ALLOCATABLE, PRIVATE :: ETM, QXM, QYM

CONTAINS

! ------------------------------------------------------------------------------
!
!       STANDARD MACCORMACK SCHEME IN X DIRECTION
!       INPUT    :  NFLCHZ = 1, 2 OR 3 (CONST, MANNING OR COLEBROOK-WHITE)
!                   ETL - WATER LEVEL AT TIME N
!
!       IN & OUT :  QXL,QYL - BEFORE INPUT THEY SHOULD BE VALUES AT TIME N
!                             QXL AND QYL MAY BE ADJUSTED BY WETTING/DRYING SCHEME
!       OUTPUT   :  ETU,QXU,QYU - VALUES AT TIME N+1
!                   IACT - NEEDED BY TVDX
!
! ------------------------------------------------------------------------------
    SUBROUTINE HYDMODX( IMAX, JMAX, NFLCHZ, NFLEDV, DPMIN, PRESES, DET, DT, DX, CORI, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLCHZ, NFLEDV
        REAL, INTENT(IN) :: DPMIN, PRESES, DET, DT, DX, CORI, BETA, EDCOEF
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET, IALL
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: VARCHZ, QM, H
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(INOUT) :: IACT
        REAL, DIMENSION(IMAX,JMAX), INTENT(INOUT) :: ETL, QXL, QYL, ETU, QXU, QYU

        ! LOCAL VARIABLES
        INTEGER :: I, J, IM1, IM2, IP1, IP2
        REAL :: TTMP, DTDX, DTDXSQ, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, QXTMP, QYTMP, ETTMP
        ALLOCATE( DP(IMAX,JMAX), CHZ(IMAX,JMAX), EDV(IMAX,JMAX), VEGDRAG(IMAX,JMAX), &
    &             FX(IMAX,JMAX), FY(IMAX,JMAX), ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX) )

        ! =========================================
        ! See pages 40-44 of ENT722 Section 1 notes
        ! =========================================

        DTDX = DT / DX
        DTDXSQ = DTDX / DX
        HDT = 0.5 * DT
        HDTDXG = 0.5 * DTDX * 9.81
        DTDXBETA = DTDX * BETA
        DTG = DT * 9.81
        DTCORI = DT * CORI

        ! ------------ RESET AND PREDICTOR STEP ------------
        !$OMP PARALLEL
        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN    ! DRYING CHECK
                    DP(I,J) = H(I,J) + ETU(I,J)
                    IF( DP(I,J) .GT. DPMIN ) THEN
                        IACT(I,J) = .TRUE.
                        QXL(I,J) = QXU(I,J)
                        QYL(I,J) = QYU(I,J)
                    ELSE
                        IACT(I,J) = .FALSE.
                        QXL(I,J) = 0.0
                        QYL(I,J) = 0.0
                    END IF
                    ETL(I,J) = ETU(I,J)
                END IF
            END DO
        END DO
        !$OMP END DO

        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 2, IMAX-1
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I-1,J)) .OR. (.NOT.IACT(I+1,J)) ) THEN
                        QXL(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        CALL ADVEC( IMAX, JMAX, IACT, QXL, QYL, QXL, DP )                    ! CALCULATE ADVECTION TERMS
        CALL DRAG( IMAX, JMAX, IWET, IACT, QXL, QYL, QXL, DP )               ! CALCULATE VEGETATIVE DRAG FORCE
        CALL CHEZY( IMAX, JMAX, NFLCHZ, IACT, VARCHZ, QXL, QYL )             ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, DX, NFLEDV, IACT, EDCOEF, QXL, QYL, CHZ, DP ) ! CALCULATE EDDY VISCOSITY

        !$OMP PARALLEL
        !$OMP DO PRIVATE(I, J, IP1, TTMP, QXTMP, QYTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IP1 = I + 1
                        IP2 = MIN(IMAX, I+2)
                        IF( IACT(IP1,J) .AND. IACT(I-1,J) )  THEN
                            ! ADVECTIVE ACCELERATION - X DIRECTION
                            QXTMP = QXL(I,J) - DTDXBETA*(FX(IP1,J)-FX(I,J))

                            ! CORIOLIS FORCE - X DIRECTION
                            QXTMP = QXTMP + DTCORI*QYL(I,J)

                            ! VEGATATIVE DRAG FORCE - X DIRECTION
                            QXTMP = QXTMP - DT*VEGDRAG(I,J)

                            ! PRESSURE GRADIENT (WATER SLOPE) - X DIRECTION
                            TTMP = ETL(IP1,J) - ETL(I,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(IP1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IP1,J))*SIGN(DET,TTMP)
                            ELSE
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IP1,J))*TTMP
                            END IF

                            ! BED FRICTION - X DIRECTION
                            TTMP = DTG * SQRT(QXL(I,J)**2 + QYL(I,J)**2) / (DP(I,J) * CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QXTMP = QXTMP - TTMP*QXL(I,J)     ! EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QXTMP = QXTMP / (1.0+TTMP)        ! SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! TURBULENCE - X DIRECTION
                            QXM(I,J) = QXTMP + 2.0 * DTDXSQ * EDV(I,J) * (QXL(IP2,J)-2.0*QXL(IP1,J)+QXL(I,J))
                        ELSE
                            QXM(I,J) = 0.0
                        END IF

                        ! ADVECTIVE ACCELERATION - Y DIRECTION
                        QYTMP = QYL(I,J) - DTDXBETA * (FY(IP1,J)-FY(I,J))

                        ! TURBULENCE - Y DIRECTION
                        QYM(I,J) = QYTMP + DTDXSQ * EDV(I,J) * (QYL(IP2,J)-2.0*QYL(IP1,J)+QYL(I,J))

                        ! CONTINUITY EQUATION - X DIRECTION
                        ETM(I,J) = ETL(I,J) - DTDX*(QXL(IP1,J)-QXL(I,J)) + HDT*QM(I,J)
                    ELSE
                        ! INACTIVE POINTS
                        ETM(I,J) = ETL(I,J) - DTDX*(QXL(I+1,J)-QXL(I,J)) + HDT*QM(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO


        ! -------------- CORRECTOR STEP --------------
        ! INTRODUCE B.C.
        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN
                    IF( .NOT. IWET(I,J) ) THEN
                        ETM(I,J) = ETL(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF

                    DP(I,J) = H(I,J) + ETM(I,J)
                    IF( IACT(I,J) .AND. DP(I,J).LT.DPMIN ) THEN
                        IACT(I,J) = .FALSE.
                        QXM(I,J) = 0.0
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO

        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 2, IMAX-1
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I-1,J)) .OR. (.NOT.IACT(I+1,J)) ) THEN
                        QXM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        CALL ADVEC( IMAX, JMAX, IACT, QXM, QYM, QXM, DP )                    ! CALCULATE ADVECTION TERMS
        CALL DRAG( IMAX, JMAX, IWET, IACT, QXM, QYM, QXM, DP )               ! CALCULATE VEGETATIVE DRAG FORCE
        CALL CHEZY( IMAX, JMAX, NFLCHZ, IACT, VARCHZ, QXM, QYM )             ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, DX, NFLEDV, IACT, EDCOEF, QXM, QYM, CHZ, DP ) ! CALCULATE EDDY VISCOSITY

        !$OMP PARALLEL DO PRIVATE(I, J, IM1, TTMP, QXTMP, QYTMP, ETTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IM1 = I - 1
                        IM2 = MAX(1, I-2)
                        IF( IACT(IM1,J) .AND. IACT(I+1,J) )  THEN
                            ! ADVECTIVE ACCELERATION - X DIRECTION
                            QXTMP = QXL(I,J) - DTDXBETA*(FX(I,J)-FX(IM1,J))

                            ! CORIOLIS FORCE - X DIRECTION
                            QXTMP = QXTMP + DTCORI*QYM(I,J)

                            ! VEGETATIVE DRAG FORCE - X DIRECTION
                            QXTMP = QXTMP - DT*VEGDRAG(I,J)

                            ! PRESSURE GRADIENT (WATER SLOPE) - X DIRECTION
                            TTMP = ETM(I,J) - ETM(IM1,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(IM1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IM1,J))*SIGN(DET,TTMP)
                            ELSE
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IM1,J))*TTMP
                            END IF

                            ! BED FRICTION - X DIRECTION
                            TTMP = DTG * SQRT(QXM(I,J)**2 + QYM(I,J)**2) / (DP(I,J) * CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QXTMP = QXTMP - TTMP*QXM(I,J)     ! EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QXTMP = QXTMP / (1.0+TTMP)        ! SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! TURBULENCE - X DIRECTION
                            QXTMP = QXTMP + 2.0 * DTDXSQ * EDV(I,J) * (QXM(I,J)-2.0*QXM(IM1,J)+QXM(IM2,J))
                        ELSE
                            QXTMP = 0.0
                        END IF

                        ! ADVECTIVE ACCELERATION - Y DIRECTION
                        QYTMP = QYL(I,J) - DTDXBETA * (FY(I,J)-FY(IM1,J))

                        ! TURBULENCE - Y DIRECTION
                        QYTMP = QYTMP + DTDXSQ * EDV(I,J) * (QYM(I,J)-2.0*QYM(IM1,J)+QYM(IM2,J))

                        ! CONTINUITY EQUATION - X DIRECTION
                        ETTMP = ETL(I,J) - DTDX*(QXM(I,J)-QXM(IM1,J)) + HDT*QM(I,J)

                        ! FINAL VALUE = 1/2 * (PREDICTOR + CORRECTOR)
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXTMP )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYTMP )
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETTMP )
                    ELSE
                        ! INACTIVE POINTS
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QXM(I,J)-QXM(I-1,J))+HDT*QM(I,J) )
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        DEALLOCATE( CHZ, EDV, DP, FX, FY, ETM, QXM, QYM, VEGDRAG )

    END SUBROUTINE HYDMODX



! ------------------------------------------------------------------------------
!
!       STANDARD MACCORMACK SCHEME IN Y DIRECTION
!       INPUT    :  NFLCHZ = 1, 2 OR 3 (CONST, MANNING OR COLEBROOK-WHITE)
!                   ETL - WATER LEVEL AT TIME N
!
!       IN & OUT :  QXL,QYL - BEFORE INPUT THEY SHOULD BE VALUES AT TIME N
!                             QXL AND QYL MAY BE ADJUSTED BY WETTING/DRYING SCHEME
!       OUTPUT   :  ETU,QXU,QYU - VALUES AT TIME N+1
!                   IACT - NEEDED BY TVDY
!
! ------------------------------------------------------------------------------
    SUBROUTINE HYDMODY( IMAX, JMAX, NFLCHZ, NFLEDV, DPMIN, PRESES, DET, DT, DX, CORI, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLCHZ, NFLEDV
        REAL, INTENT(IN) :: DPMIN, PRESES, DET, DT, DX, CORI, BETA, EDCOEF
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET, IALL
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: VARCHZ, QM, H
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(INOUT) :: IACT
        REAL, DIMENSION(IMAX,JMAX), INTENT(INOUT) :: ETL, QXL, QYL, ETU, QXU, QYU

        ! LOCAL VARIABLES
        INTEGER :: I, J, JM1, JM2, JP1, JP2
        REAL :: TTMP, DTDX, DTDXSQ, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, QXTMP, QYTMP, ETTMP
        ALLOCATE( DP(IMAX,JMAX), CHZ(IMAX,JMAX), EDV(IMAX,JMAX), VEGDRAG(IMAX,JMAX), &
    &             FX(IMAX,JMAX), FY(IMAX,JMAX), ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX) )

        ! =========================================
        ! See pages 40-44 of ENT722 Section 1 notes
        ! =========================================

        DTDX = DT / DX
        DTDXSQ = DTDX / DX
        HDT = 0.5 * DT
        HDTDXG = 0.5 * DTDX * 9.81
        DTDXBETA = DTDX * BETA
        DTG = DT * 9.81
        DTCORI = DT * CORI

        ! ------------ RESET AND PREDICTOR STEP ------------
        !$OMP PARALLEL
        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN    ! DRYING CHECK
                    DP(I,J) = H(I,J) + ETU(I,J)
                    IF( DP(I,J) .GT. DPMIN ) THEN
                        IACT(I,J) = .TRUE.
                        QXL(I,J) = QXU(I,J)
                        QYL(I,J) = QYU(I,J)
                    ELSE
                        IACT(I,J) = .FALSE.
                        QXL(I,J) = 0.0
                        QYL(I,J) = 0.0
                    END IF
                    ETL(I,J) = ETU(I,J)
                END IF
            END DO
        END DO
        !$OMP END DO

        !$OMP DO PRIVATE(I, J)
        DO J = 2, JMAX-1
            DO I = 1, IMAX
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I,J-1)) .OR. (.NOT.IACT(I,J+1)) ) THEN
                        QYL(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        CALL ADVEC( IMAX, JMAX, IACT, QXL, QYL, QYL, DP )                    ! CALCULATE ADVECTION TERMS
        CALL DRAG( IMAX, JMAX, IWET, IACT, QXL, QYL, QYL, DP )               ! CALCULATE VEGETATIVE DRAG FORCE
        CALL CHEZY( IMAX, JMAX, NFLCHZ, IACT, VARCHZ, QXL, QYL )             ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, DX, NFLEDV, IACT, EDCOEF, QXL, QYL, CHZ, DP ) ! CALCULATE EDDY VISCOSITY

        !$OMP PARALLEL
        !$OMP DO PRIVATE(I, J, JP1, TTMP, QXTMP, QYTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        JP1 = J + 1
                        JP2 = MIN(JMAX, J+2)
                        IF( IACT(I,JP1) .AND. IACT(I,J-1) )  THEN
                            ! ADVECTIVE ACCELERATION - Y DIRECTION
                            QYTMP = QYL(I,J) - DTDXBETA*(FY(I,JP1)-FY(I,J))

                            ! CORIOLIS FORCE - Y DIRECTION
                            QYTMP = QYTMP - DTCORI*QXL(I,J)

                            ! VEGETATIVE DRAG FORCE - Y DIRECTION
                            QYTMP = QYTMP - DT*VEGDRAG(I,J)

                            ! PRESSURE GRADIENT (WATER SLOPE) - Y DIRECTION
                            TTMP = ETL(I,JP1) - ETL(I,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(I,JP1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JP1))*SIGN(DET,TTMP)
                            ELSE
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JP1))*TTMP
                            END IF

                            ! BED FRICTION - Y DIRECTION
                            TTMP = DTG * SQRT(QXL(I,J)**2 + QYL(I,J)**2) / (DP(I,J) * CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QYTMP = QYTMP - TTMP*QYL(I,J)     ! EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QYTMP = QYTMP / (1.0+TTMP)        ! SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! TURBULENCE - Y DIRECTION
                            QYM(I,J) = QYTMP + 2.0 * DTDXSQ * EDV(I,J) * (QYL(I,JP2)-2.0*QYL(I,JP1)+QYL(I,J))
                        ELSE
                            QYM(I,J) = 0.0
                        END IF

                        ! ADVECTIVE ACCELERATION - X DIRECTION
                        QXTMP = QXL(I,J) - DTDXBETA * (FX(I,JP1)-FX(I,J))

                        ! TURBULENCE - X DIRECTION
                        QXM(I,J) = QXTMP + DTDXSQ * EDV(I,J) * (QXL(I,JP2)-2.0*QXL(I,JP1)+QXL(I,J))

                        ! CONTINUITY EQUATION - Y DIRECTION
                        ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,JP1)-QYL(I,J)) + HDT*QM(I,J)
                    ELSE
                        ! INACTIVE POINTS
                        ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,J+1)-QYL(I,J)) + HDT*QM(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO


        ! -------------- CORRECTOR STEP --------------
        ! INTRODUCE B.C.
        !$OMP DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN
                    IF( .NOT. IWET(I,J) ) THEN
                        ETM(I,J) = ETL(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF

                    DP(I,J) = H(I,J) + ETM(I,J)
                    IF( IACT(I,J) .AND. DP(I,J).LT.DPMIN ) THEN
                        IACT(I,J) = .FALSE.
                        QXM(I,J) = 0.0
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO

        !$OMP DO PRIVATE(I, J)
        DO J = 2, JMAX-1
            DO I = 1, IMAX
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I,J-1)) .OR. (.NOT.IACT(I,J+1)) ) THEN
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END DO
        !$OMP END PARALLEL

        CALL ADVEC( IMAX, JMAX, IACT, QXM, QYM, QYM, DP )                    ! CALCULATE ADVECTION TERMS
        CALL DRAG( IMAX, JMAX, IWET, IACT, QXM, QYM, QYM, DP )               ! CALCULATE VEGETATIVE DRAG FORCE
        CALL CHEZY( IMAX, JMAX, NFLCHZ, IACT, VARCHZ, QXM, QYM )             ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, DX, NFLEDV, IACT, EDCOEF, QXM, QYM, CHZ, DP ) ! CALCULATE EDDY VISCOSITY

        !$OMP PARALLEL DO PRIVATE(I, J, JM1, TTMP, QXTMP, QYTMP, ETTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        JM1 = J - 1
                        JM2 = MAX(1, J-2)
                        IF( IACT(I,JM1) .AND. IACT(I,J+1) )  THEN
                            ! ADVECTIVE ACCELERATION - Y DIRECTION
                            QYTMP = QYL(I,J) - DTDXBETA*(FY(I,J)-FY(I,JM1))

                            ! CORIOLIS FORCE - Y DIRECTION
                            QYTMP = QYTMP - DTCORI*QXM(I,J)

                            ! VEGETATIVE DRAG FORCE - Y DIRECTION
                            QYTMP = QYTMP - DT*VEGDRAG(I,J)

                            ! PRESSURE GRADIENT (WATER SLOPE) - Y DIRECTION
                            TTMP = ETM(I,J) - ETM(I,JM1)

                            IF( (DP(I,J).LT.PRESES .OR. DP(I,JM1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JM1))*SIGN(DET,TTMP)
                            ELSE
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JM1))*TTMP
                            END IF

                            ! BED FRICTION - Y DIRECTION
                            TTMP = DTG * SQRT(QXM(I,J)**2 + QYM(I,J)**2) / (DP(I,J) * CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QYTMP = QYTMP - TTMP*QYM(I,J)     ! EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QYTMP = QYTMP / (1.0+TTMP)        ! SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! TURBULENCE - Y DIRECTION
                            QYTMP = QYTMP + 2.0 * DTDXSQ * EDV(I,J) * (QYM(I,J)-2.0*QYM(I,JM1)+QYM(I,JM2))
                        ELSE
                            QYTMP = 0.0
                        END IF

                        ! ADVECTIVE ACCELERATION - X DIRECTION
                        QXTMP = QXL(I,J) - DTDXBETA * (FX(I,J)-FX(I,JM1))

                        ! TURBULENCE - X DIRECTION
                        QXTMP = QXTMP + DTDXSQ * EDV(I,J) * (QXM(I,J)-2.0*QXM(I,JM1)+QXM(I,JM2))

                        ! CONTINUITY EQUATION - Y DIRECTION
                        ETTMP = ETL(I,J) - DTDX*(QYM(I,J)-QYM(I,JM1)) + HDT*QM(I,J)

                        ! FINAL VALUE = 1/2 * (PREDICTOR + CORRECTOR)
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXTMP )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYTMP )
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETTMP )
                    ELSE
                        ! INACTIVE POINTS
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QYM(I,J)-QYM(I,J-1))+HDT*QM(I,J) )
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        DEALLOCATE( CHZ, EDV, DP, FX, FY, ETM, QXM, QYM, VEGDRAG )

    END SUBROUTINE HYDMODY

END MODULE HYDMOD
