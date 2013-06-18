MODULE HYDMOD

    USE ROUGHNESS
    USE TURBULENCE
    USE FUFV_GUGV
    USE VEGETATION

    IMPLICIT NONE

    REAL, DIMENSION(:,:), ALLOCATABLE :: ETM, QXM, QYM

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
    SUBROUTINE HYDMODX( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLCHZ, NFLEDV
        REAL, INTENT(IN) :: PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET, IALL
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: VARCHZ, QM, H
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(OUT) :: IACT
        REAL, DIMENSION(IMAX,JMAX), INTENT(OUT) :: ETL, QXL, QYL, ETU, QXU, QYU

        ! LOCAL VARIABLES
        INTEGER I, IM1, IP1, J
        REAL(4) TTMP, DTDX, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, DET, QXTMP, QYTMP, ETTMP
        ALLOCATE( CHZ(IMAX,JMAX), EDV(IMAX,JMAX), DP(IMAX,JMAX), FX(IMAX,JMAX), FY(IMAX,JMAX), &
    &             ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX) )


        ! =========================================
        ! See pages 40-44 of ENT722 Section 1 notes
        ! =========================================


        DTDX = DT / DX
        HDT = 0.5 * DT
        HDTDXG = 0.5 * DTDX * 9.81
        DTDXBETA = DTDX * BETA
        DTG = DT * 9.81
        DTCORI = DT * 3.1415926 * SIN(ANGLAT * 3.1415926 / 180.0) / 21600.0
        DET = SSLOPE * DX

        ! ------------ RESET AND PREDICTOR STEP ------------
        !$OMP PARALLEL DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN    ! DRYING CHECK
                    DP(I,J) = H(I,J) + ETU(I,J)
                    IF( DP(I,J) .GT. PRESET ) THEN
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
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO PRIVATE(I, J, IM1, IP1)
        DO J = 1, JMAX
            DO I = 2, IMAX-1
                IM1 = I - 1
                IP1 = I + 1
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(IM1,J)) .OR. (.NOT.IACT(IP1,J)) ) THEN
                        QXL(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        CALL CHEZY( IMAX, JMAX, PRESET, NFLCHZ, VARCHZ, QXL, QYL )  ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QXL, QYL, CHZ ) ! CALCULATE EDDY VISCOSITY
        CALL FUFV( IMAX, JMAX, IACT, QXL, QYL, DP )

        !$OMP PARALLEL DO PRIVATE(I, J, IM1, IP1, TTMP, QXTMP, QYTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IM1 = I - 1
                IP1 = I + 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IF( IACT(IP1,J) .AND. IACT(IM1,J) )  THEN
                            ! Advective acceleration and coriolis force - X direction
                            QXTMP = QXL(I,J) - DTDXBETA*(FX(IP1,J)-FX(I,J)) + DTCORI*QYL(I,J)

                            ! Pressure gradient (water slope) - X direction
                            TTMP = ETL(IP1,J) - ETL(I,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(IP1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IP1,J))*SIGN(DET,TTMP)
                            ELSE
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IP1,J))*TTMP
                            END IF

                            ! Bed friction - X direction
                            TTMP = DTG*SQRT(QXL(I,J)**2+QYL(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QXTMP = QXTMP - TTMP*QXL(I,J)     !EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QXTMP = QXTMP / (1.0+TTMP)        !SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! Turbulence - X direction
                            QXM(I,J) = QXTMP + 2*DT/(DX*DX) * EDV(I,J) * (QXL(IP1,J)-QXL(I,J))
                        ELSE
                            QXM(I,J) = 0.0
                        END IF

                        ! Advective acceleration - Y direction
                        QYTMP = QYL(I,J) - DTDXBETA*(FY(IP1,J)-FY(I,J))

                        ! Turbulence - Y direction
                        QYM(I,J) = QYTMP + DT/(DX*DX)*EDV(I,J)*(QXL(IP1,J)-QXL(I,J))

                        ! Continuity equation - X direction
                        ETM(I,J) = ETL(I,J) - DTDX*(QXL(IP1,J)-QXL(I,J)) + HDT*QM(I,J)
                    ELSE
                        ! INACTIVE POINTS
                        ETM(I,J) = ETL(I,J) - DTDX*(QXL(IP1,J)-QXL(I,J)) + HDT*QM(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO


        ! -------------- CORRECTOR STEP --------------
        ! INTRODUCE B.C.
        !$OMP PARALLEL DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN
                    IF( .NOT. IWET(I,J) ) THEN
                        ETM(I,J) = ETL(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF

                    DP(I,J) = H(I,J) + ETM(I,J)
                    IF( IACT(I,J) .AND. DP(I,J).LT.PRESET ) THEN
                        IACT(I,J) = .FALSE.
                        QXM(I,J) = 0.0
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO PRIVATE(I, J, IM1, IP1)
        DO J = 1, JMAX
            DO I = 2, IMAX-1
                IM1 = I - 1
                IP1 = I + 1
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(IM1,J)) .OR. (.NOT.IACT(IP1,J)) ) THEN
                        QXM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        CALL CHEZY( IMAX, JMAX, PRESET, NFLCHZ, VARCHZ, QXM, QYM )  ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QXM, QYM, CHZ ) ! CALCULATE EDDY VISCOSITY
        CALL FUFV( IMAX, JMAX, IACT, QXM, QYM, DP )

        !$OMP PARALLEL DO PRIVATE(I, J, IM1, IP1, TTMP, QXTMP, QYTMP, ETTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IM1 = I - 1
                IP1 = I + 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IF( IACT(IM1,J) .AND. IACT(IP1,J) )  THEN
                            ! Advective acceleration and coriolis force - X direction
                            QXTMP = QXL(I,J) - DTDXBETA*(FX(I,J)-FX(IM1,J)) + DTCORI*QYM(I,J)

                            ! Pressure gradient (water slope) - X direction
                            TTMP = ETM(I,J) - ETM(IM1,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(IM1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IM1,J))*SIGN(DET,TTMP)
                            ELSE
                                QXTMP = QXTMP - HDTDXG*(DP(I,J)+DP(IM1,J))*TTMP
                            END IF

                            ! Bed friction - X direction
                            TTMP = DTG*SQRT(QXM(I,J)**2+QYM(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QXTMP = QXTMP - TTMP*QXM(I,J)
                            ELSE
                                QXTMP = QXTMP / (1.0+TTMP)
                            END IF

                            ! Turbulence - X direction
                            QXTMP = QXTMP + 2*DT/(DX*DX) * EDV(I,J) * (QXM(I,J)-QXM(IM1,J))
                        ELSE
                            QXTMP = 0.0
                        END IF
                        ! Advective acceleration - Y direction
                        QYTMP = QYL(I,J) - DTDXBETA*(FY(I,J)-FY(IM1,J))

                        ! Turbulence - Y direction
                        QYTMP = QYTMP + DT/(DX*DX)*EDV(I,J)*(QXM(I,J)-QXM(IM1,J))

                        ! Continuity equation - X direction
                        ETTMP = ETL(I,J) - DTDX*(QXM(I,J)-QXM(IM1,J)) + HDT*QM(I,J)

                        ! Final value = 1/2 * (predictor + corrector)
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXTMP )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYTMP )
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETTMP )
                    ELSE
                        ! INACTIVE POINTS
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QXM(I,J)-QXM(IM1,J))+HDT*QM(I,J) )
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        DEALLOCATE( CHZ, EDV, DP, FX, FY, ETM, QXM, QYM )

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
    SUBROUTINE HYDMODY( IMAX, JMAX, NFLCHZ, NFLEDV, PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF, &
    &                   IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLCHZ, NFLEDV
        REAL, INTENT(IN) :: PRESET, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, EDCOEF
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET, IALL
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: VARCHZ, QM, H
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(OUT) :: IACT
        REAL, DIMENSION(IMAX,JMAX), INTENT(OUT) :: ETL, QXL, QYL, ETU, QXU, QYU

        ! LOCAL VARIABLES
        INTEGER I, J, JM1, JP1
        REAL(4) TTMP, DTDX, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, DET, QXTMP, QYTMP, ETTMP
        ALLOCATE( CHZ(IMAX,JMAX), EDV(IMAX,JMAX), DP(IMAX,JMAX), FX(IMAX,JMAX), FY(IMAX,JMAX), &
    &             ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX) )


        ! =========================================
        ! See pages 40-44 of ENT722 Section 1 notes
        ! =========================================


        DTDX = DT / DX
        HDT = 0.5 * DT
        HDTDXG = 0.5 * DTDX * 9.81
        DTDXBETA = DTDX * BETA
        DTG = DT * 9.81
        DTCORI = DT * 3.1415926 * SIN(ANGLAT * 3.1415926 / 180.0) / 21600.0
        DET = SSLOPE * DX

        ! ------------ RESET AND PREDICTOR STEP ------------
        !$OMP PARALLEL DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN    ! DRYING CHECK
                    DP(I,J) = H(I,J) + ETU(I,J)
                    IF( DP(I,J) .GT. PRESET ) THEN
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
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO PRIVATE(I, J, JM1, JP1)
        DO J = 2, JMAX-1
            JM1 = J - 1
            JP1 = J + 1
            DO I = 1, IMAX
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I,JM1)) .OR. (.NOT.IACT(I,JP1)) ) THEN
                        QYL(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        CALL CHEZY( IMAX, JMAX, PRESET, NFLCHZ, VARCHZ, QXL, QYL )  ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QXL, QYL, CHZ ) ! CALCULATE EDDY VISCOSITY
        CALL GUGV( IMAX, JMAX, IACT, QXL, QYL, DP )

        !$OMP PARALLEL DO PRIVATE(I, J, JM1, JP1, TTMP, QXTMP, QYTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            JM1 = J - 1
            JP1 = J + 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IF( IACT(I,JP1) .AND. IACT(I,JM1) )  THEN
                            ! Advective acceleration and coriolis force - Y direction
                            QYTMP = QYL(I,J) - DTDXBETA*(FY(I,JP1)-FY(I,J)) - DTCORI*QXL(I,J)

                            ! Pressure gradient (water slope) - Y direction
                            TTMP = ETL(I,JP1) - ETL(I,J)

                            IF( (DP(I,J).LT.PRESES .OR. DP(I,JP1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JP1))*SIGN(DET,TTMP)
                            ELSE
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JP1))*TTMP
                            END IF

                            ! Bed friction - Y direction
                            TTMP = DTG*SQRT(QXL(I,J)**2+QYL(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QYTMP = QYTMP - TTMP*QYL(I,J)     !EXPLICIT SCHEME FOR BED FRICTION TERM
                            ELSE
                                QYTMP = QYTMP / (1.0+TTMP)        !SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
                            END IF

                            ! Turbulence - Y direction
                            QYM(I,J) = QYTMP + 2*DT/(DX*DX) * EDV(I,J) * (QYL(I,JP1)-QYL(I,J))
                        ELSE
                            QYM(I,J) = 0.0
                        END IF

                        ! Advective acceleration - X direction
                        QXTMP = QXL(I,J) - DTDXBETA*(FX(I,JP1)-FX(I,J))

                        ! Turbulence - X direction
                        QXM(I,J) = QXTMP + DT/(DX*DX)*EDV(I,J)*(QYL(I,JP1)-QYL(I,J))

                        ! Continuity equation - Y direction
                        ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,JP1)-QYL(I,J)) + HDT*QM(I,J)
                    ELSE
                        ! INACTIVE POINTS
                        ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,JP1)-QYL(I,J)) + HDT*QM(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO


        ! -------------- CORRECTOR STEP --------------
        ! INTRODUCE B.C.
        !$OMP PARALLEL DO PRIVATE(I, J)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IALL(I,J) ) THEN
                    IF( .NOT. IWET(I,J) ) THEN
                        ETM(I,J) = ETL(I,J)
                        QXM(I,J) = QXL(I,J)
                        QYM(I,J) = QYL(I,J)
                    END IF

                    DP(I,J) = H(I,J) + ETM(I,J)
                    IF( IACT(I,J) .AND. DP(I,J).LT.PRESET ) THEN
                        IACT(I,J) = .FALSE.
                        QXM(I,J) = 0.0
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        !$OMP PARALLEL DO PRIVATE(I, J, JM1, JP1)
        DO J = 2, JMAX-1
            JM1 = J - 1
            JP1 = J + 1
            DO I = 1, IMAX
                IF( IWET(I,J) .AND. IACT(I,J) ) THEN    !THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
                    IF( (.NOT.IACT(I,JM1)) .OR. (.NOT.IACT(I,JP1)) ) THEN
                        QYM(I,J) = 0.0
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        CALL CHEZY( IMAX, JMAX, PRESET, NFLCHZ, VARCHZ, QXM, QYM )  ! CALCULATE CHEZY VALUE
        CALL EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QXM, QYM, CHZ ) ! CALCULATE EDDY VISCOSITY
        CALL GUGV( IMAX, JMAX, IACT, QXM, QYM, DP )

        !$OMP PARALLEL DO PRIVATE(I, J, JM1, JP1, TTMP, QXTMP, QYTMP, ETTMP) SCHEDULE(DYNAMIC, 10)
        DO J = 2, JMAX - 1
            JM1 = J - 1
            JP1 = J + 1
            DO I = 2, IMAX - 1
                IF( IWET(I,J) ) THEN
                    IF( IACT(I,J) ) THEN
                        ! ACTIVE POINTS
                        IF( IACT(I,JM1) .AND. IACT(I,JP1) )  THEN
                            ! Advective acceleration and coriolis force - Y direction
                            QYTMP = QYL(I,J) - DTDXBETA*(FY(I,J)-FY(I,JM1)) - DTCORI*QXM(I,J)

                            ! Pressure gradient (water slope) - Y direction
                            TTMP = ETM(I,J) - ETM(I,JM1)

                            IF( (DP(I,J).LT.PRESES .OR. DP(I,JM1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JM1))*SIGN(DET,TTMP)
                            ELSE
                                QYTMP = QYTMP - HDTDXG*(DP(I,J)+DP(I,JM1))*TTMP
                            END IF

                            ! Bed friction - Y direction
                            TTMP = DTG*SQRT(QXM(I,J)**2+QYM(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

                            IF(TTMP .LT. 0.3) THEN
                                QYTMP = QYTMP - TTMP*QYM(I,J)
                            ELSE
                                QYTMP = QYTMP / (1.0+TTMP)
                            END IF

                            ! Turbulence - Y direction
                            QYTMP = QYTMP + 2*DT/(DX*DX) * EDV(I,J) * (QYM(I,J)-QYM(I,JM1))
                        ELSE
                            QYTMP = 0.0
                        END IF
                        ! Advective acceleration - X direction
                        QXTMP = QXL(I,J) - DTDXBETA*(FX(I,J)-FX(I,JM1))

                        ! Turbulence - X direction
                        QXTMP = QXTMP + DT/(DX*DX)*EDV(I,J)*(QYM(I,J)-QYM(I,JM1))

                        ! Continuity equation - Y direction
                        ETTMP = ETL(I,J) - DTDX*(QYM(I,J)-QYM(I,JM1)) + HDT*QM(I,J)

                        ! Final value = 1/2 * (predictor + corrector)
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXTMP )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYTMP )
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETTMP )
                    ELSE
                        ! INACTIVE POINTS
                        ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QYM(I,J)-QYM(I,JM1))+HDT*QM(I,J) )
                        QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
                        QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
                    END IF
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

        DEALLOCATE( CHZ, EDV, DP, FX, FY, ETM, QXM, QYM )

    END SUBROUTINE HYDMODY

END MODULE HYDMOD
