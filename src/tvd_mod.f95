MODULE tvd

    IMPLICIT NONE

CONTAINS

! ------------------------------------------------------------------------------
!
!       OUTPUT: TVDE,TVDU,TVDV
!             CALL TVDX(IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX)
! ------------------------------------------------------------------------------
    SUBROUTINE TVDX(IMAX, JMAX, ACT, H, ET, QX, QY, DTDX)

        IMPLICIT NONE

        INTEGER,INTENT(IN) :: IMAX, JMAX
        LOGICAL(1),INTENT(IN) :: ACT(IMAX,JMAX)
        REAL(4),INTENT(IN) :: H(IMAX,JMAX), DTDX
        REAL(4),INTENT(INOUT):: ET(IMAX,JMAX), QX(IMAX,JMAX), QY(IMAX,JMAX)

!       LOCAL VARIABLES
        INTEGER I, J, IM1, IP1
        REAL(4) RPLUS, RMINUS, TTMP, DP, CR
        REAL(4),ALLOCATABLE:: DETM1(:,:), DQXM1(:,:), DQYM1(:,:), GPLUS(:,:), GMINUS(:,:)
        ALLOCATE(DETM1(IMAX,JMAX),DQXM1(IMAX,JMAX),DQYM1(IMAX,JMAX),GPLUS(IMAX,JMAX),GMINUS(IMAX,JMAX))

!       LOCAL INCREMENTS OF THE UNKNOWN VARIABLES
        DO J = 2, JMAX - 1
        DO I = 2, IMAX
            IM1 = I - 1
            IF( ACT(I,J) .AND. ACT(IM1,J) )  THEN
                DETM1(I, J) = ET(I, J) - ET(IM1, J)
                DQXM1(I, J) = QX(I, J) - QX(IM1, J)
                DQYM1(I, J) = QY(I, J) - QY(IM1, J)
            END IF
        END DO
        END DO

!       THE SUCCESSIVE GRADIENT RATIO AND G
        DO J = 2, JMAX - 1
        DO I = 1, IMAX
            IP1 = I + 1
            IM1 = I - 1
            IF( ACT(I,J) ) THEN
                IF( (I.EQ.1) .OR. (I.EQ.IMAX) ) THEN
                    RPLUS = 1.0
                    RMINUS = 1.0
                ELSE IF( ACT(IM1,J) .AND. ACT(IP1,J) )  THEN
                    TTMP = DETM1(I,J)*DETM1(IP1,J) + DQXM1(I,J)*DQXM1(IP1,J) + DQYM1(I,J)*DQYM1(IP1,J)
                    IF( I .EQ. 2 )  THEN
                        RMINUS = 1.0        !FORCE ZERO FLUX AT THE FIRST CELL INTERFACE
                    ELSE
                        RMINUS = TTMP / ( 1.0E-15 + DETM1(I,J)**2 + DQXM1(I,J)**2 + DQYM1(I,J)**2 )
                    END IF
                    IF( I .EQ. IMAX-1 )  THEN
                        RPLUS = 1.0         !FORCE ZERO FLUX AT THE LAST CELL INTERFACE
                    ELSE
                        RPLUS = TTMP / ( 1.0E-15 + DETM1(IP1,J)**2 + DQXM1(IP1,J)**2 + DQYM1(IP1,J)**2 )
                    END IF
                ELSE
                    RPLUS = 1.0
                    RMINUS = 1.0
                END IF
                DP = H(I,J) + ET(I,J)
                CR = DTDX * ( ABS(QX(I,J)/DP) + SQRT(9.81*DP) ) !Local courant no. !!!
                IF(CR .LT. 0.5) THEN
                    TTMP = 0.5 * CR * (1.0-CR)
                ELSE
                    TTMP = 0.125
                END IF
                GPLUS(I,J) = TTMP * ( 1.0 - MAX( 0.0, MIN(2.0*RPLUS,1.0) ) )
                GMINUS(I,J) = TTMP * ( 1.0 - MAX( 0.0, MIN(2.0*RMINUS,1.0) ) )
            END IF
        END DO
        END DO

!       EXTRA DIFFUSION FLUX
        DO J = 2, JMAX-1
        DO I = 2, IMAX
            IM1 = I - 1
            IF( ACT(IM1,J) .AND. ACT(I,J) )  THEN
                TTMP = GPLUS(IM1,J) + GMINUS(I,J)
                ET(I,J) = TTMP * DETM1(I,J)
                QX(I,J) = TTMP * DQXM1(I,J)
                QY(I,J) = TTMP * DQYM1(I,J)
            ELSE
                ET(I,J) = 0.0
                QX(I,J) = 0.0
                QY(I,J) = 0.0
            END IF
        END DO
        END DO

        DEALLOCATE( DETM1, DQXM1, DQYM1, GPLUS, GMINUS )

        RETURN

    END SUBROUTINE TVDX




! ------------------------------------------------------------------------------
!
!       OUTPUT: TVDE,TVDU,TVDV
!       CALL        TVDY( IMAX, JMAX, IACT, H, ETL, QXL, QYL, DT/DX )
! ------------------------------------------------------------------------------
    SUBROUTINE  TVDY( IMAX, JMAX, ACT, H, ET, QX, QY, DTDX )

        IMPLICIT NONE

        INTEGER,INTENT(IN) :: IMAX, JMAX
        LOGICAL(1),INTENT(IN) :: ACT(IMAX,JMAX)
        REAL(4),INTENT(IN) :: H(IMAX,JMAX), DTDX
        REAL(4),INTENT(INOUT):: ET(IMAX,JMAX), QX(IMAX,JMAX), QY(IMAX,JMAX)

!       LOCAL VARIABLES
        INTEGER I, J, JM1, JP1
        REAL(4) RPLUS, RMINUS, TTMP, DP, CR
        REAL(4),ALLOCATABLE:: DETM1(:,:), DQXM1(:,:), DQYM1(:,:), GPLUS(:,:), GMINUS(:,:)
        ALLOCATE(DETM1(IMAX,JMAX),DQXM1(IMAX,JMAX),DQYM1(IMAX,JMAX),GPLUS(IMAX,JMAX),GMINUS(IMAX,JMAX))

!       LOCAL INCREMENTS OF THE UNKNOWN VARIABLES
        DO J = 2, JMAX
            JM1 = J - 1
            DO I = 2, IMAX - 1
                IF( ACT(I,J) .AND. ACT(I,JM1) )  THEN
                    DETM1(I, J) = ET(I, J) - ET(I, JM1)
                    DQXM1(I, J) = QX(I, J) - QX(I, JM1)
                    DQYM1(I, J) = QY(I, J) - QY(I, JM1)
                END IF
            END DO
        END DO

!       THE SUCCESSIVE GRADIENT RATIO AND G
        DO J = 1, JMAX
            JP1 = J + 1
            JM1 = J - 1
            DO I = 2, IMAX - 1
                IF( ACT(I,J) ) THEN
                    IF( (J.EQ.1) .OR. (J.EQ.JMAX) ) THEN
                        RPLUS = 1.0
                        RMINUS = 1.0
                    ELSE IF( ACT(I,JM1) .AND. ACT(I,JP1) )  THEN
                        TTMP = DETM1(I,J)*DETM1(I,JP1) + DQXM1(I,J)*DQXM1(I,JP1) + DQYM1(I,J)*DQYM1(I,JP1)
                        IF( J .EQ. 2 )  THEN
                            RMINUS = 1.0        !FORCE ZERO FLUX AT THE FIRST CELL INTERFACE
                        ELSE
                            RMINUS = TTMP / ( 1.0E-15 + DETM1(I,J)**2 + DQXM1(I,J)**2 + DQYM1(I,J)**2 )
                        END IF
                        IF( J .EQ. JMAX-1 )  THEN
                            RPLUS = 1.0         !FORCE ZERO FLUX AT THE LAST CELL INTERFACE
                        ELSE
                            RPLUS = TTMP / ( 1.0E-15 + DETM1(I,JP1)**2 + DQXM1(I,JP1)**2 + DQYM1(I,JP1)**2 )
                        END IF
                    ELSE
                        RPLUS = 1.0
                        RMINUS = 1.0
                    END IF
                    DP = H(I,J) + ET(I,J)
                    CR = DTDX * ( ABS(QY(I,J)/DP) + SQRT(9.81*DP) )
                    IF(CR .LT. 0.5) THEN
                        TTMP = 0.5 * CR * (1.0-CR)
                    ELSE
                        TTMP = 0.125
                    END IF
                    GPLUS(I,J) = TTMP * ( 1.0 - MAX( 0.0, MIN(2.0*RPLUS,1.0) ) )
                    GMINUS(I,J) = TTMP * ( 1.0 - MAX( 0.0, MIN(2.0*RMINUS,1.0) ) )
                END IF
            END DO
        END DO

!       EXTRA DIFFUSION FLUX
        DO J = 2, JMAX
            JM1 = J - 1
            DO I = 2, IMAX - 1
                IF( ACT(I,JM1) .AND. ACT(I,J) ) THEN
                    TTMP = GPLUS(I,JM1) + GMINUS(I,J)
                    ET(I,J) = TTMP * DETM1(I,J)
                    QX(I,J) = TTMP * DQXM1(I,J)
                    QY(I,J) = TTMP * DQYM1(I,J)
                ELSE
                    ET(I,J) = 0.0
                    QX(I,J) = 0.0
                    QY(I,J) = 0.0
                END IF
            END DO
        END DO

        DEALLOCATE( DETM1, DQXM1, DQYM1, GPLUS, GMINUS )

        RETURN

    END SUBROUTINE TVDY

END MODULE tvd
