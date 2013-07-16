MODULE ADVECTION

    IMPLICIT NONE

    REAL, DIMENSION(:,:), ALLOCATABLE :: FX, FY

CONTAINS

    ! ------------------------------------------------------------------------------
    !   CALCULATE ADVECTION TERMS
    ! ------------------------------------------------------------------------------
    SUBROUTINE ADVEC( IMAX, JMAX, IACT, QX, QY, Q, DP )

        IMPLICIT NONE

        ! INPUT VARIABLES
        INTEGER, INTENT(IN) :: IMAX, JMAX
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IACT
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: QX, QY, Q, DP

        ! LOCAL VARIABLES
        INTEGER :: I, J
        REAL :: VEL

        ! CALCULATE ADVECTION TERMS (DIRECTION DEPENDS ON Q)
        !$OMP PARALLEL DO PRIVATE(I, J, VEL)
        DO J = 1, JMAX
            DO I = 1, IMAX
                IF( IACT(I,J) ) THEN
                    VEL = Q(I,J) / DP(I,J)
                    FX(I,J) = QX(I,J) * VEL
                    FY(I,J) = QY(I,J) * VEL
                ELSE
                    FX(I,J) = 0.0
                    FY(I,J) = 0.0
                END IF
            END DO
        END DO
        !$OMP END PARALLEL DO

    END SUBROUTINE ADVEC

END MODULE ADVECTION
