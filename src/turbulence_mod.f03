MODULE TURBULENCE

    IMPLICIT NONE

    REAL, PARAMETER, PRIVATE :: GSQRT = SQRT(9.81)
    REAL, DIMENSION(:,:), ALLOCATABLE :: EDV

CONTAINS

    SUBROUTINE EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QX, QY, CHZ )

        IMPLICIT NONE

        ! INPUT VARIABLES
        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLEDV
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IACT
        REAL, INTENT(IN) :: EDCOEF
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: QX, QY, CHZ

        ! LOCAL VARIABLES
        INTEGER :: I, J
        REAL :: TTMP

        ! CALCULATE CONSTANTS
        TTMP = EDCOEF * GSQRT

        ! CALCULATE EDDY VISCOSITY
        IF( NFLEDV .EQ. 1 ) THEN
            ! DEPTH AVERAGED EDDY VISCOSITY
            ! See Fischer 1979 p.107 (Mixing and dispersion in inland and coastal waters)
            ! He recommends edcoef = 0.15 from lab, but 1.0 is more applicable to DIVAST type scenarios in real world
            !$OMP PARALLEL DO PRIVATE(I, J) SCHEDULE(DYNAMIC, 10)
            DO J = 2, JMAX-1
                DO I = 2, IMAX-1
                    IF( IACT(I,J) ) THEN
                        ! e = edcoef * DP * shear-velocity ( shear vel = sqrt(tau_b / rho) = sqrt(grav*(u2+v2))/chz  )
                        EDV(I,J) = TTMP * SQRT(QX(I,J)**2 + QY(I,J)**2) / CHZ(I,J)
                    END IF
                END DO
            END DO
            !$OMP END PARALLEL DO
        ELSE IF( NFLEDV .EQ. 2 ) THEN

        END IF

    END SUBROUTINE EDDY

END MODULE TURBULENCE
