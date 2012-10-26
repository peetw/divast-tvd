MODULE turbulence

    IMPLICIT NONE

CONTAINS

    SUBROUTINE EDDY( IMAX, JMAX, NFLEDV, IACT, EDCOEF, QX, QY, CHZ, EDV )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: IMAX, JMAX, NFLEDV
        LOGICAL(1), INTENT(IN) :: IACT(IMAX,JMAX)
        REAL, INTENT(IN) :: EDCOEF, QX(IMAX,JMAX), QY(IMAX,JMAX), CHZ(IMAX,JMAX)

        ! Output variables
        REAL, INTENT(OUT) :: EDV(IMAX,JMAX)

        ! Local variables
        INTEGER :: I, J
        REAL :: GSQRT

        ! Set constants
        GSQRT = sqrt(9.81)

        ! Calculate eddy viscosity
        IF( NFLEDV .EQ. 1 ) THEN
            ! DEPTH AVERAGED EDDY VISCOSITY
            ! See Fischer 1979 p.107 (Mixing and dispersion in inland and coastal waters)
            ! He recommends edcoef = 0.15 from lab, but 1.0 is more applicable to DIVAST type scenarios in real world
            DO J = 2, JMAX-1
            DO I = 2, IMAX-1
                IF( IACT(I,J) ) THEN
                    ! e = edcoef * DP * shear-velocity ( shear vel = sqrt(tau_b / rho) = sqrt(grav*(u2+v2))/chz  )
                    EDV(I,J) = ( EDCOEF * GSQRT * sqrt(QX(I,J)*QX(I,J) + QY(I,J)*QY(I,J)) ) / CHZ(I,J)
                END IF
            END DO
            END DO
        ELSE IF( NFLEDV .EQ. 2 ) THEN

        END IF

    END SUBROUTINE EDDY

END MODULE turbulence
