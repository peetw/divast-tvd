MODULE fufv_gugv

    IMPLICIT NONE

CONTAINS

! ------------------------------------------------------------------------------
!
!       OUTPUT: FX, FY
!
! ------------------------------------------------------------------------------
    SUBROUTINE FUFV( IMAX, JMAX, ACT, QX, QY, DP, FX, FY )

        IMPLICIT NONE

        INTEGER,INTENT(IN) :: IMAX, JMAX
        LOGICAL(1),INTENT(IN) :: ACT(IMAX,JMAX)
        REAL(4),INTENT(IN) :: QX(IMAX,JMAX), QY(IMAX,JMAX), DP(IMAX,JMAX)
        REAL(4),INTENT(OUT):: FX(IMAX,JMAX), FY(IMAX,JMAX)

        INTEGER I, J
        REAL(4) U

        DO J = 2, JMAX-1
        DO I = 1, IMAX
            IF( ACT(I,J) ) THEN
                U = QX(I, J) / DP(I, J)
                FX(I,J) = QX(I,J)*U
                FY(I,J) = QY(I,J)*U
            ELSE
                FX(I,J) = 0.0
                FY(I,J) = 0.0
            END IF
        END DO
        END DO

        RETURN

    END SUBROUTINE FUFV


! ------------------------------------------------------------------------------
!
!       OUTPUT: FX, FY
!
! ------------------------------------------------------------------------------
    SUBROUTINE GUGV( IMAX, JMAX, ACT, QX, QY, DP, FX, FY )

        IMPLICIT NONE

        INTEGER,INTENT(IN) :: IMAX, JMAX
        LOGICAL(1),INTENT(IN) :: ACT(IMAX,JMAX)
        REAL(4),INTENT(IN) :: QX(IMAX,JMAX),QY(IMAX,JMAX),DP(IMAX,JMAX)
        REAL(4),INTENT(OUT):: FX(IMAX,JMAX),FY(IMAX,JMAX)

        INTEGER I, J
        REAL(4) V

        DO J = 1, JMAX
        DO I = 2, IMAX-1
            IF( ACT(I,J) )  THEN
                V = QY(I, J) / DP(I, J)
                FX(I,J) = QX(I,J)*V
                FY(I,J) = QY(I,J)*V
            ELSE
                FX(I,J) = 0.0
                FY(I,J) = 0.0
            END IF
        END DO
        END DO

        RETURN

    END SUBROUTINE GUGV

END MODULE fufv_gugv
