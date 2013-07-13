MODULE vegetation

    IMPLICIT NONE

CONTAINS

    SUBROUTINE vogel( imax, jmax, iact, vegzone, vegfol, vegrelflg, vegprop, dp, q, vegdrag )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: imax, jmax
        LOGICAL(1), DIMENSION(imax,jmax), INTENT(IN) :: iact, vegzone, vegfol
        CHARACTER(LEN=1), DIMENSION(imax,jmax), INTENT(IN) :: vegrelflg
        REAL, DIMENSION(imax,jmax), INTENT(IN) :: vegprop, dp, q

        ! Output variables
        REAL, DIMENSION(imax,jmax), INTENT(OUT) :: vegdrag

        ! Local variables
        INTEGER :: i, j
        REAL :: vogelfol, vogeldefol, vel

        vogelfol = -0.797
        vogeldefol = -0.773

        ! Calculate drag force
        DO j = 1,jmax
        DO i = 1,imax
            IF( vegzone(i,j) .AND. iact(i,j) ) THEN

                vel = q(i,j) / dp(i,j)

                IF( vegrelflg(i,j).EQ.'w' ) THEN    ! Wet mass relationship

                    IF( vegfol(i,j) ) THEN
                        vegdrag(i,j) = (30.8*vegprop(i,j) + 11.7)*vel**(2+vogelfol)
                    ELSE
                        vegdrag(i,j) = (23.5*vegprop(i,j) + 9.17)*vel**(2+vogeldefol)
                    END IF

                ELSE IF( vegrelflg(i,j).EQ.'v' ) THEN   ! Volume relationship

                    IF( vegfol(i,j) ) THEN
                        vegdrag(i,j) = (0.03095*vegprop(i,j) + 6.35)*vel**(2+vogelfol)
                    ELSE
                        vegdrag(i,j) = (0.02556*vegprop(i,j) + 5.37)*vel**(2+vogeldefol)
                    END IF
                END IF
            ELSE
                vegdrag(i,j) = 0.0
            END IF
        END DO
        END DO

    END SUBROUTINE vogel

END MODULE vegetation
