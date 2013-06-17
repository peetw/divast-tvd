MODULE ROUGHNESS

    IMPLICIT NONE

CONTAINS

! ------------------------------------------------------------------------------
!
!       CALCULATE THE CHEZY VALUE
!       INPUT: IMAX,JMAX,ACT,DP,UM,VM,VARCHZ
!       OUTPUT:CHZ
!
! ------------------------------------------------------------------------------
    SUBROUTINE CHEZY(IMAX, JMAX, PRESET, DP, QX, QY, VARCHZ, NFLCHZ, CHZ)

        IMPLICIT NONE

        INTEGER,INTENT(IN) :: IMAX, JMAX, NFLCHZ
        REAL(4),INTENT(IN) :: PRESET, DP(IMAX,JMAX),QX(IMAX,JMAX),QY(IMAX,JMAX),VARCHZ(IMAX,JMAX)
        REAL(4),INTENT(OUT):: CHZ(IMAX,JMAX)

        INTEGER I, J
        REAL(4) RE, TTMP, CHZOLD

        ! =========================================
        ! See pages 44-45 of ENT722 Section 1 notes
        ! =========================================

        IF(NFLCHZ .EQ. 1) THEN
!           CONSTANT VALUE
            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( DP(I,J) .GT. PRESET ) THEN
                    CHZ(I, J) = VARCHZ(I,J)     ! C has units m^(1/2)/s
                END IF
            END DO
            END DO
        ELSE IF(NFLCHZ .EQ. 2) THEN
!           MANNING FORMULA
            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( DP(I,J) .GT. PRESET ) THEN
                    CHZ(I, J) = DP(I,J)**0.166667 / VARCHZ(I,J) ! VARCHZ = Manning's n
                END IF
            END DO
            END DO
        ELSE IF(NFLCHZ .EQ. 3) THEN
!           COLEBROOK-WHITE FORMULA (transitional flow, i.e. Re ~ 2000-4000)
            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( DP(I,J) .GT. PRESET ) THEN
                    ! Re = U*L/v = U*Dh/v = (U*4A/P)/v = (U*4*dx*DP/dx)/v = 4q/v
                    RE = 4.0 * SQRT(QX(I,J)*QX(I,J)+QY(I,J)*QY(I,J)) / 1.30E-6
                    IF(RE .LT. 500.0) THEN
                        RE = 500.0
                    END IF

                    TTMP = VARCHZ(I,J) / (12.0*DP(I,J))     ! VARCHZ = k = roughness height
                    CHZ(I,J) = -18.0 * LOG10(TTMP)          ! C = -18*log10(k/12DP)

    350             CHZOLD = CHZ(I,J)
                    CHZ(I,J) = -18.0*LOG10(TTMP+5.0/(RE*18.0)*CHZOLD)   ! C=-18*log10(k/12DP+ 5/18Re*C)
                    IF( ABS(CHZ(I,J)-CHZOLD) .GT. 0.5 ) THEN
                        GOTO 350
                    END IF
                END IF
            END DO
            END DO
        ! NOTE: Chezy is always greater when using NFL4 vs NFL3
        ELSE IF(NFLCHZ .EQ. 4 ) THEN
            ! colebrook-white formula (fully rough flow i.e. Re >> 1000, section 2.9 DIVAST user man
            DO J = 2, JMAX - 1
            DO I = 2, IMAX - 1
                IF( DP(I,J) .GT. PRESET ) THEN  ! varchz = k = roughness height
                    chz(i,j) = -18.0 * log10( varchz(i,j) / ( 12.0*dp(i,j) ) )  ! C = -18*log10(k/12DP)
                    ! IMPORTANT: DP > k/12 otherwise C will be negative (applies to NFL3 as well)
                END IF
            END DO
            END DO
        END IF
    END SUBROUTINE CHEZY


    ! Calculate bed shear stress in N/m^2
    SUBROUTINE bed_shear( imax, jmax, nflchz, preset, h, et, qx, qy, varchz, taux, tauy, taumax )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: imax, jmax, nflchz
        REAL, INTENT(IN) :: preset
        REAL, INTENT(IN), DIMENSION(imax,jmax) :: h, et, qx, qy, varchz

        ! Output variables
        REAL, INTENT(OUT), DIMENSION(imax,jmax) :: taux, tauy, taumax

        ! Local variables
        INTEGER :: i, j
        REAL :: rho, grav, tmp, tau
        REAL, ALLOCATABLE :: chz(:,:), dp(:,:)
        ALLOCATE( chz(imax,jmax), dp(imax,jmax) )

        ! Set constants
        rho = 1000.0
        grav = 9.81

        ! Calculate water depth
        dp = h + et

        ! Clculate chezy
        CALL chezy( imax, jmax, preset, dp, qx, qy, varchz, nflchz, chz )

        ! Calculate bed shear stress (see ENT722 notes section 1, page 44)
        DO j = 2, jmax-1
        DO i = 2, imax-1

            IF( dp(i,j) .GT. preset ) THEN

                tmp = ( rho*grav*sqrt(qx(i,j)**2 + qy(i,j)**2) ) / ( dp(i,j)*chz(i,j) )**2

                taux(i,j) = qx(i,j) * tmp
                tauy(i,j) = qy(i,j) * tmp

                tau = sqrt(taux(i,j)**2 + tauy(i,j)**2)

                ! Update max stress
                IF( tau .GT. taumax(i,j) ) THEN
                    taumax(i,j) = tau
                END IF
            ELSE
                taux(i,j) = 0.0
                tauy(i,j) = 0.0
            END IF
        END DO
        END DO

        DEALLOCATE( chz, dp )
    END SUBROUTINE bed_shear


    ! Convert from Manning's n to equivalent roughness height, ks
    SUBROUTINE convert_nk_strickler( imax, jmax, varchz )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: imax, jmax
        REAL, INTENT(INOUT) :: varchz(imax,jmax)

        ! Local variables
        INTEGER :: i, j

        ! These approaches are only really applicable where H / ks > ~10
        ! i.e. not applicable in shallow water with small relative roughness like floodplains
        ! Also note, ks and grain sizes are sometimes interchanged in the literature (D50=median grain size f.ex.)

        ! Strickler eq (see p47 of strickler 1923)
        ! Reference: Strickler, A., 1923, "Contributions to the question of a velocity formula and
        !            roughness data for streams",
        !            Translation by T. Roesgen and W. Brownlie, California Institute of Technology, Jan., 1981
        ! Alternative reference: Jaeger 1956, p.30
        ! Lots of variations of this exist where 21.1 is replaced by a different value
        ! Brownlie 1983 "Flow Depth in Sand-Bed Channels" proposed n = ks^1/6 / 8.1*g^1/2 = 0.0394*k^1/6
        ! Chow 1959 "Open Channel Hydraulics" proposed n = 0.034*ks^1/6 where ks is in ft?
        DO j = 1, jmax
        DO i = 1, imax
            varchz(i,j) = ( 21.1*varchz(i,j) )**6
        END DO
        END DO
    END SUBROUTINE convert_nk_strickler


    ! Convert from Manning's n to equivalent roughness height, ks
    SUBROUTINE convert_nk_keulegan( imax, jmax, dp, varchz, ks )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: imax, jmax
        REAL, INTENT(INOUT) :: dp(imax,jmax), varchz(imax,jmax)

        ! Output variables
        REAL, INTENT(OUT) :: ks(imax,jmax)

        ! Local variables
        INTEGER :: i, j
        REAL :: tmp

        ! These approaches are only really applicable where H / ks > ~10
        ! i.e. not applicable in shallow water with small relative roughness like floodplains
        ! Also note, ks and grain sizes are sometimes interchanged in the literature (D50=median grain size f.ex.)

        ! Relative roughness approach, i.e. roughness varies with depth
        ! Reference: Keulegan, G., "Laws of turbulent flow in open channels",
        !            Research Paper 1151, National Bureau of Standards, Vol. 21 No. 6 (1938)
        ! The following equation is taken from River2D model by Uni. of Alberta (http://tinyurl.com/763wam2)
        DO j = 1, jmax
        DO i = 1, imax
            tmp = dp(i,j)**0.166667 / (2.5*varchz(i,j)*sqrt(9.81))
            tmp = exp(tmp)
            ks(i,j) = 12.0*dp(i,j) / tmp
        END DO
        END DO
    END SUBROUTINE convert_nk_keulegan

END MODULE ROUGHNESS
