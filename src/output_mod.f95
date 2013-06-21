MODULE output

    IMPLICIT NONE

    INTEGER :: NMONIT, MSEC_START, MSEC_STOP, NOUT = 0
    INTEGER, DIMENSION(:), ALLOCATABLE :: IMONIT, JMONIT

    REAL :: TMONIT, TMONITOR = 0.0, TPRINT, TOUTPUT = 0.0

    PRIVATE :: NOUT

CONTAINS

    ! OUTPUT MONITORING POINT DATA
    SUBROUTINE OUTPUT_MONIT( FLUNIT, IMAX, JMAX, TIME, H, ETU, QXU, QYU, TAUX, TAUY )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX
        REAL, INTENT(IN) :: TIME
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: H, ETU, QXU, QYU, TAUX, TAUY

        ! LOCAL VARIABLES
        INTEGER :: N

        IF (TIME .GT. 0.0) THEN
            TMONITOR = TMONITOR + TMONIT
            WRITE(FLUNIT,'(2(2X,ES11.4),100(3X,6(2X,ES11.4)))') TIME, &
    &                    ( H(IMONIT(N),JMONIT(N)), &
    &                    ETU(IMONIT(N),JMONIT(N)), &
    &                    QXU(IMONIT(N),JMONIT(N)), &
    &                    QYU(IMONIT(N),JMONIT(N)), &
    &                    TAUX(IMONIT(N),JMONIT(N)), &
    &                    TAUY(IMONIT(N),JMONIT(N)), N=1,NMONIT )
        ELSE
            WRITE(FLUNIT,'(A10,A16,6X,100(5(A2,I3.2,8X),A2,I3.2,11X))') 'TIME (S)', &
    &                    ('H',N,'E',N,'QX',N,'QY',N,'TX',N,'TY',N, N=1,NMONIT)
        END IF

    END SUBROUTINE OUTPUT_MONIT


    ! OUTPUT DATA FOR WHOLE DOMAIN
    SUBROUTINE OUTPUT_DOMAIN( FLUNIT, IMAX, JMAX, NUMOUT, NUMTSTEP, TIME, DX, &
    &                         IWET, H, ETU, QXU, QYU, TAUX, TAUY )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX, NUMOUT, NUMTSTEP
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET
        REAL, INTENT(IN) :: TIME, DX
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: H, ETU, QXU, QYU, TAUX, TAUY

        ! LOCAL VARIABLES
        INTEGER :: I, J, N, NTVALS(8)

        ! UPDATE COUNTERS
        TOUTPUT = TOUTPUT + TPRINT
        NOUT = NOUT + 1

        ! OUTPUT CURRENT TIMESTEP INFO TO TERMINAL
        CALL DATE_AND_TIME(VALUES=NTVALS)
        IF( NOUT .EQ. 1 ) THEN
            WRITE(*,'(1X,4(A,3X))') 'CLOCK TIME','OUTPUT NO','TIME STEP','MODEL TIME'
            WRITE(*,'(1X,A)') REPEAT('-',47)
        END IF
        WRITE(*,'(1X,2(I2.2,":"),I2.2,5X,I3.3,A,I3.3,3X,I9,4X,ES9.3)') &
    &             (NTVALS(N),N=5,7), NOUT, ' / ', NUMOUT, NUMTSTEP, TIME
        IF( NOUT .EQ. NUMOUT ) THEN
            WRITE(*,'(1X,A)') REPEAT('-',47)
        END IF

        ! OUTPUT DOMAIN DATA TO FILE
        CALL SYSTEM_CLOCK( MSEC_STOP )
        WRITE(FLUNIT,'(A,ES11.4,A,2(I8,A))') ' Time: ', TIME, ' sec  Time step: ', NUMTSTEP, &
    &                '  Duration: ', MSEC_STOP-MSEC_START, ' msec'
        WRITE(FLUNIT,*)'VARIABLES="X","Y","ZB","E","QX","QY","TXB","TYB"'
        WRITE(FLUNIT,'(A,ES11.4,A,I7,A,I7,A)') ' ZONE T="', TIME/60.0, ' MIN",I=', IMAX, 'J=', JMAX, 'F=POINT'
        DO J = 1, JMAX
            WRITE(FLUNIT,*)
            DO I = 1, IMAX
                WRITE(FLUNIT,'(8(ES11.4,1X),L3)') (I-1)*DX, (J-1)*DX, H(I,J), ETU(I,J), &
    &                         QXU(I,J), QYU(I,J), TAUX(I,J), TAUY(I,J), IWET(I,J)
            END DO
        END DO

    END SUBROUTINE OUTPUT_DOMAIN


    ! OUTPUT MAXIMUM VALUES OVER SIMULATION DURATION
    SUBROUTINE OUTPUT_MAXVALS( FLUNIT, IMAX, JMAX, DX, IWET, H, ETMAX, UVMAX, TAUMAX )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IWET
        REAL, INTENT(IN) :: DX
        REAL, DIMENSION(IMAX,JMAX), INTENT(IN) :: H, ETMAX, UVMAX, TAUMAX

        ! LOCAL VARIABLES
        INTEGER :: I, J

        ! OUTPUT MAX ELEVATION DATA
        WRITE(FLUNIT,*) ' Max water elevation'
        WRITE(FLUNIT,*) 'VARIABLES="X","Y","H","E","IWET"'
        WRITE(FLUNIT,*) 'ZONE T="MaxE",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(4(2X,ES11.4),L4)') (I-1)*DX, (J-1)*DX, H(I,J), ETMAX(I,J), IWET(I,J)
            END DO
        END DO

        ! OUTPUT MAX VELOCITY DATA
        WRITE(FLUNIT,*) ' Max velocity'
        WRITE(FLUNIT,*) 'VARIABLES="X","Y","H","UV","IWET"'
        WRITE(FLUNIT,*) 'ZONE T="MaxVel",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(3(2X,ES11.4),L4)') (I-1)*DX, (J-1)*DX, UVMAX(I,J), IWET(I,J)
            END DO
        END DO

        ! OUTPUT MAX BED SHEAR STRESS
        WRITE(FLUNIT,*) ' Max bed shear stress'
        WRITE(FLUNIT,*) 'VARIABLES="X","Y","H","BS","IWET"'
        WRITE(FLUNIT,*) 'ZONE T="MaxTau",I=',IMAX, 'J=',JMAX, 'F=POINT'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(3(2X,ES11.4),L4)') (I-1)*DX, (J-1)*DX, TAUMAX(I,J), IWET(I,J)
            END DO
        END DO

    END SUBROUTINE OUTPUT_MAXVALS


    ! DISPLAY PROGRAM DURATION
    SUBROUTINE OUTPUT_DURATION()

        IMPLICIT NONE

        ! LOCAL VARIABLES
        INTEGER :: ITOTAL, IHOUR, IMINUTE, ISEC

        ! CONVERT MILLISECONDS TO H:M:S
        CALL SYSTEM_CLOCK(MSEC_STOP)
        ITOTAL = MSEC_STOP - MSEC_START
        IHOUR = ITOTAL / (3600*1000)
        IMINUTE = (ITOTAL - 3600*1000*IHOUR) / (60*1000)
        ISEC = (ITOTAL - 3600*1000*IHOUR - 60*1000*IMINUTE) / 1000
        WRITE(*,'(/A,I3,A,I2,A,I2,A//)') ' MODELLING COMPLETED - TIME TAKEN: ', IHOUR, ' (h) ', IMINUTE, ' (m) ', ISEC, ' (s)'

    END SUBROUTINE OUTPUT_DURATION

END MODULE output
