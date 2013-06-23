MODULE output

    IMPLICIT NONE

    INTEGER :: NMONIT, MSEC_START, MSEC_STOP, NUMTSTEP = 0, NUMOUT, NOUT = 0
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

        IF( TIME .GT. 0.0 ) THEN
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
    SUBROUTINE OUTPUT_DOMAIN( FLUNIT, IMAX, JMAX, TIME, DX, IWET, H, ETU, QXU, QYU, TAUX, TAUY )

        IMPLICIT NONE

        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX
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
        WRITE(FLUNIT,'(A,ES11.4,A,2(I8,A))') ' TIME: ', TIME, ' sec  TIME STEP: ', NUMTSTEP, &
    &                '  DURATION: ', MSEC_STOP-MSEC_START, ' msec'
        WRITE(FLUNIT,*) 'IMAX: ', IMAX, '  JMAX: ', JMAX, '  DX: ', DX
        WRITE(FLUNIT,*) 'VARIABLES: X (m), Y (m), H (m), E (m), QX (m2/s), QY (m2/s), TX (N/m2), TY (N/m2), IWET'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(8(ES11.4,1X),L2)') (I-1)*DX, (J-1)*DX, H(I,J), ETU(I,J), &
    &                         QXU(I,J), QYU(I,J), TAUX(I,J), TAUY(I,J), IWET(I,J)
            END DO
            WRITE(FLUNIT,*)
        END DO
        WRITE(FLUNIT,*)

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
        WRITE(FLUNIT,*) 'MAX WATER ELEVATION'
        WRITE(FLUNIT,*) 'IMAX: ', IMAX, '  JMAX: ', JMAX, '  DX: ', DX
        WRITE(FLUNIT,*) 'VARIABLES: X (m), Y (m), H (m), E (m), IWET'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(4(ES11.4,1X),L2)') (I-1)*DX, (J-1)*DX, H(I,J), ETMAX(I,J), IWET(I,J)
            END DO
            WRITE(FLUNIT,*)
        END DO
        WRITE(FLUNIT,*)

        ! OUTPUT MAX VELOCITY DATA
        WRITE(FLUNIT,*) 'MAX VELOCITY'
        WRITE(FLUNIT,*) 'IMAX: ', IMAX, '  JMAX: ', JMAX, '  DX: ', DX
        WRITE(FLUNIT,*) 'VARIABLES: X (m), Y (m), VEL (m/s), IWET'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(3(ES11.4,1X),L2)') (I-1)*DX, (J-1)*DX, UVMAX(I,J), IWET(I,J)
            END DO
            WRITE(FLUNIT,*)
        END DO
        WRITE(FLUNIT,*)

        ! OUTPUT MAX BED SHEAR STRESS
        WRITE(FLUNIT,*) 'MAX BED SHEAR STRESS'
        WRITE(FLUNIT,*) 'IMAX: ', IMAX, '  JMAX: ', JMAX, '  DX: ', DX
        WRITE(FLUNIT,*) 'VARIABLES: X (m), Y (m), TAU (N/m2), IWET'
        DO J = 1, JMAX
            DO I = 1, IMAX
                WRITE(FLUNIT,'(3(ES11.4,1X),L2)') (I-1)*DX, (J-1)*DX, TAUMAX(I,J), IWET(I,J)
            END DO
            WRITE(FLUNIT,*)
        END DO
        WRITE(FLUNIT,*)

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
