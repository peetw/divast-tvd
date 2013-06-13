MODULE output

    IMPLICIT NONE

CONTAINS

    ! ------------------------------------------------------------------------------
    !
    !   SPLITS THE OUTPUT DATA INTO SEPARATE FILES
    !   AND THEN PLOTS THE WATER DEPTHS AND FLOW FIELDS
    !   AN ANIMATED GIF IS THEN CREATED FROM THE PLOTS
    !   FINALLY, THE TMP FILES ARE DELETED
    !
    ! ------------------------------------------------------------------------------
!    SUBROUTINE process_output_data(IMAX, JMAX, DX, TIMESM, TPRINT, FILNAM)

!        IMPLICIT NONE

!        INTEGER, INTENT(IN) :: IMAX, JMAX
!        REAL(4), INTENT(IN) :: DX, TIMESM, TPRINT
!        CHARACTER(100), INTENT(IN) :: FILNAM

!        !LOCAL VARIABLES
!        INTEGER :: N, I, J, K, NOUT, IWET
!        REAL(4) :: X, Y, IZMIN = 0, IZMAX = 0, HDX, SCOEF
!        REAL(4) :: H(IMAX,JMAX), ETU(IMAX, JMAX), QXU(IMAX,JMAX), QYU(IMAX,JMAX)

!        CHARACTER FILENAME*100, TITLE*50, CMD*200, STRING*200

!        !DISPLAY MESSAGE
!        WRITE(*,'(//A/)') ' SPLITTING OUTPUT FILE & GENERATING GRAPHS...'

!        !CREATE OUTPUT DIRECTORIES
!        CALL SYSTEM('rm -rf Output')
!        CALL SYSTEM('mkdir Output')
!        CALL SYSTEM('mkdir Output/Depth Output/VField')

!        !NUMBER OF OUTPUT TIME STEPS
!        NOUT = INT(TIMESM/TPRINT) + 1

!        !SPLIT OUTPUT DATA INTO SEPARATE DAT FILES
!        N = LEN_TRIM(FILNAM)
!        IF(N .GT. 4) THEN
!            IF(FILNAM((N-3):(N-3)).EQ.'.')   N = N - 4
!        END IF

!        OPEN(UNIT = 11, FILE = FILNAM(:N)//'_UVE.dat')

!        DO NOUT = 1,NOUT

!            WRITE(FILENAME,'(I3.3)') NOUT
!            FILENAME = 'Output/OUTPUT_NO_'//TRIM(ADJUSTL(FILENAME))//'.dat'
!            OPEN(UNIT = 12, FILE = FILENAME)

!            READ(11,'(A)') TITLE
!            WRITE(12,'(2A)') '#', TITLE

!            WRITE(*,'(A,A)') '  READING DATA FOR: ', TITLE

!            DO K = 1,3
!                READ(11,'(A)')
!            END DO

!            DO J = 1,JMAX
!                DO I = 1,IMAX
!                    READ(11,'(6(ES11.4,1X),I3)') X, Y, H(I,J), ETU(I,J), QXU(I,J), QYU(I,J), IWET
!                    WRITE(12,'(6(ES11.4,1X),I3)') X, Y, H(I,J), ETU(I,J), QXU(I,J), QYU(I,J), IWET
!                END DO

!                IF(J .LT. JMAX) THEN
!                    WRITE(12,*) ''
!                    READ(11,'(A)')
!                END IF

!            END DO

!            !GET MINIMUM AND MAXIMUM WATER DEPTHS
!            IZMIN = MIN( IZMIN, MINVAL( H + ETU ) )
!            IZMAX = MAX( IZMAX, MAXVAL( H + ETU ) )

!            CLOSE(12)
!        END DO

!        !OUTPUT MAX ELEVATIONS
!        OPEN(UNIT = 12, FILE = 'Output/MAX_ELEVATION.dat')

!        READ(11,'(A)') TITLE
!        READ(11,'(A)')
!        READ(11,'(A)')

!        WRITE(12,'(2A)') '#', TITLE

!        WRITE(*,'(A,A)') '  READING DATA FOR: ', TITLE

!        DO J = 1,JMAX
!            DO I = 1,IMAX
!                READ(11,'(6ES11.4,I3)')  X, Y, H(I,J), ETU(I,J), QXU(I,J), QYU(I,J), IWET
!                WRITE(12,'(6(ES11.4,1X),I3)') X, Y, H(I,J), ETU(I,J), QXU(I,J), QYU(I,J), IWET
!            END DO

!            WRITE(12,*) ''
!        END DO


!        CLOSE(11)

!        !SET PLOTTING VARIABLES
!        HDX  = DX / 2.0
!        SCOEF = HDX / (1E-5 + MAX( MAXVAL( QXU ), MAXVAL( QYU ) ))

!        IF (IZMAX .LT. 0.5) THEN
!            IZMAX = 1.0
!        END IF

!        WRITE(*,*) "IZMAX: ", IZMAX, " SCOEF: ", SCOEF

!        !INSERT VARIABLES INTO GNUPLOT SCRIPTS
!        CMD = 'cp plot_all.sh plot_all_mod.sh'
!        CALL SYSTEM( CMD )

!        WRITE(STRING,'(I3.3)') CEILING(IZMAX)
!        CMD = 'sed -i "s/set cbrange \[0:\*\]/set cbrange [0:'//TRIM(ADJUSTL(STRING))//']/g" plot_all_mod.sh'
!        CALL SYSTEM( CMD )

!        WRITE(STRING,'(F5.5)') SCOEF
!        CMD = 'sed "s/SCOEFF=HDX\/1/SCOEFF='//TRIM(ADJUSTL(STRING))//'/g" vectors.plt > vectors_mod.plt'
!        CALL SYSTEM( CMD )

!    !   !RUN GNUPLOT SCRIPT
!    !   CMD = "./plot_all_mod.sh"
!    !   CALL SYSTEM( CMD )

!        !DELETE/COPY THE INPUT/OUTPUT FILES
!        CMD = 'rm '//FILNAM(:N)//'_UVE.dat'
!        CALL SYSTEM( CMD )

!        CMD = 'rm '//FILNAM(:N)//'_LST.dat'
!        CALL SYSTEM( CMD)

!    !   CMD = 'cp '//FILNAM(:N)//'.dat Output/'
!    !   CALL SYSTEM( CMD )

!    END SUBROUTINE process_output_data



    ! Write timing output to a character array ready for writing to file
    SUBROUTINE output_timing( msg, tmsec, output )

        IMPLICIT NONE

        ! Input variables
        CHARACTER (LEN=*), INTENT(IN) :: msg
        INTEGER, INTENT(IN) :: tmsec

        ! Output variables
        CHARACTER (LEN=*), INTENT(OUT) :: output

        ! Local variables
        INTEGER :: total, hour, minute, sec, msec


        ! Calculate times
        total = tmsec
        hour = total / (3600*1000)
        minute = (total - 3600*1000*hour) / (60*1000)
        sec = (total - 3600*1000*hour - 60*1000*minute) / 1000
        msec = total - 3600*1000*hour - 60*1000*minute - 1000*sec

        ! Set output
        WRITE(output,'(A,T17,I3,A,I2,A,I2,A,I3,A)') msg , hour, ' (h) ', minute, ' (m) ', sec, ' (s) ', msec, ' (ms)'

    END SUBROUTINE output_timing


END MODULE output
