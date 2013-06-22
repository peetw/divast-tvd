MODULE input

    IMPLICIT NONE

    CHARACTER(128) :: INFILE

CONTAINS

    ! Read in filenames
    SUBROUTINE read_filenames( file )

        IMPLICIT NONE

        ! Input variables
        CHARACTER(LEN=*), INTENT(IN) :: file

        ! Local variables
        INTEGER :: i, ierr, N
        CHARACTER(64) :: filename

        ! Open main file that contains the names of the input files
        OPEN(11, FILE=file, STATUS='old', IOSTAT=ierr)

        IF( ierr .NE. 0 ) THEN
            WRITE(*,*) file, ' DOES NOT EXIST!'
            STOP
        END IF

        ! Read in filenames and open them for reading
        DO i = 1,7
            READ(11,*) filename
            OPEN( UNIT=20+i, FILE=filename, STATUS='old', IOSTAT=ierr )

            IF( ierr .NE. 0 ) THEN
                WRITE(*,*) filename,' DOES NOT EXIST!'
                STOP
            END IF
        END DO

        ! GET INPUT FILE BASENAME
        N = LEN_TRIM(INFILE)
        IF(N .GT. 4) THEN
            IF(INFILE((N-3):(N-3)).EQ.'.') THEN
                INFILE = INFILE(:N-4)
                N = INDEX(INFILE, '/', .TRUE.)
                INFILE = INFILE(N:)
            END IF
        END IF

        ! Close file
        CLOSE(11)

    END SUBROUTINE read_filenames


    ! READ IN CONTROL PARAMETERS
    SUBROUTINE read_params( FLUNIT, IMAX, JMAX, NFLTVD, NFLALT, NFLCHZ, NFLEDV, &
    &                       PRESET, PRESES, SSLOPE, TIMESM, TPRINT, &
    &                       DTMIN, DTMAX, CRANT, DX, ANGLAT, BETA, EDCOEF )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: FLUNIT

        ! Output variables
        INTEGER, INTENT(OUT) :: IMAX, JMAX, NFLTVD, NFLALT, NFLCHZ, NFLEDV
        REAL, INTENT(OUT) ::    PRESET, PRESES, SSLOPE, TIMESM, TPRINT, &
        &                       DTMIN, DTMAX, CRANT, DX, ANGLAT, BETA, EDCOEF

        WRITE(*,*) 'READING CONTROL PARAMETERS ...'

        READ(FLUNIT,'(A)')
        READ(FLUNIT,'(5(10X,I10/),10X,I10)') IMAX,JMAX,NFLTVD,NFLALT,NFLCHZ,NFLEDV
        READ(FLUNIT,'(11(10X,F10.5/),10X,F10.5)')   PRESET,PRESES,SSLOPE,TIMESM,TPRINT,     &
    &                                               DTMIN,DTMAX,CRANT,DX,ANGLAT,BETA,EDCOEF

        ! Close file
        CLOSE(FLUNIT)

    END SUBROUTINE read_params


    ! READ IN TIME SERIES DATA, E.G. TIDAL CURVE
    SUBROUTINE read_tidal( FLUNIT, NDATASET, NUMDATAM, NUMDATA, TDATA, VDATA )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: FLUNIT

        ! Output variables
        INTEGER, INTENT(OUT) :: NDATASET, NUMDATAM
        INTEGER, INTENT(OUT), ALLOCATABLE :: NUMDATA(:)
        REAL, INTENT(OUT), ALLOCATABLE :: TDATA(:,:), VDATA(:,:)

        ! Local variables
        INTEGER :: i, j

        WRITE(*,*) 'READING DATA SERIES ...'

        READ(FLUNIT,'(A)')
        READ(FLUNIT,'(10X,I10)') NDATASET

        ALLOCATE( NUMDATA(NDATASET) )

        NUMDATAM = 0

        DO I = 1, NDATASET
            READ(FLUNIT,'(10X,I10)') NUMDATA(I)
            IF(NUMDATA(I) .GT. NUMDATAM)  NUMDATAM = NUMDATA(I)
        END DO

        ALLOCATE( TDATA(NDATASET,NUMDATAM), VDATA(NDATASET,NUMDATAM) )

        DO I = 1, NDATASET
        DO J = 1, NUMDATA(I)
            READ(FLUNIT,*) TDATA(I,J), VDATA(I,J)
        END DO
        END DO

        ! Close file
        CLOSE(FLUNIT)

    END SUBROUTINE read_tidal


    ! READ BOUNDARY CONDITIONS
    SUBROUTINE read_boundary(   FLUNIT, NET1, NET2, NET3, NET4, NET8, NET9, &
    &                           NQX1, NQX2, NQX8, NQX9, NQY1, NQY2, NQY8, NQY9, &
    &                           NQM9, NCUL, &
    &                           IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T, &
    &                           IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF, &
    &                           IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF, &
    &                           IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR, &
    &                           IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF, &
    &                           IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA, &
    &                           IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1, &
    &                           IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF, &
    &                           IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF, &
    &                           IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA, &
    &                           IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1, &
    &                           IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF, &
    &                           IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF, &
    &                           IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA, &
    &                           IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA, &
    &                           IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: FLUNIT

        ! Ouput variables
        INTEGER, INTENT(OUT) :: NET1, NET2, NET3, NET4, NET8, NET9, &
        &                       NQX1, NQX2, NQX8, NQX9, NQY1, NQY2, NQY8, NQY9, &
        &                       NQM9, NCUL
        INTEGER, INTENT(OUT), ALLOCATABLE, DIMENSION(:) ::  IET1MIN,IET1MAX,JET1MIN,JET1MAX, &
        &                                                   IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF, &
        &                                                   IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF, &
        &                                                   IET4MIN,IET4MAX,JET4MIN,JET4MAX, &
        &                                                   IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF, &
        &                                                   IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA, &
        &                                                   IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX, &
        &                                                   IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF, &
        &                                                   IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF, &
        &                                                   IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA, &
        &                                                   IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX, &
        &                                                   IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF, &
        &                                                   IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF, &
        &                                                   IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA, &
        &                                                   IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA, &
        &                                                   IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2
        REAL, INTENT(OUT), ALLOCATABLE, DIMENSION(:) :: ET10,ET1M,ET1T,ET4WEIR,QX1,QY1,CULLOSS,CULAREA

        ! Local variables
        INTEGER :: N

        ! Read in boundary conditions
        WRITE(*,*) 'READING BOUNDARY CONDITIONS ...'

        READ(FLUNIT,'(A)')

        READ(FLUNIT,'(10X,I10)') NET1           !B.C. FOR WATER LEVEL
        ALLOCATE( IET1MIN(NET1),IET1MAX(NET1),JET1MIN(NET1),JET1MAX(NET1),ET10(NET1),ET1M(NET1),ET1T(NET1) )
        DO N = 1, NET1
            READ(FLUNIT,*) IET1MIN(N),IET1MAX(N),JET1MIN(N),JET1MAX(N),ET10(N),ET1M(N),ET1T(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NET2
        ALLOCATE( IET2MIN(NET2),IET2MAX(NET2),JET2MIN(NET2),JET2MAX(NET2),IET2REF(NET2),JET2REF(NET2) )
        DO N = 1, NET2
            READ(FLUNIT,*) IET2MIN(N),IET2MAX(N),JET2MIN(N),JET2MAX(N),IET2REF(N),JET2REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NET3
        ALLOCATE( IET3MIN(NET3),IET3MAX(NET3),JET3MIN(NET3),JET3MAX(NET3),IET3REF(NET3),JET3REF(NET3) )
        DO N = 1, NET3
            READ(FLUNIT,*) IET3MIN(N),IET3MAX(N),JET3MIN(N),JET3MAX(N),IET3REF(N),JET3REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NET4
        ALLOCATE( IET4MIN(NET4),IET4MAX(NET4),JET4MIN(NET4),JET4MAX(NET4),ET4WEIR(NET4) )
        DO N = 1, NET4
            READ(FLUNIT,*) IET4MIN(N),IET4MAX(N),JET4MIN(N),JET4MAX(N),ET4WEIR(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NET8
        ALLOCATE( IET8MIN(NET8),IET8MAX(NET8),JET8MIN(NET8),JET8MAX(NET8),IET8REF(NET8),JET8REF(NET8) )
        DO N = 1, NET8
            READ(FLUNIT,*) IET8MIN(N),IET8MAX(N),JET8MIN(N),JET8MAX(N),IET8REF(N),JET8REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NET9
        ALLOCATE( IET9MIN(NET9),IET9MAX(NET9),JET9MIN(NET9),JET9MAX(NET9),NET9DATA(NET9) )
        DO N = 1, NET9
            READ(FLUNIT,*) IET9MIN(N),IET9MAX(N),JET9MIN(N),JET9MAX(N),NET9DATA(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQX1          !B.C. FOR DISCHARGE IN X DIRECTION
        ALLOCATE( IQX1MIN(NQX1),IQX1MAX(NQX1),JQX1MIN(NQX1),JQX1MAX(NQX1),QX1(NQX1) )
        DO N = 1, NQX1
            READ(FLUNIT,*) IQX1MIN(N),IQX1MAX(N),JQX1MIN(N),JQX1MAX(N),QX1(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQX2
        ALLOCATE( IQX2MIN(NQX2),IQX2MAX(NQX2),JQX2MIN(NQX2),JQX2MAX(NQX2),IQX2REF(NQX2),JQX2REF(NQX2) )
        DO N = 1, NQX2
            READ(FLUNIT,*) IQX2MIN(N),IQX2MAX(N),JQX2MIN(N),JQX2MAX(N),IQX2REF(N),JQX2REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQX8
        ALLOCATE( IQX8MIN(NQX8),IQX8MAX(NQX8),JQX8MIN(NQX8),JQX8MAX(NQX8),IQX8REF(NQX8),JQX8REF(NQX8) )
        DO N = 1, NQX8
            READ(FLUNIT,*) IQX8MIN(N),IQX8MAX(N),JQX8MIN(N),JQX8MAX(N),IQX8REF(N),JQX8REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQX9
        ALLOCATE( IQX9MIN(NQX9),IQX9MAX(NQX9),JQX9MIN(NQX9),JQX9MAX(NQX9),NQX9DATA(NQX9) )
        DO N = 1, NQX9
            READ(FLUNIT,*) IQX9MIN(N),IQX9MAX(N),JQX9MIN(N),JQX9MAX(N),NQX9DATA(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQY1          !B.C. FOR DISCHARGE IN Y DIRECTION
        ALLOCATE( IQY1MIN(NQY1),IQY1MAX(NQY1),JQY1MIN(NQY1),JQY1MAX(NQY1),QY1(NQY1) )
        DO N = 1, NQY1
            READ(FLUNIT,*) IQY1MIN(N),IQY1MAX(N),JQY1MIN(N),JQY1MAX(N),QY1(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQY2
        ALLOCATE( IQY2MIN(NQY2),IQY2MAX(NQY2),JQY2MIN(NQY2),JQY2MAX(NQY2),IQY2REF(NQY2),JQY2REF(NQY2) )
        DO N = 1, NQY2
            READ(FLUNIT,*) IQY2MIN(N),IQY2MAX(N),JQY2MIN(N),JQY2MAX(N),IQY2REF(N),JQY2REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQY8
        ALLOCATE( IQY8MIN(NQY8),IQY8MAX(NQY8),JQY8MIN(NQY8),JQY8MAX(NQY8),IQY8REF(NQY8),JQY8REF(NQY8) )
        DO N = 1, NQY8
            READ(FLUNIT,*) IQY8MIN(N),IQY8MAX(N),JQY8MIN(N),JQY8MAX(N),IQY8REF(N),JQY8REF(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQY9
        ALLOCATE( IQY9MIN(NQY9),IQY9MAX(NQY9),JQY9MIN(NQY9),JQY9MAX(NQY9),NQY9DATA(NQY9) )
        DO N = 1, NQY9
            READ(FLUNIT,*) IQY9MIN(N),IQY9MAX(N),JQY9MIN(N),JQY9MAX(N),NQY9DATA(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NQM9          !B.C. FOR QM
        ALLOCATE( IQM9MIN(NQM9),IQM9MAX(NQM9),JQM9MIN(NQM9),JQM9MAX(NQM9),NQM9DATA(NQM9) )
        DO N = 1, NQM9
            READ(FLUNIT,*) IQM9MIN(N),IQM9MAX(N),JQM9MIN(N),JQM9MAX(N),NQM9DATA(N)
        END DO

        READ(FLUNIT,'(10X,I10)') NCUL
        ALLOCATE( IQMCUL1(NCUL),JQMCUL1(NCUL),IQMCUL2(NCUL),JQMCUL2(NCUL),CULLOSS(NCUL),CULAREA(NCUL) )
        DO N = 1, NCUL
            READ(FLUNIT,*) IQMCUL1(N),JQMCUL1(N),IQMCUL2(N),JQMCUL2(N),CULLOSS(N),CULAREA(N)
        END DO

        ! Close file
        CLOSE(FLUNIT)

    END SUBROUTINE read_boundary


    ! READ IN MONITORING POINTS
    SUBROUTINE read_monit( FLUNIT, NMONIT, TMONIT, IMONIT, JMONIT )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: FLUNIT

        ! Ouput variables
        INTEGER, INTENT(OUT) :: NMONIT
        REAL, INTENT(OUT) :: TMONIT
        INTEGER, INTENT(OUT), ALLOCATABLE, DIMENSION(:) :: IMONIT, JMONIT

        ! Local variables
        INTEGER :: I

        WRITE(*,*) 'READING MONITORING CONTROL ...'

        READ(FLUNIT,'(A)')
        READ(FLUNIT,'(10X,I10)')   NMONIT
        READ(FLUNIT,'(10X,F10.5)') TMONIT

        ALLOCATE( IMONIT(NMONIT),JMONIT(NMONIT) )

        DO I = 1, NMONIT
            READ(FLUNIT,*) IMONIT(I), JMONIT(I)
        END DO

        ! Close file
        CLOSE(FLUNIT)

    END SUBROUTINE read_monit


    ! READ IN DOMAIN DESCRIPTION
    SUBROUTINE read_domain( FLUNIT, IMAX, JMAX, IWET, IALL )

        IMPLICIT NONE

        ! INPUT VARIABLES
        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX

        ! OUPUT VARIABLES
        LOGICAL(1), INTENT(OUT), ALLOCATABLE, DIMENSION(:,:) :: IWET, IALL

        ! LOCAL VARIABLES
        INTEGER :: I, J, IM1, IP1, JM1, JP1
        INTEGER, DIMENSION(:,:), ALLOCATABLE :: IWETTMP

        ! ALLOCATE ARRAYS
        ALLOCATE( IWET(IMAX,JMAX), IWETTMP(IMAX,JMAX), IALL(IMAX,JMAX) )


        WRITE(*,*) 'READING DOMAIN DESCRIPTION ...'

        READ(FLUNIT,'(A)')
        DO J = 1, JMAX
            READ(FLUNIT,'(10000I1)') (IWETTMP(I, J), I = 1, IMAX)
        END DO

        ! CONVERT INTEGER 0/1 TO LOGICAL FALSE/TRUE
        DO I = 1, IMAX
        DO J = 1, JMAX
            IF(IWETTMP(I,J) .EQ. 0) THEN
                IWET(I,J) = .FALSE.
            ELSE
                IWET(I,J) = .TRUE.
            END IF
        END DO
        END DO

        ! DEALLOCATE TMP
        DEALLOCATE( IWETTMP )

        ! DETERMINE IALL, WHICH INCLUDES BOTH INNER DOMAIN AND BOUNDARY
        DO J = 1, JMAX
            DO I = 1, IMAX
                IM1 = MAX( 1, I-1 )
                IP1 = MIN( IMAX, I+1 )
                JM1 = MAX( 1, J-1 )
                JP1 = MIN( JMAX, J+1 )
                IF( IWET(I,J) .OR. IWET(IM1,J) .OR. IWET(IP1,J) .OR. IWET(I,JM1) .OR. IWET(I,JP1) )  THEN
                    IALL(I,J) = .TRUE.
                ELSE
                    IALL(I,J) = .FALSE.
                END IF
            END DO
        END DO

        ! CLOSE FILE
        CLOSE(FLUNIT)

    END SUBROUTINE read_domain


    ! READ IN HEIGHTS BELOW PRESCRIBED DATUM (BED LEVEL), ABOVE DATUM AND DISCHARGES (INITIAL VALUES)
    SUBROUTINE read_initial( FLUNIT, IMAX, JMAX, PRESET, IALL, IACT, H, ETU, QXU, QYU, VARCHZ, QM, ETMAX, UVMAX )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: FLUNIT, IMAX, JMAX
        REAL, INTENT(IN) :: PRESET
        LOGICAL(1), DIMENSION(IMAX,JMAX), INTENT(IN) :: IALL

        ! Ouput variables
        LOGICAL(1), DIMENSION(:,:), ALLOCATABLE, INTENT(OUT) :: IACT
        REAL, DIMENSION(:,:), ALLOCATABLE, INTENT(OUT) :: H, ETU, QXU, QYU, VARCHZ, QM, ETMAX, UVMAX

        ! Local variables
        INTEGER :: ITMP, JTMP, I, J
        REAL :: DPTMP

        ALLOCATE( IACT(IMAX,JMAX), H(IMAX,JMAX), ETU(IMAX,JMAX), QXU(IMAX,JMAX), QYU(IMAX,JMAX), &
    &             VARCHZ(IMAX,JMAX), QM(IMAX,JMAX), ETMAX(IMAX,JMAX), UVMAX(IMAX,JMAX) )


        WRITE(*,*) 'READING GROUND ELEVATION AND INITIAL CONDITIONS ...'

        READ(FLUNIT,'(A)')

        DO JTMP = 1, JMAX
        DO ITMP = 1, IMAX
            READ(FLUNIT,*) I, J, H(I,J), ETU(I,J), QXU(I,J), QYU(I,J), VARCHZ(I,J), QM(I,J)
            ! LABEL ACTIVE CELLS
            DPTMP = H(I,J) + ETU(I,J)
            IACT(I,J) = MERGE(.TRUE., .FALSE., IALL(I,J) .AND. DPTMP .GT. PRESET)

            ! INITIALIZE MAX WATER ELEVATIONS
            ETMAX(I,J) = ETU(I,J)

            ! INITIALIZE MAX VELOCITIES
            IF( DPTMP .GT. 0 ) THEN
                UVMAX(I,J) = SQRT(QXU(I,J)**2 + QYU(I,J)**2) / DPTMP
            ELSE
                UVMAX(I,J) = 0.0
            END IF
        END DO
        END DO

        ! Close file
        CLOSE(FLUNIT)

    END SUBROUTINE read_initial


    ! READ AREAS WHERE THERE IS VEGETATION
    SUBROUTINE read_trees( flunit, imax, jmax, vegzone, vegfol, vegrelflg, vegdensity, vegprop )

        IMPLICIT NONE

        ! Input variables
        INTEGER, INTENT(IN) :: flunit, imax, jmax

        ! Output variables
        LOGICAL(1), ALLOCATABLE, DIMENSION(:,:), INTENT(OUT) :: vegzone, vegfol
        CHARACTER(LEN=1), ALLOCATABLE, DIMENSION(:,:), INTENT(OUT) :: vegrelflg
        REAL, ALLOCATABLE, DIMENSION(:,:), INTENT(OUT) :: vegdensity, vegprop

        ! Local variables
        CHARACTER(LEN=1) :: state, relflg
        INTEGER :: m, n, numpoly, numtrees, i, j
        REAL :: density, wetmass, vol

        ! Allocate arrays
        ALLOCATE( vegzone(imax,jmax), vegfol(imax,jmax), vegrelflg(imax,jmax), vegdensity(imax,jmax), vegprop(imax,jmax) )

        vegzone = .FALSE.

        ! Get number of polgons
        READ(flunit,'(A)')
        READ(flunit,*) numpoly

        DO m = 1, numpoly

            READ(flunit,*) numtrees
            READ(flunit,*) density, state, relflg, wetmass, vol

            DO n = 1, numtrees
                READ(flunit,*) i, j

                IF( i.NE.0 .OR. j.NE.0 ) THEN

                    vegzone(i,j) = .TRUE.
                    vegdensity(i,j) = density

                    IF( state .EQ. 'f' ) THEN
                        vegfol(i,j) = .TRUE.
                    ELSE
                        vegfol(i,j) = .FALSE.
                    END IF

                    vegrelflg(i,j) = relflg

                    IF( relflg .EQ. 'w' ) THEN
                        vegprop(i,j) = wetmass
                    ELSE IF( relflg .EQ. 'v' ) THEN
                        vegprop(i,j) = vol
                    END IF
                END IF
            END DO
        END DO

        ! Close file
        CLOSE(flunit)

    END SUBROUTINE read_trees

END MODULE input
