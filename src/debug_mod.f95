MODULE debug

    IMPLICIT NONE

CONTAINS

    SUBROUTINE debug_code( imax, jmax, dx, time, etl, qxl, qyl, etu, qxu, qyu )

        IMPLICIT NONE

        ! input
        INTEGER, INTENT(IN) :: imax, jmax
        REAL, INTENT(IN) :: dx, time, etl(imax,jmax), qxl(imax,jmax), qyl(imax,jmax), &
        &                   etu(imax,jmax), qxu(imax,jmax), qyu(imax,jmax)

        ! local variables
        CHARACTER(100) :: filename
        INTEGER :: i, j
        INTEGER :: num = 0

        ! num is persistent between function calls
        num = num + 1

        ! open file
        WRITE(filename,'(I9,A,ES11.3)') num, "_", time
        filename = 'debug/debug_'//trim(adjustl(filename))//'.dat'
        OPEN(unit = 99, file = filename)

        WRITE(99,*) "I           J           ETL         QXL         QYL         ETU         QXU         QYU"

        ! display data
        DO j = 1, jmax
            DO i = 1, imax
                WRITE(99,'(8(ES11.4,1X))') (i-1)*dx, (j-1)*dx, etl(i,j), qxl(i,j), qyl(i,j), etu(i,j), qxu(i,j), qyu(i,j)
            END DO

            WRITE(99,*)
        END DO

    END SUBROUTINE debug_code

END MODULE debug
