MODULE boundary

    IMPLICIT NONE

CONTAINS

! ------------------------------------------------------------------------------
!
!       THIS SUBROUTINE INTERPOLATES THE TIDAL LEVEL AT A DESIRED TIME
!       ACCORDING TO GIVEN TIDAL CURVE
!
! ------------------------------------------------------------------------------
    REAL(4) FUNCTION VINTERP( NDATASET, NUMDATAM, NUMDATA, TDATA, VDATA, N, T )

        IMPLICIT NONE

        INTEGER :: NDATASET, NUMDATAM, NUMDATA(NDATASET), N, I, IP1
        REAL(4) :: TDATA(NDATASET,NUMDATAM), VDATA(NDATASET,NUMDATAM), T

        DO I = 1, NUMDATA(N)-1
            IP1 = I+1
            IF( T.GE.TDATA(N,I) .AND. T.LE.TDATA(N,IP1) ) THEN
                VINTERP = VDATA(N,I) + (VDATA(N,IP1)-VDATA(N,I)) * (T-TDATA(N,I)) / (TDATA(N,IP1)-TDATA(N,I))
                RETURN
            END IF
        END DO

        STOP 'NOT FOUND IN FUNCTION VINTERP'

    END FUNCTION VINTERP

! ------------------------------------------------------------------------------
!
!>  SUBROUTINE HYDBND INTRODUCES OPEN HYDRODYNAMIC BOUNDARY CONDITION
!!  INPUT: DX, PRESET - USED BY CULVERT TYPE OF BC
!!
!!  OUTPUT: ET,QX,QY,QM
!!
!! ------------------------------------------------------------------------------
    SUBROUTINE HYDBND( IMAX, JMAX, TIME, DX, PRESET, H, ET, QX, QY, QM,                &
    &                  NET1,IET1MIN,IET1MAX,JET1MIN,JET1MAX,ET10,ET1M,ET1T,            &
    &                  NET2,IET2MIN,IET2MAX,JET2MIN,JET2MAX,IET2REF,JET2REF,           &
    &                  NET3,IET3MIN,IET3MAX,JET3MIN,JET3MAX,IET3REF,JET3REF,           &
    &                  NET4,IET4MIN,IET4MAX,JET4MIN,JET4MAX,ET4WEIR,                   &
    &                  NET8,IET8MIN,IET8MAX,JET8MIN,JET8MAX,IET8REF,JET8REF,           &
    &                  NET9,IET9MIN,IET9MAX,JET9MIN,JET9MAX,NET9DATA,                  &
    &                  NQX1,IQX1MIN,IQX1MAX,JQX1MIN,JQX1MAX,QX1,                       &
    &                  NQX2,IQX2MIN,IQX2MAX,JQX2MIN,JQX2MAX,IQX2REF,JQX2REF,           &
    &                  NQX8,IQX8MIN,IQX8MAX,JQX8MIN,JQX8MAX,IQX8REF,JQX8REF,           &
    &                  NQX9,IQX9MIN,IQX9MAX,JQX9MIN,JQX9MAX,NQX9DATA,                  &
    &                  NQY1,IQY1MIN,IQY1MAX,JQY1MIN,JQY1MAX,QY1,                       &
    &                  NQY2,IQY2MIN,IQY2MAX,JQY2MIN,JQY2MAX,IQY2REF,JQY2REF,           &
    &                  NQY8,IQY8MIN,IQY8MAX,JQY8MIN,JQY8MAX,IQY8REF,JQY8REF,           &
    &                  NQY9,IQY9MIN,IQY9MAX,JQY9MIN,JQY9MAX,NQY9DATA,                  &
    &                  NQM9,IQM9MIN,IQM9MAX,JQM9MIN,JQM9MAX,NQM9DATA,                  &
    &                  NCUL,IQMCUL1,JQMCUL1,IQMCUL2,JQMCUL2,CULLOSS,CULAREA,           &
    &                  NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA  )
        IMPLICIT NONE

        INTEGER,INTENT(IN) ::   IMAX,JMAX,  NET1,NET2,NET3,NET4,NET8,NET9,  NQX1,NQX2,NQX8,NQX9,        &
    &                           NQY1,NQY2,NQY8,NQY9,  NQM9,NCUL,  NDATASET,NUMDATAM
        REAL(4),INTENT(IN) ::   TIME, DX, PRESET, H(IMAX,JMAX)
        REAL(4),INTENT(INOUT):: ET(IMAX,JMAX), QX(IMAX,JMAX), QY(IMAX,JMAX), QM(IMAX,JMAX)
        REAL(4),INTENT(IN) ::   ET10(NET1),ET1M(NET1),ET1T(NET1),QX1(NQX1),QY1(NQY1),       &
    &                           ET4WEIR(NET4),                                              &
    &                           CULLOSS(NCUL),CULAREA(NCUL),                                &
    &                           TDATA(NDATASET,NUMDATAM),VDATA(NDATASET,NUMDATAM)
        INTEGER,INTENT(IN) :: IET1MIN(NET1),IET1MAX(NET1),JET1MIN(NET1),JET1MAX(NET1),                    &
    &                         IQX1MIN(NQX1),IQX1MAX(NQX1),JQX1MIN(NQX1),JQX1MAX(NQX1),                    &
    &                         IQY1MIN(NQY1),IQY1MAX(NQY1),JQY1MIN(NQY1),JQY1MAX(NQY1),                    &
    &               IET2MIN(NET2),IET2MAX(NET2),JET2MIN(NET2),JET2MAX(NET2),IET2REF(NET2),JET2REF(NET2),    &
    &               IQX2MIN(NQX2),IQX2MAX(NQX2),JQX2MIN(NQX2),JQX2MAX(NQX2),IQX2REF(NQX2),JQX2REF(NQX2),    &
    &               IQY2MIN(NQY2),IQY2MAX(NQY2),JQY2MIN(NQY2),JQY2MAX(NQY2),IQY2REF(NQY2),JQY2REF(NQY2),    &
    &               IET3MIN(NET3),IET3MAX(NET3),JET3MIN(NET3),JET3MAX(NET3),IET3REF(NET3),JET3REF(NET3),    &
    &               IET4MIN(NET4),IET4MAX(NET4),JET4MIN(NET4),JET4MAX(NET4),                                &
    &               IET8MIN(NET8),IET8MAX(NET8),JET8MIN(NET8),JET8MAX(NET8),IET8REF(NET8),JET8REF(NET8),    &
    &               IQX8MIN(NQX8),IQX8MAX(NQX8),JQX8MIN(NQX8),JQX8MAX(NQX8),IQX8REF(NQX8),JQX8REF(NQX8),    &
    &               IQY8MIN(NQY8),IQY8MAX(NQY8),JQY8MIN(NQY8),JQY8MAX(NQY8),IQY8REF(NQY8),JQY8REF(NQY8),    &
    &               IET9MIN(NET9),IET9MAX(NET9),JET9MIN(NET9),JET9MAX(NET9),NET9DATA(NET9),                 &
    &               IQX9MIN(NQX9),IQX9MAX(NQX9),JQX9MIN(NQX9),JQX9MAX(NQX9),NQX9DATA(NQX9),                 &
    &               IQY9MIN(NQY9),IQY9MAX(NQY9),JQY9MIN(NQY9),JQY9MAX(NQY9),NQY9DATA(NQY9),                 &
    &               IQM9MIN(NQM9),IQM9MAX(NQM9),JQM9MIN(NQM9),JQM9MAX(NQM9),NQM9DATA(NQM9),                 &
    &               IQMCUL1(NCUL),JQMCUL1(NCUL),IQMCUL2(NCUL),JQMCUL2(NCUL),                                &
    &               NUMDATA(NDATASET)

        INTEGER N, I, J, ITMP, JTMP !< Local variables
        REAL(4) TTMP

        !BOUNDARY B.C. FOR ET
        DO N = 1, NET1     !Water level
            TTMP = ET10(N) + ET1M(N) * SIN(6.2832*TIME/ET1T(N))
            DO I = IET1MIN(N), IET1MAX(N)
            DO J = JET1MIN(N), JET1MAX(N)
                ET(I,J) = TTMP
            END DO
            END DO
        END DO

        DO N = 1, NET2     !Zero gradient water level
            ITMP = IET2REF(N)
            JTMP = JET2REF(N)
            DO J = JET2MIN(N), JET2MAX(N)
            DO I = IET2MIN(N), IET2MAX(N)
                ET(I,J) = ET(I+ITMP,J+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NET3     !Zero gradient water depth
            ITMP = IET3REF(N)
            JTMP = JET3REF(N)
            DO J = JET3MIN(N), JET3MAX(N)
            DO I = IET3MIN(N), IET3MAX(N)
                ET(I,J) = ET(I+ITMP,J+JTMP) + H(I+ITMP,J+JTMP) - H(I,J)
            END DO
            END DO
        END DO

        DO N = 1, NET8     !2nd derivative of water level = 0
            ITMP = IET8REF(N)
            JTMP = JET8REF(N)
            DO J = JET8MIN(N), JET8MAX(N)
            DO I = IET8MIN(N), IET8MAX(N)
                ET(I,J) = 2.0 * ET(I+ITMP,J+JTMP) - ET(I+ITMP+ITMP,J+JTMP+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NET9     !Water level (time series)
            TTMP = VINTERP(NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA,NET9DATA(N),TIME)
            DO I = IET9MIN(N), IET9MAX(N)
            DO J = JET9MIN(N), JET9MAX(N)
                ET(I,J) = TTMP
            END DO
            END DO
        END DO

        !BOUNDARY B.C. FOR QX
        DO N = 1, NQX1     !QX fixed
            TTMP = QX1(N)
            DO I = IQX1MIN(N), IQX1MAX(N)
            DO J = JQX1MIN(N), JQX1MAX(N)
                QX(I,J) = TTMP
            END DO
            END DO
        END DO

        DO N = 1, NQX2     !Zero gradient QX
            ITMP = IQX2REF(N)
            JTMP = JQX2REF(N)
            DO J = JQX2MIN(N), JQX2MAX(N)
            DO I = IQX2MIN(N), IQX2MAX(N)
                QX(I,J) = QX(I+ITMP,J+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NQX8     !2nd derivative of QX = 0
            ITMP = IQX8REF(N)
            JTMP = JQX8REF(N)
            DO J = JQX8MIN(N), JQX8MAX(N)
            DO I = IQX8MIN(N), IQX8MAX(N)
                QX(I,J) = 2.0 * QX(I+ITMP,J+JTMP) - QX(I+ITMP+ITMP,J+JTMP+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NQX9     !QX (time series)
            TTMP = VINTERP(NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA,NQX9DATA(N),TIME)
            DO I = IQX9MIN(N), IQX9MAX(N)
            DO J = JQX9MIN(N), JQX9MAX(N)
                QX(I,J) = TTMP
            END DO
            END DO
        END DO

        !BOUNDARY B.C. FOR QY
        DO N = 1, NQY1     !QY fixed
            TTMP = QY1(N)
            DO I = IQY1MIN(N), IQY1MAX(N)
            DO J = JQY1MIN(N), JQY1MAX(N)
                QY(I,J) = TTMP
            END DO
            END DO
        END DO

        DO N = 1, NQY2     !Zero gradient QY
            ITMP = IQY2REF(N)
            JTMP = JQY2REF(N)
            DO J = JQY2MIN(N), JQY2MAX(N)
            DO I = IQY2MIN(N), IQY2MAX(N)
                QY(I,J) = QY(I+ITMP,J+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NQY8     !2nd derivative of QY = 0
            ITMP = IQY8REF(N)
            JTMP = JQY8REF(N)
            DO J = JQY8MIN(N), JQY8MAX(N)
            DO I = IQY8MIN(N), IQY8MAX(N)
                QY(I,J) = 2.0 * QY(I+ITMP,J+JTMP) - QY(I+ITMP+ITMP,J+JTMP+JTMP)
            END DO
            END DO
        END DO

        DO N = 1, NQY9     !QY (time series)
            TTMP = VINTERP(NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA,NQY9DATA(N),TIME)
            DO I = IQY9MIN(N), IQY9MAX(N)
            DO J = JQY9MIN(N), JQY9MAX(N)
                QY(I,J) = TTMP
            END DO
            END DO
        END DO

        !IT IS IMPORTANT TO IMPLEMENT THE WEIR FORMULA AFTER INTRODUCING THE VELOCITY B.C.
        DO N = 1, NET4
            DO J = JET4MIN(N), JET4MAX(N)
            DO I = IET4MIN(N), IET4MAX(N)
                TTMP = ( 1.5/SQRT(19.62)*SQRT(QX(I,J)*QX(I,J)+QY(I,J)*QY(I,J))/ET4WEIR(N) ) ** 0.66667
                ET(I,J) = TTMP - H(I,J)
            END DO
            END DO
        END DO

        !BOUNDARY B.C. FOR QM
        DO N = 1, NQM9     !Vertical flows
            TTMP = VINTERP(NDATASET,NUMDATAM,NUMDATA,TDATA,VDATA,NQM9DATA(N),TIME)
            DO I = IQM9MIN(N), IQM9MAX(N)
            DO J = JQM9MIN(N), JQM9MAX(N)
                QM(I,J) = TTMP
            END DO
            END DO
        END DO

        !CULVERTS
        DO N = 1, NCUL     !Culverts
            TTMP = ET(IQMCUL1(N),JQMCUL1(N)) - ET(IQMCUL2(N),JQMCUL2(N))
            IF( TTMP.GT.PRESET .AND. H(IQMCUL1(N),JQMCUL1(N))+ET(IQMCUL1(N),JQMCUL1(N)).GT.PRESET ) THEN
                !FLOW FROM CELL 1 TO CELL 2
                TTMP = CULAREA(N) * SQRT( 19.62*TTMP/CULLOSS(N) ) / DX / DX
                QM(IQMCUL1(N),JQMCUL1(N)) = -TTMP
                QM(IQMCUL2(N),JQMCUL2(N)) = TTMP
            ELSE IF( (-TTMP).GT.PRESET .AND. H(IQMCUL2(N),JQMCUL2(N))+ET(IQMCUL2(N),JQMCUL2(N)).GT.PRESET ) THEN
                !FLOW FROM CELL 2 TO CELL 1
                TTMP = CULAREA(N) * SQRT( 19.62*(-TTMP)/CULLOSS(N) ) / DX / DX
                QM(IQMCUL2(N),JQMCUL2(N)) = -TTMP
                QM(IQMCUL1(N),JQMCUL1(N)) = TTMP
            ELSE
                QM(IQMCUL1(N),JQMCUL1(N)) = 0.0
                QM(IQMCUL2(N),JQMCUL2(N)) = 0.0
            END IF
        END DO

        RETURN
    END SUBROUTINE HYDBND

END MODULE boundary
