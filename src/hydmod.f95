MODULE hydmod

	USE fufv_gugv
	USE chezy_bed
	USE vegetation

	IMPLICIT NONE

CONTAINS

! ------------------------------------------------------------------------------
!
!		STANDARD MACCORMACK SCHEME IN X DIRECTION
!		INPUT    :  NFLCHZ = 1, 2 OR 3 (CONST, MANNING OR COLEBROOK-WHITE)
!					ETL - WATER LEVEL AT TIME N
!
!		IN & OUT :  QXL,QYL - BEFORE INPUT THEY SHOULD BE VALUES AT TIME N
!							  QXL AND QYL MAY BE ADJUSTED BY WETTING/DRYING SCHEME
!		OUTPUT   :  ETU,QXU,QYU - VALUES AT TIME N+1
!					IACT - NEEDED BY TVDX
!
! ------------------------------------------------------------------------------
	SUBROUTINE HYDMODX( IMAX, JMAX, NFLCHZ, PRESET, DPMIN, PRESES, SSLOPE, DT, DX, ANGLAT, BETA, &
	&						IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU, &
	&						vegzone, vegfol, vegrelflg, vegprop, vegdensity )

		IMPLICIT NONE

		INTEGER,INTENT(IN) :: IMAX, JMAX, NFLCHZ
		REAL(4),INTENT(IN) :: PRESET, DPMIN, PRESES, SSLOPE, DT, DX, ANGLAT, BETA
		LOGICAL(1),INTENT(IN) :: IWET(IMAX,JMAX), IALL(IMAX,JMAX)
		REAL(4),INTENT(IN) :: VARCHZ(IMAX,JMAX), QM(IMAX,JMAX), H(IMAX,JMAX), ETL(IMAX,JMAX)
		REAL(4),INTENT(INOUT) :: QXL(IMAX,JMAX), QYL(IMAX,JMAX)
		LOGICAL(1),INTENT(OUT) :: IACT(IMAX,JMAX)
		REAL(4),INTENT(OUT) :: ETU(IMAX,JMAX), QXU(IMAX,JMAX), QYU(IMAX,JMAX)

		LOGICAL(1), INTENT(IN) :: vegzone(imax,jmax), vegfol(imax,jmax)
		CHARACTER(LEN=1), INTENT(IN) :: vegrelflg(imax,jmax)
		REAL, INTENT(IN) :: vegprop(imax,jmax), vegdensity(imax,jmax)

!		LOCAL VARIABLES
		INTEGER I, IM1, IP1, J
		REAL(4) TTMP, DTDX, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, DET
		REAL(4),ALLOCATABLE :: CHZ(:,:), DP(:,:), FX(:,:), FY(:,:), ETM(:,:), QXM(:,:), QYM(:,:), vegdrag(:,:)
		ALLOCATE(   CHZ(IMAX,JMAX), DP(IMAX,JMAX), FX(IMAX,JMAX), FY(IMAX,JMAX),			&
	&				ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX)   )

		ALLOCATE( vegdrag(imax,jmax) )

		! =========================================
		! See pages 40-44 of ENT722 Section 1 notes
		! =========================================


		DTDX = DT / DX
		HDT = 0.5 * DT
		HDTDXG = 0.5 * DTDX * 9.81
		DTDXBETA = DTDX * BETA
		DTG = DT * 9.81
		DTCORI = DT * 3.1415926 * SIN(ANGLAT * 3.1415926 / 180.0) / 21600.0
		DET = SSLOPE * DX

!		-------------- PREDICTOR STEP --------------
		DO 1100 J = 1, JMAX
		DO 1100 I = 1, IMAX
		IF( IALL(I,J) ) THEN		!DRYING CHECK
			DP(I,J) = H(I,J) + ETL(I,J)
			IF( DP(I,J) .GT. PRESET ) THEN
				IACT(I,J) = .TRUE.
			ELSE
				IACT(I,J) = .FALSE.
				QXL(I,J) = 0.0
				QYL(I,J) = 0.0
			END IF
		END IF
1100	CONTINUE

		DO 1101 J = 1, JMAX
		DO 1101 I = 2, IMAX-1
			IM1 = I - 1
			IP1 = I + 1
		IF( IWET(I,J) .AND. IACT(I,J) ) THEN	!THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
			IF( (.NOT.IACT(IM1,J)) .OR. (.NOT.IACT(IP1,J)) )  QXL(I,J) = 0.0
		END IF
1101	CONTINUE

		CALL CHEZY(IMAX, JMAX, PRESET, DP, QXL, QYL, VARCHZ, NFLCHZ, CHZ)  !CALCULATE CHEZY VALUE
		CALL FUFV(IMAX, JMAX, IACT, QXL, QYL, DP, FX, FY)

		!  Vegetation drag predicted by Vogel relationship
!		CALL vogel( imax, jmax, iact, vegzone, vegfol, vegrelflg, vegprop, dp, qxl, vegdrag )

		DO 1110 J = 2, JMAX - 1
		DO 1110 I = 2, IMAX - 1
			IP1 = I + 1
			IM1 = I - 1
		IF( IWET(I,J) ) THEN
		IF( IACT(I,J) ) THEN
!			ACTIVE POINTS
			IF( IACT(IP1,J) .AND. IACT(IM1,J) )  THEN

				QXM(I,J) = QXL(I,J) - DTDXBETA*(FX(IP1,J)-FX(I,J)) + DTCORI*QYL(I,J)

				! Vegetation drag
!				qxm(i,j) = qxm(i,j) - dt*(dx**2*vegdensity(i,j))*vegdrag(i,j)

				TTMP = ETL(IP1,J) - ETL(I,J)

				IF( (DP(I,J).LT.PRESES .OR. DP(IP1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
					QXM(I,J) = QXM(I,J) - HDTDXG*(DP(I,J)+DP(IP1,J))*SIGN(DET,TTMP)
				ELSE
					QXM(I,J) = QXM(I,J) - HDTDXG*(DP(I,J)+DP(IP1,J))*TTMP
				END IF

				TTMP = DTG*SQRT(QXL(I,J)**2+QYL(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

				IF(TTMP .LT. 0.3) THEN
					QXM(I,J) = QXM(I,J) - TTMP*QXL(I,J)		!EXPLICIT SCHEME FOR BED FRICTION TERM
				ELSE
					QXM(I,J) = QXM(I,J) / (1.0+TTMP)		!SEMI-IMPLICIT SCHEME FOR BED FRICTION TERM
				END IF

			ELSE
				QXM(I,J) = 0.0
			END IF

			QYM(I,J) = QYL(I,J) - DTDXBETA*(FY(IP1,J)-FY(I,J))
			ETM(I,J) = ETL(I,J) - DTDX*(QXL(IP1,J)-QXL(I,J)) + HDT*QM(I,J)
		ELSE
!			INACTIVE POINTS
			ETM(I,J) = ETL(I,J) - DTDX*(QXL(IP1,J)-QXL(I,J)) + HDT*QM(I,J)
			QXM(I,J) = QXL(I,J)
			QYM(I,J) = QYL(I,J)
		END IF
		END IF
1110	CONTINUE


!		-------------- CORRECTOR STEP --------------
!		INTRODUCE B.C.
		DO 1112 J = 1, JMAX
		DO 1112 I = 1, IMAX
		IF( (.NOT.IWET(I,J)) .AND. IALL(I,J) )  THEN
			ETM(I,J) = ETL(I,J)
			QXM(I,J) = QXL(I,J)
			QYM(I,J) = QYL(I,J)
		END IF
1112	CONTINUE

		DO 1115 J = 1, JMAX
		DO 1115 I = 1, IMAX
		IF( IALL(I,J) ) THEN
			DP(I, J) = H(I, J) + ETM(I, J)
			IF( IACT(I,J) .AND. DP(I,J).LT.DPMIN ) THEN
				IACT(I,J) = .FALSE.
				QXM(I,J) = 0.0
				QYM(I,J) = 0.0
			END IF
		END IF
1115	CONTINUE

		DO 1116 J = 1, JMAX
		DO 1116 I = 2, IMAX-1
			IM1 = I - 1
			IP1 = I + 1
		IF( IWET(I,J) .AND. IACT(I,J) ) THEN	!THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
			IF( (.NOT.IACT(IM1,J)) .OR. (.NOT.IACT(IP1,J)) )  QXM(I,J) = 0.0
		END IF
1116	CONTINUE

		CALL CHEZY(IMAX, JMAX, PRESET, DP, QXM, QYM, VARCHZ, NFLCHZ, CHZ)  !CALCULATE CHEZY VALUE
		CALL FUFV(IMAX, JMAX, IACT, QXM, QYM, DP, FX, FY)

		!  Vegetation drag predicted by Vogel relationship
!		CALL vogel( imax, jmax, iact, vegzone, vegfol, vegrelflg, vegprop, dp, qxm, vegdrag )

		DO 1120 J = 2, JMAX - 1
		DO 1120 I = 2, IMAX - 1
			IM1 = I - 1
			IP1 = I + 1
		IF( IWET(I,J) ) THEN
		IF( IACT(I,J) ) THEN
!			ACTIVE POINTS
			IF( IACT(IM1,J) .AND. IACT(IP1,J) )  THEN

				QXU(I,J) = QXL(I,J) - DTDXBETA*(FX(I,J)-FX(IM1,J)) + DTCORI*QYM(I,J)

				! Vegetation drag
!				qxu(i,j) = qxu(i,j) - dt*(dx**2*vegdensity(i,j))*vegdrag(i,j)

				TTMP = ETM(I,J) - ETM(IM1,J)

				IF( (DP(I,J).LT.PRESES .OR. DP(IM1,J).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
					QXU(I,J) = QXU(I,J) - HDTDXG*(DP(I,J)+DP(IM1,J))*SIGN(DET,TTMP)
				ELSE
					QXU(I,J) = QXU(I,J) - HDTDXG*(DP(I,J)+DP(IM1,J))*TTMP
				END IF

				TTMP = DTG*SQRT(QXM(I,J)**2+QYM(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

				IF(TTMP .LT. 0.3) THEN
					QXU(I,J) = QXU(I,J) - TTMP*QXM(I,J)
				ELSE
					QXU(I,J) = QXU(I,J) / (1.0+TTMP)
				END IF

			ELSE
				QXU(I,J) = 0.0
			END IF

			QYU(I,J) = QYL(I,J)-DTDXBETA*(FY(I,J)-FY(IM1,J))
			ETU(I,J) = ETL(I,J)-DTDX*(QXM(I,J)-QXM(IM1,J))+HDT*QM(I,J)

			QXU(I,J) = 0.5 * ( QXM(I,J) + QXU(I,J) )
			QYU(I,J) = 0.5 * ( QYM(I,J) + QYU(I,J) )
			ETU(I,J) = 0.5 * ( ETM(I,J) + ETU(I,J) )
		ELSE
!			INACTIVE POINTS
			ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QXM(I,J)-QXM(IM1,J))+HDT*QM(I,J) )
			QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
			QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
		END IF
		END IF
1120	CONTINUE


		DEALLOCATE( CHZ, DP, FX, FY, ETM, QXM, QYM, vegdrag )
		RETURN
		END SUBROUTINE HYDMODX



! ------------------------------------------------------------------------------
!
!		STANDARD MACCORMACK SCHEME IN Y DIRECTION
!		INPUT    :  NFLCHZ = 1, 2 OR 3 (CONST, MANNING OR COLEBROOK-WHITE)
!					ETL - WATER LEVEL AT TIME N
!
!		IN & OUT :  QXL,QYL - BEFORE INPUT THEY SHOULD BE VALUES AT TIME N
!							  QXL AND QYL MAY BE ADJUSTED BY WETTING/DRYING SCHEME
!		OUTPUT   :  ETU,QXU,QYU - VALUES AT TIME N+1
!					IACT - NEEDED BY TVDY
!
! ------------------------------------------------------------------------------
		SUBROUTINE HYDMODY( IMAX, JMAX, NFLCHZ, PRESET, DPMIN, PRESES, SSLOPE, DT, DX, ANGLAT, BETA,	&
	&						IWET, IALL, IACT, VARCHZ, QM, H, ETL, QXL, QYL, ETU, QXU, QYU, &
	&						vegzone, vegfol, vegrelflg, vegprop, vegdensity )
		IMPLICIT NONE
		INTEGER,INTENT(IN) :: IMAX, JMAX, NFLCHZ
		REAL(4),INTENT(IN) :: PRESET, DPMIN, PRESES, SSLOPE, DT, DX, ANGLAT, BETA
		LOGICAL(1),INTENT(IN) :: IWET(IMAX,JMAX), IALL(IMAX,JMAX)
		REAL(4),INTENT(IN) :: VARCHZ(IMAX,JMAX), QM(IMAX,JMAX), H(IMAX,JMAX), ETL(IMAX,JMAX)
		REAL(4),INTENT(INOUT) :: QXL(IMAX,JMAX), QYL(IMAX,JMAX)
		LOGICAL(1),INTENT(OUT) :: IACT(IMAX,JMAX)
		REAL(4),INTENT(OUT) :: ETU(IMAX,JMAX), QXU(IMAX,JMAX), QYU(IMAX,JMAX)

		LOGICAL(1), INTENT(IN) :: vegzone(imax,jmax), vegfol(imax,jmax)
		CHARACTER(LEN=1), INTENT(IN) :: vegrelflg(imax,jmax)
		REAL, INTENT(IN) :: vegprop(imax,jmax), vegdensity(imax,jmax)

!		LOCAL VARIABLES
		INTEGER I, J, JM1, JP1
		REAL(4) TTMP, DTDX, HDT, HDTDXG, DTDXBETA, DTG, DTCORI, DET
		REAL(4),ALLOCATABLE :: CHZ(:,:), DP(:,:), FX(:,:), FY(:,:), ETM(:,:), QXM(:,:), QYM(:,:), vegdrag(:,:)
		ALLOCATE(   CHZ(IMAX,JMAX), DP(IMAX,JMAX), FX(IMAX,JMAX), FY(IMAX,JMAX),			&
	&				ETM(IMAX,JMAX), QXM(IMAX,JMAX), QYM(IMAX,JMAX)   )

		ALLOCATE( vegdrag(imax,jmax) )

		! =========================================
		! See pages 40-44 of ENT722 Section 1 notes
		! =========================================


		DTDX = DT / DX
		HDT = 0.5 * DT
		HDTDXG = 0.5 * DTDX * 9.81
		DTDXBETA = DTDX * BETA
		DTG = DT * 9.81
		DTCORI = DT * 3.1415926 * SIN(ANGLAT * 3.1415926 / 180.0) / 21600.0
		DET = SSLOPE * DX

!		-------------- PREDICTOR STEP --------------
		DO 1200 J = 1, JMAX
		DO 1200 I = 1, IMAX
		IF( IALL(I,J) ) THEN
			DP(I,J) = H(I,J) + ETL(I,J)
			IF( DP(I,J) .GT. PRESET ) THEN
				IACT(I,J) = .TRUE.
			ELSE
				IACT(I,J) = .FALSE.
				QXL(I,J) = 0.0
				QYL(I,J) = 0.0
			END IF
		END IF
1200	CONTINUE

		DO 1201 J = 2, JMAX-1
			JM1 = J - 1
			JP1 = J + 1
		DO 1201 I = 1, IMAX			!THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
		IF( IWET(I,J) .AND. IACT(I,J) ) THEN
			IF( (.NOT.IACT(I,JM1)) .OR. (.NOT.IACT(I,JP1)) )  QYL(I,J) = 0.0
		END IF
1201	CONTINUE

		CALL CHEZY(IMAX, JMAX, PRESET, DP, QXL, QYL, VARCHZ, NFLCHZ, CHZ) !CALCULATE CHEZY VALUE
		CALL GUGV(IMAX, JMAX, IACT, QXL, QYL, DP, FX, FY)

		!  Vegetation drag predicted by Vogel relationship
!		CALL vogel( imax, jmax, iact, vegzone, vegfol, vegrelflg, vegprop, dp, qyl, vegdrag )

		DO 1210 J = 2, JMAX - 1
			JP1 = J + 1
			JM1 = J - 1
		DO 1210 I = 2, IMAX - 1
		IF( IWET(I,J) ) THEN
		IF( IACT(I,J) ) THEN
!			ACTIVE POINTS
			IF( IACT(I,JP1) .AND. IACT(I,JM1) )  THEN

				QYM(I,J) = QYL(I,J) - DTDXBETA*(FY(I,JP1)-FY(I,J)) - DTCORI*QXL(I,J)

				! Vegetation drag
!				qym(i,j) = qym(i,j) - dt*(dx**2*vegdensity(i,j))*vegdrag(i,j)

				TTMP = ETL(I,JP1)-ETL(I,J)

				IF( (DP(I,J).LT.PRESES .OR. DP(I,JP1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
					QYM(I,J) = QYM(I,J) - HDTDXG*(DP(I,J)+DP(I,JP1))*SIGN(DET,TTMP)
				ELSE
					QYM(I,J) = QYM(I,J) - HDTDXG*(DP(I,J)+DP(I,JP1))*TTMP
				END IF

				TTMP = DTG*SQRT(QXL(I,J)**2+QYL(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

				IF(TTMP .LT. 0.3) THEN
					QYM(I,J) = QYM(I,J) - TTMP*QYL(I,J)
				ELSE
					QYM(I,J) = QYM(I,J) / (1.0+TTMP)
				END IF

			ELSE
				QYM(I,J) = 0.0
			END IF

			QXM(I,J) = QXL(I,J) - DTDXBETA*(FX(I,JP1)-FX(I,J))
			ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,JP1)-QYL(I,J)) + HDT*QM(I,J)
		ELSE
!			INACTIVE POINTS
			ETM(I,J) = ETL(I,J) - DTDX*(QYL(I,JP1)-QYL(I,J)) + HDT*QM(I,J)
			QXM(I,J) = QXL(I,J)
			QYM(I,J) = QYL(I,J)
		END IF
		END IF
1210	CONTINUE

!		-------------- CORRECTOR STEP --------------
!		INTRODUCE B.C.
		DO 1212 J = 1, JMAX
		DO 1212 I = 1, IMAX
		IF( (.NOT.IWET(I,J)) .AND. IALL(I,J) )  THEN
			ETM(I,J) = ETL(I,J)
			QXM(I,J) = QXL(I,J)
			QYM(I,J) = QYL(I,J)
		END IF
1212	CONTINUE

		DO 1215 J = 1, JMAX
		DO 1215 I = 1, IMAX
		IF( IALL(I,J) ) THEN
			DP(I,J) = H(I,J) + ETM(I,J)
			IF( IACT(I,J) .AND. DP(I,J).LT.DPMIN ) THEN
				IACT(I,J) = .FALSE.
				QXM(I,J) = 0.0
				QYM(I,J) = 0.0
			END IF
		END IF
1215	CONTINUE

		DO 1216 J = 2, JMAX-1
			JM1 = J - 1
			JP1 = J + 1
		DO 1216 I = 1, IMAX			!THE VELOCITY AT WET/DRY INTERFACE SHOULD BE 0
		IF( IWET(I,J) .AND. IACT(I,J) ) THEN
			IF( (.NOT.IACT(I,JM1)) .OR. (.NOT.IACT(I,JP1)) )  QYM(I,J) = 0.0
		END IF
1216	CONTINUE

		CALL CHEZY(IMAX, JMAX, PRESET, DP, QXM, QYM, VARCHZ, NFLCHZ, CHZ) !CALCULATE CHEZY VALUE
		CALL GUGV(IMAX, JMAX, IACT, QXM, QYM, DP, FX, FY)

		!  Vegetation drag predicted by Vogel relationship
!		CALL vogel( imax, jmax, iact, vegzone, vegfol, vegrelflg, vegprop, dp, qym, vegdrag )


		DO 1220 J = 2, JMAX - 1
			JM1 = J - 1
			JP1 = J + 1
		DO 1220 I = 2, IMAX - 1
		IF( IWET(I,J) ) THEN
		IF( IACT(I,J) ) THEN
!			ACTIVE POINTS
			IF( IACT(I,JM1) .AND. IACT(I,JP1) )  THEN

				QYU(I,J) = QYL(I,J) - DTDXBETA*(FY(I,J)-FY(I,JM1)) - DTCORI*QXM(I,J)

				! Vegetation drag
!				qyu(i,j) = qyu(i,j) - dt*(dx**2*vegdensity(i,j))*vegdrag(i,j)

				TTMP = ETM(I,J)-ETM(I,JM1)

				IF( (DP(I,J).LT.PRESES .OR. DP(I,JM1).LT.PRESES) .AND. ABS(TTMP).GT.DET ) THEN
					QYU(I,J) = QYU(I,J) - HDTDXG*(DP(I,J)+DP(I,JM1))*SIGN(DET,TTMP)
				ELSE
					QYU(I,J) = QYU(I,J) - HDTDXG*(DP(I,J)+DP(I,JM1))*TTMP
				END IF

				TTMP = DTG*SQRT(QXM(I,J)**2+QYM(I,J)**2)/(DP(I,J)*CHZ(I,J))**2

				IF(TTMP .LT. 0.3) THEN
					QYU(I,J) = QYU(I,J) - TTMP*QYM(I,J)
				ELSE
					QYU(I,J) = QYU(I,J) / (1.0+TTMP)
				END IF

			ELSE
				QYU(I,J) = 0.0
			END IF

			QXU(I,J) = QXL(I,J)-DTDXBETA*(FX(I,J)-FX(I,JM1))
			ETU(I,J) = ETL(I,J)-DTDX*(QYM(I,J)-QYM(I,JM1))+HDT*QM(I,J)

            QXU(I,J) = 0.5 * ( QXM(I,J) + QXU(I,J) )
			QYU(I,J) = 0.5 * ( QYM(I,J) + QYU(I,J) )
			ETU(I,J) = 0.5 * ( ETM(I,J) + ETU(I,J) )
		ELSE
!			INACTIVE POINTS
			ETU(I,J) = 0.5 * ( ETM(I,J) + ETL(I,J)-DTDX*(QYM(I,J)-QYM(I,JM1))+HDT*QM(I,J) )
			QXU(I,J) = 0.5 * ( QXM(I,J) + QXL(I,J) )
			QYU(I,J) = 0.5 * ( QYM(I,J) + QYL(I,J) )
		END IF
		END IF
1220	CONTINUE

		DEALLOCATE( CHZ, DP, FX, FY, ETM, QXM, QYM, vegdrag )
		RETURN
		END SUBROUTINE HYDMODY

END MODULE hydmod
