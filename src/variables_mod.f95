MODULE variables

    IMPLICIT NONE

    ! Global



    ! Input files



    ! Boundary conditions



    ! Hydmod



    ! TVD



    ! Output



    ! Vegetation



    ! Chezy


    ! Monitoring points



    ! Timing

        REAL :: anglat
        REAL :: beta
        REAL :: crant
        REAL :: cularea
        REAL :: culloss
        REAL :: dpmin
        REAL :: dt
        REAL :: dtmax
        REAL :: dtmin
        REAL :: dx
        REAL :: EDCOEF
        REAL :: et10
        REAL :: et1m
        REAL :: et1t
        REAL :: et4weir
        REAL :: etl
        REAL :: etmax
        REAL :: etu
        REAL :: h
        INTEGER :: i
        INTEGER :: i7
        INTEGER :: iet1max
        INTEGER :: iet1min
        INTEGER :: iet2max
        INTEGER :: iet2min
        INTEGER :: iet2ref
        INTEGER :: iet3max
        INTEGER :: iet3min
        INTEGER :: iet3ref
        INTEGER :: iet4max
        INTEGER :: iet4min
        INTEGER :: iet8max
        INTEGER :: iet8min
        INTEGER :: iet8ref
        INTEGER :: iet9max
        INTEGER :: iet9min
        INTEGER :: ihour
        INTEGER :: im1
        INTEGER :: imax
        INTEGER :: iminute
        INTEGER :: imonit
        INTEGER :: ip1
        INTEGER :: iqm9max
        INTEGER :: iqm9min
        INTEGER :: iqmcul1
        INTEGER :: iqmcul2
        INTEGER :: iqx1max
        INTEGER :: iqx1min
        INTEGER :: iqx2max
        INTEGER :: iqx2min
        INTEGER :: iqx2ref
        INTEGER :: iqx8max
        INTEGER :: iqx8min
        INTEGER :: iqx8ref
        INTEGER :: iqx9max
        INTEGER :: iqx9min
        INTEGER :: iqy1max
        INTEGER :: iqy1min
        INTEGER :: iqy2max
        INTEGER :: iqy2min
        INTEGER :: iqy2ref
        INTEGER :: iqy8max
        INTEGER :: iqy8min
        INTEGER :: iqy8ref
        INTEGER :: iqy9max
        INTEGER :: iqy9min
        INTEGER :: isec
        INTEGER :: itmp
        INTEGER :: itotal
        INTEGER :: iwettmp
        INTEGER :: j
        INTEGER :: jet1max
        INTEGER :: jet1min
        INTEGER :: jet2max
        INTEGER :: jet2min
        INTEGER :: jet2ref
        INTEGER :: jet3max
        INTEGER :: jet3min
        INTEGER :: jet3ref
        INTEGER :: jet4max
        INTEGER :: jet4min
        INTEGER :: jet8max
        INTEGER :: jet8min
        INTEGER :: jet8ref
        INTEGER :: jet9max
        INTEGER :: jet9min
        INTEGER :: jm1
        INTEGER :: jmax
        INTEGER :: jmonit
        INTEGER :: jp1
        INTEGER :: jqm9max
        INTEGER :: jqm9min
        INTEGER :: jqmcul1
        INTEGER :: jqmcul2
        INTEGER :: jqx1max
        INTEGER :: jqx1min
        INTEGER :: jqx2max
        INTEGER :: jqx2min
        INTEGER :: jqx2ref
        INTEGER :: jqx8max
        INTEGER :: jqx8min
        INTEGER :: jqx8ref
        INTEGER :: jqx9max
        INTEGER :: jqx9min
        INTEGER :: jqy1max
        INTEGER :: jqy1min
        INTEGER :: jqy2max
        INTEGER :: jqy2min
        INTEGER :: jqy2ref
        INTEGER :: jqy8max
        INTEGER :: jqy8min
        INTEGER :: jqy8ref
        INTEGER :: jqy9max
        INTEGER :: jqy9min
        INTEGER :: jtmp
        INTEGER :: msec_calcs
        INTEGER :: msec_hydbndx
        INTEGER :: msec_hydbndx_start
        INTEGER :: msec_hydbndx_stop
        INTEGER :: msec_hydbndy
        INTEGER :: msec_hydbndy_start
        INTEGER :: msec_hydbndy_stop
        INTEGER :: msec_hydmodx
        INTEGER :: msec_hydmodx_start
        INTEGER :: msec_hydmodx_stop
        INTEGER :: msec_hydmody
        INTEGER :: msec_hydmody_start
        INTEGER :: msec_hydmody_stop
        INTEGER :: msec_input
        INTEGER :: msec_input_start
        INTEGER :: msec_input_stop
        INTEGER :: msec_main
        INTEGER :: msec_misc
        INTEGER :: msec_misc_start
        INTEGER :: msec_misc_stop
        INTEGER :: msec_output
        INTEGER :: msec_output_start
        INTEGER :: msec_output_stop
        INTEGER :: msec_resetx
        INTEGER :: msec_resetx_start
        INTEGER :: msec_resetx_stop
        INTEGER :: msec_resety
        INTEGER :: msec_resety_start
        INTEGER :: msec_resety_stop
        INTEGER :: msec_start
        INTEGER :: msec_stop
        INTEGER :: msec_total
        INTEGER :: msec_tvdx
        INTEGER :: msec_tvdx_start
        INTEGER :: msec_tvdx_stop
        INTEGER :: msec_tvdy
        INTEGER :: msec_tvdy_start
        INTEGER :: msec_tvdy_stop
        INTEGER :: n
        INTEGER :: ncul
        INTEGER :: ndataset
        INTEGER :: net1
        INTEGER :: net2
        INTEGER :: net3
        INTEGER :: net4
        INTEGER :: net8
        INTEGER :: net9
        INTEGER :: net9data
        INTEGER :: nflalt
        INTEGER :: nflchz
        INTEGER :: NFLEDV
        INTEGER :: nfltvd
        INTEGER :: nmonit
        INTEGER :: nqm9
        INTEGER :: nqm9data
        INTEGER :: nqx1
        INTEGER :: nqx2
        INTEGER :: nqx8
        INTEGER :: nqx9
        INTEGER :: nqx9data
        INTEGER :: nqy1
        INTEGER :: nqy2
        INTEGER :: nqy8
        INTEGER :: nqy9
        INTEGER :: nqy9data
        INTEGER :: numdata
        INTEGER :: numdatam
        INTEGER :: numtstep
        INTEGER :: numout, totalout, hms(3)
        REAL :: preses
        REAL :: preset
        REAL :: preset2
        REAL :: qm
        REAL :: qx1
        REAL :: qxl
        REAL :: qxu
        REAL :: qy1
        REAL :: qyl
        REAL :: qyu
        REAL :: sslope
        REAL :: taumax
        REAL :: taux
        REAL :: tauy
        REAL :: tdata
        REAL :: time
        REAL :: timesm
        REAL :: tmonit
        REAL :: tmonitor
        REAL :: toutput
        REAL :: tprint
        REAL :: ttmp
        REAL :: uvmax
        REAL :: varchz
        REAL :: vdata
        REAL :: velmax


        LOGICAL(1), ALLOCATABLE :: IWET(:,:), IALL(:,:), IACT(:,:)
        ALLOCATABLE ::  H(:,:), VARCHZ(:,:), QM(:,:),                       &
    &                   ETL(:,:), ETU(:,:), ETMAX(:,:),                     &
    &                   QXL(:,:), QXU(:,:), QYL(:,:), QYU(:,:), UVMAX(:,:), &
    &                   NUMDATA(:), TDATA(:,:), VDATA(:,:), IMONIT(:), JMONIT(:)

        ALLOCATABLE ::  IET1MIN(:),IET1MAX(:),JET1MIN(:),JET1MAX(:),ET10(:),ET1M(:),ET1T(:),    &
    &                   IQX1MIN(:),IQX1MAX(:),JQX1MIN(:),JQX1MAX(:),QX1(:),                     &
    &                   IQY1MIN(:),IQY1MAX(:),JQY1MIN(:),JQY1MAX(:),QY1(:),                     &
    &                   IET2MIN(:),IET2MAX(:),JET2MIN(:),JET2MAX(:),IET2REF(:),JET2REF(:),      &
    &                   IQX2MIN(:),IQX2MAX(:),JQX2MIN(:),JQX2MAX(:),IQX2REF(:),JQX2REF(:),      &
    &                   IQY2MIN(:),IQY2MAX(:),JQY2MIN(:),JQY2MAX(:),IQY2REF(:),JQY2REF(:),      &
    &                   IET8MIN(:),IET8MAX(:),JET8MIN(:),JET8MAX(:),IET8REF(:),JET8REF(:),      &
    &                   IQX8MIN(:),IQX8MAX(:),JQX8MIN(:),JQX8MAX(:),IQX8REF(:),JQX8REF(:),      &
    &                   IQY8MIN(:),IQY8MAX(:),JQY8MIN(:),JQY8MAX(:),IQY8REF(:),JQY8REF(:),      &
    &                   IET9MIN(:),IET9MAX(:),JET9MIN(:),JET9MAX(:),NET9DATA(:),                &
    &                   IQX9MIN(:),IQX9MAX(:),JQX9MIN(:),JQX9MAX(:),NQX9DATA(:),                &
    &                   IQY9MIN(:),IQY9MAX(:),JQY9MIN(:),JQY9MAX(:),NQY9DATA(:),                &
    &                   IQM9MIN(:),IQM9MAX(:),JQM9MIN(:),JQM9MAX(:),NQM9DATA(:),                &
    &                   IQMCUL1(:),JQMCUL1(:),IQMCUL2(:),JQMCUL2(:),CULLOSS(:),CULAREA(:),      &
    &                   IET3MIN(:),IET3MAX(:),JET3MIN(:),JET3MAX(:),IET3REF(:),JET3REF(:),      &
    &                   IET4MIN(:),IET4MAX(:),JET4MIN(:),JET4MAX(:),ET4WEIR(:)

        LOGICAL(1) :: vegzone, vegfol
        CHARACTER(LEN=1) :: vegrelflg
        REAL :: vegdensity, vegprop

        ALLOCATABLE ::  iwettmp(:,:), taux(:,:), tauy(:,:), taumax(:,:), &
    &                   vegzone(:,:), vegfol(:,:), vegrelflg(:,:), vegdensity(:,:), vegprop(:,:) !!!

        CHARACTER FILNAM*200, ctout*200
        LOGICAL(1) ALTER
        CHARACTER*24 DAYTIME

CONTAINS

END MODULE variables
