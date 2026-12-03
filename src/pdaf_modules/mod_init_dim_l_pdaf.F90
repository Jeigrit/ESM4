MODULE mod_init_dim_l_pdaf

! wjj: masked (2026-10-15), atmosphere-only kd-tree types; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
  USE mod_ada_types_pdaf, ONLY: kd_search_type_atm
  USE mod_kdtree,         ONLY: kd_init, kd_search_radius, kd_root, kd_free
#endif

IMPLICIT NONE
SAVE

! wjj: masked (2026-10-15), atmosphere-only variables; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
  INTEGER :: r_num_atm
  TYPE (kd_search_type_atm), TARGET, DIMENSION(:), ALLOCATABLE :: kda
  TYPE (kd_root), TARGET :: root
#endif

CONTAINS
!$Id: init_dim_l_pdaf.F90 2136 2019-11-22 18:56:35Z lnerger $
!BOP
!
! !ROUTINE: init_dim_l_pdaf --- Set dimension of local model state
!
! !INTERFACE:
SUBROUTINE init_dim_l_pdaf_ocn(step, domain_p, dim_l)
! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: LSEIK/LETKF/LESTKF
!
! The routine is called during analysis step
! in the loop over all local analysis domain.
! It has to set the dimension of local model 
! state on the current analysis domain.
!
! The routine is called by each filter process.
!
! !REVISION HISTORY:
! 2017-07 - Lars Nerger - Initial code for AWI-CM
! Later revisions - see svn log
!
! !USES:
!  USE mod_assim_pdaf, &
!       ONLY: index_local_domain, offset
!  USE o_mesh, &
!       ONLY: num_layers_below_nod2d, nod3d_below_nod2d
  USE mod_model, ONLY: iec_ocn, jec_ocn
!  USE mod_assimilation, ONLY: assim_var_flag, nk_bio_ocn, nk_chl_ocn, assim_biovar_num  ! wjj: masked (2026-10-15), bio variables not used (biology DA excluded)
!  USE mod_init_n_domains_pdaf, ONLY: local_state_veclength_ocn
  USE mod_parallel, ONLY: mype_model_ocn
  USE mod_init_n_domains_pdaf, ONLY: hor_cnt_ocn, dom_i_ocn, dom_j_ocn, dom_k_ocn  ! wjj: added (2026-10-15)
  USE mod_model, ONLY: local_lon_ocn, local_lat_ocn   ! wjj: added (2026-10-15), degrees (MOM.F90 geoLonT/geoLatT)
  USE mod_assimilation, ONLY: coords_l                ! wjj: added (2026-10-15), OMI domain coordinates
  USE PDAF, ONLY: PDAFlocal_set_indices, PDAF_abort   ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in)  :: step     ! Current time step
  INTEGER, INTENT(in)  :: domain_p ! Current local analysis domain
  INTEGER, INTENT(out) :: dim_l    ! Local state dimension

! !CALLING SEQUENCE:
! Called by: PDAF_lseik_update   (as U_init_dim_l)
! Called by: PDAF_lestkf_update  (as U_init_dim_l)
! Called by: PDAF_letkf_update   (as U_init_dim_l)
!EOP

! *** Local variables ***
!  integer :: layer                      ! Counter
!  INTEGER :: nlay                       ! Num of layers for current domain
!  INTEGER, ALLOCATABLE :: nod_local_domain(:)
  INTEGER :: id_lstate_in_pstate(1)   ! wjj: added (2026-10-15), index of local element in PE-local state
  REAL :: deg2rad, lon_deg            ! wjj: added (2026-10-15)


! ****************************************
! *** Initialize local state dimension ***
! ****************************************
!  dim_l = local_state_veclength_ocn(domain_p)
!  IF ( assim_var_flag .EQ. 1 .OR. assim_var_flag .EQ. 2 ) THEN !!1:temp, 2:salt
!    dim_l = 1
!  ELSE IF ( assim_var_flag .EQ. 3 ) THEN !!3:chl
!    dim_l = nk_chl_ocn + ( nk_bio_ocn * (assim_biovar_num-1)) !!only chl or 9biovar
!  END IF
! wjj: modified (2026-10-15), T/S only; bio branch removed (biology DA excluded, presumed hcjung).
!      One state element per domain; its index is domain_p (domain table built in the state loop order).
!      V3: PDAFlocal_set_indices replaces 4.1 g2l_state/l2g_state.
!      coords_l = (lon [rad, 0-360 deg range], lat [rad], layer k) for OMI init_dim_obs_l.
  dim_l = 1
!  IF ( hor_cnt_ocn .EQ. 0 ) THEN
!    WRITE (*,*) 'ERROR init_dim_l_pdaf_ocn: PE without ocean points (dummy domain) not supported, mype_model', &
!                mype_model_ocn
!    CALL PDAF_abort(1)
!  END IF
  ! wjj: modified (2026-10-15), PE without ocean points (decision 2026-10-16): the single dummy domain uses element 1 of
  !   the 4-element dummy state (MOM.F90: dim_state_p_ocn=4, field_ocn zeroed); layer coordinate -1.0e9 is far outside
  !   any vertical (and horizontal-in-meters) radius, so no observation is selected and the dummy is not updated
  IF ( hor_cnt_ocn .EQ. 0 ) THEN
    id_lstate_in_pstate(1) = 1
    CALL PDAFlocal_set_indices(dim_l, id_lstate_in_pstate)
    coords_l(1) = 0.0
    coords_l(2) = 0.0
    coords_l(3) = -1.0e9
    RETURN
  END IF
  id_lstate_in_pstate(1) = domain_p
  CALL PDAFlocal_set_indices(dim_l, id_lstate_in_pstate)
  deg2rad = ACOS(-1.0) / 180.0
  lon_deg = MODULO(local_lon_ocn(dom_i_ocn(domain_p), dom_j_ocn(domain_p)), 360.0)
  coords_l(1) = lon_deg * deg2rad
  coords_l(2) = local_lat_ocn(dom_i_ocn(domain_p), dom_j_ocn(domain_p)) * deg2rad
  coords_l(3) = REAL(dom_k_ocn(domain_p))
  
END SUBROUTINE init_dim_l_pdaf_ocn

! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE init_dim_l_pdaf_atm(step, domain_p, dim_l)

  USE mod_init_dim_obs_f_pdaf, ONLY: obs_pln_atm
  USE mod_ada_read_obs_pdaf, ONLY: data_in_period
  USE mod_ada_remap_pdaf,    ONLY: logp
  USE mod_assimilation,      ONLY: local_range_atm 
  USE mod_model,             ONLY: local_avgpln_atm, global_obs_lon_atm, global_obs_lat_atm
  USE mod_model, ONLY: isc_atm, iec_atm, jsc_atm, jec_atm, nk_atm
  USE mod_model, ONLY: local_lat_atm, local_lon_atm, dim_state_atm, dim_state_p_atm

  IMPLICIT NONE

  INCLUDE 'mpif.h'

  ! !ARGUMENTS:
  INTEGER, INTENT(in)  :: step     ! Current time step
  INTEGER, INTENT(in)  :: domain_p ! Current local analysis domain
  INTEGER, INTENT(out) :: dim_l    ! Local state dimension

  INTEGER, ALLOCATABLE :: r_points(:)
  REAL, ALLOCATABLE :: r_distance(:)
  INTEGER :: n, kcnt, k, ci ,cj, ck
  REAL :: vertp_range

  dim_l = 1
  
  IF ( domain_p .LE. (iec_atm-isc_atm+1) ) THEN
    ci = domain_p+isc_atm-1; cj = jsc_atm; ck = 1
  ELSE IF ( domain_p .GT. (iec_atm-isc_atm+1) .AND. domain_p .LE. (iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1) ) THEN
    ck = 1
    IF ( MOD(domain_p, (iec_atm-isc_atm+1)) .EQ. 0 ) THEN
      cj = (domain_p / (iec_atm-isc_atm+1)) + jsc_atm - 1
      ci = iec_atm
    ELSE
      cj = ((domain_p / (iec_atm-isc_atm+1)) + 1) + jsc_atm - 1
      ci = (MOD(domain_p, (iec_atm-isc_atm+1))) + isc_atm - 1
    END IF
  ELSE 
    IF ( MOD(domain_p, ((iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1))) .EQ. 0 ) THEN
      ck = domain_p / ((iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1))
      cj = jec_atm
      ci = iec_atm
    ELSE
      ck = (domain_p / ((iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1))) + 1 
      IF ( MOD( MOD(domain_p, (iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1)), (iec_atm-isc_atm+1)) .EQ. 0 ) THEN
        cj = (MOD(domain_p, ((iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1))) / (iec_atm-isc_atm+1)) + jsc_atm - 1
        ci = iec_atm
      ELSE
        cj = ((MOD(domain_p, (iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1)) / (iec_atm-isc_atm+1)) + 1) + jsc_atm - 1
        ci = (MOD( MOD(domain_p, ((iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1))), (iec_atm-isc_atm+1))) + isc_atm - 1
      END IF
    END IF
  END IF

!  print*,'hcjung1',domain_p, (iec_atm-isc_atm+1), (jec_atm-jsc_atm+1), nk_atm
!  print*,'hcjung2',isc_atm, iec_atm, jsc_atm, jec_atm
!  print*,'hcjung3', ci, cj, ck

  r_num_atm = 0
  IF ( data_in_period ) THEN

    IF ( domain_p .EQ. 1 ) THEN
      CALL kd_init(root, global_obs_lon_atm(:)*(180.0/3.141592653589), global_obs_lat_atm(:)*(180.0/3.141592653589)) !obs!RAD_to_DEG
      DEALLOCATE(global_obs_lon_atm, global_obs_lat_atm)
    END IF

    IF ( ALLOCATED(kda) ) DEALLOCATE(kda)
    ALLOCATE(kda(domain_p:domain_p))
    ALLOCATE(r_points((dim_state_atm/nk_atm)*SIZE(logp))) ! == dim_obs_f
    ALLOCATE(r_distance((dim_state_atm/nk_atm)*SIZE(logp))) ! == dim_obs_f
 
    CALL kd_search_radius(root, local_lon_atm(ci,cj)*(180.0/3.141592653589), & !RAD_to_DEG
                          local_lat_atm(ci,cj)*(180.0/3.141592653589), &       !RAD_to_DEG
                          local_range_atm, r_points, r_distance, r_num_atm)

    IF ( r_num_atm .NE. 0 ) THEN
      ALLOCATE(kda(domain_p)%r_distance_atm(r_num_atm)); kda(domain_p)%r_distance_atm=0.0
      ALLOCATE(kda(domain_p)%r_points_atm(r_num_atm)); kda(domain_p)%r_points_atm=0.0
   
      IF ( ck .EQ. nk_atm ) THEN
        vertp_range = (local_avgpln_atm(ci,cj,ck)-local_avgpln_atm(ci,cj,ck-1)) / 2.0
      ELSE
        vertp_range = (local_avgpln_atm(ci,cj,ck+1)-local_avgpln_atm(ci,cj,ck)) / 2.0
      END IF


      kcnt = 0
      DO n = 1, r_num_atm
!        IF ( ck .EQ. 1) THE
!          IF ( obs_pln_atm(r_points(n)) .LT. local_avgpln_atm(ci,cj,ck+1) .AND. &
!               obs_pln_atm(r_points(n)) .GT. local_avgpln_atm(ci,cj,ck)-(local_avgpln_atm(ci,cj,ck+1)-local_avgpln_atm(ci,cj,ck)) ) THEN
!               obs_pln_atm(r_points(n)) .GT. local_avgpln_atm(ci,cj,ck) ) THEN
          IF ( obs_pln_atm(r_points(n)) .LT. local_avgpln_atm(ci,cj,ck) + vertp_range .AND. &
               obs_pln_atm(r_points(n)) .GT. local_avgpln_atm(ci,cj,ck) - vertp_range ) THEN
            kcnt = kcnt + 1
            kda(domain_p)%r_points_atm(kcnt) = r_points(n)
            kda(domain_p)%r_distance_atm(kcnt) = r_distance(n)
          END IF
!        ELSE IF ( ck .EQ. nk_atm ) THEN
!          IF ( obs_pln_atm(r_points(n)) .GT. local_avgpln_atm(ci,cj,ck-1) .AND. &
!               obs_pln_atm(r_points(n)) .LT. local_avgpln_atm(ci,cj,ck)+(local_avgpln_atm(ci,cj,ck)-local_avgpln_atm(ci,cj,ck-1)) ) THEN
!               obs_pln_atm(r_points(n)) .LT. local_avgpln_atm(ci,cj,ck) ) THEN
!            kcnt = kcnt + 1
!            kda(domain_p)%r_points_atm(kcnt) = r_points(n)
!            kda(domain_p)%r_distance_atm(kcnt) = r_distance(n)
!          END IF
!        ELSE
!          IF ( obs_pln_atm(r_points(n)) .GT. local_avgpln_atm(ci,cj,ck-1) .AND. &
!               obs_pln_atm(r_points(n)) .LT. local_avgpln_atm(ci,cj,ck+1) ) THEN
!            kcnt = kcnt + 1
!            kda(domain_p)%r_points_atm(kcnt) = r_points(n)
!            kda(domain_p)%r_distance_atm(kcnt) = r_distance(n)
!          END IF
!        END IF
      END DO
      r_num_atm=kcnt
    ENDIF

    IF ( domain_p .EQ. dim_state_p_atm ) THEN
      CALL kd_free(root)
      DEALLOCATE(obs_pln_atm, local_avgpln_atm)
    END IF

    DEALLOCATE(r_points, r_distance)

  END IF

END SUBROUTINE init_dim_l_pdaf_atm
#endif

END MODULE mod_init_dim_l_pdaf
