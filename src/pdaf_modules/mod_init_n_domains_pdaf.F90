MODULE mod_init_n_domains_pdaf

IMPLICIT NONE
SAVE

INTEGER :: hor_cnt_ocn, hor_cnt_atm
!INTEGER, ALLOCATABLE, DIMENSION(:) ::  local_state_veclength_ocn
INTEGER, ALLOCATABLE, DIMENSION(:) :: dom_i_ocn, dom_j_ocn, dom_k_ocn  ! wjj: added (2026-10-15), domain -> (i,j,k) table for init_dim_l (OMI coords_l, radius by layer)

CONTAINS

!$Id: init_n_domains_pdaf.F90 2136 2019-11-22 18:56:35Z lnerger $
!BOP
!
! !ROUTINE: init_n_domains_pdaf --- Set number of local analysis domains
!
! !INTERFACE:
SUBROUTINE init_n_domains_pdaf_ocn(step, n_domains_p)
! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: LSEIK/LETKF/LESTKF
!
! The routine is called in PDAF\_X\_update 
! at the beginning of the analysis step before 
! the loop through all local analysis domains. 
! It has to set the number of local analysis 
! domains for the PE-local domain.
!
! The routine is called by all filter processes.
!
! !REVISION HISTORY:
! 2017-07 - Lars Nerger - Initial code for AWI-CM
! Later revisions - see svn log
!
! !USES:
!  USE mod_parallel_pdaf, &
!       ONLY: mype_world
!  USE g_parfe, &
!       ONLY: mydim_nod2d
  USE mod_model, ONLY: isc_ocn, iec_ocn, jsc_ocn, jec_ocn, nk_ocn
  USE mod_parallel, ONLY: mype_model_ocn
  USE mod_assimilation, ONLY: assim_var_flag
  USE mod_model, ONLY: local_mask_ocn, ieg_ocn, jeg_ocn
  USE mod_model, ONLY: dim_state_p_ocn   ! wjj: added (2026-10-15), check 1 (domain count vs PE-local state dimension)
  USE PDAF, ONLY: PDAF_abort             ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in)  :: step        ! Current time step
  INTEGER, INTENT(out) :: n_domains_p ! PE-local number of analysis domains

! LOCAL VARIABLES
  INTEGER :: i, j, k, vert_cnt
  INTEGER :: n   ! wjj: added (2026-10-15), table counter

! !CALLING SEQUENCE:
! Called by: PDAF_lseik_update   (as U_init_n_domains)
! Called by: PDAF_lestkf_update  (as U_init_n_domains)
! Called by: PDAF_letkf_update   (as U_init_n_domains)
!EOP

! ************************************
! *** Initialize number of domains ***
! ************************************

!  hor_cnt_ocn = 0
!  DO j = jsc_ocn, jec_ocn
!  DO i = isc_ocn, iec_ocn
!    IF ( local_mask_ocn(i,j) .EQ. 1.0 ) THEN
!        hor_cnt_ocn = hor_cnt_ocn + 1
!    END IF
!  END DO
!  END DO
!
!  IF ( assim_var_flag .NE. 3 ) THEN !temp/salt
!    hor_cnt_ocn = hor_cnt_ocn * nk_ocn
!    IF ( hor_cnt_ocn .EQ. 0 ) THEN
!      n_domains_p = 1
!    ELSE
!      n_domains_p = hor_cnt_ocn
!    END IF
!  ELSE IF ( assim_var_flag .EQ. 3 ) THEN !bio
!    IF ( hor_cnt_ocn .EQ. 0 ) THEN
!      n_domains_p = 1
!    ELSE
!      n_domains_p = hor_cnt_ocn
!    END IF
!  END IF
! wjj: modified (2026-10-15), domains counted in the same order (k -> j -> i) and with the same mask as the
!      MOM.F90 SLOT-4 state loop (mask3dTL(:,:,k) = mask2dT for all k), and a domain -> (i,j,k) table is stored.
!      Built once (mask/grid assumed fixed during the run). Bio branch (assim_var_flag 3) removed: biology DA
!      excluded (decision); presumed hcjung (no marker).
  IF ( .NOT. ALLOCATED(dom_i_ocn) ) THEN
    hor_cnt_ocn = 0
    DO k = 1, nk_ocn
    DO j = jsc_ocn, jec_ocn
    DO i = isc_ocn, iec_ocn
      IF ( local_mask_ocn(i,j) .EQ. 1.0 ) hor_cnt_ocn = hor_cnt_ocn + 1
    END DO
    END DO
    END DO
    ALLOCATE(dom_i_ocn(hor_cnt_ocn), dom_j_ocn(hor_cnt_ocn), dom_k_ocn(hor_cnt_ocn))
    n = 0
    DO k = 1, nk_ocn
    DO j = jsc_ocn, jec_ocn
    DO i = isc_ocn, iec_ocn
      IF ( local_mask_ocn(i,j) .EQ. 1.0 ) THEN
        n = n + 1
        dom_i_ocn(n) = i; dom_j_ocn(n) = j; dom_k_ocn(n) = k
      END IF
    END DO
    END DO
    END DO
  END IF
! wjj: added (2026-10-15), check 1: domain count must equal PE-local state dimension (count only, positions not checked)
!  IF ( hor_cnt_ocn .NE. dim_state_p_ocn ) THEN
  ! wjj: modified (2026-10-15), PE without ocean points allowed (decision 2026-10-16): MOM.F90 sets dim_state_p_ocn=4
  !   for such a PE (6 land-only blocks in the 8x9 layout, ocean_mask.nc count); one dummy domain below
  IF ( hor_cnt_ocn .NE. dim_state_p_ocn .AND. .NOT. (hor_cnt_ocn .EQ. 0 .AND. dim_state_p_ocn .EQ. 4) ) THEN
    WRITE (*,*) 'ERROR init_n_domains_pdaf_ocn: domains', hor_cnt_ocn, ' /= dim_state_p_ocn', dim_state_p_ocn, &
                ' mype_model', mype_model_ocn
    CALL PDAF_abort(1)
  END IF
  IF ( hor_cnt_ocn .EQ. 0 ) THEN   ! wjj: 4.1 behavior kept, one dummy domain on a PE without ocean points
    n_domains_p = 1
  ELSE
    n_domains_p = hor_cnt_ocn
  END IF

END SUBROUTINE init_n_domains_pdaf_ocn

! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE init_n_domains_pdaf_atm(step, n_domains_p)
  USE mod_model, ONLY: isc_atm, iec_atm, jsc_atm, jec_atm, nk_atm
  USE mod_parallel, ONLY: mype_model_atm

  USE mod_model, ONLY: ieg_atm, jeg_atm

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in)  :: step        ! Current time step
  INTEGER, INTENT(out) :: n_domains_p ! PE-local number of analysis domains

! LOCAL VARIABLES
  INTEGER :: i, j, k, vert_cnt

! !CALLING SEQUENCE:
! Called by: PDAF_lseik_update   (as U_init_n_domains)
! Called by: PDAF_lestkf_update  (as U_init_n_domains)
! Called by: PDAF_letkf_update   (as U_init_n_domains)
!EOP

! ************************************
! *** Initialize number of domains ***
! ************************************

  hor_cnt_atm = (iec_atm-isc_atm+1)*(jec_atm-jsc_atm+1)*nk_atm
  n_domains_p = hor_cnt_atm

END SUBROUTINE init_n_domains_pdaf_atm
#endif

END MODULE mod_init_n_domains_pdaf
