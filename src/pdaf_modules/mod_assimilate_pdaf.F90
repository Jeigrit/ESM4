MODULE mod_assimilate_pdaf

IMPLICIT NONE
SAVE

CONTAINS
!$Id: assimilate_pdaf.F90 2136 2019-11-22 18:56:35Z lnerger $
!BOP
!
! !ROUTINE: assimilate_pdaf - Routine to control perform analysis step
!
! !INTERFACE:
SUBROUTINE assimilate_pdaf_ocn(istep)
! !DESCRIPTION:
! This routine is called during the model integrations at each time 
! step. It check whether the forecast phase is completed. If so, 
! PDAF_put_state_X is called to perform the analysis step.
!
! !REVISION HISTORY:
! 2017-07 - Lars Nerger - Initial code for AWI-CM
! Later revisions - see svn log
!
! !USES:
  USE mod_parallel, &     ! Parallelization variables
       ONLY: mype_model_ocn, task_id_ocn
!  USE mod_assimilation, &        ! Variables for assimilation
!       ONLY: filtertype_ocn, assim_var_flag, num_3dvar_ocn
  USE mod_assimilation, ONLY: filtertype_ocn  ! wjj: modified (2026-10-15), hcjung extra PDAF args (assim_var_flag, num_3dvar_ocn) removed: unmodified PDAF V3.1.3 PDAF3_assimilate has no such args (decision: library unmodified)
  USE mod_collect_state_pdaf, ONLY: collect_state_pdaf_ocn
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_ocn
  USE mod_prepoststep_ens_pdaf, ONLY: prepoststep_ens_pdaf_ocn
!  USE mod_init_n_domains_pdaf, ONLY: init_n_domains_pdaf_ocn, hor_cnt_ocn
  USE mod_init_n_domains_pdaf, ONLY: init_n_domains_pdaf_ocn  ! wjj: modified (2026-10-15), hor_cnt_ocn unused here
! wjj: masked (2026-10-15), classic PDAF-1 obs/local callbacks replaced by PDAF-OMI (decision 1)
!  USE mod_init_dim_obs_f_pdaf, ONLY: init_dim_obs_f_pdaf_ocn
!  USE mod_obs_op_f_pdaf,        ONLY: obs_op_f_pdaf_ocn
!  USE mod_init_obs_f_pdaf,     ONLY: init_obs_f_pdaf_ocn
!  USE mod_init_obsvar_pdaf,    ONLY: init_obsvar_pdaf_ocn
!  USE mod_init_obsvar_l_pdaf,  ONLY: init_obsvar_l_pdaf_ocn
  USE mod_init_dim_l_pdaf,    ONLY: init_dim_l_pdaf_ocn
!  USE mod_init_dim_obs_l_pdaf, ONLY: init_dim_obs_l_pdaf_ocn
!  USE mod_g2l_state_pdaf, ONLY: g2l_state_pdaf_ocn
!  USE mod_l2g_state_pdaf, ONLY: l2g_state_pdaf_ocn
!  USE mod_g2l_obs_pdaf, ONLY: g2l_obs_pdaf_ocn
!  USE mod_init_obs_l_pdaf, ONLY: init_obs_l_pdaf_ocn
!  USE mod_prodrinva_l_pdaf, ONLY: prodRinvA_l_pdaf_ocn
  USE mod_next_observation_pdaf, ONLY: next_observation_pdaf_ocn
! wjj: masked (2026-10-15), hcjung extra PDAF arg dim_state_p removed: not an argument of unmodified PDAF V3.1.3; state length set via PDAF_init/PDAF_reset_dim_p
!  USE mod_model, ONLY: dim_state_p_ocn, dim_state_p_bio_ocn
  USE PDAF, ONLY: PDAF3_assimilate, PDAF_abort  ! wjj: added (2026-10-15)
  USE mod_callback_obs_pdafomi, ONLY: init_dim_obs_pdafomi_ocn, obs_op_pdafomi_ocn, init_dim_obs_l_pdafomi_ocn  ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !CALLING SEQUENCE:
! Called by: step
! CAlls: PDAF_assimilate_X
!EOP

  INTEGER, INTENT(in) :: istep

! Local variables
  INTEGER :: status_pdaf      ! PDAF status flag


  ! External subroutines
!  EXTERNAL :: collect_state_pdaf, &    ! Routine to collect a state vector from model fields
!       distribute_state_pdaf, &        ! Routine to distribute a state vector to model fields
!       next_observation_pdaf, &        ! Provide time step, model time, &
!       init_obsvar_pdaf, &             ! Initialize mean observation error variance
!       prepoststep_pdaf                ! User supplied pre/poststep routine
!  EXTERNAL :: init_n_domains_pdaf, &   ! Provide number of local analysis domains
!       init_dim_l_pdaf, &              ! Initialize state dimension for local ana. domain
!       init_dim_obs_l_pdaf,&           ! Initialize dim. of obs. vector for local ana. domain
!       g2l_state_pdaf, &               ! Get state on local ana. domain from global state
!       l2g_state_pdaf, &               ! Init global state from state on local analysis domain
!       g2l_obs_pdaf, &                 ! Restrict a global obs. vector to local analysis domain
!       init_obs_l_pdaf, &              ! Provide vector of measurements for local ana. domain
!       prodRinvA_l_pdaf, &             ! Provide product R^-1 A for some local matrix A
!       init_obsvar_l_pdaf, &           ! Initialize local mean observation error variance
!       init_obs_f_pdaf, &              ! Provide full vector of measurements for PE-local domain
!       obs_op_f_pdaf, &                ! Obs. operator for full obs. vector for PE-local domain
!       init_dim_obs_f_pdaf             ! Get dimension of full obs. vector for PE-local domain


! *********************************
! *** Call assimilation routine ***
! *********************************

  if(mype_model_ocn==0 .and. task_id_ocn==1) write (*,'(a,i1.1,a,i,a,i)') &
       'MOM6-PDAF ',task_id_ocn,' ',mype_model_ocn,' assimilate_pdaf, step', istep

  IF (filtertype_ocn == 7) THEN
! wjj: masked (2026-10-15), hcjung modifications removed, reasons:
!   (1) extra args (assim_var_flag, num_3dvar_ocn, dim_state_p): unmodified PDAF V3.1.3 has no such args;
!       analysis timing moved to MOM.F90 MOD(nstep_ocn,delt_obs_ocn) condition (B-2)
!   (2) bio branch (assim_var_flag 3): bio DA excluded (decision 2026-10-15)
!   (3) classic PDAF_assimilate_lestkf -> PDAF3_assimilate (OMI, decision 1);
!       variable selection (B plan) via assim_var_flag in callback_obs
!    IF ( assim_var_flag .EQ. 1 .OR. assim_var_flag .EQ. 2 ) THEN !!temp/salt
!      CALL PDAF_assimilate_lestkf(collect_state_pdaf_ocn, distribute_state_pdaf_ocn, init_dim_obs_f_pdaf_ocn, &
!                                  obs_op_f_pdaf_ocn, init_obs_f_pdaf_ocn, init_obs_l_pdaf_ocn, &
!                                  prepoststep_ens_pdaf_ocn, &
!                                  prodRinvA_l_pdaf_ocn, init_n_domains_pdaf_ocn, init_dim_l_pdaf_ocn, &
!                                  init_dim_obs_l_pdaf_ocn, g2l_state_pdaf_ocn, l2g_state_pdaf_ocn, &
!                                  g2l_obs_pdaf_ocn, init_obsvar_pdaf_ocn, init_obsvar_l_pdaf_ocn, &
!                                  next_observation_pdaf_ocn, status_pdaf, assim_var_flag, num_3dvar_ocn, dim_state_p_ocn)
!  !                                next_observation_pdaf_ocn, status_pdaf, assim_var_flag, 2) !!chl test
!    ELSE IF ( assim_var_flag .EQ. 3 ) THEN !chl -> biovar
!      CALL PDAF_assimilate_lestkf(collect_state_pdaf_ocn, distribute_state_pdaf_ocn, init_dim_obs_f_pdaf_ocn, &
!                                  obs_op_f_pdaf_ocn, init_obs_f_pdaf_ocn, init_obs_l_pdaf_ocn, &
!                                  prepoststep_ens_pdaf_ocn, &
!                                  prodRinvA_l_pdaf_ocn, init_n_domains_pdaf_ocn, init_dim_l_pdaf_ocn, &
!                                  init_dim_obs_l_pdaf_ocn, g2l_state_pdaf_ocn, l2g_state_pdaf_ocn, &
!                                  g2l_obs_pdaf_ocn, init_obsvar_pdaf_ocn, init_obsvar_l_pdaf_ocn, &
!                                  next_observation_pdaf_ocn, status_pdaf, assim_var_flag, num_3dvar_ocn, dim_state_p_bio_ocn)
!  !                                next_observation_pdaf_ocn, status_pdaf, assim_var_flag, 2) !!chl test
!    END IF
    CALL PDAF3_assimilate(collect_state_pdaf_ocn, distribute_state_pdaf_ocn, &              ! wjj: added (2026-10-15)
         init_dim_obs_pdafomi_ocn, obs_op_pdafomi_ocn, &
         init_n_domains_pdaf_ocn, init_dim_l_pdaf_ocn, init_dim_obs_l_pdafomi_ocn, &
         prepoststep_ens_pdaf_ocn, next_observation_pdaf_ocn, status_pdaf)
  ELSE
    ! No valid filter selected
     status_pdaf = 100
  END IF

  ! Check for errors during execution of PDAF

  IF (status_pdaf /= 0) THEN
     WRITE (*,'(/1x,a6,i3,a43,i4,a1/)') &
          'ERROR ', status_pdaf, &
!          ' in PDAF_put_state - stopping! (PE ', mype_model_ocn,')'
          ' in PDAF3_assimilate - stopping! (PE ', mype_model_ocn,')'  ! wjj: modified (2026-10-15)
!     STOP
     CALL PDAF_abort(1)  ! wjj: modified (2026-10-15), as V3 template
  END IF
END SUBROUTINE assimilate_pdaf_ocn

! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE assimilate_pdaf_atm(istep)

  USE mod_parallel, &     ! Parallelization variables
               ONLY: mype_model_atm, task_id_atm
  USE mod_assimilation, &        ! Variables for assimilation
               ONLY: filtertype_atm, assim_var_flag_atm, num_3dvar_atm
  USE mod_collect_state_pdaf, ONLY: collect_state_pdaf_atm
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_atm
  USE mod_prepoststep_ens_pdaf, ONLY: prepoststep_ens_pdaf_atm
  USE mod_init_n_domains_pdaf, ONLY: init_n_domains_pdaf_atm
  USE mod_init_dim_obs_f_pdaf, ONLY: init_dim_obs_f_pdaf_atm
  USE mod_obs_op_f_pdaf,        ONLY: obs_op_f_pdaf_atm
  USE mod_init_obs_f_pdaf,     ONLY: init_obs_f_pdaf_atm
  USE mod_init_obsvar_pdaf,    ONLY: init_obsvar_pdaf_atm
  USE mod_init_obsvar_l_pdaf,  ONLY: init_obsvar_l_pdaf_atm
  USE mod_init_dim_l_pdaf,    ONLY: init_dim_l_pdaf_atm
  USE mod_init_dim_obs_l_pdaf, ONLY: init_dim_obs_l_pdaf_atm
  USE mod_g2l_state_pdaf, ONLY: g2l_state_pdaf_atm
  USE mod_l2g_state_pdaf, ONLY: l2g_state_pdaf_atm
  USE mod_g2l_obs_pdaf, ONLY: g2l_obs_pdaf_atm
  USE mod_init_obs_l_pdaf, ONLY: init_obs_l_pdaf_atm
  USE mod_prodrinva_l_pdaf, ONLY: prodRinvA_l_pdaf_atm
  USE mod_next_observation_pdaf, ONLY: next_observation_pdaf_atm
  USE mod_model, ONLY: dim_state_p_atm

  IMPLICIT NONE

  ! !CALLING SEQUENCE:
  ! Called by: step
  ! CAlls: PDAF_assimilate_X
  !EOP

  INTEGER, INTENT(in) :: istep

  ! Local variables
  INTEGER :: status_pdaf      ! PDAF status flag

! *********************************
! *** Call assimilation routine ***
! *********************************

  if(mype_model_atm==0 .and. task_id_atm==1) write (*,'(a,i1.1,a,i,a,i)') &
         'AM4.0-PDAF ',task_id_atm,' ',mype_model_atm,' assimilate_pdaf, step', istep

  IF (filtertype_atm == 7) THEN
    CALL PDAF_assimilate_lestkf(collect_state_pdaf_atm, distribute_state_pdaf_atm, init_dim_obs_f_pdaf_atm, &
                                obs_op_f_pdaf_atm, init_obs_f_pdaf_atm, init_obs_l_pdaf_atm, &
                                prepoststep_ens_pdaf_atm, &
                                prodRinvA_l_pdaf_atm, init_n_domains_pdaf_atm, init_dim_l_pdaf_atm, &
                                init_dim_obs_l_pdaf_atm, g2l_state_pdaf_atm, l2g_state_pdaf_atm, &
                                g2l_obs_pdaf_atm, init_obsvar_pdaf_atm, init_obsvar_l_pdaf_atm, &
                                next_observation_pdaf_atm, status_pdaf, assim_var_flag_atm, num_3dvar_atm, dim_state_p_atm)
!                                next_observation_pdaf_atm, status_pdaf, assim_var_flag_atm, num_3dvar_atm)
  ELSE
    ! No valid filter selected
      status_pdaf = 100
  END IF

  ! Check for errors during execution of PDAF

  IF (status_pdaf /= 0) THEN
    WRITE (*,'(/1x,a6,i3,a43,i4,a1/)') &
                'ERROR ', status_pdaf, &
                ' in PDAF_put_state - stopping! (PE ', mype_model_atm,')'
    STOP
  END IF

END SUBROUTINE assimilate_pdaf_atm
#endif

END MODULE mod_assimilate_pdaf
