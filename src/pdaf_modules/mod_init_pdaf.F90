!$Id: init_pdaf.F90 215 2019-07-14 09:17:54Z lnerger $
!BOP
!
! !ROUTINE: init_pdaf - Routine to prepare and call initialization of PDAF
!
! !INTERFACE:
MODULE mod_init_pdaf

  IMPLICIT NONE
  SAVE

  CONTAINS

SUBROUTINE init_pdaf_ocn()

! !DESCRIPTION:
! This routine collects the initialization of variables for PDAF.
! In addition, the initialization routine PDAF_init is called
! such that the internal initialization of PDAF is performed.
!
! !REVISION HISTORY:
! 2008-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  USE mod_model, &        ! Model variables
       ONLY: dim_state_ocn, dim_state_p_ocn, step_null_ocn
!  USE mod_parallel, &     ! Parallelization variables
!       ONLY: mype_model_ocn, n_modeltasks_ocn, task_id_ocn, &
!             COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, filterpe_ocn, &
!             ncpus_ocn, ncpus_ocn, MPIerr
  USE mod_parallel, ONLY: mype_model_ocn, n_modeltasks_ocn, task_id_ocn  ! wjj: modified (2026-10-15), communicators set by PDAF3_init_parallel (decision 1); ncpus_ocn not set in 4.5
!  USE mpp_mod, ONLY: pe, mpp_comm_private
!  USE mpp_mod, ONLY: pe  ! wjj: modified (2026-10-15), mpp_comm_private unused
  USE mpp_mod, ONLY: mpp_pe  ! wjj: modified (2026-10-15), ESM4.5 FMS mpp_mod does not make 'pe' public (build error #6580)

  USE mod_assimilation, & ! Variables for assimilation
       ONLY: num_3dvar_ocn, screen_ocn, filtertype_ocn, subtype_ocn, dim_ens_ocn, delt_obs_ocn, obs_depth_limit, &
       rms_obs_sst_ocn, rms_obs_subt_ocn, rms_obs_salt_ocn, incremental_ocn, covartype_ocn, type_forget_ocn, forget_ocn, &
       epsilon_ocn, rank_analysis_enkf_ocn, locweight_ocn, local_range_sst_ocn, local_range_subt_ocn, local_range_salt_ocn, & 
       srange_sst_ocn, srange_subt_ocn, srange_salt_ocn, int_rediag_ocn, type_trans_ocn, type_sqrt_ocn, &
       dim_lag_ocn, twin_experiment_ocn, observe_ens_ocn, &
       pf_res_type_ocn, pf_noise_type_ocn, pf_noise_amp_ocn, &
       max_profiles_ocn, time_window_oisst, time_window_prof, time_window_bio, &
       assim_start_lat, assim_end_lat, eofcovar_num_ocn, period_increment, local_range_chl_ocn, srange_chl_ocn, rms_obs_chl_ocn, &
       assim_biovar_num, nk_bio_ocn, nk_chl_ocn, bio_var, assim_min_chl
  USE mod_assimilation, ONLY: diag_print_ocn   ! wjj: added (2026-10-26), diagnostic-print switch (namelist PDAF_ocn_info)
  USE mod_assimilation, ONLY: vert_range_ocn   ! wjj: added (2026-11-03), vertical cut-off radius in layers (namelist PDAF_ocn_info)
  USE mod_assimilation, ONLY: check_pdaf_ocn_nml   ! wjj: added (2026-11-15), required-entry check after the namelist read
  ! wjj: added (2026-12-02), common layer grid switch (online only, mod_commonlayer_pdaf), required entry: 0 off, 1 on
  USE mod_commonlayer_pdaf, ONLY: common_layer_ocn
! wjj: masked (2026-10-15), info printout module, port later
!  USE mod_init_pdaf_info, ONLY: init_pdaf_info_ocn
  USE mod_init_seik_pdaf, ONLY: init_seik_pdaf_ocn
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_ocn
  USE mod_next_observation_pdaf, ONLY: next_observation_pdaf_ocn
  USE mod_prepoststep_ens_pdaf,  ONLY: prepoststep_ens_pdaf_ocn
  USE PDAF, ONLY: PDAF3_init, PDAF_set_iparam, PDAF_init_forecast, PDAF_abort  ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !CALLING SEQUENCE:
! Called by: main
! Calls: init_pdaf_parse
! Calls: init_pdaf_info
! Calls: PDAF_init
!EOP

! Local variables
  INTEGER :: filter_param_i(7) ! Integer parameter array for filter
  REAL    :: filter_param_r(2) ! Real parameter array for filter
  INTEGER :: status_pdaf       ! PDAF status flag
  INTEGER :: doexit, steps
  REAL :: timenow
  INTEGER :: pe  ! wjj: added (2026-10-15), local copy of mpp_pe() for messages

  ! External subroutines
!  EXTERNAL :: init_seik_pdaf  ! SEIK ensemble initialization
!  EXTERNAL :: init_seek_pdaf  ! SEEK EOF initialization
!  EXTERNAL :: init_enkf_pdaf_ocn  ! EnKF ensemble initialization
  

! ***************************
! ***   Initialize PDAF   ***
! ***************************

  NAMELIST /assim_bio_var_num/ assim_biovar_num

  NAMELIST /assim_bio_var/ bio_var

  NAMELIST /PDAF_ocn_info/  eofcovar_num_ocn, max_profiles_ocn, time_window_oisst, time_window_prof, time_window_bio, &
                            assim_start_lat, assim_end_lat, obs_depth_limit, &
                            screen_ocn, period_increment, filtertype_ocn, subtype_ocn, dim_ens_ocn, delt_obs_ocn, &
                            rms_obs_sst_ocn, rms_obs_subt_ocn, rms_obs_salt_ocn, incremental_ocn, &
                            covartype_ocn, type_forget_ocn, forget_ocn, &
                            epsilon_ocn, rank_analysis_enkf_ocn, locweight_ocn, local_range_sst_ocn, local_range_subt_ocn,&
                            local_range_salt_ocn, srange_sst_ocn, srange_subt_ocn, srange_salt_ocn, &
                            int_rediag_ocn, type_trans_ocn, type_sqrt_ocn, &
                            dim_lag_ocn, twin_experiment_ocn, observe_ens_ocn, &
                            pf_res_type_ocn, pf_noise_type_ocn, pf_noise_amp_ocn, &
                            local_range_chl_ocn, srange_chl_ocn, rms_obs_chl_ocn, nk_bio_ocn, nk_chl_ocn, assim_min_chl, &
!                            diag_print_ocn   ! wjj: added (2026-10-26), optional (default .FALSE.)
                            diag_print_ocn, & ! wjj: added (2026-10-26), optional (default .FALSE.)
!                            vert_range_ocn    ! wjj: added (2026-11-03), optional (default 1.0 = former fixed rule)
                            vert_range_ocn, & ! wjj: added (2026-11-03), optional (default 1.0 = former fixed rule)
                            common_layer_ocn  ! wjj: added (2026-12-02), required, 0 = former rule, 1 = common layer grid + TW
  pe = mpp_pe()  ! wjj: added (2026-10-15)
  OPEN(77,FILE='pdaf_ocn.nml')
! wjj: masked (2026-10-15), presumed hcjung bio addition (assim_bio_var_num, assim_bio_var) removed: bio DA excluded (decision 2026-10-15)
!  READ(77,nml=assim_bio_var_num)
!
!  IF ( num_3dvar_ocn .EQ. 3 ) THEN
!    ALLOCATE(bio_var(assim_biovar_num))
!    READ(77,nml=assim_bio_var)
!  END IF

  READ(77,nml=PDAF_ocn_info)
  CLOSE(77)
  CALL check_pdaf_ocn_nml()   ! wjj: added (2026-11-15), stop if a required PDAF_ocn_info entry is missing or invalid
  ! wjj: added (2026-12-02), common_layer_ocn is required (starts at -999) and must be 0 or 1 (online only, so it is
  !      checked here and not in the shared check_pdaf_ocn_nml, which the offline program also calls)
  IF (common_layer_ocn /= 0 .AND. common_layer_ocn /= 1) THEN
     IF (common_layer_ocn == -999) THEN
        WRITE (*,'(a)') 'ERROR pdaf_ocn.nml: common_layer_ocn missing'
     ELSE
        WRITE (*,'(a,i8)') 'ERROR pdaf_ocn.nml: common_layer_ocn must be 0 or 1, got', common_layer_ocn
     END IF
     CALL PDAF_abort(1)
  END IF

!  IF (pe == ncpus_ocn) THEN
  IF (mype_model_ocn == 0 .AND. task_id_ocn == 1) THEN  ! wjj: modified (2026-10-15), ncpus_ocn not set in 4.5
     WRITE (*,'(/1x,a)') 'INITIALIZE PDAF'
     WRITE (*,'(1x,a,f8.3)') 'PDAF-OCN vert_range_ocn (layers, |k - x| < value):', vert_range_ocn  ! wjj: added (2026-11-03)
     WRITE (*,'(1x,a,i2)') 'PDAF-OCN common_layer_ocn (1 = common layer grid + TW write-back):', common_layer_ocn  ! wjj: added (2026-12-02)
  END IF

  IF (dim_ens_ocn .NE. n_modeltasks_ocn ) THEN
      WRITE (*,'(/1x,a6,a43,i4,a1/)') &
             'ERROR ensemble_num in input.nml =/ dim_ens_ocn in pdaf_ocn.nml ', &
             ' in initialization of PDAF - stopping! (PE ', pe,')'
!      STOP
      CALL PDAF_abort(1)  ! wjj: modified (2026-10-15), as V3 template
  END IF

! wjj: masked (2026-10-15), info printout module, port later
!  IF (task_id_ocn .EQ. 1 .AND. mype_model_ocn .EQ. 0 ) call init_pdaf_info_ocn()


! *****************************************************
! *** Call PDAF initialization routine on all PEs.  ***
! ***                                               ***
! *** Here, the full selection of filters is        ***
! *** implemented. In a real implementation, one    ***
! *** reduces this to selected filters.             ***
! ***                                               ***
! *** For all filters, first the arrays of integer  ***
! *** and real number parameters are initialized.   ***
! *** Subsequently, PDAF_init is called.            ***
! *****************************************************
! wjj: masked (2026-10-15), whichinit structure replaced (LESTKF only, PDAF3_init) - see below
!  whichinit: IF (filtertype_ocn == 0) THEN
!     ! *** SEEK ***
!     filter_param_i(1) = dim_state_p_ocn ! State dimension
!     filter_param_i(2) = dim_ens_ocn     ! Number of EOFs
!     filter_param_r(1) = forget_ocn      ! Forgetting factor
!     filter_param_r(2) = epsilon_ocn     ! Epsilon for tangent linear forecast
!! Optional parameters; you need to re-set the number of parameters if you use them
!!      filter_param_i(3) = int_rediag  ! Interval to perform rediagonalization
!!      filter_param_i(4) = incremental ! Whether to perform incremental analysis
!
!!     CALL PDAF_init(filtertype_ocn, subtype_ocn, step_null_ocn, & !!temp: have no init_seek_pdaf
!!          filter_param_i, 2, &
!!          filter_param_r, 2, &
!!          COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, &
!!          task_id_ocn, n_modeltasks_ocn, filterpe_ocn, init_seek_pdaf, &
!!          screen_ocn, status_pdaf)
!  ELSEIF (filtertype_ocn == 2) THEN
!     ! *** EnKF ***
!     filter_param_i(1) = dim_state_p_ocn ! State dimension
!     filter_param_i(2) = dim_ens_ocn     ! Size of ensemble
!     filter_param_r(1) = forget_ocn      ! Forgetting factor
!! Optional parameters; you need to re-set the number of parameters if you use them
!      filter_param_i(3) = rank_analysis_enkf_ocn ! Rank of speudo-inverse in analysis
!      filter_param_i(4) = incremental_ocn ! Whether to perform incremental analysis
!      filter_param_i(5) = dim_lag_ocn    ! Whether to perform incremental analysis
!
!!     CALL PDAF_init(filtertype_ocn, subtype_ocn, step_null_ocn, &
!!          filter_param_i, 5, &
!!          filter_param_r, 2, &
!!          COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, &
!!          task_id_ocn, n_modeltasks_ocn, filterpe_ocn, init_enkf_pdaf_ocn, &
!!          screen_ocn, status_pdaf)
!  ELSEIF (filtertype_ocn == 12) THEN
!     ! *** Particle Filter ***
!     filter_param_i(1) = dim_state_p_ocn   ! State dimension
!     filter_param_i(2) = dim_ens_ocn       ! Size of ensemble
!     filter_param_r(1) = pf_noise_amp_ocn  ! Noise amplitude
!! Optional parameters; you need to re-set the number of parameters if you use them
!     filter_param_i(3) = pf_res_type_ocn   ! Resampling type
!     filter_param_i(4) = pf_noise_type_ocn ! Perturbation type
!
!!     CALL PDAF_init(filtertype_ocn, subtype_ocn, step_null_ocn, &
!!          filter_param_i, 4, &
!!          filter_param_r, 1, &
!!          COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, &
!!          task_id_ocn, n_modeltasks_ocn, filterpe_ocn, init_enkf_pdaf_ocn, &
!!          screen_ocn, status_pdaf)
!  ELSEIF (filtertype_ocn == 8) THEN
!     filter_param_i(1) = dim_state_p_ocn ! State dimension
!     filter_param_i(2) = dim_ens_ocn     ! Size of ensemble
!     filter_param_i(3) = rank_analysis_enkf_ocn ! Rank of pseudo-inverse in analysis
!     filter_param_r(1) = forget_ocn      ! Forgetting factor
!!     CALL PDAF_init(filtertype_ocn, subtype_ocn, step_null_ocn, &
!!                    filter_param_i, 3, &
!!                    filter_param_r, 1, &
!!                    COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, &
!!                    task_id_ocn, n_modeltasks_ocn, filterpe_ocn, &
!!                    init_enkf_pdaf_ocn, &
!!                    screen_ocn, status_pdaf)
!  ELSE
!     ! *** All other filters                                    ***
!     ! *** SEIK, LSEIK, ETKF, LETKF, ESTKF, LESTKF, NETF, LNETF ***
!     ! *** and generation of synthetic observations (GENOBS)    ***
!     filter_param_i(1) = dim_state_p_ocn ! State dimension
!     filter_param_i(2) = dim_ens_ocn     ! Size of ensemble
!     filter_param_r(1) = forget_ocn      ! Forgetting factor
!! Optional parameters; you need to re-set the number of parameters if you use them
!     filter_param_i(3) = dim_lag_ocn     ! Size of lag in smoother
!    !!!------
!      filter_param_i(4) = incremental_ocn ! Whether to perform incremental analysis
!      filter_param_i(5) = type_forget_ocn ! Type of forgetting factor
!      filter_param_i(6) = type_trans_ocn  ! Type of ensemble transformation
!      filter_param_i(7) = type_sqrt_ocn   ! Type of transform square-root (SEIK-sub4/ESTKF)
!!      filter_param_i(8) = observe_ens_ocn ! Apply H to ensemble or ensmeble mean for residual (ESTKF/ETKF/SEIK)
!
!     CALL PDAF_init(filtertype_ocn, subtype_ocn, step_null_ocn, &  !!temp: have no init_seik_pdaf
!          filter_param_i, 7, &
!          filter_param_r, 2, &
!          COMM_model_ocn, COMM_filter_ocn, COMM_couple_ocn, &
!          task_id_ocn, n_modeltasks_ocn, filterpe_ocn, init_seik_pdaf_ocn, &
!          screen_ocn, status_pdaf)
!  END IF whichinit
  ! wjj: modified (2026-10-15), LESTKF only; PDAF_init (16 args incl. communicators) -> PDAF3_init (decision 1)
  IF (filtertype_ocn /= 7) THEN
     WRITE (*,*) 'ERROR: only filtertype_ocn=7 (LESTKF) supported in ESM4.5-PDAF, PE ', pe
     CALL PDAF_abort(1)
  END IF
  filter_param_i(1) = dim_state_p_ocn ! State dimension
  filter_param_i(2) = dim_ens_ocn     ! Size of ensemble
  filter_param_r(1) = forget_ocn      ! Forgetting factor
  CALL PDAF3_init(filtertype_ocn, subtype_ocn, step_null_ocn, &
       filter_param_i, 2, filter_param_r, 1, &
       init_seik_pdaf_ocn, screen_ocn, status_pdaf)

! *** Check whether initialization of PDAF was successful ***
  IF (status_pdaf /= 0) THEN
     WRITE (*,'(/1x,a6,i3,a43,i4,a1/)') &
          'ERROR ', status_pdaf, &
          ' in initialization of PDAF - stopping! (PE ', pe,')'
!     CALL abort_parallel()
!     STOP
     CALL PDAF_abort(1)  ! wjj: modified (2026-10-15), as V3 template
  END IF

  ! wjj: added (2026-10-15), additional LESTKF settings (former PDAF_init param_i 5-7); status checked after each call
  CALL PDAF_set_iparam(5, type_forget_ocn, status_pdaf) ! Type of forgetting factor
  IF (status_pdaf /= 0) THEN
     WRITE (*,*) 'ERROR ', status_pdaf, ' in PDAF_set_iparam(5) - stopping! (PE ', pe, ')'
     CALL PDAF_abort(1)
  END IF
  CALL PDAF_set_iparam(6, type_trans_ocn, status_pdaf)  ! Type of ensemble transformation
  IF (status_pdaf /= 0) THEN
     WRITE (*,*) 'ERROR ', status_pdaf, ' in PDAF_set_iparam(6) - stopping! (PE ', pe, ')'
     CALL PDAF_abort(1)
  END IF
  CALL PDAF_set_iparam(7, type_sqrt_ocn, status_pdaf)   ! Type of transform square-root
  IF (status_pdaf /= 0) THEN
     WRITE (*,*) 'ERROR ', status_pdaf, ' in PDAF_set_iparam(7) - stopping! (PE ', pe, ')'
     CALL PDAF_abort(1)
  END IF

  ! ******************************'***
  ! *** Prepare ensemble forecasts ***
  ! ******************************'***
! wjj: masked (2026-10-15), hcjung extra args (assim_var_flag, varnum = 0, 0) removed: unmodified PDAF V3.1.3 has no such args; PDAF_init_forecast is the V3 routine
!  CALL PDAF_get_state(steps, timenow, doexit, next_observation_pdaf_ocn, &
!                      distribute_state_pdaf_ocn, prepoststep_ens_pdaf_ocn, status_pdaf, 0, 0)
  CALL PDAF_init_forecast(next_observation_pdaf_ocn, distribute_state_pdaf_ocn, prepoststep_ens_pdaf_ocn, status_pdaf)  ! wjj: added (2026-10-15)
  IF (status_pdaf /= 0) THEN  ! wjj: added (2026-10-15), status check
     WRITE (*,*) 'ERROR ', status_pdaf, ' in PDAF_init_forecast - stopping! (PE ', pe, ')'
     CALL PDAF_abort(1)
  END IF


! *** Initialize file for synthetic observations
!  IF (filtertype_ocn==11 .and. pe==ncpus_atm) THEN
!     CALL init_file_syn_obs(dim_state_ocn, file_syntobs_ocn, 1)
!  END IF
END SUBROUTINE init_pdaf_ocn


! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE init_pdaf_atm()

  USE mod_model, ONLY: dim_state_atm, dim_state_p_atm, step_null_atm
  USE mod_parallel, &     ! Parallelization variables
     ONLY: mype_model_atm, n_modeltasks_atm, task_id_atm, &
           COMM_model_atm, COMM_filter_atm, COMM_couple_atm, filterpe_atm, &
           ncpus_atm, ncpus_atm
  USE mpp_mod, ONLY: pe
  USE mod_assimilation, & ! Variables for assimilation
     ONLY: screen_atm, filtertype_atm, subtype_atm, dim_ens_atm, delt_obs_atm, &
     rms_obs_temp_atm, rms_obs_u_atm, rms_obs_v_atm, &
     incremental_atm, covartype_atm, type_forget_atm, forget_atm, &
     epsilon_atm, rank_analysis_enkf_atm, locweight_atm, local_range_atm, srange_atm, &
     int_rediag_atm, type_trans_atm, type_sqrt_atm, &
     dim_lag_atm, twin_experiment_atm, observe_ens_atm, &
     pf_res_type_atm, pf_noise_type_atm, pf_noise_amp_atm, &
     bias_obs_temp_atm, bias_obs_u_atm, bias_obs_v_atm, eofcovar_num_atm, &
     time_window_atm, &
     period_increment_atm
  USE mod_init_seik_pdaf, ONLY: init_seik_pdaf_atm
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_atm
  USE mod_next_observation_pdaf, ONLY: next_observation_pdaf_atm
  USE mod_prepoststep_ens_pdaf,  ONLY: prepoststep_ens_pdaf_atm

  IMPLICIT NONE

  ! Local variables
  INTEGER :: filter_param_i(7) ! Integer parameter array for filter
  REAL    :: filter_param_r(2) ! Real parameter array for filter
  INTEGER :: status_pdaf       ! PDAF status flag
  INTEGER :: doexit, steps
  REAL :: timenow

! ***************************
! ***   Initialize PDAF   ***
! ***************************
  NAMELIST /PDAF_atm_info/  screen_atm, filtertype_atm, subtype_atm, dim_ens_atm, delt_obs_atm, &
                            rms_obs_temp_atm, rms_obs_u_atm, rms_obs_v_atm, incremental_atm, period_increment_atm, &
                            covartype_atm, type_forget_atm, forget_atm, &
                            epsilon_atm, rank_analysis_enkf_atm, locweight_atm, local_range_atm, &
                            srange_atm, int_rediag_atm, type_trans_atm, type_sqrt_atm, &
                            dim_lag_atm, twin_experiment_atm, observe_ens_atm, &
                            pf_res_type_atm, pf_noise_type_atm, pf_noise_amp_atm, &
                            bias_obs_temp_atm, bias_obs_u_atm, bias_obs_v_atm, eofcovar_num_atm, &
                            time_window_atm


  OPEN(77,FILE='pdaf_atm.nml')
  READ(77,nml=PDAF_atm_info)
  CLOSE(77)

  IF (pe == ncpus_atm) THEN
    WRITE (*,'(/1x,a)') 'INITIALIZE PDAF'
  END IF

  IF (dim_ens_atm .NE. n_modeltasks_atm ) THEN
    WRITE (*,'(/1x,a6,a43,i4,a1/)') &
             'ERROR ensemble_num in input.nml =/ dim_ens_atm in pdaf_atm.nml ', &
             ' in initialization of PDAF - stopping! (PE ', pe,')'
    STOP
  END IF

!  IF (task_id_atm .EQ. 1 .AND. mype_model_atm .EQ. 0 ) call init_pdaf_info_atm()

  whichinit: IF (filtertype_atm == 7) THEN
    ! *** All other filters                                    ***
    ! *** SEIK, LSEIK, ETKF, LETKF, ESTKF, LESTKF, NETF, LNETF ***
    ! *** and generation of synthetic observations (GENOBS)    ***
    filter_param_i(1) = dim_state_p_atm ! State dimension
    filter_param_i(2) = dim_ens_atm     ! Size of ensemble
    filter_param_r(1) = forget_atm      ! Forgetting factor
    ! Optional parameters; you need to re-set the number of parameters if you use them
    filter_param_i(3) = dim_lag_atm     ! Size of lag in smoother
    !!!------
    filter_param_i(4) = incremental_atm ! Whether to perform incremental analysis
    filter_param_i(5) = type_forget_atm ! Type of forgetting factor
    filter_param_i(6) = type_trans_atm  ! Type of ensemble transformation
    filter_param_i(7) = type_sqrt_atm   ! Type of transform square-root (SEIK-sub4/ESTKF)
    !      filter_param_i(8) = observe_ens_atm ! Apply H to ensemble or ensmeble mean for residual (ESTKF/ETKF/SEIK)

    WRITE(*,'(a,i5,a,i3,a,l2,a,3i12)') 'PRE-PDAF pe=', pe, ' tid=', task_id_atm, &           ! wjj added
      ' filt=', filterpe_atm, ' C(m,f,c)=', COMM_model_atm, COMM_filter_atm, COMM_couple_atm ! wjj added
    CALL FLUSH(6)                                                                            ! wjj added

    CALL PDAF_init(filtertype_atm, subtype_atm, step_null_atm, &  !!temp: have no init_seik_pdaf
                   filter_param_i, 7, &
                   filter_param_r, 2, &
                   COMM_model_atm, COMM_filter_atm, COMM_couple_atm, &
                   task_id_atm, n_modeltasks_atm, filterpe_atm, init_seik_pdaf_atm, &
                   screen_atm, status_pdaf)
  END IF whichinit

! *** Check whether initialization of PDAF was successful ***
  IF (status_pdaf /= 0) THEN
    WRITE (*,'(/1x,a6,i3,a43,i4,a1/)') &
             'ERROR ', status_pdaf, &
             ' in initialization of PDAF - stopping! (PE ', pe,')'
!    CALL abort_parallel()
    STOP
  END IF

  CALL PDAF_get_state(steps, timenow, doexit, next_observation_pdaf_atm, &
                      distribute_state_pdaf_atm, prepoststep_ens_pdaf_atm, status_pdaf,0, 0)

END SUBROUTINE init_pdaf_atm
#endif



END MODULE mod_init_pdaf
