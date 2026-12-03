!> Observation call-back routines for PDAF3_assimilate (ocean)
!!
!! wjj: added (2026-10-15), new file. Replaces the ESM4.1 PDAF-1 call-backs init_dim_obs_f,
!! obs_op_f, init_obs_f, init_obsvar(_l), init_dim_obs_l, g2l_obs, init_obs_l, prodRinvA_l
!! (decision 1: PDAF-OMI). The reading part follows ESM4.1 mod_init_dim_obs_f_pdaf.F90 L90-165
!! (namelist ./pdaf_ocn.nml, time windows, readers); the CHL branch is not ported (bio DA excluded).
!! Order of types = order of the observation vector: OISST, profile T, profile S.
!! Plan B (variable-wise analysis): assim_var_flag 1 -> OISST + profile T, 2 -> profile S.
!! A type is switched off when its file count is 0; then thisobs%doassim = 0 is set explicitly
!! (OMI keeps the previous value otherwise).
!!
MODULE mod_callback_obs_pdafomi

  IMPLICIT NONE
  SAVE
  PRIVATE

  PUBLIC :: init_dim_obs_pdafomi_ocn, obs_op_pdafomi_ocn, init_dim_obs_l_pdafomi_ocn

CONTAINS

!-------------------------------------------------------------------------------
!> Read observations of this analysis and initialize the OMI observation types
!!
  SUBROUTINE init_dim_obs_pdafomi_ocn(step, dim_obs)

    USE time_manager_mod, ONLY: time_type, increment_time, decrement_time, get_date
    USE PDAF, ONLY: PDAF_abort
    USE mod_oda_core_ecda_pdaf, ONLY: open_profile_dataset_pdaf, OPEN_OISST_DATASET_PDAF
    USE mod_oda_types_pdaf, ONLY: TEMP_ID, SALT_ID
    USE mod_model, ONLY: pdaftime_ocn
    USE mod_assimilation, ONLY: Profiles, max_profiles_ocn, time_window_oisst, time_window_prof, &
         totprf_num_ocn, totdata_num_ocn, num_profiles, no_temp, no_salt, bad_point, assim_var_flag
    USE mod_parallel, ONLY: mype_model_ocn
    USE obs_oisst_pdafomi, ONLY: assim_oisst, init_dim_obs_oisst, &
         oisst_first => ip_first, oisst_last => ip_last, oisst_obs => thisobs
    USE obs_prof_t_pdafomi, ONLY: assim_prof_t, init_dim_obs_prof_t, &
         prof_t_first => ip_first, prof_t_last => ip_last, prof_t_obs => thisobs
    USE obs_prof_s_pdafomi, ONLY: assim_prof_s, init_dim_obs_prof_s, &
         prof_s_first => ip_first, prof_s_last => ip_last, prof_s_obs => thisobs

    IMPLICIT NONE

    INTEGER, INTENT(in)  :: step       !< Current time step
    INTEGER, INTENT(out) :: dim_obs    !< Dimension of full observation vector

    TYPE(time_type) :: time_s_o, time_e_o, time_s_p, time_e_p
    INTEGER :: chdate(6), i
    INTEGER :: prffile_num, oisstfile_num, chlfile_num
    INTEGER :: dim_obs_oisst, dim_obs_prof_t, dim_obs_prof_s
    CHARACTER(LEN=240), DIMENSION(:), ALLOCATABLE :: prffiles, oisstfiles, chlfiles

    NAMELIST /obs_num/ prffile_num, oisstfile_num, chlfile_num
    NAMELIST /prf_filelist/ prffiles
    NAMELIST /oisst_filelist/ oisstfiles
    NAMELIST /chl_filelist/ chlfiles

    IF (assim_var_flag /= 1 .AND. assim_var_flag /= 2) THEN
       WRITE (*,'(a,i4)') 'MOM6-PDAF OMI ERROR: assim_var_flag must be 1 (T) or 2 (S), got', assim_var_flag
       CALL PDAF_abort(1)
    END IF

    ! *** File lists (as ESM4.1; chl_filelist is still read to keep the namelist file format) ***
    OPEN(77, FILE="./pdaf_ocn.nml")
    READ(77, NML=obs_num)
    ALLOCATE(prffiles(prffile_num))
    ALLOCATE(oisstfiles(oisstfile_num))
    ALLOCATE(chlfiles(chlfile_num))
    READ(77, NML=prf_filelist)
    READ(77, NML=oisst_filelist)
    READ(77, NML=chl_filelist)
    CLOSE(77)

    ! *** Time windows (as ESM4.1) ***
    time_s_o = decrement_time(pdaftime_ocn, time_window_oisst, 0)
    time_e_o = increment_time(pdaftime_ocn, time_window_oisst, 0)
    time_s_p = decrement_time(pdaftime_ocn, time_window_prof, 0)
    time_e_p = increment_time(pdaftime_ocn, time_window_prof, 0)
    IF (mype_model_ocn == 0) THEN
       CALL get_date(time_s_o, chdate(1), chdate(2), chdate(3), chdate(4), chdate(5), chdate(6))
       PRINT*, 'MOM-PDAF OISST ASSIM: Start time:', chdate
       CALL get_date(time_e_o, chdate(1), chdate(2), chdate(3), chdate(4), chdate(5), chdate(6))
       PRINT*, 'MOM-PDAF OISST ASSIM: END time:', chdate
       CALL get_date(time_s_p, chdate(1), chdate(2), chdate(3), chdate(4), chdate(5), chdate(6))
       PRINT*, 'MOM-PDAF PROFILES ASSIM: Start time:', chdate
       CALL get_date(time_e_p, chdate(1), chdate(2), chdate(3), chdate(4), chdate(5), chdate(6))
       PRINT*, 'MOM-PDAF PROFILES ASSIM: END time:', chdate
    END IF

    ! *** Read observations into Profiles (ESM4.1 readers; PE-extended region only) ***
    IF (ALLOCATED(Profiles)) DEALLOCATE(Profiles)
    ALLOCATE(Profiles(max_profiles_ocn))
    Profiles(:)%accepted = .FALSE.
    totprf_num_ocn = 0
    totdata_num_ocn = 0
    num_profiles = 0; no_temp = 0; no_salt = 0; bad_point = 0

    assim_oisst = .FALSE.;  oisst_first = 1;  oisst_last = 0
    assim_prof_t = .FALSE.; prof_t_first = 1; prof_t_last = 0
    assim_prof_s = .FALSE.; prof_s_first = 1; prof_s_last = 0

    IF (assim_var_flag == 1) THEN
       oisst_first = num_profiles + 1
       DO i = 1, oisstfile_num
          CALL OPEN_OISST_DATASET_PDAF(max_profiles_ocn, TRIM(oisstfiles(i)), time_s_o, time_e_o)
       END DO
       oisst_last = num_profiles
       assim_oisst = (oisstfile_num > 0)

       prof_t_first = num_profiles + 1
       DO i = 1, prffile_num
          CALL open_profile_dataset_pdaf(max_profiles_ocn, TRIM(prffiles(i)), time_s_p, &
               time_e_p, TEMP_ID, i, prffile_num)
       END DO
       prof_t_last = num_profiles
       assim_prof_t = (prffile_num > 0)
    ELSE
       prof_s_first = num_profiles + 1
       DO i = 1, prffile_num
          CALL open_profile_dataset_pdaf(max_profiles_ocn, TRIM(prffiles(i)), time_s_p, &
               time_e_p, SALT_ID, i, prffile_num)
       END DO
       prof_s_last = num_profiles
       assim_prof_s = (prffile_num > 0)
    END IF

    DEALLOCATE(prffiles, oisstfiles, chlfiles)

    ! *** Initialize observation types (order = observation vector order) ***
    dim_obs_oisst = 0
    dim_obs_prof_t = 0
    dim_obs_prof_s = 0

    IF (assim_oisst) THEN
       CALL init_dim_obs_oisst(step, dim_obs_oisst)
    ELSE
       oisst_obs%doassim = 0
    END IF
    IF (assim_prof_t) THEN
       CALL init_dim_obs_prof_t(step, dim_obs_prof_t)
    ELSE
       prof_t_obs%doassim = 0
    END IF
    IF (assim_prof_s) THEN
       CALL init_dim_obs_prof_s(step, dim_obs_prof_s)
    ELSE
       prof_s_obs%doassim = 0
    END IF

    dim_obs = dim_obs_oisst + dim_obs_prof_t + dim_obs_prof_s

    ! Contents needed by obs_op were copied into the type modules
    ! (ESM4.1 deallocated Profiles in obs_op after the last member)
    DEALLOCATE(Profiles)

  END SUBROUTINE init_dim_obs_pdafomi_ocn


!-------------------------------------------------------------------------------
!> Observation operator for all observation types
!!
  SUBROUTINE obs_op_pdafomi_ocn(step, dim_p, dim_obs, state_p, ostate)

    USE obs_oisst_pdafomi, ONLY: obs_op_oisst
    USE obs_prof_t_pdafomi, ONLY: obs_op_prof_t
    USE obs_prof_s_pdafomi, ONLY: obs_op_prof_s

    IMPLICIT NONE

    INTEGER, INTENT(in) :: step                 !< Current time step
    INTEGER, INTENT(in) :: dim_p                !< PE-local state dimension
    INTEGER, INTENT(in) :: dim_obs              !< Dimension of full observed state
    REAL, INTENT(in)    :: state_p(dim_p)       !< PE-local model state
    REAL, INTENT(inout) :: ostate(dim_obs)      !< Full observed state

    CALL obs_op_oisst(dim_p, dim_obs, state_p, ostate)
    CALL obs_op_prof_t(dim_p, dim_obs, state_p, ostate)
    CALL obs_op_prof_s(dim_p, dim_obs, state_p, ostate)

  END SUBROUTINE obs_op_pdafomi_ocn


!-------------------------------------------------------------------------------
!> Local observation dimension for one analysis domain
!!
  SUBROUTINE init_dim_obs_l_pdafomi_ocn(domain_p, step, dim_obs, dim_obs_l)

    USE obs_oisst_pdafomi, ONLY: init_dim_obs_l_oisst
    USE obs_prof_t_pdafomi, ONLY: init_dim_obs_l_prof_t
    USE obs_prof_s_pdafomi, ONLY: init_dim_obs_l_prof_s

    IMPLICIT NONE

    INTEGER, INTENT(in)  :: domain_p   !< Index of current local analysis domain
    INTEGER, INTENT(in)  :: step       !< Current time step
    INTEGER, INTENT(in)  :: dim_obs    !< Full dimension of observation vector
    INTEGER, INTENT(out) :: dim_obs_l  !< Local dimension of observation vector

    dim_obs_l = 0
    CALL init_dim_obs_l_oisst(domain_p, step, dim_obs, dim_obs_l)
    CALL init_dim_obs_l_prof_t(domain_p, step, dim_obs, dim_obs_l)
    CALL init_dim_obs_l_prof_s(domain_p, step, dim_obs, dim_obs_l)

  END SUBROUTINE init_dim_obs_l_pdafomi_ocn

END MODULE mod_callback_obs_pdafomi
