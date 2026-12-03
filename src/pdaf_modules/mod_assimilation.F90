!$Id: mod_assimilation.F90 183 2019-07-03 15:23:03Z lnerger $
!BOP
!
! !MODULE:
MODULE mod_assimilation

!use time_manager_mod, only : time_type, set_time
USE mod_oda_types_pdaf,      ONLY: ocean_profile_type
! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
USE mod_ada_types_pdaf,      ONLY: ncep_profile_type
#endif

! !DESCRIPTION:
! This module provides variables needed for the 
! assimilation within the routines of the dummy model.
! For simplicity, all assimilation-related variables
! are stored here, even if they are only used in
! the main program for the filter initialization.
! Most variables can be specified as a command line 
! argument.
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  IMPLICIT NONE
  SAVE

!!hcjung ---------------- ocean model var
  TYPE (ocean_profile_type), TARGET, DIMENSION(:), ALLOCATABLE :: profiles
  TYPE (ocean_profile_type), TARGET, DIMENSION(:), ALLOCATABLE :: save_oisst
  TYPE (ocean_profile_type), TARGET, DIMENSION(:), ALLOCATABLE :: save_chl 

  LOGICAL :: first_oisst = .TRUE.
  LOGICAL :: first_save = .TRUE.
  LOGICAL :: first_chl = .TRUE.
  LOGICAL :: first_save2 = .TRUE.

  INTEGER :: totprf_num_ocn, totdata_num_ocn
  INTEGER :: num_profiles, no_temp, no_salt, bad_point
  ! wjj: added (2026-10-26), set by the profile reader: the last profile file read has <= 10 records
  !      (single-observation test); enables the output-only diagnostics in mod_obs_ocn_pdafomi
  LOGICAL :: obs_diag_small = .FALSE.
  ! wjj: added (2026-10-26), namelist PDAF_ocn_info switch (read on every ocean PE of every member):
  !      .TRUE. enables output-only diagnostic prints in MOM.F90 (analysis write-back into CS%T / CS%S)
  LOGICAL :: diag_print_ocn = .FALSE.

  ! wjj: added (2026-11-15), "missing" marker for required PDAF_ocn_info entries (user decision: a missing namelist line
  !      stops the run instead of silently using an unset value). The variables below that start with these values are
  !      checked by check_pdaf_ocn_nml right after the namelist read (online and offline mod_init_pdaf).
  INTEGER, PARAMETER :: nml_missing_i = -999
  REAL,    PARAMETER :: nml_missing_r = -999.0

!  INTEGER :: max_profiles_ocn
!  INTEGER :: time_window_oisst, time_window_prof  !seconds
  INTEGER :: max_profiles_ocn = nml_missing_i                                        ! wjj: modified (2026-11-15), required
  INTEGER :: time_window_oisst = nml_missing_i, time_window_prof = nml_missing_i  !seconds   ! wjj: modified (2026-11-15), required
  INTEGER :: time_window_bio

  REAL, ALLOCATABLE, DIMENSION(:,:) :: states
  INTEGER :: eofcovar_num_ocn
!  INTEGER :: period_increment
  INTEGER :: period_increment = nml_missing_i   ! wjj: modified (2026-11-15), required

  INTEGER :: assim_var_flag  !!1:temp, 2:salt

!  INTEGER, PARAMETER :: nk_bio_ocn=10
!  INTEGER, PARAMETER :: assim_biovar_num=1 !!9
!  INTEGER :: nk_bio_ocn, nk_chl_ocn
  INTEGER :: nk_bio_ocn = nml_missing_i, nk_chl_ocn = nml_missing_i   ! wjj: modified (2026-11-15), required
  INTEGER :: assim_biovar_num
!  REAL    :: assim_min_chl
  REAL    :: assim_min_chl = nml_missing_r   ! wjj: modified (2026-11-15), required
  CHARACTER(LEN=6), DIMENSION(:), ALLOCATABLE :: bio_var

!  REAL :: assim_start_lat, assim_end_lat
!  REAL :: obs_depth_limit
  REAL :: assim_start_lat = nml_missing_r, assim_end_lat = nml_missing_r   ! wjj: modified (2026-11-15), required
  REAL :: obs_depth_limit = nml_missing_r                                   ! wjj: modified (2026-11-15), required

! !PUBLIC MEMBER FUNCTIONS:
! ! Settings for time stepping - available as command line options

! ! Settings for observations - available as command line options
!  INTEGER :: delt_obs_ocn      ! time step interval between assimilation steps
!  REAL    :: rms_obs_sst_ocn       ! RMS error size for observation generation
!  REAL    :: rms_obs_subt_ocn
!  REAL    :: rms_obs_salt_ocn
  INTEGER :: delt_obs_ocn = nml_missing_i       ! time step interval between assimilation steps   ! wjj: modified (2026-11-15), required
  REAL    :: rms_obs_sst_ocn = nml_missing_r    ! RMS error size for observation generation      ! wjj: modified (2026-11-15), required
  REAL    :: rms_obs_subt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required
  REAL    :: rms_obs_salt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required
  REAL    :: rms_obs_chl_ocn
  LOGICAL :: twin_experiment_ocn  ! Wether to run an twin experiment with synthetic observations

! ! General control of PDAF - available as command line options
  INTEGER :: num_2dvar_ocn, num_3dvar_ocn !number of target variables
!  INTEGER :: screen_ocn       ! Control verbosity of PDAF
  INTEGER :: screen_ocn = nml_missing_i   ! Control verbosity of PDAF   ! wjj: modified (2026-11-15), required (-1 is a used value)
                          ! (0) no outputs, (1) progess info, (2) add timings
                          ! (3) debugging output
!  INTEGER :: dim_ens_ocn      ! Size of ensemble for SEIK/LSEIK/EnKF/ETKF
  INTEGER :: dim_ens_ocn = nml_missing_i      ! Size of ensemble   ! wjj: modified (2026-11-15), caught by the existing check (< 1)
                          ! Number of EOFs to be used for SEEK
!  INTEGER :: filtertype_ocn   ! Select filter algorithm:
  INTEGER :: filtertype_ocn = nml_missing_i   ! Select filter algorithm:   ! wjj: modified (2026-11-15), caught by the existing check (/= 7)
                          ! (0) SEEK, (1) SEIK, (2) EnKF, (3) LSEIK, 
                          ! (4) ETKF, (5) LETKF, (6) ESTKF, (7) LESTKF
!  INTEGER :: subtype_ocn      ! Subtype of filter algorithm
  INTEGER :: subtype_ocn = nml_missing_i   ! Subtype of filter algorithm   ! wjj: modified (2026-11-15), required (0 is a used value)
                          !   SEEK: 
                          !     (0) evolve normalized modes
                          !     (1) evolve scaled modes with unit U
                          !     (2) fixed basis (V); variable U matrix
                          !     (3) fixed covar matrix (V,U kept static)
                          !   SEIK:
                          !     (0) ensemble forecast; new formulation
                          !     (1) ensemble forecast; old formulation
                          !     (2) fixed error space basis
                          !     (3) fixed state covariance matrix
                          !     (4) SEIK with ensemble transformation
                          !   EnKF:
                          !     (0) analysis for large observation dimension
                          !     (1) analysis for small observation dimension
                          !   LSEIK:
                          !     (0) ensemble forecast;
                          !     (2) fixed error space basis
                          !     (3) fixed state covariance matrix
                          !     (4) LSEIK with ensemble transformation
                          !   ETKF:
                          !     (0) ETKF using T-matrix like SEIK
                          !     (1) ETKF following Hunt et al. (2007)
                          !       There are no fixed basis/covariance cases, as
                          !       these are equivalent to SEIK subtypes 2/3
                          !   LETKF:
                          !     (0) ETKF using T-matrix like SEIK
                          !     (1) LETKF following Hunt et al. (2007)
                          !       There are no fixed basis/covariance cases, as
                          !       these are equivalent to LSEIK subtypes 2/3
                          !   ESTKF:
                          !     (0) standard ESTKF 
                          !       There are no fixed basis/covariance cases, as
                          !       these are equivalent to SEIK subtypes 2/3
                          !   LESTKF:
                          !     (0) standard LESTKF 
                          !       There are no fixed basis/covariance cases, as
                          !       these are equivalent to LSEIK subtypes 2/3
  INTEGER :: observe_ens_ocn  ! How to apply H when computing residual in ESTKF/ETKF/SEIK
                          !   (0) apply H to ensemble mean, (1) apply H to all ensemble states then average
  INTEGER :: incremental_ocn  ! Perform incremental updating in LSEIK
  INTEGER :: dim_lag_ocn      ! Number of time instances for smoother

! ! Filter settings - available as command line options
!    ! General
!  INTEGER :: type_forget_ocn  ! Type of forgetting factor
!  REAL    :: forget_ocn       ! Forgetting factor for filter analysis
  INTEGER :: type_forget_ocn = nml_missing_i  ! Type of forgetting factor   ! wjj: modified (2026-11-15), required (0 is a used value)
  REAL    :: forget_ocn = nml_missing_r       ! Forgetting factor           ! wjj: modified (2026-11-15), required (> 0)
  INTEGER :: dim_bias_ocn     ! dimension of bias vector !where is it used?? check hcjung
  REAL, ALLOCATABLE :: ivariance_obs_f_ocn(:)
  REAL, ALLOCATABLE :: ivariance_obs_l_ocn(:)
!    ! SEEK
  INTEGER :: int_rediag_ocn   ! Interval to perform re-diagonalization in SEEK
  REAL    :: epsilon_ocn      ! Epsilon for gradient approx. in SEEK forecast
!    ! ENKF
  INTEGER :: rank_analysis_enkf_ocn  ! Rank to be considered for inversion of HPH
!    ! SEIK/ETKF/ESTKF/LSEIK/LETKF/LESTKF
!  INTEGER :: type_trans_ocn    ! Type of ensemble transformation
  INTEGER :: type_trans_ocn = nml_missing_i   ! Type of ensemble transformation   ! wjj: modified (2026-11-15), required (0 is a used value)
                           ! SEIK/LSEIK and ESTKF/LESTKF:
                           ! (0) use deterministic omega
                           ! (1) use random orthonormal omega orthogonal to (1,...,1)^T
                           ! (2) use product of (0) with random orthonormal matrix with
                           !     eigenvector (1,...,1)^T
                           ! ETKF/LETKF:
                           ! (0) use deterministic symmetric transformation
                           ! (2) use product of (0) with random orthonormal matrix with
                           !     eigenvector (1,...,1)^T
!    ! LSEIK/LETKF/LESTKF
!  REAL    :: local_range_sst_ocn   ! Range for local observation domain
!  REAL    :: local_range_subt_ocn
!  REAL    :: local_range_salt_ocn
!  REAL    :: local_range_chl_ocn
  REAL    :: local_range_sst_ocn = nml_missing_r    ! Range for local observation domain   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: local_range_subt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: local_range_salt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: local_range_chl_ocn = nml_missing_r    ! wjj: modified (2026-11-15), required (> 0)
!  REAL    :: vert_range_ocn = 1.0   ! wjj: added (2026-11-03), vertical cut-off radius of ocean profile localization in
!                                    !      layers, |k - x| < vert_range_ocn (namelist PDAF_ocn_info). Default 1.0 = the
!                                    !      former fixed rule (layers next to the observation only), so a namelist without
!                                    !      this entry gives the same result as before. Used in mod_obs_ocn_pdafomi.
  REAL    :: vert_range_ocn = nml_missing_r   ! wjj: modified (2026-11-15), was default 1.0; now required (> 0, user decision):
                                              !      vertical cut-off radius of ocean profile localization in layers,
                                              !      |k - x| < vert_range_ocn (namelist PDAF_ocn_info). Used in mod_obs_ocn_pdafomi.
!  INTEGER :: locweight_ocn     ! Type of localizing weighting of observations
  INTEGER :: locweight_ocn = nml_missing_i   ! Type of localizing weighting of observations   ! wjj: modified (2026-11-15), required (0 is a used value)
                    !   (0) constant weight of 1
                    !   (1) exponentially decreasing with SRANGE for observed ensemble
                    !   (2) use sqrt of 5th-order polynomial for observed ensemble
                    !   (3) exponentially decreasing with SRANGE for obs. error matrix
                    !   (4) use 5th-order polynomial for obs. error matrix
                    !   (5) use 5th-order polynomial for observed ensemble
                    !   (6) regulated localization of R with mean error variance
                    !   (7) regulated localization of R with single-point error variance
                    ! wjj: added (2026-10-15), list above = 4.1 (PDAF V1) numbering. 4.5 uses PDAF-OMI V3.1.3 numbering
                    !      (PDAFomi_weights_l): 0 unit; 1 exponential; 2 5th-order GC; 3/4 GC regulated (mean / single-point
                    !      variance); 5 scaled Gaussian; >=11 weight applied to observed ensemble (e.g. 11 exponential, 17 GC).
                    !      26 (sqrt GC on observed ensemble) leaves wtype unset in V3.1.3 -> not used. 4.5 decision: 2 (GC on R).
!  REAL    :: srange_sst_ocn        ! Support range for 5th order polynomial
!  REAL    :: srange_subt_ocn
!  REAL    :: srange_salt_ocn
  REAL    :: srange_sst_ocn = nml_missing_r    ! Support range for 5th order polynomial   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: srange_subt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: srange_salt_ocn = nml_missing_r   ! wjj: modified (2026-11-15), required (> 0)
  REAL    :: srange_chl_ocn
                           !   or radius for 1/e for exponential weighting
  REAL    :: coords_l(3)   ! wjj: added (2026-10-15), OMI domain coordinates (lon, lat [rad], layer k), set in init_dim_l
!    ! SEIK-subtype4/LSEIK-subtype4/ESTKF/LESTKF
!  INTEGER :: type_sqrt_ocn     ! Type of the transform matrix square-root
  INTEGER :: type_sqrt_ocn = nml_missing_i   ! Type of the transform matrix square-root   ! wjj: modified (2026-11-15), required (0 is a used value)
                    !   (0) symmetric square root, (1) Cholesky decomposition
!    ! Particle filter
  INTEGER :: pf_res_type_ocn   ! Resampling type for PF
                           ! (1) probabilistic resampling
                           ! (2) stochastic universal resampling
                           ! (3) residual resampling        
  INTEGER :: pf_noise_type_ocn    ! Resampling type for PF
                           ! (0) no perturbations, (1) constant stddev, 
                           ! (2) amplitude of stddev relative of ensemble variance
  REAL :: pf_noise_amp_ocn     ! Noise amplitude (>=0.0, only used if pf_noise_type>0)

!    ! Other variables - _NOT_ available as command line options!
!  INTEGER :: covartype_ocn     ! For SEIK: Definition of ensemble covar matrix
  INTEGER :: covartype_ocn = nml_missing_i   ! Definition of ensemble covar matrix   ! wjj: modified (2026-11-15), required (0 is a used value)
                           ! (0): Factor (r+1)^-1 (or N^-1)
                           ! (1): Factor r^-1 (or (N-1)^-1) - real ensemble covar.
                           ! This setting is only for the model part; The definition
                           ! of P has also to be specified in PDAF_filter_init.
                           ! Only for upward-compatibility of PDAF!
  REAL    :: time_ocn          ! model time
!EOP

! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
!======================================================================================!
!!ATM
!!

  TYPE (ncep_profile_type), TARGET, DIMENSION(:), ALLOCATABLE :: ncep_profiles

  INTEGER :: period_increment_atm

  INTEGER :: num_2dvar_atm, num_3dvar_atm
  INTEGER :: delt_obs_atm
  REAL    :: rms_obs_temp_atm
  REAL    :: rms_obs_u_atm
  REAL    :: rms_obs_v_atm
  LOGICAL :: twin_experiment_atm

  INTEGER :: time_window_atm

  INTEGER :: assim_var_flag_atm  !!1:temp, 2:u, 3:v

  INTEGER :: eofcovar_num_atm

  INTEGER :: screen_atm
  INTEGER :: dim_ens_atm
  INTEGER :: filtertype_atm
  INTEGER :: subtype_atm
  INTEGER :: observe_ens_atm
  INTEGER :: incremental_atm
  INTEGER :: dim_lag_atm

  INTEGER :: type_forget_atm
  REAL    :: forget_atm
  REAL    :: bias_obs_temp_atm
  REAL    :: bias_obs_u_atm
  REAL    :: bias_obs_v_atm
  INTEGER :: dim_bias_atm
  REAL :: ivariance_obs_f_atm
  REAL :: ivariance_obs_l_atm

  INTEGER :: int_rediag_atm
  REAL    :: epsilon_atm

  INTEGER :: rank_analysis_enkf_atm
  INTEGER :: type_trans_atm

  REAL    :: local_range_atm
  INTEGER :: locweight_atm
  REAL    :: srange_atm

  INTEGER :: type_sqrt_atm
  INTEGER :: pf_res_type_atm
  INTEGER :: pf_noise_type_atm
  REAL :: pf_noise_amp_atm

  INTEGER :: covartype_atm

  REAL    :: time_atm

#endif

! wjj: added (2026-11-15), check of the required PDAF_ocn_info entries (user decision): called right after
!      READ(77,nml=PDAF_ocn_info) in mod_init_pdaf (online init_pdaf_ocn, offline init_pdaf_ocn_nml). An entry still
!      holding nml_missing_i / nml_missing_r was not in pdaf_ocn.nml. Every problem is printed (on every PE that reads
!      the namelist), then the run stops with PDAF_abort. dim_ens_ocn and filtertype_ocn start missing as well and are
!      caught by the existing checks in mod_init_pdaf (< 1 and /= 7). Entries not used by the code are not checked.
CONTAINS

SUBROUTINE check_pdaf_ocn_nml()

  USE PDAF, ONLY: PDAF_abort

  IMPLICIT NONE

  INTEGER :: nbad   ! number of missing or invalid entries

  nbad = 0

  ! must be > 0 (missing = -999 is also <= 0)
  CALL need_pos_r('rms_obs_subt_ocn',     rms_obs_subt_ocn)
  CALL need_pos_r('rms_obs_salt_ocn',     rms_obs_salt_ocn)
  CALL need_pos_r('rms_obs_sst_ocn',      rms_obs_sst_ocn)
  CALL need_pos_r('local_range_subt_ocn', local_range_subt_ocn)
  CALL need_pos_r('local_range_salt_ocn', local_range_salt_ocn)
  CALL need_pos_r('local_range_sst_ocn',  local_range_sst_ocn)
  CALL need_pos_r('srange_subt_ocn',      srange_subt_ocn)
  CALL need_pos_r('srange_salt_ocn',      srange_salt_ocn)
  CALL need_pos_r('srange_sst_ocn',       srange_sst_ocn)
  CALL need_pos_r('local_range_chl_ocn',  local_range_chl_ocn)
  CALL need_pos_r('obs_depth_limit',      obs_depth_limit)
  CALL need_pos_r('forget_ocn',           forget_ocn)
  CALL need_pos_r('vert_range_ocn',       vert_range_ocn)
  CALL need_pos_i('time_window_prof',     time_window_prof)
  CALL need_pos_i('time_window_oisst',    time_window_oisst)
  CALL need_pos_i('max_profiles_ocn',     max_profiles_ocn)
  CALL need_pos_i('delt_obs_ocn',         delt_obs_ocn)

  ! latitude band: both present, within [-90, 90], start < end
  CALL need_set_r('assim_start_lat', assim_start_lat)
  CALL need_set_r('assim_end_lat',   assim_end_lat)
  IF (assim_start_lat /= nml_missing_r .AND. assim_end_lat /= nml_missing_r) THEN
     IF (assim_start_lat < -90.0 .OR. assim_end_lat > 90.0 .OR. assim_start_lat >= assim_end_lat) THEN
        WRITE (*,'(a,2f10.3)') 'ERROR pdaf_ocn.nml: need -90 <= assim_start_lat < assim_end_lat <= 90, got ', &
             assim_start_lat, assim_end_lat
        nbad = nbad + 1
     END IF
  END IF

  ! 0 (or -1) is a valid value: only "missing" is checked
  CALL need_set_i('subtype_ocn',      subtype_ocn)
  CALL need_set_i('type_forget_ocn',  type_forget_ocn)
  CALL need_set_i('type_trans_ocn',   type_trans_ocn)
  CALL need_set_i('type_sqrt_ocn',    type_sqrt_ocn)
  CALL need_set_i('covartype_ocn',    covartype_ocn)
  CALL need_set_i('locweight_ocn',    locweight_ocn)
  CALL need_set_i('screen_ocn',       screen_ocn)
  CALL need_set_i('period_increment', period_increment)
  CALL need_set_i('nk_bio_ocn',       nk_bio_ocn)
  CALL need_set_i('nk_chl_ocn',       nk_chl_ocn)
  CALL need_set_r('assim_min_chl',    assim_min_chl)

  IF (nbad > 0) THEN
     WRITE (*,'(a,i3,a)') 'ERROR pdaf_ocn.nml (PDAF_ocn_info): ', nbad, ' required entries missing or invalid - stopping'
     CALL PDAF_abort(1)
  END IF

CONTAINS

  SUBROUTINE need_pos_r(name, val)
    CHARACTER(LEN=*), INTENT(in) :: name
    REAL, INTENT(in) :: val
    IF (val == nml_missing_r) THEN
       WRITE (*,'(3a)') 'ERROR pdaf_ocn.nml: ', name, ' missing'
       nbad = nbad + 1
    ELSE IF (val <= 0.0) THEN
       WRITE (*,'(3a,es12.4)') 'ERROR pdaf_ocn.nml: ', name, ' must be > 0, got ', val
       nbad = nbad + 1
    END IF
  END SUBROUTINE need_pos_r

  SUBROUTINE need_pos_i(name, val)
    CHARACTER(LEN=*), INTENT(in) :: name
    INTEGER, INTENT(in) :: val
    IF (val == nml_missing_i) THEN
       WRITE (*,'(3a)') 'ERROR pdaf_ocn.nml: ', name, ' missing'
       nbad = nbad + 1
    ELSE IF (val <= 0) THEN
       WRITE (*,'(3a,i12)') 'ERROR pdaf_ocn.nml: ', name, ' must be > 0, got ', val
       nbad = nbad + 1
    END IF
  END SUBROUTINE need_pos_i

  SUBROUTINE need_set_r(name, val)
    CHARACTER(LEN=*), INTENT(in) :: name
    REAL, INTENT(in) :: val
    IF (val == nml_missing_r) THEN
       WRITE (*,'(3a)') 'ERROR pdaf_ocn.nml: ', name, ' missing'
       nbad = nbad + 1
    END IF
  END SUBROUTINE need_set_r

  SUBROUTINE need_set_i(name, val)
    CHARACTER(LEN=*), INTENT(in) :: name
    INTEGER, INTENT(in) :: val
    IF (val == nml_missing_i) THEN
       WRITE (*,'(3a)') 'ERROR pdaf_ocn.nml: ', name, ' missing'
       nbad = nbad + 1
    END IF
  END SUBROUTINE need_set_i

END SUBROUTINE check_pdaf_ocn_nml

END MODULE mod_assimilation

