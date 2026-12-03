MODULE mod_prepoststep_ens_pdaf

IMPLICIT NONE
SAVE

CONTAINS
!$Id: prepoststep_ens_pdaf.F90 80 2019-02-09 15:30:15Z lnerger $
!BOP
!
! !ROUTINE: prepoststep_ens_pdaf --- Used-defined Pre/Poststep routine for PDAF
!
! !INTERFACE:
SUBROUTINE prepoststep_ens_pdaf_ocn(step, dim_p, dim_ens, dim_ens_p, dim_obs_p, &
     state_p, Uinv, ens_p, flag)

! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: EnKF/SEIK/LSEIK/ETKF/LETKF/ESTKF/LESTKF
! 
! NOTE: For ETKF, subtype=3 (fixed covariance matrix), the routine
! prepoststep_etkf_pdaf has to be used. IT is required because the
! size of Uinv is different in ETKF and SEIK/ESTKF.
!
! The routine is called for all ensemble filters before the analysis
! and after the ensemble transformation. For local filters like LSEIK
! the routine is called before and after the loop over all local
! analysis domains. Also it is called once at the initial time before 
! any forecasts are computed.
! The routine provides full access to the state estimate and the
! state ensemble to the user. Thus, user-controlled pre- and poststep 
! operations can be performed here. For example the forecast and the
! analysis states and ensemble covariance matrix can be analyzed,
! e.g. by computing the estimated variances. In addition, the
! estimates can be written to disk. If a user considers to perform
! adjustments to the estimates (e.g. for balances), this routine is 
! the right place for it.
!
! The routine is called by all filter processes.
!
! For the dummy model with domain decomposition 
! we compute the estimated and the true estimation 
! errors. These values are then written into a 
! file.
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
!  USE mod_memcount, &
!       ONLY: memcount
  USE mod_parallel, &
       ONLY: mype_filter_ocn, npes_filter_ocn, COMM_filter_ocn, MPI_DOUBLE_PRECISION, &
       MPIerr, MPIstatus
  USE mod_model, &
       ONLY: dim_state_ocn, local_dims_ocn, dt_ocn, step_null_ocn
  USE mod_model, ONLY: isc_ocn, iec_ocn, jsc_ocn, jec_ocn, nk_ocn
  USE mod_assimilation, &
       ONLY: incremental_ocn, subtype_ocn, covartype_ocn, dim_lag_ocn, screen_ocn
! wjj: masked (2026-10-15), PDAF template helper modules not ported (subtype 3 / smoother unused)
!  USE mod_compute_rms_smoother, ONLY: compute_rms_smoother_ocn
!  USE mod_comp_variance_estimate, ONLY: comp_variance_estimate_ocn 
  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in) :: step        ! Current time step
     ! (When the routine is called before the analysis -step is provided.)
  INTEGER, INTENT(in) :: dim_p       ! PE-local state dimension
  INTEGER, INTENT(in) :: dim_ens     ! Size of state ensemble
  INTEGER, INTENT(in) :: dim_ens_p   ! PE-local size of ensemble
  INTEGER, INTENT(in) :: dim_obs_p   ! PE-local dimension of observation vector
  REAL, INTENT(inout) :: state_p(dim_p) ! PE-local forecast/analysis state
  ! The array 'state_p' is not generally not initialized in the case of SEIK.
  ! It can be used freely here except for subtype_ocn==3, where it must not be changed.
  REAL, INTENT(inout) :: Uinv(dim_ens-1, dim_ens-1) ! Inverse of matrix U
  REAL, INTENT(inout) :: ens_p(dim_p, dim_ens)      ! PE-local state ensemble
  INTEGER, INTENT(in) :: flag        ! PDAF status flag

! !CALLING SEQUENCE:
! Called by: PDAF_get_state      (as U_prepoststep)
! Called by: PDAF_seik_update    (as U_prepoststep)
! Called by: PDAF_lseik_update    (as U_prepoststep)
! Calls: PDAF_add_increment
! Calls: PDAF_seik_TtimesA
! Calls: memcount
! Calls: dgemm (BLAS)
! Calls: dgesv (LAPACK)
! Calls: MPI_send
! Calls: MPI_recv
!EOP

! *** local variables ***
  INTEGER :: i, j, member              ! counters
  LOGICAL, SAVE :: firstio = .TRUE.    ! File output is peformed for first time?
  LOGICAL, SAVE :: initialstep         ! Whether routine is called at the initial time step
  REAL :: invdim_ens                   ! Inverse ensemble size
  REAL :: invdim_ensm1                 ! Inverse of ensemble size minus 1
  REAL :: rmserror_est                 ! estimated RMS error
  REAL :: rmserror_true                ! true RMS error
  REAL :: rmserror_rel                 ! relative error in estimated error
  REAL, ALLOCATABLE :: variance(:)     ! model state variances
  REAL, ALLOCATABLE :: stateinc_p(:)   ! local temporary vector
  REAL, ALLOCATABLE :: truevariance(:) ! model state variances
  REAL, ALLOCATABLE :: truefield_p(:)  ! true local model state

  ! Variables for parallelization - local fields
  INTEGER :: offset   ! Row-offset according to domain decomposition
  REAL, ALLOCATABLE :: variance_p(:)     ! local variance
  REAL, ALLOCATABLE :: truevariance_p(:) ! local model state variances

! **********************
! *** INITIALIZATION ***
! **********************
  IF (step - step_null_ocn == 0) THEN
     IF (mype_filter_ocn == 0) &
          WRITE (*, '(i7, 3x, a)') step, 'Analyze initial state ensemble'
     initialstep = .TRUE.
  ELSE IF (step > 0) THEN
     IF (mype_filter_ocn == 0) &
          WRITE (*, '(8x, a)') 'Analyze assimilated state ensemble'
     initialstep = .FALSE.
  ELSE IF (step < 0) THEN
     IF (mype_filter_ocn == 0) &
          WRITE (*, '(8x, a)') 'Analyze forecasted state ensemble'
     initialstep = .FALSE.
  END IF

  ! Allocate fields
!  ALLOCATE(ens_p(dim_p))

  IF ( screen_ocn .GE. 1 ) THEN
    ALLOCATE(variance(dim_state_ocn))
    ALLOCATE(variance_p(dim_p))
  END IF

  ! Initialize numbers
  rmserror_est  = 0.0
  rmserror_true = 0.0
  rmserror_rel  = 0.0
  invdim_ens    = 1.0 / REAL(dim_ens)  
  invdim_ensm1  = 1.0 / REAL(dim_ens - 1)

IF ( screen_ocn .GE. 1 ) THEN

  fsubtype: IF (subtype_ocn /= 3) THEN
! **************************************************************
! *** Perform prepoststep for filters with ensemble          ***
! *** transformation. The state and error information is     ***
! *** completely stored in the ensemble.                     ***
! **************************************************************

     ! *** Compute mean state
     IF (mype_filter_ocn == 0) &
          WRITE (*, '(8x, a)') '--- compute ensemble mean'
     ! local 
     state_p = 0.0
     DO member = 1, dim_ens
        DO i = 1, dim_p
           state_p(i) = state_p(i) + ens_p(i, member)
        END DO
     END DO
     state_p(:) = invdim_ens * state_p(:)

     ! *** Compute local sampled variances ***
     variance_p(:) = 0.0
     DO member = 1, dim_ens
        DO j = 1, dim_p
           variance_p(j) = variance_p(j) &
             + (ens_p(j, member) - state_p(j)) &
             * (ens_p(j, member) - state_p(j))
        END DO
     END DO
     IF (covartype_ocn == 1) THEN
        ! For covariance matrix with factor r^-1 (new SEIK - real ensemble)
        variance_p(:) = invdim_ensm1 * variance_p(:)
     ELSE
        ! For covariance matrix with factor (r+1)^-1 (old SEIK)
        variance_p(:) = invdim_ens * variance_p(:)
     END IF

  ELSE fsubtype
! ***********************************************************************
! *** Perform prepoststep for filters with fixed ensemble (subtype_ocn=3)*
! *** In this case, the ensemble mean is the state estimate, but the  ***
! *** ensemble spread is the initial error estimate. To compute the   ***
! *** estimated analysis error one has to compute the analysis        ***
! *** variances from the ensemble and the the transform matrix        ***
! *** Uinv (for SEEK/SEIK) or Ainv (for ESTKF and ETKF).              ***
! ***                                                                 ***
! *** For local filters, we can in general not compute the analysis   ***
! *** error estimate, because the transform matrix is different for   ***
! *** each local analysis domain and only the transform matrix for    ***
! *** the last analysis domain is stored.                             ***
! ***********************************************************************

! wjj: masked (2026-10-15), comp_variance_estimate (PDAF template helper) not ported; subtype 0 is used
!     IF (mype_filter_ocn == 0) &
!          WRITE (*, '(8x, a)') 'Subtype=3 variant to compute variances!'
!
!     ! Compute the variance estimates
!     CALL comp_variance_estimate_ocn(step, dim_p, dim_ens, dim_ens-1, state_p, &
!          Uinv, ens_p, variance_p, initialstep)
     variance_p(:) = 0.0  ! wjj: added (2026-10-15), avoid undefined variance_p in this branch
     IF (mype_filter_ocn == 0) &
          WRITE (*, '(8x, a)') 'subtype=3 not supported in ESM4.5-PDAF, variance set to 0'  ! wjj: added (2026-10-15)

  END IF fsubtype

! ******************************************************
! *** Assemble global variance vector on filter PE 0 ***
! ******************************************************
  PE0_a: IF (mype_filter_ocn /= 0) THEN

     ! send sub-fields from PEs /=0
     CALL MPI_send(variance_p(1 : dim_p), dim_p, &
          MPI_DOUBLE_PRECISION,0, mype_filter_ocn, COMM_filter_ocn, MPIerr)

  ELSE PE0_a
     ! receive and assemble variance field

     ! On PE 0 init variance directly
     variance(1 : dim_p) = variance_p(1 : dim_p)

     ! Receive part of variance field from PEs > 0 into 
     ! correct part of global variance

     offset = 0
     DO i = 2, npes_filter_ocn
        ! Increment offset
        offset = offset + local_dims_ocn(i - 1)

        ! Receive variance part
        CALL MPI_recv(variance(1 + offset), local_dims_ocn(i), &
             MPI_DOUBLE_PRECISION, i - 1, i - 1, COMM_filter_ocn, MPIstatus, MPIerr)

     END DO

  END IF PE0_a

  DEALLOCATE(variance_p)

! ************************************************************
! *** Compute RMS errors according to sampled covar matrix ***
! ************************************************************

  ! *** Only on PE 0 ***
  pe0: IF (mype_filter_ocn == 0) THEN
     ! total estimated RMS error
     DO i = 1, dim_state_ocn
        rmserror_est = rmserror_est + variance(i)
     ENDDO
     rmserror_est = SQRT(rmserror_est / dim_state_ocn)
  END IF pe0

! wjj: masked (2026-10-15), PDAF dummy-model template leftover (truefield = 1 + step*dt), no truth in ESM
!  ! *** Compute true variances
!  ALLOCATE(truefield_p(dim_p))
!  ALLOCATE(truevariance_p(dim_p))
!  ALLOCATE(truevariance(dim_state_ocn))
!
!  truefield_p(:) = 1.0
!  DO i = 1, ABS(step)
!     truefield_p(:) = truefield_p(:) + 1.0 * dt_ocn
!  END DO
!
!  ! Add analysis state increment if called directly after analysis
!  ALLOCATE(stateinc_p(dim_p))
!  stateinc_p = state_p
!  IF (incremental_ocn == 1 .AND. step > 0) THEN
!     CALL PDAF_add_increment(dim_p, stateinc_p)
!  END IF
!
!  truevariance_p(:) = 0.0
!  DO j = 1, dim_p
!     truevariance_p(j) = truevariance_p(j) &
!          + (stateinc_p(j) - truefield_p(j)) &
!          * (stateinc_p(j)  -truefield_p(j))
!  END DO
!
!  DEALLOCATE(stateinc_p)
!
!  ! *** assemble global variance vector on filter PE 0
!  PE0_b: IF (mype_filter_ocn /= 0) THEN
!
!     ! send sub-fields from PEs /=0
!     CALL MPI_send(truevariance_p(1 : dim_p), dim_p, &
!          MPI_DOUBLE_PRECISION, 0, mype_filter_ocn, COMM_filter_ocn, MPIerr)
!
!  ELSE PE0_b
!     ! receive and assemble variance field
!
!     ! On PE 0 init variance directly
!     truevariance(1 : dim_p) = truevariance_p(1 : dim_p)
!
!     ! Receive part of variance field from PEs > 0 into
!     ! correct part of global variance
!
!     offset = 0
!
!     DO i = 2, npes_filter_ocn
!        ! Increment offset
!        offset = offset + local_dims_ocn(i - 1)
!
!        ! Receive variance part
!        CALL MPI_recv(truevariance(1 + offset : local_dims_ocn(i) + offset), &
!             local_dims_ocn(i), MPI_DOUBLE_PRECISION, &
!             i - 1, i - 1, COMM_filter_ocn, MPIstatus, MPIerr)
!     END DO
!
!  END IF PE0_b
!
!  pe0a: IF (mype_filter_ocn == 0) THEN
!
!     ! total true RMS error
!     DO i = 1, dim_state_ocn
!        rmserror_true = rmserror_true + truevariance(i)
!     ENDDO
!     rmserror_true = SQRT(rmserror_true / dim_state_ocn)
!
!     ! deallocate fields
!     DEALLOCATE(truefield_p, truevariance, truevariance_p)
!
!  END IF pe0a


! *****************
! *** Screen IO ***
! *****************

  ! Output RMS errors given by sampled covar matrix
  IF (mype_filter_ocn == 0) THEN
! wjj: masked (2026-10-15), true-error output removed with the dummy-model block (rmserror_true = 0 -> division by zero)
!     rmserror_rel = (rmserror_true - rmserror_est) / rmserror_true
     WRITE (*, '(12x, a, es12.4)') &
          'RMS error according to sampled variance: ', rmserror_est
!     WRITE (*, '(15x, a, es12.4)') &
!          'RMS error according to true variance: ', rmserror_true
!     WRITE (*, '(14x, a, es12.4)') &
!          'Relative underestimation of variances: ', rmserror_rel
  END IF

  
! *******************
! *** File output ***
! *******************

!  IF (mype_filter_ocn == 0) THEN
!     IF (firstio) THEN
!        OPEN(unit = 20, file = filename_ocn, status = 'replace')
!        firstio = .FALSE.
!     ELSE
!        OPEN(unit = 20, file = filename_ocn, status = 'old', position = 'append')
!     END IF

!     WRITE (20, *) ABS(step), rmserror_est, rmserror_true

!     CLOSE(20)
!  END IF

! **********************************************
! *** Compute RMS errors for smoothed states ***
! **********************************************

! wjj: masked (2026-10-15), compute_rms_smoother (PDAF template helper) not ported; dim_lag 0
!  IF (dim_lag_ocn > 0 .AND. step > 0) THEN
!     CALL compute_rms_smoother_ocn(step, dim_lag_ocn, dim_p, dim_ens, state_p)
!  END IF


! ********************
! *** finishing up ***
! ********************

  DEALLOCATE(variance)

END IF

END SUBROUTINE prepoststep_ens_pdaf_ocn



! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE prepoststep_ens_pdaf_atm(step, dim_p, dim_ens, dim_ens_p, dim_obs_p, &
                                    state_p, Uinv, ens_p, flag)

  USE mod_parallel, &
       ONLY: mype_filter_atm, npes_filter_atm, COMM_filter_atm, MPI_DOUBLE_PRECISION, &
             MPIerr, MPIstatus
  USE mod_model, &
       ONLY: dim_state_atm, local_dims_atm, dt_atm, step_null_atm
  USE mod_model, ONLY: isc_atm, iec_atm, jsc_atm, jec_atm, nk_atm
  USE mod_assimilation, &
       ONLY: incremental_atm, subtype_atm, covartype_atm, dim_lag_atm, screen_atm
              
  USE mod_compute_rms_smoother, ONLY: compute_rms_smoother_atm
  USE mod_comp_variance_estimate, ONLY: comp_variance_estimate_atm

  IMPLICIT NONE

  !ARGUMENTS:
  INTEGER, INTENT(in) :: step        ! Current time step
  ! (When the routine is called before the analysis -step is provided.)
  INTEGER, INTENT(in) :: dim_p       ! PE-local state dimension
  INTEGER, INTENT(in) :: dim_ens     ! Size of state ensemble
  INTEGER, INTENT(in) :: dim_ens_p   ! PE-local size of ensemble
  INTEGER, INTENT(in) :: dim_obs_p   ! PE-local dimension of observation vector
  REAL, INTENT(inout) :: state_p(dim_p) ! PE-local forecast/analysis state
  ! The array 'state_p' is not generally not initialized in the case of SEIK.
  ! It can be used freely here except for subtype_atm==3, where it must not be changed.
  REAL, INTENT(inout) :: Uinv(dim_ens-1, dim_ens-1) ! Inverse of matrix U
  REAL, INTENT(inout) :: ens_p(dim_p, dim_ens)      ! PE-local state ensemble
  INTEGER, INTENT(in) :: flag        ! PDAF status flag

  ! *** local variables ***
  INTEGER :: i, j, member              ! counters
  LOGICAL, SAVE :: firstio = .TRUE.    ! File output is peformed for first time?
  LOGICAL, SAVE :: initialstep         ! Whether routine is called at the initial time step
  REAL :: invdim_ens                   ! Inverse ensemble size
  REAL :: invdim_ensm1                 ! Inverse of ensemble size minus 1
  REAL :: rmserror_est                 ! estimated RMS error
  REAL :: rmserror_true                ! true RMS error
  REAL :: rmserror_rel                 ! relative error in estimated error
  REAL, ALLOCATABLE :: variance(:)     ! model state variances
  REAL, ALLOCATABLE :: stateinc_p(:)   ! local temporary vector
  REAL, ALLOCATABLE :: truevariance(:) ! model state variances
  REAL, ALLOCATABLE :: truefield_p(:)  ! true local model state

  ! Variables for parallelization - local fields
  INTEGER :: offset   ! Row-offset according to domain decomposition
  REAL, ALLOCATABLE :: variance_p(:)     ! local variance
  REAL, ALLOCATABLE :: truevariance_p(:) ! local model state variances


  IF (step - step_null_atm == 0) THEN
    IF (mype_filter_atm == 0) &
        WRITE (*, '(i7, 3x, a)') step, 'Analyze initial state ensemble'
    initialstep = .TRUE.
  ELSE IF (step > 0) THEN
    IF (mype_filter_atm == 0) &
        WRITE (*, '(8x, a)') 'Analyze assimilated state ensemble'
    initialstep = .FALSE.
  ELSE IF (step < 0) THEN
    IF (mype_filter_atm == 0) &
        WRITE (*, '(8x, a)') 'Analyze forecasted state ensemble'
    initialstep = .FALSE.
  END IF

  IF ( screen_atm .GE. 1 ) THEN
    ALLOCATE(variance(dim_state_atm))
    ALLOCATE(variance_p(dim_p))
  END IF

  rmserror_est  = 0.0
  rmserror_true = 0.0
  rmserror_rel  = 0.0
  invdim_ens    = 1.0 / REAL(dim_ens)
  invdim_ensm1  = 1.0 / REAL(dim_ens - 1)

IF ( screen_atm .GE. 1 ) THEN

  fsubtype: IF (subtype_atm /= 3) THEN

    ! *** Compute mean state
    IF (mype_filter_atm == 0) &
      WRITE (*, '(8x, a)') '--- compute ensemble mean'
    ! local
    state_p = 0.0
    DO member = 1, dim_ens
    DO i = 1, dim_p
      state_p(i) = state_p(i) + ens_p(i, member)
    END DO
    END DO
    state_p(:) = invdim_ens * state_p(:)

    ! *** Compute local sampled variances ***
    variance_p(:) = 0.0
    DO member = 1, dim_ens
    DO j = 1, dim_p
      variance_p(j) = variance_p(j) &
                      + (ens_p(j, member) - state_p(j)) &
                      * (ens_p(j, member) - state_p(j))
    END DO
    END DO
    IF (covartype_atm == 1) THEN
      ! For covariance matrix with factor r^-1 (new SEIK - real ensemble)
      variance_p(:) = invdim_ensm1 * variance_p(:)
    ELSE
      ! For covariance matrix with factor (r+1)^-1 (old SEIK)
      variance_p(:) = invdim_ens * variance_p(:)
    END IF

  ELSE fsubtype

    IF (mype_filter_atm == 0) &
          WRITE (*, '(8x, a)') 'Subtype=3 variant to compute variances!'

    ! Compute the variance estimates
    CALL comp_variance_estimate_atm(step, dim_p, dim_ens, dim_ens-1, state_p, &
                                    Uinv, ens_p, variance_p, initialstep)

  END IF fsubtype

  PE0_a: IF (mype_filter_atm /= 0) THEN

    ! send sub-fields from PEs /=0
    CALL MPI_send(variance_p(1 : dim_p), dim_p, &
                  MPI_DOUBLE_PRECISION,0, mype_filter_atm, COMM_filter_atm, MPIerr)

  ELSE PE0_a
    ! receive and assemble variance field
    ! On PE 0 init variance directly
    variance(1 : dim_p) = variance_p(1 : dim_p)

    ! Receive part of variance field from PEs > 0 into
    ! correct part of global variance

    offset = 0
    DO i = 2, npes_filter_atm
      ! Increment offset
      offset = offset + local_dims_atm(i - 1)

      ! Receive variance part
      CALL MPI_recv(variance(1 + offset), local_dims_atm(i), &
                    MPI_DOUBLE_PRECISION, i - 1, i - 1, COMM_filter_atm, MPIstatus, MPIerr)

    END DO

  END IF PE0_a

  DEALLOCATE(variance_p)

  ! *** Only on PE 0 ***
  pe0: IF (mype_filter_atm == 0) THEN
    ! total estimated RMS error
    DO i = 1, dim_state_atm
      rmserror_est = rmserror_est + variance(i)
    ENDDO
    rmserror_est = SQRT(rmserror_est / dim_state_atm)
  END IF pe0

  ! *** Compute true variances
  ALLOCATE(truefield_p(dim_p))
  ALLOCATE(truevariance_p(dim_p))
  ALLOCATE(truevariance(dim_state_atm))

  truefield_p(:) = 1.0
  DO i = 1, ABS(step)
    truefield_p(:) = truefield_p(:) + 1.0 * dt_atm
  END DO

  ! Add analysis state increment if called directly after analysis
  ALLOCATE(stateinc_p(dim_p))
  stateinc_p = state_p
  IF (incremental_atm == 1 .AND. step > 0) THEN
    CALL PDAF_add_increment(dim_p, stateinc_p)
  END IF

  truevariance_p(:) = 0.0
  DO j = 1, dim_p
    truevariance_p(j) = truevariance_p(j) &
                        + (stateinc_p(j) - truefield_p(j)) &
                       * (stateinc_p(j)  -truefield_p(j))
  END DO

  DEALLOCATE(stateinc_p)

  ! *** assemble global variance vector on filter PE 0
  PE0_b: IF (mype_filter_atm /= 0) THEN

    ! send sub-fields from PEs /=0
    CALL MPI_send(truevariance_p(1 : dim_p), dim_p, &
                  MPI_DOUBLE_PRECISION, 0, mype_filter_atm, COMM_filter_atm, MPIerr)

  ELSE PE0_b
    ! receive and assemble variance field
    ! On PE 0 init variance directly
    truevariance(1 : dim_p) = truevariance_p(1 : dim_p)

    ! Receive part of variance field from PEs > 0 into
    ! correct part of global variance
    offset = 0

    DO i = 2, npes_filter_atm
      ! Increment offset
      offset = offset + local_dims_atm(i - 1)
      ! Receive variance part
      CALL MPI_recv(truevariance(1 + offset : local_dims_atm(i) + offset), &
                                 local_dims_atm(i), MPI_DOUBLE_PRECISION, &
                                 i - 1, i - 1, COMM_filter_atm, MPIstatus, MPIerr)
    END DO
  END IF PE0_b

  pe0a: IF (mype_filter_atm == 0) THEN

    ! total true RMS error
    DO i = 1, dim_state_atm
      rmserror_true = rmserror_true + truevariance(i)
    ENDDO
    rmserror_true = SQRT(rmserror_true / dim_state_atm)

    ! deallocate fields
    DEALLOCATE(truefield_p, truevariance, truevariance_p)

  END IF pe0a

! *****************
! *** Screen IO ***
! *****************

  ! Output RMS errors given by sampled covar matrix
  IF (mype_filter_atm == 0) THEN
    rmserror_rel = (rmserror_true - rmserror_est) / rmserror_true
    WRITE (*, '(12x, a, es12.4)') &
              'RMS error according to sampled variance: ', rmserror_est
    WRITE (*, '(15x, a, es12.4)') &
              'RMS error according to true variance: ', rmserror_true
    WRITE (*, '(14x, a, es12.4)') &
              'Relative underestimation of variances: ', rmserror_rel
  END IF

  IF (dim_lag_atm > 0 .AND. step > 0) THEN
    CALL compute_rms_smoother_atm(step, dim_lag_atm, dim_p, dim_ens, state_p)
  END IF


! ********************
! *** finishing up ***
! ********************

  DEALLOCATE(variance)

END IF

END SUBROUTINE prepoststep_ens_pdaf_atm
#endif

END MODULE mod_prepoststep_ens_pdaf
