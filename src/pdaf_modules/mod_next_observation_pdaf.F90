MODULE mod_next_observation_pdaf
!$Id: next_observation_pdaf.F90 80 2019-02-09 15:30:15Z lnerger $
!BOP
!
! !ROUTINE: next_observation_pdaf --- Initialize information on next observation
!
! !INTERFACE:
USE time_manager_mod,        ONLY: increment_time, get_date, get_time  ! wjj: modified (2026-10-15), get_time added

IMPLICIT NONE
SAVE

CONTAINS

SUBROUTINE next_observation_pdaf_ocn(stepnow, nsteps, doexit, time)

! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: SEEK/SEIK/EnKF/LSEIK/ETKF/LETKF/ESTKF/LESTKF
!
! The subroutine is called before each forecast phase
! by PDAF\_get\_state. It has to initialize the number 
! of time steps until the next available observation 
! (nsteps) and the current model time (time). In 
! addition the exit flag (exit) has to be initialized.
! It indicates if the data assimilation process is 
! completed such that the ensemble loop in the model 
! routine can be exited.
!
! The routine is called by all processes. 
!         
! Version for the dummy model. Identical for
! mode- and domain-decomposition .
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  USE mod_assimilation, &
       ONLY: delt_obs_ocn, mod_time => time_ocn, assim_var_flag
  USE mod_model, &
       ONLY: dt_ocn, step_final_ocn
  USE mod_parallel, &
       ONLY: mype_model_ocn, task_id_ocn  ! wjj: modified (2026-10-15), task_id_ocn added for print
!       ONLY: mype_world
  USE mod_model, ONLY: pdaftime_ocn  ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in)  :: stepnow  ! Number of the current time step
  INTEGER, INTENT(out) :: nsteps   ! Number of time steps until next obs
  INTEGER, INTENT(out) :: doexit   ! Whether to exit forecasting (1 for exit)
  REAL, INTENT(out)    :: time     ! Current model (physical) time

  INTEGER :: tsec, tday, yy, mo, dd, hh, mi, ss  ! wjj: added (2026-10-15)


! !CALLING SEQUENCE:
! Called by: PDAF_get_state   (as U_next_obs)
!EOP


! *************************************************************
! *** Determine number of time steps until next observation ***
! *************************************************************
!  IF (stepnow < step_final_ocn) THEN
!     nsteps = delt_obs_ocn
!  ELSE
!     nsteps = 0
!  END IF
!
!  ! *** Set current physical time ***
!  time = mod_time
!  ! *** Set time index of next observation ***
!  ! *** With MOD_TIME we pre-set the time  ***
!  ! *** index for use for IO via module    ***
!  ! *** MOD_ASSIMILATION such that the     ***
!  ! *** forecast time is correct in IO     ***
!  mod_time = mod_time + REAL(nsteps) * dt_ocn
!
!! *************************************
!! *** Dimension of next observation ***
!! *************************************
!  setexit: IF (stepnow == step_final_ocn) THEN
!    ! Already at final time step
!     IF (mype_model_ocn == 0) WRITE (*, '(i7, 3x, a)') &
!          stepnow,'No more observations, exit filtering'
!     doexit = 1
!  ELSE IF (stepnow + nsteps < step_final_ocn) THEN setexit
!     ! Next observation ahead
!     IF (mype_model_ocn == 0) WRITE (*, '(i7, 3x, a, i7)') &
!         stepnow, 'Next observation at time step', stepnow + nsteps
!     doexit = 0
!  ELSE IF (stepnow + nsteps == step_final_ocn) THEN setexit
!     ! Final observation ahead
!     IF (mype_model_ocn == 0) WRITE (*, '(i7, 3x, a, i7)') &
!         stepnow, 'Final observation at time step', stepnow + nsteps
!     doexit = 0
!  ELSE IF (stepnow < step_final_ocn) THEN setexit
!     ! Only forecasting requested
!     ! reset time steps and MOD_TIME
!!     nsteps = step_final_ocn - stepnow
!     mod_time = mod_time - REAL(nsteps) * dt_ocn + REAL(step_final_ocn - stepnow) * dt_ocn
!     nsteps = step_final_ocn - stepnow
!     doexit = 0
!     IF (mype_model_ocn == 0) WRITE (*, '(i7, 3x, a, i7)') &
!         stepnow, 'No more observations, evolve up to time step', stepnow + nsteps
!  END IF setexit

! wjj: modified (2026-10-15), B plan: MOM.F90 calls PDAF3_assimilate only at analysis steps
!      (MOD(nstep_ocn, delt_obs_ocn)), once per variable -> every call must be an analysis: nsteps = 1.
!      stepnow (= PDAF step_obs) counts calls, not model steps -> step_final_ocn checks dropped.
!      time: model time in seconds from pdaftime_ocn (set in MOM.F90: SLOT-6 before init, PDAF block each step;
!      SLOT-6 value assumed = current model time, checked at E-2 by the print below)
  nsteps = 1
  doexit = 0
  CALL get_time(pdaftime_ocn, tsec, tday)
  time = REAL(tday) * 86400.0 + REAL(tsec)
  mod_time = time
  IF (mype_model_ocn == 0) THEN
     CALL get_date(pdaftime_ocn, yy, mo, dd, hh, mi, ss)
     WRITE (*,'(a,i3,a,i8,a,i5.4,5(1x,i2.2))') 'PDAF-OCN next_obs task=', task_id_ocn, &
          ' stepnow=', stepnow, ' date=', yy, mo, dd, hh, mi, ss
  END IF

END SUBROUTINE next_observation_pdaf_ocn



! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE next_observation_pdaf_atm(stepnow, nsteps, doexit, time)

  USE mod_assimilation, ONLY: delt_obs_atm, mod_time => time_atm
  USE mod_model,        ONLY: dt_atm, step_final_atm
  USE mod_parallel,     ONLY: mype_model_atm

  IMPLICIT NONE

  !ARGUMENTS:
  INTEGER, INTENT(in)  :: stepnow  ! Number of the current time step
  INTEGER, INTENT(out) :: nsteps   ! Number of time steps until next obs
  INTEGER, INTENT(out) :: doexit   ! Whether to exit forecasting (1 for exit)
  REAL, INTENT(out)    :: time     ! Current model (physical) time

  IF (stepnow < step_final_atm) THEN
    nsteps = delt_obs_atm   ! This assumes a constant time step interval
  ELSE
    nsteps = 0
  END IF

  time = mod_time

  mod_time = mod_time + REAL(nsteps) * dt_atm

  ! *************************************
  ! *** Dimension of next observation ***
  ! *************************************
  setexit: IF (stepnow == step_final_atm) THEN
  ! Already at final time step
    IF (mype_model_atm == 0) WRITE (*, '(i7, 3x, a)') &
            stepnow,'No more observations, exit filtering'
      doexit = 1
    ELSE IF (stepnow + nsteps < step_final_atm) THEN setexit
      ! Next observation ahead
      IF (mype_model_atm == 0) WRITE (*, '(i7, 3x, a, i7)') &
            stepnow, 'Next observation at time step', stepnow + nsteps
        doexit = 0
    ELSE IF (stepnow + nsteps == step_final_atm) THEN setexit
      ! Final observation ahead
      IF (mype_model_atm == 0) WRITE (*, '(i7, 3x, a, i7)') &
            stepnow, 'Final observation at time step', stepnow + nsteps
        doexit = 0
    ELSE IF (stepnow < step_final_atm) THEN setexit
      ! Only forecasting requested
      ! reset time steps and MOD_TIME
      !     nsteps = step_final_atm - stepnow
      mod_time = mod_time - REAL(nsteps) * dt_atm + REAL(step_final_atm - stepnow) * dt_atm
      nsteps = step_final_atm - stepnow
      doexit = 0
      IF (mype_model_atm == 0) WRITE (*, '(i7, 3x, a, i7)') &
            stepnow, 'No more observations, evolve up to time step', stepnow + nsteps
    END IF setexit

END SUBROUTINE next_observation_pdaf_atm
#endif


END MODULE mod_next_observation_pdaf
