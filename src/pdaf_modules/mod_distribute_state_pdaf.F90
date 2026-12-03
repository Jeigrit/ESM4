MODULE mod_distribute_state_pdaf

IMPLICIT NONE
SAVE

CONTAINS
!$Id: distribute_state_pdaf.F90 183 2019-07-03 15:23:03Z lnerger $
!BOP
!
! !ROUTINE: distribute_state_pdaf --- Initialize model fields from state vector
!
! !INTERFACE:
SUBROUTINE distribute_state_pdaf_ocn(dim_p, state_p)

! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: SEEK/SEIK/EnKF/LSEIK/ETKF/LETKF/ESTKF/LESTKF
!
! During the forecast phase of the filter this
! subroutine is called from PDAF\_get\_state
! supplying a model state which has to be evolved. 
! The routine has to initialize the fields of the 
! model (typically available through a module) from 
! the state vector of PDAF. With parallelization, 
! MPI communication might be required to 
! initialize all subdomains on the model PEs.
!
! The routine is executed by each process that is
! participating in the model integrations.
!
! For the dummy model and PDAF with domain
! decomposition the state vector and the model
! field are identical. Hence, the field array 
! is directly initialized from an ensemble 
! state vector by each model PE.
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  USE mod_model, &
       ONLY: field_ocn
  USE mod_assimilation, ONLY: assim_var_flag

  USE mod_parallel, ONLY: mype_model_ocn, task_id_ocn  ! wjj: modified (2026-10-15), task_id_ocn added for message
  USE PDAF, ONLY: PDAF_abort  ! wjj: added (2026-10-15)

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_p           ! PE-local state dimension
  REAL, INTENT(inout) :: state_p(dim_p)  ! PE-local state vector

! Local variables
  INTEGER :: i !Counter
  LOGICAL, SAVE :: first_call = .TRUE.   ! wjj: added (2026-10-15)

! !CALLING SEQUENCE:
! Called by: PDAF_get_state   (as U_dist_state)
!EOP


! *******************************************
! *** Initialize model fields from state  ***
! *** Each model PE 0 knows his sub-state ***
!********************************************

  ! Only overwrite field if no observation generation is done
!  IF ( assim_var_flag .EQ. 1 ) THEN !1=temp
!    field_t_ocn(:) = state_p(:)
!  ELSE IF ( assim_var_flag .EQ. 2 ) THEN !2=salt
!    field_s_ocn(:) = state_p(:)
!  END IF
! wjj: added (2026-10-15), field_ocn is allocated only inside the MOM.F90 PDAF block (SLOT-4).
!      First call = initial distribute from PDAF_init_forecast (assumed one call per PE in fully parallel
!      mode, dim_ens = n_modeltasks): skipped with a message. Any later call with unallocated field_ocn aborts.
  IF (.NOT. ALLOCATED(field_ocn)) THEN
     IF (first_call) THEN
        IF (mype_model_ocn == 0) WRITE (*,*) 'PDAF-OCN distribute_state: initial call skipped (field_ocn not allocated), task ', task_id_ocn
        first_call = .FALSE.
        RETURN
     ELSE
        WRITE (*,*) 'ERROR distribute_state_pdaf_ocn: field_ocn not allocated after initialization'
        CALL PDAF_abort(1)
     END IF
  END IF
  first_call = .FALSE.
  field_ocn(:) = state_p(:)

! *******************************
! *** distribute state fields ***
!********************************
  ! Nothing to be done here

END SUBROUTINE distribute_state_pdaf_ocn




! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE distribute_state_pdaf_atm(dim_p, state_p)

  USE mod_model, ONLY: field_atm
  USE mod_parallel, ONLY: mype_model_atm

  IMPLICIT NONE

  !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_p           ! PE-local state dimension
  REAL, INTENT(inout) :: state_p(dim_p)  ! PE-local state vector

  ! Local variables
  INTEGER :: i !Counter

  field_atm(:) = state_p(:)

END SUBROUTINE distribute_state_pdaf_atm
#endif


END MODULE mod_distribute_state_pdaf
