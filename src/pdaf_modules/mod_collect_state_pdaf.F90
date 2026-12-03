!$Id: collect_state_pdaf.F90 2136 2019-11-22 18:56:35Z lnerger $
!BOP
!
! !ROUTINE: collect_state_pdaf --- Initialize state vector from model fields
!
! !INTERFACE:
MODULE mod_collect_state_pdaf

  IMPLICIT NONE
  SAVE

CONTAINS

SUBROUTINE collect_state_pdaf_ocn(dim_p, state_p)

! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: SEEK/EnKF/SEIK/LSEIK/ETKF/LETKF/ESTKF/LESTKF
!
! This subroutine is called during the forecast 
! phase from PDAF\_put\_state\_X after the 
! propagation of each ensemble member. 
! The supplied state vector has to be initialized
! from the model fields (typically via a module). 
! With parallelization, MPI communication might be 
! required to initialize state vectors for all 
! subdomains on the model PEs. 
!
! The routine is executed by each process that is
! participating in the model integrations.
!
! !REVISION HISTORY:
! 2017-07 - Lars Nerger - Initial code for AWI-CM
! Later revisions - see svn log
!
! !USES:
  USE mod_parallel, ONLY: mype_model_ocn
!  USE mod_assim_pdaf, ONLY: offset
  USE mod_model, ONLY: field_ocn
  USE mod_assimilation, ONLY: assim_var_flag

  IMPLICIT NONE

! !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_p           ! PE-local state dimension
  REAL, INTENT(inout) :: state_p(dim_p)  ! local state vector

! !CALLING SEQUENCE:
! Called by: PDAF_put_state_X   (as U_coll_state)
!EOP

! Local variables
  INTEGER :: i   ! Counter
  
! *************************************************
! *** Initialize state vector from model fields ***
! *************************************************
!  IF ( assim_var_flag .EQ. 1 ) THEN !1=temp
!    state_p(:) = field_t_ocn(:)
!  ELSE IF ( assim_var_flag .EQ. 2 ) THEN !2=salt
!    state_p(:) = field_s_ocn(:)
!  END IF
   state_p(:) = field_ocn(:)

END SUBROUTINE collect_state_pdaf_ocn


! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE collect_state_pdaf_atm(dim_p, state_p)

  USE mod_parallel, ONLY: mype_model_atm
  USE mod_model, ONLY: field_atm
  USE mod_assimilation, ONLY: assim_var_flag_atm

  IMPLICIT NONE

  !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_p           ! PE-local state dimension
  REAL, INTENT(inout) :: state_p(dim_p)  ! local state vector

  !CALLING SEQUENCE:
  ! Called by: PDAF_put_state_X   (as U_coll_state)
  !EOP

  ! Local variables
  INTEGER :: i   ! Counter

  ! *************************************************
  ! *** Initialize state vector from model fields ***
  ! *************************************************

  state_p(:) = field_atm(:)

END SUBROUTINE collect_state_pdaf_atm
#endif


END MODULE mod_collect_state_pdaf
