!$Id: mod_parallel.F90 705 2009-05-26 13:13:30Z lnerger $
!BOP
!
! !MODULE:
MODULE mod_parallel

! !DESCRIPTION:
! This modules provides variables for the MPI parallelization
! to be shared between model-related routines. The are variables
! that are used in the model, even without PDAF and additional
! variables that are only used, if data assimialtion with PDAF
! is performed.
! In addition methods to initialize and finalize MPI are provided.
! The initialization routine is only for the model itself, the 
! more complex initialization of communicators for xecution with
! PDAF is peformed in init\_parallel\_pdaf.
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  IMPLICIT NONE
  SAVE 

  INCLUDE 'mpif.h' 

! !PUBLIC DATA MEMBERS:
  INTEGER :: ncpus_atm, ncpus_ocn !!case in GFDL-ESM4


  ! Basic variables for model state integrations
  INTEGER :: COMM_model_ocn  ! MPI communicator for model tasks
  INTEGER :: mype_model_ocn  ! PE rank in COMM_model
  INTEGER :: npes_model_ocn  ! Number of PEs in COMM_model

  ! Additional variables for use with PDAF
  INTEGER :: n_modeltasks_ocn          ! Number of parallel model tasks 
!  INTEGER :: npes_world, mype_world   ! # PEs and PE rank in MPI_COMM_WORLD
  INTEGER :: COMM_filter_ocn ! MPI communicator for filter PEs 
  INTEGER :: mype_filter_ocn, npes_filter_ocn ! # PEs and PE rank in COMM_filter
  INTEGER :: COMM_couple_ocn ! MPI communicator for coupling filter and model
  INTEGER :: mype_couple_ocn, npes_couple_ocn
!  LOGICAL :: modelpe     ! Whether we are on a PE in a COMM_model
  LOGICAL :: filterpe_ocn    ! Whether we are on a PE in a COMM_filter
  LOGICAL :: modelpe_ocn
  INTEGER :: task_id_ocn     ! Index of my model task (1,...,n_modeltasks)
  INTEGER :: MPIerr      ! Error flag for MPI
  INTEGER :: MPIstatus(MPI_STATUS_SIZE)       ! Status array for MPI !!hcjung
  INTEGER, ALLOCATABLE :: local_npes_model_ocn(:) ! # PEs per ensemble
!EOP


! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
! !PUBLIC DATA MEMBERS:
  ! Basic variables for model state integrations
  INTEGER :: COMM_model_atm  ! MPI communicator for model tasks
  INTEGER :: mype_model_atm  ! PE rank in COMM_model
  INTEGER :: npes_model_atm  ! Number of PEs in COMM_model

  ! Additional variables for use with PDAF
  INTEGER :: n_modeltasks_atm          ! Number of parallel model tasks
  INTEGER :: COMM_filter_atm ! MPI communicator for filter PE
  INTEGER :: mype_filter_atm, npes_filter_atm ! # PEs and PE rank in COMM_filter
  INTEGER :: COMM_couple_atm ! MPI communicator for coupling filter and model
  INTEGER :: mype_couple_atm, npes_couple_atm
  LOGICAL :: filterpe_atm    ! Whether we are on a PE in a COMM_filter
  LOGICAL :: modelpe_atm
  INTEGER :: task_id_atm     ! Index of my model task (1,...,n_modeltasks)
  INTEGER, ALLOCATABLE :: local_npes_model_atm(:) ! # PEs per ensemble
#endif

CONTAINS

END MODULE mod_parallel
