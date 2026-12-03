!$Id: init_parallel_pdaf.F90 80 2019-02-09 15:30:15Z lnerger $
!BOP
!
! !ROUTINE: init_parallel_pdaf --- Initialize communicators for PDAF
!
! !INTERFACE:
MODULE mod_init_parallel_pdaf

  IMPLICIT NONE
  SAVE

  CONTAINS
SUBROUTINE init_parallel_pdaf_ocn(dim_ens, screen, ens_size, in_task_id, ocean_pelist, oceanpe_flag)

! !DESCRIPTION:
! Parallelization routine for a model with 
! attached PDAF. The subroutine is called in 
! the main program subsequently to the 
! initialization of MPI. It initializes
! MPI communicators for the model tasks, filter 
! tasks and the coupling between model and
! filter tasks. In addition some other variables 
! for the parallelization are initialized.
! The communicators and variables are handed
! over to PDAF in the call to 
! PDAF\_filter\_init.
!
! 3 Communicators are generated:\\
! - COMM\_filter: Communicator in which the
!   filter itself operates\\
! - COMM\_model: Communicators for parallel
!   model forecasts\\
! - COMM\_couple: Communicator for coupling
!   between models and filter\\
! Other variables that have to be initialized are:\\
! - filterpe_ocn - Logical: Does the PE execute the 
! filter?\\
! - my\_ensemble - Integer: The index of the PE's 
! model task\\
! - local\_npes\_model - Integer array holding 
! numbers of PEs per model task
!
! For COMM\_filter and COMM\_model also
! the size of the communicators (npes\_filter and 
! npes\_model) and the rank of each PE 
! (mype\_filter, mype\_model) are initialized. 
! These variables can be used in the model part 
! of the program, but are not handed over to PDAF.
!
! This variant is for a domain decomposed 
! model.
!
! NOTE: 
! This is a template that is expected to work 
! with many domain-decomposed models. However, 
! it might be necessary to adapt the routine 
! for a particular model. Inportant is that the
! communicator COMM_model_ocn equals the communicator 
! used in the model. If one plans to run a parallel 
! ensemble forecast (that is using multiple model
! tasks), COMM_model_ocn cannot be mpp_comm_private! Thus,
! if the model uses mpp_comm_private it has to be
! replaced by an alternative communicator named,
! e.g., COMM_model_ocn.
!
! !REVISION HISTORY:
! 2004-11 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
! wjj: masked (2026-10-15), USE block (hcjung-marked) replaced; mpp_comm_private/ncpus_*/local_npes_model_ocn no longer used
!  USE mod_parallel, &
!!hcjung
!        ONLY:  mype_model_ocn, npes_model_ocn,&
!               COMM_model_ocn, mype_filter_ocn, npes_filter_ocn, COMM_filter_ocn, filterpe_ocn, &
!               n_modeltasks_ocn, local_npes_model_ocn, task_id_ocn, COMM_couple_ocn, MPIerr, &
!               ncpus_atm, ncpus_ocn, modelpe_ocn, MPI_UNDEFINED, mype_couple_ocn, npes_couple_ocn
!  USE mpp_mod, only: mpp_comm_private, npes, pe
!!hcjung
  USE mod_parallel, ONLY: mype_model_ocn, npes_model_ocn, COMM_model_ocn, &          ! wjj: added (2026-10-15)
       mype_filter_ocn, npes_filter_ocn, COMM_filter_ocn, filterpe_ocn, modelpe_ocn, &
       n_modeltasks_ocn, task_id_ocn, COMM_couple_ocn, mype_couple_ocn, npes_couple_ocn, &
       MPIerr, MPI_UNDEFINED, MPI_COMM_WORLD, MPI_COMM_NULL
!  USE mpp_mod, ONLY: pe                                                             ! wjj: added (2026-10-15)
  USE mpp_mod, ONLY: mpp_pe  ! wjj: modified (2026-10-15), ESM4.5 FMS mpp_mod does not make 'pe' public (build error #6580); world rank from mpp_pe()
  USE PDAF, ONLY: PDAF3_init_parallel, PDAF_abort                                   ! wjj: added (2026-10-15)

  IMPLICIT NONE    

! !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_ens ! Ensemble size or number of EOFs (only SEEK)
  ! Often dim_ens=0 when calling this routine, because the real ensemble size
  ! is initialized later in the program. For dim_ens=0 no consistency check
  ! for ensemble size with number of model tasks is performed.
  INTEGER, INTENT(in)    :: screen ! Whether screen information is shown
  INTEGER, INTENT(IN) :: ens_size
  INTEGER, INTENT(IN) :: in_task_id
  INTEGER, DIMENSION(:), INTENT(IN) :: ocean_pelist
  LOGICAL, INTENT(IN) :: oceanpe_flag
  INTEGER :: COMM_ens_ocn, mype_world, color_ens  ! wjj: added (2026-10-15)
  INTEGER :: pe  ! wjj: added (2026-10-15), local copy of mpp_pe() (FMS PE number = MPI_COMM_WORLD rank)

! !CALLING SEQUENCE:
! Called by: main program
! Calls: MPI_Comm_size
! Calls: MPI_Comm_rank
! Calls: MPI_Comm_split
! Calls: MPI_Barrier
!EOP

  ! local variables
  INTEGER :: i, j               ! Counters
  INTEGER :: COMM_ensemble      ! Communicator of all PEs doing model tasks
  INTEGER :: mype_ens, npes_ens ! rank and size in COMM_ensemble
  INTEGER :: my_color, color_couple ! Variables for communicator-splitting 
  INTEGER :: t_id 

  pe = mpp_pe()  ! wjj: added (2026-10-15)
  n_modeltasks_ocn = ens_size
  filterpe_ocn = .FALSE.
  modelpe_ocn = .FALSE.

! wjj: masked (2026-10-15), 4.1 manual communicator split (MPI_Comm_split x3) replaced by PDAF3_init_parallel (decision 1), unmodified PDAF V3.1.3;
!      hcjung-marked parts inside (USE block, task_id loop, print condition, 'check 20240326' line) removed with it
!   COMM_model_ocn=0
!   ! *** Check consistency of number of parallel ensemble tasks ***
!   consist1: IF (n_modeltasks_ocn > npes) THEN
!      ! *** # parallel tasks is set larger than available PEs ***
!      n_modeltasks_ocn = npes
!      IF (pe == ncpus_ocn) WRITE (*, '(3x, a)') & !!hcjung
!           '!!! Resetting number of parallel ensemble tasks to total number of PEs!'
!   END IF consist1
!   IF (dim_ens > 0) THEN
!      ! Check consistency with ensemble size
!      consist2: IF (n_modeltasks_ocn > dim_ens) THEN
!         ! # parallel ensemble tasks is set larger than ensemble size
!         n_modeltasks_ocn = dim_ens
!         IF (pe == ncpus_ocn) WRITE (*, '(5x, a)') &
!              '!!! Resetting number of parallel ensemble tasks to number of ensemble states!'
!      END IF consist2
!   END IF
! 
!   ! ***              COMM_ENSEMBLE                ***
!   ! *** Generate communicator for ensemble runs   ***
!   ! *** only used to generate model communicators ***
!   COMM_ensemble = mpp_comm_private
!   npes_ens = npes 
!   mype_ens = pe
! 
!   ! ***              COMM_MODEL               ***
!   ! *** Generate communicators for model runs ***
!   ! *** (Split COMM_ENSEMBLE)                 ***
! !!hcjung
!   task_id_ocn=0
!   DO j = ocean_pelist(1), ocean_pelist(ncpus_ocn)
!     IF (mype_ens == j) THEN
!       task_id_ocn = in_task_id
!     END IF
!   END DO
!   IF (task_id_ocn .EQ. in_task_id) THEN
!     t_id = task_id_ocn
!   END IF
!   IF ( .NOT. oceanpe_flag ) THEN
!     t_id = MPI_UNDEFINED
!   END IF
! 
!   CALL MPI_Comm_split(COMM_ensemble, t_id , mype_ens, &
!        COMM_model_ocn, MPIerr)
! 
! IF ( oceanpe_flag ) THEN
!   IF ( t_id .EQ. 1 ) THEN
!     filterpe_ocn = .TRUE.
!     modelpe_ocn = .TRUE.
!   ELSE IF ( t_id .NE. 0 .AND. t_id .NE. MPI_UNDEFINED ) THEN
!     filterpe_ocn = .FALSE.
!     modelpe_ocn = .TRUE.
!   END IF
! 
!   IF ( modelpe_ocn ) THEN
!     ! *** Re-initialize PE informations   ***
!     ! *** according to model communicator ***
!     CALL MPI_Comm_Size(COMM_model_ocn, npes_model_ocn, MPIerr)
!     CALL MPI_Comm_Rank(COMM_model_ocn, mype_model_ocn, MPIerr)
!  
!     if (screen > 1) then
!       write (*,*) 'MODEL: mype(w)= ', pe, '; model task: ', t_id, &
!            '; mype(m)= ', mype_model_ocn, '; npes(m)= ', npes_model_ocn
!     end if
!   END IF
! 
!   IF ( filterpe_ocn ) THEN
!     my_color = t_id
!   ELSE
!     my_color = MPI_UNDEFINED
!   END IF
! 
!   ! ***         COMM_FILTER                 ***
!   ! *** Generate communicator for filter    ***
!   ! *** For simplicity equal to COMM_couple_ocn ***
!   CALL MPI_Comm_split(COMM_model_ocn, my_color, mype_ens, &
!        COMM_filter_ocn, MPIerr)
! 
!   IF ( filterpe_ocn ) THEN
!     ! *** Initialize PE informations         ***
!     ! *** according to coupling communicator ***
!     CALL MPI_Comm_Size(COMM_filter_ocn, npes_filter_ocn, MPIerr)
!     CALL MPI_Comm_Rank(COMM_filter_ocn, mype_filter_ocn, MPIerr)
! 
!     IF (screen > 1) THEN
!       WRITE (*,*) 'FILTER: mype(w)= ', pe, '; mype(f)= ', mype_filter_ocn, '; npes(f)= ', npes_filter_ocn
!     END IF
! !  END IF !!hcjung check 20240326
!   ELSE
!     mype_filter_ocn = MPI_UNDEFINED
!   END IF
! 
! END IF
! 
!   ! ***              COMM_COUPLE                 ***
!   ! *** Generate communicators for communication ***
!   ! *** between model and filter PEs             ***
!   ! *** (Split COMM_ENSEMBLE)                    ***
! 
!   IF (filterpe_ocn) THEN
!     color_couple = mype_filter_ocn + 1
!   ELSE IF (modelpe_ocn) THEN
!     color_couple = mype_model_ocn + 1
!   ELSE
!     color_couple = MPI_UNDEFINED
!   END IF
! 
!   CALL MPI_Comm_split(COMM_ensemble, color_couple, mype_ens, &
!        COMM_couple_ocn, MPIerr)
! 
! 
! IF ( oceanpe_flag ) THEN
!   ! *** Initialize PE informations         ***
!   ! *** according to coupling communicator ***
!   IF (modelpe_ocn) THEN 
!     CALL MPI_Comm_Size(COMM_couple_ocn, npes_couple_ocn, MPIerr)
!     CALL MPI_Comm_Rank(COMM_couple_ocn, mype_couple_ocn, MPIerr)
!   END IF
! 
!   IF (modelpe_ocn) THEN
!   IF (screen > 0) THEN
!     IF (pe == ocean_pelist(1) .and. t_id .eq. 1 ) THEN
!         WRITE (*, '(/18x, a)') 'PE configuration:'
!         WRITE (*, '(2x, a6, a9, a10, a14, a13, /2x, a5, a9, a7, a7, a7, a7, a7, /2x, a)') &
!              'world', 'filter', 'model', 'couple', 'filterPE', &
!              'rank', 'rank', 'task', 'rank', 'task', 'rank', 'T/F', &
!              '----------------------------------------------------------'
!      END IF
! 
! !     CALL MPI_Barrier(COMM_model_ocn, MPIerr)
!      
!      WRITE (*, '(2x, i4, 4x, i4, 4x, i3, 4x, i3, 4x, i3, 4x, i3, 5x, l3)') &
!             pe, mype_filter_ocn, t_id, mype_model_ocn, color_couple, &
!             mype_couple_ocn, filterpe_ocn
!   END IF
!   END IF 
! END IF
! 
!   CALL MPI_Barrier(mpp_comm_private, MPIerr)

  ! wjj: added (2026-10-15), ESM4.5-PDAF V3.1.3 communicators (decision 1; design D1-D5)
  COMM_model_ocn  = MPI_COMM_NULL
  COMM_filter_ocn = MPI_COMM_NULL
  COMM_couple_ocn = MPI_COMM_NULL
  task_id_ocn = 0
  IF (ens_size < 1) THEN
     WRITE (*,*) 'ERROR init_parallel_pdaf_ocn: ens_size < 1, PE ', pe
     CALL PDAF_abort(1)
  END IF

  ! D1: ocean-ensemble communicator (ocean PEs of all members, key = world rank;
  !     FMS layout [atm 1..N][ocn 1..N] gives contiguous member blocks)
  IF (oceanpe_flag) THEN
     color_ens = 1
  ELSE
     color_ens = MPI_UNDEFINED
  END IF
  CALL MPI_Comm_rank(MPI_COMM_WORLD, mype_world, MPIerr)
  CALL MPI_Comm_split(MPI_COMM_WORLD, color_ens, mype_world, COMM_ens_ocn, MPIerr)

  IF (oceanpe_flag) THEN
     ! D2: PDAF3 parallelization; COMM_model_ocn in = ocean-ensemble comm, out = member comm
     COMM_model_ocn = COMM_ens_ocn
     CALL MPI_Comm_rank(COMM_model_ocn, mype_model_ocn, MPIerr)
     CALL MPI_Comm_size(COMM_model_ocn, npes_model_ocn, MPIerr)
     CALL PDAF3_init_parallel(screen, 0, 1, ens_size, n_modeltasks_ocn, &
          COMM_model_ocn, mype_model_ocn, npes_model_ocn, &
          COMM_filter_ocn, mype_filter_ocn, npes_filter_ocn, task_id_ocn)

     ! D3: PDAF member/rank must match FMS member/ocean pelist (checked at run time)
     IF (task_id_ocn /= in_task_id .OR. npes_model_ocn /= SIZE(ocean_pelist) .OR. &
         mype_model_ocn /= pe - ocean_pelist(1)) THEN
        WRITE (*,*) 'ERROR init_parallel_pdaf_ocn: PDAF/FMS mismatch, pe=', pe, &
             ' task_id(PDAF,FMS)=', task_id_ocn, in_task_id, &
             ' npes_model(PDAF,FMS)=', npes_model_ocn, SIZE(ocean_pelist), &
             ' mype_model(PDAF,FMS)=', mype_model_ocn, pe - ocean_pelist(1)
        CALL PDAF_abort(1)
     END IF

     ! D5: flags as in 4.1
     modelpe_ocn  = .TRUE.
     filterpe_ocn = (task_id_ocn == 1)
     IF (.NOT. filterpe_ocn) mype_filter_ocn = MPI_UNDEFINED

     ! D4: COMM_couple_ocn for MOM.F90 SLOT-4 (same model rank across members; member 1 -> rank 0)
     CALL MPI_Comm_split(COMM_ens_ocn, mype_model_ocn + 1, task_id_ocn, COMM_couple_ocn, MPIerr)
     CALL MPI_Comm_size(COMM_couple_ocn, npes_couple_ocn, MPIerr)
     CALL MPI_Comm_rank(COMM_couple_ocn, mype_couple_ocn, MPIerr)

     IF (screen > 0) WRITE (*,'(a,i6,a,i3,a,i5,a,i5,a,i3,a,l2)') &
          'PDAF-OCN pe=', pe, ' task=', task_id_ocn, ' mype_model=', mype_model_ocn, &
          ' mype_filter=', mype_filter_ocn, ' mype_couple=', mype_couple_ocn, ' filterpe=', filterpe_ocn
  END IF

  CALL MPI_Barrier(MPI_COMM_WORLD, MPIerr)

! ******************************************************************************
! *** Initialize model equivalents to COMM_model_ocn, npes_model_ocn, and mype_model_ocn ***
! ******************************************************************************

  ! If the names of the variables for COMM_model_ocn, npes_model_ocn, and 
  ! mype_model_ocn are different in the numerical model, the 
  ! model-internal variables should be initialized at this point.

END SUBROUTINE init_parallel_pdaf_ocn



! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE init_parallel_pdaf_atm(dim_ens, screen, ens_size, in_task_id, atmos_pelist, atmospe_flag)

  USE mod_parallel, &
        ONLY:  mype_model_atm, npes_model_atm,&
               COMM_model_atm, mype_filter_atm, npes_filter_atm, COMM_filter_atm, filterpe_atm, &
               n_modeltasks_atm, local_npes_model_atm, task_id_atm, COMM_couple_atm, MPIerr, &
               ncpus_atm, ncpus_atm, modelpe_atm, MPI_UNDEFINED, mype_couple_atm, npes_couple_atm
  USE mpp_mod, only: mpp_comm_private, npes, pe

  IMPLICIT NONE

  !ARGUMENTS:
  INTEGER, INTENT(in) :: dim_ens ! Ensemble size or number of EOFs (only SEEK)
  INTEGER, INTENT(in) :: screen ! Whether screen information is show
  INTEGER, INTENT(IN) :: ens_size
  INTEGER, INTENT(IN) :: in_task_id
  INTEGER, DIMENSION(:), INTENT(IN) :: atmos_pelist
  LOGICAL, INTENT(IN) :: atmospe_flag

  ! local variables
  INTEGER :: i, j               ! Counters
  INTEGER :: COMM_ensemble      ! Communicator of all PEs doing model tasks
  INTEGER :: mype_ens, npes_ens ! rank and size in COMM_ensemble
  INTEGER :: my_color, color_couple ! Variables for communicator-splitting
  INTEGER :: t_id

  n_modeltasks_atm = ens_size
  filterpe_atm = .FALSE.
  modelpe_atm = .FALSE.

  COMM_model_atm=0
  ! *** Check consistency of number of parallel ensemble tasks ***
  consist1: IF (n_modeltasks_atm > npes) THEN
  ! *** # parallel tasks is set larger than available PEs ***
    n_modeltasks_atm = npes
    IF (pe == ncpus_atm) WRITE (*, '(3x, a)') & !!hcjung
      '!!! Resetting number of parallel ensemble tasks to total number of PEs!'
    END IF consist1
    IF (dim_ens > 0) THEN
     ! Check consistency with ensemble size
      consist2: IF (n_modeltasks_atm > dim_ens) THEN
        ! # parallel ensemble tasks is set larger than ensemble size
        n_modeltasks_atm = dim_ens
        IF (pe == ncpus_atm) WRITE (*, '(5x, a)') &
          '!!! Resetting number of parallel ensemble tasks to number of ensemble states!'
      END IF consist2
    END IF

! ***              COMM_ENSEMBLE                ***
! *** Generate communicator for ensemble runs   ***
! *** only used to generate model communicators ***
  COMM_ensemble = mpp_comm_private
  npes_ens = npes
  mype_ens = pe

! ***              COMM_MODEL               ***
! *** Generate communicators for model runs ***
! *** (Split COMM_ENSEMBLE)                 ***
  task_id_atm=0
  DO j = atmos_pelist(1), atmos_pelist(ncpus_atm)
    IF (mype_ens == j) THEN
      task_id_atm = in_task_id
    END IF
  END DO
  IF (task_id_atm .EQ. in_task_id) THEN
    t_id = task_id_atm
  END IF
  IF ( .NOT. atmospe_flag ) THEN
    t_id = MPI_UNDEFINED
  END IF

  CALL MPI_Comm_split(COMM_ensemble, t_id , mype_ens, &
                      COMM_model_atm, MPIerr)

IF ( atmospe_flag ) THEN
  IF ( t_id .EQ. 1 ) THEN
    filterpe_atm = .TRUE.
    modelpe_atm = .TRUE.
  ELSE IF ( t_id .NE. 0 .AND. t_id .NE. MPI_UNDEFINED ) THEN
    filterpe_atm = .FALSE.
    modelpe_atm = .TRUE.
  END IF

  IF ( modelpe_atm ) THEN
    ! *** Re-initialize PE informations   ***
    ! *** according to model communicator ***
    CALL MPI_Comm_Size(COMM_model_atm, npes_model_atm, MPIerr)
    CALL MPI_Comm_Rank(COMM_model_atm, mype_model_atm, MPIerr)

    if (screen > 1) then
      write (*,*) 'MODEL: mype(w)= ', pe, '; model task: ', t_id, &
                  '; mype(m)= ', mype_model_atm, '; npes(m)= ', npes_model_atm
    end if
  END IF

  IF ( filterpe_atm ) THEN
    my_color = t_id
  ELSE
    my_color = MPI_UNDEFINED
  END IF

  ! ***         COMM_FILTER                 ***
  ! *** Generate communicator for filter    ***
  ! *** For simplicity equal to COMM_couple_atm ***
  CALL MPI_Comm_split(COMM_model_atm, my_color, mype_ens, &
                      COMM_filter_atm, MPIerr)

  IF ( filterpe_atm ) THEN
    ! *** Initialize PE informations         ***
    ! *** according to coupling communicator ***
    CALL MPI_Comm_Size(COMM_filter_atm, npes_filter_atm, MPIerr)
    CALL MPI_Comm_Rank(COMM_filter_atm, mype_filter_atm, MPIerr)

    IF (screen > 1) THEN
      WRITE (*,*) 'FILTER: mype(w)= ', pe, '; mype(f)= ', mype_filter_atm, '; npes(f)= ', npes_filter_atm
    END IF
!  END IF !!hcjung check 20240326
  ELSE
    mype_filter_atm = MPI_UNDEFINED
  END IF
END IF

  ! ***              COMM_COUPLE                 ***
  ! *** Generate communicators for communication ***
  ! *** between model and filter PEs             ***
  ! *** (Split COMM_ENSEMBLE)                    ***

  IF (filterpe_atm) THEN
    color_couple = mype_filter_atm + 1
  ELSE IF (modelpe_atm) THEN
    color_couple = mype_model_atm + 1
  ELSE
    color_couple = MPI_UNDEFINED
  END IF

  CALL MPI_Comm_split(COMM_ensemble, color_couple, mype_ens, &
                      COMM_couple_atm, MPIerr)


IF ( atmospe_flag ) THEN
  ! *** Initialize PE informations         ***
  ! *** according to coupling communicator ***
  IF (modelpe_atm) THEN
    CALL MPI_Comm_Size(COMM_couple_atm, npes_couple_atm, MPIerr)
    CALL MPI_Comm_Rank(COMM_couple_atm, mype_couple_atm, MPIerr)
  END IF

  IF (modelpe_atm) THEN
    IF (screen > 0) THEN
      IF (pe == atmos_pelist(1) .and. t_id .eq. 1 ) THEN
        WRITE (*, '(/18x, a)') 'PE configuration:'
        WRITE (*, '(2x, a6, a9, a10, a14, a13, /2x, a5, a9, a7, a7, a7, a7, a7, /2x, a)') &
                  'world', 'filter', 'model', 'couple', 'filterPE', &
                  'rank', 'rank', 'task', 'rank', 'task', 'rank', 'T/F', &
                  '----------------------------------------------------------'
      END IF

      WRITE (*, '(2x, i4, 4x, i4, 4x, i3, 4x, i3, 4x, i3, 4x, i3, 5x, l3)') &
                pe, mype_filter_atm, t_id, mype_model_atm, color_couple, &
                mype_couple_atm, filterpe_atm
    END IF
  END IF
END IF

  CALL MPI_Barrier(mpp_comm_private, MPIerr)

END SUBROUTINE init_parallel_pdaf_atm
#endif

END MODULE mod_init_parallel_pdaf
