MODULE mod_init_seik_pdaf

IMPLICIT NONE
SAVE

CONTAINS
!$Id: init_seik_pdaf.F90 80 2019-02-09 15:30:15Z lnerger $
!BOP
!
! !ROUTINE: init_seik_pdaf --- Initialize ensemble
!
! !INTERFACE:
SUBROUTINE init_seik_pdaf_ocn(filtertype, dim_p, dim_ens, state_p, Uinv, &
     ens_p, flag)

! !DESCRIPTION:
! User-supplied routine for PDAF.
! Used in the filters: SEIK/LSEIK/ETKF/LETKF/ESTKF/LESTKF
!
! The routine is called when the filter is
! initialized in PDAF\_filter\_init.  It has
! to initialize an ensemble of dim\_ens states
! by exact 2nd order sampling.
! State vectors of the form
!   $x_i = x + sqrt(dim\_ens-1) eofV (\Omega C^{-1})^T$
! fulfill the condition
!   $P = 1/(dim\_ens-1)  \sum_{i=1}^{dim\_ens} (x_i - x)(x_i - x)^T$
! The matrix is initialized in the form of
! singular values and singular vectors.
! The routine is called by all filter processes and 
! initializes the ensemble for the PE-local domain. The
! ensemble generation is performed by the routine
! PDAF_sampleens.
!
! This version is for the dummy model with domain 
! decomposition. This example first initializes 
! the full ensemble on the process with rank 0. 
! Subsequently, the sub-states are distributed 
! according to the domain decomposition.
! (See init\_seik\_dist() for a distributed 
! variant of the initialization.)
!
! !REVISION HISTORY:
! 2004-10 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
!  USE timer, &
!       ONLY: timeit
!  USE mod_memcount, &
!       ONLY: memcount
  USE mod_parallel, &
       ONLY: mype_model_ocn, npes_model_ocn, COMM_model_ocn, &
             COMM_couple_ocn, MPIerr, MPIstatus, task_id_ocn
  USE mod_model, &
       ONLY: local_dims_init_ocn, dim_state_init_ocn, dim_state_p_init_ocn, &
             field_init_ocn
! wjj: masked (2026-10-15), used only inside the USE_PDAF_ens block (not defined in ESM4.5); V1 module name
!  USE PDAF_interfaces_module, &
!       ONLY: PDAF_sampleens
  USE mod_collect_state_pdaf, ONLY: collect_state_pdaf_ocn
  USE mod_assimilation, ONLY: dim_ens_ocn
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_ocn

  IMPLICIT NONE

! wjj: masked (2026-10-15), used only inside the USE_PDAF_ens block (not defined in ESM4.5)
!  INCLUDE 'netcdf.inc'
!  INCLUDE 'mpif.h'

! !ARGUMENTS:
  INTEGER, INTENT(in) :: filtertype              ! Type of filter to initialize
  INTEGER, INTENT(in) :: dim_p                   ! PE-local state dimension
  INTEGER, INTENT(in) :: dim_ens                 ! Size of ensemble
  REAL, INTENT(inout) :: state_p(dim_p)          ! PE-local model state
  ! It is not necessary to initialize the array 'state_p' for SEIK. 
  ! It is available here only for convenience and can be used freely.
  REAL, INTENT(inout) :: Uinv(dim_ens-1,dim_ens-1) ! Array not referenced for SEIK
!  REAL, INTENT(out)   :: ens_p(dim_p, dim_ens)   ! PE-local state ensemble
  REAL, INTENT(inout) :: ens_p(dim_p, dim_ens)   ! PE-local state ensemble  ! wjj: modified (2026-10-15), PDAF V3 abstract interface init_ens_cb declares inout (build error #7066)
  INTEGER, INTENT(inout) :: flag                 ! PDAF status flag

! !CALLING SEQUENCE:
! Called by: PDAF_init    (as U_init_ens)
! Calls: PDAF_sampleens
! Calls: timeit
! Calls: memcount
! Calls: dgemm (BLAS)
! Calls: MPI_send 
! Calls: MPI_recv
!EOP

! *** local variables ***
  INTEGER :: i, j, col              ! counters
  INTEGER :: startp, endp
  INTEGER, SAVE :: allocflag = 0      ! Flag for memory counting
  REAL, ALLOCATABLE :: ens(:,:)       ! global ensemble
  REAL, ALLOCATABLE :: state(:)       ! global state vector
  REAL, ALLOCATABLE :: eofV(:,:), eofV_g(:,:)! matrix of eigenvectors V 
  REAL, ALLOCATABLE :: svals(:)       ! singular values
  REAL, ALLOCATABLE :: meanstate_g(:), meanstate(:) 
  REAL, ALLOCATABLE :: ens_init_p(:,:)
  INTEGER :: rank     ! Rank of approximated covariance matrix
  ! variables and arrays for domain decomposition
  INTEGER :: offset   ! Row-offset according to domain decomposition
  INTEGER :: domain   ! domain counter
  CHARACTER(LEN=100) :: nc_filename
  INTEGER :: stats, nc_file_id, id_dimstate, id_rank, dim_state_file, rank_file
  INTEGER :: id_svals, id_eofV, id_mean, pos(2), cnt(2)
  INTEGER, ALLOCATABLE :: local_dis(:)

! **********************
! *** INITIALIZATION ***
! **********************
#IF DEFINED(USE_PDAF_ocn) && DEFINED(USE_PDAF_ens)

  ! *** Rank of matrix is ensemble size minus one
  rank = dim_ens - 1
  
  ! *** Generate full ensemble on filter-PE 0 ***
  mype0: IF (task_id_ocn .eq. 1 .and. mype_model_ocn .eq. 0) THEN
     WRITE (*, '(/9x, a)') 'Initialize state ensemble'
     WRITE (*, '(9x, a)') '--- generate ensemble from covariance matrix'
     WRITE (*, '(9x, a)') &
          '--- use rank reduction and 2nd order exact sampling (SEIK type)'

     IF (filtertype==11) &
          WRITE (*, '(9x, a)') '+++ Use true initial state for generating synthetic observations'
     WRITE (*, '(9x, a, i5)') '--- Ensemble size:  ', dim_ens
     WRITE (*, '(9x, a, i5)') '--- number of EOFs: ', rank
  END IF mype0

  ! allocate memory for temporary fields
  ALLOCATE(svals(rank))
  ALLOCATE(eofV_g(dim_state_init_ocn, rank))
  ALLOCATE(local_dis(npes_model_ocn))
  ALLOCATE(meanstate_g(dim_state_init_ocn))

  IF ( mype_model_ocn == 0) THEN

    nc_filename='eofcovar_pdaf_ocn.nc'
    stats = NF_OPEN(nc_filename, NF_NETCDF4+NF_NOWRITE, nc_file_id)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_OPEN ERROR'

    stats = NF_INQ_DIMID(nc_file_id, 'dim_state_init_ocn', id_dimstate)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_DIMID dim_state_init_ocn ERROR'
    stats = NF_INQ_DIMLEN(nc_file_id, id_dimstate, dim_state_file)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_DIMLEN dim_state_init_ocn ERROR'

    stats = NF_INQ_DIMID(nc_file_id, 'rank', id_rank)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_DIMID rank ERROR'
    stats = NF_INQ_DIMLEN(nc_file_id, id_rank, rank_file)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_DIMLEN rank ERROR'

    IF ( dim_state_file .NE. dim_state_init_ocn .OR. rank_file .NE. rank ) THEN
      PRINT*,'PDAF ERROR :: init_seik_pdaf_ocn dim_state_file =/ dim_state_init_ocn &
                            OR rank_file =/ rank'
      STOP
    END IF

    stats = NF_INQ_VARID(nc_file_id, 'svals', id_svals)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_VARID svals ERROR'
    stats = NF_INQ_VARID(nc_file_id, 'svec', id_eofV)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_VARID svec ERROR'
    stats = NF_INQ_VARID(nc_file_id, 'meanstate', id_mean)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_INQ_VARID meanstate ERROR'

    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_svals, 1, rank, svals)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_GET_VARA_DOUBLE svals ERROR'

    pos(2) = 1
    cnt(2) = rank
    pos(1) = 1
    cnt(1) = dim_state_init_ocn
    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_eofV, pos, cnt, eofV_g)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_GET_VARA_DOUBLE eofV_g ERROR'

    pos(2) = 1
    cnt(2) = 1
    pos(1) = 1
    cnt(1) = dim_state_init_ocn
    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_mean, pos, cnt, meanstate_g)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_GET_VARA_DOUBLE meanstate ERROR'
   
    stats = NF_CLOSE(nc_file_id)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_ocn NF_CLOSE ERROR'

  END IF

  CALL MPI_Bcast(svals, rank, MPI_DOUBLE_PRECISION, 0, COMM_model_ocn, MPIerr)

  local_dis(1) = 0
  DO i = 2, npes_model_ocn
    local_dis(i) = local_dis(i-1) + local_dims_init_ocn(i-1)
  END DO

  ALLOCATE(meanstate(dim_state_p_init_ocn))

  CALL MPI_SCATTERV(meanstate_g(:), local_dims_init_ocn, local_dis, MPI_DOUBLE_PRECISION, &
                    meanstate(:), local_dims_init_ocn(mype_model_ocn+1), MPI_DOUBLE_PRECISION,0, &
                    COMM_model_ocn, MPIerr)
  DEALLOCATE(meanstate_g)


  ALLOCATE(eofV(dim_state_p_init_ocn, rank))
  DO i = 1, rank
    CALL MPI_SCATTERV(eofV_g(:,i), local_dims_init_ocn, local_dis, MPI_DOUBLE_PRECISION, &
                      eofV(:,i), local_dims_init_ocn(mype_model_ocn+1), MPI_DOUBLE_PRECISION,0, &
                      COMM_model_ocn, MPIerr)
  END DO
  DEALLOCATE(eofV_g)

! *************************************************
! *** Initialize initial state and covar matrix ***
! *************************************************

! We generate the ensemble by 2nd order exact sampling
! from a covariance matrix. The covariance matrix is
! decomposed as 
!      P = eofV svals eofV^T                            
! which can be obtained e.g. using the tool PDAF_eofcovar.
! The arrays eofV and svals are then used in PDAF_sampleens
! to generate the ensemble array 'ens'. In addtion
! PDAF_sampleens needs to ensemble mean state aroudn which
! the ensmeble is sampled.
!
! For the dummy model, we use a very simple initialization:
! We just specify the ensemble mean state ('state'), the
! singular values ('svals'), and the eigentvectors ('eof')
! before we call PDAF_sampleens.

! *************************************************
! *** Generate ensemble of interpolating states ***
! *************************************************
  WRITE (*, '(9x, a)') '--- generate ensemble of model states'
 
  ALLOCATE(ens_init_p(dim_state_p_init_ocn, dim_ens))

  ! Generate ensemble using PDAF sampling routine
  CALL PDAF_SampleEns(dim_state_p_init_ocn, dim_ens, eofV, svals, meanstate, &
                      ens_init_p, 1, flag)

  !!call sub distribute ens_init_p -> field_init_ocn
  !! and distribute to T, S on MOM.F90
!  CALL distribute_state_pdaf_ocn(dim_state_p_init_ocn, ens_p(:,task_id_ocn))
    field_init_ocn(:) = ens_init_p(:,task_id_ocn)


! ****************
! *** clean up ***
! ****************

!  DEALLOCATE(state)
  DEALLOCATE(svals, eofV, meanstate)
  DEALLOCATE(local_dis, ens_init_p)

#ENDIF

! wjj: added (2026-10-15), members start from their own restarts. Assumed (per records: V3 put_state_lestkf
!      collects member states into ens before analysis; uses before first collect = initial distribute and
!      initial prepoststep): ensemble values set here are not used in analysis -> defined values (0) instead
!      of undefined ens_p. To be confirmed at E-2.
  state_p(:) = 0.0
  ens_p(:,:) = 0.0

END SUBROUTINE init_seik_pdaf_ocn



! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
SUBROUTINE init_seik_pdaf_atm(filtertype, dim_p, dim_ens, state_p, Uinv, &
                              ens_p, flag)

  USE mod_parallel, ONLY: mype_model_atm, npes_model_atm, COMM_model_atm, &
                          COMM_couple_atm, MPIerr, MPIstatus, task_id_atm
  USE mod_model,    ONLY: local_dims_atm, dim_state_init_atm, local_dims_t_atm, local_dims_u_atm, local_dims_v_atm
  USE PDAF_interfaces_module,    ONLY: PDAF_sampleens
  USE mod_collect_state_pdaf,    ONLY: collect_state_pdaf_atm
  USE mod_assimilation,          ONLY: dim_ens_atm
  USE mod_distribute_state_pdaf, ONLY: distribute_state_pdaf_atm
  USE mod_model, ONLY: t_atm, u_atm, v_atm

  IMPLICIT NONE

  INCLUDE 'netcdf.inc'
  INCLUDE 'mpif.h'

  !ARGUMENTS:
  INTEGER, INTENT(in) :: filtertype              ! Type of filter to initialize
  INTEGER, INTENT(in) :: dim_p                   ! PE-local state dimension
  INTEGER, INTENT(in) :: dim_ens                 ! Size of ensemble
  REAL, INTENT(inout) :: state_p(dim_p)          ! PE-local model state
  ! It is not necessary to initialize the array 'state_p' for SEIK.
  ! It is available here only for convenience and can be used freely.
  REAL, INTENT(inout) :: Uinv(dim_ens-1,dim_ens-1) ! Array not referenced for SEIK
  REAL, INTENT(out)   :: ens_p(dim_p, dim_ens)   ! PE-local state ensemble
  INTEGER, INTENT(inout) :: flag                 ! PDAF status flag

  REAL, ALLOCATABLE :: t_ens_p(:,:), u_ens_p(:,:), v_ens_p(:,:)

  ! *** local variables ***
  INTEGER :: i, j, col              ! counters
  INTEGER :: startp, endp
  INTEGER, SAVE :: allocflag = 0      ! Flag for memory counting
  REAL, ALLOCATABLE :: ens(:,:)       ! global ensemble
  REAL, ALLOCATABLE :: state(:)       ! global state vector
  REAL, ALLOCATABLE :: t_eofV(:,:), u_eofV(:,:), v_eofV(:,:)
  REAL, ALLOCATABLE :: eofV_g(:,:)! matrix of eigenvectors V
  REAL, ALLOCATABLE :: svals(:)       ! singular values
  REAL, ALLOCATABLE :: meanstate_g(:)
  REAL, ALLOCATABLE :: t_meanstate(:), u_meanstate(:), v_meanstate(:)
  INTEGER :: rank     ! Rank of approximated covariance matrix
  ! variables and arrays for domain decomposition
  INTEGER :: offset   ! Row-offset according to domain decomposition
  INTEGER :: domain   ! domain counter

  CHARACTER(LEN=100) :: nc_filename
  INTEGER :: stats, nc_file_id, id_dimstate, id_rank, dim_state_file, rank_file
  INTEGER :: id_svals, id_eofV, id_mean, pos(2), cnt(2)
  INTEGER, ALLOCATABLE :: local_dis(:), totdim_t, totdim_u, totdim_v

  totdim_t=SUM(local_dims_t_atm)
  totdim_u=SUM(local_dims_u_atm)
  totdim_v=SUM(local_dims_v_atm)

! **********************
! *** INITIALIZATION ***
! **********************
#IF DEFINED(USE_PDAF_atm) && DEFINED(USE_PDAF_ens)

  ! *** Rank of matrix is ensemble size minus one
  rank = dim_ens - 1

  ! *** Generate full ensemble on filter-PE 0 ***
  mype0: IF (task_id_atm .eq. 1 .and. mype_model_atm .eq. 0) THEN
    WRITE (*, '(/9x, a)') 'Initialize state ensemble'
    WRITE (*, '(9x, a)') '--- generate ensemble from covariance matrix'
    WRITE (*, '(9x, a)') &
              '--- use rank reduction and 2nd order exact sampling (SEIK type)'

    IF (filtertype==11) &
      WRITE (*, '(9x, a)') '+++ Use true initial state for generating synthetic observations'
      WRITE (*, '(9x, a, i5)') '--- Ensemble size:  ', dim_ens
      WRITE (*, '(9x, a, i5)') '--- number of EOFs: ', rank
  END IF mype0

  ! allocate memory for temporary fields
  ALLOCATE(t_eofV(local_dims_t_atm(mype_model_atm+1), rank))
  ALLOCATE(u_eofV(local_dims_u_atm(mype_model_atm+1), rank))
  ALLOCATE(v_eofV(local_dims_v_atm(mype_model_atm+1), rank))
  ALLOCATE(eofV_g(dim_state_init_atm, rank))
  ALLOCATE(svals(rank))
  ALLOCATE(local_dis(npes_model_atm))
  ALLOCATE(meanstate_g(dim_state_init_atm))
  ALLOCATE(t_meanstate(local_dims_t_atm(mype_model_atm+1)))
  ALLOCATE(u_meanstate(local_dims_u_atm(mype_model_atm+1)))
  ALLOCATE(v_meanstate(local_dims_v_atm(mype_model_atm+1)))

  IF ( mype_model_atm == 0) THEN

    nc_filename='eofcovar_pdaf_atm.nc'
    stats = NF_OPEN(nc_filename, NF_NETCDF4+NF_NOWRITE, nc_file_id)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_OPEN ERROR'

    stats = NF_INQ_DIMID(nc_file_id, 'dim_state_init_atm', id_dimstate)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_DIMID dim_state_init_atm ERROR'
    stats = NF_INQ_DIMLEN(nc_file_id, id_dimstate, dim_state_file)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_DIMLEN dim_state_init_atm ERROR'

    stats = NF_INQ_DIMID(nc_file_id, 'rank', id_rank)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_DIMID rank ERROR'
    stats = NF_INQ_DIMLEN(nc_file_id, id_rank, rank_file)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_DIMLEN rank ERROR'

    IF ( dim_state_file .NE. dim_state_init_atm .OR. rank_file .NE. rank ) THEN
      PRINT*,'PDAF ERROR :: init_seik_pdaf_atm dim_state_file =/ dim_state_init_atm &
                            OR rank_file =/ rank'
      STOP
    END IF

    stats = NF_INQ_VARID(nc_file_id, 'svals', id_svals)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_VARID svals ERROR'
    stats = NF_INQ_VARID(nc_file_id, 'svec', id_eofV)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_VARID svec ERROR'
    stats = NF_INQ_VARID(nc_file_id, 'meanstate', id_mean)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_INQ_VARID meanstate ERROR'

    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_svals, 1, rank, svals)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_GET_VARA_DOUBLE svals ERROR'

    pos(2) = 1
    cnt(2) = rank
    pos(1) = 1
    cnt(1) = dim_state_init_atm
    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_eofV, pos, cnt, eofV_g)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_GET_VARA_DOUBLE eofV_g ERROR'

    pos(2) = 1
    cnt(2) = 1
    pos(1) = 1
    cnt(1) = dim_state_init_atm
    stats = NF_GET_VARA_DOUBLE(nc_file_id, id_mean, pos, cnt, meanstate_g)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_GET_VARA_DOUBLE meanstate ERROR'

    stats = NF_CLOSE(nc_file_id)
    IF ( stats .NE. 0 ) PRINT*,'init_seik_pdaf_atm NF_CLOSE ERROR'

  END IF

  CALL MPI_Bcast(svals, rank, MPI_DOUBLE_PRECISION, 0, COMM_model_atm, MPIerr)

  local_dis(1) = 0
  DO i = 2, npes_model_atm
    local_dis(i) = local_dis(i-1) + local_dims_t_atm(i-1)
  END DO
  CALL MPI_SCATTERV(meanstate_g(1:totdim_t), local_dims_t_atm, local_dis, MPI_DOUBLE_PRECISION, &
                    t_meanstate(:), local_dims_t_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                    COMM_model_atm, MPIerr)
  DO i = 1, rank
    CALL MPI_SCATTERV(eofV_g(1:totdim_t,i), local_dims_t_atm, local_dis, MPI_DOUBLE_PRECISION, &
                      t_eofV(:,i), local_dims_t_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                      COMM_model_atm, MPIerr)
  END DO

  DO i = 2, npes_model_atm
    local_dis(i) = local_dis(i-1) + local_dims_u_atm(i-1)
  END DO
  CALL MPI_SCATTERV(meanstate_g(totdim_t+1:totdim_t+totdim_u), local_dims_u_atm, local_dis, MPI_DOUBLE_PRECISION, &
                    u_meanstate(:), local_dims_u_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                    COMM_model_atm, MPIerr)
  DO i = 1, rank
    CALL MPI_SCATTERV(eofV_g(totdim_t+1:totdim_t+totdim_u,i), local_dims_u_atm, local_dis, MPI_DOUBLE_PRECISION, &
                      u_eofV(:,i), local_dims_u_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                      COMM_model_atm, MPIerr)
  END DO
  
  DO i = 2, npes_model_atm
    local_dis(i) = local_dis(i-1) + local_dims_v_atm(i-1)
  END DO
    CALL MPI_SCATTERV(meanstate_g(totdim_t+totdim_u+1:totdim_t+totdim_u+totdim_v), local_dims_v_atm, local_dis, MPI_DOUBLE_PRECISION, &
                      v_meanstate(:), local_dims_v_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                      COMM_model_atm, MPIerr)
  DO i = 1, rank
    CALL MPI_SCATTERV(eofV_g(totdim_t+totdim_u+1:totdim_t+totdim_u+totdim_v,i), local_dims_v_atm, local_dis, MPI_DOUBLE_PRECISION, &
                      v_eofV(:,i), local_dims_v_atm(mype_model_atm+1), MPI_DOUBLE_PRECISION,0, &
                      COMM_model_atm, MPIerr)

  END DO

  DEALLOCATE(meanstate_g)
  DEALLOCATE(eofV_g, local_dis)

  WRITE (*, '(9x, a)') '--- generate ensemble of model states'
  ALLOCATE(t_ens_p(local_dims_t_atm(mype_model_atm+1), dim_ens))
  CALL PDAF_SampleEns(local_dims_t_atm(mype_model_atm+1), dim_ens, t_eofV, svals, t_meanstate, &
                      t_ens_p, 1, flag)
  t_atm(:) = t_ens_p(:,task_id_atm)
  DEALLOCATE(t_ens_p,t_meanstate,t_eofV)


  ALLOCATE(u_ens_p(local_dims_u_atm(mype_model_atm+1), dim_ens))
  CALL PDAF_SampleEns(local_dims_u_atm(mype_model_atm+1), dim_ens, u_eofV, svals, u_meanstate, &
                      u_ens_p, 1, flag)
  u_atm(:) = u_ens_p(:,task_id_atm)
  DEALLOCATE(u_ens_p,u_meanstate,u_eofV)

  ALLOCATE(v_ens_p(local_dims_v_atm(mype_model_atm+1), dim_ens))
  CALL PDAF_SampleEns(local_dims_v_atm(mype_model_atm+1), dim_ens, v_eofV, svals, v_meanstate, &
                      v_ens_p, 1, flag)
  v_atm(:) = v_ens_p(:,task_id_atm)
  DEALLOCATE(v_ens_p,v_meanstate,v_eofV)

  DEALLOCATE(svals)

#ENDIF

END SUBROUTINE init_seik_pdaf_atm
#endif


END MODULE mod_init_seik_pdaf
