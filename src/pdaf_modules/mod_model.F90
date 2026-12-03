!$Id: mod_model.F90 80 2019-02-09 15:30:15Z lnerger $
!BOP
!
! !MODULE:
MODULE mod_model

  USE time_manager_mod,        ONLY: time_type
! !DESCRIPTION:
! This module provides shared variables for the dummy model.
!
! !REVISION HISTORY:
! 2004-11 - Lars Nerger - Initial code
! Later revisions - see svn log
!
! !USES:
  IMPLICIT NONE
  SAVE

  type (time_type) :: pdaftime_ocn

  INTEGER :: num_cpld_calls_pdaf
  INTEGER :: dt_cpld_pdaf
  INTEGER :: nstep_ocn
! !PUBLIC DATA MEMBERS:  
!    ! Control model run - available as command line options
  INTEGER :: dim_state_ocn, dim_state_init_ocn ! Model state dimension
  INTEGER :: step_null_ocn           ! Initial time step of assimilation

!    ! Other variables - _NOT_ available as command line options!
  INTEGER :: dim_state_p_ocn, dim_state_p_init_ocn ! Model state dimension for PE-local domain
  INTEGER :: dim_state_p_bio_ocn
  INTEGER :: step_final_ocn          ! Final time step
  REAL    :: dt_ocn                  ! Time step size
  REAL, ALLOCATABLE :: field_ocn(:), field_init_ocn(:)  ! Array holding 1dim local model field
  INTEGER, ALLOCATABLE :: local_dims_ocn(:)  ! Array for local state dimensions
  INTEGER, ALLOCATABLE :: local_dims_init_ocn(:)

  INTEGER :: isc_ocn, iec_ocn, jsc_ocn, jec_ocn
  INTEGER :: isg_ocn, ieg_ocn, jsg_ocn, jeg_ocn
  ! wjj: added (2026-10-26), MOM6 local-to-global index offsets (G%idg_offset, G%jdg_offset):
  !      i_global = i_local + idg_offset_ocn. isc_ocn..jec_ocn are MOM6 local indices (GLOBAL_INDEXING = False)
  INTEGER :: idg_offset_ocn = 0, jdg_offset_ocn = 0
  INTEGER :: isg2_ocn, ieg2_ocn, jsg2_ocn, jeg2_ocn, isg3_ocn, ieg3_ocn
  INTEGER :: nk_ocn, bd_flag, biovar_term
  REAL, ALLOCATABLE :: global_temp_ocn(:,:,:,:), global_salt_ocn(:,:,:,:), global_chl_ocn(:,:,:,:)
  REAL, ALLOCATABLE :: global3_temp_ocn(:,:,:,:), global3_salt_ocn(:,:,:,:), global3_chl_ocn(:,:,:,:)
  REAL, ALLOCATABLE :: global_depth_ocn(:,:,:,:), global3_depth_ocn(:,:,:,:), global2_depth_ocn(:,:,:), local_depth_ocn(:,:,:), local_avgdepth_ocn(:,:,:) !!optimization ver
  REAL, ALLOCATABLE :: global_lat_ocn(:,:), global_lon_ocn(:,:), global_mask_ocn(:,:)
  REAL, ALLOCATABLE :: local_lat_ocn(:,:), local_lon_ocn(:,:), local_mask_ocn(:,:)

! wjj: masked (2026-10-15), atmosphere DA excluded; enable with -DUSE_PDAF_atm
#ifdef USE_PDAF_atm
!===========================================================================================!

  type (time_type) :: pdaftime_atm

  !PUBLIC DATA MEMBERS:
  ! Control model run - available as command line options
  INTEGER :: dim_state_atm, dim_state_init_atm! Model state dimension
  INTEGER :: step_null_atm           ! Initial time step of assimilation
  INTEGER :: tot_colnum_atm

  ! Other variables - _NOT_ available as command line options!
  INTEGER :: dim_state_p_atm, dim_state_p_init_atm! Model state dimension for PE-local domain
  INTEGER :: step_final_atm          ! Final time step
  REAL    :: dt_atm                  ! Time step size
  REAL, ALLOCATABLE :: t_atm(:), u_atm(:), v_atm(:), field_atm(:)  ! Array holding 1dim local model field

  INTEGER :: isc_atm, iec_atm, jsc_atm, jec_atm
  INTEGER :: isg_atm, ieg_atm, jsg_atm, jeg_atm, ntile_atm, mytile_atm(1)
  INTEGER :: nk_atm

  INTEGER :: nstep_atm

  INTEGER, ALLOCATABLE :: local_dims_atm(:)  ! Array for local state dimensions
  INTEGER, ALLOCATABLE :: local_dims_t_atm(:), local_dims_u_atm(:), local_dims_v_atm(:)

  REAL, ALLOCATABLE :: local_lat_atm(:,:), local_lon_atm(:,:)  !radian
  REAL, ALLOCATABLE :: local_pln_atm(:,:,:,:), local_avgpln_atm(:,:,:) !!(nx, ny, nz, ens)
  REAL, ALLOCATABLE :: local_field_atm(:,:,:,:) !!nx, ny, nz, ens
  REAL, ALLOCATABLE :: global_pln_atm(:,:) !!nx*ny*nz, ens
  REAL, ALLOCATABLE :: global_obs_lon_atm(:), global_obs_lat_atm(:) !!radian




#endif
END MODULE mod_model
