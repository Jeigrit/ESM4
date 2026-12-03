!> PDAF-OMI observation type: in-situ salinity profiles (WOD)
!!
!! wjj: added (2026-10-15), new file. Profile entries read by open_profile_dataset_pdaf with SALT_ID.
!! Error rms_obs_salt_ocn (decision (a)). Shared code and the list of decisions: mod_obs_ocn_pdafomi.
!!
MODULE obs_prof_s_pdafomi

  USE PDAF, ONLY: obs_f, obs_l
  USE mod_obs_ocn_pdafomi, ONLY: ocn_obs_store

  IMPLICIT NONE
  SAVE

  LOGICAL :: assim_prof_s = .FALSE.     !< Set by init_dim_obs_pdafomi_ocn at each analysis
  INTEGER :: ip_first = 1, ip_last = 0  !< Range of Profiles entries filled by the profile reader

  TYPE(obs_f), TARGET, PUBLIC :: thisobs      ! full observation
  TYPE(obs_l), TARGET, PUBLIC :: thisobs_l    ! local observation
  TYPE(ocn_obs_store) :: store                ! PE-owned observations for obs_op

CONTAINS

  SUBROUTINE init_dim_obs_prof_s(step, dim_obs)
    USE mod_obs_ocn_pdafomi, ONLY: ocn_init_dim_obs
    USE mod_assimilation, ONLY: rms_obs_salt_ocn
    USE mod_oda_types_pdaf, ONLY: SALT_ID
    IMPLICIT NONE
    INTEGER, INTENT(in)    :: step
    INTEGER, INTENT(inout) :: dim_obs
    CALL ocn_init_dim_obs(thisobs, store, ip_first, ip_last, SALT_ID, rms_obs_salt_ocn, 'PROF_S', dim_obs)
  END SUBROUTINE init_dim_obs_prof_s

  SUBROUTINE obs_op_prof_s(dim_p, dim_obs, state_p, ostate)
    USE mod_obs_ocn_pdafomi, ONLY: ocn_obs_op
    IMPLICIT NONE
    INTEGER, INTENT(in) :: dim_p
    INTEGER, INTENT(in) :: dim_obs
    REAL, INTENT(in)    :: state_p(dim_p)     ! not used: values from the collected member arrays (plan 1)
    REAL, INTENT(inout) :: ostate(dim_obs)
    CALL ocn_obs_op(thisobs, store, ostate)
  END SUBROUTINE obs_op_prof_s

  SUBROUTINE init_dim_obs_l_prof_s(domain_p, step, dim_obs, dim_obs_l)
    USE mod_obs_ocn_pdafomi, ONLY: ocn_init_dim_obs_l
    USE mod_oda_types_pdaf, ONLY: SALT_ID
    IMPLICIT NONE
    INTEGER, INTENT(in)    :: domain_p
    INTEGER, INTENT(in)    :: step
    INTEGER, INTENT(in)    :: dim_obs
    INTEGER, INTENT(inout) :: dim_obs_l
    CALL ocn_init_dim_obs_l(thisobs_l, thisobs, SALT_ID, dim_obs_l)
  END SUBROUTINE init_dim_obs_l_prof_s

END MODULE obs_prof_s_pdafomi
