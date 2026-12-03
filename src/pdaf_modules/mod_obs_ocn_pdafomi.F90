!> Shared routines for the ocean PDAF-OMI observation types
!!
!! wjj: added (2026-10-15), new file. PDAF-OMI port of the ESM4.1 observation handling
!! (ESM4.1 pdaf_modules: mod_init_dim_obs_f_pdaf, mod_obs_op_f_pdaf, mod_init_dim_obs_l_pdaf).
!! Used by obs_oisst_pdafomi, obs_prof_t_pdafomi, obs_prof_s_pdafomi.
!!
!! Decisions (user, 2026-10-16):
!! - Ownership (ga): an observation belongs to the filter PE whose compute domain holds its
!!   nearest T point; the PE-local observations are gathered by PDAFomi_gather_obs.
!! - 3rd coordinate = fractional layer index from the member-mean layer-center depth
!!   (local_avgdepth_ocn) at that nearest point; shallower than layer 1 -> 1.
!! - disttype 13 (haversine, 2+1D), ncoord 3, use_global_obs 1, search_type 0 (see ocn_init_dim_obs).
!! - Horizontal radius by layer of the analysis domain (4.1 rule: T layer 1 sst, below subt; S salt),
!!   vertical radius NEAREST(one,-1) (= 4.1 FLOOR/CEILING rule, |k-x|<1).
!! - Observation error by type (OISST sst, profile T subt, profile S salt).
!! - Nearest point on land or layer index out of range: drop and print the count.
!! - Observation operator: ESM4.1 bilinear + vertical interpolation on the collected arrays
!!   global(3)_temp/salt_ocn of each member (decision 2, plan 1); member from PDAF_get_obsmemberid.
!!
MODULE mod_obs_ocn_pdafomi

  USE PDAF, ONLY: obs_f, obs_l

  IMPLICIT NONE
  SAVE
  PRIVATE

  PUBLIC :: ocn_obs_store, ocn_init_dim_obs, ocn_obs_op, ocn_init_dim_obs_l, ocn_store_free

  !> PE-owned observations of one type, copied from Profiles so that Profiles can be
  !! deallocated at the end of init_dim_obs (obs_op is called once per member and
  !! possibly again for observation diagnostics)
  TYPE ocn_obs_store
     INTEGER :: n = 0                           !< Number of PE-owned observations
     INTEGER :: var_id = 0                      !< TEMP_ID or SALT_ID
     REAL, ALLOCATABLE :: i_index(:), j_index(:) !< Fractional global grid indices (from the reading routines)
     REAL, ALLOCATABLE :: k_index(:,:,:)        !< (dim_ens, 4 corners, n) fractional layer index per member
  END TYPE ocn_obs_store

  REAL, PARAMETER :: deg2rad = 3.14159265358979323846 / 180.0

CONTAINS

!-------------------------------------------------------------------------------
!> Select PE-owned observations from Profiles(ip_first:ip_last) and gather them
!!
  SUBROUTINE ocn_init_dim_obs(thisobs, store, ip_first, ip_last, var_id, rms_obs, label, dim_obs)

    USE PDAF, ONLY: PDAFomi_gather_obs, PDAFomi_set_searchtype, PDAF_abort
    USE mod_assimilation, ONLY: Profiles, dim_ens_ocn, screen_ocn
    USE mod_assimilation, ONLY: obs_diag_small   ! wjj: added (2026-10-26), set by the profile reader (file with <= 10 records)
    USE mod_model, ONLY: isc_ocn, iec_ocn, jsc_ocn, jec_ocn, ieg_ocn, jeg_ocn, nk_ocn, &
         local_avgdepth_ocn, local_mask_ocn
    USE mod_model, ONLY: idg_offset_ocn, jdg_offset_ocn   ! wjj: added (2026-10-26), MOM6 local = global - offset
    USE mod_parallel, ONLY: mype_filter_ocn
    USE axis_utils2_mod, ONLY: frac_index

    IMPLICIT NONE

    TYPE(obs_f), TARGET, INTENT(inout) :: thisobs
    TYPE(ocn_obs_store), INTENT(inout) :: store
    INTEGER, INTENT(in) :: ip_first, ip_last   !< Range of Profiles entries for this type
    INTEGER, INTENT(in) :: var_id              !< TEMP_ID or SALT_ID
    REAL, INTENT(in)    :: rms_obs             !< Observation error standard deviation
    CHARACTER(len=*), INTENT(in) :: label
    INTEGER, INTENT(out) :: dim_obs            !< Full dimension of this type

    INTEGER :: ip, k, cnt, pass, inn, jnn, nlev
    INTEGER :: iloc, jloc   ! wjj: added (2026-10-26), nearest point in MOM6 local indices (inn/jnn are global)
    INTEGER :: dim_obs_p, n_land, n_range
    REAL :: x, depth
    REAL, ALLOCATABLE :: obs_p(:), ivar_obs_p(:), ocoord_p(:,:)
    REAL :: lradius

    CALL ocn_store_free(store)
    store%var_id = var_id

    thisobs%doassim = 1
    thisobs%disttype = 13
    thisobs%ncoord = 3
    thisobs%use_global_obs = 1

    ! Two passes: count, then fill
    dim_obs_p = 0
    DO pass = 1, 2
       cnt = 0
       n_land = 0
       n_range = 0
       DO ip = ip_first, ip_last
          ! wjj: added (2026-10-26), single-observation diagnostics (profile file with <= 10 records, first pass, output only)
          IF (pass == 1 .AND. obs_diag_small) &
               PRINT*, 'wjj_odiag ', TRIM(label), ' filter PE', mype_filter_ocn, ' entry', ip, &
               ' accepted', Profiles(ip)%accepted, ' filled', &
               (ALLOCATED(Profiles(ip)%data) .AND. ALLOCATED(Profiles(ip)%depth) .AND. &
                ALLOCATED(Profiles(ip)%flag) .AND. ALLOCATED(Profiles(ip)%k_index))
          IF (.NOT. Profiles(ip)%accepted) CYCLE
          ! The readers can leave accepted=.TRUE. on entries without data (profile reader: num_levs=0
          ! -> CYCLE; OISST cache: rejected point keeps accepted from the start of the loop), so the
          ! other components may be undefined there. Use only fully filled entries.
          IF (.NOT. (ALLOCATED(Profiles(ip)%data) .AND. ALLOCATED(Profiles(ip)%depth) .AND. &
               ALLOCATED(Profiles(ip)%flag) .AND. ALLOCATED(Profiles(ip)%k_index))) CYCLE
          IF (Profiles(ip)%variable /= var_id) CYCLE
          nlev = MIN(Profiles(ip)%levels, SIZE(Profiles(ip)%data), SIZE(Profiles(ip)%depth), &
               SIZE(Profiles(ip)%flag), SIZE(Profiles(ip)%k_index, 3))
          ! Nearest T point (global indices); i wraps east (4.1 obs_op: i_index >= ieg -> i2 = 1)
          inn = NINT(Profiles(ip)%i_index)
          IF (inn > ieg_ocn) inn = inn - ieg_ocn
          IF (inn < 1) inn = 1
          jnn = MIN(MAX(NINT(Profiles(ip)%j_index), 1), jeg_ocn)
          ! wjj: added (2026-10-26), inn/jnn are global indices (from the reader's search on the global grid),
          !      isc_ocn..jec_ocn and local_mask_ocn/local_avgdepth_ocn are MOM6 local (GLOBAL_INDEXING = False):
          !      convert before the ownership test and the local-array lookups (job 274: inn,jnn = 537,582 vs
          !      isc..iec 5..124, jsc..jec 5..101 -> every entry skipped). store%i_index/j_index stay global.
          iloc = inn - idg_offset_ocn
          jloc = jnn - jdg_offset_ocn
          ! wjj: added (2026-10-26), single-observation diagnostics (profile file with <= 10 records, first pass,
          !      output only): nearest point (global inn,jnn -> local iloc,jloc) vs this PE's isc..iec, jsc..jec
          IF (pass == 1 .AND. obs_diag_small) &
               PRINT*, 'wjj_odiag ', TRIM(label), ' filter PE', mype_filter_ocn, ' entry', ip, &
               ' i_index,j_index', Profiles(ip)%i_index, Profiles(ip)%j_index, ' inn,jnn', inn, jnn, &
               ' iloc,jloc', iloc, jloc, ' isc,iec,jsc,jec', isc_ocn, iec_ocn, jsc_ocn, jec_ocn, ' levels', nlev, &
               ' in PE range', .NOT. (iloc < isc_ocn .OR. iloc > iec_ocn .OR. jloc < jsc_ocn .OR. jloc > jec_ocn)
!          IF (inn < isc_ocn .OR. inn > iec_ocn .OR. jnn < jsc_ocn .OR. jnn > jec_ocn) CYCLE
          IF (iloc < isc_ocn .OR. iloc > iec_ocn .OR. jloc < jsc_ocn .OR. jloc > jec_ocn) CYCLE  ! wjj: modified (2026-10-26)

          DO k = 1, nlev
             IF (.NOT. Profiles(ip)%flag(k)) CYCLE
!             IF (local_mask_ocn(inn, jnn) /= 1.0) THEN
             IF (local_mask_ocn(iloc, jloc) /= 1.0) THEN   ! wjj: modified (2026-10-26), local indices
                n_land = n_land + 1
                CYCLE
             END IF
             depth = Profiles(ip)%depth(k)
!             IF (depth < local_avgdepth_ocn(inn, jnn, 1)) THEN
             IF (depth < local_avgdepth_ocn(iloc, jloc, 1)) THEN   ! wjj: modified (2026-10-26), local indices
                x = 1.0
             ELSE
!                x = frac_index(depth, (/local_avgdepth_ocn(inn, jnn, 1:nk_ocn)/))
                x = frac_index(depth, (/local_avgdepth_ocn(iloc, jloc, 1:nk_ocn)/))   ! wjj: modified (2026-10-26)
             END IF
             IF (x < 1.0 .OR. x > REAL(nk_ocn)) THEN
                n_range = n_range + 1
                CYCLE
             END IF

             cnt = cnt + 1
             IF (pass == 2) THEN
                obs_p(cnt) = Profiles(ip)%data(k)
                ivar_obs_p(cnt) = 1.0 / (rms_obs * rms_obs)
                ocoord_p(1, cnt) = MODULO(Profiles(ip)%lon, 360.0) * deg2rad
                ocoord_p(2, cnt) = Profiles(ip)%lat * deg2rad
                ocoord_p(3, cnt) = x
                store%i_index(cnt) = Profiles(ip)%i_index
                store%j_index(cnt) = Profiles(ip)%j_index
                store%k_index(:, :, cnt) = Profiles(ip)%k_index(:, :, k)
                ! wjj: added (2026-10-27), single-observation diagnostics (output only): observation value, depth and the
                !      3rd coordinate x (fractional layer index from the member-mean depth) used for vertical localization
                IF (obs_diag_small) &
                     WRITE (*,'(a,a,a,i5,a,i4,a,f10.4,a,f9.3,a,f9.4,a,2i5)') 'wjj_ox ', TRIM(label), ' filter PE', &
                     mype_filter_ocn, ' obs', cnt, ' value', obs_p(cnt), ' depth', depth, ' x', x, ' inn,jnn', inn, jnn
             END IF
          END DO
       END DO

       IF (pass == 1) THEN
          dim_obs_p = cnt
          store%n = dim_obs_p
          ! OMI needs allocated arrays also for dim_obs_p=0 (template note)
          ALLOCATE(obs_p(MAX(dim_obs_p,1)), ivar_obs_p(MAX(dim_obs_p,1)))
          ALLOCATE(ocoord_p(3, MAX(dim_obs_p,1)))
          ALLOCATE(thisobs%id_obs_p(1, MAX(dim_obs_p,1)))
          ALLOCATE(store%i_index(MAX(dim_obs_p,1)), store%j_index(MAX(dim_obs_p,1)))
          ALLOCATE(store%k_index(dim_ens_ocn, 4, MAX(dim_obs_p,1)))
          obs_p = 0.0; ivar_obs_p = 1.0; ocoord_p = 0.0
          store%i_index = 1.0; store%j_index = 1.0; store%k_index = 1.0
          ! id_obs_p is not used by the custom observation operator (values come from the
          ! collected member arrays); 1 is a valid state index for the check in PDAFomi_gather_obs
          thisobs%id_obs_p = 1
       END IF
    END DO

    IF (cnt /= dim_obs_p) CALL PDAF_abort(1)

!    IF ((n_land > 0 .OR. n_range > 0) .AND. screen_ocn >= 1) &
    ! wjj: modified (2026-10-24), print also with screen_ocn = -1 (the setting that writes the increment files)
    IF ((n_land > 0 .OR. n_range > 0) .AND. (screen_ocn >= 1 .OR. screen_ocn == -1)) &
         WRITE (*,'(a,a,a,i6,a,i8,a,i8)') 'MOM6-PDAF OMI ', TRIM(label), ' filter PE', mype_filter_ocn, &
         ' dropped: nearest point on land', n_land, ', layer index out of range', n_range

    ! Search routine (decision 2026-10-16): search_type 0 (PDAFomi_check_dist2_noniso_loop). The V3.1.3 default 2 uses
    ! PDAFomi_check_dist2_noniso_loop_opt, whose haversine 3-radius branch compares the vertical distance with
    ! cradius(1) (PDAFomi_dim_obs_l.F90 L3546; the other noniso branches use cradius(3)), which would switch off
    ! the layer selection with disttype 13. sortdir is used only by the sorted searches (11-22).
    CALL PDAFomi_set_searchtype(0, 1)

    lradius = 0.0   ! not used with use_global_obs=1
    CALL PDAFomi_gather_obs(thisobs, dim_obs_p, obs_p, ivar_obs_p, ocoord_p, &
         thisobs%ncoord, lradius, dim_obs)

!    IF (mype_filter_ocn == 0 .AND. screen_ocn >= 1) &
    ! wjj: modified (2026-10-24), print also with screen_ocn = -1 (the setting that writes the increment files)
    IF (mype_filter_ocn == 0 .AND. (screen_ocn >= 1 .OR. screen_ocn == -1)) &
         WRITE (*,'(a,a,a,i10)') 'MOM6-PDAF OMI ', TRIM(label), ' full observations', dim_obs

    DEALLOCATE(obs_p, ivar_obs_p, ocoord_p)

  END SUBROUTINE ocn_init_dim_obs


!-------------------------------------------------------------------------------
!> Observation operator: ESM4.1 obs_op_f_pdaf_ocn interpolation for PE-owned observations,
!! then gather to the full observed vector
!!
  SUBROUTINE ocn_obs_op(thisobs, store, ostate)

    USE PDAF, ONLY: PDAFomi_gather_obsstate, PDAF_get_obsmemberid, PDAF_abort
    USE mod_model, ONLY: global_temp_ocn, global_salt_ocn, global3_temp_ocn, global3_salt_ocn, &
         ieg_ocn, jeg_ocn, isg2_ocn, ieg2_ocn, jeg2_ocn, nk_ocn
    USE mod_oda_types_pdaf, ONLY: TEMP_ID, SALT_ID
    USE mod_assimilation, ONLY: obs_diag_small   ! wjj: added (2026-10-27), single-observation diagnostics
    USE mod_parallel, ONLY: mype_filter_ocn      ! wjj: added (2026-10-27), single-observation diagnostics

    IMPLICIT NONE

    TYPE(obs_f), TARGET, INTENT(inout) :: thisobs
    TYPE(ocn_obs_store), INTENT(in) :: store
    REAL, INTENT(inout) :: ostate(:)            !< Full observed state (all types)

    INTEGER :: n, corner, member
    INTEGER :: i1, i2, j1, j2, k1, k2, ic, jc
    REAL :: iw1, iw2, jw1, jw2, kw1, kw2, kx
    REAL :: vcorner(4)
    REAL, ALLOCATABLE :: ostate_p(:)

    IF (thisobs%doassim /= 1) RETURN

    CALL PDAF_get_obsmemberid(member)
    ! The collected arrays hold members only; LESTKF default observe_ens=.true. never calls
    ! obs_op for the ensemble mean (member 0)
    IF (member < 1) THEN
       WRITE (*,'(a)') 'MOM6-PDAF OMI ERROR: obs_op called for member 0 (ensemble mean); not supported'
       CALL PDAF_abort(1)
    END IF

    ALLOCATE(ostate_p(MAX(store%n,1)))
    ostate_p = 0.0

    DO n = 1, store%n
       ! Same index and weight rules as ESM4.1 mod_obs_op_f_pdaf.F90 L130-233
       i1 = FLOOR(store%i_index(n)); i2 = i1 + 1
       j1 = FLOOR(store%j_index(n)); j2 = j1 + 1
       iw1 = store%i_index(n) - i1; iw2 = i2 - store%i_index(n)
       jw1 = store%j_index(n) - j1; jw2 = j2 - store%j_index(n)
       IF (store%i_index(n) >= REAL(ieg_ocn)) i2 = 1
       IF (store%i_index(n) == REAL(ieg2_ocn)) i2 = i1
       IF (store%j_index(n) == REAL(jeg_ocn)) j2 = jeg_ocn
       IF (store%j_index(n) == REAL(jeg2_ocn)) j2 = j1

       DO corner = 1, 4
          kx = store%k_index(member, corner, n)
          k1 = FLOOR(kx); k2 = k1 + 1
          kw1 = kx - REAL(k1)
          kw2 = REAL(k2) - kx
          ! wjj: modified (2026-10-15), 4.1 had the literal 75.0 (= nk of the 4.1 grid)
          IF (kx == REAL(nk_ocn)) k2 = nk_ocn
          SELECT CASE (corner)
          CASE (1); ic = i1; jc = j1
          CASE (2); ic = i2; jc = j1
          CASE (3); ic = i2; jc = j2
          CASE DEFAULT; ic = i1; jc = j2
          END SELECT
          IF (store%var_id == TEMP_ID) THEN
             IF (ic >= isg2_ocn .AND. ic <= ieg2_ocn) THEN
                vcorner(corner) = global_temp_ocn(ic,jc,k1,member) * kw2 + global_temp_ocn(ic,jc,k2,member) * kw1
             ELSE
                vcorner(corner) = global3_temp_ocn(ic,jc,k1,member) * kw2 + global3_temp_ocn(ic,jc,k2,member) * kw1
             END IF
          ELSE IF (store%var_id == SALT_ID) THEN
             IF (ic >= isg2_ocn .AND. ic <= ieg2_ocn) THEN
                vcorner(corner) = global_salt_ocn(ic,jc,k1,member) * kw2 + global_salt_ocn(ic,jc,k2,member) * kw1
             ELSE
                vcorner(corner) = global3_salt_ocn(ic,jc,k1,member) * kw2 + global3_salt_ocn(ic,jc,k2,member) * kw1
             END IF
          END IF
       END DO

       ostate_p(n) = iw2*jw2*vcorner(1) + iw1*jw2*vcorner(2) + &
                     iw1*jw1*vcorner(3) + iw2*jw1*vcorner(4)
       ! wjj: added (2026-10-27), single-observation diagnostics (output only): model equivalent H(x) of this member,
       !      the member's own fractional layer index per corner and the 4 corner values
       IF (obs_diag_small) &
            WRITE (*,'(a,i2,a,i2,a,i5,a,i4,a,4f9.4,a,4f10.5,a,f10.5)') 'wjj_hx var', store%var_id, ' member', member, &
            ' filter PE', mype_filter_ocn, ' obs', n, ' kx', (store%k_index(member, corner, n), corner = 1, 4), &
            ' corners', vcorner, ' Hx', ostate_p(n)
    END DO

    CALL PDAFomi_gather_obsstate(thisobs, ostate_p, ostate)

    DEALLOCATE(ostate_p)

  END SUBROUTINE ocn_obs_op


!-------------------------------------------------------------------------------
!> Local observations for the current analysis domain (4.1 radius rule by domain layer)
!!
  SUBROUTINE ocn_init_dim_obs_l(thisobs_l, thisobs, var_id, dim_obs_l)

    USE PDAF, ONLY: PDAFomi_init_dim_obs_l
    USE mod_assimilation, ONLY: coords_l, locweight_ocn, &
         local_range_sst_ocn, local_range_subt_ocn, local_range_salt_ocn, &
         srange_sst_ocn, srange_subt_ocn, srange_salt_ocn
    USE mod_assimilation, ONLY: vert_range_ocn   ! wjj: added (2026-11-03), vertical cut-off radius in layers (namelist)
    USE mod_oda_types_pdaf, ONLY: TEMP_ID

    IMPLICIT NONE

    TYPE(obs_l), TARGET, INTENT(inout) :: thisobs_l
    TYPE(obs_f), INTENT(inout) :: thisobs
    INTEGER, INTENT(in) :: var_id
    INTEGER, INTENT(inout) :: dim_obs_l

!    REAL :: one, crh, srh, cradius(3), sradius(3)
    REAL :: one, crh, srh, cradius(3), sradius(3), vrad   ! wjj: modified (2026-11-03), vrad added (vertical radius in layers)

    IF (var_id == TEMP_ID) THEN
       IF (NINT(coords_l(3)) == 1) THEN
          crh = local_range_sst_ocn;  srh = srange_sst_ocn
       ELSE
          crh = local_range_subt_ocn; srh = srange_subt_ocn
       END IF
    ELSE
       crh = local_range_salt_ocn;   srh = srange_salt_ocn
    END IF

!    ! Vertical: largest value below 1 in the kind of the radius arrays -> |k - x| < 1
!    one = 1.0
!    cradius = (/ crh, crh, NEAREST(one, -1.0) /)
!    sradius = (/ srh, srh, NEAREST(one, -1.0) /)
    ! wjj: modified (2026-11-03), vertical cut-off radius from the namelist (PDAF_ocn_info: vert_range_ocn, in layers)
    !      instead of the fixed 1. Default vert_range_ocn = 1.0 (mod_assimilation) gives exactly the former lines above.
    !      User decision 2026-11-03: offline test with 23, so that a 150 m observation reaches the surface layer.
    !      Job 300 check at grid point (615, 572): x = 23.38 on the member-mean layer depths, so |k - x| < 23 keeps
    !      layers 1-46 there (with 1: layers 23-24 only).
    !      - The radius is in layer units and symmetric: with 23 it also reaches down to layer 46 (about 1800 m there).
    !      - Vertical is a cut-off only: locweight_v is not set here (PDAF default 0), so PDAFomi_check_noniso uses the
    !        2D isotropic branch and the weight depends on the horizontal distance only. sradius(3) is not used
    !        while locweight_v = 0; it is kept equal to cradius(3) as before.
    !      - NEAREST(vrad, -1.0) keeps the old "strictly below" rule: |k - x| < vert_range_ocn.
    !      - Layer 1 of temperature uses local_range_sst_ocn / srange_sst_ocn (branch above), not the subt values.
    !      Previous lines kept above as comments; backup esm45_pubrel/backup/mod_obs_ocn_pdafomi.F90.pre_vrad23_2026-11-03
    one = 1.0
    vrad = vert_range_ocn
    cradius = (/ crh, crh, NEAREST(vrad, -1.0) /)
    sradius = (/ srh, srh, NEAREST(vrad, -1.0) /)

    CALL PDAFomi_init_dim_obs_l(thisobs_l, thisobs, coords_l, &
         locweight_ocn, cradius, sradius, dim_obs_l)

  END SUBROUTINE ocn_init_dim_obs_l


!-------------------------------------------------------------------------------
  SUBROUTINE ocn_store_free(store)
    TYPE(ocn_obs_store), INTENT(inout) :: store
    IF (ALLOCATED(store%i_index)) DEALLOCATE(store%i_index)
    IF (ALLOCATED(store%j_index)) DEALLOCATE(store%j_index)
    IF (ALLOCATED(store%k_index)) DEALLOCATE(store%k_index)
    store%n = 0
  END SUBROUTINE ocn_store_free

END MODULE mod_obs_ocn_pdafomi
