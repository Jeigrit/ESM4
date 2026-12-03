MODULE mod_gen_model_increment_pdaf

  IMPLICIT NONE
  SAVE

  REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: biodata_ocn, bioinc_ocn, bgbio_ocn

  REAL, ALLOCATABLE, DIMENSION(:,:,:) :: tempdata_ocn, saltdata_ocn
  REAL, ALLOCATABLE, DIMENSION(:,:,:) :: tempinc_ocn, saltinc_ocn
  REAL, ALLOCATABLE, DIMENSION(:,:,:) :: bgtemp_ocn, bgsalt_ocn
  REAL, ALLOCATABLE, DIMENSION(:,:,:) :: k_index

  REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: tempinc_atm, uwndinc_atm, vwndinc_atm
  REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: tempdata_atm, uwnddata_atm, vwnddata_atm
  REAL, ALLOCATABLE, DIMENSION(:,:,:,:) :: bgtemp_atm, bguwnd_atm, bgvwnd_atm
  REAL, ALLOCATABLE, DIMENSION(:,:,:)   :: k_index_atm
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:):: cnt_atm

  INTEGER :: std_mon_ocn, std_day_ocn, std_year_ocn
  INTEGER :: std_hour_ocn = 0   ! wjj: added (2026-10-26), hour of the current period for period_increment = 3 (hourly)
  INTEGER :: temp_cnt, salt_cnt
  INTEGER, ALLOCATABLE, DIMENSION(:) :: bio_cnt
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:):: temp3d_cnt, salt3d_cnt
  INTEGER, ALLOCATABLE, DIMENSION(:,:,:,:):: bio3d_cnt
  INTEGER :: ens_save_ocn = -1   ! wjj: added (2026-10-18), member id of the last call, used by the end-of-run flush

  INTEGER :: std_year_atm, std_mon_atm, std_day_atm
!  INTEGER :: cnt_atm

  CONTAINS

SUBROUTINE gen_model_increment_pdaf_ocn(ens, steps, assim_flag, var_flag, global_data, nbio, in_year, in_mon, in_day)

  USE mod_model, ONLY: isg_ocn, ieg_ocn, jsg_ocn, jeg_ocn, nk_ocn
  USE mod_assimilation, ONLY: dim_ens_ocn, period_increment !!1=monthly meqn, 2=daily mean
  USE mod_assimilation, ONLY: delt_obs_ocn, num_3dvar_ocn ! wjj: removed assim_biovar_num (2026-10-15), bio DA excluded
  USE mod_parallel, ONLY: mype_filter_ocn
  USE axis_utils2_mod,   ONLY: frac_index   ! wjj: axis_utils_mod -> axis_utils2_mod (ESM4.5 FMS), 2026-10-15
  USE mod_model, ONLY: global2_depth_ocn, global_lat_ocn, global_lon_ocn, global_mask_ocn !!optimization ver
  ! wjj: added (2026-10-26), analysis time (set in MOM.F90 before these calls) gives the hour for period_increment = 3
  USE mod_model, ONLY: pdaftime_ocn
  USE time_manager_mod, ONLY: get_date

  IMPLICIT NONE

  INCLUDE 'netcdf.inc'

  INTEGER, INTENT(IN) :: ens
  INTEGER, INTENT(IN) :: steps
  INTEGER, INTENT(IN) :: assim_flag !1=before assim., 2=after assim.
  INTEGER, INTENT(IN) :: var_flag !1=temp, 2=salt, 3=bio
  REAL, DIMENSION(ieg_ocn, jeg_ocn, nk_ocn), INTENT(IN) :: global_data
  INTEGER, INTENT(IN) :: nbio
  INTEGER, INTENT(IN) :: in_year, in_mon, in_day

  REAL, DIMENSION(ieg_ocn) :: ig_var
  REAL, DIMENSION(jeg_ocn) :: jg_var
  CHARACTER(LEN=100) :: nc_filename
  CHARACTER(LEN=4) :: year_string
  CHARACTER(LEN=2) :: mon_string, day_string, ens_string
  INTEGER :: stats, ncfile_id
  INTEGER :: dim_id_ig, dim_id_jg, dim_id_nk, dim_id_nbio
  INTEGER :: dim4_ids(4), dim3_ids(3), dim2_ids(2), dim1_ids
  INTEGER :: id_tempinc, id_saltinc, id_bgtemp, id_bgsalt, id_lon, id_lat, id_depth, id_ig, id_jg
  INTEGER :: id_bioinc, id_bgbio
  INTEGER :: id_tempinc_cnt, id_saltinc_cnt   ! wjj: added (2026-10-18), output of nonzero-increment counts
  INTEGER :: startv4(4), countv4(4), startv3(3), countv3(3), startv2(2), countv2(2), startv1, countv1
  REAL    :: output_depth(36), tmp_inc
  INTEGER :: i, j, k, kk, k1, k2
  REAL    :: kw1, kw2
  INTEGER :: out_nk
  LOGICAL :: mean_flag, inc_flag
  INTEGER :: in_hour, t_yy, t_mo, t_dd, t_mi, t_ss   ! wjj: added (2026-10-26), hour of pdaftime_ocn

!   REAL, DIMENSION(ieg_ocn, jeg_ocn, nk_ocn) :: dummy_data   ! wjj: masked (2026-10-15), unused automatic array


  DATA output_depth/0, 5, 10, 20, 32.5, 51.25, 75, 100, 125, &
                    156.25, 200, 250, 312.5, 400, 500, 600, &
                    700, 800, 900, 1000, 1100, 1200, 1300, &
                    1400, 1537.5, 1750, 2062.5, 2500, 3000, &
                    3500, 4000, 4500, 5000, 5500, 6000, 6500/
  out_nk = 36
  CALL get_date(pdaftime_ocn, t_yy, t_mo, t_dd, in_hour, t_mi, t_ss)   ! wjj: added (2026-10-26), only in_hour is used
  IF ( steps .EQ. delt_obs_ocn .AND. assim_flag .EQ. 1 .AND. var_flag .EQ. 1 ) THEN
    ALLOCATE(tempinc_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    ALLOCATE(saltinc_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    ALLOCATE(tempdata_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    ALLOCATE(saltdata_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    ALLOCATE(bgtemp_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    ALLOCATE(bgsalt_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    IF (.NOT. ALLOCATED(k_index)) ALLOCATE(k_index(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
    std_year_ocn = in_year; std_mon_ocn = in_mon; std_day_ocn = in_day
    std_hour_ocn = in_hour   ! wjj: added (2026-10-26), period_increment = 3
    mean_flag = .FALSE.
    tempinc_ocn = 0.0; saltinc_ocn = 0.0
    bgtemp_ocn = 0.0; bgsalt_ocn = 0.0
    temp_cnt = 0; salt_cnt = 0
 
    ALLOCATE(temp3d_cnt(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk)); temp3d_cnt=0
    ALLOCATE(salt3d_cnt(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk)); salt3d_cnt=0
  END IF
 !IF ( steps .EQ. delt_obs_ocn .AND. assim_flag .EQ. 1 .AND. var_flag .EQ. 3 .AND. nbio .EQ. 1 ) THEN ! wjj: masked (2026-10-15), bio DA excluded 
 !  ALLOCATE(bioinc_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk, assim_biovar_num))
 !  ALLOCATE(biodata_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk, assim_biovar_num))
 !  ALLOCATE(bgbio_ocn(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk, assim_biovar_num))
 !  ALLOCATE(bio_cnt(assim_biovar_num))
 !  IF (.NOT. ALLOCATED(k_index)) ALLOCATE(k_index(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk))
 !  bioinc_ocn = 0.0; bgbio_ocn = 0.0
 !  bio_cnt = 0
 !
 !  ALLOCATE(bio3d_cnt(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn,out_nk, assim_biovar_num)); bio3d_cnt=0
 !END IF   ! wjj: masked (2026-10-15), bio DA excluded

  inc_flag = .FALSE.
  mean_flag = .FALSE.   ! wjj: added (2026-10-15), local flag must be defined on every call (FFLAGS -auto)
  ens_save_ocn = ens   ! wjj: added (2026-10-18), remembered for flush_model_increment_pdaf_ocn

! IF ( period_increment .EQ. 1 .AND. std_mon_ocn .EQ. in_mon .OR. &
!      period_increment .EQ. 2 .AND. std_day_ocn .EQ. in_day ) THEN
  ! wjj: modified (2026-10-26), period_increment = 3: hourly periods (same day and same hour of the analysis time)
  IF ( period_increment .EQ. 1 .AND. std_mon_ocn .EQ. in_mon .OR. &
       period_increment .EQ. 2 .AND. std_day_ocn .EQ. in_day .OR. &
       period_increment .EQ. 3 .AND. std_day_ocn .EQ. in_day .AND. std_hour_ocn .EQ. in_hour ) THEN
    IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 1 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
        tempdata_ocn(i,j,1) = global_data(i,j,1)
        bgtemp_ocn(i,j,1) = bgtemp_ocn(i,j,1) + tempdata_ocn(i,j,1)
        nkdo1: DO kk = 2, out_nk
          k_index(i,j,kk) = frac_index(output_depth(kk),(/global2_depth_ocn(i,j,1:nk_ocn)/)) !!optimization ver
          IF ( k_index(i,j,kk) .LT. 1 .OR. bgtemp_ocn(i,j,kk) .EQ. -999.0 ) THEN
            tempdata_ocn(i,j,kk) = -999.0 !missing value 
            bgtemp_ocn(i,j,kk) = -999.0 !missing value
            CYCLE nkdo1
          END IF
          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          tempdata_ocn(i,j,kk) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
          bgtemp_ocn(i,j,kk) = bgtemp_ocn(i,j,kk) + tempdata_ocn(i,j,kk)
        END DO nkdo1
        ELSE
          tempdata_ocn(i,j,:) = -999.0 !missing value
          bgtemp_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO
      temp_cnt = temp_cnt + 1
    ELSE IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 2 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
        saltdata_ocn(i,j,1) = global_data(i,j,1)
        bgsalt_ocn(i,j,1) = bgsalt_ocn(i,j,1) + saltdata_ocn(i,j,1)
        nkdo2: DO kk = 2, out_nk
          IF ( k_index(i,j,kk) .LT. 1 .OR. bgsalt_ocn(i,j,kk) .EQ. -999.0 ) THEN
            saltdata_ocn(i,j,kk) = -999.0 !missing value
            bgsalt_ocn(i,j,kk) = -999.0 !missing value
            CYCLE nkdo2
          END IF
          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          saltdata_ocn(i,j,kk) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
          bgsalt_ocn(i,j,kk) = bgsalt_ocn(i,j,kk) + saltdata_ocn(i,j,kk)
        END DO nkdo2
        ELSE
          saltdata_ocn(i,j,:) = -999.0 !missing value
          bgsalt_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO
      salt_cnt = salt_cnt + 1
  ! ELSE IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
  !   DO j = jsg_ocn, jeg_ocn                                ! wjj: masked (2026-10-15), bio DA excluded
  !   DO i = isg_ocn, ieg_ocn                                ! wjj: masked (2026-10-15), bio DA excluded
  !     IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
  !     biodata_ocn(i,j,1,nbio) = global_data(i,j,1)
  !     bgbio_ocn(i,j,1,nbio) = bgbio_ocn(i,j,1,nbio) + biodata_ocn(i,j,1,nbio)
  !     nkdo3: DO kk = 2, out_nk
  !     !  k_index(i,j,kk) = frac_index(output_depth(kk),(/global2_depth_ocn(i,j,1:nk_ocn)/)) !!optimization ver
  !       IF ( k_index(i,j,kk) .LT. 1 .OR. bgbio_ocn(i,j,kk,nbio) .EQ. -999.0 ) THEN
  !         biodata_ocn(i,j,kk,nbio) = -999.0 !missing value
  !         bgbio_ocn(i,j,kk,nbio) = -999.0 !missing value
  !         CYCLE nkdo3
  !       END IF
  !       k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
  !       kw1 = k_index(i,j,kk) - REAL(k1)
  !       kw2 = REAL(k2) - k_index(i,j,kk)
  !       biodata_ocn(i,j,kk,nbio) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
  !       bgbio_ocn(i,j,kk,nbio) = bgbio_ocn(i,j,kk,nbio) + biodata_ocn(i,j,kk,nbio)
  !     END DO nkdo3
  !     ELSE
  !       biodata_ocn(i,j,:,nbio) = -999.0 !missing value
  !       bgbio_ocn(i,j,:,nbio) = -999.0 !missing value
  !     END IF
  !   END DO                            ! wjj: masked (2026-10-15), bio DA excluded
  !   END DO                            ! wjj: masked (2026-10-15), bio DA excluded     
  !   bio_cnt(nbio) = bio_cnt(nbio) + 1 ! wjj: masked (2026-10-15), bio DA excluded  
    ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 1 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
        tmp_inc = global_data(i,j,1) - tempdata_ocn(i,j,1)
        IF ( tmp_inc .NE. 0.0 ) THEN
          temp3d_cnt(i,j,1) = temp3d_cnt(i,j,1) + 1
          inc_flag = .TRUE.
        END IF
        tempinc_ocn(i,j,1) = tempinc_ocn(i,j,1) + tmp_inc
        nkdo4: DO kk = 2, out_nk
!          IF ( k_index(i,j,kk) .LT. 1 .OR. tempinc_ocn(i,j,kk) .EQ. -999.0 ) THEN
          IF ( k_index(i,j,kk) .LT. 1 .OR. tempinc_ocn(i,j,kk) .EQ. -999.0 .OR. &
               tempdata_ocn(i,j,kk) .EQ. -999.0 ) THEN  ! wjj: modified (2026-10-18), missing background -> no increment
            tempinc_ocn(i,j,kk) = -999.0 !missing value)
            CYCLE nkdo4
          END IF
          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          tmp_inc = (global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1) - tempdata_ocn(i,j,kk)
          IF ( tmp_inc .NE. 0.0 ) THEN
            temp3d_cnt(i,j,kk) = temp3d_cnt(i,j,kk) + 1
            inc_flag = .TRUE.
          END IF
          tempinc_ocn(i,j,kk) = tempinc_ocn(i,j,kk) + tmp_inc
        END DO nkdo4
        ELSE
          tempinc_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO

! wjj: masked (2026-10-23), the background of an analysis with no increment is no longer removed from bgtemp:
!      bgtemp is the mean model temperature over all analyses of the period. With one analysis per day and no
!      increment the removal leaves temp_cnt = 0 and bgtemp = 0 (job 270 file: bg_temp_cnt = 0, bgtemp = 0).
!      Diagnostic output only.
!      IF ( .NOT. inc_flag ) THEN   ! wjj: was inc_flag .EQ. .FALSE. (non-standard), 2026-10-15
!        DO kk = 1, out_nk
!        DO j = jsg_ocn, jeg_ocn
!        DO i = isg_ocn, ieg_ocn
!          IF ( bgtemp_ocn(i,j,kk) .NE. -999.0 ) THEN
!            bgtemp_ocn(i,j,kk) = bgtemp_ocn(i,j,kk) - tempdata_ocn(i,j,kk)
!          END IF
!        END DO
!        END DO
!        END DO
!        temp_cnt = temp_cnt - 1
!      END IF

    ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 2 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
        tmp_inc = global_data(i,j,1) - saltdata_ocn(i,j,1)
        IF ( tmp_inc .NE. 0.0 ) THEN
          salt3d_cnt(i,j,1) = salt3d_cnt(i,j,1) + 1
          inc_flag = .TRUE.
        END IF
        saltinc_ocn(i,j,1) = saltinc_ocn(i,j,1) + tmp_inc
        nkdo5: DO kk = 2, out_nk
!          IF ( k_index(i,j,kk) .LT. 1 .OR. saltinc_ocn(i,j,kk) .EQ. -999.0 ) THEN
          IF ( k_index(i,j,kk) .LT. 1 .OR. saltinc_ocn(i,j,kk) .EQ. -999.0 .OR. &
               saltdata_ocn(i,j,kk) .EQ. -999.0 ) THEN  ! wjj: modified (2026-10-18), missing background -> no increment
            saltinc_ocn(i,j,kk) = -999.0 !missing value
            CYCLE nkdo5
          END IF
          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          tmp_inc = (global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1) - saltdata_ocn(i,j,kk)
          IF ( tmp_inc .NE. 0.0 ) THEN
            salt3d_cnt(i,j,kk) = salt3d_cnt(i,j,kk) + 1
            inc_flag = .TRUE.
          END IF
          saltinc_ocn(i,j,kk) = saltinc_ocn(i,j,kk) + tmp_inc
        END DO nkdo5
        ELSE
          saltinc_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO

! wjj: masked (2026-10-23), same as temperature: bgsalt keeps the background of every analysis of the period
!      IF ( .NOT. inc_flag ) THEN   ! wjj: was inc_flag .EQ. .FALSE. (non-standard), 2026-10-15
!        DO kk = 1, out_nk
!        DO j = jsg_ocn, jeg_ocn
!        DO i = isg_ocn, ieg_ocn
!          IF ( bgsalt_ocn(i,j,kk) .NE. -999.0 ) THEN
!            bgsalt_ocn(i,j,kk) = bgsalt_ocn(i,j,kk) - saltdata_ocn(i,j,kk)
!          END IF
!        END DO
!        END DO
!        END DO
!        salt_cnt = salt_cnt - 1
!      END IF
      
  ! ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
  !   DO j = jsg_ocn, jeg_ocn
  !   DO i = isg_ocn, ieg_ocn
  !     IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
  !     tmp_inc = global_data(i,j,1) - biodata_ocn(i,j,1,nbio)
  !     IF ( tmp_inc .NE. 0.0 ) THEN
  !       bio3d_cnt(i,j,1,nbio) = bio3d_cnt(i,j,1,nbio) + 1
  !       inc_flag = .TRUE.
  !     END IF
  !     bioinc_ocn(i,j,1,nbio) = bioinc_ocn(i,j,1,nbio) + tmp_inc
  !     nkdo6: DO kk = 2, out_nk
  !       IF ( k_index(i,j,kk) .LT. 1 .OR. bioinc_ocn(i,j,kk,nbio) .EQ. -999.0 ) THEN
  !         bioinc_ocn(i,j,kk,nbio) = -999.0 !missing value
  !         CYCLE nkdo6
  !       END IF
  !       k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
  !       kw1 = k_index(i,j,kk) - REAL(k1)
  !       kw2 = REAL(k2) - k_index(i,j,kk)
  !       tmp_inc = (global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1) - biodata_ocn(i,j,kk,nbio)
  !       IF ( tmp_inc .NE. 0.0 ) THEN
  !         bio3d_cnt(i,j,kk,nbio) = bio3d_cnt(i,j,kk,nbio) + 1
  !         inc_flag = .TRUE.
  !       END IF
  !       bioinc_ocn(i,j,kk,nbio) = bioinc_ocn(i,j,kk,nbio) + tmp_inc
  !     END DO nkdo6
  !     ELSE
  !       bioinc_ocn(i,j,:,nbio) = -999.0 !missing value
  !     END IF
  !   END DO
  !   END DO

  !   IF ( .NOT. inc_flag ) THEN   ! wjj: was inc_flag .EQ. .FALSE. (non-standard), 2026-10-15
  !     DO kk = 1, out_nk
  !     DO j = jsg_ocn, jeg_ocn
  !     DO i = isg_ocn, ieg_ocn
  !       IF ( bgbio_ocn(i,j,kk,nbio) .NE. -999.0 ) THEN
  !         bgbio_ocn(i,j,kk,nbio) = bgbio_ocn(i,j,kk,nbio) - biodata_ocn(i,j,kk,nbio)
  !       END IF
  !     END DO
  !     END DO
  !     END DO
  !     bio_cnt(nbio) = bio_cnt(nbio) - 1
  !   END IF                  ! wjj: masked (2026-10-15), bio DA excluded

    END IF
    mean_flag = .FALSE.

! ELSE IF ( period_increment .EQ. 1 .AND. std_mon_ocn .NE. in_mon .OR. &
!           period_increment .EQ. 2 .AND. std_day_ocn .NE. in_day ) THEN
  ! wjj: modified (2026-10-26), period_increment = 3: a new hour (or a new day) closes the hourly period
  ELSE IF ( period_increment .EQ. 1 .AND. std_mon_ocn .NE. in_mon .OR. &
            period_increment .EQ. 2 .AND. std_day_ocn .NE. in_day .OR. &
            period_increment .EQ. 3 .AND. (std_day_ocn .NE. in_day .OR. std_hour_ocn .NE. in_hour) ) THEN
    !only assim_flag = 1
    IF ( var_flag .EQ. 1 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
          IF ( temp3d_cnt(i,j,1) .NE. 0 ) THEN 
            tempinc_ocn(i,j,1) = tempinc_ocn(i,j,1) / REAL(temp3d_cnt(i,j,1))
          END IF
        IF ( temp_cnt .NE. 0 ) THEN
          bgtemp_ocn(i,j,1) = bgtemp_ocn(i,j,1) / REAL(temp_cnt)
        END IF
        tempdata_ocn(i,j,1) = global_data(i,j,1)
        nkdo7: DO kk = 2, out_nk
!!          k_index(i,j,kk) = frac_index(output_depth(kk),(/global_depth_ocn(i,j,1:nk_ocn,ens)/)) !!optimization ver
          k_index(i,j,kk) = frac_index(output_depth(kk),(/global2_depth_ocn(i,j,1:nk_ocn)/)) !!optimization ver
!          IF ( k_index(i,j,kk) .LT. 1 .OR. bgtemp_ocn(i,j,kk) .EQ. -999.0 ) THEN
!            tempdata_ocn(i,j,kk) = -999.0 !missing value
!            CYCLE nkdo7
!          END IF
!          IF ( temp3d_cnt(i,j,kk) .NE. 0 ) THEN
!            tempinc_ocn(i,j,kk) = tempinc_ocn(i,j,kk) / REAL(temp3d_cnt(i,j,kk))
!          END IF
!          IF ( temp_cnt .NE. 0 ) THEN
!            bgtemp_ocn(i,j,kk) = bgtemp_ocn(i,j,kk) / REAL(temp_cnt)
!          END IF
! wjj: modified (2026-10-18), close the previous day by its own missing flags and start the new day by the
!      new k_index only (4.1 combined both with OR: fake increments ~ +999 or sums instead of means)
          IF ( temp3d_cnt(i,j,kk) .NE. 0 .AND. tempinc_ocn(i,j,kk) .NE. -999.0 ) THEN
            tempinc_ocn(i,j,kk) = tempinc_ocn(i,j,kk) / REAL(temp3d_cnt(i,j,kk))
          END IF
          IF ( temp_cnt .NE. 0 .AND. bgtemp_ocn(i,j,kk) .NE. -999.0 ) THEN
            bgtemp_ocn(i,j,kk) = bgtemp_ocn(i,j,kk) / REAL(temp_cnt)
          END IF
          IF ( k_index(i,j,kk) .LT. 1 ) THEN
            tempdata_ocn(i,j,kk) = -999.0 !missing value
            CYCLE nkdo7
          END IF

          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          tempdata_ocn(i,j,kk) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
        END DO nkdo7
        ELSE
          tempdata_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO

    END IF
    IF ( var_flag .EQ. 2 ) THEN
      DO j = jsg_ocn, jeg_ocn
      DO i = isg_ocn, ieg_ocn
        IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
          IF ( salt3d_cnt(i,j,1) .NE. 0 ) THEN
            saltinc_ocn(i,j,1) = saltinc_ocn(i,j,1) / REAL(salt3d_cnt(i,j,1))
          END IF
        IF ( salt_cnt .NE. 0 ) THEN
          bgsalt_ocn(i,j,1) = bgsalt_ocn(i,j,1) / REAL(salt_cnt)
        END IF
        saltdata_ocn(i,j,1) = global_data(i,j,1)
        nkdo8: DO kk = 2, out_nk
!          IF ( k_index(i,j,kk) .LT. 1 .OR. bgsalt_ocn(i,j,kk) .EQ. -999.0 ) THEN
!            saltdata_ocn(i,j,kk) = -999.0 !missing value
!            CYCLE nkdo8
!          END IF
!          IF ( salt3d_cnt(i,j,kk) .NE. 0 ) THEN
!            saltinc_ocn(i,j,kk) = saltinc_ocn(i,j,kk) / REAL(salt3d_cnt(i,j,kk))
!          END IF
!          IF ( salt_cnt .NE. 0 ) THEN
!            bgsalt_ocn(i,j,kk) = bgsalt_ocn(i,j,kk) / REAL(salt_cnt)
!          END IF
! wjj: modified (2026-10-18), same split as temperature (previous-day closing vs new-day start)
          IF ( salt3d_cnt(i,j,kk) .NE. 0 .AND. saltinc_ocn(i,j,kk) .NE. -999.0 ) THEN
            saltinc_ocn(i,j,kk) = saltinc_ocn(i,j,kk) / REAL(salt3d_cnt(i,j,kk))
          END IF
          IF ( salt_cnt .NE. 0 .AND. bgsalt_ocn(i,j,kk) .NE. -999.0 ) THEN
            bgsalt_ocn(i,j,kk) = bgsalt_ocn(i,j,kk) / REAL(salt_cnt)
          END IF
          IF ( k_index(i,j,kk) .LT. 1 ) THEN
            saltdata_ocn(i,j,kk) = -999.0 !missing value
            CYCLE nkdo8
          END IF

          k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
          kw1 = k_index(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index(i,j,kk)
          saltdata_ocn(i,j,kk) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
        END DO nkdo8
        ELSE
          saltdata_ocn(i,j,:) = -999.0 !missing value
        END IF
      END DO
      END DO
      IF ( num_3dvar_ocn .EQ. 2 ) mean_flag= .TRUE.
    END IF
  ! IF ( var_flag .EQ. 3 ) THEN  ! wjj: masked (2026-10-15), bio DA excluded
  !   DO j = jsg_ocn, jeg_ocn
  !   DO i = isg_ocn, ieg_ocn
  !     IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
  !       IF ( bio3d_cnt(i,j,1,nbio) .NE. 0 ) THEN
  !         bioinc_ocn(i,j,1,nbio) = bioinc_ocn(i,j,1,nbio) / REAL(bio3d_cnt(i,j,1,nbio))
  !       END IF
  !     IF ( bio_cnt(nbio) .NE. 0 ) THEN
  !       bgbio_ocn(i,j,1,nbio) = bgbio_ocn(i,j,1,nbio) / REAL(bio_cnt(nbio))
  !     END IF
  !     biodata_ocn(i,j,1,nbio) = global_data(i,j,1)
  !     nkdo9: DO kk = 2, out_nk
  !       IF ( k_index(i,j,kk) .LT. 1 .OR. bgbio_ocn(i,j,kk,nbio) .EQ. -999.0 ) THEN
  !         biodata_ocn(i,j,kk,nbio) = -999.0 !missing value
  !         CYCLE nkdo9
  !       END IF
  !       IF ( bio3d_cnt(i,j,kk,nbio) .NE. 0 ) THEN
  !         bioinc_ocn(i,j,kk,nbio) = bioinc_ocn(i,j,kk,nbio) / REAL(bio3d_cnt(i,j,kk,nbio))
  !       END IF
  !       IF ( bio_cnt(nbio) .NE. 0 ) THEN
  !         bgbio_ocn(i,j,kk,nbio) = bgbio_ocn(i,j,kk,nbio) / REAL(bio_cnt(nbio)) 
  !       END IF

  !       k1 = FLOOR(k_index(i,j,kk)); k2 = FLOOR(k_index(i,j,kk)) + 1
  !       kw1 = k_index(i,j,kk) - REAL(k1)
  !       kw2 = REAL(k2) - k_index(i,j,kk)
  !       biodata_ocn(i,j,kk,nbio) = global_data(i,j,k1) * kw2 + global_data(i,j,k2) * kw1
  !     END DO nkdo9
  !     ELSE
  !       biodata_ocn(i,j,:,nbio) = -999.0 !missing value
  !     END IF
  !   END DO
  !   END DO
  !   IF ( nbio .EQ. assim_biovar_num ) mean_flag = .TRUE.
  ! END IF                       ! wjj: masked (2026-10-15), bio DA excluded
  END IF

  IF ( mean_flag ) THEN !assim_flag = 1
    CALL write_increment_file_ocn(ens, out_nk, output_depth)  ! wjj: added (2026-10-18), writing moved to a
                                                              ! routine shared with the end-of-run flush;
                                                              ! the original lines are kept below as comments

!    DO i = 1, ieg_ocn-isg_ocn+1
!      ig_var(i)=i
!    END DO
!    DO j = 1, jeg_ocn-jsg_ocn+1
!      jg_var(j)=j
!    END DO

!    WRITE(year_string, '(i4.4)') std_year_ocn
!    WRITE(mon_string, '(i2.2)') std_mon_ocn
!    WRITE(day_string, '(i2.2)') std_day_ocn
!    WRITE(ens_string, '(i2.2)') ens

!    IF ( period_increment .EQ. 1 ) THEN
!      nc_filename = 'ocn_model_increment_'//year_string//mon_string//'_ens'//ens_string//'.nc'
!    ELSE IF ( period_increment .EQ. 2 ) THEN
!      nc_filename = 'ocn_model_increment_'//year_string//mon_string//day_string//'_ens'//ens_string//'.nc'
!    END IF

!    stats = NF_CREATE(TRIM(nc_filename), NF_NETCDF4, ncfile_id)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_CREATE ERROR'

!    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'title', LEN_TRIM('gen_model_increment_pdaf_ocn model increments'), TRIM('gen_model_increment_pdaf_ocn model increments'))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT ERROR'

!    !!Define dimension
!    stats = NF_DEF_DIM(ncfile_id, 'ig', ieg_ocn-isg_ocn+1, dim_id_ig)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM ig ERROR'

!    stats = NF_DEF_DIM(ncfile_id, 'jg', jeg_ocn-jsg_ocn+1, dim_id_jg)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM jg ERROR'

!    stats = NF_DEF_DIM(ncfile_id, 'depth', out_nk, dim_id_nk)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM nk ERROR'


!  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
!  !   stats = NF_DEF_DIM(ncfile_id, 'biovar', assim_biovar_num, dim_id_nbio)
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM nbio ERROR'
!  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

!    !!Define variables
!    dim1_ids = dim_id_ig
!    stats = NF_DEF_VAR(ncfile_id, 'ig', NF_DOUBLE, 1, dim1_ids, id_ig)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR ig ERROR'

!    dim1_ids = dim_id_jg
!    stats = NF_DEF_VAR(ncfile_id, 'jg', NF_DOUBLE, 1, dim1_ids, id_jg)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR jg ERROR'

!    dim1_ids = dim_id_nk
!    stats = NF_DEF_VAR(ncfile_id, 'depth', NF_DOUBLE, 1, dim1_ids, id_depth)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Depth ERROR'

!    dim2_ids(1) = dim_id_ig
!    dim2_ids(2) = dim_id_jg
!    stats = NF_DEF_VAR(ncfile_id, 'lon', NF_DOUBLE, 2, dim2_ids, id_lon)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Lon ERROR'

!    stats = NF_DEF_VAR(ncfile_id, 'lat', NF_DOUBLE, 2, dim2_ids, id_lat)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Lat ERROR'
    
!    dim3_ids(1) = dim_id_ig
!    dim3_ids(2) = dim_id_jg
!    dim3_ids(3) = dim_id_nk
!    stats = NF_DEF_VAR(ncfile_id, 'tempinc', NF_DOUBLE, 3, dim3_ids, id_tempinc)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR tempinc ERROR'

!    stats = NF_DEF_VAR(ncfile_id, 'saltinc', NF_DOUBLE, 3, dim3_ids, id_saltinc)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR saltinc ERROR'

!    stats = NF_DEF_VAR(ncfile_id, 'bgtemp', NF_DOUBLE, 3, dim3_ids, id_bgtemp)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgtemp ERROR'

!    stats = NF_DEF_VAR(ncfile_id, 'bgsalt', NF_DOUBLE, 3, dim3_ids, id_bgsalt)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgsalt ERROR'

!    stats = NF_DEF_VAR_FILL(ncfile_id, id_tempinc, 0, -999.0)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL tempinc ERROR', stats

!    stats = NF_DEF_VAR_FILL(ncfile_id, id_saltinc, 0, -999.0)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL saltinc ERROR'

!    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgtemp, 0, -999.0)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgtemp ERROR'

!    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgsalt, 0, -999.0)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgsalt ERROR'

!! wjj: added (2026-10-18), counts behind the means (user request): per point/depth number of analyses with a
!!      nonzero increment (denominator of tempinc/saltinc), and the number of background samples (global attributes)
!    stats = NF_DEF_VAR(ncfile_id, 'tempinc_cnt', NF_INT, 3, dim3_ids, id_tempinc_cnt)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR tempinc_cnt ERROR'
!    stats = NF_PUT_ATT_TEXT(ncfile_id, id_tempinc_cnt, 'long_name', &
!            LEN_TRIM('count of nonzero temperature increments accumulated before any missing flag in the '// &
!                     'accumulation period; denominator of tempinc only where tempinc is not -999 and count > 0'), &
!            TRIM('count of nonzero temperature increments accumulated before any missing flag in the '// &
!                 'accumulation period; denominator of tempinc only where tempinc is not -999 and count > 0'))  ! wjj: modified (2026-10-18)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT tempinc_cnt ERROR'
!    stats = NF_DEF_VAR(ncfile_id, 'saltinc_cnt', NF_INT, 3, dim3_ids, id_saltinc_cnt)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR saltinc_cnt ERROR'
!    stats = NF_PUT_ATT_TEXT(ncfile_id, id_saltinc_cnt, 'long_name', &
!            LEN_TRIM('count of nonzero salinity increments accumulated before any missing flag in the '// &
!                     'accumulation period; denominator of saltinc only where saltinc is not -999 and count > 0'), &
!            TRIM('count of nonzero salinity increments accumulated before any missing flag in the '// &
!                 'accumulation period; denominator of saltinc only where saltinc is not -999 and count > 0'))  ! wjj: modified (2026-10-18)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT saltinc_cnt ERROR'
!    stats = NF_PUT_ATT_INT(ncfile_id, NF_GLOBAL, 'bg_temp_cnt', NF_INT, 1, temp_cnt)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_INT bg_temp_cnt ERROR'
!    stats = NF_PUT_ATT_INT(ncfile_id, NF_GLOBAL, 'bg_salt_cnt', NF_INT, 1, salt_cnt)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_INT bg_salt_cnt ERROR'
!    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'count_note', &
!            LEN_TRIM('bg_temp_cnt/bg_salt_cnt are denominators of bgtemp/bgsalt only where those are not -999 '// &
!                     'and the count > 0'), &
!            TRIM('bg_temp_cnt/bg_salt_cnt are denominators of bgtemp/bgsalt only where those are not -999 '// &
!                 'and the count > 0'))  ! wjj: added (2026-10-18)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT count_note ERROR'

!  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
!  !   dim4_ids(1) = dim_id_ig
!  !   dim4_ids(2) = dim_id_jg
!  !   dim4_ids(3) = dim_id_nk
!  !   dim4_ids(4) = dim_id_nbio !!9biovar

!  !   stats = NF_DEF_VAR(ncfile_id, 'bioinc', NF_DOUBLE, 4, dim4_ids, id_bioinc)
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bioinc ERROR'

!  !   stats = NF_DEF_VAR(ncfile_id, 'bgbio', NF_DOUBLE, 4, dim4_ids, id_bgbio)
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgbio ERROR'

!  !   stats = NF_DEF_VAR_FILL(ncfile_id, id_bioinc, 0, -999.0)
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bioinc ERROR'
!  ! 
!  !   stats = NF_DEF_VAR_FILL(ncfile_id, id_bgbio, 0, -999.0)
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgbio ERROR'
!  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

!    stats = NF_ENDDEF(ncfile_id)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_ENDDEF ERROR'

!    !!Write
!    startv1 = 1
!    countv1 = ieg_ocn-isg_ocn+1
!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_ig, startv1, countv1, ig_var)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_ig ERROR'

!    startv1 = 1
!    countv1 = jeg_ocn-jsg_ocn+1
!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_jg, startv1, countv1, jg_var)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_jg ERROR'

!    startv1 = 1
!    countv1 = out_nk
!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_depth, startv1, countv1, output_depth)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_depth ERROR'

!    startv2(1) = 1
!    countv2(1) = ieg_ocn-isg_ocn+1
!    startv2(2) = 1
!    countv2(2) = jeg_ocn-jsg_ocn+1
!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_lon, startv2, countv2, global_lon_ocn(:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_lon ERROR'

!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_lat, startv2, countv2, global_lat_ocn(:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_lon ERROR'

!    startv3(1) = 1
!    countv3(1) = ieg_ocn-isg_ocn+1
!    startv3(2) = 1
!    countv3(2) = jeg_ocn-jsg_ocn+1
!    startv3(3) = 1
!    countv3(3) = out_nk

!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_tempinc, startv3, countv3, tempinc_ocn(:,:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_tempinc ERROR'

!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_saltinc, startv3, countv3, saltinc_ocn(:,:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_saltinc ERROR'

!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgtemp, startv3, countv3, bgtemp_ocn(:,:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgtemp ERROR'

!    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgsalt, startv3, countv3, bgsalt_ocn(:,:,:))
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgsalt ERROR'

!    stats = NF_PUT_VARA_INT(ncfile_id, id_tempinc_cnt, startv3, countv3, temp3d_cnt(:,:,:))  ! wjj: added (2026-10-18)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_INT id_tempinc_cnt ERROR'
!    stats = NF_PUT_VARA_INT(ncfile_id, id_saltinc_cnt, startv3, countv3, salt3d_cnt(:,:,:))  ! wjj: added (2026-10-18)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_INT id_saltinc_cnt ERROR'

!  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
!  !   startv4(1) = 1
!  !   countv4(1) = ieg_ocn-isg_ocn+1
!  !   startv4(2) = 1
!  !   countv4(2) = jeg_ocn-jsg_ocn+1
!  !   startv4(3) = 1
!  !   countv4(3) = out_nk
!  !   startv4(4) = 1
!  !   countv4(4) = assim_biovar_num !!9biovar
!  ! 
!  !   stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bioinc, startv4, countv4, bioinc_ocn(:,:,:,:))
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bioinc ERROR'

!  !   stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgbio, startv4, countv4, bgbio_ocn(:,:,:,:))
!  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgbio ERROR'
!  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

    tempinc_ocn = 0.0 !reset
    saltinc_ocn = 0.0 !reset
    std_year_ocn = in_year !reset
    std_mon_ocn = in_mon !reset
    std_day_ocn = in_day !reset
    std_hour_ocn = in_hour !reset   ! wjj: added (2026-10-26), period_increment = 3
    mean_flag = .FALSE.  !reset
    temp_cnt = 1
    salt_cnt = 1
    temp3d_cnt = 0 !reset
    salt3d_cnt = 0 !reset
    bgtemp_ocn(:,:,:) = tempdata_ocn(:,:,:)
    bgsalt_ocn(:,:,:) = saltdata_ocn(:,:,:)

  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN            ! wjj: masked (2026-10-15),
  !   bioinc_ocn = 0.0 !reset                   ! bio DA excluded          
  !   bio_cnt(:) = 1                            ! wjj: masked (2026-10-15),    
  !   bio3d_cnt = 0 !reset                      ! bio DA excluded            
  !   bgbio_ocn(:,:,:,:) = biodata_ocn(:,:,:,:) ! wjj: masked (2026-10-15), 
  ! END IF                                      ! bio DA excluded          

!    stats = NF_CLOSE(ncfile_id)
!    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_CLOSE ERROR'

  END IF !IF ( mean_flag ) THEN

END SUBROUTINE gen_model_increment_pdaf_ocn

! wjj: added (2026-10-18), netCDF writing of one accumulation period (moved unchanged from
!      gen_model_increment_pdaf_ocn, lines kept there as comments) so that the end-of-run flush can use it
SUBROUTINE write_increment_file_ocn(ens, out_nk, output_depth)

  USE mod_model, ONLY: isg_ocn, ieg_ocn, jsg_ocn, jeg_ocn, global_lat_ocn, global_lon_ocn
  USE mod_assimilation, ONLY: period_increment

  IMPLICIT NONE

  INCLUDE 'netcdf.inc'

  INTEGER, INTENT(IN) :: ens, out_nk
  REAL,    INTENT(IN) :: output_depth(out_nk)

  REAL, DIMENSION(ieg_ocn) :: ig_var
  REAL, DIMENSION(jeg_ocn) :: jg_var
  CHARACTER(LEN=100) :: nc_filename
  CHARACTER(LEN=4) :: year_string
  CHARACTER(LEN=2) :: mon_string, day_string, ens_string
  CHARACTER(LEN=2) :: hour_string   ! wjj: added (2026-10-26), period_increment = 3
  INTEGER :: stats, ncfile_id
  INTEGER :: dim_id_ig, dim_id_jg, dim_id_nk, dim_id_nbio
  INTEGER :: dim4_ids(4), dim3_ids(3), dim2_ids(2), dim1_ids
  INTEGER :: id_tempinc, id_saltinc, id_bgtemp, id_bgsalt, id_lon, id_lat, id_depth, id_ig, id_jg
  INTEGER :: id_bioinc, id_bgbio
  INTEGER :: id_tempinc_cnt, id_saltinc_cnt
  INTEGER :: startv4(4), countv4(4), startv3(3), countv3(3), startv2(2), countv2(2), startv1, countv1
  INTEGER :: i, j

    DO i = 1, ieg_ocn-isg_ocn+1
      ig_var(i)=i
    END DO
    DO j = 1, jeg_ocn-jsg_ocn+1
      jg_var(j)=j
    END DO

    WRITE(year_string, '(i4.4)') std_year_ocn
    WRITE(mon_string, '(i2.2)') std_mon_ocn
    WRITE(day_string, '(i2.2)') std_day_ocn
    WRITE(hour_string, '(i2.2)') std_hour_ocn   ! wjj: added (2026-10-26), period_increment = 3
    WRITE(ens_string, '(i2.2)') ens

    IF ( period_increment .EQ. 1 ) THEN
!     nc_filename = 'ocn_model_increment_'//year_string//mon_string//'_ens'//ens_string//'.nc'
      ! wjj: modified (2026-10-23), FMS-style name YYYYMM.ocean_model_increment.ens_NN.nc
      nc_filename = year_string//mon_string//'.ocean_model_increment.ens_'//ens_string//'.nc'
    ELSE IF ( period_increment .EQ. 2 ) THEN
!     nc_filename = 'ocn_model_increment_'//year_string//mon_string//day_string//'_ens'//ens_string//'.nc'
      ! wjj: modified (2026-10-23), FMS-style name YYYYMMDD.ocean_model_increment.ens_NN.nc
      nc_filename = year_string//mon_string//day_string//'.ocean_model_increment.ens_'//ens_string//'.nc'
    ELSE IF ( period_increment .EQ. 3 ) THEN
      ! wjj: added (2026-10-26), hourly periods: YYYYMMDDHH.ocean_model_increment.ens_NN.nc
      !      (HH = hour of the analyses in the period: HH:00, HH:15, HH:30, HH:45 with delt_obs_ocn 1 and DT 900 s)
      nc_filename = year_string//mon_string//day_string//hour_string//'.ocean_model_increment.ens_'//ens_string//'.nc'
    END IF

    stats = NF_CREATE(TRIM(nc_filename), NF_NETCDF4, ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_CREATE ERROR'

    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'title', LEN_TRIM('gen_model_increment_pdaf_ocn model increments'), TRIM('gen_model_increment_pdaf_ocn model increments'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT ERROR'

    !!Define dimension
    stats = NF_DEF_DIM(ncfile_id, 'ig', ieg_ocn-isg_ocn+1, dim_id_ig)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM ig ERROR'

    stats = NF_DEF_DIM(ncfile_id, 'jg', jeg_ocn-jsg_ocn+1, dim_id_jg)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM jg ERROR'

    stats = NF_DEF_DIM(ncfile_id, 'depth', out_nk, dim_id_nk)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM nk ERROR'


  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
  !   stats = NF_DEF_DIM(ncfile_id, 'biovar', assim_biovar_num, dim_id_nbio)
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_DIM nbio ERROR'
  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

    !!Define variables
    dim1_ids = dim_id_ig
    stats = NF_DEF_VAR(ncfile_id, 'ig', NF_DOUBLE, 1, dim1_ids, id_ig)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR ig ERROR'

    dim1_ids = dim_id_jg
    stats = NF_DEF_VAR(ncfile_id, 'jg', NF_DOUBLE, 1, dim1_ids, id_jg)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR jg ERROR'

    dim1_ids = dim_id_nk
    stats = NF_DEF_VAR(ncfile_id, 'depth', NF_DOUBLE, 1, dim1_ids, id_depth)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Depth ERROR'

    dim2_ids(1) = dim_id_ig
    dim2_ids(2) = dim_id_jg
    stats = NF_DEF_VAR(ncfile_id, 'lon', NF_DOUBLE, 2, dim2_ids, id_lon)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Lon ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'lat', NF_DOUBLE, 2, dim2_ids, id_lat)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR Lat ERROR'
    
    dim3_ids(1) = dim_id_ig
    dim3_ids(2) = dim_id_jg
    dim3_ids(3) = dim_id_nk
    stats = NF_DEF_VAR(ncfile_id, 'tempinc', NF_DOUBLE, 3, dim3_ids, id_tempinc)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR tempinc ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'saltinc', NF_DOUBLE, 3, dim3_ids, id_saltinc)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR saltinc ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'bgtemp', NF_DOUBLE, 3, dim3_ids, id_bgtemp)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgtemp ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'bgsalt', NF_DOUBLE, 3, dim3_ids, id_bgsalt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgsalt ERROR'

    stats = NF_DEF_VAR_FILL(ncfile_id, id_tempinc, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL tempinc ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_saltinc, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL saltinc ERROR'

    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgtemp, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgtemp ERROR'

    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgsalt, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgsalt ERROR'

! wjj: added (2026-10-18), counts behind the means (user request): per point/depth number of analyses with a
!      nonzero increment (denominator of tempinc/saltinc), and the number of background samples (global attributes)
    stats = NF_DEF_VAR(ncfile_id, 'tempinc_cnt', NF_INT, 3, dim3_ids, id_tempinc_cnt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR tempinc_cnt ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_tempinc_cnt, 'long_name', &
            LEN_TRIM('count of nonzero temperature increments accumulated before any missing flag in the '// &
                     'accumulation period; denominator of tempinc only where tempinc is not -999 and count > 0'), &
            TRIM('count of nonzero temperature increments accumulated before any missing flag in the '// &
                 'accumulation period; denominator of tempinc only where tempinc is not -999 and count > 0'))  ! wjj: modified (2026-10-18)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT tempinc_cnt ERROR'
    stats = NF_DEF_VAR(ncfile_id, 'saltinc_cnt', NF_INT, 3, dim3_ids, id_saltinc_cnt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR saltinc_cnt ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_saltinc_cnt, 'long_name', &
            LEN_TRIM('count of nonzero salinity increments accumulated before any missing flag in the '// &
                     'accumulation period; denominator of saltinc only where saltinc is not -999 and count > 0'), &
            TRIM('count of nonzero salinity increments accumulated before any missing flag in the '// &
                 'accumulation period; denominator of saltinc only where saltinc is not -999 and count > 0'))  ! wjj: modified (2026-10-18)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT saltinc_cnt ERROR'
    stats = NF_PUT_ATT_INT(ncfile_id, NF_GLOBAL, 'bg_temp_cnt', NF_INT, 1, temp_cnt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_INT bg_temp_cnt ERROR'
    stats = NF_PUT_ATT_INT(ncfile_id, NF_GLOBAL, 'bg_salt_cnt', NF_INT, 1, salt_cnt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_INT bg_salt_cnt ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'count_note', &
            LEN_TRIM('bg_temp_cnt/bg_salt_cnt are denominators of bgtemp/bgsalt only where those are not -999 '// &
                     'and the count > 0'), &
            TRIM('bg_temp_cnt/bg_salt_cnt are denominators of bgtemp/bgsalt only where those are not -999 '// &
                 'and the count > 0'))  ! wjj: added (2026-10-18)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_ATT_TEXT count_note ERROR'

  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
  !   dim4_ids(1) = dim_id_ig
  !   dim4_ids(2) = dim_id_jg
  !   dim4_ids(3) = dim_id_nk
  !   dim4_ids(4) = dim_id_nbio !!9biovar

  !   stats = NF_DEF_VAR(ncfile_id, 'bioinc', NF_DOUBLE, 4, dim4_ids, id_bioinc)
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bioinc ERROR'

  !   stats = NF_DEF_VAR(ncfile_id, 'bgbio', NF_DOUBLE, 4, dim4_ids, id_bgbio)
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR bgbio ERROR'

  !   stats = NF_DEF_VAR_FILL(ncfile_id, id_bioinc, 0, -999.0)
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bioinc ERROR'
  ! 
  !   stats = NF_DEF_VAR_FILL(ncfile_id, id_bgbio, 0, -999.0)
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_DEF_VAR_FILL bgbio ERROR'
  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

    stats = NF_ENDDEF(ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_ENDDEF ERROR'

    !!Write
    startv1 = 1
    countv1 = ieg_ocn-isg_ocn+1
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_ig, startv1, countv1, ig_var)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_ig ERROR'

    startv1 = 1
    countv1 = jeg_ocn-jsg_ocn+1
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_jg, startv1, countv1, jg_var)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_jg ERROR'

    startv1 = 1
    countv1 = out_nk
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_depth, startv1, countv1, output_depth)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_depth ERROR'

    startv2(1) = 1
    countv2(1) = ieg_ocn-isg_ocn+1
    startv2(2) = 1
    countv2(2) = jeg_ocn-jsg_ocn+1
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_lon, startv2, countv2, global_lon_ocn(:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_lon ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_lat, startv2, countv2, global_lat_ocn(:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_lon ERROR'

    startv3(1) = 1
    countv3(1) = ieg_ocn-isg_ocn+1
    startv3(2) = 1
    countv3(2) = jeg_ocn-jsg_ocn+1
    startv3(3) = 1
    countv3(3) = out_nk

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_tempinc, startv3, countv3, tempinc_ocn(:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_tempinc ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_saltinc, startv3, countv3, saltinc_ocn(:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_saltinc ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgtemp, startv3, countv3, bgtemp_ocn(:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgtemp ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgsalt, startv3, countv3, bgsalt_ocn(:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgsalt ERROR'

    stats = NF_PUT_VARA_INT(ncfile_id, id_tempinc_cnt, startv3, countv3, temp3d_cnt(:,:,:))  ! wjj: added (2026-10-18)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_INT id_tempinc_cnt ERROR'
    stats = NF_PUT_VARA_INT(ncfile_id, id_saltinc_cnt, startv3, countv3, salt3d_cnt(:,:,:))  ! wjj: added (2026-10-18)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_INT id_saltinc_cnt ERROR'

  ! IF ( num_3dvar_ocn .EQ. 3 ) THEN ! wjj: masked (2026-10-15), bio DA excluded
  !   startv4(1) = 1
  !   countv4(1) = ieg_ocn-isg_ocn+1
  !   startv4(2) = 1
  !   countv4(2) = jeg_ocn-jsg_ocn+1
  !   startv4(3) = 1
  !   countv4(3) = out_nk
  !   startv4(4) = 1
  !   countv4(4) = assim_biovar_num !!9biovar
  ! 
  !   stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bioinc, startv4, countv4, bioinc_ocn(:,:,:,:))
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bioinc ERROR'

  !   stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgbio, startv4, countv4, bgbio_ocn(:,:,:,:))
  !   IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_PUT_VARA_DOUBLE id_bgbio ERROR'
  ! END IF                           ! wjj: masked (2026-10-15), bio DA excluded

    stats = NF_CLOSE(ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_ocn :: NF_CLOSE ERROR'

END SUBROUTINE write_increment_file_ocn

! wjj: added (2026-10-18), end-of-run flush (4.1 lost the last accumulation period: a period was
!      written only when the next period started). Called from MOM_end on every ocean PE; acts only
!      where the accumulation arrays exist (mype_model_ocn == 0 of each member with screen_ocn == -1).
!      Means are formed as in the period-change branch, then the shared writer is called.
SUBROUTINE flush_model_increment_pdaf_ocn()

  USE mod_model, ONLY: isg_ocn, ieg_ocn, jsg_ocn, jeg_ocn, global_mask_ocn
  USE mod_assimilation, ONLY: num_3dvar_ocn

  IMPLICIT NONE

  REAL    :: output_depth(36)
  INTEGER :: i, j, kk, out_nk

  DATA output_depth/0, 5, 10, 20, 32.5, 51.25, 75, 100, 125, &
                    156.25, 200, 250, 312.5, 400, 500, 600, &
                    700, 800, 900, 1000, 1100, 1200, 1300, &
                    1400, 1537.5, 1750, 2062.5, 2500, 3000, &
                    3500, 4000, 4500, 5000, 5500, 6000, 6500/

  IF ( .NOT. ALLOCATED(tempinc_ocn) ) RETURN   ! not the writer PE, or no analysis yet, or already flushed
  IF ( ens_save_ocn .LT. 0 ) RETURN
  IF ( num_3dvar_ocn .NE. 2 ) RETURN          ! same condition as the regular write (mean_flag)
  out_nk = 36

  DO j = jsg_ocn, jeg_ocn
  DO i = isg_ocn, ieg_ocn
    IF ( global_mask_ocn(i,j) .EQ. 1 ) THEN
      DO kk = 1, out_nk
        IF ( temp3d_cnt(i,j,kk) .NE. 0 .AND. tempinc_ocn(i,j,kk) .NE. -999.0 ) &
          tempinc_ocn(i,j,kk) = tempinc_ocn(i,j,kk) / REAL(temp3d_cnt(i,j,kk))
        IF ( temp_cnt .NE. 0 .AND. bgtemp_ocn(i,j,kk) .NE. -999.0 ) &
          bgtemp_ocn(i,j,kk) = bgtemp_ocn(i,j,kk) / REAL(temp_cnt)
        IF ( salt3d_cnt(i,j,kk) .NE. 0 .AND. saltinc_ocn(i,j,kk) .NE. -999.0 ) &
          saltinc_ocn(i,j,kk) = saltinc_ocn(i,j,kk) / REAL(salt3d_cnt(i,j,kk))
        IF ( salt_cnt .NE. 0 .AND. bgsalt_ocn(i,j,kk) .NE. -999.0 ) &
          bgsalt_ocn(i,j,kk) = bgsalt_ocn(i,j,kk) / REAL(salt_cnt)
      END DO
    END IF
  END DO
  END DO

  CALL write_increment_file_ocn(ens_save_ocn, out_nk, output_depth)
  DEALLOCATE(tempinc_ocn)   ! marks the period as flushed (a second call returns immediately)

END SUBROUTINE flush_model_increment_pdaf_ocn

! wjj: atm routine masked out unless -DUSE_PDAF_atm (2026-10-15), ocean-only coupling in ESM4.5
#ifdef USE_PDAF_atm
SUBROUTINE gen_model_increment_pdaf_atm(ens, steps, assim_flag, var_flag, tile_data, pln_data, &
                                        in_year, in_mon, in_day)

  USE mod_model, ONLY: isg_atm, ieg_atm, jsg_atm, jeg_atm, nk_atm, mytile_atm
  USE mod_assimilation, ONLY: period_increment_atm, delt_obs_atm
  USE mod_parallel, ONLY: task_id_atm
  USE axis_utils_mod, ONLY: frac_index

  IMPLICIT NONE

  INCLUDE 'netcdf.inc'

  INTEGER, INTENT(IN) :: ens
  INTEGER, INTENT(IN) :: steps
  INTEGER, INTENT(IN) :: assim_flag !1=before assim., 2=after assim.
  INTEGER, INTENT(IN) :: var_flag !1=temp, 2=uwind, 3=vwind
  REAL, DIMENSION(isg_atm:ieg_atm, jsg_atm:jeg_atm, nk_atm), INTENT(IN) :: tile_data
  REAL, DIMENSION(isg_atm:ieg_atm, jsg_atm:jeg_atm, nk_atm), INTENT(IN) :: pln_data
  INTEGER, INTENT(IN) :: in_year, in_mon, in_day

  CHARACTER(LEN=100) :: nc_filename
  CHARACTER(LEN=4) :: year_string
  CHARACTER(LEN=2) :: mon_string, day_string, ens_string
  CHARACTER(LEN=1) :: tile_string
  INTEGER :: stats, ncfile_id
  INTEGER :: dim_id_ig, dim_id_jg, dim_id_nk, dim_id_nt
  INTEGER :: dim4_ids(4), dim1_ids, id_grid_xt, id_grid_yt, id_pfull, id_time
  INTEGER :: id_tempinc, id_uwndinc, id_vwndinc, id_bgtemp, id_bguwnd, id_bgvwnd
  INTEGER :: startv4(4), countv4(4), startv1, countv1
  
!  INTEGER, PARAMETER :: out_nk = 49
  INTEGER, PARAMETER :: out_nk = 19
  REAL :: tilegrid(96)
  REAL :: output_pres(out_nk), output_logp(out_nk)
  REAL :: kw1, kw2
  INTEGER :: i, j, k, kk, k1, k2
  LOGICAL :: mean_flag

  DATA tilegrid / 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19,20, &
                 21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40, &
                 41,42,43,44,45,46,47,48,49,50,51,52,53,54,55,56,57,58,59,60, &
                 61,62,63,64,65,66,67,68,69,70,71,72,73,74,75,76,77,78,79,80, &
                 81,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96/ 

!  DATA output_pres  /0.0171052512649617, 0.0380102383882785, 0.0686551589322532, & !!hPa
!                     0.11361803458164, 0.178752860685895, 0.274388498599214, &
!                     0.414767919596273, 0.618455975354221, 0.910066120368144, &
!                     1.32216980330045, 1.89729594414021, 2.6902576168577,  3.77081383122845, &
!                     5.2266642666333,  7.16675888193994, 9.72489105230714, 13.0635264807004, &
!                     17.3778029011962, 22.8996206774882, 29.9017286729427, 38.7016977185877, &
!                     49.6656638058622, 63.2117171006669, 79.8128107819713, 99.9990654267351, &
!                     124.359351881068, 153.542046894013, 188.254870627357, 229.263219871856, &
!                     277.364765336414, 333.155174318448, 396.362953311479, 464.941771304376, &
!                     535.059070791703, 602.621201211844, 664.880933508635, 720.696844719114, &
!                     769.874744124755, 812.629155924972, 849.397132370557, 880.739861311195, &
!                     907.245072729552, 929.50917653964,  948.051493845348, 963.308651425815, &
!                     975.648851831372, 985.401223968179, 992.786752544069, 997.948596287477/

  DATA output_pres /  1.0, 5.0, 10.0, 20.0, 30.0, 50.0, 70.0, 100.0, 150.0, 200.0, &
                     250.0, 300.0, 400.0, 500.0, 600.0, 700.0, 850.0, 925.0, 1000.0/


  output_logp(:) = log(output_pres(:)*100.0) !!hPa -> Pa

  IF ( steps .EQ. delt_obs_atm .AND. assim_flag .EQ. 1 .AND. var_flag .EQ. 1 ) THEN
    ALLOCATE(tempinc_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(uwndinc_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(vwndinc_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(tempdata_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(uwnddata_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(vwnddata_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(bgtemp_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(bguwnd_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(bgvwnd_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk,1))
    ALLOCATE(k_index_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk))

    ALLOCATE(cnt_atm(isg_atm:ieg_atm,jsg_atm:jeg_atm,out_nk))

    tempinc_atm=0.0; uwndinc_atm=0.0; vwndinc_atm=0.0
    tempdata_atm=0.0; uwnddata_atm=0.0; vwnddata_atm=0.0
    bgtemp_atm=0.0; bguwnd_atm=0.0; bgvwnd_atm=0.0
    std_year_atm = in_year; std_mon_atm = in_mon; std_day_atm = in_day
    mean_flag = .FALSE.
    cnt_atm = 0
  END IF

  IF ( period_increment_atm .EQ. 1 .AND. std_mon_atm .EQ. in_mon .OR. &
       period_increment_atm .EQ. 2 .AND. std_day_atm .EQ. in_day ) THEN

    IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 1 ) THEN  !!before temp
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo1: DO kk = 1, out_nk
           k_index_atm(i,j,kk) = frac_index(output_logp(kk), (/pln_data(i,j,1:nk_atm)/))
           IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
             !tempdata_atm(i,j,kk,1) = -999.0
             IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo1
             bgtemp_atm(i,j,kk,1) = -999.0
             CYCLE nkdo1
           END IF

           k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
           kw1 = k_index_atm(i,j,kk) - REAL(k1)
           kw2 = REAL(k2) - k_index_atm(i,j,kk)
           tempdata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
           IF ( bgtemp_atm(i,j,kk,1) .NE. -999.0 ) THEN
             bgtemp_atm(i,j,kk,1) = bgtemp_atm(i,j,kk,1) + tempdata_atm(i,j,kk,1)
           ELSE
             bgtemp_atm(i,j,kk,1) = tempdata_atm(i,j,kk,1)
           END IF
           cnt_atm(i,j,kk) = cnt_atm(i,j,kk) + 1

        END DO nkdo1
      END DO
      END DO

    ELSE IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 2 ) THEN !!before uwind
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo2: DO kk = 1, out_nk
           IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
             !uwnddata_atm(i,j,kk,1) = -999.0
             IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo2
             bguwnd_atm(i,j,kk,1) = -999.0
             CYCLE nkdo2
           END IF
           k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
           kw1 = k_index_atm(i,j,kk) - REAL(k1)
           kw2 = REAL(k2) - k_index_atm(i,j,kk)
           uwnddata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
           IF ( bguwnd_atm(i,j,kk,1) .NE. -999.0 ) THEN
             bguwnd_atm(i,j,kk,1) = bguwnd_atm(i,j,kk,1) + uwnddata_atm(i,j,kk,1)
           ELSE
             bguwnd_atm(i,j,kk,1) = uwnddata_atm(i,j,kk,1)
           END IF

        END DO nkdo2
      END DO
      END DO
    ELSE IF ( assim_flag .EQ. 1 .AND. var_flag .EQ. 3 ) THEN !!before vwind
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo3: DO kk = 1, out_nk
           IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
             !vwnddata_atm(i,j,kk,1) = -999.0
             IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo3
             bgvwnd_atm(i,j,kk,1) = -999.0
             CYCLE nkdo3
           END IF
           k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
           kw1 = k_index_atm(i,j,kk) - REAL(k1)
           kw2 = REAL(k2) - k_index_atm(i,j,kk)
           vwnddata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
           IF ( bgvwnd_atm(i,j,kk,1) .NE. -999.0 ) THEN
             bgvwnd_atm(i,j,kk,1) = bgvwnd_atm(i,j,kk,1) + vwnddata_atm(i,j,kk,1)
           ELSE
             bgvwnd_atm(i,j,kk,1) = vwnddata_atm(i,j,kk,1)
           END IF

        END DO nkdo3
      END DO
      END DO
    ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 1 ) THEN !!after assim.
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo4: DO kk = 1, out_nk
          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo4
            tempinc_atm(i,j,kk,1) = -999.0 !missing value)
            CYCLE nkdo4
          END IF
          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          IF ( tempinc_atm(i,j,kk,1) .NE. -999.0 ) THEN
            tempinc_atm(i,j,kk,1) = tempinc_atm(i,j,kk,1) + ((tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1) &
                                    - tempdata_atm(i,j,kk,1))
          ELSE
            tempinc_atm(i,j,kk,1) = (tile_data(i,j,k1) * kw2 + tile_data(i,j,k2)* kw1) - tempdata_atm(i,j,kk,1)
          END IF

        END DO nkdo4
      END DO
      END DO
    ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 2 ) THEN !!after uwnd
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo5: DO kk = 1, out_nk
          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo5
            uwndinc_atm(i,j,kk,1) = -999.0 !missing value)
            CYCLE nkdo5
          END IF
          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          IF ( uwndinc_atm(i,j,kk,1) .NE. -999.0 ) THEN
            uwndinc_atm(i,j,kk,1) = uwndinc_atm(i,j,kk,1) + ((tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1) &
                                    - uwnddata_atm(i,j,kk,1))
          ELSE
            uwndinc_atm(i,j,kk,1) = (tile_data(i,j,k1) * kw2 + tile_data(i,j,k2)* kw1) - uwnddata_atm(i,j,kk,1)
          END IF

        END DO nkdo5
      END DO
      END DO
    ELSE IF ( assim_flag .EQ. 2 .AND. var_flag .EQ. 3 ) THEN !!after vwnd
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo6: DO kk = 1, out_nk
          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            IF ( cnt_atm(i,j,kk) .GT. 0 ) CYCLE nkdo6
            vwndinc_atm(i,j,kk,1) = -999.0 !missing value)
            CYCLE nkdo6
          END IF
          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          IF ( vwndinc_atm(i,j,kk,1) .NE. -999.0 ) THEN
            vwndinc_atm(i,j,kk,1) = vwndinc_atm(i,j,kk,1) + ((tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1) &
                                    - vwnddata_atm(i,j,kk,1))
          ELSE
            vwndinc_atm(i,j,kk,1) = (tile_data(i,j,k1) * kw2 + tile_data(i,j,k2)* kw1) - vwnddata_atm(i,j,kk,1)
          END IF

        END DO nkdo6
      END DO
      END DO
    END IF
    mean_flag = .FALSE.

  ELSE IF ( period_increment_atm .EQ. 1 .AND. std_mon_atm .NE. in_mon .AND. &
            assim_flag .EQ. 1 &
            .OR. &
            period_increment_atm .EQ. 2 .AND. std_day_atm .NE. in_day .AND. &
            assim_flag .EQ. 1 ) THEN 

    !!only assim_flag = 1   
    IF ( var_flag .EQ. 1 ) THEN  !!temp
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo7: DO kk = 1, out_nk

          IF ( cnt_atm(i,j,kk) .NE. 0 ) THEN
            tempinc_atm(i,j,kk,1) = tempinc_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
            bgtemp_atm(i,j,kk,1) = bgtemp_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
          END IF

          k_index_atm(i,j,kk) = frac_index(output_logp(kk), (/pln_data(i,j,1:nk_atm)/))
          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            tempdata_atm(i,j,kk,1) = -999.0 !missing value
            CYCLE nkdo7
          END IF

          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          tempdata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
        END DO nkdo7
      END DO
      END DO
    ELSE IF ( var_flag .EQ. 2 ) THEN !!uwnd
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo8: DO kk = 1, out_nk

          IF ( cnt_atm(i,j,kk) .NE. 0 ) THEN
            uwndinc_atm(i,j,kk,1) = uwndinc_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
            bguwnd_atm(i,j,kk,1) = bguwnd_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
          END IF

          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            uwnddata_atm(i,j,kk,1) = -999.0 !missing value
            CYCLE nkdo8
          END IF

          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          uwnddata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
        END DO nkdo8
      END DO
      END DO
    ELSE IF ( var_flag .EQ. 3 ) THEN !!vwnd
      DO j = jsg_atm, jeg_atm
      DO i = isg_atm, ieg_atm
        nkdo9: DO kk = 1, out_nk

          IF ( cnt_atm(i,j,kk) .NE. 0 ) THEN
            vwndinc_atm(i,j,kk,1) = vwndinc_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
            bgvwnd_atm(i,j,kk,1) = bgvwnd_atm(i,j,kk,1) / REAL(cnt_atm(i,j,kk))
          END IF

          IF ( k_index_atm(i,j,kk) .LT. 1 .OR. k_index_atm(i,j,kk) .GT. nk_atm ) THEN
            vwnddata_atm(i,j,kk,1) = -999.0 !missing value
            cnt_atm(i,j,kk) = 0 !!reset
            CYCLE nkdo9
          END IF

          k1 = FLOOR(k_index_atm(i,j,kk)); k2 = FLOOR(k_index_atm(i,j,kk)) + 1
          kw1 = k_index_atm(i,j,kk) - REAL(k1)
          kw2 = REAL(k2) - k_index_atm(i,j,kk)
          vwnddata_atm(i,j,kk,1) = tile_data(i,j,k1) * kw2 + tile_data(i,j,k2) * kw1
          cnt_atm(i,j,kk) = 1 !!reset
        END DO nkdo9
      END DO
      END DO
      mean_flag = .TRUE.
    END IF
  END IF

  IF ( mean_flag ) THEN

    WRITE(year_string, '(i4.4)' ) std_year_atm
    WRITE(mon_string, '(i2.2)') std_mon_atm
    WRITE(day_string, '(i2.2)') std_day_atm
    WRITE(ens_string, '(i2.2)') ens
    WRITE(tile_string, '(i1.1)') mytile_atm

    IF ( period_increment_atm .EQ. 1 ) THEN
      nc_filename = 'atm_model_increment_'//year_string//mon_string//'.ens_'//ens_string//'.tile'//tile_string//'.nc'
     ELSE IF ( period_increment_atm .EQ. 2 ) THEN
      nc_filename = 'atm_model_increment_'//year_string//mon_string//day_string//'.ens_'//ens_string//'.tile'//tile_string//'.nc'
    END IF
 
    stats = NF_CREATE(TRIM(nc_filename), NF_NETCDF4, ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_CREATE ERROR'

    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'title', LEN_TRIM('gen_model_increment_pdaf_atm model increments'), &
                            TRIM('gen_model_increment_pdaf_atm model increments'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: title ERROR'
 
    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'filename', LEN_TRIM(nc_filename), TRIM(nc_filename))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: filename ERROR'

    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'grid_type', LEN_TRIM('regular'), TRIM('regular'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: grid_type ERROR'

    stats = NF_PUT_ATT_TEXT(ncfile_id, NF_GLOBAL, 'grid_tile', LEN_TRIM('N/A'), TRIM('N/A'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: grid_tile ERROR'

    !!Define dimension
    stats = NF_DEF_DIM(ncfile_id, 'grid_xt', ieg_atm-isg_atm+1, dim_id_ig)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_DIM grid_xt ERROR'

    stats = NF_DEF_DIM(ncfile_id, 'grid_yt', jeg_atm-jsg_atm+1, dim_id_jg)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_DIM grid_yt ERROR'

    stats = NF_DEF_DIM(ncfile_id, 'pfull', out_nk, dim_id_nk)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_DIM pfull ERROR'
 
    stats = NF_DEF_DIM(ncfile_id, 'time', NF_UNLIMITED, dim_id_nt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_DIM time ERROR'

    !!Define variables
    dim1_ids = dim_id_ig
    stats = NF_DEF_VAR(ncfile_id, 'grid_xt', NF_DOUBLE, 1, dim1_ids, id_grid_xt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR grid_xt ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_xt, 'long_name', LEN_TRIM('T-cell longitude'), TRIM('T-cell longitude'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_xt, long_name ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_xt, 'units', LEN_TRIM('degrees_E'), TRIM('degrees_E'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_xt, units ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_xt, 'axis', LEN_TRIM('X'), TRIM('X'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_xt, axis ERROR'

    dim1_ids = dim_id_jg
    stats = NF_DEF_VAR(ncfile_id, 'grid_yt', NF_DOUBLE, 1, dim1_ids, id_grid_yt)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR grid_yt ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_yt, 'long_name', LEN_TRIM('T-cell latitude'), TRIM('T-cell latitude'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_yt, long_name ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_yt, 'units', LEN_TRIM('degrees_N'), TRIM('degrees_N'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_yt, units ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_grid_yt, 'axis', LEN_TRIM('Y'), TRIM('Y'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_grid_yt, axis ERROR'

    dim1_ids = dim_id_nk
    stats = NF_DEF_VAR(ncfile_id, 'pfull', NF_DOUBLE, 1, dim1_ids, id_pfull)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR pfull ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_pfull, 'long_name', LEN_TRIM('ref full pressure level'), TRIM('ref full pressure level'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_pfull, long_name ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_pfull, 'units', LEN_TRIM('mb'), TRIM('mb'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_pfull, units ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_pfull, 'axis', LEN_TRIM('Z'), TRIM('Z'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_pfull, axis ERROR'
    stats = NF_PUT_ATT_TEXT(ncfile_id, id_pfull, 'positive', LEN_TRIM('down'), TRIM('down'))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_ATT_TEXT: id_pfull, positive ERROR'


    dim1_ids = dim_id_nt
    stats = NF_DEF_VAR(ncfile_id, 'time', NF_DOUBLE, 1, dim1_ids, id_time)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR time ERROR'

    dim4_ids(1) = dim_id_ig
    dim4_ids(2) = dim_id_jg
    dim4_ids(3) = dim_id_nk
    dim4_ids(4) = dim_id_nt
    stats = NF_DEF_VAR(ncfile_id, 'tempinc', NF_DOUBLE, 4, dim4_ids, id_tempinc)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR tempinc ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'uwndinc', NF_DOUBLE, 4, dim4_ids, id_uwndinc)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR uwndinc ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'vwndinc', NF_DOUBLE, 4, dim4_ids, id_vwndinc)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR vwndinc ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'bgtemp', NF_DOUBLE, 4, dim4_ids, id_bgtemp)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR bgtemp ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'bguwnd', NF_DOUBLE, 4, dim4_ids, id_bguwnd)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR bguwnd ERROR'

    stats = NF_DEF_VAR(ncfile_id, 'bgvwnd', NF_DOUBLE, 4, dim4_ids, id_bgvwnd)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR bgvwnd ERROR'

    stats = NF_DEF_VAR_FILL(ncfile_id, id_tempinc, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL tempinc ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_uwndinc, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL uwndinc ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_vwndinc, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL vwndinc ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgtemp, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL bgtemp ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_bguwnd, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL bguwnd ERROR', stats

    stats = NF_DEF_VAR_FILL(ncfile_id, id_bgvwnd, 0, -999.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_DEF_VAR_FILL bgvwnd ERROR', stats

    stats = NF_ENDDEF(ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_ENDDEF ERROR'


    !!WRITE
    startv1 = 1
    countv1 = out_nk
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_pfull, startv1, countv1, output_pres)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_pfull ERROR' 

    startv1 = 1
    countv1 = 96
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_grid_xt, startv1, countv1, tilegrid)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_grid_xt ERROR'

    startv1 = 1
    countv1 = 96
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_grid_yt, startv1, countv1, tilegrid)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_grid_yt ERROR'

    startv1 = 1
    countv1 = 1
    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_time, startv1, countv1, 0.0)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_time ERROR'

    startv4(1) = 1
    countv4(1) = ieg_atm-isg_atm+1
    startv4(2) = 1
    countv4(2) = jeg_atm-jsg_atm+1
    startv4(3) = 1
    countv4(3) = out_nk
    startv4(4) = 1
    countv4(4) = 1

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_tempinc, startv4, countv4, tempinc_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_tempinc ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_uwndinc, startv4, countv4, uwndinc_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_uwndinc ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_vwndinc, startv4, countv4, vwndinc_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_vwndinc ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgtemp, startv4, countv4, bgtemp_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_bgtemp ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bguwnd, startv4, countv4, bguwnd_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_bguwnd ERROR'

    stats = NF_PUT_VARA_DOUBLE(ncfile_id, id_bgvwnd, startv4, countv4, bgvwnd_atm(:,:,:,:))
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_PUT_VARA_DOUBLE id_bgvwnd ERROR'

    tempinc_atm = 0.0 !reset
    uwndinc_atm = 0.0 !reset
    vwndinc_atm = 0.0 !reset
    std_year_atm = in_year !reset
    std_mon_atm = in_mon !reset
    std_day_atm = in_day !reset
    mean_flag = .FALSE.  !reset
!    cnt_atm = 1
    bgtemp_atm(:,:,:,1) = tempdata_atm(:,:,:,1)
    bguwnd_atm(:,:,:,1) = uwnddata_atm(:,:,:,1)
    bgvwnd_atm(:,:,:,1) = vwnddata_atm(:,:,:,1)

    stats = NF_CLOSE(ncfile_id)
    IF ( stats .NE. 0 ) PRINT*,'gen_model_increment_pdaf_atm :: NF_CLOSE ERROR'

  END IF !IF ( mean_flag ) THEN

  
END SUBROUTINE gen_model_increment_pdaf_atm
#endif





END MODULE mod_gen_model_increment_pdaf
