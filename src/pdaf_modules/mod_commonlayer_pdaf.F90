!> wjj: added (2026-12-02), NEW FILE, online only. 25 m peak fix (common layer grid + TW write-back) of the offline program
!! (esm45_offline_pdaf/src/mod_offline_state.F90: offl_col_interfaces, offl_to_common, offl_back_tw, 2026-11-12) for the
!! online analysis in MOM.F90 (step_MOM, PDAF block). The offline build lists its online objects explicitly (offline
!! exec/Makefile ONL_OBJS), so this file is not compiled there.
!!
!! Switch: common_layer_ocn in namelist PDAF_ocn_info (pdaf_ocn.nml), read by the online mod_init_pdaf, required:
!!   0 = former rule (MOM.F90 statements unchanged: own layer k of each member in the state, analysis written back to k),
!!   1 = common layer grid: for each wet column the common interfaces are the member mean of the member interfaces
!!       (cumulative layer thickness from the surface), the state holds the own member remapped to these common layers
!!       (thickness-weighted mean over the covered thickness), and the analysis increment dC on the common layers goes
!!       back to the own layers thickness-weighted: dT(k) = sum_kc overlap(k,kc) dC(kc) / h(k).
!! Same statements and summation order as the offline routines, so with the same layer thicknesses and fields the values
!! should agree bitwise (not yet compared). The observation operator is unchanged (it reads global_temp/salt_ocn
!! gathered from CS%T / CS%S on the own layers), as offline; the common centres equal the member-mean centres
!! (local_avgdepth_ocn), so the observation layer index x and the cell choice |k - x| < vert_range_ocn are unchanged.
!! Member exchange: the member interfaces of the own block are gathered over COMM_couple_ocn (one PE per member with
!! the same block; the existing local_avgdepth_ocn code relies on the same layout) and summed in member order.
!!
MODULE mod_commonlayer_pdaf

  USE mpi
  IMPLICIT NONE
  SAVE
  PRIVATE
  PUBLIC :: common_layer_ocn, cl_build_ocn, cl_pack_ocn, cl_back_tw_ocn, cl_free_ocn

  INTEGER :: common_layer_ocn = -999          !< namelist PDAF_ocn_info, required, 0 = off, 1 = on (checked in mod_init_pdaf)
  REAL, PARAMETER :: hmin_cl = 1.0e-9         !< thickness [m] below which a layer / covered thickness counts as zero (offline hmin_cgrid)
  REAL, ALLOCATABLE :: h_cl(:,:,:)            !< (ni,nj,nk) own layer thickness [m] of the own block
  REAL, ALLOCATABLE :: zim_cl(:,:,:)          !< (ni,nj,0:nk) own interfaces [m] (cumulative h from the surface)
  REAL, ALLOCATABLE :: zic_cl(:,:,:)          !< (ni,nj,0:nk) common interfaces [m] = member mean of zim_cl
  REAL, ALLOCATABLE :: fcst_cl(:)             !< packed forecast of the own member on the common layers (dC = analysis - this)

CONTAINS

!-------------------------------------------------------------------------------
!> Own layer thickness and interfaces, member-mean (common) interfaces of the own block. Call once per analysis step on
!! every ocean PE of every member (collective over COMM_couple_ocn). h: CS%h(isc:iec,jsc:jec,:) in H units, converted
!! to m exactly as local_depth_ocn in MOM.F90 (Boussinesq: h as it is; else (h * kg_m2_to_H) * H_to_m).
!! wet: CS%diag%mask3dTL(isc:iec,jsc:jec,1) (1.0 = wet column).
!!
  SUBROUTINE cl_build_ocn(h, wet, boussinesq, kg_m2_to_h, h_to_m, dim_ens)
    USE mod_parallel, ONLY: COMM_couple_ocn, npes_couple_ocn, mype_model_ocn, task_id_ocn
    USE PDAF, ONLY: PDAF_abort
    IMPLICIT NONE
    REAL, INTENT(in)    :: h(:,:,:)
    REAL, INTENT(in)    :: wet(:,:)
    LOGICAL, INTENT(in) :: boussinesq
    REAL, INTENT(in)    :: kg_m2_to_h, h_to_m
    INTEGER, INTENT(in) :: dim_ens
    INTEGER :: ni, nj, nk, i, j, k, m, n, nbad, ierr
    REAL, ALLOCATABLE :: zall(:,:,:,:)

    IF (npes_couple_ocn /= dim_ens) THEN
       WRITE (*,'(a,2i6)') 'ERROR cl_build_ocn: npes_couple_ocn /= dim_ens_ocn', npes_couple_ocn, dim_ens
       CALL PDAF_abort(1)
    END IF
    ni = SIZE(h,1); nj = SIZE(h,2); nk = SIZE(h,3)
    CALL cl_free_ocn()
    ALLOCATE(h_cl(ni,nj,nk), zim_cl(ni,nj,0:nk), zic_cl(ni,nj,0:nk))
    IF (boussinesq) THEN
       h_cl(:,:,:) = h(:,:,:)
    ELSE
       h_cl(:,:,:) = (h(:,:,:) * kg_m2_to_h) * h_to_m
    END IF
    ! Codex review of the offline code (2026-11-12) FIX 1: stop on a negative thickness on wet points
    nbad = 0
    DO k = 1, nk
    DO j = 1, nj
    DO i = 1, ni
       IF (wet(i,j) .EQ. 1.0) THEN
          IF (h_cl(i,j,k) < 0.0 .OR. h_cl(i,j,k) /= h_cl(i,j,k)) nbad = nbad + 1
       END IF
    END DO
    END DO
    END DO
    IF (nbad > 0) THEN
       WRITE (*,'(a,i3,a,i6,a,i9)') 'ERROR cl_build_ocn member', task_id_ocn, ' model PE', mype_model_ocn, &
            ': negative or NaN layer thickness on wet points', nbad
       CALL PDAF_abort(1)
    END IF
    ! own interfaces (offline offl_col_interfaces: zim(0)=0, zim(k)=zim(k-1)+h(k))
    DO j = 1, nj
    DO i = 1, ni
       zim_cl(i,j,0) = 0.0
       DO k = 1, nk
          zim_cl(i,j,k) = zim_cl(i,j,k-1) + h_cl(i,j,k)
       END DO
    END DO
    END DO
    ! member interfaces of the same block from all members, summed in member order (couple rank r = member r+1)
    n = ni * nj * (nk + 1)
    ALLOCATE(zall(ni,nj,0:nk,dim_ens))
    CALL MPI_ALLGATHER(zim_cl, n, MPI_DOUBLE_PRECISION, zall, n, MPI_DOUBLE_PRECISION, COMM_couple_ocn, ierr)
    zic_cl(:,:,:) = 0.0
    DO m = 1, dim_ens
       zic_cl(:,:,:) = zic_cl(:,:,:) + zall(:,:,:,m)
    END DO
    zic_cl(:,:,:) = zic_cl(:,:,:) / REAL(dim_ens)
    DEALLOCATE(zall)
  END SUBROUTINE cl_build_ocn

!-------------------------------------------------------------------------------
!> Pack the own member on the common layers into field (same loop order and wet test as the original MOM.F90 packing,
!! k -> j -> i with mask3d(i,j,k) == 1.0) and keep the packed forecast for the write-back (offline offl_to_common and
!! offl_pack_ensemble). Covered thickness < hmin_cl: value of the own layer that holds the common centre.
!! A point with mask3d(i,j,k) == 1.0 in a column with mask3d(i,j,1) /= 1.0 (not expected) keeps its own value.
!!
  SUBROUTINE cl_pack_ocn(vname, var, mask3d, field)
    USE mod_parallel, ONLY: mype_model_ocn, task_id_ocn
    USE PDAF, ONLY: PDAF_abort
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(in) :: vname
    REAL, INTENT(in)    :: var(:,:,:)
    REAL, INTENT(in)    :: mask3d(:,:,:)
    REAL, INTENT(inout) :: field(:)
    INTEGER :: ni, nj, nk, i, j, k, kc, kin, koffset, nbad
    REAL :: ov, num, cov, zc
    REAL, ALLOCATABLE :: vc(:,:,:)

    IF (.NOT. ALLOCATED(zic_cl)) THEN
       WRITE (*,'(a)') 'ERROR cl_pack_ocn: common interfaces not built (cl_build_ocn not called)'
       CALL PDAF_abort(1)
    END IF
    ni = SIZE(var,1); nj = SIZE(var,2); nk = SIZE(var,3)
    ! FIX 1 (offline): a NaN in a zero-thickness wet layer would not show in the common-layer state; stop on any NaN
    nbad = 0
    DO k = 1, nk
    DO j = 1, nj
    DO i = 1, ni
       IF (mask3d(i,j,1) .EQ. 1.0) THEN
          IF (var(i,j,k) /= var(i,j,k)) nbad = nbad + 1
       END IF
    END DO
    END DO
    END DO
    IF (nbad > 0) THEN
       WRITE (*,'(a,a,a,i3,a,i6,a,i9)') 'ERROR cl_pack_ocn ', vname, ' member', task_id_ocn, ' model PE', mype_model_ocn, &
            ': NaN forecast on wet points', nbad
       CALL PDAF_abort(1)
    END IF
    ALLOCATE(vc(ni,nj,nk))
    vc(:,:,:) = var(:,:,:)
    DO j = 1, nj
    DO i = 1, ni
       IF (mask3d(i,j,1) .EQ. 1.0) THEN
          DO kc = 1, nk
             num = 0.0
             cov = 0.0
             DO k = 1, nk
                ov = MIN(zim_cl(i,j,k), zic_cl(i,j,kc)) - MAX(zim_cl(i,j,k-1), zic_cl(i,j,kc-1))
                IF (ov > 0.0) THEN
                   num = num + ov * var(i,j,k)
                   cov = cov + ov
                END IF
             END DO
             IF (cov > hmin_cl) THEN
                vc(i,j,kc) = num / cov
             ELSE
                zc = 0.5 * (zic_cl(i,j,kc-1) + zic_cl(i,j,kc))
                kin = nk
                DO k = 1, nk
                   IF (zim_cl(i,j,k) >= zc) THEN
                      kin = k
                      EXIT
                   END IF
                END DO
                vc(i,j,kc) = var(i,j,kin)
             END IF
          END DO
       END IF
    END DO
    END DO
    koffset = 0
    DO k = 1, nk
    DO j = 1, nj
    DO i = 1, ni
       IF (mask3d(i,j,k) .EQ. 1.0) THEN
          koffset = koffset + 1
          field(koffset) = vc(i,j,k)
       END IF
    END DO
    END DO
    END DO
    DEALLOCATE(vc)
    IF (ALLOCATED(fcst_cl)) DEALLOCATE(fcst_cl)
    ALLOCATE(fcst_cl(SIZE(field)))
    fcst_cl(:) = field(:)
  END SUBROUTINE cl_pack_ocn

!-------------------------------------------------------------------------------
!> TW write-back of the own member (offline offl_back_tw): dC = field (analysis) - fcst_cl on the common layers, own
!! layer k with h > hmin_cl gets var = var + sum_kc overlap(k,kc) dC(kc) / h(k); thinner layers and land keep the
!! forecast. var must still hold the forecast (CS%T / CS%S are not changed between cl_pack_ocn and this call).
!! Out (own PE): nchg = changed points, maxchg = max |dT|. Reduced over the member's ocean PEs and printed on model PE 0:
!! changed points, max |dT|, content check per wet column r = sum_k h dT - sum_kc hc dC (cabs = max |r|,
!! crel = max |r| / sum_kc |hc dC|; round-off expected, larger only near the bottom where the member's total thickness
!! differs from the mean and dC /= 0), NaN count; stops on any NaN (as offline).
!!
  SUBROUTINE cl_back_tw_ocn(vname, var, mask3d, field, nchg, maxchg)
    USE mod_parallel, ONLY: COMM_model_ocn, mype_model_ocn, task_id_ocn
    USE PDAF, ONLY: PDAF_abort
    IMPLICIT NONE
    CHARACTER(len=*), INTENT(in) :: vname
    REAL, INTENT(inout) :: var(:,:,:)
    REAL, INTENT(in)    :: mask3d(:,:,:)
    REAL, INTENT(in)    :: field(:)
    INTEGER, INTENT(out) :: nchg
    REAL, INTENT(out)    :: maxchg
    INTEGER :: ni, nj, nk, i, j, k, kc, koffset, nnan, ierr
    INTEGER :: nchg_sum, nnan_sum
    REAL :: ov, acc, dt, s1, sc, sa, crel, cabs, maxchg_all, crel_all, cabs_all, vold
    REAL, ALLOCATABLE :: dc(:,:,:)

    IF (.NOT. ALLOCATED(fcst_cl) .OR. .NOT. ALLOCATED(zic_cl)) THEN
       WRITE (*,'(a)') 'ERROR cl_back_tw_ocn: packed forecast or common interfaces missing'
       CALL PDAF_abort(1)
    END IF
    IF (SIZE(field) /= SIZE(fcst_cl)) THEN
       WRITE (*,'(a,2i10)') 'ERROR cl_back_tw_ocn: state length differs from the packed forecast', SIZE(field), SIZE(fcst_cl)
       CALL PDAF_abort(1)
    END IF
    ni = SIZE(var,1); nj = SIZE(var,2); nk = SIZE(var,3)
    nnan = 0
    nchg = 0
    maxchg = 0.0
    crel = 0.0
    cabs = 0.0
    ALLOCATE(dc(ni,nj,nk))
    dc(:,:,:) = 0.0
    koffset = 0
    DO k = 1, nk
    DO j = 1, nj
    DO i = 1, ni
       IF (mask3d(i,j,k) .EQ. 1.0) THEN
          koffset = koffset + 1
          IF (field(koffset) /= field(koffset)) nnan = nnan + 1
          IF (mask3d(i,j,1) .EQ. 1.0) THEN
             dc(i,j,k) = field(koffset) - fcst_cl(koffset)
          ELSE
             ! not expected (wet point in a column dry at the top): packed with its own value, written back directly
             IF (var(i,j,k) /= field(koffset)) THEN
                nchg = nchg + 1
                maxchg = MAX(maxchg, ABS(field(koffset) - var(i,j,k)))
             END IF
             var(i,j,k) = field(koffset)
          END IF
       END IF
    END DO
    END DO
    END DO
    DO j = 1, nj
    DO i = 1, ni
       IF (mask3d(i,j,1) .EQ. 1.0) THEN
          sc = 0.0
          sa = 0.0
          DO kc = 1, nk
             sc = sc + (zic_cl(i,j,kc) - zic_cl(i,j,kc-1)) * dc(i,j,kc)
             sa = sa + ABS((zic_cl(i,j,kc) - zic_cl(i,j,kc-1)) * dc(i,j,kc))
          END DO
          s1 = 0.0
          DO k = 1, nk
             IF (h_cl(i,j,k) > hmin_cl) THEN
                acc = 0.0
                DO kc = 1, nk
                   ov = MIN(zim_cl(i,j,k), zic_cl(i,j,kc)) - MAX(zim_cl(i,j,k-1), zic_cl(i,j,kc-1))
                   IF (ov > 0.0) acc = acc + ov * dc(i,j,kc)
                END DO
                dt = acc / h_cl(i,j,k)
                IF (dt /= 0.0) THEN
                   vold = var(i,j,k)
                   var(i,j,k) = vold + dt
                   nchg = nchg + 1
                   maxchg = MAX(maxchg, ABS(dt))
                   s1 = s1 + h_cl(i,j,k) * (var(i,j,k) - vold)
                END IF
             END IF
             IF (var(i,j,k) /= var(i,j,k)) nnan = nnan + 1
          END DO
          cabs = MAX(cabs, ABS(s1 - sc))
          IF (sa > 0.0) crel = MAX(crel, ABS(s1 - sc) / sa)
       END IF
    END DO
    END DO
    DEALLOCATE(dc)
    DEALLOCATE(fcst_cl)

    CALL MPI_REDUCE(nchg, nchg_sum, 1, MPI_INTEGER, MPI_SUM, 0, COMM_model_ocn, ierr)
    CALL MPI_REDUCE(maxchg, maxchg_all, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, COMM_model_ocn, ierr)
    CALL MPI_REDUCE(cabs, cabs_all, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, COMM_model_ocn, ierr)
    CALL MPI_REDUCE(crel, crel_all, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, COMM_model_ocn, ierr)
    CALL MPI_ALLREDUCE(nnan, nnan_sum, 1, MPI_INTEGER, MPI_SUM, COMM_model_ocn, ierr)
    IF (mype_model_ocn == 0) THEN
       WRITE (*,'(a,a,a,i3,a,i12,a,es14.6)') 'wjj_cl_wback ', vname, ' member', task_id_ocn, &
            ' points changed', nchg_sum, ' max |analysis-forecast|', maxchg_all
       WRITE (*,'(a,a,a,i3,a,es14.6,a,es14.6,a,i9)') 'wjj_cl_content ', vname, ' member', task_id_ocn, &
            ' max over columns |sum h dT - sum hc dC|', cabs_all, ' relative to sum |hc dC|', crel_all, ' NaN', nnan_sum
    END IF
    IF (nnan_sum > 0) THEN
       IF (mype_model_ocn == 0) WRITE (*,'(a,a,a,i3)') 'ERROR cl_back_tw_ocn ', vname, ': NaN in the analysis, member', &
            task_id_ocn
       CALL PDAF_abort(1)
    END IF
  END SUBROUTINE cl_back_tw_ocn

!-------------------------------------------------------------------------------
!> Release the arrays of this analysis step (called at the start of cl_build_ocn and after the salinity write-back)
!!
  SUBROUTINE cl_free_ocn()
    IMPLICIT NONE
    IF (ALLOCATED(h_cl)) DEALLOCATE(h_cl)
    IF (ALLOCATED(zim_cl)) DEALLOCATE(zim_cl)
    IF (ALLOCATED(zic_cl)) DEALLOCATE(zic_cl)
    IF (ALLOCATED(fcst_cl)) DEALLOCATE(fcst_cl)
  END SUBROUTINE cl_free_ocn

END MODULE mod_commonlayer_pdaf
