!> Global T-point latitude/longitude for the PDAF analysis blocks of MOM.F90 (step_MOM)
!!
!! wjj: added (2026-10-23), new file.
!! mpp_global_field leaves the land-only blocks removed by a MOM_mask_table at its fill value (0 by
!! default; FMS mpp_do_global_field.fh 124-133 and 173-183), which broke frac_index at the first analysis
!! of job 268 (12x12 layout, 18 masked blocks: rows 1-97 of every latitude column were 0).
!! Here each field is gathered with a sentinel as default_data and only the sentinel points are filled
!! with the T-point coordinates of the grid file (ocean_hgrid.nc supergrid points (2i,2j); same points as
!! MOM_grid_initialize.F90 set_grid_metrics_from_mosaic). The file is read once by ocean PE 0 of each
!! member and broadcast over COMM_model_ocn. Points owned by a PE keep the gathered values, so a layout
!! without masked blocks gives the same arrays as before.
!! Must be called by all ocean PEs of the member (collective: mpp_global_field and MPI_Bcast).
!!
MODULE mod_global_geo_pdaf

  IMPLICIT NONE
  SAVE
  PRIVATE

  PUBLIC :: fill_global_geo_ocn, geo_lat_full, geo_lon_full

  REAL, ALLOCATABLE :: geo_lat_full(:,:)   !< global T-point latitude  (ieg, jeg) [degrees_N]
  REAL, ALLOCATABLE :: geo_lon_full(:,:)   !< global T-point longitude (ieg, jeg) [degrees_E]
  REAL, PARAMETER :: sentinel = -1.0E30    !< default_data for points without an owning PE
  CHARACTER(LEN=*), PARAMETER :: grid_file = 'INPUT/ocean_hgrid.nc'   !< GRID_FILE in INPUTDIR (MOM_input)

CONTAINS

!-------------------------------------------------------------------------------
!> Gather geoLatT/geoLonT and fill the masked-block points from the grid file
!!
  SUBROUTINE fill_global_geo_ocn(domain, local_lat, local_lon, ieg, jeg)

    USE mpp_domains_mod, ONLY: domain2D, mpp_global_field
    USE mod_parallel, ONLY: COMM_model_ocn, mype_model_ocn, MPIerr
    USE netcdf

    IMPLICIT NONE

    INCLUDE 'mpif.h'

    TYPE(domain2D), INTENT(IN) :: domain           !< ocean MPP domain (G%Domain%mpp_domain)
    REAL,           INTENT(IN) :: local_lat(:,:)   !< G%geoLatT on this PE
    REAL,           INTENT(IN) :: local_lon(:,:)   !< G%geoLonT on this PE
    INTEGER,        INTENT(IN) :: ieg, jeg         !< global T-point sizes (1440, 1161)

    REAL, ALLOCATABLE :: file_lat(:,:), file_lon(:,:)
    INTEGER :: ncid, vid, nfill_lat, nfill_lon
    REAL    :: dmax_lat, dmax_lon

    ! *** T-point coordinates from the supergrid file (member ocean PE 0), then broadcast ***
    ALLOCATE(file_lat(ieg, jeg), file_lon(ieg, jeg))
    IF (mype_model_ocn == 0) THEN
       CALL nc_chk(nf90_open(grid_file, NF90_NOWRITE, ncid), 'open '//grid_file)
       ! Fortran order (nxp, nyp); T point (i,j) = supergrid (2i, 2j), 1-based
       CALL nc_chk(nf90_inq_varid(ncid, 'y', vid), 'varid y')
       CALL nc_chk(nf90_get_var(ncid, vid, file_lat, start=(/2,2/), count=(/ieg,jeg/), stride=(/2,2/)), 'get y')
       CALL nc_chk(nf90_inq_varid(ncid, 'x', vid), 'varid x')
       CALL nc_chk(nf90_get_var(ncid, vid, file_lon, start=(/2,2/), count=(/ieg,jeg/), stride=(/2,2/)), 'get x')
       CALL nc_chk(nf90_close(ncid), 'close '//grid_file)
    END IF
    CALL MPI_Bcast(file_lat, ieg*jeg, MPI_DOUBLE_PRECISION, 0, COMM_model_ocn, MPIerr)
    CALL MPI_Bcast(file_lon, ieg*jeg, MPI_DOUBLE_PRECISION, 0, COMM_model_ocn, MPIerr)

    ! *** Gather with a sentinel default; masked-block points keep the sentinel ***
    IF (.NOT. ALLOCATED(geo_lat_full)) ALLOCATE(geo_lat_full(ieg, jeg))
    IF (.NOT. ALLOCATED(geo_lon_full)) ALLOCATE(geo_lon_full(ieg, jeg))
    geo_lat_full = sentinel
    geo_lon_full = sentinel
    CALL mpp_global_field(domain, local_lat, geo_lat_full, default_data=sentinel)
    CALL mpp_global_field(domain, local_lon, geo_lon_full, default_data=sentinel)

    nfill_lat = COUNT(geo_lat_full == sentinel)
    nfill_lon = COUNT(geo_lon_full == sentinel)
    ! check of the file/model correspondence on points owned by a PE (expected 0)
    dmax_lat = MAXVAL(ABS(geo_lat_full - file_lat), MASK=(geo_lat_full /= sentinel))
    dmax_lon = MAXVAL(ABS(geo_lon_full - file_lon), MASK=(geo_lon_full /= sentinel))

    WHERE (geo_lat_full == sentinel) geo_lat_full = file_lat
    WHERE (geo_lon_full == sentinel) geo_lon_full = file_lon

    IF (mype_model_ocn == 0) THEN
       WRITE (*,'(a,2i9,a,2es12.4)') 'wjj_globalgeo: filled masked points (lat, lon) =', nfill_lat, nfill_lon, &
            '  max |gathered - file| (lat, lon) =', dmax_lat, dmax_lon
    END IF

    DEALLOCATE(file_lat, file_lon)

  END SUBROUTINE fill_global_geo_ocn

!-------------------------------------------------------------------------------
!> Stop with a message on a netCDF error
!!
  SUBROUTINE nc_chk(status, where)

    USE netcdf
    USE PDAF, ONLY: PDAF_abort

    IMPLICIT NONE

    INTEGER,          INTENT(IN) :: status
    CHARACTER(LEN=*), INTENT(IN) :: where

    IF (status /= NF90_NOERR) THEN
       WRITE (*,*) 'ERROR mod_global_geo_pdaf: ', TRIM(where), ': ', TRIM(nf90_strerror(status))
       CALL PDAF_abort(1)
    END IF

  END SUBROUTINE nc_chk

END MODULE mod_global_geo_pdaf
