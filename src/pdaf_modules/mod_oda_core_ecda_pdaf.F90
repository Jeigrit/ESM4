! -*- f90 -*-
!***********************************************************************
!*                   GNU Lesser General Public License
!*
!* This file is part of the GFDL Flexible Modeling System (FMS).
!*
!* FMS is free software: you can redistribute it and/or modify it under
!* the terms of the GNU Lesser General Public License as published by
!* the Free Software Foundation, either version 3 of the License, or (at
!* your option) any later version.
!*
!* FMS is distributed in the hope that it will be useful, but WITHOUT
!* ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
!* FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
!* for more details.
!*
!* You should have received a copy of the GNU Lesser General Public
!* License along with FMS.  If not, see <http://www.gnu.org/licenses/>.
!***********************************************************************
module mod_oda_core_ecda_pdaf
  ! FMS Shared modules
! wjj: masked (2026-10-15), unused in body; not found as public in ESM4.5 FMS (check at build)
!  use fms_mod, only : file_exist, read_data
!  use fms_mod, only : open_namelist_file, check_nml_error, close_file
  use fms_mod, only : check_nml_error  ! wjj: modified (2026-10-15), close_file/open_namelist_file not found in ESM4.5 FMS; close_file calls removed
  use fms_mod, only : error_mesg, FATAL, NOTE
#ifdef INTERNAL_FILE_NML
  USE mpp_mod, ONLY: input_nml_file
#endif
  use mpp_mod, only : mpp_sum, stdout, stdlog, mpp_sync_self, mpp_sync
  use mpp_mod, only : mpp_pe, mpp_root_pe

  
! wjj: masked (2026-10-15), mpp_io_mod not available in ESM4.5 (FMS2), replaced by netCDF F90 API
!  use mpp_io_mod, only : mpp_open, mpp_close
!  use mpp_io_mod, only : MPP_ASCII, MPP_RDONLY, MPP_MULTI, MPP_SINGLE, MPP_NETCDF
!  use mpp_io_mod, only : mpp_get_atts, mpp_get_info, mpp_get_fields
!  use mpp_io_mod, only : mpp_read, axistype, fieldtype, mpp_get_axes
!  use mpp_io_mod, only : mpp_get_axis_data, mpp_get_field_name, mpp_get_times
  use netcdf  ! wjj: modified (2026-10-15), direct netCDF reads replace mpp_io

  use time_manager_mod, only : time_type, set_time, set_date, get_date, get_time
  use time_manager_mod, only : operator( <= ), operator( - ), operator( > ), operator ( < ), operator( >= ), operator(==)
!  use mod_get_cal_time, only : get_cal_time
  use get_cal_time_mod, only : get_cal_time  ! wjj: modified (2026-10-15), use ESM4.5 FMS get_cal_time (4 args)
!  use axis_utils_mod, only : frac_index
  use axis_utils2_mod, only : frac_index  ! wjj: modified (2026-10-15), ESM4.5 FMS module name
  use horiz_interp_type_mod, only: horiz_interp_type
!  use horiz_interp_bilinear_mod, only : horiz_interp_bilinear_new
  ! wjj: modified (2026-10-23), horiz_interp_bilinear_del added: free Interp before each re-use (job 269 forrtl 151)
  use horiz_interp_bilinear_mod, only : horiz_interp_bilinear_new, horiz_interp_bilinear_del
  use constants_mod, only : DEG_TO_RAD

  ! ODA_tools modules
  use mod_oda_types_pdaf, only : UNKNOWN, TEMP_ID, SALT_ID, CHL_ID, MISSING_VALUE
  use mod_xbt_adjust_pdaf, only : xbt_drop_rate_adjust_pdaf
!!hcjung
  use mod_model, only : global_lat_ocn, global_lon_ocn, global_mask_ocn,&
                        local_lat_ocn, local_lon_ocn
  use mod_model, only : global_depth_ocn, global3_depth_ocn, bd_flag
  use mod_model, only : isc_ocn, iec_ocn, jsc_ocn, jec_ocn, isg_ocn, ieg_ocn, jsg_ocn, jeg_ocn, isg2_ocn, ieg2_ocn, jsg2_ocn, jeg2_ocn
  use mod_model, only : isg3_ocn, ieg3_ocn
  use mod_assimilation, only : profiles, dim_ens_ocn, obs_depth_limit
  use mod_assimilation, only : totprf_num_ocn, totdata_num_ocn, first_save, first_save2
  use mod_assimilation, only : num_profiles, no_temp, no_salt, bad_point
  use mod_assimilation, only : assim_start_lat, assim_end_lat, save_oisst, first_oisst, save_chl, first_chl
  use mod_assimilation, only : assim_var_flag
  use mod_assimilation, only : obs_diag_small   ! wjj: added (2026-10-26), single-observation diagnostics switch
 
  use mod_parallel, only : COMM_filter_ocn, COMM_model_ocn, MPIerr, mype_filter_ocn, mype_model_ocn
!!hcjung
  implicit none

  INCLUDE 'mpif.h'

  private

  public :: open_profile_dataset_pdaf, OPEN_OISST_DATASET_PDAF  ! wjj: modified (2026-10-15), split public; CHL routine masked
!  public :: OPEN_CHL_DATASET_PDAF
  public :: range_min_lat, range_max_lat, range_min_lon, range_max_lon

  integer :: nk

  type(horiz_interp_type), save :: Interp

  real, allocatable, dimension(:, :) :: x_grid, y_grid
  real :: lon_out(1, 1), lat_out(1, 1)

  REAL :: range_min_lat, range_max_lat, range_min_lon, range_max_lon
  REAL :: min_x, max_x

  integer :: ssh_td

    type obs_entry_type
       character(len=128) :: filename
       character(len=16)  :: file_type
    end type obs_entry_type


contains

! wjj: added (2026-10-15), netCDF helpers replacing mpp_io ===
  subroutine nc_check(status, where)
    integer, intent(in) :: status
    character(len=*), intent(in) :: where
    if ( status /= NF90_NOERR ) then
      call error_mesg('oda_core_mod::'//trim(where), trim(nf90_strerror(status)), FATAL)
    end if
  end subroutine nc_check

  integer function nc_varid(ncid, name)
    integer, intent(in) :: ncid
    character(len=*), intent(in) :: name
    integer :: status, varid
    status = nf90_inq_varid(ncid, name, varid)
!    if ( status == NF90_NOERR ) then
!      nc_varid = varid
!    else
!      nc_varid = -1   ! same role as an unassociated mpp_io field pointer
!    end if
! wjj: modified (2026-10-18), only "variable not found" gives -1; any other netCDF error is FATAL (Codex review item 2)
    if ( status == NF90_NOERR ) then
      nc_varid = varid
    else if ( status == NF90_ENOTVAR ) then
      nc_varid = -1   ! same role as an unassociated mpp_io field pointer
    else
      nc_varid = -1
      call nc_check(status, 'nc_varid: '//trim(name))
    end if
  end function nc_varid

  ! FMS1 mpp_read applied scale_factor/add_offset; stop instead of silently reading packed data
  subroutine nc_noscale(ncid, varid, name)
    integer, intent(in) :: ncid, varid
    character(len=*), intent(in) :: name
    real :: att
    integer :: status
    if ( varid < 0 ) return
    status = nf90_get_att(ncid, varid, 'scale_factor', att)
    if ( status == NF90_NOERR ) then
      if ( att /= 1.0 ) call error_mesg('oda_core_mod::nc_noscale', 'scale_factor /= 1 not supported: '//trim(name), FATAL)
    else if ( status /= NF90_ENOTATT ) then  ! wjj: added (2026-10-18), read error other than "attribute absent" is FATAL
      call nc_check(status, 'nc_noscale scale_factor: '//trim(name))
    end if
    status = nf90_get_att(ncid, varid, 'add_offset', att)
    if ( status == NF90_NOERR ) then
      if ( att /= 0.0 ) call error_mesg('oda_core_mod::nc_noscale', 'add_offset /= 0 not supported: '//trim(name), FATAL)
    else if ( status /= NF90_ENOTATT ) then  ! wjj: added (2026-10-18), read error other than "attribute absent" is FATAL
      call nc_check(status, 'nc_noscale add_offset: '//trim(name))
    end if
  end subroutine nc_noscale
! wjj: added (2026-10-15), netCDF helpers replacing mpp_io ===

  subroutine open_profile_dataset_pdaf(max_profiles, filename, time_start, time_end, obs_variable, numfile, lastfile) !!hcjung
    integer, intent(in) :: max_profiles
    character(len=*), intent(in) :: filename
    type(time_type), intent(in) :: time_start, time_end
    integer, intent(in) :: obs_variable
    integer, intent(in) :: numfile
    integer, intent(in) :: lastfile

    integer, parameter :: MAX_LEVELS = 1000!1000
    integer, parameter :: MAX_LNKS = 200!500

    real :: lon, lat, time,rlink, flag_t, flag_s, fix_depth
    real :: ri0, rj0
    real, dimension(:), allocatable :: depth, data, t_flag, s_flag
    real, dimension(:,:), allocatable ::data_bfr, depth_bfr, t_flag_bfr, s_flag_bfr

    integer :: cnt, icycl, jcycl !!hcjung
    integer :: unit, ndim, nvar, natt, nstation
    integer :: stdout_unit
    integer :: var_id
    integer :: num_levs, k, kk, i, i0, j0, i1, j1, k0, nlevs, a, nn, ii, nlinks, j, icnt, jcnt
    integer :: member  ! wjj: modified (2026-10-15), warn_leapday removed (ESM4.5 FMS get_cal_time, 4 args); presumed hcjung modification (leap-day skip via warn_leapday; that arg was added to mod_get_cal_time by hcjung 2021-09-19, per earlier record) removed: ESM4.5 FMS get_cal_time has no 5th arg

    logical :: data_is_local, cont, tsame_flag
    logical :: data_in_period
    logical, dimension(MAX_LEVELS) :: flag
    logical, dimension(MAX_LNKS, MAX_LEVELS) :: flag_bfr

    character(len=32) :: fldname, axisname, anal_fldname, time_units
    character(len=138) :: emsg_local

    INTEGER, DIMENSION(6):: chdate1, chdate2, chdate

    type(time_type) :: profile_time
! wjj: masked (2026-10-15), mpp_io types replaced by netCDF ids
!    type(axistype), pointer :: depth_axis, station_axis
!    type(axistype), allocatable, dimension(:), target :: axes
!    type(fieldtype), allocatable, dimension(:), target :: fields
!    type(fieldtype), pointer :: field_lon, field_lat, field_flag, field_time, field_depth, field_data
!    type(fieldtype), pointer :: field_link, field_t_flag, field_s_flag, field_fix_depth ! snz drop rate
    integer :: dimid_depth, dimid_station  ! wjj: modified (2026-10-15), netCDF ids replace mpp_io axes/fields
    integer :: vid_lon, vid_lat, vid_flag, vid_time, vid_data, vid_depth  ! wjj: modified (2026-10-15)
    integer :: vid_link, vid_tflag, vid_sflag, vid_fixdepth  ! wjj: modified (2026-10-15)

    ! NOTE: fields are restricted to be in separate files

    allocate(depth(MAX_LEVELS), data(MAX_LEVELS))
    allocate(t_flag(MAX_LEVELS), s_flag(MAX_LEVELS))
    allocate(data_bfr(MAX_LNKS, MAX_LEVELS), depth_bfr(MAX_LNKS, MAX_LEVELS))
    allocate(t_flag_bfr(MAX_LNKS, MAX_LEVELS), s_flag_bfr(MAX_LNKS, MAX_LEVELS))

    !!hcjung

    stdout_unit = stdout()

    anal_fldname = 'none'
    var_id=-1
    if ( obs_variable == TEMP_ID ) then
       anal_fldname = 'temp'
       var_id = TEMP_ID
    else if ( obs_variable == SALT_ID ) then
       anal_fldname = 'salt'
       var_id = SALT_ID
    end if

! wjj: masked (2026-10-15), mpp_io open/info replaced by netCDF (nstation = unlimited dim length, as mpp_get_info)
!    call mpp_open(unit, filename, form=MPP_NETCDF, fileset=MPP_SINGLE, threading=MPP_MULTI, action=MPP_RDONLY)
!    call mpp_get_info(unit, ndim, nvar, natt, nstation)
    call nc_check(nf90_open(trim(filename), NF90_NOWRITE, unit), 'open_profile_dataset: open '//trim(filename))  ! wjj: modified (2026-10-15)
    call nc_check(nf90_inquire(unit, unlimitedDimId=dimid_station), 'open_profile_dataset: inquire')  ! wjj: modified (2026-10-15)
    call nc_check(nf90_inquire_dimension(unit, dimid_station, len=nstation), 'open_profile_dataset: station dim')  ! wjj: modified (2026-10-15)

    if ( mpp_pe() .eq. mpp_root_pe() ) then
       write (UNIT=stdout_unit, FMT='("Opened profile dataset: ",A)') trim(filename)
    end if

! wjj: masked (2026-10-15), axis/field search loops replaced by nf90_inq_dimid / nc_varid (same names)
!    ! get axis information
!    allocate(axes(ndim))
!    call mpp_get_axes(unit, axes)
!    do i=1, ndim
!       call mpp_get_atts(axes(i), name=axisname)
!       select case ( trim(axisname) )
!       case ('depth_index')
!          depth_axis => axes(i)
!       case ('station_index')
!          station_axis => axes(i)
!       end select
!    end do
!
!    ! get field information
!    allocate(fields(nvar))
!    call mpp_get_fields(unit, fields)
!    do i=1, nvar
!       call mpp_get_atts(fields(i), name=fldname)
!       if( var_id .eq. TEMP_ID ) then
!          select case (trim(fldname))
!          case ('longitude')
!             field_lon => fields(i)
!          case ('latitude')
!             field_lat => fields(i)
!          case ('profile_flag')
!             field_flag => fields(i)
!          case ('time')
!             field_time => fields(i)
!          case ('temp')
!             field_data => fields(i)
!          case ('depth')
!             field_depth => fields(i)
!          case ('link')
!             field_link => fields(i)
!          case ('temp_flag')
!             field_t_flag => fields(i)
!          case ('fix_depth') ! snz drop rate
!             field_fix_depth => fields(i)
!          end select
!       else if( var_id .eq. SALT_ID ) then
!          select case (trim(fldname))
!          case ('longitude')
!             field_lon => fields(i)
!          case ('latitude')
!             field_lat => fields(i)
!          case ('profile_flag_s')
!             field_flag => fields(i)
!          case ('time')
!             field_time => fields(i)
!          case ('salt')
!             field_data => fields(i)
!          case ('depth')
!             field_depth => fields(i)
!          case ('link')
!             field_link => fields(i)
!          case ('salt_flag')
!             field_s_flag => fields(i)
!          case ('fix_depth') ! snz drop rate
!             field_fix_depth => fields(i)
!          end select
!       end if
!    end do
!
!    call mpp_get_atts(depth_axis, len=nlevs)
    ! wjj: modified (2026-10-15), netCDF lookup by the same names as the masked loops above
    call nc_check(nf90_inq_dimid(unit, 'depth_index', dimid_depth), 'open_profile_dataset: depth_index')
    vid_lon      = nc_varid(unit, 'longitude')
    vid_lat      = nc_varid(unit, 'latitude')
    vid_time     = nc_varid(unit, 'time')
    vid_depth    = nc_varid(unit, 'depth')
    vid_link     = nc_varid(unit, 'link')
    vid_fixdepth = nc_varid(unit, 'fix_depth') ! snz drop rate
    vid_flag = -1; vid_data = -1; vid_tflag = -1; vid_sflag = -1
    if ( var_id .eq. TEMP_ID ) then
       vid_flag  = nc_varid(unit, 'profile_flag')
       vid_data  = nc_varid(unit, 'temp')
       vid_tflag = nc_varid(unit, 'temp_flag')
    else if ( var_id .eq. SALT_ID ) then
       vid_flag  = nc_varid(unit, 'profile_flag_s')
       vid_data  = nc_varid(unit, 'salt')
       vid_sflag = nc_varid(unit, 'salt_flag')
    end if
    call nc_noscale(unit, vid_lon, 'longitude');   call nc_noscale(unit, vid_lat, 'latitude')
    call nc_noscale(unit, vid_time, 'time');       call nc_noscale(unit, vid_depth, 'depth')
    call nc_noscale(unit, vid_link, 'link');       call nc_noscale(unit, vid_fixdepth, 'fix_depth')
    call nc_noscale(unit, vid_flag, 'profile_flag(_s)'); call nc_noscale(unit, vid_data, 'temp/salt')
    call nc_noscale(unit, vid_tflag, 'temp_flag'); call nc_noscale(unit, vid_sflag, 'salt_flag')
    call nc_check(nf90_inquire_dimension(unit, dimid_depth, len=nlevs), 'open_profile_dataset: nlevs')
    ! wjj: modified (2026-10-15) ===

    if ( nlevs > MAX_LEVELS ) then
       call error_mesg('oda_core_mod::open_profile_dataset', 'increase parameter MAX_LEVELS', FATAL)
    else if (nlevs < 1) then
       call error_mesg('oda_core_mod::open_profile_dataset', 'Value of nlevs is less than 1.', FATAL)
    end if

!    if ( .NOT.ASSOCIATED(field_data) ) then
    if ( vid_data < 0 ) then  ! wjj: modified (2026-10-15), netCDF id instead of field pointer
       call error_mesg('oda_core_mod::open_profile_dataset',&
            & 'profile dataset not used because data not needed for Analysis', NOTE)
       call nc_check(nf90_close(unit), 'open_profile_dataset: close (no data variable)')  ! wjj: added (2026-10-18), file was left open on this return (4.1 same)
       return
    end if

    write(UNIT=stdout_unit, FMT='("There are ",I8," records in this dataset.")') nstation
    write(UNIT=stdout_unit, FMT='("Searching for profiles . . .")')
    obs_diag_small = ( nstation <= 10 )   ! wjj: added (2026-10-26), diagnostics in mod_obs_ocn_pdafomi only for tiny files

!    call mpp_get_atts(field_time, units=time_units)
    time_units = ' '  ! wjj: modified (2026-10-15), blank first in case the attribute is shorter than the variable
    call nc_check(nf90_get_att(unit, vid_time, 'units', time_units), 'open_profile_dataset: time units')  ! wjj: modified (2026-10-15)

    ! wjj: added (2026-10-15), x_grid/y_grid/min_x/max_x were set only in OPEN_OISST_DATASET_PDAF
    !   (4.1 relied on OISST being read first); set them here when they are not allocated
    !   (OISST off, oisstfile_num=0). Same statements as the OISST routine. Lat clamp is idempotent.
    if ( .not. allocated(x_grid) .or. .not. allocated(y_grid) ) then
       if ( .not. allocated(x_grid) ) allocate(x_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn))
       if ( .not. allocated(y_grid) ) allocate(y_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn))
       x_grid = global_lon_ocn; y_grid = global_lat_ocn
       do j=jsg_ocn, jeg_ocn
       do ii=isg_ocn, ieg_ocn
         if ( x_grid(ii,j) .lt. 60.0 ) x_grid(ii,j)=x_grid(ii,j) + 360.0
       end do
       end do
       min_x = minval(x_grid); max_x = maxval(x_grid)
    end if
    if ( range_min_lat < assim_start_lat ) range_min_lat = assim_start_lat
    if ( range_max_lat > assim_end_lat ) range_max_lat = assim_end_lat
    ! wjj: added (2026-10-15) ===

    i = 1
!    cont = .true.
    cont = ( nstation >= 1 )  ! wjj: modified (2026-10-15), empty file: do not read record 1

    do while ( cont )

       data_is_local = .true.
       data_in_period = .false.
!       call mpp_read(unit, field_lat, lat, tindex=i)
       call nc_check(nf90_get_var(unit, vid_lat, lat, start=(/i/)), 'open_profile_dataset: latitude')  ! wjj: modified (2026-10-15)
       IF ( lat < range_min_lat .OR. lat > range_max_lat ) THEN
         data_is_local = .false.
         GOTO 333
       END IF

!       call mpp_read(unit, field_lon, lon, tindex=i)
       call nc_check(nf90_get_var(unit, vid_lon, lon, start=(/i/)), 'open_profile_dataset: longitude')  ! wjj: modified (2026-10-15)
       if ( lon .lt. 0.0 ) lon = lon + 360.0   !!set 0~360 degree lon
       if ( lon .gt. 360.0 ) lon = lon - 360.0 !!set 0~360 degree lon
       if ( lon .lt. 60.0 ) lon = lon + 360.0  !!set mom6 lon grid
       IF ( lon < range_min_lon .OR. lon > range_max_lon ) data_is_local = .false.
       IF ( range_min_lon < min_x ) THEN
         IF ( lon <= max_x .AND. lon >= max_x-ABS(range_min_lon-min_x) ) data_is_local = .true.
       ELSE IF ( range_max_lon > max_x ) THEN
         IF ( lon >= min_x .AND. lon <= min_x+ABS(range_max_lon-max_x) ) data_is_local = .true.
       END IF
       IF ( .NOT.(data_is_local) ) GOTO 333

!       call mpp_read(unit, field_time, time, tindex=i)
       call nc_check(nf90_get_var(unit, vid_time, time, start=(/i/)), 'open_profile_dataset: time')  ! wjj: modified (2026-10-15)

!       profile_time = get_cal_time(time, time_units, 'julian', .TRUE., warn_leapday)
!       if ( warn_leapday .EQ. 999 ) data_in_period = .false.
       profile_time = get_cal_time(time, time_units, 'julian', .TRUE.)  ! wjj: modified (2026-10-15), ESM4.5 FMS get_cal_time (4 args); leap-day skip removed; presumed hcjung modification (leap-day skip via warn_leapday; that arg was added to mod_get_cal_time by hcjung 2021-09-19, per earlier record) removed: ESM4.5 FMS get_cal_time has no 5th arg
!       if ( profile_time >= time_start .AND. profile_time <= time_end ) data_in_period = .true.
       if ( profile_time >= time_start .AND. profile_time < time_end ) data_in_period = .true.  ! wjj: modified (2026-10-15), decision 5: window includes one end only (24 h cycle, half width 12 h; no obs used twice)
       ! wjj: added (2026-10-26), single-observation diagnostics (files with <= 10 records only, output only):
       !      a record inside this PE's extended region and the time-window result
       if ( nstation <= 10 .and. data_is_local ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, &
            ' record', i, ' lon,lat', lon, lat, ' in_window', data_in_period

       if ( data_in_period .and. data_is_local ) then !hcjung

         depth = missing_value  ! snz add
         data = missing_value   ! snz add
! wjj: masked (2026-10-15), mpp_read replaced by nf90_get_var; 2D vars are (depth_index, station_index) in Fortran order
!         call mpp_read(unit, field_depth, depth(1:nlevs), tindex=i)
!         call mpp_read(unit, field_data, data(1:nlevs), tindex=i)
!         if ( var_id == TEMP_ID ) then
!           call mpp_read(unit, field_fix_depth, fix_depth, tindex=i) ! snz drop rate
!           call mpp_read(unit, field_t_flag, t_flag(1:nlevs), tindex=i)
!           call mpp_read(unit, field_flag, flag_t, tindex=i)
!         else if ( var_id == SALT_ID ) then
!           call mpp_read(unit, field_s_flag, s_flag(1:nlevs), tindex=i)
!           call mpp_read(unit, field_flag, flag_s, tindex=i)
!         end if
         call nc_check(nf90_get_var(unit, vid_depth, depth(1:nlevs), start=(/1,i/), count=(/nlevs,1/)), &
                       'open_profile_dataset: depth')  ! wjj: modified (2026-10-15)
         call nc_check(nf90_get_var(unit, vid_data, data(1:nlevs), start=(/1,i/), count=(/nlevs,1/)), &
                       'open_profile_dataset: temp/salt')  ! wjj: modified (2026-10-15)
         if ( var_id == TEMP_ID ) then
           call nc_check(nf90_get_var(unit, vid_fixdepth, fix_depth, start=(/i/)), 'open_profile_dataset: fix_depth')  ! wjj: modified (2026-10-15) snz drop rate
           call nc_check(nf90_get_var(unit, vid_tflag, t_flag(1:nlevs), start=(/1,i/), count=(/nlevs,1/)), &
                         'open_profile_dataset: temp_flag')  ! wjj: modified (2026-10-15)
           call nc_check(nf90_get_var(unit, vid_flag, flag_t, start=(/i/)), 'open_profile_dataset: profile_flag')  ! wjj: modified (2026-10-15)
         else if ( var_id == SALT_ID ) then
           call nc_check(nf90_get_var(unit, vid_sflag, s_flag(1:nlevs), start=(/1,i/), count=(/nlevs,1/)), &
                         'open_profile_dataset: salt_flag')  ! wjj: modified (2026-10-15)
           call nc_check(nf90_get_var(unit, vid_flag, flag_s, start=(/i/)), 'open_profile_dataset: profile_flag_s')  ! wjj: modified (2026-10-15)
         end if

          ! wjj: modified (2026-10-15), check bound before first write to Profiles (moved from below)
          if ( num_profiles + 1 > max_profiles ) then
             print*,'ERROR: num_profiles > max_profiles', num_profiles + 1, max_profiles
             call error_mesg('oda_core_mod::open_profile_dataset',&
                  & 'maximum number of profiles exceeded, increase max_profiles in pdaf_ocn.nml', FATAL)
          end if

          if ( var_id == TEMP_ID ) then
            if ( flag_t == 0.0 ) then
               num_profiles = num_profiles + 1
               Profiles(num_profiles)%accepted = .true. !!hcjung
               Profiles(num_profiles)%fix_depth = fix_depth
            else
               num_profiles = num_profiles + 1
               Profiles(num_profiles)%accepted = .false.
            end if
          end if
          if ( var_id == SALT_ID ) then
            if ( flag_s == 0.0 ) then
              num_profiles = num_profiles + 1
              Profiles(num_profiles)%accepted = .true. !!hcjung
            else
              num_profiles = num_profiles + 1
              Profiles(num_profiles)%accepted = .false.
            end if
          end if

! wjj: masked (2026-10-15), bound check moved before the first write to Profiles (see above)
!          if ( num_profiles > max_profiles ) then
!             print*,'ERROR: num_profiles > max_profiles', num_profiles, max_profiles
!             call error_mesg('oda_core_mod::open_profile_dataset',&
!                  & 'maximum number of profiles exceeded, increase max_profiles in pdaf_ocn.nml', FATAL)
!          end if

       if ( Profiles(num_profiles)%accepted ) then

          num_levs = 0
          do k=1, MAX_LEVELS
             flag(k) = .false. !!hcjung

             if ( depth(k) > obs_depth_limit ) depth(k) = missing_value  ! snz add for rdat-hybn 

             if ( var_id == TEMP_ID ) then
                if ( data(k) .eq. missing_value .or.&
                     & depth(k) .eq. missing_value .or. t_flag(k) .ne. 0.0 ) then
                   flag(k) = .false.
                else
                   num_levs = num_levs + 1
                   flag(k) = .true. !!hcjung
                end if
             else if ( var_id == SALT_ID ) then
                if ( data(k) .eq. missing_value .or.&
                     & depth(k) .eq. missing_value .or. s_flag(k) .ne. 0.0 ) then
                   flag(k) = .false.
                else
                   num_levs = num_levs+1
                   flag(k) = .true. !!hcjung
                end if
             end if
          end do

!          call mpp_read(unit, field_link, rlink, tindex=i)
          call nc_check(nf90_get_var(unit, vid_link, rlink, start=(/i/)), 'open_profile_dataset: link')  ! wjj: modified (2026-10-15)
          ! large profile are stored externally in separate records
          ! read linked records and combine profile
          ii = i + 1
          nlinks = 0
          do while ( rlink > 0.0 )          
             nlinks = nlinks + 1

             if ( nlinks > MAX_LNKS ) then
                write (emsg_local, '("nlinks (",I6,") > MAX_LNKS (",I6,")")')&
                     & nlinks, MAX_LNKS
                call error_mesg('oda_core_mod::open_profile_dataset',&
                     & trim(emsg_local)//' in file "'//trim(filename)//&
                     & '".  Increase parameter MAX_LNKS', FATAL)
             end if

             depth_bfr(nlinks,:) = missing_value
             data_bfr(nlinks,:) = missing_value
! wjj: masked (2026-10-15), mpp_read replaced by nf90_get_var (record ii)
!             call mpp_read(unit, field_depth, depth_bfr(nlinks,1:nlevs), tindex=ii)
!             call mpp_read(unit, field_data, data_bfr(nlinks,1:nlevs), tindex=ii)
!             if ( var_id == TEMP_ID ) then
!                call mpp_read(unit, field_t_flag, t_flag_bfr(nlinks,1:nlevs), tindex=ii)
!             else if ( var_id == SALT_ID ) then
!                call mpp_read(unit, field_s_flag, s_flag_bfr(nlinks,1:nlevs), tindex=ii)
!             end if
!             call mpp_read(unit, field_link, rlink, tindex=ii)
             call nc_check(nf90_get_var(unit, vid_depth, depth_bfr(nlinks,1:nlevs), start=(/1,ii/), count=(/nlevs,1/)), &
                           'open_profile_dataset: depth (link)')  ! wjj: modified (2026-10-15)
             call nc_check(nf90_get_var(unit, vid_data, data_bfr(nlinks,1:nlevs), start=(/1,ii/), count=(/nlevs,1/)), &
                           'open_profile_dataset: temp/salt (link)')  ! wjj: modified (2026-10-15)
             if ( var_id == TEMP_ID ) then
                call nc_check(nf90_get_var(unit, vid_tflag, t_flag_bfr(nlinks,1:nlevs), start=(/1,ii/), count=(/nlevs,1/)), &
                              'open_profile_dataset: temp_flag (link)')  ! wjj: modified (2026-10-15)
             else if ( var_id == SALT_ID ) then
                call nc_check(nf90_get_var(unit, vid_sflag, s_flag_bfr(nlinks,1:nlevs), start=(/1,ii/), count=(/nlevs,1/)), &
                              'open_profile_dataset: salt_flag (link)')  ! wjj: modified (2026-10-15)
             end if
             call nc_check(nf90_get_var(unit, vid_link, rlink, start=(/ii/)), 'open_profile_dataset: link (link)')  ! wjj: modified (2026-10-15)
             ii = ii + 1
          end do
          i = ii ! set record counter to start of next profile
     
          if ( nlinks > 0 ) then
             do nn=1, nlinks
                do k=1, MAX_LEVELS
                   flag_bfr(nn,k) = .true.

                   if ( depth_bfr(nn,k) > obs_depth_limit ) depth_bfr(nn,k) = missing_value  ! snz add for rdat-hybn

                   if ( var_id == TEMP_ID ) then
                      if ( data_bfr(nn,k) .eq. missing_value .or.&
                           & depth_bfr(nn,k) .eq. missing_value .or.&
                           & t_flag_bfr(nn,k) .ne. 0.0 ) then
                         flag_bfr(nn,k) = .false.
                      else
                         num_levs = num_levs+1
                      end if
                   else if (var_id == SALT_ID) then
                      if ( data_bfr(nn,k) .eq. missing_value .or.&
                           & depth_bfr(nn,k) .eq. missing_value .or.&
                           & s_flag_bfr(nn,k) .ne. 0.0 ) then
                         flag_bfr(nn,k) = .false.
                      else
                         num_levs = num_levs+1
                      end if
                   end if
                end do
             end do
          end if

          ! mh2 asks to change from [if (num_levs == 0) cycle]
          if ( num_levs == 0 ) then
             if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, &
                  ' num_levs 0: no usable level (missing data/depth, level flag, depth limit)'  ! wjj: added (2026-10-26), diagnostics
             if ( i .gt. nstation ) cont = .false.
             cycle
          end if

              allocate(profiles(num_profiles)%depth(num_levs))
              allocate(profiles(num_profiles)%data(num_levs))
              allocate(profiles(num_profiles)%flag(num_levs))
              profiles(num_profiles)%variable = var_id
              profiles(num_profiles)%levels = num_levs
              profiles(num_profiles)%lat = lat
              profiles(num_profiles)%lon = lon
              kk = 1
              do k=1, MAX_LEVELS
                 if ( flag(k) ) then
                    if ( kk > profiles(num_profiles)%levels ) then
                       call error_mesg('oda_core_mod::open_profile_dataset',&
                            & 'Loop value "kk" is greater than profile levels', FATAL)
                    end if
                    profiles(num_profiles)%depth(kk) = depth(k)
                    profiles(num_profiles)%data(kk) = data(k)
                    profiles(num_profiles)%flag(kk) = flag(k)  !!hcjung
                    kk = kk + 1
                 end if
              end do

              do nn=1, nlinks
                 do k=1, MAX_LEVELS
                    if ( flag_bfr(nn,k) ) then
                       if ( kk > profiles(num_profiles)%levels ) then
                          call error_mesg('oda_core_mod::open_profile_dataset',&
                               & 'Loop value "kk" is greater than profile levels (bfr loop)', FATAL)
                       end if
                       profiles(num_profiles)%depth(kk) = depth_bfr(nn,k)
                       profiles(num_profiles)%data(kk) = data_bfr(nn,k)
                       profiles(num_profiles)%flag(kk) = flag_bfr(nn,k) !!hcjung
                       kk = kk + 1
                    end if
                 end do
              end do

             ! calculate interpolation coefficients (make sure to account for grid offsets here!)
                lon_out(1,1) = (lon-360.0)*DEG_TO_RAD
                lat_out(1,1) = lat*DEG_TO_RAD
                ! wjj: added (2026-10-23), FMS 2023 horiz_interp_bilinear_new allocates wti/wtj/i_lon/j_lat
                !      without an allocated() check, so the module-level Interp must be freed before each call
                !      (job 269: "allocatable array is already allocated" at horiz_interp_bilinear.inc:262).
                !      horiz_interp_bilinear_del checks allocated() itself, so the first call is safe.
                call horiz_interp_bilinear_del (Interp)
                call horiz_interp_bilinear_new (Interp, (x_grid-360.0)*DEG_TO_RAD, y_grid*DEG_TO_RAD,&
                     & lon_out, lat_out, new_search=.true., no_crash_when_not_found=.true.)

                if ( Interp%i_lon(1,1,1) == -999. .OR. Interp%j_lat(1,1,1) == -999. ) then
                  bad_point = bad_point + 1
                  Profiles(num_profiles)%accepted = .false.
                end if
                if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, ' search i_lon,j_lat', &
                     Interp%i_lon(1,1,1), Interp%j_lat(1,1,1), ' accepted', Profiles(num_profiles)%accepted  ! wjj: added (2026-10-26), diagnostics
                ! wjj: modified (2026-10-15), FMS 2023+ horiz_interp_type keeps bilinear weights per kind:
                !   Interp%wti/wtj -> Interp%horizInterpReals8_type%wti/wtj (default REAL is r8 with -r8); i_lon/j_lat unchanged
!                if ( Interp%wti(1,1,2) < 1.0 ) then
                if ( Interp%horizInterpReals8_type%wti(1,1,2) < 1.0 ) then  ! wjj: modified (2026-10-15)
                   i0 = Interp%i_lon(1,1,1)
                else
                   i0 = Interp%i_lon(1,1,2)
                end if
!                if ( Interp%wtj(1,1,2) < 1.0 ) then
                if ( Interp%horizInterpReals8_type%wtj(1,1,2) < 1.0 ) then  ! wjj: modified (2026-10-15)
                   j0 = Interp%j_lat(1,1,1)
                else
                   j0 = Interp%j_lat(1,1,2)
                end if
                if ( i0 > ieg_ocn .or. j0 > jeg_ocn ) then
                   write (UNIT=emsg_local, FMT='("i0 = ",I6,", j0 = ",I6)') mpp_pe(), i0, j0
                   call error_mesg('oda_core_mod::open_profile_dataset',&
                        & 'For tripolar grids, either i0 > ieg or j0 > jeg', FATAL)
                end if
!                if ( Interp%wti(1,1,2) < 1.0 ) then
                if ( Interp%horizInterpReals8_type%wti(1,1,2) < 1.0 ) then  ! wjj: modified (2026-10-15)
!                   Profiles(num_profiles)%i_index =Interp%i_lon(1,1,1) + Interp%wti(1,1,2)
                   Profiles(num_profiles)%i_index =Interp%i_lon(1,1,1) + Interp%horizInterpReals8_type%wti(1,1,2)  ! wjj: modified (2026-10-15)
                else
                   Profiles(num_profiles)%i_index =Interp%i_lon(1,1,2)
                end if
!                if (Interp%wtj(1,1,2) < 1.0) then
                if (Interp%horizInterpReals8_type%wtj(1,1,2) < 1.0) then  ! wjj: modified (2026-10-15)
!                   Profiles(num_profiles)%j_index =Interp%j_lat(1,1,1) + Interp%wtj(1,1,2)
                   Profiles(num_profiles)%j_index =Interp%j_lat(1,1,1) + Interp%horizInterpReals8_type%wtj(1,1,2)  ! wjj: modified (2026-10-15)
                else
                   Profiles(num_profiles)%j_index =Interp%j_lat(1,1,2)
                end if

                if ( Profiles(num_profiles)%i_index < 1.0 ) then
!                  Profiles(num_profiles)%accepted = .false.
                  print*,'hcjung.. i_index<1.0',Profiles(num_profiles)%i_index, lat, lon
                  Profiles(num_profiles)%i_index = 1.0
                end if
                if ( Profiles(num_profiles)%j_index < 1.0 ) then
!                  Profiles(num_profiles)%accepted = .false.   
                  Profiles(num_profiles)%j_index = 1.0 
                end if
                if ( Profiles(num_profiles)%j_index > REAL(jeg_ocn) ) then
                  Profiles(num_profiles)%j_index = REAL(jeg_ocn)
                end if

                !!hcjung
                i1 = i0 + 1
                if ( i0 .eq. ieg2_ocn ) i1 = i0
                j1 = j0 + 1
                if ( j0 .eq. jeg2_ocn ) j1 = j0
                if ( j0 .eq. jeg_ocn ) j1 = jeg_ocn
                if ( bd_flag  == 1 ) then !!west edge side
                  if (ieg2_ocn < i0 .and. i0 < isg3_ocn .or. &
                      ieg2_ocn < i1 .and. i1 < isg3_ocn ) then
                    Profiles(num_profiles)%accepted = .false.
                  end if
                end if
                if ( bd_flag == 2 ) then !!east edge side
                  if (ieg3_ocn < i0 .and. i0 < isg2_ocn .or. &
                      ieg3_ocn < i1 .and. i1 < isg2_ocn ) then
                    Profiles(num_profiles)%accepted = .false.
                  end if
                end if
                if ( j0 < jsg2_ocn .or. j0 > jeg2_ocn .or. &
                     j1 < jsg2_ocn .or. j1 > jeg2_ocn ) then
                  Profiles(num_profiles)%accepted = .false.
                end if
                !!hcjung
                if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, ' i0,i1,j0,j1', i0, i1, j0, j1, &
                     ' i_index,j_index', Profiles(num_profiles)%i_index, Profiles(num_profiles)%j_index, &
                     ' jsg2,jeg2', jsg2_ocn, jeg2_ocn, ' bd_flag', bd_flag, &
                     ' accepted after edge/range tests', Profiles(num_profiles)%accepted  ! wjj: added (2026-10-26), diagnostics

                ! wjj: added (2026-10-15), skip the mask test when already rejected: after a failed search
                !   i0/j0 come from i_lon/j_lat = -999 and global_mask_ocn(-999,..) is out of bounds.
                !   The test can only reject, so accepted profiles are treated as before.
                if ( Profiles(num_profiles)%accepted ) then
                if ( i0 /= ieg_ocn .and. j0 /= jeg_ocn ) then
                   if (global_mask_ocn(i0,j0) == 0.0 .or.&
                        & global_mask_ocn(i0+1,j0) == 0.0 .or.&
                        & global_mask_ocn(i0,j0+1) == 0.0 .or.&
                        & global_mask_ocn(i0+1,j0+1) == 0.0 ) then
                      Profiles(num_profiles)%accepted = .false.
                   end if
                else if ( i0 == ieg_ocn .and. j0 /= jeg_ocn ) then
                   if (global_mask_ocn(i0,j0) == 0.0 .or.&
                        & global_mask_ocn(1,j0) == 0.0 .or.&
                        & global_mask_ocn(i0,j0+1) == 0.0 .or.&
                        & global_mask_ocn(1,j0+1) == 0.0 ) then
                      Profiles(num_profiles)%accepted = .false.
                   end if
                else if ( i0 /= ieg_ocn .and. j0 == jeg_ocn ) then
                   if ( global_mask_ocn(i0,j0) == 0.0 .or. global_mask_ocn(i0+1,j0) == 0.0 ) then
                      Profiles(num_profiles)%accepted = .false.
                   end if
                else
                   if ( global_mask_ocn(i0,j0) == 0.0 ) then
                      Profiles(num_profiles)%accepted = .false.
                   end if
                end if
                end if  ! wjj: added (2026-10-15), end of the accepted guard above
                if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, &
                     ' accepted after ocean-mask test', Profiles(num_profiles)%accepted  ! wjj: added (2026-10-26), diagnostics

            if ( Profiles(num_profiles)%accepted ) then ! accepted
              nk = size(global_depth_ocn,3)

              allocate(Profiles(num_profiles)%k_index(dim_ens_ocn, 4, Profiles(num_profiles)%levels))

              do jcnt=j0, j1 
              do icnt=i0, i1
              do member = 1, dim_ens_ocn
                if ( icnt .gt. ieg_ocn ) THEN
                  icycl = 1
                else
                  icycl = icnt
                end if
                jcycl = jcnt

                if ( icnt .eq. i0 .and. jcnt .eq. j0 ) cnt = 1 !left S
                if ( icnt .eq. i1 .and. jcnt .eq. j0 ) cnt = 2 !right S
                if ( icnt .eq. i1 .and. jcnt .eq. j1 ) cnt = 3 !right N
                if ( icnt .eq. i0 .and. jcnt .eq. j1 ) cnt = 4 !left N
                do k=1, Profiles(num_profiles)%levels
                  IF ( icycl .LT. isg2_ocn .OR. icycl .GT. ieg2_ocn .AND. Profiles(num_profiles)%depth(k) .NE. missing_value ) THEN
                    if (Profiles(num_profiles)%depth(k) < global3_depth_ocn(icycl,jcycl,1,member)) then
                      Profiles(num_profiles)%k_index(member, cnt, k) = 1.0
                    else if ( Profiles(num_profiles)%depth(k) > global3_depth_ocn(icycl,jcycl,nk,member) ) then
                      Profiles(num_profiles)%k_index(member, cnt, k) = 0.0 !meanless value
                      Profiles(num_profiles)%flag(k) = .false.
                    else
                      Profiles(num_profiles)%k_index(member, cnt, k) = frac_index(Profiles(num_profiles)%depth(k), (/global3_depth_ocn(icycl,jcycl,1:nk,member)/))! - 1 snz modify to v3.2 JAN3012
                    end if
                  ELSE IF ( icycl .GE. isg2_ocn .AND. icycl .LE. ieg2_ocn .AND. Profiles(num_profiles)%depth(k) .NE. missing_value ) THEN
                     if (Profiles(num_profiles)%depth(k) < global_depth_ocn(icycl,jcycl,1,member)) then
                       Profiles(num_profiles)%k_index(member, cnt, k) = 1.0
                     else if ( Profiles(num_profiles)%depth(k) > global_depth_ocn(icycl,jcycl,nk,member) ) then
                       Profiles(num_profiles)%k_index(member, cnt, k) = 0.0 !meanless value
                       Profiles(num_profiles)%flag(k) = .false.
                     else
                       Profiles(num_profiles)%k_index(member, cnt, k) = frac_index(Profiles(num_profiles)%depth(k), (/global_depth_ocn(icycl,jcycl,1:nk,member)/))! - 1 snz modify to v3.2 JAN3012
                     end if
                  ELSE IF ( Profiles(num_profiles)%depth(k) .EQ. missing_value ) THEN
                     Profiles(num_profiles)%k_index(member, cnt, k) = 0.0 !meanless value
                     Profiles(num_profiles)%flag(k) = .false.
                  END IF
                   if ( Profiles(num_profiles)%k_index(member, cnt, k) > real(nk) ) then
                      call error_mesg('oda_core_mod::open_profile_dataset', 'Profile k_index is greater than nk', FATAL)
                   else if ( Profiles(num_profiles)%k_index(member, cnt, k) < 0.0 ) then
                      call error_mesg('oda_core_mod::open_profile_dataset', 'Profile k_index is less than 0', FATAL)
                   end if
                   k0 = floor(Profiles(num_profiles)%k_index(member, cnt, k))
                   if ( k0 >= 1 ) then
                     if ( Profiles(num_profiles)%flag(k) ) then
!                       if ( global_mask_ocn(icnt, jcnt) .eq. 0.0 ) Profiles(num_profiles)%flag(k) = .false.
                       if ( global_mask_ocn(icycl, jcycl) .eq. 0.0 ) Profiles(num_profiles)%flag(k) = .false.  ! wjj: modified (2026-10-15), icnt=ieg+1 at the east edge is out of bounds (mask is 1:ieg); use the wrapped index as for the depth above
                     end if
                   end if
                 end do !k=1, Profiles(num_profiles)%levels
              end do !do member = 1, dim_ens_ocn
              end do !icnt=i0, i1
              end do !jcnt=j0, j1

              if ( i0 .eq. ieg2_ocn .and. j0 .ne. jeg2_ocn ) then
                Profiles(num_profiles)%k_index(:,1,:) = Profiles(num_profiles)%k_index(:,2,:)
                Profiles(num_profiles)%k_index(:,3,:) = Profiles(num_profiles)%k_index(:,4,:)
              end if    
              if ( j0 .eq. jeg2_ocn .and. i0 .ne. ieg2_ocn ) then
                Profiles(num_profiles)%k_index(:,1,:) = Profiles(num_profiles)%k_index(:,4,:)
                Profiles(num_profiles)%k_index(:,2,:) = Profiles(num_profiles)%k_index(:,3,:)
              end if
              if ( i0 .eq. ieg2_ocn .and. j0 .eq. jeg2_ocn ) then
                Profiles(num_profiles)%k_index(:,1,:) = Profiles(num_profiles)%k_index(:,4,:)
                Profiles(num_profiles)%k_index(:,2,:) = Profiles(num_profiles)%k_index(:,4,:)
                Profiles(num_profiles)%k_index(:,3,:) = Profiles(num_profiles)%k_index(:,4,:)
              end if

                do k=1, Profiles(num_profiles)%levels 
                   if ( abs(Profiles(num_profiles)%data(k)) > 1.e4 & 
                        & .or. abs(Profiles(num_profiles)%depth(k)) > 1.e4 ) then
                         Profiles(num_profiles)%flag(k) = .false.
                         Profiles(num_profiles)%depth(k) = missing_value
                   end if
                   !!check total data dim
                   if ( Profiles(num_profiles)%accepted .and. Profiles(num_profiles)%flag(k) ) then 
                     totdata_num_ocn = totdata_num_ocn + 1
                   end if
                end do !k=1, Profiles(num_profiles)%levels 

              if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, ' stored: levels', &
                   Profiles(num_profiles)%levels, ' depth', Profiles(num_profiles)%depth, &
                   ' level flags', Profiles(num_profiles)%flag  ! wjj: added (2026-10-26), diagnostics
              if ( var_id == TEMP_ID .and. Profiles(num_profiles)%fix_depth .GE. 1.0 ) call xbt_drop_rate_adjust_pdaf(Profiles(num_profiles))

            end if ! accepted

         else !accepted
           if ( nstation <= 10 ) print*, 'wjj_rdiag PE', mpp_pe(), ' var', var_id, &
                ' rejected by the profile flag (profile_flag/profile_flag_s /= 0)'  ! wjj: added (2026-10-26), diagnostics
           totprf_num_ocn = totprf_num_ocn + 1
           i = i + 1
         end if !accepted
       else ! localize !if ( data_in_period .and. data_is_local ) then
333       CONTINUE
          i = i+1
       end if ! localize !if ( data_in_period .and. data_is_local ) then

!       if ( i .eq. nstation ) cont = .false.
       if ( i .gt. nstation ) cont = .false.  ! wjj: modified (2026-10-15), i is already the next record here: '.eq.' skipped the last record and ran past the end when linked records reached it

    end do

!    IF ( numfile .EQ. lastfile ) THEN
!      IF ( bd_flag .NE. 0 ) DEALLOCATE(global3_depth_ocn)
!      DEALLOCATE(global_depth_ocn)
!    END IF

!    call mpp_close(unit)
!    call close_file(unit)
    call nc_check(nf90_close(unit), 'open_profile_dataset: close')  ! wjj: modified (2026-10-15), netCDF close replaces mpp_close/close_file

    IF ( var_id .EQ. SALT_ID .AND. numfile .EQ. lastfile ) deallocate(x_grid, y_grid)
!    deallocate(axes)
!    deallocate(fields)
! wjj: masked (2026-10-15), axes/fields arrays no longer allocated (mpp_io removed)
    deallocate(depth, data)
    deallocate(t_flag, s_flag, data_bfr, depth_bfr, t_flag_bfr, s_flag_bfr)

  end subroutine open_profile_dataset_pdaf


  SUBROUTINE OPEN_OISST_DATASET_PDAF(max_profiles, filename, time_start, time_end)

  USE mod_model, ONLY: local_lat_ocn, local_lon_ocn
  USE mod_parallel, ONLY: npes_filter_ocn, COMM_filter_ocn

  IMPLICIT NONE

  INTEGER, INTENT(IN)          :: max_profiles
  CHARACTER(LEN=*), INTENT(IN) :: filename
  TYPE(TIME_TYPE), INTENT(IN) :: time_start, time_end

  INTEGER :: unit, ndim, nvar, natt, ntime, nlat, nlon
  INTEGER :: stdout_unit, i, j, cnt, tindex, i0, j0, i1, j1
  INTEGER :: var_id

  CHARACTER(LEN=32) :: axisname, fldname, time_units
  CHARACTER(LEN=138) :: emsg_local

! wjj: masked (2026-10-15), mpp_io types replaced by netCDF ids
!  TYPE(AXISTYPE), POINTER :: time_axis, lon_axis, lat_axis, zlev_axis
!  TYPE(AXISTYPE), ALLOCATABLE, DIMENSION(:), TARGET :: axis
!  TYPE(FIELDTYPE), ALLOCATABLE, DIMENSION(:), TARGET :: fields
!  TYPE(FIELDTYPE), POINTER :: field_sst
  INTEGER :: dimid_time, dimid_lon, dimid_lat, vid_lon, vid_lat, vid_time, vid_sst  ! wjj: modified (2026-10-15)
  INTEGER :: ndims_sst, dimids_sst(3)  ! wjj: modified (2026-10-15), sst dimension check

  REAL, ALLOCATABLE, DIMENSION(:) :: lon, lat, time
  REAL, ALLOCATABLE, DIMENSION(:,:,:) :: oisst
!  INTEGER, DIMENSION(6):: chdate
!  INTEGER :: warn_leapday
! wjj: masked (2026-10-15), warn_leapday removed (ESM4.5 FMS get_cal_time, 4 args); presumed hcjung modification (leap-day skip via warn_leapday; that arg was added to mod_get_cal_time by hcjung 2021-09-19, per earlier record) removed: ESM4.5 FMS get_cal_time has no 5th arg

  TYPE(TIME_TYPE) :: data_time

  LOGICAL :: cont, data_in_period


  stdout_unit = stdout()

  var_id = TEMP_ID

! wjj: masked (2026-10-15), mpp_io open/info replaced by netCDF (ntime = unlimited dim length, as MPP_GET_INFO)
!  CALL MPP_OPEN(unit, filename, form=MPP_NETCDF, fileset=MPP_SINGLE, threading=MPP_MULTI, ACTION=MPP_RDONLY)
  CALL nc_check(nf90_open(trim(filename), NF90_NOWRITE, unit), 'open_oisst_dataset: open '//trim(filename))  ! wjj: modified (2026-10-15)
 
!  CALL MPP_GET_INFO(unit, ndim, nvar, natt, ntime)
  CALL nc_check(nf90_inquire(unit, unlimitedDimId=dimid_time), 'open_oisst_dataset: inquire')  ! wjj: modified (2026-10-15)
  CALL nc_check(nf90_inquire_dimension(unit, dimid_time, len=ntime), 'open_oisst_dataset: time dim')  ! wjj: modified (2026-10-15), FATAL if no unlimited dim (mpp_io gave ntime=-1 and read nothing)

  IF ( mpp_pe() .eq. mpp_root_pe() ) then
       WRITE (UNIT=stdout_unit, FMT='("Opened OISST dataset: ",A)') trim(filename)
  END IF

! wjj: masked (2026-10-15), axis/field search loops replaced by nf90_inq_dimid / nc_varid (same names; zlev was unused)
!  ALLOCATE(axis(ndim))
!  CALL MPP_GET_AXES(unit, axis)
!  DO i = 1, ndim
!    CALL MPP_GET_ATTS(axis(i), name=axisname)
!    SELECT CASE ( TRIM(axisname) )
!    CASE ('time')
!      time_axis => axis(i)
!    CASE ('lon')
!      lon_axis => axis(i)
!    CASE ('lat')
!      lat_axis => axis(i)
!    CASE ('zlev')
!      zlev_axis => axis(i)
!    END SELECT
!  END DO
!
!  ALLOCATE(fields(nvar))
!  CALL MPP_GET_FIELDS(unit, fields)
!  DO i = 1, nvar
!    CALL MPP_GET_ATTS(fields(i), name=fldname)
!    SELECT CASE (TRIM(fldname))
!    CASE ('sst')
!      field_sst => fields(i)
!    END SELECT
!  END DO
  ! wjj: modified (2026-10-15), netCDF lookup by the same names as the masked loops above
  CALL nc_check(nf90_inq_dimid(unit, 'lon', dimid_lon), 'open_oisst_dataset: lon dim')
  CALL nc_check(nf90_inq_dimid(unit, 'lat', dimid_lat), 'open_oisst_dataset: lat dim')
  vid_lon  = nc_varid(unit, 'lon')
  vid_lat  = nc_varid(unit, 'lat')
  vid_time = nc_varid(unit, 'time')
  vid_sst  = nc_varid(unit, 'sst')
  CALL nc_noscale(unit, vid_lon, 'lon');   CALL nc_noscale(unit, vid_lat, 'lat')
  CALL nc_noscale(unit, vid_time, 'time'); CALL nc_noscale(unit, vid_sst, 'sst')
  ! wjj: added (2026-10-15), make sure sst is (lon, lat, time) so that start=(/1,1,cnt/) addresses one day
  CALL nc_check(nf90_inquire_variable(unit, vid_sst, ndims=ndims_sst), 'open_oisst_dataset: sst ndims')
  IF ( ndims_sst /= 3 ) CALL error_mesg('oda_core_mod::open_oisst_dataset', 'sst must have 3 dims (lon,lat,time)', FATAL)
  CALL nc_check(nf90_inquire_variable(unit, vid_sst, dimids=dimids_sst), 'open_oisst_dataset: sst dimids')
  IF ( dimids_sst(1) /= dimid_lon .OR. dimids_sst(2) /= dimid_lat .OR. dimids_sst(3) /= dimid_time ) &
    CALL error_mesg('oda_core_mod::open_oisst_dataset', 'sst dims must be (lon,lat,time) in Fortran order', FATAL)
  ! wjj: modified (2026-10-15) ===

  WRITE(UNIT=stdout_unit, FMT='("There are ",I8," records in this dataset.")') ntime
  WRITE(UNIT=stdout_unit, FMT='("Searching for OISST data . . .")')

!  CALL MPP_GET_ATTS(lon_axis, len=nlon)
!  CALL MPP_GET_ATTS(lat_axis, len=nlat)
  CALL nc_check(nf90_inquire_dimension(unit, dimid_lon, len=nlon), 'open_oisst_dataset: nlon')  ! wjj: modified (2026-10-15)
  CALL nc_check(nf90_inquire_dimension(unit, dimid_lat, len=nlat), 'open_oisst_dataset: nlat')  ! wjj: modified (2026-10-15)
  ALLOCATE(lon(nlon)); ALLOCATE(lat(nlat)); ALLOCATE(time(ntime))
! wjj: masked (2026-10-15), axis data / times / units read with netCDF (raw values, same as FMS1 assumed; not verified)
!  CALL MPP_GET_AXIS_DATA(lon_axis,lon)
!  CALL MPP_GET_AXIS_DATA(lat_axis,lat)
!  CALL MPP_GET_TIMES(unit, time)
!  CALL MPP_GET_ATTS(time_axis, units=time_units)
  CALL nc_check(nf90_get_var(unit, vid_lon, lon), 'open_oisst_dataset: lon')    ! wjj: modified (2026-10-15)
  CALL nc_check(nf90_get_var(unit, vid_lat, lat), 'open_oisst_dataset: lat')    ! wjj: modified (2026-10-15)
  CALL nc_check(nf90_get_var(unit, vid_time, time), 'open_oisst_dataset: time') ! wjj: modified (2026-10-15)
  time_units = ' '  ! wjj: modified (2026-10-15), blank first in case the attribute is shorter than the variable
  CALL nc_check(nf90_get_att(unit, vid_time, 'units', time_units), 'open_oisst_dataset: time units')  ! wjj: modified (2026-10-15)

  ALLOCATE(oisst(nlon,nlat,1))

!  ALLOCATE(x_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn)); x_grid=global_lon_ocn
!  ALLOCATE(y_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn)); y_grid=global_lat_ocn
  IF ( .NOT. ALLOCATED(x_grid) ) ALLOCATE(x_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn))  ! wjj: modified (2026-10-15), avoid re-allocation when oisstfile_num > 1
  IF ( .NOT. ALLOCATED(y_grid) ) ALLOCATE(y_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn))  ! wjj: modified (2026-10-15)
  x_grid = global_lon_ocn; y_grid = global_lat_ocn  ! wjj: modified (2026-10-15), values refreshed every call as before

  DO j=jsg_ocn, jeg_ocn
  DO i=isg_ocn, ieg_ocn
    IF ( x_grid(i,j) .lt. 60.0 ) x_grid(i,j)=x_grid(i,j) + 360.0
  END DO
  END DO
  min_x = MINVAL(x_grid); max_x = MAXVAL(x_grid)

  IF ( range_min_lat < assim_start_lat ) range_min_lat = assim_start_lat
  IF ( range_max_lat > assim_end_lat ) range_max_lat = assim_end_lat

  cnt = 0
  cont = .TRUE.
  MAIN: DO WHILE ( cont )
    cnt = cnt + 1
    IF ( cnt .GT. ntime ) THEN
      cont = .FALSE. 
      CYCLE MAIN
    END IF

!    data_time = get_cal_time(REAL(time(cnt)), TRIM(time_units) , 'gregorian', .TRUE., warn_leapday)
!    if ( warn_leapday .EQ. 999 ) CYCLE MAIN
    data_time = get_cal_time(REAL(time(cnt)), TRIM(time_units) , 'gregorian', .TRUE.)  ! wjj: modified (2026-10-15), ESM4.5 FMS get_cal_time (4 args); leap-day skip removed; presumed hcjung modification (leap-day skip via warn_leapday; that arg was added to mod_get_cal_time by hcjung 2021-09-19, per earlier record) removed: ESM4.5 FMS get_cal_time has no 5th arg

!    IF ( data_time >= time_start .AND. data_time <= time_end ) THEN
    IF ( data_time >= time_start .AND. data_time < time_end ) THEN  ! wjj: modified (2026-10-15), decision 5: window includes one end only
      data_in_period = .TRUE.
    ELSE
      CYCLE MAIN
    END IF

!    CALL MPP_READ(unit, field_sst, oisst, tindex=cnt)
    CALL nc_check(nf90_get_var(unit, vid_sst, oisst, start=(/1,1,cnt/), count=(/nlon,nlat,1/)), &
                  'open_oisst_dataset: sst')  ! wjj: modified (2026-10-15), one day; dim order checked above

    OUTER: DO j = 1, nlat
      IF ( lat(j) < assim_start_lat .OR. lat(j) > assim_end_lat ) CYCLE OUTER
      IF ( lat(j) < range_min_lat .OR. lat(j) > range_max_lat ) CYCLE OUTER

    INNER: DO i = 1, nlon      
      IF ( lon(i) .LT. 60.0 ) lon(i) = lon(i) + 360.0  !!set mom6 lon grid

      IF ( range_min_lon < min_x ) THEN
        IF ( lon(i) <= max_x .AND. lon(i) >= max_x-ABS(range_min_lon-min_x) ) GOTO 777
      ELSE IF ( range_max_lon > max_x ) THEN
        IF ( lon(i) >= min_x .AND. lon(i) <= min_x+ABS(range_max_lon-max_x) ) GOTO 777
      END IF
      IF ( lon(i) < range_min_lon .OR. lon(i) > range_max_lon ) CYCLE INNER

777   CONTINUE      

      IF ( oisst(i,j,1) .EQ. oisst(1,1,1) ) CYCLE INNER !!oistt(1,1) is always missing value

      num_profiles = num_profiles + 1
      ! wjj: modified (2026-10-15), check bound before first write to Profiles (moved from below)
      IF ( num_profiles > max_profiles ) then
              print*,'ERROR: num_profiles > max_profiles', num_profiles, max_profiles
              call error_mesg('oda_core_mod::open_oisst_dataset',&
                     & 'maximum number of profiles exceeded, increase max_profiles in pdaf_ocn.nml', FATAL)
      END IF
      totprf_num_ocn = num_profiles
      Profiles(num_profiles)%accepted = .TRUE.           

! wjj: masked (2026-10-15), bound check moved before the first write to Profiles (see above)
!      IF ( num_profiles > max_profiles ) then
!              print*,'ERROR: num_profiles > max_profiles', num_profiles, max_profiles
!              call error_mesg('oda_core_mod::open_oisst_dataset',&
!                     & 'maximum number of profiles exceeded, increase max_profiles in pdaf_ocn.nml', FATAL)
!      END IF

    IF ( first_oisst .EQ. .TRUE. ) THEN 

      lon_out(1,1) = (lon(i)-360.0)*DEG_TO_RAD
      lat_out(1,1) = lat(j)*DEG_TO_RAD
      CALL horiz_interp_bilinear_del (Interp)  ! wjj: added (2026-10-23), free before re-use (same as the profile reader)
      CALL horiz_interp_bilinear_new (Interp, (x_grid-360.0)*DEG_TO_RAD, y_grid*DEG_TO_RAD,&
                         & lon_out, lat_out, new_search=.true., no_crash_when_not_found=.true.)

      IF ( Interp%i_lon(1,1,1) == -999. .OR. Interp%j_lat(1,1,1) == -999. ) then
        bad_point = bad_point + 1
        Profiles(num_profiles)%accepted = .false.
      END IF
      ! wjj: modified (2026-10-15), FMS 2023+ horiz_interp_type keeps bilinear weights per kind:
      !   Interp%wti/wtj -> Interp%horizInterpReals8_type%wti/wtj (default REAL is r8 with -r8); i_lon/j_lat unchanged
!      IF ( Interp%wti(1,1,2) < 1.0 ) THEN
      IF ( Interp%horizInterpReals8_type%wti(1,1,2) < 1.0 ) THEN  ! wjj: modified (2026-10-15)
        i0 = Interp%i_lon(1,1,1)
      ELSE
        i0 = Interp%i_lon(1,1,2)
      END IF
!      IF ( Interp%wtj(1,1,2) < 1.0 ) THEN
      IF ( Interp%horizInterpReals8_type%wtj(1,1,2) < 1.0 ) THEN  ! wjj: modified (2026-10-15)
        j0 = Interp%j_lat(1,1,1)
      ELSE
        j0 = Interp%j_lat(1,1,2)
      END IF
      IF ( i0 > ieg_ocn .or. j0 > jeg_ocn ) THEN
        WRITE (UNIT=emsg_local, FMT='("i0 = ",I6,", j0 = ",I6)') mpp_pe(), i0, j0
        CALL error_mesg('oda_core_mod::open_profile_dataset',&
                      & 'For tripolar grids, either i0 > ieg or j0 > jeg', FATAL)
      END IF
!      IF ( Interp%wti(1,1,2) < 1.0 ) THEN
      IF ( Interp%horizInterpReals8_type%wti(1,1,2) < 1.0 ) THEN  ! wjj: modified (2026-10-15)
!        Profiles(num_profiles)%i_index =Interp%i_lon(1,1,1) + Interp%wti(1,1,2)
        Profiles(num_profiles)%i_index =Interp%i_lon(1,1,1) + Interp%horizInterpReals8_type%wti(1,1,2)  ! wjj: modified (2026-10-15)
      ELSE
        Profiles(num_profiles)%i_index =Interp%i_lon(1,1,2)
      END IF
!      IF (Interp%wtj(1,1,2) < 1.0) THEN
      IF (Interp%horizInterpReals8_type%wtj(1,1,2) < 1.0) THEN  ! wjj: modified (2026-10-15)
!        Profiles(num_profiles)%j_index =Interp%j_lat(1,1,1) + Interp%wtj(1,1,2)
        Profiles(num_profiles)%j_index =Interp%j_lat(1,1,1) + Interp%horizInterpReals8_type%wtj(1,1,2)  ! wjj: modified (2026-10-15)
      ELSE
        Profiles(num_profiles)%j_index =Interp%j_lat(1,1,2)
      END IF
      IF ( Profiles(num_profiles)%i_index < 1.0 ) THEN
        Profiles(num_profiles)%i_index = 1.0
      END IF
      IF ( Profiles(num_profiles)%j_index < 1.0 ) THEN
        Profiles(num_profiles)%j_index = 1.0
      END IF
      IF ( Profiles(num_profiles)%j_index > REAL(jeg_ocn) ) THEN
        Profiles(num_profiles)%j_index = REAL(jeg_ocn)
      END IF

      i1 = i0 + 1
      j1 = j0 + 1
      IF ( j0 .eq. jeg_ocn ) THEN
        j1 = jeg_ocn
      END IF

      IF ( Profiles(num_profiles)%accepted ) THEN
        IF ( i0 /= ieg_ocn .and. j0 /= jeg_ocn ) THEN
          IF (global_mask_ocn(i0,j0) == 0.0 .OR.&
            & global_mask_ocn(i0+1,j0) == 0.0 .OR.&
            & global_mask_ocn(i0,j0+1) == 0.0 .OR.&
            & global_mask_ocn(i0+1,j0+1) == 0.0 ) THEN
              Profiles(num_profiles)%accepted = .false.
          END IF
        ELSE IF ( i0 == ieg_ocn .and. j0 /= jeg_ocn ) THEN
          IF (global_mask_ocn(i0,j0) == 0.0 .OR.&
            & global_mask_ocn(1,j0) == 0.0 .OR.&
            & global_mask_ocn(i0,j0+1) == 0.0 .OR.&
            & global_mask_ocn(1,j0+1) == 0.0 ) THEN
              Profiles(num_profiles)%accepted = .false.
          END IF
        ELSE IF ( i0 /= ieg_ocn .and. j0 == jeg_ocn ) THEN
          IF ( global_mask_ocn(i0,j0) == 0.0 .OR. global_mask_ocn(i0+1,j0) == 0.0 ) THEN
            Profiles(num_profiles)%accepted = .false.
          END IF
        ELSE
          IF ( global_mask_ocn(i0,j0) == 0.0 ) THEN
            Profiles(num_profiles)%accepted = .false.
          END IF
        END IF
      END IF

      IF ( Profiles(num_profiles)%accepted ) THEN
        ALLOCATE(Profiles(num_profiles)%data(1))
        ALLOCATE(Profiles(num_profiles)%flag(1))
        ALLOCATE(Profiles(num_profiles)%depth(1))
        Profiles(num_profiles)%variable = var_id
        Profiles(num_profiles)%levels = 1
        Profiles(num_profiles)%lat = lat(j)
        Profiles(num_profiles)%lon = lon(i)
        Profiles(num_profiles)%data(1) = oisst(i,j,1)
        Profiles(num_profiles)%depth(1) = 0.0
        Profiles(num_profiles)%flag(1) = .TRUE.
        ALLOCATE(Profiles(num_profiles)%k_index(dim_ens_ocn, 4, Profiles(num_profiles)%levels))
        Profiles(num_profiles)%k_index(:,:,:) = 1.0        

        totdata_num_ocn = totdata_num_ocn + 1
      ELSE
        ALLOCATE(Profiles(num_profiles)%flag(1))
        Profiles(num_profiles)%flag(1) = .FALSE.
      END IF

    ELSE !IF ( first_oisst .EQ. .FALSE. ) THEN
      IF ( num_profiles > SIZE(save_oisst) ) CALL error_mesg('oda_core_mod::open_oisst_dataset', 'save_oisst reuse out of range (valid OISST points changed)', FATAL)  ! wjj: added (2026-10-15)
      ! wjj: added (2026-10-15), the cache is addressed by the running count of valid points; if the set of
      !   valid (non-missing) points differs from the first call, the cached position would be attached to
      !   another point's value. Stop instead (count check above cannot see an equal-count shift).
      IF ( save_oisst(num_profiles)%accepted ) THEN
        IF ( save_oisst(num_profiles)%lat /= lat(j) .OR. save_oisst(num_profiles)%lon /= lon(i) ) &
          CALL error_mesg('oda_core_mod::open_oisst_dataset', 'save_oisst position mismatch (valid OISST points changed)', FATAL)
      END IF
      IF ( save_oisst(num_profiles)%accepted ) THEN
        Profiles(num_profiles)%accepted = .TRUE.
        ALLOCATE(Profiles(num_profiles)%data(1))
        ALLOCATE(Profiles(num_profiles)%flag(1))
        ALLOCATE(Profiles(num_profiles)%depth(1))
        Profiles(num_profiles)%variable = var_id
        Profiles(num_profiles)%levels = 1
        Profiles(num_profiles)%lat = save_oisst(num_profiles)%lat
        Profiles(num_profiles)%lon = save_oisst(num_profiles)%lon
        Profiles(num_profiles)%data(1) = oisst(i,j,1)
        Profiles(num_profiles)%depth(1) = 0.0
        Profiles(num_profiles)%flag(1) = .TRUE.
        ALLOCATE(Profiles(num_profiles)%k_index(dim_ens_ocn, 4, Profiles(num_profiles)%levels))
        Profiles(num_profiles)%k_index(:,:,:) = 1.0
        Profiles(num_profiles)%i_index = save_oisst(num_profiles)%i_index
        Profiles(num_profiles)%j_index = save_oisst(num_profiles)%j_index

        totdata_num_ocn = totdata_num_ocn + 1
      ELSE
        ALLOCATE(Profiles(num_profiles)%flag(1))
        Profiles(num_profiles)%flag(1) = .FALSE.
      END IF
    END IF  

    END DO INNER
    END DO OUTER

    first_oisst = .FALSE.

  END DO MAIN !MAIN: DO WHILE ( cont )

  IF ( first_oisst .EQ. .FALSE. .AND. first_save .EQ. .TRUE. ) THEN
    ALLOCATE(save_oisst(num_profiles))
    save_oisst(:)%accepted = .FALSE.
    DO i = 1, num_profiles
      IF ( Profiles(i)%accepted ) THEN
        save_oisst(i)%accepted = .TRUE.
        ALLOCATE(save_oisst(i)%flag(1))
        ALLOCATE(save_oisst(i)%depth(1))
        save_oisst(i)%variable = var_id
        save_oisst(i)%levels = 1
        save_oisst(i)%lat = Profiles(i)%lat
        save_oisst(i)%lon = Profiles(i)%lon
        save_oisst(i)%depth(1) = 0.0
        save_oisst(i)%flag(1) = Profiles(i)%flag(1) 
        ALLOCATE(save_oisst(i)%k_index(dim_ens_ocn, 4, save_oisst(i)%levels))
        save_oisst(i)%k_index(:,:,:) = 1.0
        save_oisst(i)%i_index = Profiles(i)%i_index
        save_oisst(i)%j_index = Profiles(i)%j_index
      END IF
    END DO
    first_save = .FALSE.
  END IF

!  CALL MPP_CLOSE(unit)
!  CALL CLOSE_FILE(unit)
  CALL nc_check(nf90_close(unit), 'open_oisst_dataset: close')  ! wjj: modified (2026-10-15), netCDF close replaces MPP_CLOSE/CLOSE_FILE

!  DEALLOCATE(axis, fields)
! wjj: masked (2026-10-15), axis/fields arrays no longer allocated (mpp_io removed)
  DEALLOCATE(lon, lat, time, oisst)  

  END SUBROUTINE OPEN_OISST_DATASET_PDAF

!====================================================================
! wjj: masked (2026-10-15), CHL routine removed (contains hcjung-marked debug prints; save_chl reuse block presumed hcjung): bio DA excluded (decision 2026-10-15); mpp_io calls inside not converted ===
!   SUBROUTINE OPEN_CHL_DATASET_PDAF(max_profiles, filename, time_start, time_end)
! 
!   IMPLICIT NONE
! 
!   INTEGER, INTENT(IN)          :: max_profiles
!   CHARACTER(LEN=*), INTENT(IN) :: filename
!   TYPE(TIME_TYPE), INTENT(IN) :: time_start, time_end
!   TYPE(AXISTYPE), ALLOCATABLE, DIMENSION(:), TARGET :: axis
!   TYPE(AXISTYPE), POINTER :: time_axis, lon_axis, lat_axis
!   TYPE(FIELDTYPE), ALLOCATABLE, DIMENSION(:), TARGET :: fields
!   TYPE(FIELDTYPE), POINTER :: field_chl
!   TYPE(TIME_TYPE) :: data_time
!   CHARACTER(LEN=32) :: axisname, fldname, time_units
!   CHARACTER(LEN=138) :: emsg_local
!   INTEGER :: unit, ndim, nvar, natt, ntime, nlon, nlat, var_id
!   INTEGER :: i, j, cnt, i0, j0, i1, j1
!   INTEGER :: stdout_unit, warn_leapday
! 
!   REAL, ALLOCATABLE, DIMENSION(:) :: lon, lat, time
!   REAL, ALLOCATABLE, DIMENSION(:,:,:) :: chl
! 
!   INTEGER, DIMENSION(6):: chdate
!  
!   LOGICAL :: cont, data_in_period
! 
!   var_id = CHL_ID
! 
!   stdout_unit = stdout() 
! 
!   CALL MPP_OPEN(unit, filename, form=MPP_NETCDF, fileset=MPP_SINGLE, threading=MPP_MULTI, ACTION=MPP_RDONLY)
! 
!   CALL MPP_GET_INFO(unit, ndim, nvar, natt, ntime)
! 
!   IF ( mpp_pe() .eq. mpp_root_pe() ) THEN
!     WRITE (UNIT=stdout_unit, FMT='("Opened CHL dataset: ",A)') TRIM(filename)
!   END IF
! 
!   ALLOCATE(axis(ndim))
!   CALL MPP_GET_AXES(unit, axis)
!   DO i = 1, ndim
!     CALL MPP_GET_ATTS(axis(i), name=axisname)
!     SELECT CASE (TRIM(axisname))
!     CASE ('time')
!       time_axis => axis(i)
!     CASE ('lon')
!       lon_axis => axis(i)
!     CASE ('lat')
!       lat_axis => axis(i)
!     END SELECT
!   END DO
! 
!   ALLOCATE(fields(nvar))
!   CALL MPP_GET_FIELDS(unit, fields)
!   DO i = 1, nvar
!     CALL MPP_GET_ATTS(fields(i), name=fldname)
!     SELECT CASE (TRIM(fldname))
!     CASE('chl')
!       field_chl => fields(i)
!     END SELECT
!   END DO
! 
!   WRITE(UNIT=stdout_unit, FMT='("There are ",I8," records in this dataset.")') ntime
!   WRITE(UNIT=stdout_unit, FMT='("Searching for CHL data . . .")')
! 
!   CALL MPP_GET_ATTS(lon_axis, len=nlon)
!   CALL MPP_GET_ATTS(lat_axis, len=nlat)
! 
!   ALLOCATE(lon(nlon)); ALLOCATE(lat(nlat)); ALLOCATE(time(ntime))
!   CALL MPP_GET_AXIS_DATA(lon_axis,lon)
!   CALL MPP_GET_AXIS_DATA(lat_axis,lat)
!   CALL MPP_GET_TIMES(unit, time)
!   CALL MPP_GET_ATTS(time_axis, units=time_units)
! 
!   ALLOCATE(chl(nlon,nlat,1))
! 
!   ALLOCATE(x_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn)); x_grid=global_lon_ocn
!   ALLOCATE(y_grid(isg_ocn:ieg_ocn,jsg_ocn:jeg_ocn)); y_grid=global_lat_ocn
! 
!   DO j=jsg_ocn, jeg_ocn
!   DO i=isg_ocn, ieg_ocn
!     IF ( x_grid(i,j) .lt. 60.0 ) x_grid(i,j)=x_grid(i,j) + 360.0
!   END DO
!   END DO
!   min_x = MINVAL(x_grid); max_x = MAXVAL(x_grid)
! 
!   IF ( range_min_lat < assim_start_lat ) range_min_lat = assim_start_lat
!   IF ( range_max_lat > assim_end_lat ) range_max_lat = assim_end_lat
! 
!   cnt = 0
!   cont = .TRUE.
!   MAIN: DO WHILE ( cont )
!     cnt = cnt + 1
!     IF ( cnt .GT. ntime ) THEN
!       cont = .FALSE.
!       CYCLE MAIN
!     END IF
! 
!     data_time = get_cal_time(REAL(time(cnt)), TRIM(time_units), 'gregorian', .TRUE., warn_leapday)
!     IF ( warn_leapday .EQ. 999 ) CYCLE MAIN
! 
!     IF ( data_time >= time_start .AND. data_time <= time_end ) THEN
!       data_in_period = .TRUE.
!     ELSE
!       CYCLE MAIN
!     END IF
! 
!     CALL get_date(data_time, chdate(1), chdate(2), chdate(3), chdate(4), chdate(5), chdate(6))
! 
!     CALL MPP_READ(unit, field_chl, chl, tindex=cnt)
! 
!     OUTER: DO j = 1, nlat
!       IF ( lat(j) < assim_start_lat .OR. lat(j) > assim_end_lat ) CYCLE OUTER
!       IF ( lat(j) < range_min_lat .OR. lat(j) > range_max_lat ) CYCLE OUTER
! 
!     INNER: DO i = 1, nlon
!       IF ( lon(i) .LT. 60.0 ) lon(i) = lon(i) + 360.0  !!set mom6 lon grid
! 
!       IF ( range_min_lon < min_x ) THEN
!         IF ( lon(i) <= max_x .AND. lon(i) >= max_x-ABS(range_min_lon-min_x) ) GOTO 777
!       ELSE IF ( range_max_lon > max_x ) THEN
!         IF ( lon(i) >= min_x .AND. lon(i) <= min_x+ABS(range_max_lon-max_x) ) GOTO 777
!       END IF
!       IF ( lon(i) < range_min_lon .OR. lon(i) > range_max_lon ) CYCLE INNER
! 
! 777   CONTINUE
! 
!       IF ( chl(i,j,1) .LT. 0.0 ) CYCLE INNER !!check missing value
! 
!       num_profiles = num_profiles + 1
!       totprf_num_ocn = num_profiles
!       Profiles(num_profiles)%accepted = .TRUE.
! 
!       IF ( num_profiles > max_profiles ) then
!               print*,'ERROR: num_profiles > max_profiles', num_profiles, max_profiles
!               call error_mesg('oda_core_mod::open_oisst_dataset',&
!                      & 'maximum number of profiles exceeded, increase max_profiles in pdaf_ocn.nml', FATAL)
!       END IF
! 
! !      IF ( first_chl .EQ. .TRUE. ) THEN
!         lon_out(1,1) = (lon(i)-360.0)*DEG_TO_RAD
!         lat_out(1,1) = lat(j)*DEG_TO_RAD
!         CALL horiz_interp_bilinear_new (Interp, (x_grid-360.0)*DEG_TO_RAD, y_grid*DEG_TO_RAD,&
!                          & lon_out, lat_out, new_search=.true., no_crash_when_not_found=.true.)
! 
!         IF ( Interp%i_lon(1,1,1) == -999. .OR. Interp%j_lat(1,1,1) == -999. ) THEN
!           bad_point = bad_point + 1
!           Profiles(num_profiles)%accepted = .false.
!         END IF
!         IF ( Interp%wti(1,1,2) < 1.0 ) THEN
!           i0 = Interp%i_lon(1,1,1)
!         ELSE
!           i0 = Interp%i_lon(1,1,2)
!         END IF
!         IF ( Interp%wtj(1,1,2) < 1.0 ) THEN
!           j0 = Interp%j_lat(1,1,1)
!         ELSE
!           j0 = Interp%j_lat(1,1,2)
!         END IF
!         IF ( i0 > ieg_ocn .or. j0 > jeg_ocn ) THEN
!           WRITE (UNIT=emsg_local, FMT='("i0 = ",I6,", j0 = ",I6)') mpp_pe(), i0, j0  
!           CALL error_mesg('oda_core_mod::open_profile_dataset',&
!                         & 'For tripolar grids, either i0 > ieg or j0 > jeg', FATAL)
!         END IF
!         IF ( Interp%wti(1,1,2) < 1.0 ) THEN
!           Profiles(num_profiles)%i_index =Interp%i_lon(1,1,1) + Interp%wti(1,1,2)
!         ELSE
!           Profiles(num_profiles)%i_index =Interp%i_lon(1,1,2)
!         END IF
!         IF (Interp%wtj(1,1,2) < 1.0) THEN
!           Profiles(num_profiles)%j_index =Interp%j_lat(1,1,1) + Interp%wtj(1,1,2)
!         ELSE
!           Profiles(num_profiles)%j_index =Interp%j_lat(1,1,2)
!         END IF
!         IF ( Profiles(num_profiles)%i_index < 1.0 ) THEN
!           Profiles(num_profiles)%i_index = 1.0
!         END IF
!         IF ( Profiles(num_profiles)%j_index < 1.0 ) THEN
!           Profiles(num_profiles)%j_index = 1.0
!         END IF
!         IF ( Profiles(num_profiles)%j_index > REAL(jeg_ocn) ) THEN
!           Profiles(num_profiles)%j_index = REAL(jeg_ocn)
!         END IF
! 
!         i1 = i0 + 1
!         j1 = j0 + 1
!         IF ( j0 .eq. jeg_ocn ) THEN
!           j1 = jeg_ocn
!         END IF
!   
!         IF ( Profiles(num_profiles)%accepted ) THEN
!           IF ( i0 /= ieg_ocn .and. j0 /= jeg_ocn ) THEN
!             IF (global_mask_ocn(i0,j0) == 0.0 .OR.&
!               & global_mask_ocn(i0+1,j0) == 0.0 .OR.&
!               & global_mask_ocn(i0,j0+1) == 0.0 .OR.&
!               & global_mask_ocn(i0+1,j0+1) == 0.0 ) THEN
!                 Profiles(num_profiles)%accepted = .false.
!             END IF
!           ELSE IF ( i0 == ieg_ocn .and. j0 /= jeg_ocn ) THEN
!             IF (global_mask_ocn(i0,j0) == 0.0 .OR.&
!               & global_mask_ocn(1,j0) == 0.0 .OR.&
!               & global_mask_ocn(i0,j0+1) == 0.0 .OR.&
!               & global_mask_ocn(1,j0+1) == 0.0 ) THEN
!                 Profiles(num_profiles)%accepted = .false.
!             END IF
!           ELSE IF ( i0 /= ieg_ocn .and. j0 == jeg_ocn ) THEN
!             IF ( global_mask_ocn(i0,j0) == 0.0 .OR. global_mask_ocn(i0+1,j0) == 0.0 ) THEN
!               Profiles(num_profiles)%accepted = .false.
!             END IF
!           ELSE
!             IF ( global_mask_ocn(i0,j0) == 0.0 ) THEN
!               Profiles(num_profiles)%accepted = .false.
!             END IF
!           END IF
!         END IF
! 
!         IF ( Profiles(num_profiles)%accepted ) THEN
!           ALLOCATE(Profiles(num_profiles)%data(1))
!           ALLOCATE(Profiles(num_profiles)%flag(1))
!           ALLOCATE(Profiles(num_profiles)%depth(1))
!           Profiles(num_profiles)%variable = var_id
!           Profiles(num_profiles)%levels = 1
!           Profiles(num_profiles)%lat = lat(j)
!           Profiles(num_profiles)%lon = lon(i)
!           Profiles(num_profiles)%data(1) = chl(i,j,1)
!           Profiles(num_profiles)%depth(1) = 0.0
!           Profiles(num_profiles)%flag(1) = .TRUE.
!           ALLOCATE(Profiles(num_profiles)%k_index(dim_ens_ocn, 4, Profiles(num_profiles)%levels))
!           Profiles(num_profiles)%k_index(:,:,:) = 1.0
! 
!           totdata_num_ocn = totdata_num_ocn + 1
!         ELSE
!           ALLOCATE(Profiles(num_profiles)%flag(1))
!           Profiles(num_profiles)%flag(1) = .FALSE.
!         END IF
! 
! !      ELSE !IF ( first_chl .EQ. .FALSE. ) THEN
! !        IF ( save_chl(num_profiles)%accepted ) THEN
! !          Profiles(num_profiles)%accepted = .TRUE.
! !          ALLOCATE(Profiles(num_profiles)%data(1))
! !          ALLOCATE(Profiles(num_profiles)%flag(1))
! !          ALLOCATE(Profiles(num_profiles)%depth(1))
! !          Profiles(num_profiles)%variable = var_id
! !          Profiles(num_profiles)%levels = 1
! !          Profiles(num_profiles)%lat = save_chl(num_profiles)%lat
! !          Profiles(num_profiles)%lon = save_chl(num_profiles)%lon
! !          Profiles(num_profiles)%data(1) = chl(i,j,1)
! !          Profiles(num_profiles)%depth(1) = 0.0
! !          Profiles(num_profiles)%flag(1) = .TRUE.
! !          ALLOCATE(Profiles(num_profiles)%k_index(dim_ens_ocn, 4, Profiles(num_profiles)%levels))
! !          Profiles(num_profiles)%k_index(:,:,:) = 1.0
! !          Profiles(num_profiles)%i_index = save_chl(num_profiles)%i_index
! !          Profiles(num_profiles)%j_index = save_chl(num_profiles)%j_index
! !
! !          if ( Profiles(num_profiles)%i_index .lt. 0.0 .or. Profiles(num_profiles)%i_index .gt. 750.0 ) then
! !            print*,'hcjung.. ij2',Profiles(num_profiles)%i_index, Profiles(num_profiles)%j_index, num_profiles
! !            print*,'hcjung.. ij2', lon(i), lat(j), chl(i,j,1)
! !            print*,'hcjung.. ij2 st',mype_model_ocn, num_profiles
! !          end if
! !
! !
! !
! !          totdata_num_ocn = totdata_num_ocn + 1
! !        ELSE
! !          ALLOCATE(Profiles(num_profiles)%flag(1))
! !          Profiles(num_profiles)%flag(1) = .FALSE.
! !        END IF
! !      END IF
! 
!     END DO INNER
!     END DO OUTER
! 
! !    if ( mype_model_ocn .eq. 11 ) print*,'hcjung.. tot num_profiles',num_profiles
! 
! !    first_chl = .FALSE.
! 
!   END DO MAIN !MAIN: DO WHILE ( cont )
! 
! !  IF ( first_chl .EQ. .FALSE. .AND. first_save2 .EQ. .TRUE. ) THEN
! !    if ( mype_model_ocn .eq. 11 ) print*,'hcjung.. last',num_profiles
! !    ALLOCATE(save_chl(num_profiles))
! !    save_chl(:)%accepted = .FALSE.
! !    DO i = 1, num_profiles
! !      IF ( Profiles(i)%accepted ) THEN
! !        save_chl(i)%accepted = .TRUE.
! !        ALLOCATE(save_chl(i)%flag(1))
! !        ALLOCATE(save_chl(i)%depth(1))
! !        save_chl(i)%variable = var_id
! !        save_chl(i)%levels = 1
! !        save_chl(i)%lat = Profiles(i)%lat
! !        save_chl(i)%lon = Profiles(i)%lon
! !        save_chl(i)%depth(1) = 0.0
! !        save_chl(i)%flag(1) = Profiles(i)%flag(1)
! !        ALLOCATE(save_chl(i)%k_index(dim_ens_ocn, 4, save_chl(i)%levels))
! !        save_chl(i)%k_index(:,:,:) = 1.0
! !        save_chl(i)%i_index = Profiles(i)%i_index
! !        save_chl(i)%j_index = Profiles(i)%j_index
! !
! !       if ( Profiles(num_profiles)%i_index .lt. 0.0 .or. Profiles(num_profiles)%i_index .gt. 750.0 ) then
! !            print*,'hcjung.. ij3',Profiles(num_profiles)%i_index, Profiles(num_profiles)%j_index, i
! !            print*,'hcjung.. ij3', lon(i), lat(j), chl(i,j,1)
! !          end if
! !
! !       if ( mype_model_ocn .eq. 11 ) print*,'hcjung.. ij4',i, save_chl(i)%i_index, Profiles(i)%i_index
! !       if ( mype_model_ocn .eq. 11 ) print*,'hcjung.. ij4',i, save_chl(i)%j_index, Profiles(i)%j_index
! !
! !      END IF
! !    END DO
! !    first_save2 = .FALSE.
! !  END IF
! 
!   CALL MPP_CLOSE(unit)
!   CALL CLOSE_FILE(unit)
! 
!   DEALLOCATE(axis, fields)
!   DEALLOCATE(lon, lat, time, chl)
!   DEALLOCATE(x_grid, y_grid)
! 
!   END SUBROUTINE OPEN_CHL_DATASET_PDAF
! wjj: masked (2026-10-15), CHL assimilation excluded ===
!====================================================================

end module mod_oda_core_ecda_pdaf
