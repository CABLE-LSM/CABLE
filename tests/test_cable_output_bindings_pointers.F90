! CSIRO Open Source Software License Agreement (variation of the BSD / MIT License)
! Copyright (c) 2015, Commonwealth Scientific and Industrial Research Organisation
! (CSIRO) ABN 41 687 119 230.

module test_cable_output_bindings_pointers
  !! Tests that the output bindings point at the model's own arrays, and not at temporary copies of them.
  use fortuno_interface_mod, only: test_list_t
  use fortuno_interface_mod, only: test_case
  use fortuno_interface_mod, only: check
  use fortuno_interface_mod, only: global_comm
  use netcdf, only: nf90_open, nf90_close, nf90_inq_varid, nf90_get_var, nf90_noerr, nf90_nowrite
  use file_utils, only: file_delete
  use aggregator_mod, only: aggregator_t
  use aggregator_mod, only: aggregator_int32_1d_t
  use aggregator_mod, only: aggregator_int32_2d_t
  use aggregator_mod, only: aggregator_int32_3d_t
  use aggregator_mod, only: aggregator_real32_1d_t
  use aggregator_mod, only: aggregator_real32_2d_t
  use aggregator_mod, only: aggregator_real32_3d_t
  use cable_def_types_mod, only: met_type
  use cable_def_types_mod, only: canopy_type
  use cable_def_types_mod, only: soil_parameter_type
  use cable_def_types_mod, only: soil_snow_type
  use cable_def_types_mod, only: radiation_type
  use cable_def_types_mod, only: veg_parameter_type
  use cable_def_types_mod, only: balances_type
  use cable_def_types_mod, only: roughness_type
  use cable_def_types_mod, only: bgc_pool_type
  use cable_def_types_mod, only: alloc_cbm_var
  use cable_def_types_mod, only: mland_global
  use cable_common_module, only: gw_parameters_type
  use cable_common_module, only: filename
  use cable_checks_module, only: ranges_type
  use cable_io_vars_module, only: land_type
  use cable_io_vars_module, only: patch_type
  use cable_io_vars_module, only: latitude, longitude
  use cable_io_vars_module, only: timeunits, calendar, time_coord
  use cable_mpi_mod, only: mpi_grp_t
  use cable_netcdf_mod, only: cable_netcdf_mod_init, cable_netcdf_mod_end
  use cable_netcdf_mod, only: CABLE_NETCDF_FLOAT, CABLE_NETCDF_INT
  use cable_output_mod, only: cable_output_binding_t
  use cable_output_mod, only: cable_output_dim_t
  use cable_output_mod, only: cable_output_variable_definition_t
  use cable_output_mod, only: cable_output_get_dimension
  use cable_output_mod, only: cable_output_register_output_variables
  use cable_output_mod, only: cable_output_write_restart
  use cable_output_bindings_mod, only: cable_output_bindings
  implicit none
  private

  public :: cable_output_bindings_pointers_test_list

  !> One element of an array of structures. The unused components hold other values, so that reading the wrong
  !! component is noticed.
  type :: mixed_t
    integer :: unused_before = -99
    real :: real_value = 0.0
    integer :: integer_value = 0
    real :: unused_after = -99.0
  end type mixed_t

  ! The output module keeps pointers to these after the test, so they must outlive it.
  type(mixed_t), allocatable, target, save :: mixed_1d(:), mixed_2d(:, :), mixed_3d(:, :, :)

contains

  function cable_output_bindings_pointers_test_list() result(test_list)
    type(test_list_t) :: test_list

    test_list = test_list_t([ &
      test_case("test_bindings_follow_arrays_of_structures", test_bindings_follow_arrays_of_structures), &
      test_case("test_restart_of_array_of_structures_components", test_restart_of_components) &
    ])
  end function cable_output_bindings_pointers_test_list

  function real_values(aggregator) result(values)
    !! What a 1D real aggregator would sample now, or nothing for any other type.
    class(aggregator_t), intent(in) :: aggregator
    real, allocatable :: values(:)

    allocate(values(0))
    select type (aggregator)
    type is (aggregator_real32_1d_t)
      values = aggregator%source_data
    end select
  end function real_values

  function integer_values(aggregator) result(values)
    !! What a 1D integer aggregator would sample now, or nothing for any other type.
    class(aggregator_t), intent(in) :: aggregator
    integer, allocatable :: values(:)

    allocate(values(0))
    select type (aggregator)
    type is (aggregator_int32_1d_t)
      values = aggregator%source_data
    end select
  end function integer_values

  function same_values(values, expected) result(same)
    !! Whether two lists have the same length and values.
    real, intent(in) :: values(:), expected(:)
    logical :: same

    same = size(values) == size(expected)
    if (same) same = all(values == expected)
  end function same_values

  subroutine test_bindings_follow_arrays_of_structures()
    !! patchfrac and nap are components of arrays of structures, which a compiler may copy when passing them.
    integer, parameter :: tile_count = 4
    type(met_type) :: met
    type(canopy_type) :: canopy
    type(soil_parameter_type) :: soil
    type(soil_snow_type) :: ssnow
    type(radiation_type) :: rad
    type(veg_parameter_type) :: veg
    type(balances_type) :: bal
    type(roughness_type) :: rough
    type(bgc_pool_type) :: bgc
    type(ranges_type) :: ranges
    type(gw_parameters_type) :: gw_params
    type(land_type), pointer :: landpt_global(:)
    type(patch_type), pointer :: patch(:)
    type(cable_output_binding_t), allocatable :: bindings(:)
    integer :: mvtype, mstype, i, patchfrac_index, nap_index

    ! The bindings cover the whole model state, so all of it has to exist.
    call alloc_cbm_var(met, tile_count)
    call alloc_cbm_var(canopy, tile_count)
    call alloc_cbm_var(soil, tile_count)
    call alloc_cbm_var(ssnow, tile_count)
    call alloc_cbm_var(rad, tile_count)
    call alloc_cbm_var(veg, tile_count)
    call alloc_cbm_var(bal, tile_count)
    call alloc_cbm_var(rough, tile_count)
    call alloc_cbm_var(bgc, tile_count)
    mvtype = 17
    mstype = 9

    ! The other components get different values, so that reading the wrong one is noticed.
    allocate(patch(tile_count), landpt_global(tile_count))
    patch(:)%latitude = -99.0
    patch(:)%longitude = -99.0
    patch(:)%frac = [0.1, 0.2, 0.3, 0.4]
    landpt_global(:)%cstart = -99
    landpt_global(:)%cend = -99
    landpt_global(:)%ilat = -99
    landpt_global(:)%ilon = -99
    landpt_global(:)%nap = [1, 2, 3, 4]

    bindings = cable_output_bindings( &
      met, canopy, soil, ssnow, rad, veg, bal, rough, bgc, ranges, gw_params, landpt_global, patch, &
      mvtype, mstype, 1800.0, .false., .false., .false.)

    patchfrac_index = 0
    nap_index = 0
    do i = 1, size(bindings)
      if (bindings(i)%name == "patchfrac") patchfrac_index = i
      if (bindings(i)%name == "nap") nap_index = i
    end do
    call check(patchfrac_index > 0 .and. nap_index > 0, msg="both bindings exist")
    if (patchfrac_index == 0 .or. nap_index == 0) return

    call check(same_values(real_values(bindings(patchfrac_index)%aggregator), [0.1, 0.2, 0.3, 0.4]), msg="patchfrac values")
    call check(same_values(real(integer_values(bindings(nap_index)%aggregator)), [1.0, 2.0, 3.0, 4.0]), msg="nap values")

    ! Land-use change alters the fractions during a run, and the output has to follow.
    patch(2)%frac = 0.7
    landpt_global(3)%nap = 8
    call check(same_values(real_values(bindings(patchfrac_index)%aggregator), [0.1, 0.7, 0.3, 0.4]), msg="patchfrac changes")
    call check(same_values(real(integer_values(bindings(nap_index)%aggregator)), [1.0, 2.0, 8.0, 4.0]), msg="nap changes")
  end subroutine test_bindings_follow_arrays_of_structures

  function restart_definition(name, aggregator, data_shape, var_type) result(definition)
    !! A variable that is only described as far as the restart file needs.
    character(len=*), intent(in) :: name
    class(aggregator_t), intent(in) :: aggregator
    type(cable_output_dim_t), intent(in) :: data_shape(:)
    integer, intent(in) :: var_type
    type(cable_output_variable_definition_t) :: definition

    definition%field_name = name
    definition%restart_name = name
    definition%distributed = .false.
    definition%var_type = var_type
    definition%data_shape = data_shape
    allocate(definition%aggregator, source=aggregator)
  end function restart_definition

  function values_in_file(file_name, variable_name, counts) result(values)
    !! All values of a variable of up to three dimensions, in memory order. Empty if it cannot be read.
    character(len=*), intent(in) :: file_name, variable_name
    integer, intent(in) :: counts(3) !! Size of each dimension, with 1 for those the variable does not have.
    real, allocatable :: values(:)
    real :: block(counts(1), counts(2), counts(3))
    integer :: ncid, varid, status

    allocate(values(0))
    if (nf90_open(file_name, nf90_nowrite, ncid) /= nf90_noerr) return
    status = nf90_inq_varid(ncid, variable_name, varid)
    ! The library uses only as many of the counts as the variable has dimensions.
    if (status == nf90_noerr) status = nf90_get_var(ncid, varid, block, start=[1, 1, 1], count=counts)
    if (status == nf90_noerr) values = reshape(block, [size(block)])
    status = nf90_close(ncid)
  end function values_in_file

  subroutine test_restart_of_components()
    !! Components of 1D, 2D and 3D arrays of structures are sampled and written to a restart file correctly.
    character(len=*), parameter :: file_name = "test_restart_of_components.nc"
    integer, parameter :: land_count = 4
    type(aggregator_real32_1d_t) :: real_1d
    type(aggregator_real32_2d_t) :: real_2d
    type(aggregator_real32_3d_t) :: real_3d
    type(aggregator_int32_1d_t) :: integer_1d
    type(aggregator_int32_2d_t) :: integer_2d
    type(aggregator_int32_3d_t) :: integer_3d
    type(cable_output_dim_t) :: dims(3)
    real, pointer :: saved_latitude(:), saved_longitude(:)
    character(len=len(filename%restart_out)) :: saved_restart_out
    real, allocatable :: expected(:)
    integer :: saved_land_count, sizes(3), i, j, k

    ! Writing a restart file uses these model settings. They are put back at the end.
    saved_latitude => latitude
    saved_longitude => longitude
    saved_restart_out = filename%restart_out
    saved_land_count = mland_global
    allocate(latitude(land_count), longitude(land_count), source=0.0)
    filename%restart_out = file_name
    mland_global = land_count
    timeunits = "seconds since 2000-01-01 00:00:00"
    calendar = "standard"
    time_coord = "LOC"

    ! Number the elements in memory order: 1, 2, 3 and so on.
    dims = [cable_output_get_dimension("land_global"), cable_output_get_dimension("soil"), cable_output_get_dimension("rad")]
    sizes = dims%size()
    if (allocated(mixed_1d)) deallocate(mixed_1d, mixed_2d, mixed_3d)
    allocate(mixed_1d(sizes(1)), mixed_2d(sizes(1), sizes(2)), mixed_3d(sizes(1), sizes(2), sizes(3)))
    do k = 1, sizes(3)
      do j = 1, sizes(2)
        do i = 1, sizes(1)
          mixed_3d(i, j, k)%integer_value = i + sizes(1) * (j - 1 + sizes(2) * (k - 1))
          mixed_3d(i, j, k)%real_value = real(mixed_3d(i, j, k)%integer_value)
        end do
      end do
    end do
    mixed_2d = mixed_3d(:, :, 1)
    mixed_1d = mixed_3d(:, 1, 1)
    expected = [(real(i), i = 1, product(sizes))]

    real_1d%source_data => mixed_1d(:)%real_value
    real_2d%source_data => mixed_2d(:, :)%real_value
    real_3d%source_data => mixed_3d(:, :, :)%real_value
    integer_1d%source_data => mixed_1d(:)%integer_value
    integer_2d%source_data => mixed_2d(:, :)%integer_value
    integer_3d%source_data => mixed_3d(:, :, :)%integer_value

    ! Restart files: the source data is written as it is.
    call cable_netcdf_mod_init(mpi_grp_t(global_comm()))
    call cable_output_register_output_variables([ &
      restart_definition("real_1d", real_1d, dims(1:1), CABLE_NETCDF_FLOAT), &
      restart_definition("real_2d", real_2d, dims(1:2), CABLE_NETCDF_FLOAT), &
      restart_definition("real_3d", real_3d, dims(1:3), CABLE_NETCDF_FLOAT), &
      restart_definition("integer_1d", integer_1d, dims(1:1), CABLE_NETCDF_INT), &
      restart_definition("integer_2d", integer_2d, dims(1:2), CABLE_NETCDF_INT), &
      restart_definition("integer_3d", integer_3d, dims(1:3), CABLE_NETCDF_INT) &
    ])
    call cable_output_write_restart(0.0)
    call cable_netcdf_mod_end()

    associate(count_1d => sizes(1), count_2d => sizes(1) * sizes(2))
      call check(same_values(values_in_file(file_name, "real_1d", [sizes(1), 1, 1]), expected(:count_1d)), msg="1D real")
      call check(same_values(values_in_file(file_name, "integer_1d", [sizes(1), 1, 1]), expected(:count_1d)), msg="1D integer")
      call check(same_values(values_in_file(file_name, "real_2d", [sizes(1:2), 1]), expected(:count_2d)), msg="2D real")
      call check(same_values(values_in_file(file_name, "integer_2d", [sizes(1:2), 1]), expected(:count_2d)), msg="2D integer")
      call check(same_values(values_in_file(file_name, "real_3d", sizes), expected), msg="3D real")
      call check(same_values(values_in_file(file_name, "integer_3d", sizes), expected), msg="3D integer")
    end associate

    ! Normal output: the source data is sampled into the aggregated data.
    call real_1d%init("mean")
    call real_2d%init("mean")
    call real_3d%init("mean")
    call integer_1d%init("instant")
    call integer_2d%init("instant")
    call integer_3d%init("instant")
    call real_1d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call real_2d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call real_3d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call integer_1d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call integer_2d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call integer_3d%accumulate(scale=1.0, div=1.0, offset=0.0)
    call check(all(real_1d%aggregated_data == mixed_1d%real_value), msg="1D real sample")
    call check(all(real_2d%aggregated_data == mixed_2d%real_value), msg="2D real sample")
    call check(all(real_3d%aggregated_data == mixed_3d%real_value), msg="3D real sample")
    call check(all(integer_1d%aggregated_data == mixed_1d%integer_value), msg="1D integer sample")
    call check(all(integer_2d%aggregated_data == mixed_2d%integer_value), msg="2D integer sample")
    call check(all(integer_3d%aggregated_data == mixed_3d%integer_value), msg="3D integer sample")

    call file_delete(file_name)
    deallocate(latitude, longitude)
    latitude => saved_latitude
    longitude => saved_longitude
    filename%restart_out = saved_restart_out
    mland_global = saved_land_count
  end subroutine test_restart_of_components

end module test_cable_output_bindings_pointers
