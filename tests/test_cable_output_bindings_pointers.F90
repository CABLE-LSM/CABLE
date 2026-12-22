! CSIRO Open Source Software License Agreement (variation of the BSD / MIT License)
! Copyright (c) 2015, Commonwealth Scientific and Industrial Research Organisation
! (CSIRO) ABN 41 687 119 230.

module test_cable_output_bindings_pointers
  !! Tests that the output bindings point at the model's own arrays, and not at temporary copies of them.
  use fortuno_interface_mod, only: test_list_t
  use fortuno_interface_mod, only: test_case
  use fortuno_interface_mod, only: check
  use aggregator_mod, only: aggregator_t
  use aggregator_mod, only: aggregator_int32_1d_t
  use aggregator_mod, only: aggregator_real32_1d_t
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
  use cable_common_module, only: gw_parameters_type
  use cable_checks_module, only: ranges_type
  use cable_io_vars_module, only: land_type
  use cable_io_vars_module, only: patch_type
  use cable_output_mod, only: cable_output_binding_t
  use cable_output_bindings_mod, only: cable_output_bindings
  implicit none
  private

  public :: cable_output_bindings_pointers_test_list

contains

  function cable_output_bindings_pointers_test_list() result(test_list)
    type(test_list_t) :: test_list

    test_list = test_list_t([ &
      test_case("test_bindings_follow_arrays_of_structures", test_bindings_follow_arrays_of_structures) &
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

end module test_cable_output_bindings_pointers
