! CSIRO Open Source Software License Agreement (variation of the BSD / MIT License)
! Copyright (c) 2015, Commonwealth Scientific and Industrial Research Organisation
! (CSIRO) ABN 41 687 119 230.

submodule (cable_output_mod:cable_output_common_smod) cable_output_define_smod
  !* Implementation of procedures for defining netCDF files for CABLE output
  ! streams.

  use cable_common_module, only: filename
  use cable_def_types_mod, only: mp_global
  use cable_def_types_mod, only: mland_global
  use cable_io_vars_module, only: xdimsize
  use cable_io_vars_module, only: ydimsize
  use cable_io_vars_module, only: max_vegpatches
  use cable_io_vars_module, only: timeunits
  use cable_io_vars_module, only: time_coord
  use cable_io_vars_module, only: calendar
  use cable_netcdf_mod, only: CABLE_NETCDF_UNLIMITED
  use cable_netcdf_mod, only: CABLE_NETCDF_INT
  use cable_netcdf_mod, only: CABLE_NETCDF_FLOAT
  use cable_netcdf_mod, only: CABLE_NETCDF_DOUBLE

  implicit none

contains

  integer function netcdf_var_type(output_variable, use_native_type)
    !* Infers the appropriate netCDF variable type for a given output variable.
    type(cable_output_variable_t), intent(in) :: output_variable
      !! The output variable for which to infer the netCDF variable type.
    logical, intent(in), optional :: use_native_type
      !* Whether to use the native variable type of the output variable. Set to
      ! `.false.` by default.
    logical :: native_type

    native_type = .false.
    if (present(use_native_type)) native_type = use_native_type

    if (.not. native_type .and. output_variable%var_type /= CABLE_OUTPUT_VAR_TYPE_UNDEFINED) then
      netcdf_var_type = output_variable%var_type
      return
    end if

    select case (output_variable%aggregator%type())
    case ("int32")
      netcdf_var_type = CABLE_NETCDF_INT
    case ("real32")
      netcdf_var_type = CABLE_NETCDF_FLOAT
    case ("real64")
      netcdf_var_type = CABLE_NETCDF_DOUBLE
    case default
      call cable_abort("Unable to infer variable type for variable " // trim(output_variable%field_name), __FILE__, __LINE__)
    end select

  end function

  function infer_netcdf_dimensions(output_stream, output_variable, time_axis) result(netcdf_dimensions)
    !* Infers the appropriate netCDF dimensions for a given output variable
    ! based on its data shape and the grid type of the output stream.
    type(cable_output_stream_t), intent(in) :: output_stream
      !! The output stream for which to infer the netCDF dimensions.
    type(cable_output_variable_t), intent(in) :: output_variable
      !! The output variable for which to infer the netCDF dimensions.
    logical, intent(in), optional :: time_axis
      !* Whether to include the time axis as a dimension. By default, the time
      ! axis will not be included.

    type(cable_output_dim_t), allocatable :: netcdf_dimensions(:)
    integer :: i

    allocate(netcdf_dimensions(0))
    if (allocated(output_variable%data_shape)) then
      netcdf_dimensions = [( &
        native_to_netcdf_dimensions( &
          native_dimension=output_variable%data_shape(i), &
          grid_type=output_stream%grid_type, &
          reduction_method=output_variable%reduction_method &
        ), &
        i = 1, size(output_variable%data_shape) &
      )]
    end if

    if (present(time_axis)) then; if (time_axis) then
        netcdf_dimensions = [netcdf_dimensions, cable_output_dim_t("time", CABLE_NETCDF_UNLIMITED)]
    end if; end if

  end function infer_netcdf_dimensions

  subroutine set_global_attributes(output_stream)
    !! Sets the global attributes for a given output stream.
    type(cable_output_stream_t), intent(inout) :: output_stream
      !! The output stream for which to set the global attributes.
    character(32) :: todaydate, nowtime
    integer :: i

    if (allocated(output_stream%metadata)) then
      do i = 1, size(output_stream%metadata)
        call output_stream%output_file%put_att( &
          att_name=output_stream%metadata(i)%name, &
          att_value=output_stream%metadata(i)%value &
        )
      end do
    end if

    call date_and_time(todaydate, nowtime)
    todaydate = todaydate(1:4) // "/" // todaydate(5:6) // "/" // todaydate(7:8)
    nowtime = nowtime(1:2) // ":" // nowtime(3:4) // ":" // nowtime(5:6)
    call output_stream%output_file%put_att("Production", trim(todaydate) // " at " // trim(nowtime))
    call output_stream%output_file%put_att("Source", "CABLE LSM output file")
    call output_stream%output_file%put_att("CABLE_input_file", trim(filename%met))

    select case (trim(output_stream%sampling_frequency))
    case ("timestep")
      call output_stream%output_file%put_att("Output_averaging", "all timesteps recorded")
    case ("3hrly")
      call output_stream%output_file%put_att("Output_averaging", "3-hourly")
    case ("daily")
      call output_stream%output_file%put_att("Output_averaging", "daily")
    case ("monthly")
      call output_stream%output_file%put_att("Output_averaging", "monthly")
    case ("yearly")
      call output_stream%output_file%put_att("Output_averaging", "yearly")
    case default
      call cable_abort("Invalid sampling frequency '" // trim(output_stream%sampling_frequency) // "'", __FILE__, __LINE__)
    end select

  end subroutine set_global_attributes

  module subroutine cable_output_define_stream(output_stream, restart)
    !* Defines all variables, dimensions and attributes for a given output
    ! stream.
    type(cable_output_stream_t), intent(inout) :: output_stream !! The output stream to define.
    logical, intent(in), optional :: restart !! Whether this is a restart stream definition.
    type(cable_output_variable_t), allocatable :: all_output_variables(:)
    type(cable_output_dim_t), allocatable :: required_dimensions(:), netcdf_dimensions(:)
    logical :: restart_local
    integer :: i, j
    character(CABLE_OUTPUT_CONFIG_LENGTH) :: variable_name

    restart_local = .false.
    if (present(restart)) restart_local = restart

    all_output_variables = [ &
      output_stream%coordinate_variables, &
      output_stream%output_variables &
    ]

    do i = 1, size(all_output_variables)
      associate(output_var => all_output_variables(i))
        if (.not. allocated(output_var%data_shape)) cycle
        netcdf_dimensions = infer_netcdf_dimensions( &
          output_stream, &
          output_var, &
          time_axis=(.not. (restart_local .or. output_var%parameter)) &
        )
        if (.not. allocated(required_dimensions)) then
          required_dimensions = netcdf_dimensions
        else
          required_dimensions = [ &
            required_dimensions, &
            pack(netcdf_dimensions, [( &
              all(netcdf_dimensions(j)%name() /= required_dimensions(:)%name()), &
              j = 1, &
              size(netcdf_dimensions) &
            )]) &
          ]
        end if
      end associate
    end do

    do i = 1, size(required_dimensions)
      if (required_dimensions(i)%name() == "time") cycle
      call output_stream%output_file%def_dims([required_dimensions(i)%name()], [required_dimensions(i)%size()])
    end do

    if (output_stream%grid_type == "restart") then
      call output_stream%output_file%def_dims(["time"], [1])
    else
      call output_stream%output_file%def_dims(["time"], [CABLE_NETCDF_UNLIMITED])
    end if

    call output_stream%output_file%def_var("time", CABLE_NETCDF_DOUBLE, ["time"])
    call output_stream%output_file%put_att("time", "units", timeunits)
    call output_stream%output_file%put_att("time", "coordinate", time_coord)
    call output_stream%output_file%put_att("time", "calendar", calendar)

    do i = 1, size(output_stream%coordinate_variables)
      associate(coord_var => output_stream%coordinate_variables(i))
        variable_name = coord_var%get_netcdf_name()
        netcdf_dimensions = infer_netcdf_dimensions(output_stream, coord_var)
        call output_stream%output_file%def_var( &
          var_name=variable_name, &
          dim_names=netcdf_dimensions(:)%name(), &
          type=netcdf_var_type(coord_var) &
        )
        if (allocated(coord_var%metadata)) then
          do j = 1, size(coord_var%metadata)
            call output_stream%output_file%put_att(variable_name, coord_var%metadata(j)%name, coord_var%metadata(j)%value)
          end do
        end if
      end associate
    end do

    do i = 1, size(output_stream%output_variables)
      associate(output_var => output_stream%output_variables(i))
        variable_name = output_var%get_netcdf_name()
        if (restart_local) variable_name = output_var%field_name
        netcdf_dimensions = infer_netcdf_dimensions( &
          output_stream, &
          output_var, &
          time_axis=(.not. (restart_local .or. output_var%parameter)) &
        )
        call output_stream%output_file%def_var( &
          var_name=variable_name, &
          dim_names=netcdf_dimensions(:)%name(), &
          type=netcdf_var_type(output_var, use_native_type=restart_local), &
          ! Compression settings belong to the file (its stream), and are applied
          ! to each output variable. Coordinates and time are small, so they are
          ! left uncompressed.
          shuffle=output_stream%shuffle, &
          deflate_level=output_stream%compression_level &
        )
        if (allocated(output_var%metadata)) then
          do j = 1, size(output_var%metadata)
            call output_stream%output_file%put_att(variable_name, output_var%metadata(j)%name, output_var%metadata(j)%value)
          end do
        end if
        select case (netcdf_var_type(output_var, use_native_type=restart_local))
        case (CABLE_NETCDF_INT)
          call output_stream%output_file%put_att(variable_name, "_FillValue", CABLE_OUTPUT_FILL_VALUE_INT32)
          call output_stream%output_file%put_att(variable_name, "missing_value", CABLE_OUTPUT_FILL_VALUE_INT32)
        case (CABLE_NETCDF_FLOAT)
          call output_stream%output_file%put_att(variable_name, "_FillValue", CABLE_OUTPUT_FILL_VALUE_REAL32)
          call output_stream%output_file%put_att(variable_name, "missing_value", CABLE_OUTPUT_FILL_VALUE_REAL32)
        case (CABLE_NETCDF_DOUBLE)
          call output_stream%output_file%put_att(variable_name, "_FillValue", CABLE_OUTPUT_FILL_VALUE_REAL64)
          call output_stream%output_file%put_att(variable_name, "missing_value", CABLE_OUTPUT_FILL_VALUE_REAL64)
        end select
      end associate
    end do

    if (.not. restart_local) call set_global_attributes(output_stream)

  end subroutine cable_output_define_stream

end submodule cable_output_define_smod
