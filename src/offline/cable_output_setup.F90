! CSIRO Open Source Software License Agreement (variation of the BSD / MIT License)
! Copyright (c) 2015, Commonwealth Scientific and Industrial Research Organisation
! (CSIRO) ABN 41 687 119 230.

module cable_output_setup_mod
  !! Sets up the output files at the start of a run.
  !!
  !! Used by both the serial driver and the MPI master, so that the two cannot
  !! drift apart. Everything needed is passed in as an argument.
  use cable_error_handler_mod, only: cable_abort
  use cable_io_vars_module, only: patch_type, land_type
  use cable_output_mod, only: cable_output_mod_init
  use cable_output_mod, only: cable_output_register_output_variables
  use cable_output_mod, only: cable_output_init_streams
  use cable_output_mod, only: cable_output_write_parameters
  use cable_output_mod, only: cable_output_grid_type
  use cable_output_mod, only: cable_output_binding_t
  use cable_output_mod, only: cable_output_config_t
  use cable_output_mod, only: cable_output_variable_definition_t
  use cable_output_catalogue_mod, only: cable_output_catalogue_definitions
  use cable_output_config_mod, only: cable_output_config_load
  use cable_timing_mod, only: cable_timing_date_string
  use cable_timing_mod, only: seconds_per_day
  implicit none
  private

  public :: cable_output_setup

contains

  subroutine cable_output_setup(bindings, config_file_name, output_grid, met_grid, start_year, start_day_of_year, &
      first_forcing_year, last_forcing_year, time_step_count, leap_years, dels, first_time_step, patch, landpt, log_unit)
    !! Read the output configuration, create the output files and write the parameters.
    type(cable_output_binding_t), intent(in) :: bindings(:)
      !! Where the data of every output variable lives in the model, from all model components.
    character(len=*), intent(in) :: config_file_name !! The YAML output configuration file.
    character(len=*), intent(in) :: output_grid !! The `output%grid` setting.
    character(len=*), intent(in) :: met_grid !! Grid type of the meteorological forcing.
    integer, intent(in) :: start_year !! Year in which the run starts.
    integer, intent(in) :: start_day_of_year !! Day of the year on which the run starts, from 1.
    integer, intent(in) :: first_forcing_year !! The `cable_user%YearStart` setting.
    integer, intent(in) :: last_forcing_year !! The `cable_user%YearEnd` setting.
    integer, intent(in) :: time_step_count !! Number of time steps in the run, or in one year of forcing.
    logical, intent(in) :: leap_years !! Whether leap years have 366 days.
    real, intent(in) :: dels !! Model time step in seconds.
    integer, intent(in) :: first_time_step !! Index of the first time step.
    type(patch_type), intent(in) :: patch(:)
    type(land_type), intent(in) :: landpt(:)
    integer, intent(in) :: log_unit !! Unit of the log file, for remarks about the configuration.
    type(cable_output_variable_definition_t), allocatable :: definitions(:)
    type(cable_output_config_t) :: config
    character(len=10) :: start_date, end_date

    if (len_trim(config_file_name) == 0) then
      call cable_abort("No output configuration file was given. Set filename%output_config " // &
        "in the &cable namelist to a YAML file (see the user guide, Output files).", __FILE__, __LINE__)
    end if

    ! 1. Prepare the output module's shared work areas.
    call cable_output_mod_init()

    ! 2. Describe every output variable: the catalogue says what each one is, and
    !    the bindings say where its data lives in the model.
    definitions = cable_output_catalogue_definitions(bindings)
    call cable_output_register_output_variables(definitions)

    ! 3. Work out the run's first and last dates. They are only used to fill in
    !    {start_date} and {end_date} in names and attributes. The time steps span
    !    the whole run, except when looping over several years of forcing, where
    !    they span one year and the last year is given separately.
    start_date = cable_timing_date_string(start_year, start_day_of_year, 0, leap_years)
    if (last_forcing_year > first_forcing_year) then
      write(end_date, '(i4.4,"-12-31")') last_forcing_year
    else
      end_date = cable_timing_date_string(start_year, start_day_of_year, &
        max(nint(time_step_count * dels / real(seconds_per_day)) - 1, 0), leap_years)
    end if

    ! 4. Read the output configuration file, which says which variables are
    !    written, to which files, how often and how they are averaged. It is
    !    checked as a whole, and any problem stops the run here with a full list.
    !    Remarks that are not problems go to the log.
    config = cable_output_config_load(trim(config_file_name), definitions, start_date, end_date)
    if (len(config%notes) > 0) then
      write(log_unit, '(a)') "Output configuration file " // trim(config_file_name) // ":" // config%notes
    end if

    ! 5. Create the output files. The grid type says whether they use the
    !    compressed land-point layout or a lat/lon grid. Parameters (values that
    !    do not change in time) are then written once.
    call cable_output_init_streams(config, cable_output_grid_type(output_grid, met_grid), dels)
    call cable_output_write_parameters(first_time_step, patch, landpt)
  end subroutine cable_output_setup

end module cable_output_setup_mod
