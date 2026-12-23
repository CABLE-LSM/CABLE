# Set minimum CMake version to latest version on Gadi:
cmake_minimum_required(VERSION 3.24.2)

project(
    CABLE
    LANGUAGES Fortran
)

option(CABLE_MPI "Build the MPI executable" OFF)
option(CABLE_TESTS "Build CABLE tests" OFF)

# Compiler flags are selected regardless of the type of build
set(CABLE_Intel_Fortran_FLAGS -fp-model precise -g)
set(CABLE_Intel_Fortran_FLAGS_DEBUG -O0 -traceback -fpe0)
set(CABLE_Intel_Fortran_FLAGS_RELEASE -O2)
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    add_compile_options(
        ${CABLE_Intel_Fortran_FLAGS}
        "$<$<CONFIG:Release>:${CABLE_Intel_Fortran_FLAGS_RELEASE}>"
        "$<$<CONFIG:Debug>:${CABLE_Intel_Fortran_FLAGS_DEBUG}>"
    )
endif()

set(CABLE_GNU_Fortran_FLAGS -cpp -ffree-form -ffree-line-length-none -g)
set(CABLE_GNU_Fortran_FLAGS_DEBUG -O -pedantic-errors -Wall -W -Wno-maybe-uninitialized -fbacktrace -ffpe-trap=zero,overflow,underflow -finit-real=nan)
set(CABLE_GNU_Fortran_FLAGS_RELEASE -O3 -Wno-aggressive-loop-optimizations)
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    add_compile_options(
        ${CABLE_GNU_Fortran_FLAGS}
        "$<$<CONFIG:Release>:${CABLE_GNU_Fortran_FLAGS_RELEASE}>"
        "$<$<CONFIG:Debug>:${CABLE_GNU_Fortran_FLAGS_DEBUG}>"
    )
endif()

# Embed the output variable catalogue into the executable.
include(cmake/EmbedText.cmake)
cable_embed_text(
    "${CMAKE_CURRENT_SOURCE_DIR}/src/util/output/output_catalogue.yaml"
    cable_output_catalogue_text_mod
    "${CMAKE_CURRENT_BINARY_DIR}/generated/cable_output_catalogue_text.F90"
)

# Set the module directory to assist Spack
set(CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/include")

# The library build is minimal: no MPI, no PIO, no NetCDF and no tests
if(CABLE_LIBRARY)

    if(CABLE_MPI OR CABLE_TESTS)
        message(WARNING "CABLE_LIBRARY build: ignoring CABLE_MPI and CABLE_TESTS")
    endif()

    # Set the core sources
    set(SOURCES
        src/offline/cable_iovars.F90
        src/science/albedo/cbl_albedo.F90
        src/science/albedo/cbl_snow_albedo.F90
        src/science/albedo/cbl_soilColour_albedo.F90
        src/science/canopy/cable_canopy.F90
        src/science/canopy/cbl_dryLeaf.F90
        src/science/canopy/cbl_friction_vel.F90
        src/science/canopy/cbl_fwsoil.F90
        src/science/canopy/cbl_init_wetfac_mod.F90
        src/science/canopy/cbl_latent_heat.F90
        src/science/canopy/cbl_photosynthesis.F90
        src/science/canopy/cbl_pot_evap_snow.F90
        src/science/canopy/cbl_qsat.F90
        src/science/canopy/cbl_SurfaceWetness.F90
        src/science/canopy/cbl_wetleaf.F90
        src/science/canopy/cbl_within_canopy.F90
        src/science/canopy/cbl_zetar.F90
        src/science/casa-cnp/bgcdriver.F90
        src/science/casa-cnp/biogeochem_casa.F90
        src/science/casa-cnp/casa_cnp.F90
        src/science/casa-cnp/casa_feedback.F90
        src/science/casa-cnp/casa_inout.F90
        src/science/casa-cnp/casa_param.F90
        src/science/casa-cnp/casa_rplant.F90
        src/science/casa-cnp/casa_sumcflux.F90
        src/science/misc/cable_air.F90
        src/science/misc/cable_carbon.F90
        src/science/misc/cable_climate.F90
        src/science/pop/pop_constants.F90
        src/science/pop/pop_def.F90
        src/science/pop/pop_types.F90
        src/science/radiation/cbl_init_radiation.F90
        src/science/radiation/cbl_radiation.F90
        src/science/radiation/cbl_rhoch.F90
        src/science/radiation/cbl_sinbet.F90
        src/science/radiation/cbl_spitter.F90
        src/science/roughness/cable_roughness.F90
        src/science/roughness/roughnessHGT_effLAI_cbl.F90
        src/science/soilsnow/cbl_conductivity.F90
        src/science/soilsnow/cbl_GW.F90
        src/science/soilsnow/cbl_hyd_redistrib.F90
        src/science/soilsnow/cbl_Oldconductivity.F90
        src/science/soilsnow/cbl_remove_trans.F90
        src/science/soilsnow/cbl_smoisturev.F90
        src/science/soilsnow/cbl_snowAccum.F90
        src/science/soilsnow/cbl_snow_aging.F90
        src/science/soilsnow/cbl_snowCheck.F90
        src/science/soilsnow/cbl_snowDensity.F90
        src/science/soilsnow/cbl_snowl_adjust.F90
        src/science/soilsnow/cbl_snowMelt.F90
        src/science/soilsnow/cbl_soilfreeze.F90
        src/science/soilsnow/cbl_soilsnow_data.F90
        src/science/soilsnow/cbl_soilsnow_init_special.F90
        src/science/soilsnow/cbl_soilsnow_main.F90
        src/science/soilsnow/cbl_stempv.F90
        src/science/soilsnow/cbl_surfbv.F90
        src/science/soilsnow/cbl_thermal.F90
        src/science/soilsnow/cbl_trimb.F90
        src/science/landuse/landuse3.F90
        src/science/landuse/landuse_constant.F90
        src/params/cable_phys_constants_mod.F90
        src/params/grid_constants_cbl.F90
        src/params/cable_photo_constants_mod.F90
        src/params/cable_other_constants_mod.F90
        src/params/cable_maths_constants_mod.F90
        src/util/cable_runtime_opts_mod.F90
        src/util/cable_common.F90
        src/util/cable_climate_type_mod.F90
        src/util/masks_cbl.F90

        # These files should in theory be included in the base library
        # build, but the AM3 versions had diverged fairly significantly
        # from these. The AM3 versions should be brought in sync with
        # the offline versions sooner rather than later.
        #src/science/casa-cnp/casa_dimension.F90
        #src/science/casa-cnp/casa_phenology.F90
        #src/science/casa-cnp/casa_readbiome.F90
        #src/science/casa-cnp/casa_variable.F90
    )

    if(CABLE_LIBRARY_TARGET STREQUAL "access-esm1.6")
        list(APPEND SOURCES
            src/coupled/esm/cable_surface_types.F90
            src/coupled/esm/cable_define_types.F90
            src/coupled/esm/cable_soil_params_mod.F90
            src/coupled/esm/cable_pft_params_mod.F90
            src/coupled/esm/casa_landuse.F90
            src/coupled/esm/LAI_canopy_height_cbl.F90
            src/coupled/shared/cable_canopy_type_mod.F90
            src/coupled/shared/cable_soilsnow_type_mod.F90
            src/coupled/shared/cable_soil_type_mod.F90
            src/coupled/shared/cable_veg_type_mod.F90
            # These had to be removed from the generic library section,
            # as AM3 provides a different definition for them
            src/science/casa-cnp/casa_dimension.F90
            src/science/casa-cnp/casa_phenology.F90
            src/science/casa-cnp/casa_readbiome.F90
            src/science/casa-cnp/casa_variable.F90
        )
        if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
            add_compile_options(-r8 -i8)
        elseif(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
            add_compile_options(-fdefault-real-8 -fdefault-integer-8 -fdefault-double-8)
        else()
            message(STATUS "Cannot compile library with unknown compiler")
        endif()
    elseif(CABLE_LIBRARY_TARGET STREQUAL "access3")
        list(APPEND SOURCES
            src/coupled/AM3/cable/types/air_type_cbl.F90
            src/coupled/AM3/cable/types/balances_type_cbl.F90
            src/coupled/AM3/cable/types/bgc_pool_type.F90
            src/coupled/AM3/cable/types/cable_define_types.F90
            src/coupled/AM3/cable/types/cbl_canopy_type.F90
            src/coupled/AM3/cable/types/cbl_cbm_mod.F90
            src/coupled/AM3/cable/types/climate_type.F90
            src/coupled/AM3/cable/types/met_type_cbl.F90
            src/coupled/AM3/cable/types/radiation_type.F90
            src/coupled/AM3/cable/types/roughness_type.F90
            src/coupled/AM3/cable/types/soil_type_cbl.F90
            src/coupled/AM3/cable/types/ssnow_type.F90
            src/coupled/AM3/cable/types/sum_flux_type.F90
            src/coupled/AM3/cable/types/veg_type.F90
            src/coupled/AM3/casa/types/casa_balance_type.F90
            src/coupled/AM3/casa/types/casa_biome_type.F90
            src/coupled/AM3/casa/types/casa_files_type.F90
            src/coupled/AM3/casa/types/casa_flux_type.F90
            src/coupled/AM3/casa/types/casa_met_type.F90
            src/coupled/AM3/casa/types/casa_phenology_type.F90
            src/coupled/AM3/casa/types/casa_pool_type.F90
            src/coupled/AM3/casa/types/sum_casa_flux_type.F90
            src/coupled/AM3/casa/types/sum_casa_pool_type.F90
            src/coupled/AM3/casa/types/casa_variable.F90
            src/coupled/AM3/casa/types/phen_variable.F90
            src/coupled/AM3/casa/types/casa_dimension.F90
            src/coupled/AM3/casa/types/casa_inout.F90
            src/coupled/AM3/casa/types/casa_readbiome.F90
            src/offline/cable_surface_types.F90
            src/coupled/AM3/cable/landuse/casa_ESM15landuse.F90
        )
        if (CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
            add_compile_options(-r8 -i8)
        elseif(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
            add_compile_options(-fdefault-real-8 -fdefault-integer-8 -fdefault-double-8)
        else()
            message(STATUS "Cannot compile library with unknown compiler")
        endif()
    else()
        message(STATUS "Specified library application does not exist")
    endif()
    # Can conditionally include files for other shared apps here
    # e.g. IF (CABLE_LIBRARY_TARGET STREQUAL "AM3")

    add_library(cable STATIC ${SOURCES})
    target_compile_definitions(cable PRIVATE UM_CBL)

    target_include_directories(cable PUBLIC "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")

    message(STATUS "Build the library")
    install(TARGETS cable
      EXPORT CABLEFortranTargets
      LIBRARY DESTINATION lib
      INCLUDES DESTINATION include)

    install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/ TYPE INCLUDE)

else()

    # third party libs
    if(CABLE_MPI)
        find_package(MPI REQUIRED COMPONENTS Fortran)
        # PIO is an extension of the MPI build, and is used if it can be found
        find_package(PIO COMPONENTS Fortran QUIET)
        if(TARGET PIO::PIO_Fortran)
            message(STATUS "Found PIO_Fortran: ${PIO_DIR}")
        else()
            message(STATUS "PIO_Fortran not found: building without PIO support")
        endif()
    endif()

    # yaFyaml (YAML parser) for the output configuration file. Use an installed copy
    # if one can be found, otherwise fetch pinned versions of it and its
    # dependencies (gFTL, gFTL-shared; building gFTL-shared needs m4).
    find_package(YAFYAML QUIET)
    if(NOT TARGET YAFYAML::yafyaml)
        message(STATUS "yaFyaml not found, fetching it with FetchContent")
        include(FetchContent)
        # The fetched projects would otherwise build their own test suites (which
        # need extra tools), so switch testing off while they are added and put the
        # user's choice back afterwards. SKIP_OPENMP stops yaFyaml looking for OpenMP.
        set(_cable_saved_build_testing ${BUILD_TESTING})
        set(BUILD_TESTING OFF)
        set(SKIP_OPENMP YES)
        FetchContent_Declare(gftl
            GIT_REPOSITORY https://github.com/Goddard-Fortran-Ecosystem/gFTL.git
            GIT_TAG v1.17.0
        )
        FetchContent_Declare(gftl-shared
            GIT_REPOSITORY https://github.com/Goddard-Fortran-Ecosystem/gFTL-shared.git
            GIT_TAG v1.12.0
        )
        FetchContent_Declare(yafyaml
            GIT_REPOSITORY https://github.com/Goddard-Fortran-Ecosystem/yaFyaml.git
            GIT_TAG v1.6.0
        )
        # Order matters: yaFyaml needs gFTL-shared, which needs gFTL. Making them
        # available defines the YAFYAML::yafyaml target used below.
        FetchContent_MakeAvailable(gftl gftl-shared yafyaml)
        set(BUILD_TESTING ${_cable_saved_build_testing})
    endif()

    if(CABLE_TESTS)
        if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel" AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "2024.0")
            message(WARNING "Intel Fortran 2024.0 or higher is recommended for building tests.")
        elseif(CMAKE_Fortran_COMPILER_ID MATCHES "GNU" AND CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "14.1")
            message(WARNING "GNU Fortran 14.1 or higher is recommended for building tests.")
        endif()
        enable_testing()
        option(FORTUNO_WITH_MPI "Fortuno: whether to build the MPI interface" ${CABLE_MPI})
        if(CABLE_MPI)
            set(fortuno_libs Fortuno::fortuno_mpi)
        else()
            set(fortuno_libs Fortuno::fortuno_serial)
        endif ()
        include(FetchContent)
        # Use a locally installed Fortuno if one can be found, otherwise clone it
        FetchContent_Declare(Fortuno
            GIT_REPOSITORY https://github.com/fortuno-repos/fortuno
            GIT_TAG eb61214fd76d6235a3072b6f8ed83d0380c2f266
            FIND_PACKAGE_ARGS NAMES Fortuno
        )
        FetchContent_MakeAvailable(Fortuno)
    endif()

    find_package(PkgConfig REQUIRED)
    pkg_check_modules(NETCDF REQUIRED IMPORTED_TARGET "netcdf-fortran")

    add_library(
        cable_common
        STATIC
        src/science/albedo/cbl_albedo.F90
        src/science/albedo/cbl_snow_albedo.F90
        src/science/albedo/cbl_soilColour_albedo.F90
        src/science/canopy/cable_canopy.F90
        src/science/canopy/cbl_dryLeaf.F90
        src/science/canopy/cbl_friction_vel.F90
        src/science/canopy/cbl_fwsoil.F90
        src/science/canopy/cbl_init_wetfac_mod.F90
        src/science/canopy/cbl_latent_heat.F90
        src/science/canopy/cbl_photosynthesis.F90
        src/science/canopy/cbl_pot_evap_snow.F90
        src/science/canopy/cbl_qsat.F90
        src/science/canopy/cbl_SurfaceWetness.F90
        src/science/canopy/cbl_wetleaf.F90
        src/science/canopy/cbl_within_canopy.F90
        src/science/canopy/cbl_zetar.F90
        src/science/casa-cnp/bgcdriver.F90
        src/science/casa-cnp/biogeochem_casa.F90
        src/science/casa-cnp/casa_cnp.F90
        src/science/casa-cnp/casa_dimension.F90
        src/science/casa-cnp/casa_feedback.F90
        src/science/casa-cnp/casa_inout.F90
        src/science/casa-cnp/casa_param.F90
        src/science/casa-cnp/casa_phenology.F90
        src/science/casa-cnp/casa_readbiome.F90
        src/science/casa-cnp/casa_rplant.F90
        src/science/casa-cnp/casa_sumcflux.F90
        src/science/casa-cnp/casa_variable.F90
        src/science/gw_hydro/cable_gw_hydro.F90
        src/science/gw_hydro/cable_psm.F90
        src/science/landuse/landuse3.F90
        src/science/landuse/landuse_constant.F90
        src/science/misc/cable_air.F90
        src/science/misc/cable_carbon.F90
        src/science/misc/cable_climate.F90
        src/science/pop/pop_constants.F90
        src/science/pop/pop_def.F90
        src/science/pop/POP.F90
        src/science/pop/pop_io.F90
        src/science/pop/POPLUC.F90
        src/science/pop/pop_types.F90
        src/science/radiation/cbl_init_radiation.F90
        src/science/radiation/cbl_radiation.F90
        src/science/radiation/cbl_rhoch.F90
        src/science/radiation/cbl_sinbet.F90
        src/science/radiation/cbl_spitter.F90
        src/science/roughness/cable_roughness.F90
        src/science/roughness/roughnessHGT_effLAI_cbl.F90
        src/science/sli/cable_sli_main.F90
        src/science/sli/cable_sli_numbers.F90
        src/science/sli/cable_sli_roots.F90
        src/science/sli/cable_sli_solve.F90
        src/science/sli/cable_sli_utils.F90
        src/science/soilsnow/cbl_conductivity.F90
        src/science/soilsnow/cbl_GW.F90
        src/science/soilsnow/cbl_hyd_redistrib.F90
        src/science/soilsnow/cbl_Oldconductivity.F90
        src/science/soilsnow/cbl_remove_trans.F90
        src/science/soilsnow/cbl_smoisturev.F90
        src/science/soilsnow/cbl_snowAccum.F90
        src/science/soilsnow/cbl_snow_aging.F90
        src/science/soilsnow/cbl_snowCheck.F90
        src/science/soilsnow/cbl_snowDensity.F90
        src/science/soilsnow/cbl_snowl_adjust.F90
        src/science/soilsnow/cbl_snowMelt.F90
        src/science/soilsnow/cbl_soilfreeze.F90
        src/science/soilsnow/cbl_soilsnow_data.F90
        src/science/soilsnow/cbl_soilsnow_init_special.F90
        src/science/soilsnow/cbl_soilsnow_main.F90
        src/science/soilsnow/cbl_stempv.F90
        src/science/soilsnow/cbl_surfbv.F90
        src/science/soilsnow/cbl_thermal.F90
        src/science/soilsnow/cbl_trimb.F90
        src/params/cable_phys_constants_mod.F90
        src/params/grid_constants_cbl.F90
        src/params/cable_photo_constants_mod.F90
        src/params/cable_other_constants_mod.F90
        src/params/cable_maths_constants_mod.F90
        src/util/error_handler/cable_error_handler_base.F90
        src/util/error_handler/cable_error_handler_mpi.F90
        src/util/error_handler/cable_error_handler.F90
        src/util/cable_runtime_opts_mod.F90
        src/util/cable_common.F90
        src/shared/casa_offline_inout.F90
        src/shared/casa_ncdf.F90
        src/offline/cable_iovars.F90
        src/offline/cable_surface_types.F90
        src/offline/cable_define_types.F90
        src/shared/cable_phenology.F90
        src/shared/cable_LUC_EXPT.F90
        src/offline/CASAONLY_LUC.F90
        src/offline/cable_abort.F90
        src/offline/cable_checks.F90
        src/offline/cable_cru_TRENDY.F90
        src/offline/cable_output_bindings.F90
        src/offline/cable_output_bindings_casa.F90
        src/offline/cable_output_setup.F90
        src/offline/cable_driver_common.F90
        src/offline/cable_initialise.F90
        src/offline/cable_input.F90
        src/offline/cable_metutils.F90
        src/offline/cable_mpi_stub_types.F90
        src/offline/cable_mpi.F90
        src/offline/cable_namelist_input.F90
        src/offline/cable_parameters.F90
        src/offline/cable_pft_params.F90
        src/offline/cable_plume_mip.F90
        src/offline/cable_read.F90
        src/offline/cable_site.F90
        src/offline/cable_serial.F90
        src/offline/cable_soil_params.F90
        src/offline/cable_weathergenerator.F90
        src/offline/casa_cable.F90
        src/offline/cbl_model_driver_offline.F90
        src/offline/landuse_inout.F90
        src/offline/spincasacnp.F90
        src/util/aggregator.F90
        src/util/cable_climate_type_mod.F90
        src/util/masks_cbl.F90
        src/util/cable_array_utils.F90
        src/util/cable_grid_reductions.F90
        src/util/cable_timing.F90
        src/util/netcdf/cable_netcdf_decomp_util.F90
        src/util/netcdf/cable_netcdf.F90
        src/util/netcdf/cable_netcdf_init.F90
        src/util/netcdf/cable_netcdf_stub_types.F90
        src/util/netcdf/nf90/cable_netcdf_nf90.F90
        src/util/output/cable_output_decomp.F90
        src/util/output/cable_output_define.F90
        src/util/output/cable_output_impl.F90
        src/util/output/cable_output_common.F90
        src/util/output/cable_output_reduction_buffers.F90
        src/util/output/cable_output_write.F90
        src/util/output/cable_output.F90
        src/util/yaml/cable_yaml.F90
        src/util/output/cable_output_catalogue.F90
        ${CMAKE_CURRENT_BINARY_DIR}/generated/cable_output_catalogue_text.F90
        src/util/output/cable_output_config.F90
    )

    target_link_libraries(cable_common PRIVATE PkgConfig::NETCDF YAFYAML::yafyaml)

    if(CABLE_MPI)
        target_compile_definitions(cable_common PRIVATE __MPI__)
        target_link_libraries(cable_common PRIVATE MPI::MPI_Fortran)

        # PIO is only available as part of the MPI build
        if(TARGET PIO::PIO_Fortran)
            target_link_libraries(cable_common PRIVATE PIO::PIO_Fortran)
            target_sources(cable_common PRIVATE src/util/netcdf/pio/cable_netcdf_pio.F90)
        else()
            target_sources(cable_common PRIVATE src/util/netcdf/pio/cable_netcdf_pio_stub.F90)
        endif()
    else()
        target_sources(cable_common PRIVATE src/util/netcdf/pio/cable_netcdf_pio_stub.F90)
    endif()

    if(CABLE_MPI)
        add_executable(
            cable-mpi
            src/offline/cable_mpicommon.F90
            src/offline/cable_mpimaster.F90
            src/offline/cable_mpiworker.F90
            src/science/pop/pop_mpi.F90
            src/offline/cable_offline_driver.F90
        )
        target_link_libraries(cable-mpi PRIVATE cable_common MPI::MPI_Fortran)
        install(TARGETS cable-mpi RUNTIME)
    else()
        add_executable(
            cable
            src/offline/cable_mpimaster_stub.F90
            src/offline/cable_mpiworker_stub.F90
            src/offline/cable_offline_driver.F90
        )
        target_link_libraries(cable PRIVATE cable_common)
        install(TARGETS cable RUNTIME)
    endif()

    if (CABLE_TESTS)
        add_executable(
            cable-tests
            tests/fixtures/cable_netcdf_fixtures.F90
            tests/utils/file_utils.F90
            tests/testapp.F90
            tests/test_cable_netcdf.F90
            tests/test_cable_yaml.F90
            tests/test_cable_netcdf_compression.F90
            tests/test_cable_timing.F90
            tests/test_cable_grid_reductions.F90
            tests/test_cable_output_catalogue.F90
            tests/test_cable_output_config.F90
            tests/test_cable_output_streams.F90
            tests/test_cable_output_bindings_pointers.F90
        )
        if(CABLE_MPI)
            target_sources(cable-tests PRIVATE tests/utils/fortuno_interface_mpi.F90)
        else()
            target_sources(cable-tests PRIVATE tests/utils/fortuno_interface_serial.F90)
        endif()
        # PkgConfig::NETCDF is needed directly: the compression tests read files back with the netCDF library.
        target_link_libraries(cable-tests PRIVATE cable_common PkgConfig::NETCDF ${fortuno_libs})
        if(NOT TARGET PIO::PIO_Fortran)
            target_compile_definitions(cable-tests PRIVATE SKIP_PIO_TESTS)
        endif()
        if(CABLE_MPI)
            add_test(NAME cable-tests-serial
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:cable-tests> ~parallel
            )
            set_tests_properties(cable-tests-serial PROPERTIES PROCESSORS 1)
            add_test(NAME cable-tests-parallel
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 4 $<TARGET_FILE:cable-tests> parallel
            )
            set_tests_properties(cable-tests-parallel PROPERTIES PROCESSORS 4)
        else()
            add_test(NAME cable-tests-serial COMMAND $<TARGET_FILE:cable-tests> ~parallel)
        endif()
    endif()
endif()
