# Output files

CABLE writes its output according to a **YAML output configuration file**, named in the `&cable` namelist by `filename%output_config`. The file describes *streams* (an output file with a write frequency) and the *variables* sent to them. Each variable can be averaged, summed or sampled over the write period, and can have its tiles reduced to one value per grid cell. Variables can be listed one by one or selected in bulk by group or module. The whole file is checked when the model starts, and every problem found is reported together.

```yaml
streams:
  1:
    file_name: cable_output.nc
    frequency: monthly

modules:
  - name: biogeophysics
    stream: 1
    aggregation: mean
    reduction: grid_cell_average
```

This writes the monthly mean, per grid cell, of every biogeophysical variable the current model configuration can provide, to `cable_output.nc`.

## What is on these pages

| Page | Contents |
|---|---|
| [Configuration file reference](configuration_file.md) | Every setting, the rules the file must follow, and how names and attributes are built. |
| [Examples](examples.md) | Worked configurations: several files, mixed frequencies, compression, one file per variable. |
| [Variable catalogue](variable_catalogue.md) | Every variable that can be written, its metadata, and the model variable it comes from. Generated from the source. |

## Namelist settings

Three entries of the `&cable` namelist concern output. See [cable.nml](../inputs/cable_nml.md).

| Setting | Meaning |
|---|---|
| `filename%output_config` | The YAML output configuration file. Required: a run without it stops at start-up. |
| `output%restart` | Write a restart file at the end of the run, to `filename%restart_out`. This does not depend on the configuration file. |
| `output%grid` | Layout of the output files: `'default'` follows the meteorological forcing, `'land'` writes compressed land points, `'mask'` writes a latitude/longitude grid. |

## Changes from the earlier `output%` switches

The `output%met`, `output%flux`, ... group switches, the per-variable `output%<name>` switches, `output%averaging` and all `patchout%` switches have been removed. A namelist that still sets them stops at start-up with a message pointing here. To convert one:

| Earlier setting | Now |
|---|---|
| `output%met` | the `met` group (also in the `forcing` module) |
| `output%flux`, `output%soil`, `output%snow`, `output%radiation`, `output%veg`, `output%balances` | the group of the same name (all in the `biogeophysics` module) |
| `output%carbon`, `output%casa` | the `carbon` and `casa` groups (in the `biogeochemistry` module). Some variables moved: see [below](#variables-that-changed-group). |
| `output%params` | the `params` group (the `parameters` module) |
| `output%<name>`, for example `output%GPP` | list the variable by name under `variables` |
| `output%averaging = 'all'` | `frequency: timestep` |
| `output%averaging = 'daily'` or `'monthly'` | `frequency: daily` or `frequency: monthly` |
| `output%averaging = 'user6'` and similar | not available. Use `frequency: 3hrly`, or another listed frequency. |
| `Txx` and `Tnn` (from `output%veg` or `output%Tex`) | removed: list `Tscrn` with `aggregation: max` or `min` ([example](examples.md#highest-and-lowest-temperature-of-the-period)) |
| `patchout%<name>`, `output%patch` | `reduction: none`, which keeps the individual tiles |
| the default behaviour of a variable | `aggregation: mean` with `reduction: grid_cell_average` for every variable that changes in time, and `aggregation: instant` with `reduction: first_tile_on_cell` for every parameter. The parameters `zse`, `ratecp` and `ratecs` have no tiles, so they had no reduction. |

A group or module now has one aggregation and one reduction for all its members, so parameters and variables that change in time need separate entries to keep their earlier defaults. Because the same variable may not appear twice in a stream with the same settings, give the group-level entry a `netcdf_name` template if you also list members individually (see the rules in the reference).

### Variables that changed group

Each variable now belongs to one group, where some earlier switches overlapped. To write everything a switch used to, list these by name as well:

| Earlier switch | Also wrote | Now only in |
|---|---|---|
| `output%carbon` | `NEE` | the `flux` group (`biogeophysics` module), so not in `carbon` or the `biogeochemistry` module |
| `output%casa` | `RootResp`, `StemResp` | the `carbon` group (`biogeochemistry` module) |

`Tmx` and `Tmn`, the mean daily maximum and minimum temperature, used to be written by `output%veg` for monthly output only. The `veg` group now writes them at `daily`, `monthly` and `yearly` frequency.

### Balances

`output%balances` no longer exists. The energy and water balance totals printed at the end of a run now depend on `verbose` only.
