<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo/logo-dark.svg">
    <img alt="DI.jl logo: three linked tables in Julia's red, green and purple" src="docs/logo/logo-light.svg" width="560">
  </picture>
</p>

# DI.jl: a data interface for neural event analysis

DI.jl loads, aligns and filters neural and behavioral events as plain
[DataFrames](https://dataframes.juliadata.org). Every data source is a tidy table,
with one observation per row and one property per column: spikes, oscillation
cycles, ripples, trials, camera frames, continuous LFP. Tables share key columns,
so any analysis can pull what it needs from the others with ordinary joins and a
nearest-time lookup.

Its core pieces don't depend on any one experiment. They are a table per source,
shared keys, nearest-time `register`, interval-to-sample marking, composable
filters and stacking sessions into one dataset. They work for any event that has
a timestamp, or a start and a stop, on any timescale: spikes over milliseconds,
oscillation cycles and ripples over tens of milliseconds, trials over seconds,
sessions over days. Adding a new kind of event takes a path function, a loader
and an entry in the registries (see [Loading](#loading-ask-by-name-get-aligned-tables)).

The examples come from the project it grew out of: hippocampal–prefrontal
recordings in rats during a memory-guided maze task. The task-specific parts are
the derived behavior columns and the predefined conditions in `Filt`; a new
experiment would swap those for its own. See [Status and install](#status-and-install).

> **Vocabulary**
> - **unit**: one sorted neuron (spikes assigned to a single cell).
> - **tetrode**: a four-wire electrode; each records LFP and yields zero or more units.
> - **LFP**: local field potential, the continuous voltage a tetrode records.
> - **ripple**: a sharp-wave ripple, a brief high-frequency LFP event; **cycle**: one cycle of an oscillation such as theta.
> - **epoch**: one recording block within a day, for example one session on the maze.
> - **cue / memory**: task blocks where the goal well is cued, or must be remembered (`cuemem` = 0 or 1).
> - **home / arena**: trials heading to the home well versus the outer arena wells (`ha` = `'H'` or `'A'`).
> - **superanimal**: several animal-days stacked into one dataset (see figure 5).

## The data model

![One tidy table per data source, joined by shared keys](docs/figures/01-data-model.png)

Each source lives in its own table with a fixed row grain: one camera frame,
one spike, one LFP sample, one event, one unit. Tables connect through shared
columns:

- `time` links every recording: behavior, spikes, LFP, ripples and cycles.
- `unit` links spikes to the cells table (firing rate, cell type, tetrode, area).
- `tetrode` links cells and LFP to the per-tetrode summary.
- `epoch` links behavior to task geometry.

Behavior is enriched when it loads: `homewell`, the trajectory labels `hatraj`
and `ha`, the poked well `poke`, a smoothed velocity, and `moving` / `immobility`
flags are computed from the raw columns.

## Loading: ask by name, get aligned tables

![DI.load looks each source up in three name-keyed registries and aligns their clocks](docs/figures/02-load.png)

```julia
using DI
spikes, beh, ripples, cells = DI.load("RY16", 36;
    data_source = ["spikes", "behavior", "ripples", "cells"])
```

`DI.load` looks up each name in three dictionaries, `path_functions`,
`load_functions` and `save_functions`. Supporting a new data type means one path
function, one loader and one entry in each dictionary. Behavior loads first, and
its first timestamp becomes zero. The other sources load in parallel, and every
time column listed in `time_vars[name]` (`time`, `start`, `stop`) is shifted by
the same amount, so all returned tables share one clock.

Most loaders have a matching saver (`save_spikes`, `save_cells`, …). Cell tables
can be saved with a tag (`save_cell_taginfo`), and `load_cells(animal, day, "*")`
outer-joins every tagged cell table on `unit`. `tables_to_type` converts a day's
CSV files to Arrow.

## Moving columns between tables: `register`

![register copies each spike's nearest behavior frame onto it](docs/figures/03-register.png)

Spikes arrive at irregular times, and behavior is sampled once per camera frame.
`register` (from [DIutils](https://github.com/SynapticSage/DIutils)) copies the
nearest frame's columns onto each spike:

```julia
import DIutils
_, spikes = DIutils.filtreg.register(beh, spikes;
    on = "time", transfer = ["x", "speed", "traj"],
    match = :nearest,     # or :next, :prev
    tolerance = 0.9999)   # spikes with no frame this close get `missing`
```

The same call works between any two tables that share a sorted key column.
`registerEventsToContinuous` does the interval version: it marks every sample
that falls inside an event's `[start, stop)`, for example labeling LFP samples
that fall inside a ripple.

## Filtering: named conditions built from small parts

![get_filters combines a base filter, a task condition and a place into 48 named filters](docs/figures/04-filters.png)

A filter is an `OrderedDict` of `column => predicate`. `DI.Filt.get_filters()`
merges a base filter (the animal is moving, and the unit fired more than 50
spikes) with each task condition and each place, giving 48 named filters such
as `:arena_mem_correct`. Cross-validation splits (`firsthalf`, `evens`, …) come
from the same mechanism.

```julia
F = DI.Filt.get_filters()
beh, spikes = DIutils.filtreg.filterAndRegister(beh, spikes;
    filters = F[:arena_mem_correct], filter_skipmissingcols = true)
```

`filterAndRegister` first registers whatever behavior columns the filter needs
onto the spikes, then applies it. `DI.Filt.get_comparisons()` lists the
condition pairs to contrast, such as cue vs memory, error vs correct, and home vs
arena. Unit-level conditions (spike count, trajectory diversity) are judged per
unit; `Filt.precache` stores the verdict as a column so it is computed once.

## Superanimal: many sessions, one dataset

![Two animal-days stacked into one dataset with staggered time and renumbered units](docs/figures/05-superanimal.png)

```julia
DI.make_superanimal(("RY16", 36), ("RY22", 21))   # append every source
DI.superanimal_clean_times_and_neurons(0)         # stagger times, renumber units
spikes, beh = DI.load("super_clean", 0; data_source = ["spikes", "behavior"])
```

Sessions are placed back to back in time and unit IDs are offset, so units from
different animals never collide. Each table keeps `animal` and `day` columns,
and the cells table keeps each unit's original number in `old_unit`. Code
written for one session then runs on all of them unchanged. LFP is too large to
stack in memory and stays per animal; `get_0time_pre_superanimal()` gives each
animal's time offset to line it up.

## Data on disk

DI.jl reads files from a [DrWatson](https://juliadynamics.github.io/DrWatson.jl)
project, so paths are relative to the active project's `datadir()`:

```
data/exp_raw/visualize_raw_neural/
    {animal}_{day}_beh.arrow               behavior
    {animal}_{day}_labeled_spiking.arrow   spikes
    {animal}_{day}_cell[_tag].arrow        cells
    {animal}_{day}_ripple.arrow            ripples
    {animal}_{day}_task.arrow              task
    {animal}_{day}_rhythm[ref]_{tet}.nc    LFP, one NetCDF file per tetrode
    {animal}_{day}[_tet=N]_cycles.arrow    oscillation cycles
```

These tables were exported from a MATLAB preprocessing pipeline as CSV and
converted to Arrow. CSV still loads with `type = "csv"`.

## Source map

| File | What it holds |
|---|---|
| `src/DI.jl` | `load`, the three registries, `time_vars`, table I/O, time normalization |
| `src/behavior.jl` | behavior loader and the derived columns added on load |
| `src/spikes.jl`, `src/celltet.jl` | spikes, cells, tetrode tables; cell tags; cell-type labels |
| `src/lfp.jl` | LFP (NetCDF), named tetrode sets, oscillation cycles, coherence |
| `src/ripples.jl`, `src/task.jl` | ripple events, maze geometry |
| `src/Filt.jl`, `src/Labels.jl` | the filter lattice, comparisons, label dictionaries |
| `src/superanimal.jl` | building and converting superanimal datasets |
| `src/decode.jl`, `src/dlc.jl`, `src/video.jl` | decoder output, DeepLabCut tracking, video frames |
| `docs/figures/` | the figures above and `make_figures.py`, which draws them |

## Status and install

DI.jl is not a registered package, and the code was last active in 2023.
It has not been tested on a fresh machine, and a few things tie it to the
original lab setup:

- `Manifest.toml` pins DIutils to a local path. Remove the Manifest, or run
  `Pkg.develop(url = "https://github.com/SynapticSage/DIutils")` before
  instantiating.
- `src/video.jl` defines the package's `__init__`, which runs a MATLAB
  `addpath` command, so loading DI needs MATLAB and MATLAB.jl.
- Several paths are hard-coded: video folders, the DeepLabCut folder, the
  decoder output folder, and the animal list in `DI.animal_set`.
- `Project.toml` lists many more dependencies than the package uses.

```julia
using Pkg
Pkg.develop(url = "https://github.com/SynapticSage/DIutils")
Pkg.develop(url = "https://github.com/SynapticSage/DI.jl")
```

### Known issues

- `Filt.get_filters`: the `keyfilter` and `keyfilterstr` arguments have no
  effect; the filtered dictionary is computed and then discarded.
- `superanimal_clean_times_and_neurons`: the argument is `if_has_old_unit`, but
  the body checks `has_old_unit`, which is undefined.
- `load_table`: wildcard paths call `printlin`, a typo for `println`.

## Related

- [DIutils](https://github.com/SynapticSage/DIutils): `filtreg` (register and
  filter) and the other helpers DI.jl builds on.
- [SearchSortedNearest.jl](https://github.com/SynapticSage/SearchSortedNearest.jl):
  the nearest-value search behind `register`.

The figures are schematics. Column, function and file names come from the
source; the times and values drawn in them are illustrative.
