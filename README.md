# PowerBalance.jl

[![CI](https://github.com/ProjectTorreyPines/PowerBalance.jl/actions/workflows/runtests.yml/badge.svg)](https://github.com/ProjectTorreyPines/PowerBalance.jl/actions/workflows/runtests.yml)

Interpretive power-balance analysis of tokamak discharges with [FUSE](https://github.com/ProjectTorreyPines/FUSE.jl):
heating, current drive, radiation and the current profile from measured profiles and equilibria, slice by slice.

For every equilibrium time slice of a shot it takes the measured profiles and equilibrium and computes the
sources that follow from them:

- neutral beam and electron cyclotron heating and current drive (the models of `FUSE.ActorSources`, with the
  simple models as fallback),
- collisional exchange, radiation, fusion, bootstrap current and ohmic heating,
- the wall particle source for a given particle confinement time,
- the current profile, either that of each equilibrium (`mode=snapshot`) or evolved from slice to slice by
  current diffusion with QED (`mode=evolved`).

The result is IMAS data: one HDF5 file per shot with the `equilibrium`, `core_profiles` and `core_sources` of
all slices (read it with `IMAS.h5i2imas`), and a G-EQDSK file per slice.

```
julia --project=<env> scripts/analyze_shot.jl shot=<number> data_dir=<dir> save_dir=<dir> [key=value ...]
```

`data_dir` holds the exported data file that `FUSE.case_parameters` reads for the device. The options are
documented in `PowerBalance.options`. With a comma-separated list of shots, or `shot=stdin`, the shots
run one after the other in the same process and all but the first skip the compilation.

## Measured radiation

With `radiation=measured` the radiated power density is read from a text table (`radiation_file`): one row per
time with the time [s], the total power [W], n values of normalized rho and the n power densities [W/m^3].
A slice uses the measurement nearest in time; where there is none within `dt_max`, `radiation_gaps` selects
interpolation in time, zero, or the radiation computed from the plasma composition.

## Further output per slice

`analyze_shot(opt, shot; on_slice)` calls `on_slice(dd, outdir, info)` after each slice, for writers of other
formats.

## Status

The evolved current depends on the driven currents being right: with the simple beam model the evolved q lies
below an MSE-constrained equilibrium. Use `mode=snapshot` unless the beam current drive is trusted.
