# defaults that the run mode sets
const MODES = Dict(
    "snapshot" => Dict("current" => "equilibrium"),
    "evolved" => Dict("current" => "evolved"))

const DEFAULTS = Dict(
    "device" => "D3D", "efit_tree" => "EFIT01", "profiles_tree" => "ZIPFIT01", "CER" => "CERQUICK",
    "nb_model" => "NBsimple", "ec_model" => "ECsimple", "mode" => "snapshot", "diffusion_steps" => "20",
    "profiles" => "tree", "radiation" => "measured", "radiation_gaps" => "interpolate",
    "zeff_max" => "Inf", "zeff_max_rho" => "0", "zeff_edge_max" => "Inf", "zeff_edge_rho" => "0.975",
    "all_times" => "0", "dt_max" => "0.011", "every" => "1", "write_imas" => "1", "imas_format" => "tensorized", "imas_derived" => "0", "write_geqdsk" => "1")

"""
    options(args; presets=Dict())

Options of [`analyze_shot`](@ref) from `key=value` strings. Values not given come from the run mode
(`mode=snapshot` or `mode=evolved`; `presets` adds modes, which change the snapshot mode) and then from the defaults.

| option | default | meaning |
|:--|:--|:--|
| `shot`, `data_dir`, `save_dir` | required | shot number, directory of the exported data file, output directory |
| `efit_tree`, `profiles_tree`, `CER` | EFIT01, ZIPFIT01, CERQUICK | select the exported data file |
| `mode` | snapshot | `snapshot`: the current of each equilibrium; `evolved`: current diffusion between the slices |
| `current` | from mode | `equilibrium` or `evolved` |
| `diffusion_steps` | 20 | time steps of the current diffusion between two slices |
| `nb_model`, `ec_model` | NBsimple, ECsimple | source models of `FUSE.ActorSources`; a slice falls back to the simple ones if another fails |
| `profiles` | tree | `tree`: the profiles of `profiles_tree` (the data file must hold only complete slices); `fit`: profiles fitted by FUSE |
| `zeff_max`, `zeff_max_rho` | Inf, 0 | Zeff above `zeff_max` is set to it outside `zeff_max_rho` |
| `zeff_edge_max`, `zeff_edge_rho` | Inf, 0.975 | the same for the edge |
| `radiation` | measured | `measured`: radiated power density from `radiation_file`; `model`: from the plasma composition |
| `radiation_file` | `<data_dir>/radiation_<shot>.txt` | rows of time [s], total [W], n radii, n power densities [W/m^3] |
| `radiation_gaps` | interpolate | for a slice without a measurement within `dt_max`: `interpolate` in time, `zero`, or `model` |
| `taup` | FUSE default | particle confinement time [s] that sets the wall particle source |
| `dt_max` | 0.011 | slices farther than this from the nearest profile time [s] are skipped |
| `all_times` | 0 | 0: slices from the first to the last time with heating power; 1: every slice |
| `tmin`, `tmax`, `every`, `max_slices` | all | selection of slices |
| `write_imas`, `write_geqdsk` | 1, 1 | write `analysis_<shot>.h5` and a g-file per slice |
| `imas_format` | tensorized | `tensorized`: the HDF5 layout of the IMAS access layer, read with `IMAS.h5i2imas`; `hierarchical`: one dataset per quantity and time, read with `IMAS.hdf2imas` (several times larger and slower) |
| `imas_derived` | 0 | 1: also store the quantities that IMAS.jl derives from the others when the file is read (a file several times larger, for other readers) |
"""
function options(args; presets::AbstractDict=Dict{String,Dict{String,String}}())
    given = Dict{String,String}()
    for arg in args
        key, value = split(arg, "="; limit=2)
        given[key] = strip(value, ['\'', '"'])
    end
    modes = merge(MODES, presets)
    mode = get(given, "mode", DEFAULTS["mode"])
    haskey(modes, mode) || error("mode=$mode: use $(join(sort(collect(keys(modes))), " or "))")
    opt = merge(DEFAULTS, MODES[DEFAULTS["mode"]], modes[mode], given)
    for key in ("shot", "data_dir", "save_dir")
        haskey(opt, key) || error("missing $key=...")
    end
    opt["current"] in ("equilibrium", "evolved") || error("current=$(opt["current"]): use equilibrium or evolved")
    opt["radiation"] in ("model", "measured") || error("radiation=$(opt["radiation"]): use model or measured")
    opt["radiation_gaps"] in ("zero", "interpolate", "model") || error("radiation_gaps=$(opt["radiation_gaps"]): use zero, interpolate or model")
    opt["imas_format"] in ("tensorized", "hierarchical") || error("imas_format=$(opt["imas_format"]): use tensorized or hierarchical")
    opt["profiles"] in ("fit", "tree") || error("profiles=$(opt["profiles"]): use fit or tree")
    return opt
end

oneline(e) = first(split(sprint(showerror, e), '\n'))

const STAGES = Dict{String,Float64}()
# runs f and adds its wall time to the stage `name`
function timed(f, name)
    t = time()
    out = f()
    STAGES[name] = get(STAGES, name, 0.0) + time() - t
    return out
end
