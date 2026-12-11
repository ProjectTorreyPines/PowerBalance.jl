"""
    analyze_shot(opt, shot; on_slice=nothing)

Power-balance analysis of one shot with the options `opt` (see [`options`](@ref)); returns the number of time
slices analysed.

Output in `<save_dir>/<shot>/`:

  - `analysis_<shot>.h5`: the equilibrium, core profiles and core sources of all slices as IMAS data
    (read with `IMAS.h5i2imas`, or `IMAS.hdf2imas` for `imas_format=hierarchical`)
  - `g<shot>.<time in ms>`: the equilibrium of each slice as a G-EQDSK file
  - `analysis.log`

`on_slice(dd, outdir, info)` is called after each slice with `dd` at that time and
`info = (; shot, time, evolved)`, for further output; what it returns is added to the line of the log.
"""
function analyze_shot(opt::AbstractDict, shot::Int; on_slice=nothing)
    outdir = joinpath(opt["save_dir"], string(shot))
    mkpath(outdir)
    log = open(joinpath(outdir, "analysis.log"), "w")
    say(msg) = (println(msg); println(log, msg); flush(log))
    say("analysis of shot $shot: " * join(["$k=$v" for (k, v) in sort(collect(opt)) if k != "shot"], " "))

    t0 = time()
    ini, act = FUSE.case_parameters(Symbol(opt["device"]), shot; data_dir=opt["data_dir"], use_local_cache=true,
        EFIT_tree=opt["efit_tree"], PROFILES_tree=opt["profiles_tree"], CER_analysis_type=opt["CER"],
        fit_profiles=opt["profiles"] == "fit")
    # start at the first equilibrium slice that has profiles: the sources of later slices can only be added in time order
    first_profiles = isempty(ini.general.dd.core_profiles.profiles_1d) ? -Inf : minimum(p.time for p in ini.general.dd.core_profiles.profiles_1d)
    ini.time.simulation_start = minimum(slice.time for slice in ini.general.dd.equilibrium.time_slice if slice.time >= first_profiles)
    dd = IMAS.dd()
    FUSE.init!(dd, ini, act)
    say(@sprintf("init %.1f s, %d equilibrium slices", time() - t0, length(dd.equilibrium.time)))

    limits = parse.(Float64, (opt["zeff_max"], opt["zeff_max_rho"], opt["zeff_edge_max"], opt["zeff_edge_rho"]))
    nlimited = count(cp1d -> limit_zeff!(cp1d, limits...), dd.core_profiles.profiles_1d)
    nlimited > 0 && say("Zeff limited in $nlimited of $(length(dd.core_profiles.profiles_1d)) profile slices")

    times = sort(filter(>=(ini.time.simulation_start), collect(Float64, dd.equilibrium.time)))
    if opt["all_times"] == "0"
        window = heating_window(dd)
        if window === nothing
            say("no beam or ECH power found: all slices are kept")
        else
            filter!(t -> window[1] <= t <= window[2], times)
            say(@sprintf("heating from %.3f to %.3f s: %d slices", window..., length(times)))
        end
    end
    dt_max = parse(Float64, opt["dt_max"])
    profile_times = collect(Float64, dd.core_profiles.time)
    nbefore = length(times)
    filter!(t -> minimum(abs, profile_times .- t) <= dt_max, times)
    length(times) < nbefore && say("$(nbefore - length(times)) slices have no profiles within $(dt_max) s and are skipped")
    haskey(opt, "tmin") && filter!(>=(parse(Float64, opt["tmin"])), times)
    haskey(opt, "tmax") && filter!(<=(parse(Float64, opt["tmax"])), times)
    times = times[1:parse(Int, opt["every"]):end]
    haskey(opt, "max_slices") && (times = times[1:min(end, parse(Int, opt["max_slices"]))])

    nb_model, ec_model = Symbol(opt["nb_model"]), Symbol(opt["ec_model"])
    taup = haskey(opt, "taup") ? parse(Float64, opt["taup"]) : nothing
    radiation = nothing
    if opt["radiation"] == "measured"
        file = get(opt, "radiation_file", joinpath(opt["data_dir"], "radiation_$shot.txt"))
        radiation = read_radiation(file)
        radiation === nothing && say("no $file: radiation from the plasma composition")
    end
    nrad = Dict{Any,Int}()
    current_state = CurrentState()
    nevolved = 0
    nok = 0
    for t in times                                        # sources are added to dd in time order
        t1 = time()
        try
            dd.global_time = t
            note = ""
            try
                run_sources!(dd, act, nb_model, ec_model, taup)
            catch e
                (nb_model, ec_model) == (:NBsimple, :ECsimple) && rethrow()
                note = " (simple source models after: $(oneline(e)))"
                run_sources!(dd, act, :NBsimple, :ECsimple, taup)
            end
            if radiation !== nothing
                kind = measured_radiation!(dd, radiation, dt_max, Symbol(opt["radiation_gaps"]))
                nrad[kind] = get(nrad, kind, 0) + 1
                kind === nothing && (note *= " (no measured radiation: model)")
                kind == :zero && (note *= " (no measured radiation: zero)")
                kind == :interpolated && (note *= " (radiation interpolated in time)")
            end
            evolved = false
            if opt["current"] == "evolved"
                try
                    evolved = timed(() -> evolve_current!(dd, current_state, parse(Int, opt["diffusion_steps"])), "current diffusion")
                    nevolved += evolved
                catch e
                    note *= " (current of the equilibrium after: $(oneline(e)))"
                end
            end
            extra = on_slice === nothing ? nothing : timed(() -> on_slice(dd, outdir, (; shot, time=t, evolved)), "slice output")
            if opt["write_geqdsk"] == "1"
                gfile = joinpath(outdir, @sprintf("g%06d.%05d", shot, round(Int, 1e3 * t)))
                timed("g-file") do
                    Logging.with_logger(Logging.NullLogger()) do
                        EFIT.writeg(EFIT.imas2geqdsk(dd, t), gfile; shot=@sprintf("#%06d", shot))
                    end
                end
            end
            nok += 1
            say(@sprintf("%8.4f s ok %5.1f s%s%s", t, time() - t1, extra isa AbstractString ? " " * extra : "", note))
        catch e
            say(@sprintf("%8.4f s FAILED %s", t, oneline(e)))
        end
    end
    radiation === nothing || say("radiation: measured profile in $(get(nrad, :measured, 0)) slices, interpolated in time in $(get(nrad, :interpolated, 0)), zero in $(get(nrad, :zero, 0)), model in $(get(nrad, nothing, 0))")
    opt["current"] == "evolved" && say("current evolved in $nevolved slices; the first slice and failures have the current of the equilibrium")
    if opt["write_imas"] == "1" && nok > 0
        file = joinpath(outdir, "analysis_$shot.h5")
        isfile(file) && rm(file)
        try
            timed("IMAS file") do
                out = IMAS.dd()
                out.equilibrium, out.core_profiles, out.core_sources = dd.equilibrium, dd.core_profiles, dd.core_sources
                freeze = opt["imas_derived"] == "1"
                opt["imas_format"] == "tensorized" ? IMAS.imas2h5i(out, file; freeze, shot) : IMAS.imas2hdf(out, file; freeze)
            end
            say("wrote $(basename(file))")
        catch e
            say("IMAS file FAILED " * oneline(e))
        end
    end
    say("time per stage [s]: " * join([@sprintf("%s %.1f", k, v) for (k, v) in sort(collect(STAGES); by=last, rev=true)], ", "))
    empty!(STAGES)
    say(@sprintf("done: %d of %d slices in %.1f s", nok, length(times), time() - t0))
    close(log)
    return nok
end

"""
    main(args; presets=Dict(), on_slice=nothing)

Command line of [`analyze_shot`](@ref): `shot` may be one number, a comma-separated list, or `stdin` to run each
shot number read from standard input in the same process. Returns 0 if every shot gave at least one slice.
"""
function main(args; presets::AbstractDict=Dict{String,Dict{String,String}}(), on_slice=nothing)
    opt = options(args; presets)
    function attempt(shot)
        try
            return analyze_shot(opt, parse(Int, strip(shot)); on_slice)
        catch e
            println("shot $(strip(shot)) FAILED ", oneline(e))
            return 0
        end
    end
    if opt["shot"] == "stdin"
        println("ready")
        for line in eachline(stdin)
            isempty(strip(line)) || attempt(line)
            flush(stdout)
        end
        return 0
    end
    results = [attempt(shot) for shot in split(opt["shot"], ",")]
    return all(>(0), results) ? 0 : 1
end
