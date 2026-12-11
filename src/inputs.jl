"""
    limit_zeff!(cp1d, zeff_max, zeff_max_rho, zeff_edge_max, zeff_edge_rho)

Limits Zeff where the measurement is not trusted: values above `zeff_max` outside `zeff_max_rho` become
`zeff_max`, and values above `zeff_edge_max` outside `zeff_edge_rho` become `zeff_edge_max`. The impurity
densities are scaled to give that Zeff and the thermal hydrogenic ions take up the charge.
Returns true if anything changed.
"""
function limit_zeff!(cp1d, zeff_max, zeff_max_rho, zeff_edge_max, zeff_edge_rho)
    rho = cp1d.grid.rho_tor_norm
    zeff = collect(Float64, cp1d.zeff)
    target = copy(zeff)
    for k in eachindex(rho)
        rho[k] > zeff_max_rho && target[k] > zeff_max && (target[k] = zeff_max)
        rho[k] > zeff_edge_rho && target[k] > zeff_edge_max && (target[k] = zeff_edge_max)
    end
    target == zeff && return false
    scale = [zeff[k] > 1 ? (target[k] - 1) / (zeff[k] - 1) : 1.0 for k in eachindex(zeff)]
    thermal = [ion for ion in cp1d.ion if !ismissing(ion, :density_thermal) && sum(ion.density_thermal) > 0]
    hydrogenic = [ion for ion in thermal if ion.element[1].z_n == 1]
    isempty(hydrogenic) && return false
    freed = zeros(length(rho))                       # charge density released by the impurities
    for ion in thermal
        ion.element[1].z_n == 1 && continue
        old = collect(Float64, ion.density_thermal)
        ion.density_thermal = old .* scale
        freed .+= ion.element[1].z_n .* old .* (1 .- scale)
    end
    total = sum(collect(Float64, ion.density_thermal) for ion in hydrogenic)
    for ion in hydrogenic
        old = collect(Float64, ion.density_thermal)
        ion.density_thermal = old .+ freed .* old ./ max.(total, 1.0)
    end
    cp1d.zeff = target
    return true
end

# centered running mean of y(t) over the time `width`
function running_mean(t, y, width)
    n = length(t)
    half = max(0, round(Int, 0.5 * width / ((t[end] - t[1]) / (n - 1))))
    c = cumsum(vcat(0.0, y))
    return [(c[min(n, k + half)+1] - c[max(1, k - half)]) / (min(n, k + half) - max(1, k - half) + 1) for k in 1:n]
end

"""
    heating_window(dd; nbi_min=1e4, ec_min=2e4, ec_average=0.01)

First and last time with neutral beam or electron cyclotron power above the thresholds [W], or `nothing`
without either. The power of each gyrotron is averaged over `ec_average` seconds first, as its signal is
noisy when it is off.
"""
function heating_window(dd; nbi_min=1e4, ec_min=2e4, ec_average=0.01)
    on = Float64[]
    try
        power = sum(collect(Float64, unit.power.reference) for unit in dd.pulse_schedule.nbi.unit)
        append!(on, dd.pulse_schedule.nbi.time[power .> nbi_min])
    catch
    end
    try
        time = collect(Float64, dd.pulse_schedule.ec.time)
        for beam in dd.pulse_schedule.ec.beam
            power = running_mean(time, collect(Float64, beam.power_launched.reference), ec_average)
            append!(on, time[power .> ec_min])
        end
    catch
    end
    return isempty(on) ? nothing : extrema(on)
end

"""
    read_radiation(file)

Measured radiated power density: a text table with one row per time holding the time [s], the total power [W],
n radii (normalized rho) and the n power densities [W/m^3] on them. Returns `nothing` if there is no file.
"""
function read_radiation(file)
    isfile(file) || return nothing
    table = DelimitedFiles.readdlm(file)
    n = (size(table, 2) - 2) ÷ 2
    return (time=table[:, 1], rho=table[:, 3:2+n], power=table[:, 3+n:2+2n])
end

"""
    radiation_weights(times, t, dt_max, gaps)

Which measurements give the radiation at time `t`: `(rows, weights, kind)`. The nearest one if it lies within
`dt_max` (`kind = :measured`). Otherwise, with `gaps = :zero` none (`:zero`); with `gaps = :interpolate` the two
around `t`, weighted linearly in time (`:interpolated`). `nothing` when the radiation is to be left as it is:
`gaps = :model`, or `:interpolate` outside the measured time range.
"""
function radiation_weights(times, t, dt_max, gaps::Symbol)
    k = argmin(abs.(times .- t))
    abs(times[k] - t) <= dt_max && return ((k,), (1.0,), :measured)
    gaps == :zero && return ((), (), :zero)
    if gaps == :interpolate && times[1] < t < times[end]
        k2 = searchsortedfirst(times, t)
        w = (t - times[k2-1]) / (times[k2] - times[k2-1])
        return ((k2 - 1, k2), (1.0 - w, w), :interpolated)
    end
    return nothing
end

const RADIATION = (:bremsstrahlung, :line_radiation, :synchrotron_radiation, :cyclotron_radiation, :radiation)

# sources of one kind; an identifier name this IMAS version does not know gives none
function sources_of(dd, id::Symbol)
    try
        return findall(id, dd.core_sources.source)
    catch
        return ()
    end
end

"""
    measured_radiation!(dd, radiation, dt_max, gaps)

Replaces the radiation at `dd.global_time` by the measured profile (see [`radiation_weights`](@ref)): it goes
into the first radiation source and the others are emptied. Returns `:measured`, `:zero` or `:interpolated`,
or `nothing` if the radiation was left as it is.
"""
function measured_radiation!(dd, radiation, dt_max, gaps::Symbol)
    choice = radiation_weights(radiation.time, dd.global_time, dt_max, gaps)
    choice === nothing && return nothing
    rows, weights, kind = choice
    profiles = []
    for k in rows
        keep = radiation.rho[k, :] .<= 1.0
        count(keep) >= 3 || return nothing
        push!(profiles, IMAS.interp1d(radiation.rho[k, keep], max.(radiation.power[k, keep], 0.0)))
    end
    profile(rho) = sum((w * f(rho) for (w, f) in zip(weights, profiles)); init=0.0)
    done = false
    for id in RADIATION, source in sources_of(dd, id)
        isempty(source.profiles_1d) && continue
        p1d = source.profiles_1d[]
        ismissing(p1d.electrons, :energy) && continue
        p1d.electrons.energy = done ? zero(p1d.electrons.energy) : .-profile.(p1d.grid.rho_tor_norm)
        done = true
        IMAS.hasdata(p1d.electrons, :power_inside) && (p1d.electrons.power_inside = IMAS.cumtrapz(p1d.grid.volume, p1d.electrons.energy))
    end
    return done ? kind : nothing
end
