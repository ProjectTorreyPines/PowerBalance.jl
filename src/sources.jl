"""
    run_sources!(dd, act, nb_model, ec_model, taup)

Heating and current drive, the sources that follow from the profiles (exchange, radiation, fusion, bootstrap,
ohmic) and the wall particle source at `dd.global_time`. `taup` is the particle confinement time in seconds
that sets the wall source, or `nothing` for the setting of `act.ActorNeutralFueling`.
"""
function run_sources!(dd, act, nb_model::Symbol, ec_model::Symbol, taup::Union{Nothing,Float64})
    act.ActorSources.nb_model = nb_model
    act.ActorSources.ec_model = ec_model
    act.ActorSources.neutral_model = :none            # run below, once the energy confinement time is known
    timed(() -> FUSE.ActorSources(dd, act), "heating and current drive")
    timed(() -> IMAS.intrinsic_sources!(dd), "intrinsic sources")
    if taup !== nothing
        # the actor takes the particle confinement time as a multiple of the energy confinement time
        tau_e = IMAS.tau_e_thermal(dd; include_radiation=true, include_time_derivative=false)
        (isfinite(tau_e) && tau_e > 0) || return nothing
        act.ActorNeutralFueling.τp_over_τe = taup / tau_e
    end
    timed(() -> FUSE.ActorNeutralFueling(dd, act), "neutrals")
    return nothing
end
