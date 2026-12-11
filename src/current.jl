# state of the current diffusion that is carried from slice to slice
mutable struct CurrentState
    iota::Any          # rotational transform on the diffusion grid (nothing before the first slice)
    iota_eq::Any       # the one of the equilibrium of that slice
    time::Float64
end
CurrentState() = CurrentState(nothing, nothing, NaN)

const EDGE_FOLLOWS_EQUILIBRIUM = 0.8
smoothstep(x) = x <= 0 ? 0.0 : x >= 1 ? 1.0 : x^2 * (3 - 2x)

"""
    evolve_current!(dd, state, nt)

Current diffusion (QED) from the time of `state` to `dd.global_time` in the geometry of the present equilibrium,
with its plasma current as boundary condition, the non-inductive currents and neoclassical resistivity of the
present slice, and the resistivity flattened where q < 1 (the sawtooth model of `FUSE.ActorQED`). Sets `j_total`
and `q` of the core profiles and the ohmic source. The first call only records the equilibrium state.
Returns true if it evolved.

The rotational transform is carried at fixed normalized rho, except near the edge: the equilibrium q at the
separatrix changes by tens of percent from slice to slice, and a carried edge value that differs from the one the
plasma current sets leaves a current sheet of several MA/m^2 there. From rho = `EDGE_FOLLOWS_EQUILIBRIUM` outwards
the carried transform is therefore scaled by the change of the equilibrium transform between the two slices.
"""
function evolve_current!(dd, state::CurrentState, nt::Int)
    QED = FUSE.QED
    eqt = dd.equilibrium.time_slice[]
    cp1d = dd.core_profiles.profiles_1d[]
    rho = cp1d.grid.rho_tor_norm
    B0 = eqt.global_quantities.vacuum_toroidal_field.b0
    j_non_inductive = IMAS.total_sources(dd.core_sources, cp1d; time0=dd.global_time, exclude_indexes=[7, 409], fields=[:j_parallel]).j_parallel
    QO = QED.initialize(dd, 1.0; uniform_rho=501)
    if state.iota === nothing
        state.iota, state.iota_eq, state.time = QO.ι, QO.ι, dd.global_time
        return false
    end
    QO.JBni = QED.FE(rho, j_non_inductive .* B0)
    iota_eq = QO.ι
    x = QO.ρ
    edge = smoothstep.((x .- EDGE_FOLLOWS_EQUILIBRIUM) ./ (1 - EDGE_FOLLOWS_EQUILIBRIUM))
    QO.ι = QED.FE(x, state.iota.(x) .* (1 .+ edge .* (iota_eq.(x) ./ state.iota_eq.(x) .- 1)))
    qval = 1.0 ./ abs.(QO.ι.(rho))
    i_q1 = findlast(qval .< 1.0)
    rho_q1 = i_q1 === nothing ? 0.0 : rho[i_q1]
    eta, _ = QED.η_JBni_sawteeth(cp1d, j_non_inductive, rho_q1; conductivity_parallel=IMAS.neo_conductivity(eqt, cp1d))
    QO = QED.diffuse(QO, eta, dd.global_time - state.time, nt; Vedge=nothing, Ip=eqt.global_quantities.ip)
    j_total = QED.JB(QO; ρ=rho) ./ B0
    q = 1.0 ./ abs.(QO.ι.(rho))
    all(isfinite, j_total) && all(isfinite, q) || error("current diffusion gave non-finite values")
    IMAS.hasdata(cp1d, :j_ohmic) && empty!(cp1d, :j_ohmic)       # ohmic current = total - non-inductive
    cp1d.j_total = j_total
    cp1d.q = q
    IMAS.ohmic_source!(dd)
    state.iota, state.iota_eq, state.time = QO.ι, iota_eq, dd.global_time
    return true
end
