# =============================================================================
# Control configurations: the isolated single-cluster equivalent of a merger
# =============================================================================
#
# A control run holds everything but the merger geometry fixed: the same
# total number of stars, the structural model, IMF, binary population,
# stellar-evolution, integration and tidal settings of the merger
# configuration, in one cluster at rest. Its half-mass radius is the
# N-weighted mean of the progenitors' half-mass radii (equal to the
# mass-weighted mean in expectation when the clusters share an IMF), so the
# control has the progenitors' internal scale rather than the remnant's.
# The derivation works on the TOML tables, so any merger configuration file
# yields its control without sampling. Time intervals given in Myr
# (`tcrit_myr`, `dtadj_myr`, `deltat_myr`, `dtplot_myr`) carry over
# verbatim and are converted by the generator with each run's own time
# unit, so merger and control then span the same physical time exactly.
# Intervals given in N-body units are scaled by the ratio of the estimated
# time units, (RBAR_est / r_h,control)^{3/2}, with RBAR_est the half-mass
# radius of the initial configuration estimated from the separations and
# the members' radii, both weighted by the clusters' expected masses (an
# approximation, stated in the docs).
#
# The control is not truncated: single mode ignores `truncate_jacobi`, while
# the merger's clusters are cut at their Roche lobes (by default). The control
# therefore integrates the stars the merger loses at its start, 25 to 35 % more
# in the showcase sweep (995–999 bodies against 737–802 per merger point).

"""
    _control_time_factor(m::AbstractDict, masses, rbars, rbar_control) -> Float64

Ratio of the estimated N-body time units of the merger configuration and
of its control, `(RBAR_est / rbar_control)^{3/2}`: the total masses are
equal, so only the length units differ. `RBAR_est` adds the mass-weighted
mean member radius to the half-mass radius of the centres of mass: for a
Kepler orbit `apocentre × M_min / M_total` (the distance of the heavier
cluster from the centre of mass), for explicit positions their mass-weighted
RMS distance from the centre of mass. `masses` are the clusters' expected
masses, or any weights proportional to them (the star counts, for clusters
of one mean stellar mass).
"""
function _control_time_factor(
    m::AbstractDict,
    masses::AbstractVector{<:Real},
    rbars::AbstractVector{Float64},
    rbar_control::Real,
)
    M_total = sum(masses)
    rbar_mean = sum(masses .* rbars) / M_total
    mode = String(get(m, "orbit_mode", "kepler"))
    r_centres = if mode == "kepler"
        _control_apocentre(get(m, "orbit", Dict{String,Any}()), rbars[1]) * minimum(masses) / M_total
    else
        n = length(masses)
        pos = [Float64.(get(m["cluster$i"], "position", [0.0, 0.0, 0.0])) for i in 1:n]
        centre = sum(masses[i] .* pos[i] for i in 1:n) ./ M_total
        sqrt(sum(masses[i] * sum((pos[i] .- centre) .^ 2) for i in 1:n) / M_total)
    end
    return ((r_centres + rbar_mean) / rbar_control)^1.5
end

"""
    _control_apocentre(orbit::AbstractDict, rh1) -> Float64

Apocentre [pc] of a `[merger.orbit]` table: the one size key it holds
(`apocentre`, `apocentre_rh`, `pericentre`, `pericentre_rh`, the latter in
units of `rh1`), as [`orbit_apocentre`](@ref); 15 pc without one.
"""
function _control_apocentre(orbit::AbstractDict, rh1::Real)::Float64
    e = Float64(get(orbit, "eccentricity", 0.7))
    haskey(orbit, "apocentre_rh") && return Float64(orbit["apocentre_rh"]) * rh1
    haskey(orbit, "pericentre") && return Float64(orbit["pericentre"]) * (1 + e) / (1 - e)
    haskey(orbit, "pericentre_rh") &&
        return Float64(orbit["pericentre_rh"]) * rh1 * (1 + e) / (1 - e)
    return Float64(get(orbit, "apocentre", 15.0))
end

"""
    _control_expected_mass(table, i, orbit_mode) -> Float64

Expected total mass [M☉] of cluster `i` as the generator computes it: the table
parsed as `load_merger_config` does, its star count and IMF validated, then
[`expected_mass`](@ref) of the two. The other bounds of the cluster are the loader's.
"""
function _control_expected_mass(t::AbstractDict, i::Int, orbit_mode::AbstractString)::Float64
    spec = _parse_cluster_table(t, i, orbit_mode)
    key = "merger.cluster$i"
    spec.N ≥ 2 || _config_error("$key.N", "must be ≥ 2; got $(spec.N)")
    _validate_imf(spec.imf, spec.N, key)
    return expected_mass(spec.imf, spec.N)
end

"""
    control_merger_dict(raw::AbstractDict) -> Dict{String,Any}

Derive the control configuration from a parsed merger TOML (`raw` holds the
top-level `"merger"` table): one cluster in single orbit mode at the
origin and at rest, `N` the sum over the merger's clusters, `rbar` their
`N`-weighted mean (a member given by `density_ratio` is sized first, by the
ratio of the expected masses as in the generator), every other cluster-1 key
(model, `W0`, IMF, binaries) and the `output`, `nbody6`, `stellar`, `tidal` and
`seed` entries kept verbatim; the `orbit` table and the other clusters are
dropped. Time intervals in N-body units (`output.tcrit`, `dtadj`, `deltat`,
`stellar.dtplot`) are multiplied by [`_control_time_factor`](@ref) so the
control covers about the merger's physical span; intervals in Myr are left
as they are and match exactly.

The control has the merger's expected total mass, the sum of the clusters'
[`expected_mass`](@ref) as the generator computes it: a total that cluster 1
states (`mass_total`, `imf.target_mass`) is replaced by that sum, and so is the
mass of equal-mass stars given by `imf.particle_mass` (which becomes the mean). A
control of cluster 1's mass function without either must come to the same mass
(the clusters share a mean stellar mass); otherwise `ArgumentError`, since the
time units of [`_control_time_factor`](@ref) assume equal masses. That factor
weights the clusters by their expected masses.
"""
function control_merger_dict(raw::AbstractDict)
    haskey(raw, "merger") || throw(ArgumentError("control_merger_dict: missing [merger] table"))
    m = deepcopy(raw["merger"])
    n = Int(get(m, "n_clusters", 2))
    n ≥ 1 || throw(ArgumentError("control_merger_dict: n_clusters must be ≥ 1, got $n"))
    tables = [get(m, "cluster$i", nothing) for i in 1:n]
    any(isnothing, tables) && throw(
        ArgumentError(
            "control_merger_dict: every [merger.clusterN] table up to n_clusters = $n is required",
        ),
    )
    Ns = [Int(get(t, "N", 50000)) for t in tables]
    rbars = [Float64(get(t, "rbar", 2.0)) for t in tables]
    orbit_mode = String(get(m, "orbit_mode", "kepler"))
    masses = [_control_expected_mass(tables[i], i, orbit_mode) for i in 1:n]
    # A member sized by its density ratio to cluster 1 by the generator's rule: the ratio
    # of the expected masses of the two parsed cluster specifications
    for i in 1:n
        ratio = _density_ratio(tables[i], i)
        ratio === nothing && continue
        rbars[i] = rbars[1] * cbrt(masses[i] / masses[1] / ratio)
    end
    N_total = sum(Ns)
    M_total = sum(masses)
    control = deepcopy(tables[1])
    control["N"] = N_total
    control["rbar"] = sum(Ns .* rbars) / N_total
    # A total cluster 1 states becomes the merger's: the copy would otherwise keep that
    # cluster's mass for all the stars.
    haskey(control, "mass_total") && (control["mass_total"] = M_total)
    imf = get(control, "imf", nothing)
    if imf isa AbstractDict
        haskey(imf, "target_mass") && (imf["target_mass"] = M_total)
        # Equal masses given by the particle mass: the mean over the merger's stars
        get(imf, "type", "") == "equal" &&
            haskey(imf, "particle_mass") &&
            (imf["particle_mass"] = M_total / N_total)
    end
    delete!(control, "position")
    delete!(control, "velocity")
    M_control = _control_expected_mass(control, 1, "single")
    isapprox(M_control, M_total; rtol = 1.0e-9) || throw(
        ArgumentError(
            "control_merger_dict: the control, cluster 1's mass function for all " *
            "$N_total stars, has an expected mass of $(round(M_control; sigdigits = 6)) M☉ " *
            "against $(round(M_total; sigdigits = 6)) M☉ of the merger's clusters " *
            "($(join(round.(masses; sigdigits = 6), " + ")) M☉). A control is defined for " *
            "clusters of one mean stellar mass, or with a total mass stated in cluster 1 " *
            "(mass_total, imf.target_mass) or equal masses",
        ),
    )
    factor = _control_time_factor(m, masses, rbars, control["rbar"])
    out = get!(m, "output", Dict{String,Any}())
    for key in ("tcrit", "dtadj", "deltat")
        Float64(get(out, key * "_myr", 0.0)) > 0 && continue
        haskey(out, key) && (out[key] = Float64(out[key]) * factor)
    end
    # The plotting interval follows the snapshot interval (it must stay ≥
    # deltat), so its effective NB value is scaled too, also when the base
    # file leaves it at the default.
    st = get!(m, "stellar", Dict{String,Any}())
    if Float64(get(st, "dtplot_myr", 0.0)) == 0 && Float64(get(out, "deltat_myr", 0.0)) == 0
        st["dtplot"] = Float64(get(st, "dtplot", 1.0)) * factor
    end
    for i in 2:n
        delete!(m, "cluster$i")
    end
    delete!(m, "orbit")
    m["cluster1"] = control
    m["n_clusters"] = 1
    m["orbit_mode"] = "single"
    result = Dict{String,Any}(k => v for (k, v) in raw if k != "merger")
    result["merger"] = m
    return result
end

"""
    write_control_merger_config(src::AbstractString, dst::AbstractString) -> String

Read the merger TOML `src`, derive its control ([`control_merger_dict`](@ref)),
write it to `dst` (an existing file is backed up, never overwritten),
validate the result through [`load_merger_config`](@ref) and return `dst`.
"""
function write_control_merger_config(src::AbstractString, dst::AbstractString)
    isfile(src) || error("Merger configuration not found: $src")
    d = control_merger_dict(TOML.parsefile(src))
    _backup_existing(dst)
    _atomic_write_toml(dst, d)
    load_merger_config(dst)
    return String(dst)
end
