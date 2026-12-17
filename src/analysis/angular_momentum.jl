# =============================================================================
# Angular-momentum budget and resolved rotation of a snapshot series
# =============================================================================
# Closes the angular momentum of the stars against escapers, newcomers and stellar mass loss,
# and resolves the rotation of the bound set by radius and by initial-mass class.

using LinearAlgebra: dot, norm

"""
    AngularMomentumBudget

Angular-momentum bookkeeping of a snapshot series (N-body units unless noted), one column
per snapshot: `time_nb`, `time_myr`; the elapsed relaxation times `n_rh` (2 × `n_t`,
`∫dt/t_rh` of the bound set for the two Coulomb factors); the internal angular momentum of
all stars, about their centre of mass and mean velocity, `l_total` (3 × `n_t`) and the
cumulative `l_removed`, `l_added`, `l_stellar`, `l_remnant` (3 × `n_t`: the internal angular
momentum carried off by the stars that left the snapshots, brought in by those that
appeared, shed with the mass lost by evolving stars, and changed by the stars that became
remnants in the interval, kick and mass loss together); the budget `residual` (3 × `n_t`)
and the scale `l_scale` (`n_t`, `Σ m |r − c| |v − v̄|` of all stars about their centre of mass
and mean velocity, the angular-momentum content a residual is compared with);
the bound set's angular momentum about its centre of mass `l_bound` (3 × `n_t`), its
`axis` (3 × `n_t`, unit vector), the Lagrangian radii `r_lagr` (`n_f × n_t`) of the bound set
with `fractions`, `lambda_r_radius` and `lambda_r_radius_floor` (`n_f × n_t`) inside them;
the initial-mass classes `class_edges` [M☉] with, per class (`n_c × n_t`), the members in
the bound set `n_class`, the angular momentum along the axis `l_z_class`, its fraction
`l_z_class_fraction` of the bound set's, and `lambda_r_class`, `lambda_r_class_floor`;
`external_field`, the class of the field the budget was formed for, and `omega_frame`,
the angular velocity about z of the frame of the snapshots (0 unless the field is a
linearised tide). For a linearised tide every vector is on axes that do not rotate,
those of the run at t = 0, and the residual is the torque of the tide together with the
angular momentum that departing stars gain between the cluster and the distance of
their removal.
The departure channels `channels` (`[:kick, :ejection, :evaporation, :other]`) split
`l_removed` into `l_removed_channel` (3 × 4 × `n_t`, cumulative, summing to `l_removed`
to rounding) and count the departed stars of each channel in `n_removed_channel`
(4 × `n_t`, cumulative); see [`angular_momentum_budget`](@ref).
"""
struct AngularMomentumBudget
    time_nb::Vector{Float64}
    time_myr::Vector{Float64}
    n_rh::Matrix{Float64}
    l_total::Matrix{Float64}
    l_removed::Matrix{Float64}
    l_added::Matrix{Float64}
    l_stellar::Matrix{Float64}
    l_remnant::Matrix{Float64}
    residual::Matrix{Float64}
    l_scale::Vector{Float64}
    l_bound::Matrix{Float64}
    axis::Matrix{Float64}
    fractions::Vector{Float64}
    r_lagr::Matrix{Float64}
    lambda_r_radius::Matrix{Float64}
    lambda_r_radius_floor::Matrix{Float64}
    class_edges::Vector{Float64}
    n_class::Matrix{Int}
    l_z_class::Matrix{Float64}
    l_z_class_fraction::Matrix{Float64}
    lambda_r_class::Matrix{Float64}
    lambda_r_class_floor::Matrix{Float64}
    external_field::Symbol
    omega_frame::Float64
    channels::Vector{Symbol}
    l_removed_channel::Array{Float64,3}
    n_removed_channel::Matrix{Int}
end

"""Departure channels of [`AngularMomentumBudget`](@ref), in the order of the sequential removal."""
const _DEPARTURE_CHANNELS = (:kick, :ejection, :evaporation, :other)

"""
    escape_excess_energy(rec::EscaperRecord; external_field::Symbol = :none) -> Float64

Specific energy of the escaper `rec` at its removal above the critical energy, in units of
the mean specific kinetic energy of the cluster at that time,

    ε̂ = (escape_energy − E_crit) / (kinetic_energy_nb / cluster_mass_nb),

with `E_crit = 0` for an isolated cluster (`external_field = :none`) and the engine's
`e_crit_nb` under a linearised tide (`:linearised`). Under the two-body relaxation of a
cluster in a tide the escapers leave with a fraction of this unit; a strong encounter or
a kick gives several.

`external_field` is the class of the external field of [`tidal_mode`](@ref). Returns `NaN`
for any other class, when a quantity is not finite, or when the denominator is not
positive.

# Example
```julia
ε̂ = escape_excess_energy(rec; external_field = :linearised)
```
"""
function escape_excess_energy(rec::EscaperRecord; external_field::Symbol = :none)::Float64
    e_crit = external_field === :none ? 0.0 : external_field === :linearised ? rec.e_crit_nb : NaN
    unit = rec.kinetic_energy_nb / rec.cluster_mass_nb
    (isfinite(e_crit) && isfinite(rec.escape_energy) && isfinite(unit) && unit > 0) || return NaN
    return (rec.escape_energy - e_crit) / unit
end

"""
    _frame_rotation(snap::Snapshot, external_field::Symbol) -> Float64

Angular velocity Ω about z of the frame in which positions and velocities of `snap` are
stored, relative to a frame that does not rotate. Under a linearised tide
(`external_field === :linearised`, the engine's `KZ(14) = 1, 2`) the engine integrates in
the frame that rotates with the Galactic orbit, and Ω is half of `TIDAL(4)`, the sixth
value of the snapshot header; 0 for the other classes. A velocity of the non-rotating
frame is `v + Ω ẑ × r`, and the angular momentum about z formed with it is the integral
the engine prints as `AZ`, `Σ m (x v_y − y v_x) + ½ TIDAL(4) Σ m (x² + y²)`, when both sum
over the same bodies about the same point.

The class is checked against the header, since the engine holds `TIDAL(4) = 0` exactly
when there is no field (`KZ(14) = 0`) or a field without a frame of its own (`KZ(14) = 4`).
Throws an `ArgumentError` for a symbol that is no class of [`tidal_mode`](@ref), for
`:linearised` with a header that holds no or a zero `TIDAL(4)`, and for `:none` or
`:external` with a header that holds a non-zero one: the series is that of a run in a
field, and a budget from the stored velocities would be that of the rotating frame.
"""
function _frame_rotation(snap::Snapshot, external_field::Symbol)::Float64
    external_field in (:none, :linearised, :orbit, :external) || throw(
        ArgumentError(
            "external_field must be one of :none, :linearised, :orbit, :external; " *
            "got :$external_field",
        ),
    )
    params = snap.header.params
    tidal4 = length(params) ≥ 6 ? Float64(params[6]) : 0.0
    t = time_nb(snap.header)
    if external_field === :linearised
        (isfinite(tidal4) && tidal4 != 0) || throw(
            ArgumentError(
                "external_field = :linearised, but the header of the snapshot at t = $t " *
                "holds TIDAL(4) = $tidal4: the rotation of the frame is unknown",
            ),
        )
        return tidal4 / 2
    end
    (external_field === :orbit || tidal4 == 0) || throw(
        ArgumentError(
            "the header of the snapshot at t = $t holds TIDAL(4) = $tidal4, the mark of a " *
            "run in an external field, but external_field = :$external_field: pass the " *
            "class of the field (tidal_mode of the run's options)",
        ),
    )
    return 0.0
end

"""
    _escaper_in_interval(escapers, candidates, t_nb_lo, t_nb_hi, t_myr_lo, t_myr_hi) -> Int

Index into `escapers` of the first of the records `candidates` whose removal time lies in
`(t_lo − tol, t_hi + tol]`, `tol = 10⁻⁵ max(1, |t_hi|)`: in N-body time, or in Myr for a
record without `time_nb`. 0 when there is none.
"""
function _escaper_in_interval(
    escapers::AbstractVector{EscaperRecord},
    candidates::AbstractVector{Int},
    t_nb_lo::Float64,
    t_nb_hi::Float64,
    t_myr_lo::Float64,
    t_myr_hi::Float64,
)::Int
    tol_nb = 1e-5 * max(1.0, abs(t_nb_hi))
    tol_myr = 1e-5 * max(1.0, abs(t_myr_hi))
    for r in candidates
        rec = escapers[r]
        if isnan(rec.time_nb)
            t_myr_lo - tol_myr < rec.time_myr ≤ t_myr_hi + tol_myr && return r
        else
            t_nb_lo - tol_nb < rec.time_nb ≤ t_nb_hi + tol_nb && return r
        end
    end
    return 0
end

# Tolerance of a snapshot time equal to an event time. The header holds TTOT, a multiple of
# 2⁻⁹ (the engine's output intervals), exactly in single precision below 2¹⁵, and the
# rounded value above; the event line holds ten significant digits. Kicks come on the grid
# of STEPX, of the order of 10⁻⁴ Myr, which the tolerance stays below
function _event_time_tol(t_event::Float64)::Float64
    a = abs(t_event)
    return a < 2.0^15 ? 1e-9 * max(1.0, a) : Float64(eps(Float32(a)))
end

"""
    _bound_since(name, t_event, j_last, i_last, t_nb, snaps, bound_sets, slot_cache) -> Bool

Whether the star `name` belongs to the bound set of a snapshot `j ≤ j_last` with
`t_event ≤ t_nb[j] ≤ t_nb[j_last]` (to `_event_time_tol`); `i_last` is its column in
snapshot `j_last`. A snapshot that does not hold the star does not count. A snapshot at the
time of a kick follows the kick: the engine applies mass loss and kicks in the block at
that time and writes the snapshot after it (between adjustments from fork v2026.07.26 on).
"""
function _bound_since(
    name::Int32,
    t_event::Float64,
    j_last::Int,
    i_last::Int,
    t_nb::Vector{Float64},
    snaps::AbstractVector{Snapshot},
    bound_sets::AbstractVector{BoundSet},
    slot_cache::Dict{Int,Dict{Int,Int}},
)::Bool
    t_lo = t_event - _event_time_tol(t_event)
    for j in 1:j_last
        t_lo ≤ t_nb[j] ≤ t_nb[j_last] || continue
        c = j == j_last ? i_last : get(_orientation_slots!(slot_cache, snaps, j), Int(name), 0)
        c > 0 && insorted(c, bound_sets[j].stars) && return true
    end
    return false
end

# Whether star `name` belongs to the bound set of the last snapshot before `t_event` (a
# snapshot at the event's time follows the event, see `_bound_since`); true when no snapshot
# precedes the event
function _bound_before(
    name::Int32,
    t_event::Float64,
    t_nb::Vector{Float64},
    snaps::AbstractVector{Snapshot},
    bound_sets::AbstractVector{BoundSet},
    slot_cache::Dict{Int,Dict{Int,Int}},
)::Bool
    t_lo = t_event - _event_time_tol(t_event)
    j = findlast(t -> t < t_lo, t_nb)
    j === nothing && return true
    c = get(_orientation_slots!(slot_cache, snaps, j), Int(name), 0)
    return c > 0 && insorted(c, bound_sets[j].stars)
end

"""
    _internal_angular_momentum(pos, vel, idx, m) -> Vector{Float64}

Angular momentum of the columns `idx` of `pos`, `vel` with the masses `m` (aligned with
`idx`) about their own centre of mass and mass-weighted mean velocity: the internal
angular momentum, invariant under translations and boosts of the frame. Zero for an
empty set or a vanishing total mass.
"""
function _internal_angular_momentum(
    pos::Matrix{Float64},
    vel::Matrix{Float64},
    idx::AbstractVector{Int},
    m::AbstractVector{Float64},
)::Vector{Float64}
    length(m) == length(idx) || throw(DimensionMismatch("masses and columns disagree in length"))
    M = 0.0
    cx = cy = cz = 0.0
    vx = vy = vz = 0.0
    @inbounds for (s, i) in enumerate(idx)
        M += m[s]
        cx += m[s] * pos[1, i]
        cy += m[s] * pos[2, i]
        cz += m[s] * pos[3, i]
        vx += m[s] * vel[1, i]
        vy += m[s] * vel[2, i]
        vz += m[s] * vel[3, i]
    end
    M > 0 || return zeros(3)
    cx /= M
    cy /= M
    cz /= M
    vx /= M
    vy /= M
    vz /= M
    lx = ly = lz = 0.0
    @inbounds for (s, i) in enumerate(idx)
        rx, ry, rz = pos[1, i] - cx, pos[2, i] - cy, pos[3, i] - cz
        ux, uy, uz = vel[1, i] - vx, vel[2, i] - vy, vel[3, i] - vz
        lx += m[s] * (ry * uz - rz * uy)
        ly += m[s] * (rz * ux - rx * uz)
        lz += m[s] * (rx * uy - ry * ux)
    end
    return [lx, ly, lz]
end

"""
    _angular_momentum_scale(pos, vel, mass) -> Float64

`Σ mᵢ |rᵢ − c| |vᵢ − v̄|` about the centre of mass `c` and the mass-weighted mean velocity
`v̄`: the angular-momentum content of the set, an upper bound of `|L|` that is reached only
when every star moves tangentially in one sense.
"""
function _angular_momentum_scale(
    pos::Matrix{Float64},
    vel::Matrix{Float64},
    mass::Vector{Float64},
)::Float64
    M = sum(mass)
    M > 0 || return 0.0
    c = vec(sum(pos .* mass'; dims = 2)) ./ M
    v̄ = vec(sum(vel .* mass'; dims = 2)) ./ M
    s = 0.0
    @inbounds for i in eachindex(mass)
        r = sqrt((pos[1, i] - c[1])^2 + (pos[2, i] - c[2])^2 + (pos[3, i] - c[3])^2)
        u = sqrt((vel[1, i] - v̄[1])^2 + (vel[2, i] - v̄[2])^2 + (vel[3, i] - v̄[3])^2)
        s += mass[i] * r * u
    end
    return s
end

"""
    angular_momentum_budget(snaps, bound_sets, units; events = EngineEvent[],
                            fractions = (0.1, 0.5, 0.9), class_edges_solar = (0.5, 5.0),
                            settings = PostprocessConfig(), n_min_class = 100,
                            escapers = EscaperRecord[], external_field = :none,
                            ejection_energy_ratio = 1.0, n_zero = nparticles(snaps[1]))
        -> AngularMomentumBudget

Angular-momentum budget of a snapshot series and the rotation of its bound sets, in
N-body units (see [`AngularMomentumBudget`](@ref)). Stars are identified across
snapshots by `name`.

The budget follows the internal angular momentum of all stars, about their centre of mass
and mass-weighted mean velocity (`l_total`), between consecutive snapshots `k − 1` and `k`.
The internal angular momentum is invariant under translations and boosts of the frame, so
the engine's centre-of-mass corrections after escaper removals do not enter it. The stars
absent from `k` carry off the difference between the internal angular momentum of
snapshot `k − 1` with and without them (`l_removed`); the stars new in `k` bring the same
difference at `k` (`l_added`); the stars common to both snapshots shed, with their mass
loss, the difference between their internal angular momentum with the earlier and with the
later masses, evaluated at either snapshot's phase space and averaged (`l_stellar`). The
stars that became remnants in the interval, named by the engine's `remnant_formation` and
`kick_*` events of `events` (`name1`, event time in `(t_{k−1}, t_k]`), are left out of the
shed term; the change of the internal angular momentum they cause, the difference between
the common set with and without them at `k` minus the same at `k − 1`, is their own term
`l_remnant` (the natal kick and the mass loss of the remnant together). With these
cumulative terms

    residual = l_total + l_removed − l_added + l_stellar − l_remnant − l_total(t₁),

which vanishes exactly for stars removed, masses changed or remnants kicked at fixed
phase space of the others, and otherwise measures the torque of the departing stars on
the rest between the last snapshot that holds them and their removal, together with the
integration error (isolated run) or the tidal torque (external field). A configuration
with little net rotation has `|l_total|` far below its angular-momentum content, so the
residual is judged against `l_scale`, not against `|l_total|`.

The departed stars of an interval are assigned to the channels `:kick`, `:ejection`,
`:evaporation` and `:other`. A star's record is the escaper record of `escapers` with its
name and the removal time in `(t_{k−1} − tol, t_k + tol]`, `tol = 10⁻⁵ max(1, |t_k|)`
(in Myr for a record without `time_nb`); a KS component of snapshot `k − 1` whose partner
departed as well and that has no record of its own takes the record of the pair's centre
of mass, named `n_zero` plus the name of either component (the first one at its
regularisation). A star without a record is `:other`. A star with a record is `:kick` when a natal-kick event of `events` with a velocity
(`:kick_full`, `:kick_low`) names it with event time `≤ t_k + tol`, the star belongs to the bound
set of the last snapshot before that event and to no bound set of a snapshot from the event to
`t_{k−1}` (a snapshot at the time of the kick is written after it: so the engine writes
snapshots at adjustments, and from fork v2026.07.26 on between them as well; before, a
snapshot between adjustments carried the time of the block after it); the recoil of a merger
remnant is no event of the engine's log and leaves its remnant to the energy test. A pair whose
components were not a KS pair of snapshot `k − 1` (regularised later) takes no record of its
centre of mass and is `:other`. Otherwise its excess energy `ε̂`
([`escape_excess_energy`](@ref) with `external_field`) makes it `:ejection` for
`ε̂ ≥ ejection_energy_ratio`, `:evaporation` below and `:other` when `ε̂` is not finite.
The departed stars are removed from the internal angular momentum of snapshot `k − 1` in
the channel order; the change at each step is the term of its channel
(`l_removed_channel`, cumulative), and the four terms sum to the interval's `l_removed`.
`n_removed_channel` counts the departed stars per channel, cumulatively.

The bound set of snapshot `k` (`bound_sets[k].stars`) defines the spin `axis`, the unit
vector of its angular momentum `l_bound` about its centre of mass and mean velocity
(`(0, 0, 1)` when it vanishes). Its shrinking-sphere density centre (centre keys of
`settings`) gives the Lagrangian radii `r_lagr` for `fractions`, and its half-mass
relaxation times for the two `settings.relaxation_gamma` factors give the elapsed
relaxation times `n_rh = ∫dt/t_rh` (trapezoid, zero at the first snapshot; `NaN` where
`γ N ≤ 1`). The ordered-to-total motion parameter `λ_R` and its sign-flip floor
([`rotation_analysis`](@ref), about `axis`) are measured inside every Lagrangian radius
and for every initial-mass class, the class of a star being fixed by its mass in M☉ in
the first snapshot where it appears against `class_edges_solar`; a subset with fewer
than `max(10, n_min_class)` stars gets `NaN`. The axial angular momentum of each class
about the bound set's centre of mass, `l_z_class`, and its fraction of the bound set's
complete the class decomposition. An empty bound set leaves all bound-set quantities of
its snapshot `NaN`.

# Arguments
- `snaps`: snapshot series in time order
- `bound_sets`: one [`BoundSet`](@ref) per snapshot
- `units`: unit scaling; `zmbar` converts masses to M☉ for the classes
- `events`: the engine's stamped events ([`read_engine_events`](@ref)); the remnant
  formations and kicks name the stars of the `l_remnant` term
- `fractions`: enclosed mass fractions, strictly increasing in `(0, 1]`
- `class_edges_solar`: class edges [M☉], positive and strictly increasing
- `settings`: [`PostprocessConfig`](@ref) (centre, rotation and relaxation keys)
- `n_min_class`: shell membership of the class profiles and minimum subset size, `≥ 2`
- `escapers`: the engine's escaper records ([`read_escapers`](@ref)) for the channels
- `external_field`: class of the external field of the run ([`tidal_mode`](@ref)). With
  `:linearised` the snapshots hold positions and velocities of the frame that rotates
  with the Galactic orbit about z, with `Ω` half of the header's `TIDAL(4)`; taken as
  stored, a cluster at rest appears to rotate against the orbit, and the z terms of the
  budget carry `−Ω Σ m (x² + y²)`. The velocities are taken to the non-rotating frame,
  `v + Ω ẑ × r`, and positions and velocities are turned by the angle `Ω t` of the
  frame, so that the vectors of all snapshots are on the same, non-rotating axes. The
  z angular momentum of all stars is then the `AZ` of the engine's log as long as the
  centre of mass is at the engine's origin and no body lies beyond twice the tidal
  radius: the budget is taken about the centre of mass, the engine sums about its
  origin and leaves the bodies beyond that distance out. (The tide exerts a torque:
  neither number is conserved.) The stars
  of such a run are removed at twice the tidal radius, where their angular momentum
  about the cluster is of the order `m Ω r²`: `l_removed` and the residual are of the
  size of `l_scale` there and are no measure of an error. The other classes leave the
  snapshots as stored. The class is checked against the header of every snapshot. It also sets the critical energy of the
  channels ([`escape_excess_energy`](@ref))
- `ejection_energy_ratio`: excess energy separating ejection from evaporation, finite
  and `> 0`
- `n_zero`: the engine's `NZERO`, offset of the names of KS centres of mass; by default
  the star count of the first snapshot

# Returns
An [`AngularMomentumBudget`](@ref).

Throws `ArgumentError` without snapshots, for a bound-set count other than the snapshot
count, for invalid `fractions`, `class_edges_solar`, `n_min_class` or
`ejection_energy_ratio`, and for an
`external_field` that the snapshot headers contradict (a run in a field passed as
`:none`, a linearised tide without the rotation of its frame in the header).

The spin axis of a cluster without net rotation is the direction of the noise angular
momentum of its stars, and the sign-flip floor of `λ_R` is built for a fixed axis: the
ratio of `λ_R` to its floor is then no test with a known level. As a guide, in fifty
Plummer models of 3000 stars without rotation (default settings) the ratio inside the
half-mass radius had a median of 1.0 and a 90th percentile of 1.7, and its largest value
was 2.9; over the snapshots and radii of a run, values above three occur by chance (3 of
906 in a King model of 8192 stars at rest).

# Example
```julia
bsets = [bound_set(s) for s in snaps]
b = angular_momentum_budget(snaps, bsets, units)
maximum(abs, b.residual) / maximum(abs, b.l_total[:, 1])
```
"""
function angular_momentum_budget(
    snaps::Vector{Snapshot},
    bound_sets::AbstractVector{BoundSet},
    units::UnitScaling;
    events::AbstractVector{EngineEvent} = EngineEvent[],
    fractions = (0.1, 0.5, 0.9),
    class_edges_solar = (0.5, 5.0),
    settings::PostprocessConfig = PostprocessConfig(),
    n_min_class::Integer = 100,
    escapers::AbstractVector{EscaperRecord} = EscaperRecord[],
    external_field::Symbol = :none,
    ejection_energy_ratio::Real = 1.0,
    n_zero::Integer = isempty(snaps) ? 0 : nparticles(snaps[1]),
)::AngularMomentumBudget
    n_t = length(snaps)
    n_t ≥ 1 || throw(ArgumentError("angular_momentum_budget needs at least one snapshot"))
    length(bound_sets) == n_t || throw(
        ArgumentError(
            "angular_momentum_budget: $(length(bound_sets)) bound sets for $n_t snapshots",
        ),
    )
    f = collect(Float64, fractions)
    (all(x -> 0 < x ≤ 1, f) && all(>(0), diff(f))) || throw(
        ArgumentError(
            "angular_momentum_budget: fractions must be strictly increasing in (0, 1]; got $f",
        ),
    )
    edges = collect(Float64, class_edges_solar)
    (all(>(0), edges) && all(>(0), diff(edges))) || throw(
        ArgumentError(
            "angular_momentum_budget: class_edges_solar must be positive and strictly increasing; got $edges",
        ),
    )
    n_min_class ≥ 2 ||
        throw(ArgumentError("angular_momentum_budget: n_min_class must be ≥ 2; got $n_min_class"))
    (isfinite(ejection_energy_ratio) && ejection_energy_ratio > 0) || throw(
        ArgumentError(
            "angular_momentum_budget: ejection_energy_ratio must be finite and > 0; got $ejection_energy_ratio",
        ),
    )
    ε̂_ejection = Float64(ejection_energy_ratio)

    n_f = length(f)
    n_c = length(edges) + 1
    n_req = max(_MIN_MEMBERS, Int(n_min_class))
    γ = (settings.relaxation_gamma[1], settings.relaxation_gamma[2])
    j_half = findfirst(==(0.5), f)
    centre_kw = _centre_keywords(settings)

    t_nb = zeros(n_t)
    t_myr = zeros(n_t)
    n_rh = fill(NaN, 2, n_t)
    l_total = zeros(3, n_t)
    l_removed = zeros(3, n_t)
    l_added = zeros(3, n_t)
    l_stellar = zeros(3, n_t)
    l_remnant = zeros(3, n_t)
    residual = zeros(3, n_t)
    l_scale = zeros(n_t)
    l_bound = fill(NaN, 3, n_t)
    axis = fill(NaN, 3, n_t)
    r_lagr = fill(NaN, n_f, n_t)
    λr_radius = fill(NaN, n_f, n_t)
    λr_radius_floor = fill(NaN, n_f, n_t)
    n_class = zeros(Int, n_c, n_t)
    l_z_class = fill(NaN, n_c, n_t)
    l_z_class_fraction = fill(NaN, n_c, n_t)
    λr_class = fill(NaN, n_c, n_t)
    λr_class_floor = fill(NaN, n_c, n_t)
    n_ch = length(_DEPARTURE_CHANNELS)
    l_removed_channel = zeros(3, n_ch, n_t)
    n_removed_channel = zeros(Int, n_ch, n_t)

    # Initial-mass class of every name, from its first appearance
    class_of = Dict{Int32,Int}()
    for snap in snaps
        for i in eachindex(snap.name)
            nm = snap.name[i]
            haskey(class_of, nm) && continue
            m₀ = Float64(snap.mass[i]) * units.zmbar
            class_of[nm] = 1 + count(e -> m₀ ≥ e, edges)
        end
    end

    Ω_frame = 0.0
    # The stars of the remnant term: every formation and kick
    remnant_kinds = (:remnant_formation, :kick_full, :kick_zero, :kick_low)
    remnant_events = [e for e in events if e.kind in remnant_kinds && e.name1 != 0]
    # The kick channel: natal kicks with a velocity only; formations without a kick event, zero
    # kicks and recoils of merger remnants (which the engine's events do not hold) are no kick
    kick_kinds = (:kick_full, :kick_low)
    # Escaper records and kick times by name, for the departure channels
    escapers_of = Dict{Int,Vector{Int}}()
    for (r, rec) in enumerate(escapers)
        push!(get!(() -> Int[], escapers_of, rec.name), r)
    end
    kick_times = Dict{Int32,Vector{Float64}}()
    for e in events
        (e.kind in kick_kinds && e.name1 != 0) || continue
        push!(get!(() -> Float64[], kick_times, Int32(e.name1)), Float64(e.time_nb))
    end
    slot_cache = Dict{Int,Dict{Int,Int}}()
    pos_prev = zeros(3, 0)
    vel_prev = zeros(3, 0)
    mass_prev = Float64[]
    t_rh_prev = (NaN, NaN)
    Lc = zeros(3, n_c)
    for (k, snap) in enumerate(snaps)
        pos = Matrix{Float64}(snap.pos)
        vel = Matrix{Float64}(snap.vel)
        # Under a linearised tide the snapshot holds positions and velocities of the frame
        # that rotates with the Galactic orbit. Velocities of the non-rotating frame,
        # v + Ω ẑ × r, then both turned by the angle Ω t of the frame, so that every vector
        # of the budget is on axes that do not rotate (those of the run at t = 0)
        Ω_k = _frame_rotation(snap, external_field)
        k == 1 && (Ω_frame = Ω_k)
        Ω_k == Ω_frame || throw(
            ArgumentError(
                "angular_momentum_budget: TIDAL(4) of the snapshot at t = $(time_nb(snap.header)) " *
                "gives Ω = $Ω_k, the first snapshot Ω = $Ω_frame: the frame of the series is " *
                "not one frame",
            ),
        )
        if Ω_k != 0
            sin_φ, cos_φ = sincos(Ω_k * time_nb(snap.header))
            @inbounds for i in axes(vel, 2)
                x, y = pos[1, i], pos[2, i]
                ux = vel[1, i] - Ω_k * y
                uy = vel[2, i] + Ω_k * x
                pos[1, i] = cos_φ * x - sin_φ * y
                pos[2, i] = sin_φ * x + cos_φ * y
                vel[1, i] = cos_φ * ux - sin_φ * uy
                vel[2, i] = sin_φ * ux + cos_φ * uy
            end
        end
        mass = Vector{Float64}(snap.mass)
        N = length(mass)
        slot = Dict{Int32,Int}()
        sizehint!(slot, N)
        @inbounds for i in 1:N
            slot[snap.name[i]] = i
        end
        t_nb[k] = time_nb(snap.header)
        t_myr[k] = time_myr(snap.header)

        l_total[:, k] .= _internal_angular_momentum(pos, vel, 1:N, mass)
        l_scale[k] = _angular_momentum_scale(pos, vel, mass)

        if k ≥ 2
            # The stars common to k − 1 and k: columns `kept` of k − 1 and `old` of k, in one order
            name_prev = snaps[k - 1].name
            n_prev = length(mass_prev)
            kept = Int[]
            old = Int[]
            departed = Int[]
            sizehint!(kept, n_prev)
            sizehint!(old, n_prev)
            @inbounds for i in 1:n_prev
                q = get(slot, name_prev[i], 0)
                if q == 0
                    push!(departed, i)
                    continue
                end
                push!(kept, i)
                push!(old, q)
            end
            m_prev_c = mass_prev[kept]
            m_now_c = mass[old]
            # Departed stars: the internal angular momentum of k − 1 with and without them
            L_prev_kept = _internal_angular_momentum(pos_prev, vel_prev, kept, m_prev_c)
            removed = l_total[:, k - 1] .- L_prev_kept
            # Stars new at k: the same at k
            L_now_old_now = _internal_angular_momentum(pos, vel, old, m_now_c)
            added = l_total[:, k] .- L_now_old_now
            # Stars that became remnants in the interval: left out of the shed term, their own
            # change of the common set's internal angular momentum between the snapshots
            t_lo, t_hi = t_nb[k - 1], t_nb[k]
            transformed =
                Set{Int32}(Int32(e.name1) for e in remnant_events if t_lo < e.time_nb ≤ t_hi)
            quiet = [q for q in eachindex(kept) if !(name_prev[kept[q]] in transformed)]
            kept_q = kept[quiet]
            old_q = old[quiet]
            m_prev_q = m_prev_c[quiet]
            m_now_q = m_now_c[quiet]
            L_prev_q = _internal_angular_momentum(pos_prev, vel_prev, kept_q, m_prev_q)
            L_now_q = _internal_angular_momentum(pos, vel, old_q, m_now_q)
            remnant = (L_now_old_now .- L_now_q) .- (L_prev_kept .- L_prev_q)
            # Mass shed by the quiet common stars: their internal angular momentum with the
            # earlier masses minus that with the later ones, at either phase space, averaged
            shed_prev = L_prev_q .- _internal_angular_momentum(pos_prev, vel_prev, kept_q, m_now_q)
            shed_now = _internal_angular_momentum(pos, vel, old_q, m_prev_q) .- L_now_q
            l_removed[:, k] .= l_removed[:, k - 1] .+ removed
            l_added[:, k] .= l_added[:, k - 1] .+ added
            l_stellar[:, k] .= l_stellar[:, k - 1] .+ 0.5 .* (shed_prev .+ shed_now)
            l_remnant[:, k] .= l_remnant[:, k - 1] .+ remnant
            # Departure channels of the stars absent from k, removed in the channel order
            @inbounds for j in 1:n_ch
                n_removed_channel[j, k] = n_removed_channel[j, k - 1]
                for d in 1:3
                    l_removed_channel[d, j, k] = l_removed_channel[d, j, k - 1]
                end
            end
            if !isempty(departed)
                snap_prev = snaps[k - 1]
                tol = 1e-5 * max(1.0, abs(t_nb[k]))
                channel_of = Vector{Int}(undef, length(departed))
                for (s, i) in enumerate(departed)
                    nm = name_prev[i]
                    r = 0
                    candidates = get(escapers_of, Int(nm), nothing)
                    if candidates !== nothing
                        r = _escaper_in_interval(
                            escapers,
                            candidates,
                            t_nb[k - 1],
                            t_nb[k],
                            t_myr[k - 1],
                            t_myr[k],
                        )
                    end
                    if r == 0 && i ≤ 2 * snap_prev.npairs
                        # A KS component that left with its partner: the record of the pair
                        first_col = 2 * ((i + 1) ÷ 2) - 1
                        partner = isodd(i) ? i + 1 : i - 1
                        if get(slot, name_prev[partner], 0) == 0
                            # named after its first component at the regularisation, which
                            # can be either column of k − 1
                            for c in (first_col, first_col + 1)
                                r == 0 || break
                                cm = get(escapers_of, n_zero + Int(name_prev[c]), nothing)
                                cm === nothing && continue
                                r = _escaper_in_interval(
                                    escapers,
                                    cm,
                                    t_nb[k - 1],
                                    t_nb[k],
                                    t_myr[k - 1],
                                    t_myr[k],
                                )
                            end
                        end
                    end
                    ch = 4
                    if r > 0
                        times = get(kick_times, nm, nothing)
                        t_event = -Inf
                        if times !== nothing
                            for te in times
                                te ≤ t_nb[k] + tol && te > t_event && (t_event = te)
                            end
                        end
                        if isfinite(t_event) &&
                           _bound_before(nm, t_event, t_nb, snaps, bound_sets, slot_cache) &&
                           !_bound_since(nm, t_event, k - 1, i, t_nb, snaps, bound_sets, slot_cache)
                            ch = 1
                        else
                            ε̂ = escape_excess_energy(escapers[r]; external_field)
                            ch = !isfinite(ε̂) ? 4 : ε̂ ≥ ε̂_ejection ? 2 : 3
                        end
                    end
                    channel_of[s] = ch
                end
                # Sequential removal: L_j of the stars of k − 1 without the channels 1 … j
                remaining = trues(n_prev)
                L_before = l_total[:, k - 1]
                for j in 1:n_ch
                    n_j = count(==(j), channel_of)
                    n_j == 0 && continue
                    n_removed_channel[j, k] += n_j
                    for (s, i) in enumerate(departed)
                        channel_of[s] == j && (remaining[i] = false)
                    end
                    # With no departed star of a later channel the remaining set is `kept`
                    L_after =
                        all(≤(j), channel_of) ? L_prev_kept :
                        _internal_angular_momentum(
                            pos_prev,
                            vel_prev,
                            findall(remaining),
                            mass_prev[remaining],
                        )
                    for d in 1:3
                        l_removed_channel[d, j, k] += L_before[d] - L_after[d]
                    end
                    L_before = L_after
                end
            end
        end

        b = bound_sets[k].stars
        t_rh = (NaN, NaN)
        if !isempty(b)
            n_b = length(b)
            pos_b = pos[:, b]
            vel_b = vel[:, b]
            mass_b = mass[b]

            # Centre of mass and mean velocity of the bound set
            M_b = 0.0
            cx = cy = cz = 0.0
            vx = vy = vz = 0.0
            @inbounds for i in 1:n_b
                m = mass_b[i]
                M_b += m
                cx += m * pos_b[1, i]
                cy += m * pos_b[2, i]
                cz += m * pos_b[3, i]
                vx += m * vel_b[1, i]
                vy += m * vel_b[2, i]
                vz += m * vel_b[3, i]
            end
            cx /= M_b
            cy /= M_b
            cz /= M_b
            vx /= M_b
            vy /= M_b
            vz /= M_b

            # Angular momentum about (c_b, v_b), in total and per class
            fill!(Lc, 0.0)
            cls = Vector{Int}(undef, n_b)
            hx_b = hy_b = hz_b = 0.0
            @inbounds for i in 1:n_b
                c = class_of[snap.name[b[i]]]
                cls[i] = c
                m = mass_b[i]
                px, py, pz = pos_b[1, i] - cx, pos_b[2, i] - cy, pos_b[3, i] - cz
                ux, uy, uz = vel_b[1, i] - vx, vel_b[2, i] - vy, vel_b[3, i] - vz
                hx = m * (py * uz - pz * uy)
                hy = m * (pz * ux - px * uz)
                hz = m * (px * uy - py * ux)
                hx_b += hx
                hy_b += hy
                hz_b += hz
                Lc[1, c] += hx
                Lc[2, c] += hy
                Lc[3, c] += hz
            end
            lb = [hx_b, hy_b, hz_b]
            l_bound[:, k] .= lb
            lb_norm = norm(lb)
            ax = lb_norm == 0 ? [0.0, 0.0, 1.0] : lb ./ lb_norm
            axis[:, k] .= ax

            centre = shrinking_sphere_centre(pos_b, mass_b; centre_kw...).centre
            r_lagr[:, k] .= _lagrangian_radii(pos_b, mass_b, centre, Tuple(f))

            # relaxation_times requires γ N > 1; smaller sets leave the clock NaN
            if !any(g -> g > 0 && g * n_b ≤ 1, γ)
                rt = relaxation_times(pos_b, vel_b, mass_b, centre; gamma = γ)
                t_rh = (Float64(rt.t_rh[1]), Float64(rt.t_rh[2]))
            end

            r_h = j_half === nothing ? NaN : r_lagr[j_half, k]

            # Rotation inside the Lagrangian radii
            d = Vector{Float64}(undef, n_b)
            @inbounds for i in 1:n_b
                d[i] = sqrt(
                    (pos_b[1, i] - centre[1])^2 +
                    (pos_b[2, i] - centre[2])^2 +
                    (pos_b[3, i] - centre[3])^2,
                )
            end
            for j in 1:n_f
                sub = findall(≤(r_lagr[j, k]), d)
                length(sub) ≥ n_req || continue
                rot = rotation_analysis(
                    pos_b[:, sub],
                    vel_b[:, sub],
                    mass_b[sub];
                    spin_axis = ax,
                    n_min = settings.rotation_n_min,
                    nbins_max = settings.rotation_nbins_max,
                    n_null = settings.rotation_n_null,
                    seed = settings.msr_seed,
                    peebles = false,
                    r_h = r_h,
                )
                λr_radius[j, k] = rot.lambda_r
                λr_radius_floor[j, k] = rot.lambda_r_floor
            end

            # Rotation per initial-mass class
            lz_b = dot(ax, lb)
            for c in 1:n_c
                members = findall(==(c), cls)
                n_class[c, k] = length(members)
                lz_c = ax[1] * Lc[1, c] + ax[2] * Lc[2, c] + ax[3] * Lc[3, c]
                l_z_class[c, k] = lz_c
                l_z_class_fraction[c, k] = lz_b == 0 ? NaN : lz_c / lz_b
                length(members) ≥ n_req || continue
                rot = rotation_analysis(
                    pos_b[:, members],
                    vel_b[:, members],
                    mass_b[members];
                    spin_axis = ax,
                    n_min = Int(n_min_class),
                    nbins_max = settings.rotation_nbins_max,
                    n_null = settings.rotation_n_null,
                    seed = settings.msr_seed,
                    peebles = false,
                    r_h = r_h,
                )
                λr_class[c, k] = rot.lambda_r
                λr_class_floor[c, k] = rot.lambda_r_floor
            end
        end

        # Elapsed relaxation times, trapezoid on 1/t_rh
        for g in 1:2
            n_rh[g, k] =
                k == 1 ? 0.0 :
                n_rh[g, k - 1] + (t_nb[k] - t_nb[k - 1]) * 0.5 * (1 / t_rh_prev[g] + 1 / t_rh[g])
        end

        pos_prev = pos
        vel_prev = vel
        mass_prev = mass
        t_rh_prev = t_rh
    end

    @inbounds for k in 1:n_t, d in 1:3
        residual[d, k] =
            l_total[d, k] + l_removed[d, k] - l_added[d, k] + l_stellar[d, k] - l_remnant[d, k] -
            l_total[d, 1]
    end

    return AngularMomentumBudget(
        t_nb,
        t_myr,
        n_rh,
        l_total,
        l_removed,
        l_added,
        l_stellar,
        l_remnant,
        residual,
        l_scale,
        l_bound,
        axis,
        f,
        r_lagr,
        λr_radius,
        λr_radius_floor,
        edges,
        n_class,
        l_z_class,
        l_z_class_fraction,
        λr_class,
        λr_class_floor,
        external_field,
        Ω_frame,
        collect(Symbol, _DEPARTURE_CHANNELS),
        l_removed_channel,
        n_removed_channel,
    )
end

"""
    write_angular_momentum(path, b::AngularMomentumBudget) -> String

Write `b` as CSV, one line per snapshot (N-body units plus `time_myr`). A leading
comment line records `fractions`, `class_edges_solar`, the class of the external field,
the angular velocity of the frame of the snapshots and whether the vectors are on the
stored axes or on non-rotating ones (a linearised tide); the columns are the times,
`n_rh_1`, `n_rh_2`, the components of `l_total` (`lx`, `ly`, `lz`), `l_removed`,
`l_added`, `l_stellar`, `l_remnant`, `residual`, `l_scale`, `l_bound` and `axis`, then `r_lagr_j`, `lambda_r_j`,
`lambda_r_floor_j` per fraction `j` and `n_class_c`, `l_z_class_c`, `l_z_fraction_c`,
`lambda_r_class_c`, `lambda_r_class_floor_c` per class `c`, then the components of
`l_removed_channel` per channel `<ch>` of `b.channels` in order (`l_removed_<ch>_x`,
`l_removed_<ch>_y`, `l_removed_<ch>_z`: `l_removed_kick_x`, …, `l_removed_other_z`) and
the counts `n_removed_<ch>` (`n_removed_kick`, …, `n_removed_other`). Floats carry 12 significant
digits, non-finite values are empty cells. An existing file is backed up, never
overwritten. Returns `path`.

# Example
```julia
write_angular_momentum(joinpath(out_dir, "angular_momentum.csv"), b)
```
"""
function write_angular_momentum(path::AbstractString, b::AngularMomentumBudget)::String
    _backup_existing(path)
    n_f = length(b.fractions)
    n_c = size(b.n_class, 1)
    header = String[
        "time_nb",
        "time_myr",
        "n_rh_1",
        "n_rh_2",
        "lx",
        "ly",
        "lz",
        "l_removed_x",
        "l_removed_y",
        "l_removed_z",
        "l_added_x",
        "l_added_y",
        "l_added_z",
        "l_stellar_x",
        "l_stellar_y",
        "l_stellar_z",
        "l_remnant_x",
        "l_remnant_y",
        "l_remnant_z",
        "residual_x",
        "residual_y",
        "residual_z",
        "l_scale",
        "l_bound_x",
        "l_bound_y",
        "l_bound_z",
        "axis_x",
        "axis_y",
        "axis_z",
    ]
    for j in 1:n_f
        push!(header, "r_lagr_$j", "lambda_r_$j", "lambda_r_floor_$j")
    end
    for c in 1:n_c
        push!(
            header,
            "n_class_$c",
            "l_z_class_$c",
            "l_z_fraction_$c",
            "lambda_r_class_$c",
            "lambda_r_class_floor_$c",
        )
    end
    for ch in b.channels
        push!(header, "l_removed_$(ch)_x", "l_removed_$(ch)_y", "l_removed_$(ch)_z")
    end
    for ch in b.channels
        push!(header, "n_removed_$ch")
    end
    open(path, "w") do io
        println(
            io,
            "# fractions=",
            join(_csv_precise.(b.fractions), ";"),
            " class_edges_solar=",
            join(_csv_precise.(b.class_edges), ";"),
            " external_field=",
            String(b.external_field),
            " omega_frame=",
            _csv_precise(b.omega_frame),
            " axes=",
            b.omega_frame == 0 ? "stored" : "nonrotating",
        )
        println(io, join(header, ","))
        row = Vector{String}()
        sizehint!(row, length(header))
        for k in eachindex(b.time_nb)
            empty!(row)
            push!(row, _csv_precise(b.time_nb[k]), _csv_precise(b.time_myr[k]))
            push!(row, _csv_precise(b.n_rh[1, k]), _csv_precise(b.n_rh[2, k]))
            for m in (b.l_total, b.l_removed, b.l_added, b.l_stellar, b.l_remnant, b.residual)
                for d in 1:3
                    push!(row, _csv_precise(m[d, k]))
                end
            end
            push!(row, _csv_precise(b.l_scale[k]))
            for m in (b.l_bound, b.axis)
                for d in 1:3
                    push!(row, _csv_precise(m[d, k]))
                end
            end
            for j in 1:n_f
                push!(
                    row,
                    _csv_precise(b.r_lagr[j, k]),
                    _csv_precise(b.lambda_r_radius[j, k]),
                    _csv_precise(b.lambda_r_radius_floor[j, k]),
                )
            end
            for c in 1:n_c
                push!(
                    row,
                    string(b.n_class[c, k]),
                    _csv_precise(b.l_z_class[c, k]),
                    _csv_precise(b.l_z_class_fraction[c, k]),
                    _csv_precise(b.lambda_r_class[c, k]),
                    _csv_precise(b.lambda_r_class_floor[c, k]),
                )
            end
            for j in eachindex(b.channels), d in 1:3
                push!(row, _csv_precise(b.l_removed_channel[d, j, k]))
            end
            for j in eachindex(b.channels)
                push!(row, string(b.n_removed_channel[j, k]))
            end
            println(io, join(row, ","))
        end
    end
    return String(path)
end
