# =============================================================================
# Orientation of escape directions and pair orbit normals against the spin axis
# =============================================================================
# The direction of every escaper at its removal and the orbit normal of every bound pair,
# projected on the spin axis of the bound set, with isotropy statistics of the cosines.

"""Sample size from which the mean of an isotropic sample is taken as normally distributed."""
const _ISOTROPY_N_NORMAL = 30

"""Number of isotropic samples behind a probability below [`_ISOTROPY_N_NORMAL`](@ref), and their seed."""
const _ISOTROPY_DRAWS = 100_000
const _ISOTROPY_SEED = 0x6f7269656e74

"""
    orientation_statistics(cosines::AbstractVector{<:Real}) -> NamedTuple

First and second Legendre moments of a sample of direction cosines `c` against an axis, with
the fields

`n`; `mean_cos`, the mean of `c`, and `mean_p2`, the mean of `P₂(c) = (3c² − 1)/2`; for each
(`cos`, `p2`) the standard error `se_*` that an isotropic sample of this size has, the
ratio `z_* = mean/se_*`, the two-sided probability `p_*` that an isotropic sample of this
size has a mean at least as far from zero, and the standard error `se_sample_*` of the
sample itself.

For `c` uniform on [−1, 1] the variance of `c` is 1/3 and that of `P₂(c)` is 1/5, so
`se_cos = 1/√(3n)` and `se_p2 = 1/√(5n)`: errors of the hypothesis of isotropy, against
which `z` and `p` test it. `se_sample_*`, the standard deviation of the sample over √n
(`NaN` for `n < 2`), is the error of the measured mean. From $(_ISOTROPY_N_NORMAL) directions on
`p` is that of a normal distribution; below, where the distribution of the mean is not
normal (of two cosines near −0.95 the Gaussian reading gives 0.02, the exact value is
0.0025), it is the fraction among $(_ISOTROPY_DRAWS) isotropic samples drawn with a fixed
seed, at least `1/($(_ISOTROPY_DRAWS) + 1)`. A positive `mean_cos` means alignment with the axis, a
positive `mean_p2` concentration towards the axis (either sense), a negative one
concentration towards the plane perpendicular to it.

Non-finite entries are dropped; finite entries within 10⁻⁹ outside [−1, 1] are clamped.
`n` is the number of entries kept; for `n = 0` all other fields are `NaN`.

Throws `ArgumentError` for a finite entry with `|c| > 1 + 10⁻⁹`.

# Example
```julia
s = orientation_statistics([1.0, -1.0, 0.0, NaN])
(s.n, s.mean_cos, s.mean_p2)   # (3, 0.0, 0.5)
```
"""
function orientation_statistics(cosines::AbstractVector{<:Real})
    c = Float64[]
    for x in cosines
        isfinite(x) || continue
        abs(x) > 1 + 1e-9 &&
            throw(ArgumentError("orientation_statistics: direction cosine $x outside [−1, 1]"))
        push!(c, clamp(Float64(x), -1.0, 1.0))
    end
    n = length(c)
    p2 = _legendre2.(c)
    m1, m2 = n == 0 ? (NaN, NaN) : (sum(c) / n, sum(p2) / n)
    se1, se2 = n == 0 ? (NaN, NaN) : (1 / sqrt(3n), 1 / sqrt(5n))
    q1, q2 = _isotropy_probabilities(n, m1, m2)
    spread(v, m) = n < 2 ? NaN : sqrt(sum(x -> (x - m)^2, v) / (n - 1) / n)
    return (
        n = n,
        mean_cos = m1,
        se_cos = se1,
        z_cos = m1 / se1,
        p_cos = q1,
        se_sample_cos = spread(c, m1),
        mean_p2 = m2,
        se_p2 = se2,
        z_p2 = m2 / se2,
        p_p2 = q2,
        se_sample_p2 = spread(p2, m2),
    )
end

_legendre2(c::Float64)::Float64 = (3 * c^2 - 1) / 2

# Two-sided probabilities that the means of c and of P₂(c) of an isotropic sample of n
# directions are at least as far from zero as m1 and m2
function _isotropy_probabilities(n::Int, m1::Float64, m2::Float64)::NTuple{2,Float64}
    n == 0 && return (NaN, NaN)
    if n ≥ _ISOTROPY_N_NORMAL
        return (
            SpecialFunctions.erfc(abs(m1) * sqrt(3n) / sqrt(2)),
            SpecialFunctions.erfc(abs(m2) * sqrt(5n) / sqrt(2)),
        )
    end
    rng = Random.Xoshiro(_ISOTROPY_SEED)
    # a mean equal to the measured one up to rounding counts
    a1, a2 = abs(m1) * (1 - 1e-12), abs(m2) * (1 - 1e-12)
    k1 = k2 = 0
    for _ in 1:_ISOTROPY_DRAWS
        s1 = s2 = 0.0
        for _ in 1:n
            c = 2 * rand(rng) - 1
            s1 += c
            s2 += _legendre2(c)
        end
        k1 += abs(s1) ≥ n * a1
        k2 += abs(s2) ≥ n * a2
    end
    return ((k1 + 1) / (_ISOTROPY_DRAWS + 1), (k2 + 1) / (_ISOTROPY_DRAWS + 1))
end

"""
    escape_direction(rec::EscaperRecord) -> NTuple{3,Float64}

Unit vector of the position of an escaper at its removal, in the frame of the run,
`(cos θ cos φ, cos θ sin φ, sin θ)` with the azimuth `φ = rec.phi_deg` and the elevation
`θ = rec.theta_deg` (degrees). `(NaN, NaN, NaN)` when either angle is not finite.

# Example
```julia
escape_direction(rec)   # (0.0, 1.0, 0.0) for phi_deg = 90, theta_deg = 0
```
"""
function escape_direction(rec::EscaperRecord)::NTuple{3,Float64}
    φ = rec.phi_deg
    θ = rec.theta_deg
    (isfinite(φ) && isfinite(θ)) || return (NaN, NaN, NaN)
    cθ = cosd(θ)
    return (cθ * cosd(φ), cθ * sind(φ), sind(θ))
end

"""
    EscapeDirectionRow

Direction of one escaper against the spin axis of the bound set, from
[`escape_directions`](@ref).

| field | meaning | unit |
|---|---|---|
| `time_myr` | escape time | Myr |
| `name` | body name | — |
| `pair` | the record is the centre of mass of an escaping regularised pair | — |
| `kstar1`, `kstar2` | stellar type K* at escape; for a pair those of its components; `KSTAR_ABSENT` when unknown, and `kstar2` of a single body | — |
| `mass_msun` | mass | M☉ |
| `speed_kms` | escape velocity | km/s |
| `excess_energy` | specific energy at removal above the critical energy ([`escape_excess_energy`](@ref)); `NaN` when not available | mean specific kinetic energy of the cluster |
| `nx`, `ny`, `nz` | unit vector of the position at removal ([`escape_direction`](@ref)), on the axes of the budget (under a linearised tide those that do not rotate) | — |
| `k_axis` | snapshot whose spin axis is used, the last at or before the escape; 0 when none | — |
| `k_body` | snapshot the sense of the motion is taken from; 0 when none | — |
| `cos_spin` | cosine between the direction and the spin axis; `NaN` without an axis | — |
| `prograde` | +1 or −1, the sign of the body's angular momentum about the bound set along the spin axis in snapshot `k_body`; 0 when not available | — |
| `lambda_r`, `lambda_r_floor` | rotation parameter `λ_R` of the bound set inside its half-mass radius at `k_axis` and its value for a set without rotation: whether there is an axis | — |
| `cos_orbit` | cosine between the direction and the axis of the Galactic orbit, ẑ; `NaN` without a linearised tide | — |
| `prograde_orbit` | as `prograde`, against that axis; 0 without a linearised tide | — |
"""
Base.@kwdef struct EscapeDirectionRow
    time_myr::Float64
    name::Int
    pair::Bool
    kstar1::Int
    kstar2::Int
    mass_msun::Float64
    speed_kms::Float64
    excess_energy::Float64
    nx::Float64
    ny::Float64
    nz::Float64
    k_axis::Int
    k_body::Int
    cos_spin::Float64
    prograde::Int
    lambda_r::Float64
    lambda_r_floor::Float64
    cos_orbit::Float64
    prograde_orbit::Int
end

# Name → column of snapshot j, built once per snapshot
function _orientation_slots!(
    cache::Dict{Int,Dict{Int,Int}},
    snaps::AbstractVector{Snapshot},
    j::Int,
)::Dict{Int,Int}
    slots = get(cache, j, nothing)
    slots === nothing || return slots
    names = snaps[j].name
    new_slots = Dict{Int,Int}()
    sizehint!(new_slots, length(names))
    @inbounds for i in eachindex(names)
        new_slots[Int(names[i])] = i
    end
    cache[j] = new_slots
    return new_slots
end

# Centre of mass and mass-weighted mean velocity of the stars `stars` of `snap`;
# all NaN for an empty set or a vanishing mass
function _orientation_frame(snap::Snapshot, stars::AbstractVector{Int})::NTuple{6,Float64}
    M = 0.0
    cx = cy = cz = 0.0
    vx = vy = vz = 0.0
    @inbounds for i in stars
        m = Float64(snap.mass[i])
        M += m
        cx += m * Float64(snap.pos[1, i])
        cy += m * Float64(snap.pos[2, i])
        cz += m * Float64(snap.pos[3, i])
        vx += m * Float64(snap.vel[1, i])
        vy += m * Float64(snap.vel[2, i])
        vz += m * Float64(snap.vel[3, i])
    end
    M > 0 || return (NaN, NaN, NaN, NaN, NaN, NaN)
    return (cx / M, cy / M, cz / M, vx / M, vy / M, vz / M)
end

# Columns of the bodies behind an escaper record in snapshot `slots`: the body, or both
# components of an escaping pair; empty when one is missing
function _escaper_columns(slots::Dict{Int,Int}, names::NTuple{2,Int})::Vector{Int}
    cols = Int[]
    for name in names
        name == 0 && continue
        i = get(slots, name, 0)
        i == 0 && return Int[]
        push!(cols, i)
    end
    return cols
end

# Position and velocity of the centre of mass of the stars `cols` relative to the frame
# `(c, v̄)`, the velocity in the non-rotating frame: (v − v̄) + Ω ẑ × (x − c)
function _relative_state(
    snap::Snapshot,
    cols::AbstractVector{Int},
    frame::NTuple{6,Float64},
    Ω::Float64,
)
    cx, cy, cz, vx, vy, vz = _orientation_frame(snap, cols)
    x = (cx - frame[1], cy - frame[2], cz - frame[3])
    v = (vx - frame[4] - Ω * x[2], vy - frame[5] + Ω * x[1], vz - frame[6])
    return x, v
end

# A vector of the stored axes of a snapshot at time t [NB] on the axes of the budget: turned by
# Ω t about z under a linearised tide (as `angular_momentum_budget` turns its vectors), as it is
# otherwise
function _turn(v::NTuple{3,Float64}, Ω::Float64, t::Float64)::NTuple{3,Float64}
    Ω == 0 && return v
    sφ, cφ = sincos(Ω * t)
    return (cφ * v[1] - sφ * v[2], sφ * v[1] + cφ * v[2], v[3])
end

# The class of the field must be that of the budget: its axes are those of that class
function _check_field(budget::AngularMomentumBudget, external_field::Symbol, who::AbstractString)
    budget.external_field === external_field || throw(
        ArgumentError(
            "$who: external_field = :$external_field, but the budget was formed for " *
            ":$(budget.external_field); its axis is on the axes of that class",
        ),
    )
    return nothing
end

_cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

"""
    escape_directions(escapers::AbstractVector{EscaperRecord},
                      snaps::AbstractVector{Snapshot},
                      bound_sets::AbstractVector{BoundSet},
                      budget::AngularMomentumBudget;
                      escaped_binaries = EscapedBinaryRecord[],
                      external_field::Symbol = :none,
                      n_zero = nparticles(snaps[1])) -> Vector{EscapeDirectionRow}

Direction of every escaper against the spin axis of the bound set, one
[`EscapeDirectionRow`](@ref) per record of `escapers`, in their order.

The direction is the unit vector of the position at removal ([`escape_direction`](@ref)).
The axis is `budget.axis[:, k]` of the last snapshot `k` at or before the escape time `t`
(`budget.time_myr[k] ≤ t + 10⁻⁵ max(1, |t|)`), `k_axis = 0` when there is none; `cos_spin`
is the projection of the direction on it, and `lambda_r`, `lambda_r_floor` are the rotation
parameter of the bound set inside its half-mass radius there and its floor.

The sense of the escaper's motion is the sign of `l · axis` in snapshot `k_body`, with `l`
its angular momentum per unit mass about the centre of mass and the mass-weighted mean
velocity of the bound set `bound_sets[k_body].stars` and the axis of that snapshot: +1 for a
body that moved in the sense of the rotation of the bound set before it left, −1 against it, 0
when there is no such snapshot, or its bound set is empty or its axis not finite. `k_body` is the
last snapshot at or before the removal that still holds the body (the engine removes
an escaper before it writes the snapshot of the same time, so that this is usually
`k_axis − 1`). Under a linearised tide (`external_field = :linearised`) it is the last one in
which the body is inside the tidal radius of the header: the engine removes a body at twice
that radius, where the shear of the tide has set its angular momentum.

Under a linearised tide the snapshots are stored in the frame that rotates with the Galactic
orbit (`budget.omega_frame`). As the budget does for its axis, every vector is then taken in the
non-rotating frame and turned onto the axes of the run at t = 0: the velocities `v + Ω ẑ × r`,
the direction written at the removal by `Ω t_esc`, the angular momentum of snapshot `k` by
`Ω t_k`; a record without its N-body time takes `t_esc` from its time in Myr and the time
unit of the snapshots. `external_field` has to be the class the budget was formed for. `cos_orbit` and
`prograde_orbit` refer direction and sense to ẑ, the axis of the Galactic orbit, which exists
for a cluster without rotation as well.

Under a linearised tide the escapers leave through the Lagrange points in the orbital plane,
and the term `Ω r⊥²` of the frame counts for the sense: isotropy and an even split of senses
are not expected there whatever the rotation, against either axis. A departure from them is
evidence of alignment with the spin only beside the same statistic of a model without rotation.

A record whose name exceeds `n_zero`, the engine's `NZERO`, is the centre of mass of an
escaping regularised pair (`n_zero` plus the name of its first component): the stellar types are
those of the components in `escaped_binaries` ([`read_escaped_binary_log`](@ref), same names
and time), and the sense is that of their centre of mass. The type written in `esc.11` for
such a record is the state code of the pair and is not used. A pair that the engine does not
regularise leaves as two bodies and gives two rows with nearly the same direction.

`snaps`, `bound_sets` and `budget` are those of [`angular_momentum_budget`](@ref).
`excess_energy` is [`escape_excess_energy`](@ref) of the record under `external_field`
([`tidal_mode`](@ref)).

Throws `ArgumentError` unless the snapshots, the bound sets and the budget have one
length.

# Example
```julia
rows = escape_directions(read_escapers(path), snaps, bsets, budget)
escape_direction_summary(rows)
```
"""
function escape_directions(
    escapers::AbstractVector{EscaperRecord},
    snaps::AbstractVector{Snapshot},
    bound_sets::AbstractVector{BoundSet},
    budget::AngularMomentumBudget;
    escaped_binaries::AbstractVector{EscapedBinaryRecord} = EscapedBinaryRecord[],
    external_field::Symbol = :none,
    n_zero::Integer = isempty(snaps) ? 0 : nparticles(snaps[1]),
)::Vector{EscapeDirectionRow}
    n_t = length(budget.time_myr)
    (length(snaps) == n_t && length(bound_sets) == n_t) || throw(
        ArgumentError(
            "escape_directions: $(length(snaps)) snapshots, $(length(bound_sets)) bound sets " *
            "and $n_t budget columns",
        ),
    )
    t_axis = budget.time_myr
    issorted(t_axis) ||
        throw(ArgumentError("escape_directions: the snapshots are not in time order"))
    _check_field(budget, external_field, "escape_directions")
    Ω = budget.omega_frame
    tide = external_field === :linearised
    f_half = findfirst(≈(0.5), budget.fractions)
    slot_cache = Dict{Int,Dict{Int,Int}}()
    frames = Dict{Int,NTuple{6,Float64}}()
    pairs_of = Dict{Int,Vector{EscapedBinaryRecord}}()
    for b in escaped_binaries
        push!(get!(pairs_of, b.name1, EscapedBinaryRecord[]), b)
    end
    rows = Vector{EscapeDirectionRow}(undef, length(escapers))
    for (q, rec) in enumerate(escapers)
        # the direction is written on the axes of the run at the removal
        n = _turn(escape_direction(rec), Ω, Ω == 0 ? 0.0 : _escape_time_nb(rec, t_axis, snaps))
        is_pair = rec.name > n_zero
        names = (rec.name, 0)
        kstar1, kstar2 = rec.stellar_type, KSTAR_ABSENT
        if is_pair
            kstar1 = KSTAR_ABSENT
            names = (0, 0)
            for b in get(pairs_of, rec.name - Int(n_zero), EscapedBinaryRecord[])
                isapprox(b.time_nb, rec.time_nb; atol = 1e-5 * max(1.0, abs(b.time_nb))) || continue
                names = (b.name1, b.name2)
                kstar1, kstar2 = b.kstar1, b.kstar2
            end
        end
        t = rec.time_myr
        k_axis = isfinite(t) ? searchsortedlast(t_axis, t + 1e-5 * max(1.0, abs(t))) : 0
        k_body, prograde, prograde_orbit = 0, 0, 0
        for k in (any(!=(0), names) ? (k_axis:-1:1) : (1:0))
            cols = _escaper_columns(_orientation_slots!(slot_cache, snaps, k), names)
            isempty(cols) && continue
            stars = bound_sets[k].stars
            if isempty(stars)
                # no centre: without a tide the snapshot is the one of the body all the same
                tide && continue
                k_body = k
                break
            end
            frame = get!(() -> _orientation_frame(snaps[k], stars), frames, k)
            x, v = _relative_state(snaps[k], cols, frame, Ω)
            tide && sqrt(sum(abs2, x)) > _header_tidal_radius(snaps[k]) && continue
            k_body = k
            l = _turn(_cross(x, v), Ω, time_nb(snaps[k].header))
            sense(axis) = (c = sum(l .* axis); isfinite(c) ? Int(sign(c)) : 0)
            prograde = sense(ntuple(d -> budget.axis[d, k], 3))
            tide && (prograde_orbit = sense((0.0, 0.0, 1.0)))
            break
        end
        rows[q] = EscapeDirectionRow(;
            time_myr = t,
            name = rec.name,
            pair = is_pair,
            kstar1,
            kstar2,
            mass_msun = rec.mass_solar,
            speed_kms = rec.velocity_kms,
            excess_energy = escape_excess_energy(rec; external_field),
            nx = n[1],
            ny = n[2],
            nz = n[3],
            k_axis,
            k_body,
            cos_spin = k_axis == 0 ? NaN : sum(n .* ntuple(d -> budget.axis[d, k_axis], 3)),
            prograde,
            lambda_r = _half_mass_value(budget.lambda_r_radius, f_half, k_axis),
            lambda_r_floor = _half_mass_value(budget.lambda_r_radius_floor, f_half, k_axis),
            cos_orbit = tide ? n[3] : NaN,
            prograde_orbit,
        )
    end
    return rows
end

# N-body time of a removal: that of the record, else its time in Myr over the time unit of
# the series; NaN when no snapshot has a time after zero
function _escape_time_nb(
    rec::EscaperRecord,
    t_axis::Vector{Float64},
    snaps::AbstractVector{Snapshot},
)::Float64
    isfinite(rec.time_nb) && return rec.time_nb
    for k in eachindex(snaps)
        τ = time_nb(snaps[k].header)
        τ > 0 && t_axis[k] > 0 && return rec.time_myr * τ / t_axis[k]
    end
    return NaN
end

"""
NZERO of a run, the offset of the names of KS centres of mass: from the input echo of the
stdout capture, else the number of stars of the first snapshot.
"""
_run_nzero(results::Dict{Symbol,Any})::Int =
    haskey(results, :diagnostics) && results[:diagnostics].nzero > 0 ? results[:diagnostics].nzero :
    nparticles(results[:snapshots][1])

"""Records of `escbin.31` in `sim_dir`; none when the run wrote no such file."""
function _escaped_binaries(sim_dir::AbstractString)::Vector{EscapedBinaryRecord}
    path = joinpath(sim_dir, "escbin.31")
    return isfile(path) ? read_escaped_binary_log(path) : EscapedBinaryRecord[]
end

"""Mean of the finite entries of `v`, `NaN` without one."""
function _finite_mean(v::AbstractVector{Float64})::Float64
    w = filter(isfinite, v)
    return isempty(w) ? NaN : sum(w) / length(w)
end

_half_mass_value(m::Matrix{Float64}, f::Union{Nothing,Int}, k::Int)::Float64 =
    (f === nothing || k == 0) ? NaN : m[f, k]

# Tidal radius [NB] of the snapshot header, its fifth value; infinite when the header has none
function _header_tidal_radius(snap::Snapshot)::Float64
    params = snap.header.params
    r = length(params) ≥ 5 ? Float64(params[5]) : 0.0
    return isfinite(r) && r > 0 ? r : Inf
end

"""Classes of [`escape_direction_summary`](@ref), in their order."""
const _ESCAPE_CLASSES =
    (:all, :luminous, :white_dwarf, :neutron_star, :black_hole, :pair, :black_hole_pair)

# Membership of a row in a class of escape_direction_summary
function _escape_class_member(class::Symbol, r::EscapeDirectionRow)::Bool
    class === :all && return true
    class === :pair && return r.pair
    class === :black_hole_pair && return r.pair && r.kstar1 == 14 && r.kstar2 == 14
    r.pair && return false
    k = r.kstar1
    class === :luminous && return 0 ≤ k ≤ 9
    class === :white_dwarf && return 10 ≤ k ≤ 12
    class === :neutron_star && return k == 13
    class === :black_hole && return k == 14
    return false
end

# Fraction of +1 among the signs, its error for an even split, and the two-sided exact
# binomial probability of a split at least as uneven
function _sense_statistics(signs)
    n_pro, n_retro = count(==(1), signs), count(==(-1), signs)
    m = n_pro + n_retro
    m == 0 && return (n_pro, n_retro, NaN, NaN, NaN)
    k = min(n_pro, n_retro)
    # P(X ≤ k) + P(X ≥ m − k) for X ~ B(m, 1/2); the two tails overlap for an even split
    tail = SpecialFunctions.beta_inc(Float64(m - k), Float64(k + 1), 0.5)[1]
    return (n_pro, n_retro, n_pro / m, 0.5 / sqrt(m), min(1.0, 2 * tail))
end

function _escape_class_summary(rows::AbstractVector{EscapeDirectionRow}, class::Symbol)
    r = filter(x -> _escape_class_member(class, x), rows)
    s = orientation_statistics([x.cos_spin for x in r])
    o = orientation_statistics([x.cos_orbit for x in r])
    n_pro, n_retro, f, se, p = _sense_statistics([x.prograde for x in r])
    o_pro, o_retro, fo, seo, po = _sense_statistics([x.prograde_orbit for x in r])
    used = filter(x -> isfinite(x.cos_spin), r)
    return (
        class = class,
        s...,
        n_prograde = n_pro,
        n_retrograde = n_retro,
        prograde_fraction = f,
        se_prograde = se,
        p_prograde = p,
        mean_lambda_r = _finite_mean([x.lambda_r for x in used]),
        mean_lambda_r_floor = _finite_mean([x.lambda_r_floor for x in used]),
        n_orbit = o.n,
        mean_cos_orbit = o.mean_cos,
        p_cos_orbit = o.p_cos,
        mean_p2_orbit = o.mean_p2,
        p_p2_orbit = o.p_p2,
        n_prograde_orbit = o_pro,
        n_retrograde_orbit = o_retro,
        prograde_fraction_orbit = fo,
        se_prograde_orbit = seo,
        p_prograde_orbit = po,
    )
end

"""
    escape_direction_summary(rows::AbstractVector{EscapeDirectionRow}) -> Vector{<:NamedTuple}

Isotropy statistics of the escape directions of [`escape_directions`](@ref), one
NamedTuple per class, in the order `:all` (every row), `:luminous` (single bodies of stellar
types 0–9), `:white_dwarf` (10–12), `:neutron_star` (13), `:black_hole` (14), `:pair` (centres
of mass of escaping pairs) and `:black_hole_pair` (of two black holes), with the fields

- `class` and the [`orientation_statistics`](@ref) of the `cos_spin` of the class;
- `n_prograde`, `n_retrograde` (rows with `prograde` +1 and −1), `prograde_fraction`
  (`n_prograde` over their sum `m`), `se_prograde = 0.5/√m`, the error of the fraction for an even
  split, and `p_prograde`, the two-sided binomial probability of a split at least as uneven;
- `mean_lambda_r`, `mean_lambda_r_floor`: the rotation parameter of the bound set inside its
  half-mass radius and its floor, averaged over the rows with a `cos_spin` and a value (a set
  with too few members inside the radius has none). With the two equal the cluster has no
  measured rotation, and cosines against its axis say nothing;
- `n_orbit`, `mean_cos_orbit`, `p_cos_orbit`, `mean_p2_orbit`, `p_p2_orbit`, `n_prograde_orbit`,
  `n_retrograde_orbit`, `prograde_fraction_orbit`, `se_prograde_orbit`, `p_prograde_orbit`: the
  same against the axis of the Galactic orbit, for a linearised tide.

Fields without a row are `NaN`. The classes are nested (`:all` holds the others), and the
summary gives up to six probabilities per class: the smallest of them overstates the evidence
by about the number of tests looked at. Under a linearised tide see the caution in
[`escape_directions`](@ref).

# Example
```julia
s = escape_direction_summary(escape_directions(escapers, snaps, bsets, budget))
s[5].mean_cos, s[5].p_cos   # alignment of the black-hole escapers with the spin axis
```
"""
escape_direction_summary(rows::AbstractVector{EscapeDirectionRow}) =
    [_escape_class_summary(rows, class) for class in _ESCAPE_CLASSES]

"""
    BinaryOrientationRow

Orbit normal of one bound pair against the spin axis of the bound set at one snapshot,
from [`binary_orientations`](@ref).

| field | meaning | unit |
|---|---|---|
| `name1`, `name2` | component names, `name1 < name2` | — |
| `epoch` | `:first` or `:last`, the first or the last snapshot of the pair that qualifies | — |
| `k` | index of the snapshot | — |
| `time_myr` | its time | Myr |
| `kstar1`, `kstar2` | stellar types of the components (`KSTAR_ABSENT` when unknown) | — |
| `m1_msun`, `m2_msun` | masses of the components | M☉ |
| `a_au`, `e` | semi-major axis and eccentricity from the relative state in the snapshot; `NaN` when that is not bound | au, — |
| `lx`, `ly`, `lz` | unit vector of the relative orbital angular momentum, on the axes of the budget | — |
| `cos_spin` | cosine between the normal and the spin axis; `NaN` without an axis | — |
| `cos_orbit` | cosine between the normal and the axis of the Galactic orbit; `NaN` without a linearised tide | — |
| `angle_error_rad` | uncertainty of the direction of the normal from the single precision of the snapshot | rad |
| `lambda_r`, `lambda_r_floor` | rotation parameter of the bound set inside its half-mass radius and its floor | — |
| `hierarchy` | the pair is the inner pair of a merged hierarchy, whose relative state is the one it had at the merger | — |
| `n_snapshots` | snapshots of the pair that qualify | — |
"""
Base.@kwdef struct BinaryOrientationRow
    name1::Int
    name2::Int
    epoch::Symbol
    k::Int
    time_myr::Float64
    kstar1::Int
    kstar2::Int
    m1_msun::Float64
    m2_msun::Float64
    a_au::Float64
    e::Float64
    lx::Float64
    ly::Float64
    lz::Float64
    cos_spin::Float64
    cos_orbit::Float64
    angle_error_rad::Float64
    lambda_r::Float64
    lambda_r_floor::Float64
    hierarchy::Bool
    n_snapshots::Int
end

# Name pairs (min, max) of the inner pairs of the merged hierarchies of `snap`
function _merged_inner_pairs(snap::Snapshot)::Set{Tuple{Int,Int}}
    out = Set{Tuple{Int,Int}}()
    isempty(snap.pair_name) && return out
    n_ks = 2 * snap.npairs
    claimed = falses(length(snap.mass))
    for p in 1:(snap.npairs)
        (snap.pair_name[p] < 0 && snap.mass[2p - 1] != 0) || continue
        j = _bpop_second_inner(snap, p, n_ks, claimed)
        j == 0 && continue
        claimed[j] = true
        push!(out, minmax(Int(snap.name[2p - 1]), Int(snap.name[j])))
    end
    return out
end

# Largest spacing of Float32 among the components of columns i1 and i2 of `a`
_spacing(a::Matrix{Float32}, i1::Int, i2::Int)::Float64 =
    maximum(d -> Float64(max(eps(a[d, i1]), eps(a[d, i2]))), 1:3)

"""
    binary_orientations(spans::AbstractVector{BoundSpan}, snaps::AbstractVector{Snapshot},
                        budget::AngularMomentumBudget; type_epochs = nothing,
                        kstar::Union{Nothing,Integer} = 14, external_field = :none)
        -> Vector{BinaryOrientationRow}

Orbit normals of the distinct bound pairs of [`bound_spans`](@ref) against the spin axis of
the bound set: for every pair of names one [`BinaryOrientationRow`](@ref) at the first
snapshot that qualifies (`epoch = :first`) and one at the last (`epoch = :last`), in the order of
first appearance. A snapshot qualifies when it lies in a span of the pair, holds both
bodies with a mass and a nonzero relative angular momentum, and, with `type_epochs`
([`stellar_type_epochs`](@ref)) and an integer `kstar`, both are of type `kstar` at its time
(black-hole pairs by default). So the first row of a pair of stars that become black
holes is the first snapshot at which both are black holes. A pair with one such snapshot has
both rows, the same one twice: left out of `:last`, the sample there would be one of
long-lived pairs. `kstar = nothing`, `type_epochs = nothing` or an empty `type_epochs` takes
every pair.

The normal is `l/|l|` with `l = r × v`, `r` and `v` the relative position and velocity of
`name1` with respect to `name2`; under a linearised tide (`external_field`, the class the budget
was formed for) the velocity is that of the non-rotating frame and the normal is turned by
`Ω t_k` onto the axes of the budget. Exchanging the bodies leaves `l` unchanged. `cos_spin` is its
projection on `budget.axis[:, k]` ([`angular_momentum_budget`](@ref)), `cos_orbit` that on ẑ.

A snapshot stores positions and velocities in single precision, with the spacings `s_x` and `s_v`
at the largest component of the two bodies. The normal is then uncertain by about

    angle_error_rad = √((s_x |v|)² + (s_v |r|)²) / |r × v| ,

which exceeds `s_x/|r|` by the factor 1/sin ψ between `r` and `v` (1 at the apsides, at most
1/√(1 − e²) at r = a, 2.3 for e = 0.9): tight and eccentric pairs far from the origin carry no
orientation.
The inner pair of a merged hierarchy is written with the relative state it had when the
hierarchy formed; `hierarchy` marks it.

Throws `ArgumentError` unless `snaps` and `budget` have one length, or when a span
refers to a snapshot outside `snaps`.

# Example
```julia
epochs = stellar_type_epochs(read_all_stellar_evolution(dir), read_all_binary_evolution(dir))
rows = binary_orientations(bound_spans(snaps), snaps, budget; type_epochs = epochs)
binary_orientation_summary(rows)
```
"""
function binary_orientations(
    spans::AbstractVector{BoundSpan},
    snaps::AbstractVector{Snapshot},
    budget::AngularMomentumBudget;
    type_epochs = nothing,
    kstar::Union{Nothing,Integer} = 14,
    external_field::Symbol = :none,
)::Vector{BinaryOrientationRow}
    n_t = length(budget.time_myr)
    length(snaps) == n_t || throw(
        ArgumentError("binary_orientations: $(length(snaps)) snapshots and $n_t budget columns"),
    )
    # distinct pairs in the order of their first span, with the snapshots of all their spans
    order = Tuple{Int,Int}[]
    members = Dict{Tuple{Int,Int},Vector{Int}}()
    for sp in spans
        (sp.j_first in eachindex(snaps) && sp.j_last in eachindex(snaps)) || throw(
            ArgumentError(
                "binary_orientations: span ($(sp.name1), $(sp.name2)) refers to snapshots " *
                "$(sp.j_first)–$(sp.j_last) outside 1:$(length(snaps))",
            ),
        )
        pair = minmax(sp.name1, sp.name2)
        haskey(members, pair) || push!(order, pair)
        append!(get!(members, pair, Int[]), (sp.j_first):(sp.j_last))
    end
    _check_field(budget, external_field, "binary_orientations")
    # an empty list of epochs (a run without stellar evolution files) is no list of types
    select = kstar !== nothing && type_epochs !== nothing && !isempty(type_epochs)
    slot_cache = Dict{Int,Dict{Int,Int}}()
    inner_cache = Dict{Int,Set{Tuple{Int,Int}}}()
    f_half = findfirst(≈(0.5), budget.fractions)
    type_at(name, k) = first(_stellar_type_at_epoch(type_epochs, name, time_nb(snaps[k].header)))
    function qualifies(pair, k)
        slots = _orientation_slots!(slot_cache, snaps, k)
        i1, i2 = get(slots, pair[1], 0), get(slots, pair[2], 0)
        (i1 > 0 && i2 > 0 && snaps[k].mass[i1] > 0 && snaps[k].mass[i2] > 0) || return false
        (select && !(type_at(pair[1], k) == kstar == type_at(pair[2], k))) && return false
        return _pair_orbit(snaps[k], i1, i2, external_field).l > 0
    end
    rows = BinaryOrientationRow[]
    for pair in order
        ks = filter(k -> qualifies(pair, k), sort!(unique!(members[pair])))
        isempty(ks) && continue
        for (epoch, k) in ((:first, first(ks)), (:last, last(ks)))
            snap = snaps[k]
            h = snap.header
            slots = _orientation_slots!(slot_cache, snaps, k)
            i1, i2 = slots[pair[1]], slots[pair[2]]
            orbit = _pair_orbit(snap, i1, i2, external_field)
            normal = _turn(orbit.normal, budget.omega_frame, time_nb(h))
            inner = get!(() -> _merged_inner_pairs(snap), inner_cache, k)
            push!(
                rows,
                BinaryOrientationRow(;
                    name1 = pair[1],
                    name2 = pair[2],
                    epoch,
                    k,
                    time_myr = time_myr(h),
                    kstar1 = type_at(pair[1], k),
                    kstar2 = type_at(pair[2], k),
                    m1_msun = Float64(snap.mass[i1]) * zmbar(h),
                    m2_msun = Float64(snap.mass[i2]) * zmbar(h),
                    a_au = orbit.a * rbar(h) * _IMBH_AU_PER_PC,
                    e = orbit.e,
                    lx = normal[1],
                    ly = normal[2],
                    lz = normal[3],
                    cos_spin = sum(normal .* ntuple(d -> budget.axis[d, k], 3)),
                    cos_orbit = external_field === :linearised ? normal[3] : NaN,
                    angle_error_rad = orbit.angle_error,
                    lambda_r = _half_mass_value(budget.lambda_r_radius, f_half, k),
                    lambda_r_floor = _half_mass_value(budget.lambda_r_radius_floor, f_half, k),
                    hierarchy = pair in inner,
                    n_snapshots = length(ks),
                ),
            )
        end
    end
    return rows
end

# Relative orbit of the stars i1 and i2 of `snap` [NB]: |r × v|, the unit normal and its
# uncertainty, semi-major axis and eccentricity (NaN when unbound)
function _pair_orbit(snap::Snapshot, i1::Int, i2::Int, external_field::Symbol)
    r = ntuple(d -> Float64(snap.pos[d, i1]) - Float64(snap.pos[d, i2]), 3)
    # relative velocity in the non-rotating frame: Δv + Ω ẑ × Δx
    Ω = _frame_rotation(snap, external_field)
    u = ntuple(d -> Float64(snap.vel[d, i1]) - Float64(snap.vel[d, i2]), 3)
    v = (u[1] - Ω * r[2], u[2] + Ω * r[1], u[3])
    lv = _cross(r, v)
    l, rr, vv = sqrt(sum(abs2, lv)), sqrt(sum(abs2, r)), sqrt(sum(abs2, v))
    l > 0 || return (; l, normal = (NaN, NaN, NaN), angle_error = NaN, a = NaN, e = NaN)
    M = Float64(snap.mass[i1]) + Float64(snap.mass[i2])
    h = vv^2 / 2 - M / rr
    a, e = h < 0 ? (-M / 2h, sqrt(max(0.0, 1 + 2 * h * l^2 / M^2))) : (NaN, NaN)
    s_x, s_v = _spacing(snap.pos, i1, i2), _spacing(snap.vel, i1, i2)
    return (; l, normal = lv ./ l, angle_error = hypot(s_x * vv, s_v * rr) / l, a, e)
end

function _binary_epoch_summary(
    rows::AbstractVector{BinaryOrientationRow},
    epoch::Symbol,
    max_angle_error::Float64,
)
    r = filter(x -> x.epoch === epoch, rows)
    used =
        filter(x -> isfinite(x.cos_spin) && x.angle_error_rad ≤ max_angle_error && !x.hierarchy, r)
    bodies = Dict{Int,Int}()
    for x in used, name in (x.name1, x.name2)
        bodies[name] = get(bodies, name, 0) + 1
    end
    s = orientation_statistics([x.cos_spin for x in used])
    o = orientation_statistics([x.cos_orbit for x in used])
    return (
        epoch = epoch,
        n_pairs = length(r),
        n_hierarchy = count(x -> x.hierarchy, r),
        n_used = length(used),
        n_shared = count(x -> bodies[x.name1] > 1 || bodies[x.name2] > 1, used),
        max_angle_error = max_angle_error,
        s...,
        mean_lambda_r = _finite_mean([x.lambda_r for x in used]),
        mean_lambda_r_floor = _finite_mean([x.lambda_r_floor for x in used]),
        n_orbit = o.n,
        mean_cos_orbit = o.mean_cos,
        p_cos_orbit = o.p_cos,
        mean_p2_orbit = o.mean_p2,
        p_p2_orbit = o.p_p2,
    )
end

"""
    binary_orientation_summary(rows::AbstractVector{BinaryOrientationRow};
                               max_angle_error::Real = 0.1) -> Vector{<:NamedTuple}

Isotropy statistics of the orbit normals of [`binary_orientations`](@ref), one NamedTuple
for `epoch = :first` and one for `:last`, with the fields

- `epoch`; `n_pairs`, its rows; `n_hierarchy`, those that are the inner pair of a merged
  hierarchy; `n_used`, those with a finite `cos_spin` and `angle_error_rad ≤ max_angle_error`
  that are none; `n_shared`, the pairs used that have a body in common with another one
  (their normals are not independent, so that the probabilities are too small);
  `max_angle_error` [rad];
- the [`orientation_statistics`](@ref) of the `cos_spin` of the rows used;
- `mean_lambda_r`, `mean_lambda_r_floor`, the rotation parameter of the bound set inside its
  half-mass radius and its floor, averaged over them;
- `n_orbit`, `mean_cos_orbit`, `p_cos_orbit`, `mean_p2_orbit`, `p_p2_orbit`: the same against
  the axis of the Galactic orbit, for a linearised tide.

Throws `ArgumentError` unless `max_angle_error` is finite and > 0.

# Example
```julia
s = binary_orientation_summary(rows; max_angle_error = 0.05)
s[1].mean_cos, s[1].p_cos   # alignment of the pairs with the spin axis when they were found
```
"""
function binary_orientation_summary(
    rows::AbstractVector{BinaryOrientationRow};
    max_angle_error::Real = 0.1,
)
    (isfinite(max_angle_error) && max_angle_error > 0) || throw(
        ArgumentError(
            "binary_orientation_summary: max_angle_error must be finite and > 0; " *
            "got $max_angle_error",
        ),
    )
    mae = Float64(max_angle_error)
    return [_binary_epoch_summary(rows, epoch, mae) for epoch in (:first, :last)]
end

"""
    write_escape_directions(path, rows::AbstractVector{EscapeDirectionRow}) -> String

Write the rows of [`escape_directions`](@ref) as CSV, one column per field of
[`EscapeDirectionRow`](@ref) in declaration order (non-finite values as empty cells).
An existing file is backed up, never overwritten. Returns the path.

# Example
```julia
write_escape_directions(joinpath(out_dir, "escape_directions.csv"), rows)
```
"""
write_escape_directions(path::AbstractString, rows::AbstractVector{EscapeDirectionRow})::String =
    _bpop_write_rows(path, rows)

"""
    write_escape_direction_summary(path, rows::AbstractVector) -> String

Write the rows of [`escape_direction_summary`](@ref) as CSV, one column per field in
order (the class by its name, non-finite values as empty cells). An existing file is
backed up, never overwritten. Returns the path.

# Example
```julia
write_escape_direction_summary(joinpath(out_dir, "escape_direction_summary.csv"), s)
```
"""
write_escape_direction_summary(path::AbstractString, rows::AbstractVector)::String =
    _bpop_write_rows(path, rows)

"""
    write_binary_orientations(path, rows::AbstractVector{BinaryOrientationRow}) -> String

Write the rows of [`binary_orientations`](@ref) as CSV, one column per field of
[`BinaryOrientationRow`](@ref) in declaration order (the epoch by its name, non-finite
values as empty cells). An existing file is backed up, never overwritten. Returns the
path.

# Example
```julia
write_binary_orientations(joinpath(out_dir, "binary_orientations.csv"), rows)
```
"""
write_binary_orientations(
    path::AbstractString,
    rows::AbstractVector{BinaryOrientationRow},
)::String = _bpop_write_rows(path, rows)

"""
    write_binary_orientation_summary(path, rows::AbstractVector) -> String

Write the rows of [`binary_orientation_summary`](@ref) as CSV, one column per field in
order (the epoch by its name, non-finite values as empty cells). An existing file is
backed up, never overwritten. Returns the path.

# Example
```julia
write_binary_orientation_summary(joinpath(out_dir, "binary_orientation_summary.csv"), s)
```
"""
write_binary_orientation_summary(path::AbstractString, rows::AbstractVector)::String =
    _bpop_write_rows(path, rows)
