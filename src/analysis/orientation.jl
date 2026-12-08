# =============================================================================
# Orientation of escape directions and pair orbit normals against the spin axis
# =============================================================================
# The direction of every escaper at its removal and the orbit normal of every bound pair,
# projected on the spin axis of the bound set, with isotropy statistics of the cosines.

"""
    orientation_statistics(cosines::AbstractVector{<:Real})
        -> NamedTuple{(:n, :mean_cos, :se_cos, :z_cos, :mean_p2, :se_p2, :z_p2)}

First and second Legendre moments of a sample of direction cosines `c` against an axis:
`mean_cos` the mean of `c` and `mean_p2` the mean of `P₂(c) = (3c² − 1)/2`, with their
standard errors and the ratios `z_cos = mean_cos/se_cos`, `z_p2 = mean_p2/se_p2`.

The standard errors are those of an isotropic sample: for `c` uniform on [−1, 1] the
variance of `c` is 1/3 and that of `P₂(c)` is 1/5, so `se_cos = 1/√(3n)` and
`se_p2 = 1/√(5n)`, and the z values measure the departure from isotropy in units of the
isotropic scatter. A positive `z_cos` means alignment with the axis, a positive `z_p2`
concentration towards the axis (either sense), a negative `z_p2` concentration towards
the plane perpendicular to it.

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
    n = 0
    s_cos = 0.0
    s_p2 = 0.0
    for x in cosines
        c = Float64(x)
        isfinite(c) || continue
        abs(c) > 1 + 1e-9 &&
            throw(ArgumentError("orientation_statistics: direction cosine $c outside [−1, 1]"))
        c = clamp(c, -1.0, 1.0)
        n += 1
        s_cos += c
        s_p2 += (3 * c^2 - 1) / 2
    end
    if n == 0
        return (
            n = 0,
            mean_cos = NaN,
            se_cos = NaN,
            z_cos = NaN,
            mean_p2 = NaN,
            se_p2 = NaN,
            z_p2 = NaN,
        )
    end
    mean_cos = s_cos / n
    se_cos = 1 / sqrt(3n)
    mean_p2 = s_p2 / n
    se_p2 = 1 / sqrt(5n)
    return (
        n = n,
        mean_cos = mean_cos,
        se_cos = se_cos,
        z_cos = mean_cos / se_cos,
        mean_p2 = mean_p2,
        se_p2 = se_p2,
        z_p2 = mean_p2 / se_p2,
    )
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
| `stellar_type` | stellar type K* at escape | — |
| `mass_msun` | mass | M☉ |
| `speed_kms` | escape velocity | km/s |
| `excess_energy` | specific energy at removal above the critical energy ([`escape_excess_energy`](@ref)); `NaN` when not available | mean specific kinetic energy of the cluster |
| `nx`, `ny`, `nz` | unit vector of the position at removal ([`escape_direction`](@ref)) | — |
| `k_axis` | snapshot whose spin axis is used, the last at or before the escape; 0 when none | — |
| `k_body` | last snapshot at or before the escape that still holds the body; 0 when none | — |
| `cos_spin` | cosine between the direction and the spin axis; `NaN` without an axis | — |
| `prograde` | +1 or −1, the sign of the body's angular momentum about the bound set along the spin axis in snapshot `k_body`; 0 when not available | — |
"""
Base.@kwdef struct EscapeDirectionRow
    time_myr::Float64
    name::Int
    stellar_type::Int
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

"""
    escape_directions(escapers::AbstractVector{EscaperRecord},
                      snaps::AbstractVector{Snapshot},
                      bound_sets::AbstractVector{BoundSet},
                      budget::AngularMomentumBudget;
                      external_field::Symbol = :none) -> Vector{EscapeDirectionRow}

Direction of every escaper against the spin axis of the bound set, one
[`EscapeDirectionRow`](@ref) per record of `escapers`, in their order.

The direction is the unit vector of the position at removal ([`escape_direction`](@ref)).
The axis is `budget.axis[:, k]` of the last snapshot `k` at or before the escape time `t`
(`budget.time_myr[k] ≤ t + 10⁻⁵ max(1, |t|)`), `k_axis = 0` when there is none; `cos_spin`
is the projection of the direction on it. The sense of the escaper's motion is taken
from the last snapshot at or before its removal that still holds it, `k_body`: the engine
removes an escaper before it writes the snapshot of the same time, so `k_body` is usually
`k_axis − 1`. `prograde` is the sign of `l · axis` there, with `l` the angular momentum
per unit mass of the body about the centre of mass and the mass-weighted mean velocity of
the bound set `bound_sets[k_body].stars` and the axis of that snapshot: +1 for a body that
moved in the sense of the rotation of the bound set before it left, −1 against it, 0 when
no snapshot holds the body (`k_body = 0`: the centre of mass of an escaping pair has a
name of its own), or the bound set of that snapshot is empty or its axis not finite.
`snaps`, `bound_sets` and `budget` are those of [`angular_momentum_budget`](@ref).
`excess_energy` is [`escape_excess_energy`](@ref) of the record under the class
`external_field` of the external field ([`tidal_mode`](@ref)). Under a linearised tide
the sense is formed from velocities of the non-rotating frame, as the budget forms its
axis when it is given the same `external_field`; the budget passed in has to be that one.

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
    external_field::Symbol = :none,
)::Vector{EscapeDirectionRow}
    n_t = length(budget.time_myr)
    (length(snaps) == n_t && length(bound_sets) == n_t) || throw(
        ArgumentError(
            "escape_directions: $(length(snaps)) snapshots, $(length(bound_sets)) bound sets " *
            "and $n_t budget columns",
        ),
    )
    t_axis = budget.time_myr
    sorted_times = issorted(t_axis)
    slot_cache = Dict{Int,Dict{Int,Int}}()
    frames = Vector{NTuple{6,Float64}}(undef, n_t)
    framed = falses(n_t)
    rows = Vector{EscapeDirectionRow}(undef, length(escapers))
    for (q, rec) in enumerate(escapers)
        t = rec.time_myr
        nx, ny, nz = escape_direction(rec)
        k_axis = 0
        if isfinite(t)
            limit = t + 1e-5 * max(1.0, abs(t))
            if sorted_times
                k_axis = searchsortedlast(t_axis, limit)
            else
                for k in 1:n_t
                    t_axis[k] ≤ limit && (k_axis = k)
                end
            end
        end
        cos_spin = NaN
        prograde = 0
        k_body = 0
        if k_axis > 0
            ax = (budget.axis[1, k_axis], budget.axis[2, k_axis], budget.axis[3, k_axis])
            if all(isfinite, ax) && isfinite(nx) && isfinite(ny) && isfinite(nz)
                cos_spin = nx * ax[1] + ny * ax[2] + nz * ax[3]
            end
            # The last snapshot at or before the removal that still holds the body: the engine
            # removes escapers before it writes the snapshot of the same time
            i = 0
            for k in k_axis:-1:1
                i = get(_orientation_slots!(slot_cache, snaps, k), rec.name, 0)
                if i > 0
                    k_body = k
                    break
                end
            end
            if k_body > 0
                bx = (budget.axis[1, k_body], budget.axis[2, k_body], budget.axis[3, k_body])
                stars = bound_sets[k_body].stars
                if all(isfinite, bx) && !isempty(stars)
                    snap = snaps[k_body]
                    if !framed[k_body]
                        frames[k_body] = _orientation_frame(snap, stars)
                        framed[k_body] = true
                    end
                    cx, cy, cz, vx, vy, vz = frames[k_body]
                    px = Float64(snap.pos[1, i]) - cx
                    py = Float64(snap.pos[2, i]) - cy
                    pz = Float64(snap.pos[3, i]) - cz
                    # relative velocity in the non-rotating frame: (v − v̄) + Ω ẑ × (x − c)
                    Ω = _frame_rotation(snap, external_field)
                    ux = Float64(snap.vel[1, i]) - vx - Ω * py
                    uy = Float64(snap.vel[2, i]) - vy + Ω * px
                    uz = Float64(snap.vel[3, i]) - vz
                    lz_axis =
                        (py * uz - pz * uy) * bx[1] +
                        (pz * ux - px * uz) * bx[2] +
                        (px * uy - py * ux) * bx[3]
                    prograde = isfinite(lz_axis) ? Int(sign(lz_axis)) : 0
                end
            end
        end
        rows[q] = EscapeDirectionRow(;
            time_myr = t,
            name = rec.name,
            stellar_type = rec.stellar_type,
            mass_msun = rec.mass_solar,
            speed_kms = rec.velocity_kms,
            excess_energy = escape_excess_energy(rec; external_field),
            nx = nx,
            ny = ny,
            nz = nz,
            k_axis = k_axis,
            k_body = k_body,
            cos_spin = cos_spin,
            prograde = prograde,
        )
    end
    return rows
end

# Membership of a stellar type in a class of escape_direction_summary
function _escape_class_member(class::Symbol, k::Int)::Bool
    class === :all && return true
    class === :luminous && return 0 ≤ k ≤ 9
    class === :white_dwarf && return 10 ≤ k ≤ 12
    class === :neutron_star && return k == 13
    class === :black_hole && return k == 14
    return false
end

function _escape_class_summary(rows::AbstractVector{EscapeDirectionRow}, class::Symbol)
    c = Float64[]
    n_pro = 0
    n_retro = 0
    for r in rows
        _escape_class_member(class, r.stellar_type) || continue
        push!(c, r.cos_spin)
        r.prograde == 1 && (n_pro += 1)
        r.prograde == -1 && (n_retro += 1)
    end
    s = orientation_statistics(c)
    m = n_pro + n_retro
    f = m == 0 ? NaN : n_pro / m
    se = m == 0 ? NaN : 0.5 / sqrt(m)
    z = m == 0 ? NaN : (f - 0.5) / se
    return (
        class = class,
        n = s.n,
        mean_cos = s.mean_cos,
        se_cos = s.se_cos,
        z_cos = s.z_cos,
        mean_p2 = s.mean_p2,
        se_p2 = s.se_p2,
        z_p2 = s.z_p2,
        n_prograde = n_pro,
        n_retrograde = n_retro,
        prograde_fraction = f,
        se_prograde = se,
        z_prograde = z,
    )
end

"""
    escape_direction_summary(rows::AbstractVector{EscapeDirectionRow}) -> Vector{<:NamedTuple}

Isotropy statistics of the escape directions of [`escape_directions`](@ref), one
NamedTuple per class, in the order `:all` (every row), `:luminous` (stellar types 0–9),
`:white_dwarf` (10–12), `:neutron_star` (13), `:black_hole` (14), with the fields

`class`, `n`, `mean_cos`, `se_cos`, `z_cos`, `mean_p2`, `se_p2`, `z_p2`
([`orientation_statistics`](@ref) of the `cos_spin` of the class), `n_prograde`,
`n_retrograde` (rows with `prograde` +1 and −1), `prograde_fraction` (`n_prograde` over
their sum `m`), `se_prograde = 0.5/√m` and `z_prograde = (prograde_fraction − 0.5)/se_prograde`,
the standard error and the departure of an even split; the last three are `NaN` for
`m = 0`.

# Example
```julia
s = escape_direction_summary(escape_directions(escapers, snaps, bsets, budget))
s[5].z_cos   # alignment of the black-hole escapers with the spin axis
```
"""
function escape_direction_summary(rows::AbstractVector{EscapeDirectionRow})
    return [
        _escape_class_summary(rows, class) for
        class in (:all, :luminous, :white_dwarf, :neutron_star, :black_hole)
    ]
end

"""
    BinaryOrientationRow

Orbit normal of one bound pair against the spin axis of the bound set at one snapshot,
from [`binary_orientations`](@ref).

| field | meaning | unit |
|---|---|---|
| `name1`, `name2` | component names of the span | — |
| `epoch` | `:first` (snapshot `j_first` of the span) or `:last` (`j_last`) | — |
| `time_myr` | time of the snapshot | Myr |
| `kstar1`, `kstar2` | stellar types of the components (`KSTAR_ABSENT` when unknown) | — |
| `m1_msun`, `m2_msun` | masses of the components | M☉ |
| `a_au`, `e` | semi-major axis and eccentricity of the span at the epoch | au, — |
| `lx`, `ly`, `lz` | unit vector of the relative orbital angular momentum | — |
| `cos_spin` | cosine between the normal and the spin axis; `NaN` without an axis | — |
| `angle_error_rad` | single-precision uncertainty of the direction of the normal | rad |
| `ks_fraction` | KS fraction of the span | — |
"""
Base.@kwdef struct BinaryOrientationRow
    name1::Int
    name2::Int
    epoch::Symbol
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
    angle_error_rad::Float64
    ks_fraction::Float64
end

"""
    binary_orientations(spans::AbstractVector{BoundSpan}, snaps::AbstractVector{Snapshot},
                        budget::AngularMomentumBudget; type_epochs = nothing,
                        kstar::Union{Nothing,Integer} = 14) -> Vector{BinaryOrientationRow}

Orbit normals of the bound pairs of [`bound_spans`](@ref) against the spin axis of the
bound set, one [`BinaryOrientationRow`](@ref) at the first snapshot of every span
(`epoch = :first`) and one at its last (`epoch = :last`; omitted when the span has one
snapshot), in the order of `spans`.

At snapshot `j` the normal is `l/|l|` with `l = r × v`, `r` and `v` the relative position
and velocity of `name1` with respect to `name2` (stored values converted to Float64);
exchanging the two bodies leaves `l` unchanged. `cos_spin` is its projection on
`budget.axis[:, j]`, the spin axis of the bound set ([`angular_momentum_budget`](@ref)).
The snapshot stores positions in single precision, so the direction of the normal is
uncertain by about `angle_error_rad = s/|r|`, `s` the spacing of Float32 at the largest
absolute coordinate of the two positions: tight pairs far from the origin carry no
orientation. Masses are in M☉ (× `zmbar`), `a_au` is the span's `a_first` or `a_last`
in au (× `rbar` × 206264.806), `e` the matching eccentricity.

A row needs both names in `snaps[j]` and a nonzero `r` and `l`. The stellar types are
those of `type_epochs` ([`stellar_type_epochs`](@ref)) at the time of the snapshot,
`KSTAR_ABSENT` without it. With `type_epochs` given and `kstar` an integer only the
rows with both components of type `kstar` are kept (black-hole pairs by default);
`kstar = nothing` or `type_epochs = nothing` keeps every row.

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
    for sp in spans
        (sp.j_first in eachindex(snaps) && sp.j_last in eachindex(snaps)) || throw(
            ArgumentError(
                "binary_orientations: span ($(sp.name1), $(sp.name2)) refers to snapshots " *
                "$(sp.j_first)–$(sp.j_last) outside 1:$(length(snaps))",
            ),
        )
    end
    select = kstar !== nothing && type_epochs !== nothing
    k_sel = kstar === nothing ? 0 : Int(kstar)
    slot_cache = Dict{Int,Dict{Int,Int}}()
    rows = BinaryOrientationRow[]
    for sp in spans
        for epoch in (:first, :last)
            epoch === :last && sp.j_last == sp.j_first && continue
            j = epoch === :first ? sp.j_first : sp.j_last
            snap = snaps[j]
            h = snap.header
            slots = _orientation_slots!(slot_cache, snaps, j)
            i1 = get(slots, sp.name1, 0)
            i2 = get(slots, sp.name2, 0)
            (i1 > 0 && i2 > 0) || continue
            t_nb = time_nb(h)
            k1 = first(_stellar_type_at_epoch(type_epochs, sp.name1, t_nb))
            k2 = first(_stellar_type_at_epoch(type_epochs, sp.name2, t_nb))
            select && !(k1 == k_sel && k2 == k_sel) && continue
            rx = Float64(snap.pos[1, i1]) - Float64(snap.pos[1, i2])
            ry = Float64(snap.pos[2, i1]) - Float64(snap.pos[2, i2])
            rz = Float64(snap.pos[3, i1]) - Float64(snap.pos[3, i2])
            # relative velocity in the non-rotating frame: Δv + Ω ẑ × Δx
            Ω = _frame_rotation(snap, external_field)
            ux = Float64(snap.vel[1, i1]) - Float64(snap.vel[1, i2]) - Ω * ry
            uy = Float64(snap.vel[2, i1]) - Float64(snap.vel[2, i2]) + Ω * rx
            uz = Float64(snap.vel[3, i1]) - Float64(snap.vel[3, i2])
            r = sqrt(rx^2 + ry^2 + rz^2)
            lx = ry * uz - rz * uy
            ly = rz * ux - rx * uz
            lz = rx * uy - ry * ux
            l = sqrt(lx^2 + ly^2 + lz^2)
            (r == 0 || l == 0) && continue
            lx /= l
            ly /= l
            lz /= l
            ax = (budget.axis[1, j], budget.axis[2, j], budget.axis[3, j])
            cos_spin = all(isfinite, ax) ? lx * ax[1] + ly * ax[2] + lz * ax[3] : NaN
            xmax = zero(Float32)
            for d in 1:3
                xmax = max(xmax, abs(snap.pos[d, i1]), abs(snap.pos[d, i2]))
            end
            spacing = xmax == 0 ? eps(Float32) : eps(xmax)
            a, e = epoch === :first ? (sp.a_first, sp.e_first) : (sp.a_last, sp.e_last)
            push!(
                rows,
                BinaryOrientationRow(;
                    name1 = sp.name1,
                    name2 = sp.name2,
                    epoch = epoch,
                    time_myr = time_myr(h),
                    kstar1 = k1,
                    kstar2 = k2,
                    m1_msun = Float64(snap.mass[i1]) * zmbar(h),
                    m2_msun = Float64(snap.mass[i2]) * zmbar(h),
                    a_au = a * rbar(h) * _IMBH_AU_PER_PC,
                    e = e,
                    lx = lx,
                    ly = ly,
                    lz = lz,
                    cos_spin = cos_spin,
                    angle_error_rad = Float64(spacing) / r,
                    ks_fraction = sp.ks_fraction,
                ),
            )
        end
    end
    return rows
end

function _binary_epoch_summary(
    rows::AbstractVector{BinaryOrientationRow},
    epoch::Symbol,
    max_angle_error::Float64,
)
    c = Float64[]
    n_pairs = 0
    for r in rows
        r.epoch === epoch || continue
        n_pairs += 1
        (isfinite(r.cos_spin) && r.angle_error_rad ≤ max_angle_error) || continue
        push!(c, r.cos_spin)
    end
    s = orientation_statistics(c)
    return (
        epoch = epoch,
        n_pairs = n_pairs,
        n_used = length(c),
        max_angle_error = max_angle_error,
        n = s.n,
        mean_cos = s.mean_cos,
        se_cos = s.se_cos,
        z_cos = s.z_cos,
        mean_p2 = s.mean_p2,
        se_p2 = s.se_p2,
        z_p2 = s.z_p2,
    )
end

"""
    binary_orientation_summary(rows::AbstractVector{BinaryOrientationRow};
                               max_angle_error::Real = 0.1) -> Vector{<:NamedTuple}

Isotropy statistics of the orbit normals of [`binary_orientations`](@ref), one NamedTuple
for `epoch = :first` and one for `:last`, with the fields `epoch`, `n_pairs` (rows of the
epoch), `n_used` (those with a finite `cos_spin` and `angle_error_rad ≤ max_angle_error`),
`max_angle_error` [rad], and `n`, `mean_cos`, `se_cos`, `z_cos`, `mean_p2`, `se_p2`, `z_p2`,
the [`orientation_statistics`](@ref) of the `cos_spin` of the rows used.

Throws `ArgumentError` unless `max_angle_error` is finite and > 0.

# Example
```julia
s = binary_orientation_summary(rows; max_angle_error = 0.05)
s[1].z_cos   # alignment of the pairs with the spin axis when they were found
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
