# =============================================================================
# Hand-off table of compact KS pairs (gwhand.47)
# =============================================================================
#
# Orbital state of each hand-off record in physical units: the osculating
# Keplerian elements from the relative state vectors (G = 1 in N-body units),
# the orientation of the orbit in the frame of the run, the orbital phase, the
# Taylor data of the centre of mass and the nearest perturber.

# Eccentricity below which the direction of pericentre is undefined
const _GWHAND_E_CIRCULAR = 1.0e-9
# Length of the node vector below which the orbit lies in the x–y plane
const _GWHAND_NODE_MIN = 1.0e-12
# Seconds per Myr of the engine (units.f), with which its ladder converts f₂₂
const _GWHAND_S_PER_MYR = _ENGINE_YR_S * 1.0e6
# perturber_list codes of gwhand.f
const _GWHAND_LISTS = (:perturbers, :neighbours)

"""
    GWHandoffRow

One record of `gwhand.47` in physical units, from [`gw_handoff_table`](@ref).
The elements are osculating Keplerian elements of the relative orbit, formed
from the relative state vectors x, v of the record with M = m₁ + m₂ and G = 1
in N-body units; angles refer to the frame of the run, in radians. `NaN`
marks a quantity that the orbit does not define.

| field | meaning | unit |
|---|---|---|
| `t_myr`, `time_nb` | time of the record | Myr, NB |
| `kind` | [`handoff_kind`](@ref): `:coalescence` or `:ladder` | — |
| `route` | [`handoff_route`](@ref): `:perturbed` (KSINT) or `:unperturbed` (UNPERT) | — |
| `rung` | ladder rung 1–6, 0 for a record of the coalescence test | — |
| `f_rung_hz` | ladder frequency of the rung, 0 for a record of the coalescence test | Hz |
| `name1`, `name2`, `name_cm` | names of the components and of the centre of mass | — |
| `kstar1`, `kstar2`, `kstar_cm` | their types | — |
| `m1_msun`, `m2_msun` | component masses | M☉ |
| `a_au` | semi-major axis from 1/a = 2/r − v²/M, negative for a hyperbolic orbit | au |
| `e` | eccentricity, the length of the eccentricity vector | — |
| `r_au` | separation | au |
| `x_rel_au`, `y_rel_au`, `z_rel_au` | position of body 1 with respect to body 2, in the frame of the run | au |
| `vx_rel_kms`, `vy_rel_kms`, `vz_rel_kms` | its velocity | km s⁻¹ |
| `q_peri_au` | pericentre h²/(M(1 + e)) with h the norm of x × v: a(1 − e) of an ellipse, −a(e − 1) of a hyperbola (a < 0), finite at e = 1 | au |
| `q_peri_rs` | pericentre over the Schwarzschild radius 2GM/c² of the total mass | — |
| `f22_hz` | `f₂₂ = 2 f_orb = √(M/a³)/π` of a bound orbit, with the engine's Myr of 3.15×10¹³ s, as its ladder uses it | Hz |
| `t_peters_myr` | [`gw_inspiral_time`](@ref) of the orbit (bound, e < 1) | Myr |
| `l_x`, `l_y`, `l_z` | unit vector of the orbital angular momentum x × v | — |
| `inclination_rad` | angle of the angular momentum from the z axis | rad |
| `node_rad` | longitude of the ascending node in [0, 2π); `NaN` for an orbit in the x–y plane | rad |
| `arg_peri_rad` | argument of pericentre from the node in [0, 2π); `NaN` without a node or for e < 10⁻⁹ | rad |
| `true_anomaly_rad` | angle from pericentre to x in [0, 2π); `NaN` for e < 10⁻⁹ | rad |
| `mean_anomaly_rad` | E − e sin E in [0, 2π) for e < 1, e sinh H − H for e > 1; `NaN` for e < 10⁻⁹ and e = 1 | rad |
| `arg_latitude_rad` | angle from the ascending node to x about the angular momentum, in [0, 2π): the phase that a circular orbit has (ω + ν where both exist); `NaN` when the node is `NaN` | rad |
| `phase_physical` | the phase is that of the time of the record: perturbed route with KSLOW ≤ 1 | — |
| `t0_cm_myr` | time of the Taylor data of the centre of mass (the engine's time offset included, as in `t_myr`) | Myr |
| `x_cm_pc`, `y_cm_pc`, `z_cm_pc` | position of the centre of mass at `t0_cm_myr` | pc |
| `vx_cm_kms`, `vy_cm_kms`, `vz_cm_kms` | its velocity | km s⁻¹ |
| `ax_cm_kms_myr`, `ay_cm_kms_myr`, `az_cm_kms_myr` | its acceleration | km s⁻¹ Myr⁻¹ |
| `jx_cm_kms_myr2`, `jy_cm_kms_myr2`, `jz_cm_kms_myr2` | its jerk | km s⁻¹ Myr⁻² |
| `n_perturbers` | number of perturbers of the pair | — |
| `gamma` | relative perturbation of the pair | — |
| `kslow` | slow-down index of the pair | — |
| `perturber_list` | list of the nearest body: `:perturbers` of the pair, `:neighbours` of the centre of mass, `:none` | — |
| `perturber_name` | name of the nearest body of that list (0 for none) | — |
| `perturber_mass_msun` | its mass | M☉ |
| `perturber_distance_au` | its distance from the centre of mass | au |
| `repeated` | a ladder record of a pair and rung recorded at an earlier time (a restart or a new regularization writes the present rung again); a record of the coalescence test that is not the last one of its pair in the file (a pair coalesces once: an earlier record is that of a segment whose interval a restart ran again, or of a test the merger did not follow) | — |

With slow-down (KSLOW > 1) the engine integrates the pair over a scaled
time, and an unperturbed pair is advanced by whole orbits: the phase stored
in either record is not the phase at the time of the record, which
`phase_physical` states; the elements and the orientation are unaffected.
"""
Base.@kwdef struct GWHandoffRow
    t_myr::Float64
    time_nb::Float64
    kind::Symbol
    route::Symbol
    rung::Int
    f_rung_hz::Float64
    name1::Int
    name2::Int
    name_cm::Int
    kstar1::Int
    kstar2::Int
    kstar_cm::Int
    m1_msun::Float64
    m2_msun::Float64
    a_au::Float64
    e::Float64
    r_au::Float64
    x_rel_au::Float64
    y_rel_au::Float64
    z_rel_au::Float64
    vx_rel_kms::Float64
    vy_rel_kms::Float64
    vz_rel_kms::Float64
    q_peri_au::Float64
    q_peri_rs::Float64
    f22_hz::Float64
    t_peters_myr::Float64
    l_x::Float64
    l_y::Float64
    l_z::Float64
    inclination_rad::Float64
    node_rad::Float64
    arg_peri_rad::Float64
    true_anomaly_rad::Float64
    mean_anomaly_rad::Float64
    arg_latitude_rad::Float64
    phase_physical::Bool
    t0_cm_myr::Float64
    x_cm_pc::Float64
    y_cm_pc::Float64
    z_cm_pc::Float64
    vx_cm_kms::Float64
    vy_cm_kms::Float64
    vz_cm_kms::Float64
    ax_cm_kms_myr::Float64
    ay_cm_kms_myr::Float64
    az_cm_kms_myr::Float64
    jx_cm_kms_myr2::Float64
    jy_cm_kms_myr2::Float64
    jz_cm_kms_myr2::Float64
    n_perturbers::Int
    gamma::Float64
    kslow::Int
    perturber_list::Symbol
    perturber_name::Int
    perturber_mass_msun::Float64
    perturber_distance_au::Float64
    repeated::Bool
end

_gwhand_dot(a::NTuple{3,Float64}, b::NTuple{3,Float64})::Float64 =
    a[1] * b[1] + a[2] * b[2] + a[3] * b[3]

_gwhand_cross(a::NTuple{3,Float64}, b::NTuple{3,Float64})::NTuple{3,Float64} =
    (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

_gwhand_scale(a::NTuple{3,Float64}, s::Float64)::NTuple{3,Float64} = (s * a[1], s * a[2], s * a[3])

"""Angle reduced to [0, 2π); `NaN` stays `NaN`."""
function _gwhand_angle(θ::Float64)::Float64
    isfinite(θ) || return NaN
    φ = mod2pi(θ)
    return φ < 2π ? φ : 0.0
end

"""
Signed angle from `a` to `b` about the unit normal `l`, in [0, 2π): atan of
l·(a × b) and a·b.
"""
_gwhand_plane_angle(a::NTuple{3,Float64}, b::NTuple{3,Float64}, l::NTuple{3,Float64})::Float64 =
    _gwhand_angle(atan(_gwhand_dot(l, _gwhand_cross(a, b)), _gwhand_dot(a, b)))

"""
Mean anomaly of the relative state `x`, `v` with total mass `M`, semi-major
axis `a` and eccentricity `e` (N-body units, G = 1): E − e sin E in [0, 2π)
for an ellipse, e sinh H − H for a hyperbola, from e cos E = 1 − r/a,
e sin E = x·v/√(Ma) and e cosh H = 1 − r/a, e sinh H = x·v/√(−Ma); `NaN` for
e < 10⁻⁹, e = 1, or a sign of a that contradicts e.
"""
function _gwhand_mean_anomaly(r::Float64, rv::Float64, M::Float64, a::Float64, e::Float64)::Float64
    (isfinite(e) && e ≥ _GWHAND_E_CIRCULAR && isfinite(a) && M > 0) || return NaN
    if e < 1 && a > 0
        E = atan(rv / sqrt(M * a), 1 - r / a)
        return _gwhand_angle(E - e * sin(E))
    elseif e > 1 && a < 0
        e_sinh = rv / sqrt(-M * a)
        H = asinh(e_sinh / e)
        return e_sinh - H
    end
    return NaN
end

"""One [`GWHandoffRow`](@ref) of `rec`; `repeated` as given."""
function _gwhand_row(
    rec::GWHandoffRecord,
    repeated::Bool,
    tstar::Float64,
    rbar::Float64,
    zmbar::Float64,
    vstar::Float64,
)::GWHandoffRow
    x = rec.x_rel_nb
    v = rec.v_rel_nb
    M = rec.mass1_nb + rec.mass2_nb
    r = sqrt(_gwhand_dot(x, x))
    v2 = _gwhand_dot(v, v)
    rv = _gwhand_dot(x, v)
    a = 1 / (2 / r - v2 / M)
    ecc_vec = (
        (v2 / M - 1 / r) * x[1] - rv / M * v[1],
        (v2 / M - 1 / r) * x[2] - rv / M * v[2],
        (v2 / M - 1 / r) * x[3] - rv / M * v[3],
    )
    e = sqrt(_gwhand_dot(ecc_vec, ecc_vec))
    au_per_nb = rbar * _GWCAT_AU_PER_PC
    m1 = rec.mass1_nb * zmbar
    m2 = rec.mass2_nb * zmbar
    a_au = a * au_per_nb
    # Orientation: unit angular momentum, node n = ẑ × l = (−l_y, l_x, 0)
    h = _gwhand_cross(x, v)
    # pericentre of any conic from the angular momentum: no cancellation near e = 1
    q_au = _gwhand_dot(h, h) / (M * (1 + e)) * au_per_nb
    l = _gwhand_scale(h, 1 / sqrt(_gwhand_dot(h, h)))
    inclination = acos(clamp(l[3], -1.0, 1.0))
    node_vec = (-l[2], l[1], 0.0)
    has_node = hypot(l[1], l[2]) ≥ _GWHAND_NODE_MIN
    node = has_node ? _gwhand_angle(atan(l[1], -l[2])) : NaN
    has_peri = e ≥ _GWHAND_E_CIRCULAR
    arg_peri = has_node && has_peri ? _gwhand_plane_angle(node_vec, ecc_vec, l) : NaN
    true_anomaly = has_peri ? _gwhand_plane_angle(ecc_vec, x, l) : NaN
    arg_latitude = has_node ? _gwhand_plane_angle(node_vec, x, l) : NaN
    f22 = a > 0 && M > 0 ? sqrt(M / a^3) / (π * tstar * _GWHAND_S_PER_MYR) : NaN
    t_peters =
        _gwcat_valid_orbit(m1, m2, a_au, e) ?
        gw_inspiral_time(m1, m2, a_au, e) / _GWCAT_YR_PER_MYR : NaN
    acc = vstar / tstar
    jerk = vstar / tstar^2
    lp = rec.perturber_list
    return GWHandoffRow(;
        t_myr = rec.time_nb * tstar,
        time_nb = rec.time_nb,
        kind = handoff_kind(rec),
        route = handoff_route(rec),
        rung = rec.rung,
        f_rung_hz = rec.f_rung_hz,
        name1 = rec.name1,
        name2 = rec.name2,
        name_cm = rec.name_cm,
        kstar1 = rec.kstar1,
        kstar2 = rec.kstar2,
        kstar_cm = rec.kstar_cm,
        m1_msun = m1,
        m2_msun = m2,
        a_au = a_au,
        e = e,
        r_au = r * au_per_nb,
        x_rel_au = x[1] * au_per_nb,
        y_rel_au = x[2] * au_per_nb,
        z_rel_au = x[3] * au_per_nb,
        vx_rel_kms = v[1] * vstar,
        vy_rel_kms = v[2] * vstar,
        vz_rel_kms = v[3] * vstar,
        q_peri_au = q_au,
        q_peri_rs = q_au / _gwcat_schwarzschild_au(m1 + m2),
        f22_hz = f22,
        t_peters_myr = t_peters,
        l_x = l[1],
        l_y = l[2],
        l_z = l[3],
        inclination_rad = inclination,
        node_rad = node,
        arg_peri_rad = arg_peri,
        true_anomaly_rad = true_anomaly,
        mean_anomaly_rad = _gwhand_mean_anomaly(r, rv, M, a, e),
        arg_latitude_rad = arg_latitude,
        phase_physical = handoff_route(rec) === :perturbed && rec.kslow ≤ 1,
        t0_cm_myr = rec.t0_cm_nb * tstar,
        x_cm_pc = rec.x_cm_nb[1] * rbar,
        y_cm_pc = rec.x_cm_nb[2] * rbar,
        z_cm_pc = rec.x_cm_nb[3] * rbar,
        vx_cm_kms = rec.v_cm_nb[1] * vstar,
        vy_cm_kms = rec.v_cm_nb[2] * vstar,
        vz_cm_kms = rec.v_cm_nb[3] * vstar,
        ax_cm_kms_myr = rec.a_cm_nb[1] * acc,
        ay_cm_kms_myr = rec.a_cm_nb[2] * acc,
        az_cm_kms_myr = rec.a_cm_nb[3] * acc,
        jx_cm_kms_myr2 = rec.j_cm_nb[1] * jerk,
        jy_cm_kms_myr2 = rec.j_cm_nb[2] * jerk,
        jz_cm_kms_myr2 = rec.j_cm_nb[3] * jerk,
        n_perturbers = rec.n_perturbers,
        gamma = rec.gamma,
        kslow = rec.kslow,
        perturber_list = lp in (1, 2) ? _GWHAND_LISTS[lp] : :none,
        perturber_name = rec.perturber_name,
        perturber_mass_msun = rec.perturber_mass_nb * zmbar,
        perturber_distance_au = rec.perturber_distance_nb * au_per_nb,
        repeated = repeated,
    )
end

"""
    gw_handoff_table(records::AbstractVector{GWHandoffRecord}; tstar_myr, rbar_pc,
                     zmbar_msun, vstar_kms) -> Vector{GWHandoffRow}

Hand-off table of a run: one [`GWHandoffRow`](@ref) per record of
`gwhand.47`, in the order of the records sorted by time (a stable sort, so
records of the same time keep the order of the file).

# Arguments
- `records`: hand-off records, from [`read_gw_handoff`](@ref)
- `tstar_myr`: time unit [Myr]
- `rbar_pc`: length unit [pc]
- `zmbar_msun`: mass unit [M☉]
- `vstar_kms`: velocity unit [km s⁻¹]

The four units are the factors of [`UnitScaling`](@ref). Lengths convert as
a [au] = a [NB]·R̄·206264.806; accelerations as N-body acceleration times
`vstar_kms / tstar_myr`, jerks times `vstar_kms / tstar_myr^2`. The elements are
formed from the relative state vectors of the record, not taken from its
SEMI and ECC: for an unperturbed pair the two agree to rounding, for a
perturbed pair they differ by the residual of the regularized energy
relation. A ladder record is `repeated` when a record before it in the sorted
order (an earlier time, or the same time earlier in the file) is a ladder
record of the same unordered pair of names and the same rung. Of several
records of the coalescence test of one unordered pair of names, the last
in the order of `records` (the order of the file) is kept and the others are
`repeated`: a pair coalesces once, and the engine appends, so when a restart
has run the interval of a merger again and the merger with it, the last
record is that of the timeline that went on. The pipeline first removes the
records of an interval that a restart ran again, from the sizes of the file
recorded at each launch. The records of a file read directly from a
restarted run are only marked: a rung of an interval that was run twice is
then marked on the later of two nearly equal times, which need not be the
record of the last segment, and a record of the discarded pass that the
second pass did not write again (a merger that did not recur) stays
unmarked, since nothing in the file tells it from a record of the surviving
timeline. Throws an `ArgumentError` naming the argument when a unit is not
finite and positive.

# Example
```julia
records = read_gw_handoff(joinpath(dir, "gwhand.47"))
rows = gw_handoff_table(records; tstar_myr = 0.8525, rbar_pc = 1.0, zmbar_msun = 306.0,
                        vstar_kms = 1.147)
write_gw_handoff(joinpath(dir, "gw_handoff.csv"), rows)
```
"""
function gw_handoff_table(
    records::AbstractVector{GWHandoffRecord};
    tstar_myr::Real,
    rbar_pc::Real,
    zmbar_msun::Real,
    vstar_kms::Real,
)::Vector{GWHandoffRow}
    caller = "gw_handoff_table"
    _gwcat_check_positive(tstar_myr, "tstar_myr", caller)
    _gwcat_check_positive(rbar_pc, "rbar_pc", caller)
    _gwcat_check_positive(zmbar_msun, "zmbar_msun", caller)
    _gwcat_check_positive(vstar_kms, "vstar_kms", caller)
    tstar = Float64(tstar_myr)
    rbar = Float64(rbar_pc)
    zmbar = Float64(zmbar_msun)
    vstar = Float64(vstar_kms)
    order = sortperm([rec.time_nb for rec in records])
    # the last record of the coalescence test of each pair, in the order of the file
    last_test = Dict{NTuple{2,Int},Int}()
    for (k, rec) in enumerate(records)
        handoff_kind(rec) === :coalescence || continue
        last_test[(min(rec.name1, rec.name2), max(rec.name1, rec.name2))] = k
    end
    seen = Set{NTuple{3,Int}}()
    rows = GWHandoffRow[]
    sizehint!(rows, length(records))
    for k in order
        rec = records[k]
        pair = (min(rec.name1, rec.name2), max(rec.name1, rec.name2))
        repeated = false
        if handoff_kind(rec) === :ladder
            key = (pair[1], pair[2], rec.rung)
            repeated = key in seen
            push!(seen, key)
        else
            repeated = last_test[pair] != k
        end
        push!(rows, _gwhand_row(rec, repeated, tstar, rbar, zmbar, vstar))
    end
    return rows
end

"""
    _handoff_restart_dedup(records, positions, run_info, file_size) -> Vector{GWHandoffRecord}

The records of `gwhand.47` (in file order, `positions` the byte offsets of their lines in
a file of `file_size` bytes) without those that a restart writes again. The engine
appends to the file; a segment whose record holds the size of the file at its launch
(`record_offsets` of the `segments` of `run_info`) owns the records from that offset on,
and when it repeats an interval ([`_rerun_start`](@ref)) the records of the segments
before it with a time beyond its start are dropped. Two records of one time and one
pair are both kept: a rung of the ladder and the coalescence test can be written at one
check. Without a run record, with a segment launched without the size, or with offsets
that do not fit the file, every record is kept; a rung or a coalescence test that a
restart writes again is marked by [`gw_handoff_table`](@ref) (`repeated`) in every case.
"""
function _handoff_restart_dedup(
    records::AbstractVector{GWHandoffRecord},
    positions::AbstractVector{<:Integer},
    run_info::AbstractDict,
    file_size::Integer,
)::Vector{GWHandoffRecord}
    length(positions) == length(records) ||
        throw(DimensionMismatch("$(length(records)) records, $(length(positions)) positions"))
    segments = get(run_info, "segments", nothing)
    segments isa AbstractVector || return collect(records)
    bounds = Int[0]
    cuts = Union{Nothing,Float64}[nothing]
    previous = nothing
    for seg in segments
        seg isa AbstractDict || continue
        if previous !== nothing
            offsets = get(seg, "record_offsets", nothing)
            off = offsets isa AbstractDict ? get(offsets, "gwhand.47", nothing) : nothing
            off isa Integer || return collect(records)
            push!(bounds, Int(off))
            push!(cuts, _rerun_start(previous, seg))
        end
        previous = seg
    end
    if !(issorted(bounds) && last(bounds) ≤ file_size)
        @warn "gwhand.47: the segment offsets of RUN_INFO.toml do not fit the file " *
              "($file_size bytes); the records of every segment are kept"
        return collect(records)
    end
    groups = [GWHandoffRecord[] for _ in bounds]
    for (r, p) in zip(records, positions)
        push!(groups[searchsortedlast(bounds, p)], r)
    end
    kept = GWHandoffRecord[]
    for g in eachindex(bounds)
        c = cuts[g]
        if c !== nothing
            limit = _record_time_limit("gwhand.47", c)
            filter!(q -> !(isfinite(q.time_nb) && q.time_nb > limit), kept)
        end
        append!(kept, groups[g])
    end
    return kept
end

"""The records of the file `gwhand.47` at `path` without the restart duplicates that the run record `run_info` identifies ([`_handoff_restart_dedup`](@ref))."""
function _handoff_records(path::AbstractString, run_info::AbstractDict)::Vector{GWHandoffRecord}
    positions = Int[]
    records = _binfile_read(
        _parse_gw_handoff_record,
        GWHandoffRecord,
        path,
        "gwhand.47",
        _gw_handoff_header_line;
        positions = positions,
    )
    return _handoff_restart_dedup(records, positions, run_info, filesize(path))
end

"""
    write_gw_handoff(path, rows::AbstractVector{GWHandoffRow}) -> String

Write the hand-off table as CSV, one column per field of
[`GWHandoffRow`](@ref) in declaration order. Floats are written with the
digits that restore them (the rungs and the coalescence test of one pair lie
within 10⁻¹⁰ Myr of each other, below the 12 digits of the other catalogue
files), non-finite values as `NaN`, Bools `true`/`false`, Symbols their
names. An existing file is backed up, never overwritten. Returns the path.

# Example
```julia
write_gw_handoff("gw_handoff.csv", rows)
```
"""
function write_gw_handoff(path::AbstractString, rows::AbstractVector{GWHandoffRow})::String
    _backup_existing(path)
    n_fields = fieldcount(GWHandoffRow)
    open(path, "w") do io
        println(io, join(fieldnames(GWHandoffRow), ","))
        for r in rows
            println(io, join(ntuple(f -> _gwhand_cell(getfield(r, f)), n_fields), ","))
        end
    end
    return String(path)
end

"""CSV cell of the hand-off table: a float with the digits that restore it, `NaN` for a non-finite one."""
_gwhand_cell(x::Float64)::String = isfinite(x) ? string(x) : "NaN"
_gwhand_cell(x::Union{Integer,Bool,Symbol})::String = string(x)
