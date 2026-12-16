# =============================================================================
# IMBH departure test: whether an IMBH found far outside its cluster has left
# it or is still bound to it
# =============================================================================
#
# Every snapshot gives one row. An IMBH within `beyond_factor` half-mass radii
# of the cluster carries no verdict; beyond that radius the group of bodies
# bound to the IMBH is set against the cluster's potential well, bracketed from
# above and below, once with the instantaneous velocity and once with the
# displacement between consecutive snapshots. Arithmetic in N-body units
# (G = 1); the rows hold lengths × RBAR [pc], velocities × VSTAR [km s⁻¹],
# specific energies × VSTAR² [km² s⁻²], masses × ZMBAR [M☉], times in Myr.

"""
    IMBHDepartureRow

State of the IMBH at one snapshot, from [`imbh_departure`](@ref). Quantities
that a row does not reach are `NaN` (floats), 0 (counts), `false` (flags) or
`:none` (symbols).

| field | content | unit |
|---|---|---|
| `name` | body name of the IMBH | — |
| `time_myr` | snapshot time | Myr |
| `index` | index of the snapshot in the series | — |
| `state` | `:absent`, `:no_cluster`, `:inside`, `:departed`, `:bound` or `:undetermined` | — |
| `reason` | of `:undetermined`: `:external_field`, `:before_coalescence`, `:group_changed`, `:no_displacement`, `:tests_disagree` or `:marginal`; `:none` otherwise | — |
| `absent_reason` | of `:absent`: `:not_in_snapshot` (no entry of the name) or `:no_position` (an entry without the body's position); `:none` otherwise | — |
| `reference` | kind of the reference stars (`:cluster`, `:host`, `:remnant`, `:system`, `:none`) | — |
| `bound_status` | status of the bound set of the snapshot, `:none` without one | — |
| `external_field` | class of the engine's external field (`:none`, `:linearised`, `:orbit`, `:external`, `:unknown`) | — |
| `in_pair` | the IMBH is in a slot of the pair listing (its column of the snapshot at most `2 npairs`), that of a merged hierarchy included (see `in_hierarchy`) | — |
| `in_hierarchy` | the body is the unit of a slot of the pair listing with a negative name | — |
| `hierarchy_complete` | the second inner component of that slot was found | — |
| `n_body` | number of stars of the body | — |
| `r_half_pc` | half-mass radius of the reference stars about their density centre | pc |
| `r_body_pc` | distance of the body from the centre of mass of the initial frame | pc |
| `r_body_over_rh` | `r_body_pc / r_half_pc` | — |
| `v_body_kms` | speed of the body relative to the mean velocity of the initial frame | km s⁻¹ |
| `n_group_units` | number of units of the group, the body included | — |
| `n_group` | number of stars of the group | — |
| `group_mass_msun` | mass of the group | M☉ |
| `r_lim_pc` | search radius of the group members | pc |
| `n_others` | number of units outside the group within its tidal radius | — |
| `r_others_pc` | tidal radius of the group | pc |
| `r_group_pc` | distance of the group from the centre of mass of its frame | pc |
| `r_over_rh` | `r_group_pc / r_half_pc` | — |
| `v_group_kms` | speed of the group relative to the mean velocity of its frame | km s⁻¹ |
| `w_kms` | velocity margin of the bodies within the tidal radius | km s⁻¹ |
| `u_kms` | displacement speed of the group over the interval ending at this snapshot | km s⁻¹ |
| `w_u_kms` | margin of the displacement speed | km s⁻¹ |
| `v_esc_lo_kms` | escape speed from the lower bound of the well, `√(2S)` | km s⁻¹ |
| `v_esc_hi_kms` | escape speed from the upper bound of the well, `√(2D)` | km s⁻¹ |
| `e_inst_departed` | `½ max(0, v − w)² − D` | km² s⁻² |
| `e_inst_bound` | `½ (v + w)² − S` | km² s⁻² |
| `e_plain_departed` | `½ v² − D` | km² s⁻² |
| `e_disp_departed` | `½ max(0, u − w_u)² − D` of the snapshot before | km² s⁻² |
| `e_disp_bound` | `½ (u + w_u)² − S` | km² s⁻² |
"""
Base.@kwdef struct IMBHDepartureRow
    name::Int
    time_myr::Float64
    index::Int
    state::Symbol
    reason::Symbol = :none
    absent_reason::Symbol = :none
    reference::Symbol = :none
    bound_status::Symbol = :none
    external_field::Symbol
    in_pair::Bool = false
    in_hierarchy::Bool = false
    hierarchy_complete::Bool = false
    n_body::Int = 0
    r_half_pc::Float64 = NaN
    r_body_pc::Float64 = NaN
    r_body_over_rh::Float64 = NaN
    v_body_kms::Float64 = NaN
    n_group_units::Int = 0
    n_group::Int = 0
    group_mass_msun::Float64 = NaN
    r_lim_pc::Float64 = NaN
    n_others::Int = 0
    r_others_pc::Float64 = NaN
    r_group_pc::Float64 = NaN
    r_over_rh::Float64 = NaN
    v_group_kms::Float64 = NaN
    w_kms::Float64 = NaN
    u_kms::Float64 = NaN
    w_u_kms::Float64 = NaN
    v_esc_lo_kms::Float64 = NaN
    v_esc_hi_kms::Float64 = NaN
    e_inst_departed::Float64 = NaN
    e_inst_bound::Float64 = NaN
    e_plain_departed::Float64 = NaN
    e_disp_departed::Float64 = NaN
    e_disp_bound::Float64 = NaN
end

"""
    IMBHDepartureSummary

Verdict of [`imbh_departure`](@ref) over a series of snapshots. Quantities
that the verdict does not reach are `NaN` (floats), 0 (counts), `missing`
(`departed`) or `:none` (symbols).

| field | content | unit |
|---|---|---|
| `name` | body name of the IMBH | — |
| `departure_state` | `:departed`, `:bound`, `:undetermined`, `:inside`, `:no_cluster` or `:absent` | — |
| `departed` | `true` for `:departed`, `false` for `:bound`, `missing` otherwise | — |
| `departure_reason` | `:inside` for `:inside`; for `:undetermined` `:superseded` or the reason of the end row | — |
| `t_state_myr` | time of the state row | Myr |
| `t_beyond_myr` | time of the first row of the final stretch beyond the radius | Myr |
| `t_concluded_myr` | time from which every concluded row of the stretch agrees with the verdict | Myr |
| `t_left_lower_myr` | estimate of the time at which the group left, a lower bound for a group that moves radially outward and slows: time minus distance over displacement speed at the first row of the stretch with a positive displacement speed | Myr |
| `n_rows_after_state` | rows of the series after the state row | — |
| `n_rows_after_end` | rows of the series after the end row | — |
| `n_reversals` | changes between `:departed` and `:bound` along the stretch | — |
| `present_at_end` | the last row is not `:absent` | — |
| `r_pc` | distance from the cluster at the state row (of the body for `:inside`, of the group otherwise) | pc |
| `r_over_rh` | the same distance in half-mass radii | — |
| `v_kms` | speed relative to the cluster at the state row | km s⁻¹ |
| `u_kms` | displacement speed at the state row | km s⁻¹ |
| `w_kms` | velocity margin at the state row | km s⁻¹ |
| `w_u_kms` | margin of the displacement speed at the state row | km s⁻¹ |
| `v_esc_lo_kms`, `v_esc_hi_kms` | escape speeds from the two bounds of the well at the state row | km s⁻¹ |
| `v_infinity_kms` | `√(2 e_plain_departed)` of the state row for `:departed` | km s⁻¹ |
| `n_group` | stars of the group at the state row | — |
| `group_mass_msun` | mass of the group at the state row | M☉ |
| `reference` | kind of the reference stars at the state row | — |
| `bound_status` | status of the bound set at the state row | — |
| `n_inside`, `n_departed`, `n_bound`, `n_undetermined`, `n_no_cluster`, `n_absent` | rows of each state | — |
| `n_external_field`, `n_before_coalescence`, `n_group_changed`, `n_no_displacement`, `n_tests_disagree`, `n_marginal` | rows of each reason | — |
| `external_field` | class of the engine's external field | — |
"""
Base.@kwdef struct IMBHDepartureSummary
    name::Int
    departure_state::Symbol
    departed::Union{Bool,Missing} = missing
    departure_reason::Symbol = :none
    t_state_myr::Float64 = NaN
    t_beyond_myr::Float64 = NaN
    t_concluded_myr::Float64 = NaN
    t_left_lower_myr::Float64 = NaN
    n_rows_after_state::Int = 0
    n_rows_after_end::Int = 0
    n_reversals::Int = 0
    present_at_end::Bool = false
    r_pc::Float64 = NaN
    r_over_rh::Float64 = NaN
    v_kms::Float64 = NaN
    u_kms::Float64 = NaN
    w_kms::Float64 = NaN
    w_u_kms::Float64 = NaN
    v_esc_lo_kms::Float64 = NaN
    v_esc_hi_kms::Float64 = NaN
    v_infinity_kms::Float64 = NaN
    n_group::Int = 0
    group_mass_msun::Float64 = NaN
    reference::Symbol = :none
    bound_status::Symbol = :none
    n_inside::Int = 0
    n_departed::Int = 0
    n_bound::Int = 0
    n_undetermined::Int = 0
    n_no_cluster::Int = 0
    n_absent::Int = 0
    n_external_field::Int = 0
    n_before_coalescence::Int = 0
    n_group_changed::Int = 0
    n_no_displacement::Int = 0
    n_tests_disagree::Int = 0
    n_marginal::Int = 0
    external_field::Symbol
end

"""Classes of the external field that [`imbh_departure`](@ref) accepts."""
const _IMBH_DEPARTURE_FIELDS = (:none, :linearised, :orbit, :external, :unknown)

"""
    _departure_field(diag) -> Symbol

Class of the external field for [`imbh_departure`](@ref) from the diagnostics
`diag` of a run (`nothing` without them): `:unknown` without diagnostics or
with an options echo of fewer than 14 options; `:external` when the run has
the static black hole of `[merger.mbh]` (KZ(44) > 0), whose potential the
snapshots do not hold; [`tidal_mode`](@ref) of KZ(14) otherwise.
"""
function _departure_field(diag::Union{Nothing,DiagnosticsData})::Symbol
    (diag === nothing || isempty(diag.kz)) && return :unknown
    length(diag.kz) ≥ 44 && diag.kz[44] > 0 && return :external
    length(diag.kz) < 14 && return :unknown
    return tidal_mode(diag)
end

"""
    _DepartureAux

Quantities of a row beyond the radius that the intervals and the states of
the next two rows need, in N-body units: `reached` (the row reached the
energies), the reference `kind`, the time `t_nb`, the sorted star names
`names` of the group, its position `x_G`, its distance `r` from its frame,
its tidal radius `r_H`, the fraction `m_u / (m_G + m_u)` of every unit within
the tidal radius by unit key (`H`), the sum of those fractions over units
whose key is 0, which cannot be matched between rows (`H_unnamed`), the wells
`D` and `S`, the mass `M_oG` (other bodies and group), whether the interval
ending at the row qualifies (`qualifies`) and the frame stars by name
(`frame`, name → column).
"""
struct _DepartureAux
    reached::Bool
    kind::Symbol
    t_nb::Float64
    names::Vector{Int}
    x_G::NTuple{3,Float64}
    r::Float64
    r_H::Float64
    H::Dict{Int,Float64}
    H_unnamed::Float64
    D::Float64
    S::Float64
    M_oG::Float64
    qualifies::Bool
    frame::Dict{Int,Int}
end

"""Auxiliary record of a row that did not reach the energies."""
_departure_no_aux() = _DepartureAux(
    false,
    :none,
    NaN,
    Int[],
    (NaN, NaN, NaN),
    NaN,
    NaN,
    Dict{Int,Float64}(),
    0.0,
    NaN,
    NaN,
    NaN,
    false,
    Dict{Int,Int}(),
)

"""Position of column `j` of `snap` in Float64 [NB]."""
@inline _departure_pos(snap::Snapshot, j::Int) =
    (Float64(snap.pos[1, j]), Float64(snap.pos[2, j]), Float64(snap.pos[3, j]))

"""Euclidean distance of two 3-vectors."""
@inline _departure_dist(a::NTuple{3,Float64}, b::NTuple{3,Float64}) =
    sqrt((a[1] - b[1])^2 + (a[2] - b[2])^2 + (a[3] - b[3])^2)

"""Whether column `j` belongs to a unit of the group (`in_group` over the units)."""
@inline function _departure_in(unit_of::Vector{Int}, in_group::BitVector, j::Int)::Bool
    u = unit_of[j]
    return u > 0 && in_group[u]
end

"""
    _departure_mean(snap, cols) -> (M, x, v)

Total mass `M` [NB] and mass-weighted mean position `x` and velocity `v`
[NB] of the columns `cols` of `snap`; the means are `NaN` for a massless set.
"""
function _departure_mean(snap::Snapshot, cols)
    M = 0.0
    x1 = x2 = x3 = 0.0
    v1 = v2 = v3 = 0.0
    for j in cols
        m = Float64(snap.mass[j])
        M += m
        x1 += m * Float64(snap.pos[1, j])
        x2 += m * Float64(snap.pos[2, j])
        x3 += m * Float64(snap.pos[3, j])
        v1 += m * Float64(snap.vel[1, j])
        v2 += m * Float64(snap.vel[2, j])
        v3 += m * Float64(snap.vel[3, j])
    end
    return M, (x1 / M, x2 / M, x3 / M), (v1 / M, v2 / M, v3 / M)
end

"""
    _departure_units(snap) -> NamedTuple

Units of `snap` for the departure test: one per slot of the pair listing with
a massive star, made of its massive stars and, for a slot with a negative
name whose first star is massive, the second inner component that
`_bpop_second_inner` finds (claimed among the single stars, slots in order, or
the slot's second star, when the outer body is a pair, a unit of its own); then
one per massive, unclaimed star beyond the KS components. Returns `(;
unit_of, cols, mass, pos, vel, key, hierarchy, complete)`: the unit of every
column (0 for none), the star columns of every unit, its mass and
mass-weighted position and velocity [NB], its key (the smallest star name),
whether it is the unit of a slot with a negative name, and whether the second
inner component of that slot was found.
"""
function _departure_units(snap::Snapshot)
    n = length(snap.mass)
    n_ks = 2 * snap.npairs
    claimed = falses(n)
    cols_all = Vector{Int}[]
    hierarchy = Bool[]
    complete = Bool[]
    for p in 1:(snap.npairs)
        cols = Int[c for c in (2p - 1, 2p) if snap.mass[c] > 0]
        negative = !isempty(snap.pair_name) && snap.pair_name[p] < 0
        full = false
        if negative && snap.mass[2p - 1] > 0
            j = _bpop_second_inner(snap, p, n_ks, claimed)
            if j > 0
                claimed[j] = true
                j == 2p || push!(cols, j)
                full = true
            end
        end
        isempty(cols) && continue
        push!(cols_all, cols)
        push!(hierarchy, negative)
        push!(complete, full)
    end
    for j in (n_ks + 1):n
        (snap.mass[j] > 0 && !claimed[j]) || continue
        push!(cols_all, Int[j])
        push!(hierarchy, false)
        push!(complete, false)
    end
    n_units = length(cols_all)
    unit_of = zeros(Int, n)
    mass = Vector{Float64}(undef, n_units)
    pos = Vector{NTuple{3,Float64}}(undef, n_units)
    vel = Vector{NTuple{3,Float64}}(undef, n_units)
    key = Vector{Int}(undef, n_units)
    for u in 1:n_units
        cols = cols_all[u]
        mass[u], pos[u], vel[u] = _departure_mean(snap, cols)
        key[u] = minimum(c -> Int(snap.name[c]), cols)
        for c in cols
            unit_of[c] = u
        end
    end
    return (; unit_of, cols = cols_all, mass, pos, vel, key, hierarchy, complete)
end

"""
    _departure_interval(a, b, snap_a, snap_b, min_members) -> (qualifies, u, w_u)

Displacement speed `u` and its margin `w_u` [NB] of the group over the
interval between the rows of the auxiliary records `a` (earlier, snapshot
`snap_a`) and `b` (later, `snap_b`). The interval qualifies when both rows
reached the energies, the time of `b` is later than that of `a`, they share a
reference kind among `:cluster` and `:remnant` and the group names, the group
holds no star named 0, and the frame stars common to both by name number at
least `min_members`; `(false, NaN, NaN)` otherwise. The frame of each
snapshot is the mass-weighted mean position of the common stars with the
masses of that snapshot.
"""
function _departure_interval(
    a::_DepartureAux,
    b::_DepartureAux,
    snap_a::Snapshot,
    snap_b::Snapshot,
    min_members::Int,
)::Tuple{Bool,Float64,Float64}
    (
        a.reached &&
        b.reached &&
        a.kind === b.kind &&
        a.kind in (:cluster, :remnant) &&
        a.names == b.names &&
        !(0 in a.names) &&
        b.t_nb > a.t_nb
    ) || return (false, NaN, NaN)
    n_common = 0
    Ma = 0.0
    Mb = 0.0
    xa1 = xa2 = xa3 = 0.0
    xb1 = xb2 = xb3 = 0.0
    for (nm, ja) in a.frame
        jb = get(b.frame, nm, 0)
        jb == 0 && continue
        n_common += 1
        ma = Float64(snap_a.mass[ja])
        mb = Float64(snap_b.mass[jb])
        Ma += ma
        Mb += mb
        xa1 += ma * Float64(snap_a.pos[1, ja])
        xa2 += ma * Float64(snap_a.pos[2, ja])
        xa3 += ma * Float64(snap_a.pos[3, ja])
        xb1 += mb * Float64(snap_b.pos[1, jb])
        xb2 += mb * Float64(snap_b.pos[2, jb])
        xb3 += mb * Float64(snap_b.pos[3, jb])
    end
    n_common ≥ min_members || return (false, NaN, NaN)
    da = (a.x_G[1] - xa1 / Ma, a.x_G[2] - xa2 / Ma, a.x_G[3] - xa3 / Ma)
    db = (b.x_G[1] - xb1 / Mb, b.x_G[2] - xb2 / Mb, b.x_G[3] - xb3 / Mb)
    Δt = b.t_nb - a.t_nb
    u = _departure_dist(db, da) / Δt
    f_sum = 0.0
    for (key, f) in a.H
        f_sum += max(f, get(b.H, key, 0.0))
    end
    for (key, f) in b.H
        haskey(a.H, key) || (f_sum += f)
    end
    f_sum += a.H_unnamed + b.H_unnamed
    w_u = (a.r_H + b.r_H) / Δt * f_sum
    return (true, u, w_u)
end

"""
Whether the rows of the auxiliary records `a` and `b` both reached the
energies with the same reference kind among `:cluster` and `:remnant` and
groups of different names.
"""
@inline _departure_group_changed(a::_DepartureAux, b::_DepartureAux)::Bool =
    a.reached &&
    b.reached &&
    a.kind === b.kind &&
    a.kind in (:cluster, :remnant) &&
    a.names != b.names

"""
    _departure_snapshot(snaps, k, name, prev1, prev2, ref_kw, external_field,
                        beyond_factor, min_members) -> (IMBHDepartureRow, _DepartureAux)

Row of snapshot `k` of `snaps` for the IMBH `name` and its auxiliary record,
from the auxiliary records `prev1` and `prev2` of the rows `k − 1` and
`k − 2` (those of `_departure_no_aux` where there is none);
`ref_kw` the keywords of `_imbh_reference_at`. The steps are those of
[`imbh_departure`](@ref).
"""
function _departure_snapshot(
    snaps::AbstractVector{Snapshot},
    k::Int,
    name::Int,
    prev1::_DepartureAux,
    prev2::_DepartureAux,
    ref_kw::NamedTuple,
    external_field::Symbol,
    beyond_factor::Float64,
    min_members::Int,
)::Tuple{IMBHDepartureRow,_DepartureAux}
    snap = snaps[k]
    h = snap.header
    L = rbar(h)
    V = vstar(h)
    Mu = zmbar(h)
    none = _departure_no_aux()
    base = (; name, time_myr = time_myr(h), index = k, external_field)
    # 1. The IMBH
    i = _imbh_index(snap, name)
    if i == 0
        absent_reason = any(==(name), snap.name) ? :no_position : :not_in_snapshot
        return (IMBHDepartureRow(; base..., state = :absent, absent_reason), none)
    end
    # 2. Reference
    ref = _imbh_reference_at(k, snaps, name; ref_kw...)
    if !ref.usable
        row = IMBHDepartureRow(;
            base...,
            state = :no_cluster,
            reference = ref.kind,
            bound_status = ref.status,
        )
        return (row, none)
    end
    r_half = Float64(ref.r_half)
    centre = (Float64(ref.centre[1]), Float64(ref.centre[2]), Float64(ref.centre[3]))
    r_max = _IMBH_FRAME_RADII * r_half
    # 3. Units and the body
    units = _departure_units(snap)
    unit_of = units.unit_of
    b = unit_of[i]
    n_ks = 2 * snap.npairs
    in_pair = i ≤ n_ks
    flags = (;
        base...,
        reference = ref.kind,
        bound_status = ref.status,
        r_half_pc = r_half * L,
        in_pair,
        in_hierarchy = units.hierarchy[b],
        hierarchy_complete = units.complete[b],
        n_body = length(units.cols[b]),
    )
    # 4. Initial frame: the members outside the body near the density centre
    B = ref.members
    F0 = Int[]
    for j in B
        unit_of[j] == b && continue
        snap.mass[j] > 0 || continue
        _departure_dist(_departure_pos(snap, j), centre) < r_max && push!(F0, j)
    end
    length(F0) < min_members && return (IMBHDepartureRow(; flags..., state = :no_cluster), none)
    M_F0, x_F0, v_F0 = _departure_mean(snap, F0)
    M_F0 > 0 || return (IMBHDepartureRow(; flags..., state = :no_cluster), none)
    m_body = units.mass[b]
    x_body = units.pos[b]
    v_body = units.vel[b]
    r_body = _departure_dist(x_body, x_F0)
    v_body_rel = _departure_dist(v_body, v_F0)
    body = (;
        flags...,
        r_body_pc = r_body * L,
        r_body_over_rh = r_body / r_half,
        v_body_kms = v_body_rel * V,
    )
    # 5. Inside the radius: no verdict
    r_body ≤ beyond_factor * r_half && return (IMBHDepartureRow(; body..., state = :inside), none)
    # 6. Group: the units bound to the body within the search radius
    M_b = 0.0
    for j in B
        unit_of[j] == b || (M_b += Float64(snap.mass[j]))
    end
    r_lim = r_body * cbrt(m_body / (2 * M_b))
    n_units = length(units.mass)
    in_group = falses(n_units)
    in_group[b] = true
    for u in 1:n_units
        u == b && continue
        x_u = units.pos[u]
        d = _departure_dist(x_u, x_body)
        d < r_lim || continue
        spacing = eps(Float32) * max(maximum(abs, x_u), maximum(abs, x_body))
        e_pair = 0.5 * _departure_dist(units.vel[u], v_body)^2 - (m_body + units.mass[u]) / d
        (d < 8 * spacing || e_pair < 0) && (in_group[u] = true)
    end
    m_G = 0.0
    xg1 = xg2 = xg3 = 0.0
    vg1 = vg2 = vg3 = 0.0
    n_group_units = 0
    names_G = Int[]
    for u in 1:n_units
        in_group[u] || continue
        m_u = units.mass[u]
        m_G += m_u
        xg1 += m_u * units.pos[u][1]
        xg2 += m_u * units.pos[u][2]
        xg3 += m_u * units.pos[u][3]
        vg1 += m_u * units.vel[u][1]
        vg2 += m_u * units.vel[u][2]
        vg3 += m_u * units.vel[u][3]
        n_group_units += 1
        for c in units.cols[u]
            push!(names_G, Int(snap.name[c]))
        end
    end
    sort!(names_G)
    x_G = (xg1 / m_G, xg2 / m_G, xg3 / m_G)
    v_G = (vg1 / m_G, vg2 / m_G, vg3 / m_G)
    group = (;
        body...,
        n_group_units,
        n_group = length(names_G),
        group_mass_msun = m_G * Mu,
        r_lim_pc = r_lim * L,
    )
    # 7. Frame of the group: the members outside it near the density centre
    F_G = Int[]
    M_bG = 0.0
    for j in B
        _departure_in(unit_of, in_group, j) && continue
        m = Float64(snap.mass[j])
        M_bG += m
        m > 0 && _departure_dist(_departure_pos(snap, j), centre) < r_max && push!(F_G, j)
    end
    length(F_G) < min_members && return (IMBHDepartureRow(; group..., state = :no_cluster), none)
    _, x_F, v_F = _departure_mean(snap, F_G)
    r = _departure_dist(x_G, x_F)
    v = _departure_dist(v_G, v_F)
    T = 0.5 * v^2
    # 8. Bodies within the tidal radius of the group and the velocity margin
    r_H = r * cbrt(m_G / (2 * M_bG))
    H = Dict{Int,Float64}()
    H_unnamed = 0.0
    n_others = 0
    w = 0.0
    for u in 1:n_units
        in_group[u] && continue
        _departure_dist(units.pos[u], x_G) < r_H || continue
        m_u = units.mass[u]
        f = m_u / (m_G + m_u)
        n_others += 1
        w += f * _departure_dist(units.vel[u], v_G)
        if units.key[u] == 0
            H_unnamed += f
        else
            H[units.key[u]] = f
        end
    end
    # 9. Wells: D bounds the depth from above, S from below
    M_o = 0.0
    P_o = 0.0
    for j in eachindex(snap.mass)
        m = Float64(snap.mass[j])
        (m > 0 && !_departure_in(unit_of, in_group, j)) || continue
        M_o += m
        d = _departure_dist(_departure_pos(snap, j), x_G)
        d > 0 && (P_o += m / d)
    end
    P_b = 0.0
    M_bin = 0.0
    for j in B
        _departure_in(unit_of, in_group, j) && continue
        m = Float64(snap.mass[j])
        x_j = _departure_pos(snap, j)
        d = _departure_dist(x_j, x_G)
        d > 0 && (P_b += m / d)
        _departure_dist(x_j, x_F) < r && (M_bin += m)
    end
    D = max((M_o + m_G) / r, (1 + m_G / M_o) * P_o)
    S = min((M_bin + m_G) / r, (1 + m_G / M_bG) * P_b)
    # 10. Instantaneous energies
    E_ip = 0.5 * max(0.0, v - w)^2 - D
    E_im = 0.5 * (v + w)^2 - S
    E_p = T - D
    frame = Dict{Int,Int}(Int(snap.name[j]) => j for j in F_G if snap.name[j] != 0)
    kind = ref.kind
    t_nb = time_nb(h)
    M_oG = M_o + m_G
    # Interval (k − 1, k)
    aux0 = _DepartureAux(
        true,
        kind,
        t_nb,
        names_G,
        x_G,
        r,
        r_H,
        H,
        H_unnamed,
        D,
        S,
        M_oG,
        false,
        frame,
    )
    qualifies, u_d, w_u =
        k > firstindex(snaps) ? _departure_interval(prev1, aux0, snaps[k - 1], snap, min_members) :
        (false, NaN, NaN)
    aux = _DepartureAux(
        true,
        kind,
        t_nb,
        names_G,
        x_G,
        r,
        r_H,
        H,
        H_unnamed,
        D,
        S,
        M_oG,
        qualifies,
        frame,
    )
    e_db = NaN
    e_dd = NaN
    if qualifies
        e_db = 0.5 * (u_d + w_u)^2 - S
        if prev1.qualifies &&
           prev2.r < prev1.r < r &&
           t_nb - prev2.t_nb < π * sqrt(prev1.r^3 / (8 * prev1.M_oG))
            e_dd = 0.5 * max(0.0, u_d - w_u)^2 - prev1.D
        end
    end
    # State
    state = :undetermined
    reason = :none
    if external_field !== :none
        reason = :external_field
    elseif kind in (:host, :system)
        reason = :before_coalescence
    elseif E_ip > 0
        if !isnan(e_dd)
            e_dd > 0 ? (state = :departed) : (reason = :tests_disagree)
        else
            changed = _departure_group_changed(prev1, aux) || _departure_group_changed(prev2, prev1)
            reason = changed ? :group_changed : :no_displacement
        end
    elseif E_im < 0
        if !isnan(e_db)
            e_db < 0 ? (state = :bound) : (reason = :tests_disagree)
        else
            reason = _departure_group_changed(prev1, aux) ? :group_changed : :no_displacement
        end
    else
        reason = :marginal
    end
    V2 = V^2
    row = IMBHDepartureRow(;
        group...,
        state,
        reason,
        r_group_pc = r * L,
        r_over_rh = r / r_half,
        v_group_kms = v * V,
        n_others,
        r_others_pc = r_H * L,
        w_kms = w * V,
        u_kms = u_d * V,
        w_u_kms = w_u * V,
        v_esc_lo_kms = sqrt(2 * S) * V,
        v_esc_hi_kms = sqrt(2 * D) * V,
        e_inst_departed = E_ip * V2,
        e_inst_bound = E_im * V2,
        e_plain_departed = E_p * V2,
        e_disp_departed = e_dd * V2,
        e_disp_bound = e_db * V2,
    )
    return (row, aux)
end

"""Whether `state` is that of a row beyond the radius that reached the energies."""
@inline _departure_is_beyond(state::Symbol)::Bool =
    state === :departed || state === :bound || state === :undetermined

"""
    _departure_summary(rows, name, external_field) -> IMBHDepartureSummary

Summary of the rows of [`imbh_departure`](@ref) by the rules of its section
on the summary.
"""
function _departure_summary(
    rows::Vector{IMBHDepartureRow},
    name::Int,
    external_field::Symbol,
)::IMBHDepartureSummary
    n_state(x::Symbol) = count(r -> r.state === x, rows)
    n_reason(x::Symbol) = count(r -> r.reason === x, rows)
    counts = (;
        name,
        external_field,
        present_at_end = rows[end].state !== :absent,
        n_inside = n_state(:inside),
        n_departed = n_state(:departed),
        n_bound = n_state(:bound),
        n_undetermined = n_state(:undetermined),
        n_no_cluster = n_state(:no_cluster),
        n_absent = n_state(:absent),
        n_external_field = n_reason(:external_field),
        n_before_coalescence = n_reason(:before_coalescence),
        n_group_changed = n_reason(:group_changed),
        n_no_displacement = n_reason(:no_displacement),
        n_tests_disagree = n_reason(:tests_disagree),
        n_marginal = n_reason(:marginal),
    )
    e = findlast(r -> r.state !== :absent && r.state !== :no_cluster, rows)
    if e === nothing
        all_absent = all(r -> r.state === :absent, rows)
        return IMBHDepartureSummary(;
            counts...,
            departure_state = all_absent ? :absent : :no_cluster,
        )
    end
    n_after_end = length(rows) - e
    end_row = rows[e]
    if end_row.state === :inside
        return IMBHDepartureSummary(;
            counts...,
            departure_state = :inside,
            departure_reason = :inside,
            t_state_myr = end_row.time_myr,
            r_pc = end_row.r_body_pc,
            r_over_rh = end_row.r_body_over_rh,
            v_kms = end_row.v_body_kms,
            reference = end_row.reference,
            bound_status = end_row.bound_status,
            n_rows_after_state = n_after_end,
            n_rows_after_end = n_after_end,
        )
    end
    # Final stretch beyond the radius, bridging single gap rows
    s = e
    j = e - 1
    while j ≥ 1
        st = rows[j].state
        if _departure_is_beyond(st)
            s = j
        elseif (st === :absent || st === :no_cluster) &&
               j ≥ 2 &&
               _departure_is_beyond(rows[j - 1].state)
            s = j
        else
            break
        end
        j -= 1
    end
    concluded(x::Symbol) = x === :departed || x === :bound
    l = findlast(q -> concluded(rows[q].state), s:e)
    L = l === nothing ? 0 : (s:e)[l]
    departure_state = :undetermined
    departure_reason = :none
    departed = missing
    if L > 0
        state_L = rows[L].state
        stands = all(
            q ->
                !_departure_is_beyond(rows[q].state) || (
                    state_L === :departed ? rows[q].e_plain_departed > 0 : rows[q].e_inst_bound < 0
                ),
            (L + 1):e,
        )
        if stands
            departure_state = state_L
            departed = state_L === :departed
        else
            departure_reason = :superseded
        end
    else
        departure_reason = end_row.reason
    end
    k_state = L > 0 ? L : e
    sr = rows[k_state]
    n_reversals = 0
    last_concluded = :none
    for q in s:e
        st = rows[q].state
        concluded(st) || continue
        last_concluded !== :none && st !== last_concluded && (n_reversals += 1)
        last_concluded = st
    end
    t_concluded = NaN
    verdict = departure_state
    if verdict === :departed || verdict === :bound
        q_other = findlast(q -> concluded(rows[q].state) && rows[q].state !== verdict, s:e)
        start = q_other === nothing ? s : (s:e)[q_other] + 1
        q_first = findfirst(q -> rows[q].state === verdict, start:e)
        q_first === nothing || (t_concluded = rows[(start:e)[q_first]].time_myr)
    end
    t_left = NaN
    q_u = findfirst(q -> isfinite(rows[q].u_kms) && rows[q].u_kms > 0, s:e)
    if q_u !== nothing
        ru = rows[(s:e)[q_u]]
        t_left = ru.time_myr - ru.r_group_pc / (ru.u_kms * _IMBH_PC_MYR_PER_KMS)
    end
    return IMBHDepartureSummary(;
        counts...,
        departure_state,
        departed,
        departure_reason,
        t_state_myr = sr.time_myr,
        t_beyond_myr = rows[s].time_myr,
        t_concluded_myr = t_concluded,
        t_left_lower_myr = t_left,
        n_rows_after_state = length(rows) - k_state,
        n_rows_after_end = n_after_end,
        n_reversals,
        r_pc = sr.r_group_pc,
        r_over_rh = sr.r_over_rh,
        v_kms = sr.v_group_kms,
        u_kms = sr.u_kms,
        w_kms = sr.w_kms,
        w_u_kms = sr.w_u_kms,
        v_esc_lo_kms = sr.v_esc_lo_kms,
        v_esc_hi_kms = sr.v_esc_hi_kms,
        v_infinity_kms = departure_state === :departed ? sqrt(2 * sr.e_plain_departed) : NaN,
        n_group = sr.n_group,
        group_mass_msun = sr.group_mass_msun,
        reference = sr.reference,
        bound_status = sr.bound_status,
    )
end

"""
    imbh_departure(snaps::AbstractVector{Snapshot}, name::Integer; bound_sets = nothing,
                   compute_bound_sets = true, imbh_names = [name], cluster_ranges = nothing,
                   host = 0, coalescence_index = 0, max_passes = 100, min_members = 10,
                   external_field = :unknown, beyond_factor = 10.0, centre_kwargs...)
        -> (; rows::Vector{IMBHDepartureRow}, summary::IMBHDepartureSummary)

Departure test of the IMBH of body name `name`: whether an IMBH found farther
than `beyond_factor` half-mass radii from its cluster has left it or is still
bound to it. One [`IMBHDepartureRow`](@ref) per snapshot, in order, and an
[`IMBHDepartureSummary`](@ref) of the series. A row inside the radius carries
no verdict. Arithmetic in N-body units (G = 1); the rows convert lengths with
RBAR [pc], speeds with VSTAR [km s⁻¹], specific energies with VSTAR²
[km² s⁻²] and masses with ZMBAR [M☉].

# Rows
A snapshot without the IMBH's position (`_imbh_index` is 0) gives a row
`:absent`, with `absent_reason = :not_in_snapshot` when no entry carries the
name and `:no_position` otherwise. The reference of the snapshot is that of
[`imbh_trajectory`](@ref) (same keywords and host rule); without a usable
reference the row is `:no_cluster`. Its members ``B`` are the stars of the
bound set under the host restriction, IMBHs included.

The stars are grouped into units: every slot of the pair listing with a
massive star (its massive stars, and for a slot with a negative name whose
first star is massive the second inner component that the binary census
claims among the single stars), then every other massive single star. The
body is the unit of the IMBH. The initial frame ``F_0`` is the massive members
outside the body within ten half-mass radii ``r_h`` of the density centre
(fewer than `min_members`: `:no_cluster`); ``r_\\mathrm{body}`` and
``v_\\mathrm{body}`` are the distance and speed of the body relative to its
centre of mass and mean velocity. With ``r_\\mathrm{body} ≤ f\\, r_h``
(``f`` = `beyond_factor`) the row is `:inside`.

Beyond the radius the group ``G`` is the body with every other unit ``u`` at
distance ``d < r_\\mathrm{lim} = r_\\mathrm{body} (m_\\mathrm{body}/2M_b)^{1/3}``
(``M_b`` the members' mass outside the body) that lies within eight
single-precision spacings of the body or has
``½|v_u − v_\\mathrm{body}|² − (m_\\mathrm{body} + m_u)/d < 0``, decided
against the body alone. Its frame ``F_G`` is the massive members outside the group
within ``10 r_h`` of the density centre (fewer than `min_members`:
`:no_cluster`), ``r`` and ``v`` the distance and speed of the group relative
to it, ``M_{bG}`` the members' mass outside the group. The bodies within the
tidal radius ``r_H = r (m_G/2M_{bG})^{1/3}`` (the Hill radius without the
centrifugal term) give the velocity margin
``w = Σ_H m_u/(m_G + m_u) |v_u − v_G|``. The depth of the well is bracketed
by

    D = max((M_o + m_G)/r, (1 + m_G/M_o) P_o),
    S = min((M_in + m_G)/r, (1 + m_G/M_bG) P_b),

``P`` the potential ``Σ m_j/|x_j − x_G|`` at the group of every other massive
star (``P_o``, mass ``M_o``) or of the members outside the group (``P_b``),
``M_\\mathrm{in}`` the members' mass outside the group closer to the frame's
centre of mass than ``r``. The instantaneous energies are
``E_i^+ = ½ \\max(0, v − w)² − D`` (departure), ``E_i^- = ½ (v + w)² − S``
(binding) and ``E^+ = ½ v² − D``.

The interval between two consecutive rows beyond the radius qualifies when
the second is later than the first and both have the same reference kind,
`:cluster` or `:remnant`, the same group names, none of them 0, and at
least `min_members` frame stars in common by name. Its displacement speed
``u`` is the change of the group's offset from the centre of mass of the
common stars over the interval, with the margin
``w_u = (r_{H,k-1} + r_{H,k})/Δt\\, Σ f``, ``f = m_u/(m_G + m_u)`` over the
units within either tidal radius (the larger of the two for a unit in both;
a unit whose key, the smallest name of its stars, is 0 counts in each row;
a star named 0 is no common frame star). Then
``E_d^- = ½ (u + w_u)² − S_k``; when the interval before qualifies as well,
``r`` grows over the three rows and the span of the three is shorter than
the free-fall time ``π \\sqrt{r_{k-1}^3/(8 (M_o + m_G)_{k-1})}``,
``E_d^+ = ½ \\max(0, u − w_u)² − D_{k-1}``.

State of a row beyond the radius, the first rule that applies:
`:undetermined` with the reason `:external_field` for any external field
other than `:none`, `:before_coalescence` for the reference kinds `:host`
and `:system`; with ``E_i^+ > 0`` `:departed` when ``E_d^+ > 0``,
`:tests_disagree` when ``E_d^+ ≤ 0``, without ``E_d^+`` `:group_changed`
when one of the two intervals before joins groups of different names and
`:no_displacement` otherwise; with ``E_i^- < 0`` `:bound` when
``E_d^- < 0``, `:tests_disagree` when ``E_d^- ≥ 0``, without ``E_d^-``
`:group_changed` or `:no_displacement` by the last interval; otherwise
`:marginal`.

# Summary
The end row is the last row that is neither `:absent` nor `:no_cluster`;
without one the verdict is `:absent` (all rows absent) or `:no_cluster`. An
end row `:inside` gives `:inside`. Otherwise the final stretch runs back from
the end row over rows beyond the radius, bridging single `:absent` or
`:no_cluster` rows. The last `:departed` or `:bound` row of the stretch gives
the verdict when every row beyond the radius after it keeps
``E^+ > 0`` (departed) or ``E_i^- < 0`` (bound); otherwise the verdict is
`:undetermined`, reason `:superseded`; without such a row it is
`:undetermined` with the reason of the end row. The summary also records the
number of reversals between `:departed` and `:bound` along the stretch, the
time from which the verdict holds without reversal, the time of the first
row of the stretch, an estimate of the time of departure, a lower bound for a
group that moves radially outward and slows, ``t − r/u`` at the first row of the
stretch with a positive displacement speed, the
escape speed at infinity ``\\sqrt{2E^+}`` of a departure, and the counts of
every state and reason.

# Arguments
- `snaps`: the snapshots, in time order.
- `name`: body name of the IMBH.
- `bound_sets`, `compute_bound_sets`, `imbh_names`, `cluster_ranges`,
  `host`, `coalescence_index`, `max_passes`, `min_members`,
  `centre_kwargs`: as in [`imbh_trajectory`](@ref); `min_members` is also
  the smallest number of frame stars.
- `external_field`: class of the engine's external field:
  [`tidal_mode`](@ref) of the run, `:external` for a run with the static
  black hole of `[merger.mbh]` (KZ(44) > 0), or `:unknown`; one of `:none`,
  `:linearised`, `:orbit`, `:external`, `:unknown`.
- `beyond_factor`: radius of the test in half-mass radii; finite, ≥ 5.

`ArgumentError` for an empty `snaps`, a `name` not in `imbh_names`, a `host`
outside `0` to the number of clusters, a negative `coalescence_index`, a
`beyond_factor` that is not finite or below 5, a `min_members` below 2, or an
`external_field` outside the list; `DimensionMismatch` for `bound_sets` of
another length than `snaps`.

# Example
```julia
dep = imbh_departure(read_all_conf3(dir), imbh_name; external_field = :none)
dep.summary.departure_state
```
"""
function imbh_departure(
    snaps::AbstractVector{Snapshot},
    name::Integer;
    bound_sets::Union{Nothing,AbstractVector{BoundSet}} = nothing,
    compute_bound_sets::Bool = true,
    imbh_names::AbstractVector{<:Integer} = Int[name],
    cluster_ranges::Union{Nothing,AbstractVector{<:AbstractVector{Int}}} = nothing,
    host::Integer = 0,
    coalescence_index::Integer = 0,
    max_passes::Integer = _BOUND_MAX_PASSES,
    min_members::Integer = _BOUND_MIN_MEMBERS,
    external_field::Symbol = :unknown,
    beyond_factor::Real = 10.0,
    centre_kwargs...,
)
    isempty(snaps) && throw(ArgumentError("imbh_departure: no snapshots"))
    bound_sets === nothing ||
        length(bound_sets) == length(snaps) ||
        throw(
            DimensionMismatch(
                "imbh_departure: $(length(bound_sets)) bound sets for " *
                "$(length(snaps)) snapshots",
            ),
        )
    name in imbh_names || throw(
        ArgumentError(
            "imbh_departure: body $name is not among imbh_names = $(collect(imbh_names))",
        ),
    )
    n_clusters = cluster_ranges === nothing ? 0 : length(cluster_ranges)
    0 ≤ host ≤ n_clusters || throw(
        ArgumentError("imbh_departure: host = $host outside 0:$n_clusters, the cluster indices"),
    )
    coalescence_index ≥ 0 || throw(
        ArgumentError("imbh_departure: coalescence_index must be ≥ 0; got $coalescence_index"),
    )
    (isfinite(beyond_factor) && beyond_factor ≥ 5) || throw(
        ArgumentError("imbh_departure: beyond_factor must be finite and ≥ 5; got $beyond_factor"),
    )
    min_members ≥ 2 ||
        throw(ArgumentError("imbh_departure: min_members must be ≥ 2; got $min_members"))
    external_field in _IMBH_DEPARTURE_FIELDS || throw(
        ArgumentError(
            "imbh_departure: external_field must be one of " *
            "$(join(repr.(_IMBH_DEPARTURE_FIELDS), ", ")); got $(repr(external_field))",
        ),
    )
    ref_kw = (;
        bound_sets,
        compute_bound_sets,
        imbh_names,
        cluster_ranges,
        host,
        coalescence_index,
        max_passes,
        min_members,
        centre_kwargs...,
    )
    rows = IMBHDepartureRow[]
    sizehint!(rows, length(snaps))
    prev1 = _departure_no_aux()
    prev2 = _departure_no_aux()
    for k in eachindex(snaps)
        row, aux = _departure_snapshot(
            snaps,
            k,
            Int(name),
            prev1,
            prev2,
            ref_kw,
            external_field,
            Float64(beyond_factor),
            Int(min_members),
        )
        push!(rows, row)
        prev2 = prev1
        prev1 = aux
    end
    return (; rows, summary = _departure_summary(rows, Int(name), external_field))
end

# ---------------------------------------------------------------------------
# CSV writers
# ---------------------------------------------------------------------------

"""Cell of a Symbol field: `:none` as an empty cell, any other symbol as its name."""
_departure_symbol_cell(s::Symbol)::String = s === :none ? "" : String(s)

"""Columns of [`write_imbh_departure`](@ref) after `imbh_name`."""
const _IMBH_DEPARTURE_HEADER =
    String[String(f) for f in fieldnames(IMBHDepartureRow) if f !== :name]

"""Columns of [`write_imbh_departure_summary`](@ref)."""
const _IMBH_DEPARTURE_SUMMARY_HEADER =
    String[f === :name ? "imbh_name" : String(f) for f in fieldnames(IMBHDepartureSummary)]

"""Cells of one [`IMBHDepartureRow`](@ref) without the name, the symbols as strings."""
_imbh_departure_cells(r::IMBHDepartureRow) = (
    r.time_myr,
    r.index,
    _departure_symbol_cell(r.state),
    _departure_symbol_cell(r.reason),
    _departure_symbol_cell(r.absent_reason),
    _departure_symbol_cell(r.reference),
    _departure_symbol_cell(r.bound_status),
    String(r.external_field),
    r.in_pair,
    r.in_hierarchy,
    r.hierarchy_complete,
    r.n_body,
    r.r_half_pc,
    r.r_body_pc,
    r.r_body_over_rh,
    r.v_body_kms,
    r.n_group_units,
    r.n_group,
    r.group_mass_msun,
    r.r_lim_pc,
    r.n_others,
    r.r_others_pc,
    r.r_group_pc,
    r.r_over_rh,
    r.v_group_kms,
    r.w_kms,
    r.u_kms,
    r.w_u_kms,
    r.v_esc_lo_kms,
    r.v_esc_hi_kms,
    r.e_inst_departed,
    r.e_inst_bound,
    r.e_plain_departed,
    r.e_disp_departed,
    r.e_disp_bound,
)

"""Cells of one [`IMBHDepartureSummary`](@ref), the symbols as strings, `missing` empty."""
_imbh_departure_summary_cells(s::IMBHDepartureSummary) = (
    s.name,
    _departure_symbol_cell(s.departure_state),
    s.departed === missing ? "" : s.departed,
    _departure_symbol_cell(s.departure_reason),
    s.t_state_myr,
    s.t_beyond_myr,
    s.t_concluded_myr,
    s.t_left_lower_myr,
    s.n_rows_after_state,
    s.n_rows_after_end,
    s.n_reversals,
    s.present_at_end,
    s.r_pc,
    s.r_over_rh,
    s.v_kms,
    s.u_kms,
    s.w_kms,
    s.w_u_kms,
    s.v_esc_lo_kms,
    s.v_esc_hi_kms,
    s.v_infinity_kms,
    s.n_group,
    s.group_mass_msun,
    _departure_symbol_cell(s.reference),
    _departure_symbol_cell(s.bound_status),
    s.n_inside,
    s.n_departed,
    s.n_bound,
    s.n_undetermined,
    s.n_no_cluster,
    s.n_absent,
    s.n_external_field,
    s.n_before_coalescence,
    s.n_group_changed,
    s.n_no_displacement,
    s.n_tests_disagree,
    s.n_marginal,
    String(s.external_field),
)

"""
    write_imbh_departure(path, series::AbstractVector{<:Tuple{Integer,Any}}) -> String

Write the departure rows of [`imbh_departure`](@ref) of one or several IMBHs
as CSV. `series` holds `(name, rows)` pairs, `rows` a vector of
[`IMBHDepartureRow`](@ref). A `#` line lists the IMBH names
(`imbh_name=n₁;n₂;…`) and the total number of rows, then one row per
snapshot with the IMBH name first (`imbh_name`) and the other fields in
declaration order; symbols by their name, `:none` and non-finite values as
empty cells, except the field class, whose `none` (no external field) is
written out. An existing file is backed up, never overwritten. Returns the
path.

# Example
```julia
write_imbh_departure("imbh_departure.csv", [(n, imbh_departure(snaps, n).rows) for n in names])
```
"""
function write_imbh_departure(
    path::AbstractString,
    series::AbstractVector{<:Tuple{Integer,Any}},
)::String
    n = sum(p -> length(p[2]), series; init = 0)
    return _imbh_write_series(
        path,
        "n_rows=$n",
        _IMBH_DEPARTURE_HEADER,
        series,
        _imbh_departure_cells,
    )
end

"""
    write_imbh_departure_summary(path, summaries::AbstractVector{IMBHDepartureSummary})
        -> String

Write one [`IMBHDepartureSummary`](@ref) per IMBH as CSV: a `#` line with the
IMBH names (`imbh_name=n₁;n₂;…`) and their number, the header (the fields in
declaration order, `name` written as `imbh_name`) and one row per summary;
symbols by their name, `:none`, `missing` and non-finite values as empty
cells, except the field class, whose `none` (no external field) is written
out. An existing file is backed up, never overwritten. Returns the path.

# Example
```julia
write_imbh_departure_summary("imbh_departure_summary.csv", [imbh_departure(snaps, n).summary])
```
"""
function write_imbh_departure_summary(
    path::AbstractString,
    summaries::AbstractVector{IMBHDepartureSummary},
)::String
    names = Int[s.name for s in summaries]
    return _imbh_write_csv(
        path,
        "imbh_name=$(join(names, ";")) n_imbh=$(length(summaries))",
        _IMBH_DEPARTURE_SUMMARY_HEADER,
        (_imbh_departure_summary_cells(s) for s in summaries),
    )
end
