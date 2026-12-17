# =============================================================================
# Gravitational potential, reduced systems and bound sets of snapshots
# =============================================================================
# The potential is the exact Newtonian pair sum (G = 1, no softening) in
# Float64. On the CPU it is a threaded loop over tiles of contiguous coordinate
# vectors, vectorised by @simd; the potential of a set on itself visits every
# pair once. The KernelAbstractions kernel below evaluates the same sum with
# one work-item per target, the form for a device backend; the tests check it
# against the CPU loop. The engine's own PHI is not used: it excludes the
# companion of a regularised component, is zero for ghosts and single precision
# (notes of 2026-10-14). Regularised pairs enter the energetics as their centre
# of mass: with the companion's potential included, a component's internal
# binding outweighs the energy of the pair's centre of mass, and an escaping
# hard pair would stay in the bound set.

"""Work-group size of the potential kernel (CPU backend: 256 matches a plain threaded loop)."""
const _POTENTIAL_WORKGROUP = 256
"""Targets per task of the one-sided CPU sum."""
const _POTENTIAL_TILE = 64
"""Sources per block of the one-sided CPU sum: four Float64 vectors of this length stay in the L2 cache."""
const _POTENTIAL_BLOCK = 2048
"""Bodies per tile of the symmetric CPU sum."""
const _POTENTIAL_SYM_TILE = 512

@kernel function _potential_kernel!(Φ, @Const(xt), @Const(xs), @Const(ms), ns)
    i = @index(Global)
    @inbounds begin
        xi = xt[1, i]
        yi = xt[2, i]
        zi = xt[3, i]
        acc = zero(eltype(Φ))
        for j in 1:ns
            dx = xs[1, j] - xi
            dy = xs[2, j] - yi
            dz = xs[3, j] - zi
            r2 = dx * dx + dy * dy + dz * dz
            acc += ifelse(r2 > 0, ms[j] / sqrt(r2), zero(acc))
        end
        Φ[i] = -acc
    end
end

"""
    pair_potential(pos, mass; backend = KernelAbstractions.CPU()) -> Vector{Float64}
    pair_potential(targets, sources, source_mass; backend = KernelAbstractions.CPU()) -> Vector{Float64}

Newtonian potential ``Φ_i = −Σ_j m_j / r_{ij}`` (`G = 1`, no softening). The
first form gives the potential of every body of `pos` (3 × n) from all the
others; the second the potential at the points `targets` (3 × `n_t`) of the
bodies at `sources` (3 × `n_s`) with masses `source_mass`, the form that updates
a kept potential when bodies leave or enter a set. Bodies at identical
positions do not interact, which also excludes the self-term. The sum is exact,
`O(n_t n_s)`, in Float64. On the CPU it is a threaded loop over tiles,
vectorised by `@simd`; the first form visits each pair once and holds one
accumulator of n values per task (two tasks per thread), the second streams
blocks of sources through the cache for tiles of targets. The summation order
differs from a sequential sum, so results agree with it to round-off
(≈ 10⁻¹⁵ relative), not bit for bit.

# Example
```julia
Φ = pair_potential([0.0 1.0; 0.0 0.0; 0.0 0.0], [1.0, 2.0])   # [-2.0, -1.0]
```
"""
function pair_potential(
    pos::AbstractMatrix{<:Real},
    mass::AbstractVector{<:Real};
    backend::CPU = CPU(),
)::Vector{Float64}
    size(pos, 1) == 3 || throw(DimensionMismatch("targets must be 3 × n, got $(size(pos))"))
    size(pos, 2) == length(mass) ||
        throw(DimensionMismatch("$(size(pos, 2)) sources but $(length(mass)) source masses"))
    isempty(mass) && return Float64[]
    x, y, z = _coordinate_vectors(pos)
    return _pair_potential_symmetric(x, y, z, Vector{Float64}(mass))
end

function pair_potential(
    targets::AbstractMatrix{<:Real},
    sources::AbstractMatrix{<:Real},
    source_mass::AbstractVector{<:Real};
    backend::CPU = CPU(),
)::Vector{Float64}
    _check_potential_arguments(targets, sources, source_mass)
    nt = size(targets, 2)
    (nt == 0 || isempty(source_mass)) && return zeros(Float64, nt)
    xt, yt, zt = _coordinate_vectors(targets)
    xs, ys, zs = _coordinate_vectors(sources)
    return _pair_potential_tiled(xt, yt, zt, xs, ys, zs, Vector{Float64}(source_mass))
end

"""
    cluster_escape_speed(snap::Snapshot, point::NTuple{3,<:Real}; exclude_names = ()) -> Float64

Escape speed to infinity from `point` [N-body length, the frame of the snapshot]
in the potential of the stars of `snap`: `√(−2Φ)` in N-body velocity units
(`G = 1`), with `Φ` the potential of [`pair_potential`](@ref) at `point`.
Massless stars (the ghosts the engine leaves behind a merger), stars with a
non-finite coordinate and the names in `exclude_names` are left out, which
removes the mutual potential of the two bodies of a merger from the potential
at their place. The potential is that of the stars of the snapshot alone. In a
tidal field the value is an upper bound of the speed needed to reach the tidal
boundary; a mass that is not among the stars, such as the static black hole of
`[merger.mbh]`, is not included, and with one the value is a lower bound. Returns
`NaN` when no star is left or the potential is not negative; throws
`ArgumentError` for a point that is not finite.
"""
function cluster_escape_speed(snap::Snapshot, point::NTuple{3,<:Real}; exclude_names = ())::Float64
    all(isfinite, point) ||
        throw(ArgumentError("cluster_escape_speed: point = $point is not finite"))
    excluded = Set{Int}(Int(k) for k in exclude_names)
    selected = Int[]
    for i in eachindex(snap.mass)
        snap.mass[i] > 0 || continue
        all(k -> isfinite(snap.pos[k, i]), 1:3) || continue
        Int(snap.name[i]) in excluded && continue
        push!(selected, i)
    end
    isempty(selected) && return NaN
    targets = reshape(Float64[point[1], point[2], point[3]], 3, 1)
    sources = Float64.(@view snap.pos[:, selected])
    source_mass = Float64.(@view snap.mass[selected])
    Φ = pair_potential(targets, sources, source_mass)[1]
    return Φ < 0 ? sqrt(-2Φ) : NaN
end

"""Throw `DimensionMismatch` unless `targets`, `sources` are 3 × n and the masses match the sources."""
function _check_potential_arguments(targets, sources, source_mass)::Nothing
    size(targets, 1) == 3 || throw(DimensionMismatch("targets must be 3 × n, got $(size(targets))"))
    size(sources, 1) == 3 || throw(DimensionMismatch("sources must be 3 × n, got $(size(sources))"))
    size(sources, 2) == length(source_mass) || throw(
        DimensionMismatch("$(size(sources, 2)) sources but $(length(source_mass)) source masses"),
    )
    return nothing
end

"""Rows of a 3 × n coordinate matrix as three contiguous Float64 vectors."""
function _coordinate_vectors(a::AbstractMatrix{<:Real})::NTuple{3,Vector{Float64}}
    return (Vector{Float64}(a[1, :]), Vector{Float64}(a[2, :]), Vector{Float64}(a[3, :]))
end

"""
    _pair_potential_tiled(xt, yt, zt, xs, ys, zs, ms) -> Vector{Float64}

One-sided CPU sum of [`pair_potential`](@ref): tasks of `_POTENTIAL_TILE`
targets, each sweeping the sources in blocks of `_POTENTIAL_BLOCK`, the inner
loop over a block vectorised.
"""
function _pair_potential_tiled(
    xt::Vector{Float64},
    yt::Vector{Float64},
    zt::Vector{Float64},
    xs::Vector{Float64},
    ys::Vector{Float64},
    zs::Vector{Float64},
    ms::Vector{Float64},
)::Vector{Float64}
    nt = length(xt)
    ns = length(ms)
    Φ = Vector{Float64}(undef, nt)
    Threads.@threads :dynamic for k in 1:cld(nt, _POTENTIAL_TILE)
        i0 = (k - 1) * _POTENTIAL_TILE + 1
        i1 = min(k * _POTENTIAL_TILE, nt)
        acc = zeros(Float64, i1 - i0 + 1)
        for j0 in 1:_POTENTIAL_BLOCK:ns
            j1 = min(j0 + _POTENTIAL_BLOCK - 1, ns)
            @inbounds for i in i0:i1
                xi = xt[i]
                yi = yt[i]
                zi = zt[i]
                a = 0.0
                @simd for j in j0:j1
                    dx = xs[j] - xi
                    dy = ys[j] - yi
                    dz = zs[j] - zi
                    r2 = muladd(dx, dx, muladd(dy, dy, dz * dz))
                    a += ifelse(r2 > 0.0, ms[j] / sqrt(r2), 0.0)
                end
                acc[i - i0 + 1] += a
            end
        end
        @inbounds for i in i0:i1
            Φ[i] = -acc[i - i0 + 1]
        end
    end
    return Φ
end

"""
    _pair_potential_symmetric(x, y, z, m) -> Vector{Float64}

Potential of a set on itself, visiting every pair once: the tile pairs
`I ≤ J` of `_POTENTIAL_SYM_TILE` bodies are dealt round-robin to two tasks per
thread, each accumulating both members' terms in its own vector of n values;
the vectors are summed at the end.
"""
function _pair_potential_symmetric(
    x::Vector{Float64},
    y::Vector{Float64},
    z::Vector{Float64},
    m::Vector{Float64},
)::Vector{Float64}
    n = length(m)
    nb = cld(n, _POTENTIAL_SYM_TILE)
    ntasks = min(2 * Threads.nthreads(), nb * (nb + 1) ÷ 2)
    parts = Vector{Vector{Float64}}(undef, ntasks)
    Threads.@threads :dynamic for c in 1:ntasks
        acc = zeros(Float64, n)
        q = 0
        for I in 1:nb, J in I:nb
            q += 1
            mod1(q, ntasks) == c && _symmetric_tile!(acc, x, y, z, m, I, J, n)
        end
        parts[c] = acc
    end
    Φ = zeros(Float64, n)
    for p in parts
        Φ .-= p
    end
    return Φ
end

"""Add the pair terms of tiles `I` and `J` (pairs `i < j` within a diagonal tile) to `acc`."""
function _symmetric_tile!(
    acc::Vector{Float64},
    x::Vector{Float64},
    y::Vector{Float64},
    z::Vector{Float64},
    m::Vector{Float64},
    I::Int,
    J::Int,
    n::Int,
)::Nothing
    i0 = (I - 1) * _POTENTIAL_SYM_TILE + 1
    i1 = min(I * _POTENTIAL_SYM_TILE, n)
    j0 = (J - 1) * _POTENTIAL_SYM_TILE + 1
    j1 = min(J * _POTENTIAL_SYM_TILE, n)
    @inbounds for i in i0:i1
        xi = x[i]
        yi = y[i]
        zi = z[i]
        mi = m[i]
        a = 0.0
        @simd for j in (I == J ? i + 1 : j0):j1
            dx = x[j] - xi
            dy = y[j] - yi
            dz = z[j] - zi
            r2 = muladd(dx, dx, muladd(dy, dy, dz * dz))
            w = ifelse(r2 > 0.0, 1.0 / sqrt(r2), 0.0)
            a += m[j] * w
            acc[j] += mi * w
        end
        acc[i] += a
    end
    return nothing
end

"""
    _pair_potential_kernel(backend, targets, sources, source_mass) -> Vector{Float64}

The one-sided sum of [`pair_potential`](@ref) evaluated by the
KernelAbstractions kernel `_potential_kernel!` on `backend` (one work-item per
target); the form a device backend runs.
"""
function _pair_potential_kernel(
    backend::CPU,
    targets::AbstractMatrix{<:Real},
    sources::AbstractMatrix{<:Real},
    source_mass::AbstractVector{<:Real},
)::Vector{Float64}
    _check_potential_arguments(targets, sources, source_mass)
    nt = size(targets, 2)
    ns = length(source_mass)
    (nt == 0 || ns == 0) && return zeros(Float64, nt)
    xt = _device_copy(backend, targets)
    xs = _device_copy(backend, sources)
    ms = _device_copy(backend, source_mass)
    Φ = KernelAbstractions.zeros(backend, Float64, nt)
    _potential_kernel!(backend, _POTENTIAL_WORKGROUP)(Φ, xt, xs, ms, ns; ndrange = nt)
    KernelAbstractions.synchronize(backend)
    return Array(Φ)
end

"""Float64 copy of `a` in the memory of `backend`."""
function _device_copy(backend, a::AbstractArray{<:Real})
    d = KernelAbstractions.allocate(backend, Float64, size(a))
    copyto!(d, Float64.(a))
    return d
end

# ---------------------------------------------------------------------------
# Reduced systems
# ---------------------------------------------------------------------------

"""
    SystemSet

Stars reduced to dynamical systems: single stars, and regularised pairs at
their centre of mass (mass-weighted position and velocity). All arrays are
Float64; `pos` and `vel` are 3 × n. `star1[s]` and `star2[s]` are the star
indices (in the arrays the set was built from) of system `s`, `star2[s] = 0`
for a single star. Pairs come first, in the order given, then the singles in
index order.
"""
struct SystemSet
    mass::Vector{Float64}
    pos::Matrix{Float64}
    vel::Matrix{Float64}
    star1::Vector{Int}
    star2::Vector{Int}
end

"""
    reduce_pairs(mass, pos, vel, pairs) -> SystemSet

Reduce the stars `mass`, `pos`, `vel` (3 × n) to a [`SystemSet`](@ref) in which
each `(i, j)` of `pairs` is one body at the pair's centre of mass. A pair of two
massless stars (the ghosts of a pair that an engine before fork tag v2026.07.30
writes while a chain holds it as one body) is a massless body at the mean of the
two positions and velocities. Throws `ArgumentError` for a star index out of
range or a star in two pairs.
"""
function reduce_pairs(
    mass::AbstractVector{<:Real},
    pos::AbstractMatrix{<:Real},
    vel::AbstractMatrix{<:Real},
    pairs::AbstractVector{<:NTuple{2,Integer}},
)::SystemSet
    n = length(mass)
    size(pos) == (3, n) || throw(DimensionMismatch("pos is $(size(pos)), expected (3, $n)"))
    size(vel) == (3, n) || throw(DimensionMismatch("vel is $(size(vel)), expected (3, $n)"))
    in_pair = falses(n)
    for (i, j) in pairs
        (1 ≤ i ≤ n && 1 ≤ j ≤ n && i != j) ||
            throw(ArgumentError("pair ($i, $j) out of range 1:$n"))
        (in_pair[i] || in_pair[j]) &&
            throw(ArgumentError("star $(in_pair[i] ? i : j) belongs to two pairs"))
        in_pair[i] = in_pair[j] = true
    end
    np = length(pairs)
    ns = np + (n - 2np)
    m = Vector{Float64}(undef, ns)
    x = Matrix{Float64}(undef, 3, ns)
    v = Matrix{Float64}(undef, 3, ns)
    s1 = Vector{Int}(undef, ns)
    s2 = zeros(Int, ns)
    for (s, (i, j)) in enumerate(pairs)
        mi, mj = Float64(mass[i]), Float64(mass[j])
        M = mi + mj
        m[s] = M
        if M > 0
            for k in 1:3
                x[k, s] = (mi * pos[k, i] + mj * pos[k, j]) / M
                v[k, s] = (mi * vel[k, i] + mj * vel[k, j]) / M
            end
        else
            # two massless stars have no centre of mass: the mean of the two
            for k in 1:3
                x[k, s] = 0.5 * (pos[k, i] + pos[k, j])
                v[k, s] = 0.5 * (vel[k, i] + vel[k, j])
            end
        end
        s1[s] = i
        s2[s] = j
    end
    s = np
    for i in 1:n
        in_pair[i] && continue
        s += 1
        m[s] = mass[i]
        for k in 1:3
            x[k, s] = pos[k, i]
            v[k, s] = vel[k, i]
        end
        s1[s] = i
    end
    return SystemSet(m, x, v, s1, s2)
end

"""Sorted star indices of the systems `systems` of `sys`."""
function _system_stars(sys::SystemSet, systems::AbstractVector{Int})::Vector{Int}
    out = Int[]
    sizehint!(out, 2length(systems))
    for s in systems
        push!(out, sys.star1[s])
        sys.star2[s] > 0 && push!(out, sys.star2[s])
    end
    return sort!(out)
end

# ---------------------------------------------------------------------------
# Bound set
# ---------------------------------------------------------------------------

"""
    BoundSet

Result of the iterative energetic unbinding of [`bound_set`](@ref):

- `stars`: sorted star indices of the bound systems
- `systems`: indices of the bound systems in the [`SystemSet`](@ref)
- `passes`: energy evaluations of the iteration that gave the result
- `status`: `:converged` (a pass in the set's own frame changed nothing: no
  member with ``E ≥ 0`` and no other system with ``E < 0``), `:pass_limit` (the
  last of `max_passes` passes still changed the set; the set is not verified)
  or `:dissolved` (fewer than `min_members` systems remained)
- `v_ref`: mass-weighted mean velocity of the bound systems
- `kinetic`: ``T = ½ Σ M |V − v_ref|²`` of the bound systems
- `potential`: ``W = ½ Σ M Φ`` with Φ from the bound systems only
- `excluded`: stars left out before the iteration (components of pairs split
  by a subset selection)
"""
struct BoundSet
    stars::Vector{Int}
    systems::Vector{Int}
    passes::Int
    status::Symbol
    v_ref::NTuple{3,Float64}
    kinetic::Float64
    potential::Float64
    excluded::Vector{Int}
end

"""
Default limit on unbinding passes of one start (a safety bound; convergence takes a few passes).
"""
const _BOUND_MAX_PASSES = 100
"""Default number of systems below which a set counts as dissolved."""
const _BOUND_MIN_MEMBERS = 10

"""
    bound_set(sys::SystemSet; potential = nothing, max_passes = 100, min_members = 10,
              backend = KernelAbstractions.CPU()) -> BoundSet
    bound_set(snap::Snapshot, idx = 1:nparticles(snap); kwargs...) -> BoundSet

Self-bound subset of the systems by iterative energetic unbinding. A system
belongs to the set when ``½|V − v_\\mathrm{ref}|² + Φ < 0``, Φ being the
potential at the system of the current set and ``v_\\mathrm{ref}`` the
mass-weighted mean velocity of that set. Every system handed in is tested at
every pass, so a system removed in one pass can return in a later one, and the
result is a set that a further pass leaves unchanged. A pass removes the
members that are unbound and admits the other systems that are bound; it does
both at once only when that lowers the energy ``T + W`` of the set in its own
frame, which makes the iteration end.

The first pass needs a reference velocity from outside the set, and two are
tried. The mean velocity of all systems is the frame of a bound pair of
clusters and of a small system. The mean velocity of the more strongly bound
half of the systems, by potential, is not moved by unbound bodies that carry
momentum, such as kept escapers or the ejecta of a merger. Of the two results
a converged one is preferred to one at the pass limit and that to a dissolved
one; of two with the same status the one of lower energy is taken, and the
first when both reach the same set or both dissolve. The potential is
kept for every system and updated by the systems that left and entered the
set, `O(n·n_changed)` per pass.

A massless system is never a member and enters neither start velocity. In a
snapshot it is a ghost, the entry of a body that the engine integrates inside
another object (a merged hierarchy, a chain) and keeps at rest 10⁶ N-body
lengths away, where its energy is negative whenever the cluster moves slower
than the escape speed at that distance. `min_members` counts massive systems.

A snapshot can hold more than one such set: two self-bound objects, or a close
pair that is not reduced to its centre of mass and escapes, which stays or
leaves as a whole. The routine then returns the set of lower energy among
those its two starts reach. The energy criterion is that of the unbinding of
Springel et al. 2001 (doi:10.1046/j.1365-8711.2001.04912.x), whose procedure
removes particles only; the re-admission, the two starts and the choice by
energy are this routine's. The criterion holds system by system and bounds the
energy of the set only by ``T < 2|W|``: a converged set can have ``T + W > 0``,
as the members of a progenitor that a merger has spread over the remnant do;
`kinetic` and `potential` of the result tell. `potential` may pass the
potential of every system from all the others when it is already known (it is
not modified).

The snapshot form reduces the regularised pairs of the snapshot among the
stars `idx` to their centres of mass first; a pair with only one component in
`idx` is left out and listed in `excluded`. `stars` are then snapshot indices.

Throws `ArgumentError` for `max_passes < 1` or `min_members < 2`. A pass limit
reached without convergence is reported by `status` and a warning.
"""
function bound_set(
    sys::SystemSet;
    potential::Union{Nothing,AbstractVector{<:Real}} = nothing,
    max_passes::Integer = _BOUND_MAX_PASSES,
    min_members::Integer = _BOUND_MIN_MEMBERS,
    backend = CPU(),
)::BoundSet
    max_passes ≥ 1 || throw(ArgumentError("max_passes must be ≥ 1, got $max_passes"))
    min_members ≥ 2 || throw(ArgumentError("min_members must be ≥ 2, got $min_members"))
    n = length(sys.mass)
    Φ_all =
        potential === nothing ? pair_potential(sys.pos, sys.mass; backend = backend) :
        Vector{Float64}(potential)
    length(Φ_all) == n ||
        throw(DimensionMismatch("potential has $(length(Φ_all)) entries for $n systems"))
    v_all, v_core = _start_velocities(sys, Φ_all)
    kw = (; max_passes = max_passes, min_members = min_members, backend = backend)
    # The mean velocity of all systems is the frame of the set its first pass tests.
    result = _unbind(sys, Φ_all, v_all; own_frame = true, kw...)
    other = _unbind(sys, Φ_all, v_core; own_frame = false, kw...)
    _bound_better(other, result) && (result = other)
    if result.status === :pass_limit
        passes = result.passes
        set = result.systems
        @warn "Bound set not converged after $passes passes ($(length(set)) systems left); raise [postprocess] bound_max_passes"
    end
    return result
end

"""
    _start_velocities(sys, Φ_all) -> (v_all, v_core)

Reference velocities of the first unbinding pass. `v_all`, the mass-weighted
mean velocity of all systems, is the frame of a bound pair of clusters and of a
small system. `v_core`, that of the `cld(n, 2)` systems of lowest `Φ_all` (ties
by the lower index), is not moved by unbound bodies that carry momentum, such
as kept escapers or the ejecta of a merger.
"""
function _start_velocities(sys::SystemSet, Φ_all::Vector{Float64})::NTuple{2,NTuple{3,Float64}}
    # massless systems (ghosts) are no part of either frame, wherever they stand in the potential
    massive = findall(>(0), sys.mass)
    order = sortperm(@view Φ_all[massive])
    core = massive[order[1:cld(length(massive), 2)]]
    return (_mean_velocity(sys, massive), _mean_velocity(sys, core))
end

"""Rank of the status of an unbinding result: converged, pass limit, dissolved."""
_bound_rank(b::BoundSet)::Int = b.status === :converged ? 0 : b.status === :pass_limit ? 1 : 2

"""
Whether the unbinding result `b` replaces `a`: a better status, or the same status with another set
of lower ``T + W``. Two results with the same set, whose energies differ in the last digits by the
order of their sums, and two dissolved results leave `a` in place.
"""
function _bound_better(b::BoundSet, a::BoundSet)::Bool
    rb, ra = _bound_rank(b), _bound_rank(a)
    rb == ra || return rb < ra
    rb == 2 && return false
    b.systems == a.systems && return false
    return b.kinetic + b.potential < a.kinetic + a.potential
end

"""Energy ``Σ m (½|V − v|² + ½Φ)`` of the members in their own frame, v their mean velocity."""
function _set_energy(sys::SystemSet, member::BitVector, Φ::Vector{Float64})::Float64
    set = findall(member)
    v = _mean_velocity(sys, set)
    H = 0.0
    @inbounds for s in set
        v2 = (sys.vel[1, s] - v[1])^2 + (sys.vel[2, s] - v[2])^2 + (sys.vel[3, s] - v[3])^2
        H += sys.mass[s] * (0.5 * v2 + 0.5 * Φ[s])
    end
    return H
end

"""
    _unbind(sys, Φ_all, v_start; own_frame, max_passes, min_members, backend) -> BoundSet

Unbinding iteration of [`bound_set`](@ref) from one start: `Φ_all` is the
potential of every system from all the others (not modified), `v_start` the
reference velocity of the first pass; later passes take the mass-weighted mean
velocity of the members. Each pass evaluates ``E = ½|V − v|² + Φ`` of every
system, Φ from the current members; members with ``E ≥ 0`` leave, other
systems with ``E < 0`` enter. The iteration converges on a pass that changes
nothing and tests in the frame of the set: any pass after the first, and the
first one when `own_frame` says that `v_start` is the mean velocity of all
systems. Does not warn on the pass limit.
"""
function _unbind(
    sys::SystemSet,
    Φ_all::Vector{Float64},
    v_start::NTuple{3,Float64};
    own_frame::Bool,
    max_passes::Integer,
    min_members::Integer,
    backend,
)::BoundSet
    n = length(sys.mass)
    # A massless system is no member of any set: in a snapshot it is a ghost, the entry of a
    # body that the engine integrates inside another object, kept at rest far from the
    # cluster, where the energy test would admit it whenever the cluster moves slowly.
    massive = BitVector(m > 0 for m in sys.mass)
    member = copy(massive)
    # Potential at every system, member or not, of the current members other than itself.
    Φ = copy(Φ_all)
    passes = 0
    status = :pass_limit
    while passes < max_passes
        if count(member) < min_members
            status = :dissolved
            break
        end
        passes += 1
        v = passes == 1 ? v_start : _mean_velocity(sys, findall(member))
        E = Vector{Float64}(undef, n)
        @inbounds for s in 1:n
            v2 = (sys.vel[1, s] - v[1])^2 + (sys.vel[2, s] - v[2])^2 + (sys.vel[3, s] - v[3])^2
            E[s] = 0.5 * v2 + Φ[s]
        end
        # A member leaves unless its energy is negative: a NaN does not keep it.
        out = findall(s -> member[s] && !(E[s] < 0), 1:n)
        into = findall(s -> !member[s] && massive[s] && E[s] < 0, 1:n)
        if isempty(out) && isempty(into)
            # A first pass in a start velocity that is not the frame of the set proves nothing.
            (passes > 1 || own_frame) || continue
            status = :converged
            break
        end
        # Tested in the frame of the set, as from the second pass on: removing the unbound
        # members does not raise the energy H of the set in that frame, and admitting the
        # bound outsiders lowers it. Both at once need not: two
        # bodies bound only through each other, one of them a member, would change places
        # for ever, so that move is made only when it lowers H. H then falls from pass to
        # pass over a finite number of sets.
        ΔΦ_out =
            isempty(out) ? Float64[] :
            pair_potential(sys.pos, sys.pos[:, out], sys.mass[out]; backend = backend)
        ΔΦ_in =
            isempty(into) ? Float64[] :
            pair_potential(sys.pos, sys.pos[:, into], sys.mass[into]; backend = backend)
        if isempty(into)
            member[out] .= false
            Φ .-= ΔΦ_out
        elseif isempty(out)
            member[into] .= true
            Φ .+= ΔΦ_in
        else
            trial = copy(member)
            trial[out] .= false
            trial[into] .= true
            Φ_trial = Φ .- ΔΦ_out .+ ΔΦ_in
            if _set_energy(sys, trial, Φ_trial) < _set_energy(sys, member, Φ)
                copyto!(member, trial)
                copyto!(Φ, Φ_trial)
            else
                member[out] .= false
                Φ .-= ΔΦ_out
            end
        end
    end
    set = findall(member)
    # The last allowed pass may have left fewer systems than a set needs.
    status === :pass_limit && length(set) < min_members && (status = :dissolved)
    vref = isempty(set) ? (NaN, NaN, NaN) : _mean_velocity(sys, set)
    T = 0.0
    W = 0.0
    @inbounds for s in set
        T +=
            0.5 *
            sys.mass[s] *
            (
                (sys.vel[1, s] - vref[1])^2 +
                (sys.vel[2, s] - vref[2])^2 +
                (sys.vel[3, s] - vref[3])^2
            )
        W += 0.5 * sys.mass[s] * Φ[s]
    end
    return BoundSet(_system_stars(sys, set), set, passes, status, vref, T, W, Int[])
end

function bound_set(
    snap::Snapshot,
    idx::AbstractVector{<:Integer} = 1:nparticles(snap);
    kwargs...,
)::BoundSet
    sub = collect(Int, idx)
    sys, excluded = _snapshot_systems(snap, sub)
    b = bound_set(sys; kwargs...)
    return BoundSet(
        sort!([sub[i] for i in b.stars]),
        b.systems,
        b.passes,
        b.status,
        b.v_ref,
        b.kinetic,
        b.potential,
        sort!([sub[i] for i in excluded]),
    )
end

"""
    bound_set(mass, pos, vel; pairs = NTuple{2,Int}[], kwargs...) -> BoundSet

Array form: the stars `mass`, `pos`, `vel` (3 × n) with the regularised `pairs`
reduced to their centres of mass ([`reduce_pairs`](@ref)); `stars` index the
arrays.
"""
function bound_set(
    mass::AbstractVector{<:Real},
    pos::AbstractMatrix{<:Real},
    vel::AbstractMatrix{<:Real};
    pairs::AbstractVector{<:NTuple{2,Integer}} = NTuple{2,Int}[],
    kwargs...,
)::BoundSet
    return bound_set(reduce_pairs(mass, pos, vel, pairs); kwargs...)
end

"""Mass-weighted mean velocity of the systems `set`."""
function _mean_velocity(sys::SystemSet, set::AbstractVector{Int})::NTuple{3,Float64}
    M = 0.0
    px = py = pz = 0.0
    @inbounds for s in set
        m = sys.mass[s]
        m == 0 && continue    # a massless system has no part in it, whatever its velocity holds
        M += m
        px += m * sys.vel[1, s]
        py += m * sys.vel[2, s]
        pz += m * sys.vel[3, s]
    end
    return (px / M, py / M, pz / M)
end

"""
    _snapshot_systems(snap, sub) -> (SystemSet, excluded)

Systems of the snapshot stars `sub`: the regularised pairs with both
components in `sub` reduced to their centres of mass, the components of pairs
split by `sub` left out (`excluded`, positions in `sub`). The stars of a
hierarchical merger (negative `pair_name`) stay single: its stars 2k − 1 and 2k
are an inner component and the outer body or the two inner components, whose
orbit is not integrated while the merger lasts. Star indices of the
`SystemSet` are positions in `sub` without the excluded ones re-numbered, i.e.
`sub[star1[s]]` is a snapshot index.
"""
function _snapshot_systems(snap::Snapshot, sub::Vector{Int})
    n = nparticles(snap)
    local_of = zeros(Int, n)
    for (q, i) in enumerate(sub)
        (1 ≤ i ≤ n) || throw(ArgumentError("star index $i out of range 1:$n"))
        local_of[i] = q
    end
    pairs = NTuple{2,Int}[]
    drop = falses(length(sub))
    for (k, (a, b)) in enumerate(pair_indices(snap))
        !isempty(snap.pair_name) && snap.pair_name[k] < 0 && continue
        qa, qb = local_of[a], local_of[b]
        if qa > 0 && qb > 0
            push!(pairs, (qa, qb))
        elseif qa > 0 || qb > 0
            drop[max(qa, qb)] = true
        end
    end
    excluded = findall(drop)
    mass = Float64.(@view snap.mass[sub])
    pos = Float64.(@view snap.pos[:, sub])
    vel = Float64.(@view snap.vel[:, sub])
    if isempty(excluded)
        return reduce_pairs(mass, pos, vel, pairs), excluded
    end
    keep = findall(!, drop)
    renumber = zeros(Int, length(sub))
    renumber[keep] = 1:length(keep)
    sys = reduce_pairs(
        mass[keep],
        pos[:, keep],
        vel[:, keep],
        [(renumber[a], renumber[b]) for (a, b) in pairs],
    )
    # Map the star indices back to positions in `sub`.
    return SystemSet(
        sys.mass,
        sys.pos,
        sys.vel,
        keep[sys.star1],
        [s == 0 ? 0 : keep[s] for s in sys.star2],
    ),
    excluded
end
