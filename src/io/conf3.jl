# =============================================================================
# Reader for Nbody6++ conf.3 snapshot files (Fortran unformatted binary)
# =============================================================================
#
# Layout:
#   Record 1:  NTOT, MODEL, NRUN, NK                     (4 × Int32)
#   Record 2:  Bulk array containing params + all particle data
#
# Record 2 layout (Nbody6PPGPU-beijing output.F):
#   AS(1:NK)            — header parameters
#   BODYS(1:NTOT)       — masses
#   RHOS(1:NTOT)        — local densities
#   XNS(1:NTOT)         — neighbour numbers (unused)
#   XS(1:3, 1:NTOT)     — positions (Fortran column-major)
#   VS(1:3, 1:NTOT)     — velocities (Fortran column-major)
#   PHI(1:NTOT)         — potentials
#   NAME(1:NTOT)        — particle identifiers (Int32)
#
# NTOT = N + NPAIRS: entries 1:N are the stars, the components of regularised
# pair k being entries 2k − 1 and 2k; entry N + k is the centre of mass of
# pair k. NPAIRS is AS(2).
# During a chain regularisation the members are ghosts in the engine's arrays
# (mass 0, first coordinate 10⁶, name kept) except the reference body, which
# stands for the chain under NAME = 0; output.F restores the members from the
# chain. From fork tag v2026.07.30 each member is written in its own slot under
# its own name. Earlier engines write the reference slot under NAME = 0 with the
# data of one member: of the member it stands for, the members whose own slots
# come before it and a pair the chain holds as one body (which has no slot), the
# last in chain order; the earlier slots and the pair's components stay ghosts,
# and the data of the others of that set are not written.
# The members of a merged hierarchy are ghosts as well, and output.F restores
# them from the merger tables: from fork tag v2026.07.32 every member, with its
# own data in the place of its name; before, completely for a triple only. In a
# file of such an engine the following holds. In a quadruple of
# two pairs KSREG has exchanged the ghost of the second inner component with the
# outer pair's c.m. entry: that component is written in the slot's second column
# with its mass, at the position and velocity of the outer pair's c.m. and under
# that pair's c.m. name, and its own name stands on the outer pair's entry. For
# a hierarchy of a hierarchy (MERGE2: quartet [[B,S],S] and above; the c.m. name
# is lowered by 2 N₀ per level) output.F sets masses only: in the arrays the
# slot's first star stands for the whole inner system at its centre of mass, the
# second star keeps its name and carries mass and position of the body that
# joined last, and the other members are ghosts; in the file the first star
# carries the inner system or a part of it, most ghosts a mass at the ghost
# coordinate, and a ghost pair either stars with a mass at the place and with the
# velocity the pair had when absorbed beside an entry without mass, or massless
# stars beside an entry with the mass of another member.
# read_conf3 keeps every entry as written; read_all_conf3 restores the name from
# neighbours and brings the members of such hierarchies to the form of the arrays.

"""
    read_conf3(path::AbstractString) -> Snapshot

Read a single conf.3 snapshot from a Fortran unformatted binary file.
Supports both the bulk-array format (one record for all data) and the
legacy per-particle record format. The centre-of-mass entries of regularised
pairs, which follow the stars in the file, are dropped (their count and names
are kept as `npairs` and `pair_name` of the returned [`Snapshot`](@ref)); every
star is kept. A file written by an engine before fork tag v2026.07.30 while a
chain regularisation is active carries one chain member under the name 0; the
star is kept under that name, which is no name: products that go by name need
`read_all_conf3`, which restores it from the neighbouring snapshots or leaves
the star out. The members of a merged hierarchy of four or more bodies are kept
as an engine before v2026.07.32 writes them as well (a mass at the ghost coordinate or on the
stars of a ghost pair, the inner system or a part of it on the slot's first
star); `read_all_conf3` brings them to the form of the engine's arrays with the
masses of the pair entries, which the snapshot keeps as `pair_mass`. Throws `ArgumentError` when the header pair count is
inconsistent with the number of entries.
"""
function read_conf3(path::AbstractString)::Snapshot
    open(path, "r") do io
        return _read_conf3_snapshot(io)
    end
end

"""
    _conf3_files(dir, pattern = "conf.3_*") -> Vector{String}

Names of the snapshot files of `dir` in time order: the bare file (`pattern` without
its `_*` suffix, the legacy single snapshot written at the start) first, then the
stamped files by the number after the prefix. A stamped name whose suffix is not a
number sorts last.
"""
function _conf3_files(dir::AbstractString, pattern::AbstractString = "conf.3_*")::Vector{String}
    prefix = replace(pattern, "*" => "")
    bare = replace(pattern, "_*" => "")

    files = filter(readdir(dir; join = false)) do f
        startswith(f, prefix) || f == bare
    end
    # Sort numerically by the suffix after the prefix. Suffixes may be integer
    # (conf.3_10) or decimal (conf.3_0.5, conf.3_10.0) depending on DELTAT; both
    # must parse so that time-order is preserved for downstream evolution plots.
    sort!(files; by = f -> begin
        f == bare && return -Inf
        suffix = replace(f, prefix => ""; count = 1)
        something(tryparse(Float64, suffix), Inf)
    end)
    return files
end

"""
    read_all_conf3(dir, pattern = "conf.3_*"; threaded = Threads.nthreads() > 1) -> Vector{Snapshot}

Read every conf.3 snapshot matching `pattern` in `dir`, ordered by the
numeric time suffix. With `threaded = true` (the default in a Julia session
started with more than one thread) the files are read in chunks on
`Threads.@spawn` tasks and assembled in file order, which matters once a
run holds hundreds of snapshots of 10⁵ particles; the result is identical
to the serial read. Corrupt files are skipped with a warning each.

A snapshot of an engine before fork tag v2026.07.30 that carries a chain member
under the name 0 gets the name from the nearest earlier and later snapshots
without such a star: the name that is absent from this snapshot, or that of a
massless ghost of it, whose mass in a neighbouring snapshot equals the mass of
the unnamed star; a ghost whose name is taken gets the absent name when there is
exactly one. Without a match, a single absent name is taken when the snapshot
has no such ghost (the mass of the body changed between the snapshots). A star
that no name fits is left out of its snapshot, as is a ghost whose name was
taken and that could not be given one: products go by name, and a body of
unknown name (it can be an IMBH) would enter them as an ordinary star. Unnamed
entries among the components of regularised pairs stay, so that the pair layout
holds. One log line reports the counts.

The members of a merged hierarchy of four or more bodies, which an engine before
fork tag v2026.07.32 writes without their own data, are brought to the form they have in the
engine's arrays. A star with a mass at the ghost coordinate (first coordinate
within 10³ of 10⁶ N-body lengths, slower than one velocity unit) and a star of
a pair whose centre-of-mass entry carries no mass are read as massless ghosts:
with a mass they would stand 10⁶ lengths from the cluster, or at a stale place
with a stale velocity, in every sum over the stars. In a snapshot with such
entries the first star of the slot of a hierarchy of a hierarchy is given the
mass of its inner system, the mass of the slot's entry less the slot's second
star (a slot whose second star is massless is a hierarchy absorbed by another
one and stays a ghost). The sum of the masses is then that of the bodies, and the centre of mass
of every hierarchy is in place. The single members are not in the file: the
slot's first star stands for its inner system, and the name on the slot's
second star carries the data of the body that joined last. One log line
reports the counts.

[`read_conf3`](@ref) does none of this.
"""
function read_all_conf3(
    dir::AbstractString,
    pattern::AbstractString = "conf.3_*";
    threaded::Bool = Threads.nthreads() > 1,
)::Vector{Snapshot}
    files = _conf3_files(dir, pattern)

    isempty(files) &&
        (@warn "No snapshot files matching '$pattern' found in $dir"; return Snapshot[])

    snaps = _read_ordered(
        Snapshot,
        read_conf3,
        dir,
        files;
        desc = "Reading snapshots: ",
        what = "snapshot",
        threaded = threaded,
    )
    counts = _restore_chain_names!(snaps)
    if counts.files > 0
        for k in eachindex(snaps)
            snaps[k] = _without_unnamed(snaps[k])
        end
        msg =
            "$(counts.files) snapshots carry a chain member without its name (engine before " *
            "v2026.07.30): name restored from the neighbouring snapshots in $(counts.restored), " *
            "the unnamed star left out in $(counts.unresolved)"
        if counts.unresolved == 0
            @info msg
        else
            @warn msg
        end
    end
    n_files = 0
    parked = 0
    ghost_pair_stars = 0
    slots = 0
    for snap in snaps
        c = _ghost_hierarchy_members!(snap)
        n_files += c.parked + c.ghost_pair_stars > 0
        parked += c.parked
        ghost_pair_stars += c.ghost_pair_stars
        slots += c.slots
    end
    if n_files > 0
        @info "$(n_files) snapshots hold members of merged hierarchies of four or more bodies " *
              "without their own data (engine before v2026.07.32): $(parked) entries at the ghost " *
              "coordinate and $(ghost_pair_stars) stars of ghost pairs read as massless, the " *
              "first star of $(slots) slots given the mass of its inner system"
    end
    return snaps
end

"""
First coordinate, in N-body lengths, at which the engine keeps a body that it
integrates inside another object (a merged hierarchy, a chain): such an entry
has no position of its own.
"""
const _GHOST_COORDINATE = 1.0f6

"""
Half-width of the window about the ghost coordinate [N-body lengths] and the
largest speed [N-body velocities] of an entry that counts as kept there. With
`KZ(31) > 0` the engine corrects the centre of mass before it writes a snapshot
and shifts every entry, ghosts included, by the correction (`cmcorr.f`): a
ghost is then written at 10⁶ − Δx with the velocity −Δv (3 × 10⁻¹⁰ in the runs
at hand). A body that travelled that far is faster: it needs more than
10⁶ time units at the speed limit (the slowest on record there: 47).
"""
const _GHOST_WINDOW = 1.0f3
const _GHOST_SPEED = 1.0f0

"""
    _is_parked(snap::Snapshot, i::Integer) -> Bool

Whether star `i` of `snap` is written with a mass at the ghost coordinate: its
first coordinate within [`_GHOST_WINDOW`](@ref) of it and its speed at most
[`_GHOST_SPEED`](@ref). A star that moves through that coordinate is a star.
"""
@inline function _is_parked(snap::Snapshot, i::Integer)::Bool
    snap.mass[i] > 0 || return false
    abs(snap.pos[1, i] - _GHOST_COORDINATE) ≤ _GHOST_WINDOW || return false
    v2 = snap.vel[1, i]^2 + snap.vel[2, i]^2 + snap.vel[3, i]^2
    return v2 ≤ _GHOST_SPEED^2
end

"""
    _is_deep_slot(snap::Snapshot, p::Integer) -> Bool

Whether slot `p` of the pair listing is a hierarchy of a hierarchy (a quartet
[[B,S],S] and above). The engine names the centre of mass of a merged
hierarchy −(name of the slot's first star) and lowers that name by twice the
initial number of bodies for every further level (`merge.f`, `merge2.f`), so
the slot is one when its name is negative and is not minus the name of its
first star. False when the pair names are unknown or the first star is unnamed.
"""
@inline function _is_deep_slot(snap::Snapshot, p::Integer)::Bool
    isempty(snap.pair_name) && return false
    first_name = Int(snap.name[2p - 1])
    return snap.pair_name[p] < 0 && first_name != 0 && -Int(snap.pair_name[p]) != first_name
end

"""
Largest difference of two sums of the Float32 masses of a hierarchy, relative
to the mass of its centre-of-mass entry, at which they count as equal: four
rounding units, since the masses of at most eight members are rounded each to
half a unit. A member lighter than this fraction of its hierarchy is not seen.
"""
const _MASS_CLOSURE = 4 * Float64(eps(Float32))

"""Number of the bodies nearest to a hierarchy among which its members above the first level are sought."""
const _N_MEMBER_CANDIDATES = 16

"""
    _holds_members(snap::Snapshot, p::Integer) -> Bool

Whether the file holds the members of the merged hierarchy in slot `p` of the
pair listing each in its own place, as the engine writes them from fork tag
v2026.07.32 and as earlier engines write a triple. The mass of the slot's entry
then exceeds that of its two stars: the other members stand elsewhere. Two kinds
of slot of an earlier engine are excluded. In a quadruple of two pairs the
second star has the name of the outer pair's centre of mass, and the entry of
that pair the star's name, which is the smaller one. In a hierarchy of a
hierarchy a member stands at the ghost coordinate with its mass (`read_conf3`),
or the two stars have the mass of the entry ([`read_all_conf3`](@ref)). False
when the names or masses of the pair entries are unknown or a star of the slot
has no mass (a hierarchy that another one absorbed).
"""
function _holds_members(snap::Snapshot, p::Integer)::Bool
    (length(snap.pair_mass) == snap.npairs == length(snap.pair_name)) || return false
    a, b = 2p - 1, 2p
    (snap.pair_name[p] < 0 && snap.mass[a] > 0 && snap.mass[b] > 0) || return false
    M = Float64(snap.pair_mass[p])
    rest = M - Float64(snap.mass[a]) - Float64(snap.mass[b])
    rest > _MASS_CLOSURE * M || return false
    _is_deep_slot(snap, p) && return !any(i -> _is_parked(snap, i), eachindex(snap.mass))
    return !any(1:(snap.npairs)) do q
        0 < snap.pair_name[q] < snap.name[b] &&
            abs(Float64(snap.pair_mass[q]) - rest) ≤ _MASS_CLOSURE * M
    end
end

"""
    _hierarchy_members(snap::Snapshot, p::Integer, claimed) -> NamedTuple or nothing

Members of the merged hierarchy in slot `p` of the pair listing beside its two
stars: `singles`, the columns of those among the single stars, `slots`, the
pairs and hierarchies that joined as a whole (they have a slot of their own), and
`inner`, the column of the second star of the inner pair (the first is
`2p − 1`). `nothing` when the file does not hold them
([`_holds_members`](@ref)) or no set of bodies has the mass that is asked for.
Singles with `claimed[j]` are passed over.

The mass of the slot's entry less that of its two stars is the mass of the other
members ([`_MASS_CLOSURE`](@ref)). At the first level that is one body, the
second inner star or an outer pair, sought among all singles and slots; every
further level adds one body, and sets of two to four are formed from the
[`_N_MEMBER_CANDIDATES`](@ref) bodies nearest to the first star. Of several sets
of the right mass the one whose farthest body is nearest is taken, so that in a
model with equal masses the members are the nearest bodies.

The body that joined the inner pair first is the nearest of them: when it is a
pair, the slot's second star is the second star of the inner pair; otherwise
the slot's second star is that body, and the second star of the inner pair is
the nearest of the single members.
"""
function _hierarchy_members(snap::Snapshot, p::Integer, claimed::AbstractVector{Bool})
    _holds_members(snap, p) || return nothing
    a, b = 2p - 1, 2p
    M = Float64(snap.pair_mass[p])
    rest = M - Float64(snap.mass[a]) - Float64(snap.mass[b])
    tol = _MASS_CLOSURE * M
    n_ks = 2 * snap.npairs
    # bodies that can be a member: (distance² from the first star, mass, column of a
    # single or minus the number of a slot)
    bodies = Tuple{Float64,Float64,Int}[]
    deep = _is_deep_slot(snap, p)
    fits(m) = deep ? m ≤ rest + tol : abs(m - rest) ≤ tol
    xa = ntuple(d -> Float64(snap.pos[d, a]), 3)
    d2(x) = (x[1] - xa[1])^2 + (x[2] - xa[2])^2 + (x[3] - xa[3])^2
    @inbounds for j in (n_ks + 1):length(snap.mass)
        m = Float64(snap.mass[j])
        (m > 0 && !claimed[j] && fits(m)) || continue
        push!(bodies, (d2(ntuple(d -> Float64(snap.pos[d, j]), 3)), m, j))
    end
    for q in 1:(snap.npairs)
        m1, m2 = Float64(snap.mass[2q - 1]), Float64(snap.mass[2q])
        m = Float64(snap.pair_mass[q])
        (q != p && m1 > 0 && m2 > 0 && fits(m)) || continue
        x = ntuple(
            d ->
                (m1 * Float64(snap.pos[d, 2q - 1]) + m2 * Float64(snap.pos[d, 2q])) / (m1 + m2),
            3,
        )
        push!(bodies, (d2(x), m, -q))
    end
    isempty(bodies) && return nothing
    chosen = deep ? _nearest_set(bodies, rest, tol) : [minimum(bodies)]
    isempty(chosen) && return nothing
    sort!(chosen)
    singles = Int[c[3] for c in chosen if c[3] > 0]
    slots = Int[-c[3] for c in chosen if c[3] < 0]
    inner = (first(chosen)[3] < 0 || isempty(singles)) ? b : first(singles)
    return (; singles, slots, inner)
end

# The set of two to four of the nearest bodies whose masses sum to `rest`, the one whose
# farthest body is nearest; empty when there is none
function _nearest_set(bodies::Vector{Tuple{Float64,Float64,Int}}, rest::Float64, tol::Float64)
    near = partialsort(bodies, 1:min(_N_MEMBER_CANDIDATES, length(bodies)))
    n = length(near)
    closes(m) = abs(m - rest) ≤ tol
    # ordered by distance: the first set found for the smallest index of the farthest body
    for l in 2:n, i in 1:(l - 1)
        m2 = near[l][2] + near[i][2]
        closes(m2) && return [near[i], near[l]]
        for j in (i + 1):(l - 1)
            m3 = m2 + near[j][2]
            closes(m3) && return [near[i], near[j], near[l]]
            for k in (j + 1):(l - 1)
                closes(m3 + near[k][2]) && return [near[i], near[j], near[k], near[l]]
            end
        end
    end
    return Tuple{Float64,Float64,Int}[]
end

"""
    _ghost_hierarchy_members!(snap::Snapshot) -> (; parked, ghost_pair_stars, slots)

Bring the members of merged hierarchies of four or more bodies, which an engine
before fork tag v2026.07.32 writes without their own data, to the form they have in the engine's
arrays, in place:

1. a star of a pair whose centre-of-mass entry carries no mass is a ghost (the
   engine gives such stars a mass at the place where their pair was absorbed):
   its mass is set to zero (`ghost_pair_stars`);
2. a star written with a mass at the ghost coordinate
   ([`_is_parked`](@ref)) is a ghost: its mass is set to zero (`parked`);
3. in a snapshot where 1 or 2 applied, the first star of every slot that
   [`_is_deep_slot`](@ref) and whose second star has a mass stands for the
   whole inner system of its hierarchy, at that system's centre of mass: its
   mass is set to the mass of the slot's centre-of-mass entry less the slot's
   second star (`slots`, counted where that changes the mass). A slot with a
   massless second star is a hierarchy absorbed by another one, a ghost with
   its name kept, and is left alone.

The sum of the masses is then that of the bodies, and the centre of mass of
every hierarchy is in place. Rules 1 and 3 need the masses of the pair entries
(`snap.pair_mass`). A file that holds every member with its own data has no
entry for rules 1 and 2 and is left as it is.
"""
function _ghost_hierarchy_members!(snap::Snapshot)
    parked = 0
    ghost_pair_stars = 0
    slots = 0
    known = snap.npairs > 0 && length(snap.pair_mass) == snap.npairs
    if known
        for p in 1:(snap.npairs)
            snap.pair_mass[p] == 0 || continue
            for i in (2p - 1, 2p)
                snap.mass[i] > 0 || continue
                snap.mass[i] = 0
                ghost_pair_stars += 1
            end
        end
    end
    for i in eachindex(snap.mass)
        _is_parked(snap, i) || continue
        snap.mass[i] = 0
        parked += 1
    end
    if known && parked + ghost_pair_stars > 0
        for p in 1:(snap.npairs)
            # a slot whose second star is massless is a hierarchy that another one absorbed: a
            # ghost that keeps its name, whose entry output.F gives a mass
            (_is_deep_slot(snap, p) && snap.mass[2p] > 0) || continue
            m = snap.pair_mass[p] - snap.mass[2p]
            (m > 0 && m != snap.mass[2p - 1]) || continue
            snap.mass[2p - 1] = m
            slots += 1
        end
    end
    return (; parked, ghost_pair_stars, slots)
end

"""
    _without_unnamed(snap::Snapshot) -> Snapshot

`snap` without the stars named 0 behind the components of its regularised pairs;
`snap` itself when it has none. The pair block is kept whole.
"""
function _without_unnamed(snap::Snapshot)::Snapshot
    first_single = 2 * snap.npairs + 1
    n = length(snap.name)
    any(i -> snap.name[i] == 0, first_single:n) || return snap
    keep = [i for i in 1:n if i < first_single || snap.name[i] != 0]
    pick(a) = isempty(a) ? a : a[keep]
    return Snapshot(
        snap.header,
        snap.name[keep],
        snap.mass[keep],
        snap.pos[:, keep],
        snap.vel[:, keep],
        pick(snap.rho),
        pick(snap.phi),
        snap.npairs,
        snap.pair_name,
        snap.pair_mass,
    )
end

"""
    _read_ordered(T, reader, dir, files; desc, what, threaded) -> Vector{T}

Apply `reader(path)` to every file of `files` (already in the wanted order)
and return the results in that order as a `Vector{T}`, skipping the files
whose read throws (a warning naming each, then a count). Serial, or chunked
over one `Threads.@spawn` task per thread when `threaded`; the progress bar
is shared, `next!` being thread-safe. Reading is pure, so the threaded
result equals the serial one.
"""
function _read_ordered(
    ::Type{T},
    reader,
    dir::AbstractString,
    files::AbstractVector{<:AbstractString};
    desc::AbstractString,
    what::AbstractString,
    threaded::Bool,
)::Vector{T} where {T}
    n = length(files)
    results = Vector{Union{Nothing,T}}(nothing, n)
    failures = Vector{Any}(nothing, n)
    p = Progress(n; desc = desc, showspeed = true)
    function read_one!(i)
        try
            results[i] = reader(joinpath(dir, files[i]))
        catch e
            failures[i] = (e, catch_backtrace())
        end
        next!(p)
        return nothing
    end
    if threaded && n > 1
        chunk = cld(n, min(Threads.nthreads(), n))
        tasks = [Threads.@spawn foreach(read_one!, lo:min(lo + chunk - 1, n)) for lo in 1:chunk:n]
        foreach(wait, tasks)
    else
        foreach(read_one!, 1:n)
    end
    out = T[]
    sizehint!(out, n)
    n_skipped = 0
    for i in 1:n
        r = results[i]
        if r === nothing
            n_skipped += 1
            @warn "Skipping corrupt $what: $(files[i])" exception = failures[i]
        else
            push!(out, r)
        end
    end
    n_skipped > 0 && @warn "$n_skipped / $n $what files were corrupt and skipped"
    return out
end

"""
    _restore_chain_names!(snaps::AbstractVector{Snapshot}) -> NamedTuple

Give the chain member that an engine before fork tag v2026.07.30 writes under the
name 0 its name back, from the neighbouring snapshots of the series `snaps` (in
the given order). The neighbours of snapshot k are the nearest snapshot before
and the nearest after k that held no star named 0 on entry; a snapshot repaired
here never serves as a neighbour. For a neighbour, the massive names are those of
its stars of positive mass, with their masses.

Snapshot k is repaired when it holds exactly one star named 0, of mass m, and at
least one neighbour exists. The candidates are the absent names (massive names of
a neighbour that no star of k carries) and the ghost names (names of massless
stars of k that are massive names of a neighbour); a candidate matches when its
mass in either neighbour equals m exactly. The winner is the single matching
candidate; failing a match, the only candidate when it is an absent name (its
mass changed between the snapshots). The unnamed star takes the winner's name.
When the winner is a ghost name, that ghost takes the absent name if there is
exactly one, and the name 0 otherwise. Any other case leaves k unchanged.

A pair held by the chain as one body, when it is the member written to the unnamed
slot, is there with its summed mass and matches nothing, unless its components
coalesce before the later neighbour without mass loss: the slot then takes the
name of the product.

Only the `name` vectors are mutated. Returns `(; files, restored, unresolved)`:
the snapshots that held a star named 0 on entry, those of them repaired, and
the difference.
"""
function _restore_chain_names!(snaps::AbstractVector{Snapshot})
    n = length(snaps)
    i0 = firstindex(snaps) - 1
    has_zero = falses(n)
    for j in 1:n
        has_zero[j] = any(iszero, snaps[i0 + j].name)
    end
    files = count(has_zero)
    files == 0 && return (; files = 0, restored = 0, unresolved = 0)

    function massive(j)
        s = snaps[i0 + j]
        d = Dict{Int32,Float32}()
        for i in eachindex(s.name, s.mass)
            s.mass[i] > 0 && (d[s.name[i]] = s.mass[i])
        end
        return d
    end

    none = Dict{Int32,Float32}()
    p = 0                 # nearest clean snapshot before k (0: none)
    q = 0                 # nearest clean snapshot after k (n + 1: none)
    dp_idx, dp = -1, none
    dq_idx, dq = -1, none
    restored = 0
    for k in 1:n
        if !has_zero[k]
            p = k
            continue
        end
        if q ≤ k
            j_next = findnext(!, has_zero, k + 1)
            q = j_next === nothing ? n + 1 : j_next
        end
        s = snaps[i0 + k]
        names, masses = s.name, s.mass
        count(iszero, names) == 1 || continue
        (p == 0 && q > n) && continue

        if p != dp_idx
            dp = p == dq_idx ? dq : (p == 0 ? none : massive(p))
            dp_idx = p
        end
        if q != dq_idx
            dq = q > n ? none : massive(q)
            dq_idx = q
        end

        z = findfirst(iszero, names)::Int
        m_z = masses[z]
        present = Set{Int32}(names)
        absent = Int32[]
        for c in keys(dp)
            c in present || push!(absent, c)
        end
        for c in keys(dq)
            (c in present || haskey(dp, c)) || push!(absent, c)
        end
        ghosts = Tuple{Int32,Int}[]
        for i in eachindex(names, masses)
            c = names[i]
            masses[i] == 0 && (haskey(dp, c) || haskey(dq, c)) && push!(ghosts, (c, i))
        end

        # NaN32 never compares equal, so a name missing from a neighbour cannot match there.
        n_match = 0
        winner = Int32(0)
        ghost = 0
        for c in absent
            if get(dp, c, NaN32) == m_z || get(dq, c, NaN32) == m_z
                n_match += 1
                winner, ghost = c, 0
            end
        end
        for (c, i) in ghosts
            if get(dp, c, NaN32) == m_z || get(dq, c, NaN32) == m_z
                n_match += 1
                winner, ghost = c, i
            end
        end
        if n_match != 1
            (n_match == 0 && length(absent) == 1 && isempty(ghosts)) || continue
            winner, ghost = absent[1], 0
        end

        names[z] = winner
        ghost != 0 && (names[ghost] = length(absent) == 1 ? absent[1] : Int32(0))
        restored += 1
    end
    return (; files = files, restored = restored, unresolved = files - restored)
end

# ---------------------------------------------------------------------------
# Internal
# ---------------------------------------------------------------------------

function _read_conf3_snapshot(io::IO)::Snapshot
    # Record 1: header integers
    hdr_data = read_fortran_record(io)
    hdr_ints = reinterpret(Int32, hdr_data) |> collect
    ntot = hdr_ints[1]
    model = hdr_ints[2]
    nrun = hdr_ints[3]
    nk = hdr_ints[4]
    n = Int(ntot)

    # Record 2: peek at size to determine format
    rec2_size = peek_record_size(io)
    expected_bulk = (Int(nk) + 11 * n) * 4  # NK params + 11 arrays × NTOT

    if rec2_size == expected_bulk
        return _read_bulk_format(io, ntot, model, nrun, nk, n)
    else
        # Legacy per-particle records: record 2 = params, then N particle records
        return _read_per_particle_format(io, ntot, model, nrun, nk, n)
    end
end

"""
Read the bulk-array format where record 2 contains params + all particle data.
"""
function _read_bulk_format(io::IO, ntot, model, nrun, nk, n::Int)::Snapshot
    data = read_fortran_record(io)
    buf = IOBuffer(data)

    # 1. AS parameters
    params = Vector{Float32}(undef, nk)
    read!(buf, params)

    header = SnapshotHeader(ntot, model, nrun, nk, params)

    # 2. BODYS — masses
    mass = Vector{Float32}(undef, n)
    read!(buf, mass)

    # 3. RHOS — densities
    rho = Vector{Float32}(undef, n)
    read!(buf, rho)

    # 4. XNS — neighbour counts (skip)
    skip(buf, n * 4)

    # 5. XS(1:3, 1:NTOT) — positions (Fortran column-major = x1,y1,z1,x2,y2,z2,...)
    pos = Matrix{Float32}(undef, 3, n)
    read!(buf, pos)

    # 6. VS(1:3, 1:NTOT) — velocities
    vel = Matrix{Float32}(undef, 3, n)
    read!(buf, vel)

    # 7. PHI — potentials
    phi = Vector{Float32}(undef, n)
    read!(buf, phi)

    # 8. NAME — particle identifiers
    names = Vector{Int32}(undef, n)
    read!(buf, names)

    return _star_snapshot(header, names, mass, pos, vel, rho, phi)
end

"""
Read the legacy per-particle record format where each particle has its own record.
"""
function _read_per_particle_format(io::IO, ntot, model, nrun, nk, n::Int)::Snapshot
    params = read_fortran_record(io, Float32, Int(nk))
    header = SnapshotHeader(ntot, model, nrun, nk, params)

    # Detect format from first particle record
    rec_size = peek_record_size(io)
    extended = (rec_size == 44)

    names = Vector{Int32}(undef, n)
    mass = Vector{Float32}(undef, n)
    pos = Matrix{Float32}(undef, 3, n)
    vel = Matrix{Float32}(undef, 3, n)
    rho = extended ? Vector{Float32}(undef, n) : Float32[]
    phi = extended ? Vector{Float32}(undef, n) : Float32[]

    for i in 1:n
        data = read_fortran_record(io)
        buf = IOBuffer(data)
        if extended
            mass[i] = read(buf, Float32)
            rho[i] = read(buf, Float32)
            _ = read(buf, Float32)  # XNS
            pos[1, i] = read(buf, Float32)
            pos[2, i] = read(buf, Float32)
            pos[3, i] = read(buf, Float32)
            vel[1, i] = read(buf, Float32)
            vel[2, i] = read(buf, Float32)
            vel[3, i] = read(buf, Float32)
            phi[i] = read(buf, Float32)
            names[i] = read(buf, Int32)
        else
            mass[i] = read(buf, Float32)
            pos[1, i] = read(buf, Float32)
            pos[2, i] = read(buf, Float32)
            pos[3, i] = read(buf, Float32)
            vel[1, i] = read(buf, Float32)
            vel[2, i] = read(buf, Float32)
            vel[3, i] = read(buf, Float32)
            names[i] = read(buf, Int32)
        end
    end

    return _star_snapshot(header, names, mass, pos, vel, rho, phi)
end

"""
    _star_snapshot(header, name, mass, pos, vel, rho, phi) -> Snapshot

Keep the stars of the engine's NTOT entries, every one of them. Dropped are only
the centre-of-mass entries of regularised pairs behind the stars (`output.F`
writes `J = 1, NTOT` with NTOT = N + NPAIRS, NPAIRS in AS(2)), whose names and
masses are kept as `pair_name` and `pair_mass`. The chain member that an engine before fork tag v2026.07.30
writes under NAME = 0 while a chain regularisation is active is a star and is
kept under that name.
"""
function _star_snapshot(header::SnapshotHeader, name, mass, pos, vel, rho, phi)::Snapshot
    ntot = length(name)
    np_raw = header.nk ≥ 2 ? header.params[2] : 0.0f0
    (isinteger(np_raw) && np_raw ≥ 0) ||
        throw(ArgumentError("conf.3 header NPAIRS = $np_raw is not a non-negative integer"))
    npairs = Int(np_raw)
    n = ntot - npairs
    2npairs ≤ n ||
        throw(ArgumentError("conf.3 header NPAIRS = $npairs is inconsistent with NTOT = $ntot"))
    pair_name = name[(n + 1):ntot]
    pair_mass = mass[(n + 1):ntot]
    npairs == 0 && return Snapshot(header, name, mass, pos, vel, rho, phi, 0, pair_name, pair_mass)
    keep = 1:n
    pick(a) = isempty(a) ? a : a[keep]
    return Snapshot(
        header,
        name[keep],
        mass[keep],
        pos[:, keep],
        vel[:, keep],
        pick(rho),
        pick(phi),
        npairs,
        pair_name,
        pair_mass,
    )
end
