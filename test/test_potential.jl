# =============================================================================
# Potential provider, reduced systems, bound sets and snapshot integrals
# =============================================================================

"""Snapshot of the given stars (Float32 storage, as read from conf.3) at time `t`."""
function _integrals_snapshot(mass, pos, vel; t = 0.0, npairs = 0, pair_name = Int32[])
    params = zeros(Float32, 20)
    params[1] = t
    params[2] = npairs
    params[3] = 1.0f0
    params[4] = 1.0f0
    params[11] = 1.0f0
    params[12] = 1.0f0
    n = length(mass)
    hdr = SnapshotHeader(Int32(n + npairs), Int32(1), Int32(1), Int32(20), params)
    return Snapshot(
        hdr,
        Int32.(1:n),
        Float32.(mass),
        Float32.(pos),
        Float32.(vel),
        Float32[],
        Float32[],
        npairs,
        pair_name,
    )
end

"""Relative positions and velocities of a Kepler orbit (G = 1) at eccentric anomaly `E`."""
function _kepler_relative(M, a, e, E)
    n = sqrt(M / a^3)
    Edot = n / (1 - e * cos(E))
    x = [a * (cos(E) - e), a * sqrt(1 - e^2) * sin(E), 0.0]
    v = [-a * sin(E) * Edot, a * sqrt(1 - e^2) * cos(E) * Edot, 0.0]
    return x, v
end

"""Potential at every body of the members of `set` other than itself, by a plain double sum (`G = 1`)."""
function _plain_potential(mass, pos, set)
    Φ = zeros(length(mass))
    for i in eachindex(mass), j in set
        j == i && continue
        Φ[i] -=
            mass[j] /
            sqrt((pos[1, i] - pos[1, j])^2 + (pos[2, i] - pos[2, j])^2 + (pos[3, i] - pos[3, j])^2)
    end
    return Φ
end

"""
Members of `set` with `E ≥ 0` and other bodies with `E < 0`, `E = ½|v − v(set)|² + Φ(set)`, by plain
sums: `(0, 0)` for a fixed point of the unbinding.
"""
function _bound_certificate(mass, pos, vel, set)
    Φ = _plain_potential(mass, pos, set)
    M = sum(mass[set])
    v = [sum(mass[set] .* vel[k, set]) / M for k in 1:3]
    E = [0.5 * sum(abs2, vel[:, i] .- v) + Φ[i] for i in eachindex(mass)]
    member = falses(length(mass))
    member[set] .= true
    return count(i -> E[i] ≥ 0, set), count(i -> !member[i] && E[i] < 0, eachindex(mass))
end

@testset "Potential provider" begin
    using StableRNGs
    # Two and three bodies against closed forms.
    @test pair_potential([0.0 1.0; 0.0 0.0; 0.0 0.0], [1.0, 2.0]) ≈ [-2.0, -1.0]
    x3 = [0.0 3.0 0.0; 0.0 0.0 4.0; 0.0 0.0 0.0]
    m3 = [1.0, 2.0, 3.0]
    @test pair_potential(x3, m3) ≈ [-(2 / 3 + 3 / 4), -(1 / 3 + 3 / 5), -(1 / 4 + 2 / 5)]
    # Coincident bodies do not interact; empty inputs give empty or zero potentials.
    @test pair_potential([0.0 0.0; 0.0 0.0; 0.0 0.0], [1.0, 1.0]) == [0.0, 0.0]
    @test pair_potential(zeros(3, 0), Float64[]) == Float64[]
    @test pair_potential(x3, zeros(3, 0), Float64[]) == zeros(3)
    @test_throws DimensionMismatch pair_potential(zeros(2, 3), ones(3))
    @test_throws DimensionMismatch pair_potential(x3, x3, ones(2))

    # Agreement with the serial symmetric sum, and the subset form by subtraction.
    rng = StableRNG(21)
    pos, _ = sample_plummer(2000, 1.0; rng = rng)
    mass = 0.5 .+ rand(rng, 2000)
    Φ = pair_potential(pos, mass)
    Φref = zeros(2000)
    for i in 1:1999, j in (i + 1):2000
        r = sqrt(sum(abs2, pos[:, i] .- pos[:, j]))
        Φref[i] -= mass[j] / r
        Φref[j] -= mass[i] / r
    end
    @test maximum(abs.(Φ .- Φref) ./ abs.(Φref)) < 1e-12
    set = 1:1500
    rest = 1501:2000
    Φset = pair_potential(pos[:, set], mass[set])
    Φsub = Φ[set] .- pair_potential(pos[:, set], pos[:, rest], mass[rest])
    @test maximum(abs.(Φsub .- Φset) ./ abs.(Φset)) < 1e-12
    # Float32 input is promoted, not truncated further.
    @test pair_potential(Float32.(pos), Float32.(mass)) ≈
          pair_potential(Float64.(Float32.(pos)), Float64.(Float32.(mass)))

    # The CPU loops against the device kernel (KernelAbstractions on the CPU backend):
    # coincident bodies inside and across tiles, a partial last tile of targets
    # (130 = 2 × 64 + 2) and sources over three blocks of 2048.
    cpu = Nbody6Dynamics.CPU()
    posd = copy(pos)
    posd[:, 17] .= posd[:, 3]      # same tile
    posd[:, 1999] .= posd[:, 5]    # different tiles
    Φd = pair_potential(posd, mass)
    Φk = Nbody6Dynamics._pair_potential_kernel(cpu, posd, posd, mass)
    @test maximum(abs.(Φd .- Φk) ./ abs.(Φk)) < 1e-13
    @test isfinite(Φd[17]) && isfinite(Φd[1999])
    src, _ = sample_plummer(5000, 2.0; rng = rng)
    msrc = rand(rng, 5000)
    Φt = pair_potential(pos[:, 1:130], src, msrc)
    Φtk = Nbody6Dynamics._pair_potential_kernel(cpu, pos[:, 1:130], src, msrc)
    @test length(Φt) == 130
    @test maximum(abs.(Φt .- Φtk) ./ abs.(Φtk)) < 1e-13
    @test Nbody6Dynamics._pair_potential_kernel(cpu, zeros(3, 2), zeros(3, 0), Float64[]) ==
          zeros(2)
    @test_throws DimensionMismatch Nbody6Dynamics._pair_potential_kernel(cpu, x3, x3, ones(2))
end

@testset "Escape speed of a cluster" begin
    # Two unit masses at ±1 on the x axis: Φ = −2 midway, −1 without one of them
    snap = _integrals_snapshot([1.0, 1.0], [-1.0 1.0; 0.0 0.0; 0.0 0.0], zeros(3, 2))
    origin = (0.0, 0.0, 0.0)
    @test cluster_escape_speed(snap, origin) ≈ 2.0 rtol = 1e-12
    @test cluster_escape_speed(snap, origin; exclude_names = (2,)) ≈ sqrt(2.0) rtol = 1e-12
    @test cluster_escape_speed(snap, origin; exclude_names = Int32[1]) ≈ sqrt(2.0) rtol = 1e-12
    @test isnan(cluster_escape_speed(snap, origin; exclude_names = (1, 2)))
    # a star at the point itself does not act on it: Φ = −1/2 from the other one
    @test cluster_escape_speed(snap, (1.0, 0.0, 0.0)) ≈ 1.0 rtol = 1e-12
    @test cluster_escape_speed(snap, (0, 0, 0)) isa Float64
    # A shell of mass M and radius R: Φ = −M/R at its centre wherever its stars lie
    rng = StableRNG(11)
    n = 200
    directions = randn(rng, 3, n)
    pos = 2.0 .* directions ./ sqrt.(sum(abs2, directions; dims = 1))
    shell = _integrals_snapshot(fill(3.0 / n, n), pos, zeros(3, n))
    @test cluster_escape_speed(shell, origin) ≈ sqrt(3.0) rtol = 1e-6
    # The massless ghost of a merger and a star without a position do not enter
    ghost = _integrals_snapshot(
        [1.0, 1.0, 0.0, 1.0],
        [-1.0 1.0 1.0e-3 NaN; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0],
        zeros(3, 4),
    )
    @test cluster_escape_speed(ghost, origin) ≈ 2.0 rtol = 1e-12
    # A regularised pair of two ghosts (written by an engine before v2026.07.30 for a pair that a chain holds
    # as one body) is a massless body at the mean of the two: the integrals of the snapshot are those of the
    # other stars, without a NaN
    gx = [0.3 0.3002 -1.0 1.0; 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0]
    gv = [0.0 0.0 0.0 0.0; 2.0 -2.0 0.5 -0.5; 0.0 0.0 0.0 0.0]
    with_ghosts =
        _integrals_snapshot([0.0, 0.0, 1.0, 1.0], gx, gv; npairs = 1, pair_name = Int32[1001])
    plain = _integrals_snapshot([1.0, 1.0], gx[:, 3:4], gv[:, 3:4])
    ig, ip = snapshot_integrals(with_ghosts), snapshot_integrals(plain)
    @test ig.kinetic == ip.kinetic && ig.potential == ip.potential
    @test ig.pair_internal == 0.0
    @test all(isfinite, (ig.kinetic, ig.potential, ig.pair_internal, ig.kinetic_stars, ig.mass))
    red = Nbody6Dynamics.reduce_pairs(
        [0.0, 0.0, 1.0],
        [0.0 2.0 5.0; 0.0 0.0 0.0; 0.0 0.0 0.0],
        [1.0 3.0 0.0; 0.0 0.0 0.0; 0.0 0.0 0.0],
        [(1, 2)],
    )
    @test red.mass == [0.0, 1.0] && red.pos[1, 1] == 1.0 && red.vel[1, 1] == 2.0
    @test_throws ArgumentError cluster_escape_speed(snap, (NaN, 0.0, 0.0))
    @test_throws ArgumentError cluster_escape_speed(snap, (0.0, Inf, 0.0))

    # The provider of the merger catalogue: the last snapshot at or before the merger, whatever their order
    pair_at(t, m) = _integrals_snapshot([m, m], [-1.0 1.0; 0.0 0.0; 0.0 0.0], zeros(3, 2); t)
    provider = snapshot_cluster_escape([pair_at(2.0, 4.0), pair_at(1.0, 1.0)])
    v, t_used = provider(1.5, origin, (0, 0))
    @test v ≈ 2.0 && t_used == 1.0
    v, t_used = provider(2.0, origin, (0, 0))
    @test v ≈ 4.0 && t_used == 2.0
    v, t_used = provider(9.0, origin, (2, 7))
    @test v ≈ sqrt(8.0) && t_used == 2.0
    @test all(isnan, provider(0.5, origin, (0, 0)))
    @test all(isnan, snapshot_cluster_escape(Snapshot[])(1.0, origin, (0, 0)))
    # the header holds the time as a Float32: a snapshot at 0.3 is the one of a merger at 0.3
    @test Float64(Float32(0.3)) > 0.3
    @test snapshot_cluster_escape([pair_at(0.3, 1.0)])(0.3, origin, (0, 0))[1] ≈ 2.0

    # The potential is taken where the two bodies are in the snapshot (their centre of mass
    # there), which follows a host that moves between the snapshot and the merger; every name
    # given is left out of the sources
    moved = _integrals_snapshot(
        [1.0, 3.0, 6.0, 2.0],
        [9.0 11.0 10.5 13.5; 0.0 0.0 2.0 0.0; 0.0 0.0 0.0 0.0],
        zeros(3, 4);
        t = 1.0,
    )
    follow = snapshot_cluster_escape([moved])
    # bodies 1 and 2 (masses 1 and 3) at x = 9 and 11: centre of mass at x = 10.5; source 3
    # (mass 6) at distance 2 from it, source 4 (mass 2) at distance 3
    v, t_used = follow(1.5, origin, (1, 2))
    @test v ≈ sqrt(2 * (6.0 / 2 + 2.0 / 3)) && t_used == 1.0
    # a third name is no source
    @test follow(1.5, origin, (1, 2, 4))[1] ≈ sqrt(2 * 6.0 / 2)
    # A ghost that the engine has parked far outside the system (x = 10⁶, with its mass
    # restored in the snapshot of a hierarchy above a triple) is no place of the pair: the point
    parked = _integrals_snapshot(
        [1.0, 3.0, 6.0, 2.0],
        [9.0 1.0e6 10.5 13.5; 0.0 0.0 2.0 0.0; 0.0 0.0 0.0 0.0],
        zeros(3, 4);
        t = 1.0,
    )
    @test snapshot_cluster_escape([parked])(1.5, (10.5, 0.0, 0.0), (1, 2))[1] ≈
          sqrt(2 * (6.0 / 2 + 2.0 / 3))
    # one of the two bodies is not in the snapshot: the point given, the names left out
    v, _ = follow(1.5, (10.5, 0.0, 0.0), (1, 9))
    @test v ≈ sqrt(2 * (3.0 / 0.5 + 6.0 / 2 + 2.0 / 3))

    # The pipeline gives the catalogue no provider when the units of the stdout capture are not
    # those of the snapshots (a capture without them has a length and a velocity unit of 1)
    nd = Nbody6Dynamics
    snaps = [pair_at(1.0, 1.0)]
    units(rbar, vstar) = nd.UnitScaling(rbar, 100.0, 0.5, vstar)
    @test nd._catalogue_cluster_escape(snaps, units(1.0, 1.0))(1.5, origin, (0, 0))[1] ≈ 2.0
    @test (@test_logs (:warn, r"Units of the stdout capture") nd._catalogue_cluster_escape(
        snaps,
        units(2.5, 1.0),
    )) === nothing
    @test (@test_logs (:warn, r"Units of the stdout capture") nd._catalogue_cluster_escape(
        snaps,
        units(1.0, 3.2),
    )) === nothing
    @test nd._catalogue_cluster_escape(Snapshot[], units(1.0, 1.0)) === nothing
    # nor in a run with the static black hole (KZ(44) of the options the capture echoes), whose
    # potential the snapshots do not hold: the speed without it would be too low
    options(kz44) = [zeros(Int, 43); kz44; zeros(Int, 6)]
    @test (@test_logs (:warn, r"static black hole") nd._catalogue_cluster_escape(
        snaps,
        units(1.0, 1.0);
        kz = options(1),
    )) === nothing
    @test nd._catalogue_cluster_escape(snaps, units(1.0, 1.0); kz = options(0))(
        1.5,
        origin,
        (0, 0),
    )[1] ≈ 2.0
    # nor with the external Plummer sphere of KZ(14) = 3 or 4 of a run made elsewhere
    tidal(kz14) = [zeros(Int, 13); kz14; zeros(Int, 36)]
    for kz14 in (3, 4)
        @test (@test_logs (:warn, r"external Plummer potential") nd._catalogue_cluster_escape(
            snaps,
            units(1.0, 1.0);
            kz = tidal(kz14),
        )) === nothing
    end
    @test nd._catalogue_cluster_escape(snaps, units(1.0, 1.0); kz = tidal(2)) !== nothing
end

@testset "Reduced systems" begin
    m = [1.0, 3.0, 2.0, 5.0]
    x = [0.0 4.0 7.0 9.0; 0.0 0.0 1.0 2.0; 0.0 0.0 0.0 0.0]
    v = [1.0 -1.0 0.5 0.0; 0.0 0.0 2.0 1.0; 0.0 0.0 0.0 0.0]
    sys = reduce_pairs(m, x, v, [(1, 2)])
    @test sys.mass == [4.0, 2.0, 5.0]
    @test sys.pos[:, 1] ≈ [3.0, 0.0, 0.0]
    @test sys.vel[:, 1] ≈ [-0.5, 0.0, 0.0]
    @test sys.star1 == [1, 3, 4] && sys.star2 == [2, 0, 0]
    @test_throws ArgumentError reduce_pairs(m, x, v, [(1, 2), (2, 3)])
    @test_throws ArgumentError reduce_pairs(m, x, v, [(1, 5)])
    @test_throws ArgumentError reduce_pairs(m, x, v, [(2, 2)])
    @test_throws DimensionMismatch reduce_pairs(m, x[:, 1:3], v, NTuple{2,Int}[])
end

@testset "Bound set" begin
    using StableRNGs
    rng = StableRNG(5)
    N = 2000
    a = 3π / 16
    pos, vel = sample_plummer(N, a; rng = rng)
    mass = fill(1.0 / N, N)

    # Static Plummer plus 100 stars at twice the local escape speed of the model.
    n_inj = 100
    pinj, _ = sample_plummer(n_inj, a; rng = rng)
    vinj = similar(pinj)
    for i in 1:n_inj
        r = sqrt(sum(abs2, pinj[:, i]))
        u = randn(rng, 3)
        vinj[:, i] = 2 * sqrt(2 / sqrt(r^2 + a^2)) .* u ./ sqrt(sum(abs2, u))
    end
    m_all = vcat(mass, fill(1.0 / N, n_inj))
    x_all = hcat(pos, pinj)
    v_all = hcat(vel, vinj)
    b = bound_set(m_all, x_all, v_all)
    @test b.status === :converged
    @test b.passes ≥ 2
    @test isempty(intersect(b.stars, (N + 1):(N + n_inj)))   # every injected star removed
    @test length(b.stars) ≥ 0.98N                             # the model itself stays bound
    @test issorted(b.stars)
    # Incremental potential equals the exact potential of the final set.
    sb = b.stars
    Wexact = 0.5 * sum(m_all[sb] .* pair_potential(x_all[:, sb], m_all[sb]))
    @test b.potential ≈ Wexact rtol = 1e-12
    vref = [sum(m_all[sb] .* v_all[k, sb]) / sum(m_all[sb]) for k in 1:3]
    @test collect(b.v_ref) ≈ vref
    @test b.kinetic ≈ 0.5 * sum(m_all[i] * sum(abs2, v_all[:, i] .- vref) for i in sb)
    # A massless system is no member, although the energy test admits it: the ghost of a snapshot, at rest at
    # the engine's ghost coordinate (E = −GM/10⁶ < 0 in the frame of a cluster at rest), and one inside the
    # cluster. The set of the others, its frame and its energies are those without them.
    m_g = vcat(m_all, 0.0, 0.0)
    x_g = hcat(x_all, [1.0e6, 0.0, 0.0], [0.1, 0.0, 0.0])
    v_g = hcat(v_all, collect(b.v_ref), collect(b.v_ref))
    b_g = bound_set(m_g, x_g, v_g)
    @test b_g.stars == b.stars
    @test b_g.status === b.status
    @test collect(b_g.v_ref) ≈ collect(b.v_ref)
    @test b_g.kinetic ≈ b.kinetic && b_g.potential ≈ b.potential
    # Nor does a massless system enter either start velocity: one at the deepest potential of the model with
    # a velocity that is not a number (the systems of a pair of two massless stars have such) leaves both as
    # they are, and the set with them
    sys0 = reduce_pairs(m_all, x_all, v_all, NTuple{2,Int}[])
    Φ0s = pair_potential(sys0.pos, sys0.mass)
    i_deep = argmin(Φ0s)
    # two of them, so that the half of the systems by potential would hold one massive system less
    sys1 = reduce_pairs(
        vcat(m_all, 0.0, 0.0),
        hcat(x_all, x_all[:, i_deep], x_all[:, i_deep]),
        hcat(v_all, [NaN, NaN, NaN], [NaN, NaN, NaN]),
        NTuple{2,Int}[],
    )
    Φ1s = vcat(Φ0s, 2 * Φ0s[i_deep], 2 * Φ0s[i_deep])
    @test Nbody6Dynamics._start_velocities(sys1, Φ1s) == Nbody6Dynamics._start_velocities(sys0, Φ0s)
    @test Nbody6Dynamics._mean_velocity(sys1, collect(1:length(sys1.mass))) ==
          Nbody6Dynamics._mean_velocity(sys0, collect(1:length(sys0.mass)))
    b_n = bound_set(sys1; potential = Φ1s)
    @test b_n.stars == b.stars && b_n.status === b.status
    @test b_n.kinetic ≈ b.kinetic && b_n.potential ≈ b.potential
    # A precomputed potential gives the same result and is not modified.
    Φ0 = pair_potential(x_all, m_all)
    Φcopy = copy(Φ0)
    @test bound_set(reduce_pairs(m_all, x_all, v_all, NTuple{2,Int}[]); potential = Φ0).stars ==
          b.stars
    @test Φ0 == Φcopy

    # An escaping hard pair: bound star by star (internal binding), removed as a centre of mass.
    mp = 5.0 / N
    r12 = 1e-4
    vorb = sqrt(2mp / r12)
    xc = [0.3, 0.0, 0.0]
    vc = [0.0, 3 * sqrt(2 / sqrt(0.09 + a^2)), 0.0]
    xp = hcat(xc .+ [0.0, 0.0, r12 / 2], xc .- [0.0, 0.0, r12 / 2])
    vp = hcat(vc .+ [vorb / 2, 0.0, 0.0], vc .- [vorb / 2, 0.0, 0.0])
    m2 = vcat(mass, [mp, mp])
    x2 = hcat(pos, xp)
    v2 = hcat(vel, vp)
    star_level = bound_set(m2, x2, v2)
    @test (N + 1) in star_level.stars && (N + 2) in star_level.stars
    pair_level = bound_set(m2, x2, v2; pairs = [(N + 1, N + 2)])
    @test !((N + 1) in pair_level.stars) && !((N + 2) in pair_level.stars)
    # A bound hard pair at rest at the centre stays, with both components.
    x3 = hcat(pos, [r12 / 2 -r12 / 2; 0.0 0.0; 0.0 0.0])
    v3 = hcat(vel, [0.0 0.0; vorb/2 -vorb/2; 0.0 0.0])
    b3 = bound_set(m2, x3, v3; pairs = [(N + 1, N + 2)])
    @test (N + 1) in b3.stars && (N + 2) in b3.stars

    # Pass limit and dissolution are reported, never silent.
    b1 = @test_logs (:warn, r"not converged") bound_set(m_all, x_all, v_all; max_passes = 1)
    @test b1.status === :pass_limit && b1.passes == 1
    hot = bound_set(mass[1:50], pos[:, 1:50], 100 .* vel[:, 1:50])
    @test hot.status === :dissolved
    @test_throws ArgumentError bound_set(m_all, x_all, v_all; max_passes = 0)
    @test_throws ArgumentError bound_set(m_all, x_all, v_all; min_members = 1)

    # Snapshot form: snapshot indices, pairs split by a subset are left out.
    snap = _integrals_snapshot(m2, x3, v3; npairs = 0)
    @test bound_set(snap).stars == bound_set(m2, x3, v3).stars
    # Pair components first, as in the engine: move the pair to stars 1 and 2.
    order = vcat([N + 1, N + 2], 1:N)
    snap_p = _integrals_snapshot(
        m2[order],
        x3[:, order],
        v3[:, order];
        npairs = 1,
        pair_name = Int32[N + 3],
    )
    bp = bound_set(snap_p)
    @test 1 in bp.stars && 2 in bp.stars && isempty(bp.excluded)
    split = bound_set(snap_p, vcat(1, 3:(N + 2)))
    @test split.excluded == [1]
    @test !(1 in split.stars)
end

@testset "Bound set among unbound bodies that carry momentum" begin
    using StableRNGs
    N = 2000
    a = 3π / 16
    pos, vel = sample_plummer(N, a; rng = StableRNG(11))
    mass = fill(1.0 / N, N)
    own = collect(1:N)
    # Every star of this sample is bound in the model's own frame and potential.
    @test _bound_certificate(mass, pos, vel, own) == (0, 0)
    v_own = [sum(mass .* vel[k, :]) for k in 1:3]
    σ = sqrt(sum(mass[i] * sum(abs2, vel[:, i] .- v_own) for i in 1:N))
    T_own = 0.5 * σ^2
    W_own = 0.5 * sum(mass .* _plain_potential(mass, pos, own))

    # A distant body of a tenth of the model's mass at the speed that puts the mean velocity of all
    # bodies Δ = f V / (1 + f) from the model's: the bound set is the model, whatever Δ/σ.
    f = 0.1
    for ratio in (0.5, 1.5, 3.0, 10.0)
        V = ratio * σ * (1 + f) / f
        m_all = vcat(mass, f)
        x_all = hcat(pos, [200.0, 0.0, 0.0])
        v_all = hcat(vel, v_own .+ [0.0, V, 0.0])
        v_mean = [sum(m_all .* v_all[k, :]) / sum(m_all) for k in 1:3]
        @test sqrt(sum(abs2, v_mean .- v_own)) ≈ ratio * σ
        @test _bound_certificate(m_all, x_all, v_all, own) == (0, 0)
        b = bound_set(m_all, x_all, v_all)
        @test b.status === :converged
        @test b.stars == own
        @test collect(b.v_ref) ≈ v_own atol = 1e-12
        @test b.kinetic ≈ T_own rtol = 1e-10
        @test b.potential ≈ W_own rtol = 1e-10
        # Galilean invariance.
        @test bound_set(m_all, x_all, v_all .+ [3.0, -7.0, 11.0]).stars == own
    end

    # The same momentum in 200 bodies whose velocity dispersion (0.5) is far above the escape speed of
    # their group (≈ 0.1).
    rng = StableRNG(12)
    n_g = 200
    for ratio in (0.5, 1.5, 3.0)
        V = ratio * σ * (1 + f) / f
        m_all = vcat(mass, fill(f / n_g, n_g))
        x_all = hcat(pos, [200.0, 0.0, 0.0] .+ 20.0 .* randn(rng, 3, n_g))
        v_all = hcat(vel, v_own .+ [0.0, V, 0.0] .+ 0.5 .* randn(rng, 3, n_g))
        @test _bound_certificate(m_all, x_all, v_all, own) == (0, 0)
        b = bound_set(m_all, x_all, v_all)
        @test b.status === :converged
        @test b.stars == own
    end

    # Marginal systems: the model with stars injected at twice the local escape speed. The result is a
    # fixed point with both halves of the certificate.
    rng = StableRNG(5)
    p5, v5 = sample_plummer(N, a; rng = rng)
    n_inj = 100
    pinj, _ = sample_plummer(n_inj, a; rng = rng)
    vinj = similar(pinj)
    for i in 1:n_inj
        r = sqrt(sum(abs2, pinj[:, i]))
        u = randn(rng, 3)
        vinj[:, i] = 2 * sqrt(2 / sqrt(r^2 + a^2)) .* u ./ sqrt(sum(abs2, u))
    end
    m_inj = fill(1.0 / N, N + n_inj)
    x_inj = hcat(p5, pinj)
    v_inj = hcat(v5, vinj)
    b_inj = bound_set(m_inj, x_inj, v_inj)
    @test b_inj.status === :converged
    @test _bound_certificate(m_inj, x_inj, v_inj, b_inj.stars) == (0, 0)

    # A bound two-body orbit: the more bound half of two bodies is one of them, and its velocity is not
    # the frame of the pair. Both stars are bound at every phase.
    m_k = [0.6, 0.4]
    for E in range(0, 2π; length = 9)[1:8]
        x, u = _kepler_relative(1.0, 1.0, 0.5, E)
        x_k = hcat(-m_k[2] .* x, m_k[1] .* x)
        v_k = hcat(-m_k[2] .* u, m_k[1] .* u)
        @test 0.5 * sum(abs2, u) - 1 / sqrt(sum(abs2, x)) < 0
        b_k = bound_set(m_k, x_k, v_k; min_members = 2)
        @test b_k.status === :converged
        @test b_k.stars == [1, 2]
    end

    # Two models of equal mass on a bound orbit, the second ten times more compact: nearly all of its
    # stars lie deeper in the potential than any star of the first, so the more bound half is the second
    # model. The bound set is the pair.
    rng = StableRNG(21)
    p1, v1 = sample_plummer(N, a; rng = rng)
    p2, v2 = sample_plummer(N, 0.1a; rng = rng)
    sep = 4a
    v_rel = sqrt(2 * (1 - 0.6) / sep)      # apocentre of a two-body orbit of total mass 2, e = 0.6
    m_p = fill(1.0 / N, 2N)
    x_p = hcat(p1 .- [sep / 2, 0.0, 0.0], p2 .+ [sep / 2, 0.0, 0.0])
    v_p = hcat(v1 .- [0.0, v_rel / 2, 0.0], v2 .+ [0.0, v_rel / 2, 0.0])
    deeper = sortperm(_plain_potential(m_p, x_p, 1:(2N)))[1:N]
    @test count(>(N), deeper) ≥ 0.95N
    b_p = bound_set(m_p, x_p, v_p)
    @test b_p.status === :converged
    @test _bound_certificate(m_p, x_p, v_p, b_p.stars) == (0, 0)
    @test count(≤(N), b_p.stars) ≥ 0.98N
    @test count(>(N), b_p.stars) ≥ 0.98N

    # Stars that the first pass removes come back. Two heavy bodies close to each other lie deepest in
    # the potential and move fast: they shift the mean velocity of all bodies and, by more, that of the
    # more bound half, and are unbound themselves. The first pass of either start removes model stars
    # that are bound in the model's frame; the bound set is the whole model all the same.
    m_d = vcat(mass, [0.01, 0.01])
    x_d = hcat(pos, [0.0, 40.0, 0.0], [0.0, 40.0, 5e-4])
    v_d = hcat(vel, v_own .+ [10.0, 0.0, 0.0], v_own .+ [10.0, 0.0, 0.0])
    @test _bound_certificate(m_d, x_d, v_d, own) == (0, 0)
    Φ_d = _plain_potential(m_d, x_d, 1:(N + 2))
    half = sortperm(Φ_d)[1:cld(N + 2, 2)]
    @test (N + 1) in half && (N + 2) in half
    lost(v0) = [i for i in own if 0.5 * sum(abs2, v_d[:, i] .- v0) + Φ_d[i] ≥ 0]
    lost_all = lost([sum(m_d .* v_d[k, :]) / sum(m_d) for k in 1:3])
    lost_half = lost([sum(m_d[half] .* v_d[k, half]) / sum(m_d[half]) for k in 1:3])
    @test length(lost_all) ≥ 10 && length(lost_half) ≥ 10
    b_d = bound_set(m_d, x_d, v_d)
    @test b_d.status === :converged
    @test b_d.stars == own

    # A first pass that changes nothing ends the iteration only when it tested in the frame of the
    # set. A light star far out, bound in a start velocity 0.01 from the model's and unbound in the
    # model's own: from that start the second pass removes it. From the mean velocity of all systems,
    # which is the frame of the set, one pass is a proof.
    δ = 0.01
    m_t = vcat(mass, 1e-9)
    x_t = hcat(pos, [0.0, 30.0, 0.0])
    u = sqrt(-2 * _plain_potential(m_t, x_t, own)[N + 1]) + δ / 2
    v_t = hcat(vel, v_own .+ [u, 0.0, 0.0])
    Φ_t = _plain_potential(m_t, x_t, 1:(N + 1))
    v_start = (v_own[1] + δ, v_own[2], v_own[3])
    @test all(0.5 * sum(abs2, v_t[:, i] .- collect(v_start)) + Φ_t[i] < 0 for i in 1:(N + 1))
    @test _bound_certificate(m_t, x_t, v_t, own) == (0, 0)
    sys_t = reduce_pairs(m_t, x_t, v_t, NTuple{2,Int}[])
    kw_t = (; min_members = 10, backend = Nbody6Dynamics.CPU())
    r_t = Nbody6Dynamics._unbind(sys_t, Φ_t, v_start; own_frame = false, max_passes = 100, kw_t...)
    @test r_t.status === :converged && r_t.passes == 3
    @test r_t.stars == own
    r_1 = Nbody6Dynamics._unbind(sys_t, Φ_t, v_start; own_frame = false, max_passes = 1, kw_t...)
    @test r_1.status === :pass_limit
    for E in range(0, 2π; length = 9)[1:8]
        x, w_k = _kepler_relative(1.0, 1.0, 0.5, E)
        b_1 = @test_logs min_level = Base.CoreLogging.Warn bound_set(
            m_k,
            hcat(-m_k[2] .* x, m_k[1] .* x),
            hcat(-m_k[2] .* w_k, m_k[1] .* w_k);
            min_members = 2,
            max_passes = 1,
        )
        @test b_1.status === :converged && b_1.passes == 1 && b_1.stars == [1, 2]
    end

    # The start from the more bound half does not end on its first pass: a light star bound in that
    # start's velocity and unbound in the mean velocity of all, with one pass allowed. The start from
    # all removes it and stops at the limit; the other start, which changed nothing, proved nothing.
    Φ_m = _plain_potential(mass, pos, own)
    core = sortperm(Φ_m)[1:(N ÷ 2)]
    v_core = [sum(mass[core] .* vel[k, core]) / sum(mass[core]) for k in 1:3]
    gap = sqrt(sum(abs2, v_core .- v_own))
    @test gap > 1e-3
    u_w = sqrt(-2 * _plain_potential(m_t, x_t, own)[N + 1]) + gap / 2
    v_w = hcat(vel, v_own .+ u_w .* (v_core .- v_own) ./ gap)
    Φ_w = _plain_potential(m_t, x_t, 1:(N + 1))
    half_w = sortperm(Φ_w)[1:cld(N + 1, 2)]
    v_half = [sum(m_t[half_w] .* v_w[k, half_w]) / sum(m_t[half_w]) for k in 1:3]
    @test all(0.5 * sum(abs2, v_w[:, i] .- v_half) + Φ_w[i] < 0 for i in 1:(N + 1))
    @test _bound_certificate(m_t, x_t, v_w, own) == (0, 0)
    b_w = @test_logs (:warn, r"not converged") bound_set(m_t, x_t, v_w; max_passes = 1)
    @test b_w.status === :pass_limit && b_w.stars == own

    # The choice between the results of the two starts.
    result(status, systems, T, W) =
        BoundSet(systems, systems, 2, status, (0.0, 0.0, 0.0), T, W, Int[])
    better = Nbody6Dynamics._bound_better
    first_start = result(:converged, [1, 2, 3], 1.0, -3.0)
    @test !better(result(:converged, [1, 2, 3], 1.0, prevfloat(-3.0)), first_start)   # the same set
    @test better(result(:converged, [1, 2, 4], 1.0, -3.5), first_start)               # another, lower
    @test !better(result(:converged, [1, 2, 4], 1.0, -2.5), first_start)              # another, higher
    @test !better(result(:pass_limit, [1, 2, 4], 1.0, -9.0), first_start)
    @test better(first_start, result(:pass_limit, [1, 2, 3], 1.0, -3.0))
    @test better(result(:pass_limit, [1], 0.0, 0.0), result(:dissolved, [1, 2], 0.0, -1.0))
    @test !better(result(:dissolved, [1], 0.0, -5.0), result(:dissolved, [1, 2], 0.0, -1.0))
    # A set that the one allowed pass leaves below the threshold is dissolved, not unconverged.
    hot_1 = @test_logs min_level = Base.CoreLogging.Warn bound_set(
        mass[1:50],
        pos[:, 1:50],
        100 .* vel[:, 1:50];
        max_passes = 1,
    )
    @test hot_1.status === :dissolved

    # A configuration on which passes that replace the whole set at once alternate for ever. The more
    # bound half of the model moves at +s along x and the other half at −s, and a distant unbound body
    # puts the mean velocity of all bodies at +s as well: both start velocities are s from the mean
    # velocity of the set that the first pass leaves. A distant pair of unequal masses, not reduced to
    # its centre of mass: each star is bound only through the other, and the heavier one is unbound at
    # +s and bound in the frame of the set. Whole-set passes then hold the heavier star without the
    # lighter and the lighter without the heavier in turn.
    s = 0.05
    w = 2.0
    order = sortperm(_plain_potential(mass, pos, own))
    v_s = copy(vel)
    v_s[1, order[1:(N ÷ 2)]] .+= s
    v_s[1, order[(N ÷ 2 + 1):N]] .-= s
    D = 50.0
    m_heavy, m_light = 1e-6, 1e-7
    d = m_light / (0.5 * w^2 + 0.5 * w * s - 1 / D)
    m_c = vcat(mass, [m_heavy, m_light, f])
    x_c = hcat(pos, [D, 0.0, 0.0], [D, d, 0.0], [0.0, 200.0, 0.0])
    v_c = hcat(v_s, [-w, 0.0, 0.0], [-w, 0.0, 4.0], [s * (1 + f) / f, 0.0, 0.0])
    heavy, light = N + 1, N + 2
    # The model alone, with its two halves counter-moving, keeps every star.
    @test _bound_certificate(mass, pos, v_s, own) == (0, 0)
    # Neither star of the pair is bound to the model alone; with one of them a member the other is
    # bound and the member is not, so a whole-set pass exchanges them.
    @test _bound_certificate(m_c, x_c, v_c, own) == (0, 0)
    @test _bound_certificate(m_c, x_c, v_c, vcat(own, heavy)) == (1, 1)
    @test _bound_certificate(m_c, x_c, v_c, vcat(own, light)) == (1, 1)
    b_c = @test_logs min_level = Base.CoreLogging.Warn bound_set(m_c, x_c, v_c)
    @test b_c.status === :converged
    @test _bound_certificate(m_c, x_c, v_c, b_c.stars) == (0, 0)
    @test (heavy in b_c.stars) == (light in b_c.stars)
    @test !((N + 3) in b_c.stars)
end

@testset "Snapshot integrals" begin
    using StableRNGs
    # Kepler two-body orbit sampled at eight phases: E and L constant, closed forms.
    m1, m2 = 0.6, 0.4
    M = m1 + m2
    a, e = 1.0, 0.5
    μ = m1 * m2 / M
    E_kep = -m1 * m2 / (2a)
    L_kep = μ * sqrt(M * a * (1 - e^2))
    for E in range(0, 2π; length = 9)[1:8]
        xr, vr = _kepler_relative(M, a, e, E)
        pos = hcat(m2 / M .* xr, -m1 / M .* xr)
        vel = hcat(m2 / M .* vr, -m1 / M .* vr)
        s = snapshot_integrals(_integrals_snapshot([m1, m2], pos, vel); min_members = 2)
        @test s.kinetic + s.potential ≈ E_kep rtol = 1e-5
        @test s.angular_momentum[3] ≈ L_kep rtol = 1e-5
        @test s.pair_internal == 0.0
        # The same two stars as a regularised pair: one system, energy in the pair term.
        sp =
            snapshot_integrals(_integrals_snapshot([m1, m2], pos, vel; npairs = 1); min_members = 2)
        @test sp.potential == 0.0
        @test sp.pair_internal ≈ E_kep rtol = 1e-5
        @test sp.kinetic ≈ 0.0 atol = 1e-12
        @test sp.kinetic_stars ≈ s.kinetic_stars
    end

    # Plummer: invariance under a rotation and a Galilean boost.
    rng = StableRNG(9)
    N = 1000
    pos, vel = sample_plummer(N, 3π / 16; rng = rng)
    mass = fill(1.0 / N, N)
    s0 = snapshot_integrals(_integrals_snapshot(mass, pos, vel))
    @test s0.mass ≈ 1.0 rtol = 1e-6
    @test s0.n_stars == N && s0.n_pairs == 0 && s0.n_hierarchies == 0
    θ = 0.7
    R = [cos(θ) -sin(θ) 0.0; sin(θ) cos(θ) 0.0; 0.0 0.0 1.0]
    sr = snapshot_integrals(_integrals_snapshot(mass, R * pos, R * vel))
    @test collect(sr.angular_momentum) ≈ R * collect(s0.angular_momentum) rtol = 1e-4
    @test sr.potential ≈ s0.potential rtol = 1e-6
    @test sr.kinetic ≈ s0.kinetic rtol = 1e-6
    u = [0.3, -0.2, 0.1]
    sb = snapshot_integrals(_integrals_snapshot(mass, pos, vel .+ u))
    @test collect(sb.momentum) ≈ collect(s0.momentum) .+ s0.mass .* u rtol = 1e-5
    @test collect(sb.angular_momentum_com) ≈ collect(s0.angular_momentum_com) rtol = 1e-4 atol =
        1e-7
    @test sb.potential ≈ s0.potential rtol = 1e-6
    @test sb.bound.kinetic ≈ s0.bound.kinetic rtol = 1e-5
    @test sb.bound.stars == s0.bound.stars

    # CSV: header, one row per snapshot, L_removed relative to the first row.
    path = joinpath(TESTDIR, "snapshot_integrals.csv")
    write_snapshot_integrals(path, [s0, sr])
    lines = readlines(path)
    @test length(lines) == 3
    header = split(lines[1], ",")
    @test header[1:3] == ["time_nb", "time_myr", "n_stars"]
    @test "e_total" in header && "bound_status" in header && "lz_removed" in header
    row1 = split(lines[2], ",")
    @test parse(Float64, row1[findfirst(==("lz_removed"), header)]) == 0.0
    @test row1[findfirst(==("bound_status"), header)] == "converged"
    write_snapshot_integrals(path, [s0])
    @test isfile(joinpath(TESTDIR, "snapshot_integrals#1.csv"))
    @test length(readlines(path)) == 2
end
