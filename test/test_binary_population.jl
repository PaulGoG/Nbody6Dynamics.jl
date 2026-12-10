# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# Binary population series: number, star and mass fractions per radial shell,
# stellar class and census level, on synthetic snapshots with an injected,
# radially dependent binary population.

@testset "Binary population series" begin
    using StableRNGs
    using Random: randperm
    nd = Nbody6Dynamics

    # Injected population: Plummer systems, binaries inside r < 1 with probability 0.6 and outside with 0.2;
    # hard circular pairs (a = 1e-5) and bulk speeds of 50 so that no two systems are bound to each other.
    rng = StableRNG(103)
    n_sys = 2000
    xs, _ = nd.sample_plummer(n_sys, 1.0; rng = rng)
    m_sys = (0.2 .+ 0.8 .* rand(rng, n_sys)) ./ n_sys
    r_sys = vec(sqrt.(sum(abs2, xs; dims = 1)))
    is_bin = [rand(rng) < (r_sys[i] < 1.0 ? 0.6 : 0.2) for i in 1:n_sys]
    q_sys = 0.2 .+ 0.8 .* rand(rng, n_sys)
    vbulk = [50.0 .* (u -> u ./ sqrt(sum(abs2, u)))(randn(rng, 3)) for _ in 1:n_sys]
    zmbar = 1000.0
    function bodies_of(i, name0)
        x, v, m = xs[:, i], vbulk[i], m_sys[i]
        is_bin[i] || return [(name0, m, x, v)]
        m1 = m / (1 + q_sys[i])
        m2 = m - m1
        a = 1.0e-5
        vrel = sqrt(m / a)
        ehat = [1.0, 0, 0]
        uhat = [0, 1.0, 0]
        return [
            (name0, m1, x .- (m2 / m) * a .* ehat, v .- (m2 / m) * vrel .* uhat),
            (name0 + 1, m2, x .+ (m1 / m) * a .* ehat, v .+ (m1 / m) * vrel .* uhat),
        ]
    end
    bins_idx = findall(is_bin)
    sing_idx = findall(.!is_bin)
    n_b = length(bins_idx)
    # Level-E snapshot: the pairs first (KS components 2k − 1, 2k), then the singles
    bodies = vcat(
        reduce(vcat, [bodies_of(i, 2k - 1) for (k, i) in enumerate(bins_idx)]),
        [bodies_of(i, 2n_b + k)[1] for (k, i) in enumerate(sing_idx)],
    )
    function snap(t, bodies; npairs = 0)
        n = length(bodies)
        params = zeros(Float32, 20)
        params[1] = t
        params[3] = 1.0
        params[4] = zmbar
        params[11] = 1.0
        hdr = SnapshotHeader(Int32(n), Int32(0), Int32(1), Int32(20), params)
        return Snapshot(
            hdr,
            Int32[b[1] for b in bodies],
            Float32[b[2] for b in bodies],
            Float32.(reduce(hcat, [b[3] for b in bodies])),
            Float32.(reduce(hcat, [b[4] for b in bodies])),
            Float32[],
            Float32[],
            npairs,
        )
    end
    s_ks = snap(0.0, bodies; npairs = n_b)
    # The same bodies with no KS pair, in a shuffled order: level P must find the pairs itself
    s_free = snap(1.0, bodies[randperm(rng, length(bodies))])

    # Oracle: systems from the snapshot data in Float64 (centre of mass of each injected pair), r_h of the systems
    mass = Float64.(s_ks.mass)
    pos = Float64.(s_ks.pos)
    sys_m = vcat([mass[2k - 1] + mass[2k] for k in 1:n_b], mass[(2n_b + 1):end])
    sys_x = hcat(
        reduce(
            hcat,
            [(mass[2k - 1] .* pos[:, 2k - 1] .+ mass[2k] .* pos[:, 2k]) ./ sys_m[k] for k in 1:n_b],
        ),
        pos[:, (2n_b + 1):end],
    )
    sys_r = vec(sqrt.(sum(abs2, sys_x; dims = 1)))
    sys_bin = vcat(trues(n_b), falses(length(sing_idx)))
    sys_q = vcat(
        [min(mass[2k - 1], mass[2k]) / max(mass[2k - 1], mass[2k]) for k in 1:n_b],
        zeros(length(sing_idx)),
    )
    sys_m1 = vcat([max(mass[2k - 1], mass[2k]) for k in 1:n_b], mass[(2n_b + 1):end])
    order = sortperm(sys_r)
    cum = cumsum(sys_m[order]) ./ sum(sys_m)
    r_h = sys_r[order[findfirst(≥(0.5), cum)]]

    edges = [0.0, 0.5, 1.0, 2.0, Inf]
    window = (0.15, 0.35)
    rows = nd.binary_population_series(
        [s_ks, s_free];
        levels = (:ks, :bound),
        radius_frame = :rh,
        edges = edges,
        centre = :origin,
        q_min = 0.5,
        primary_window_msun = window,
    )
    @test rows isa Vector{nd.BinaryPopulationRow}
    # One row per snapshot × level × bin (0 = all radii, then 1…4) × class (only :all without stellar types)
    @test length(rows) == 2 * 2 * 5
    @test all(r -> r.class == :all && r.radius_frame == :rh, rows)
    pick(s, lev, b) = only(filter(r -> r.snapshot == s && r.level == lev && r.bin == b, rows))

    @testset "Exact recovery of the injected population" begin
        for (s, lev) in ((1, :ks), (1, :bound), (2, :bound))
            for b in 0:4
                sel =
                    b == 0 ? trues(length(sys_r)) : (edges[b] * r_h .≤ sys_r .< edges[b + 1] * r_h)
                row = pick(s, lev, b)
                @test row.n_binaries == count(sel .& sys_bin)
                @test row.n_singles == count(sel .& .!sys_bin)
                @test row.n_in_binaries == 2 * row.n_binaries
                @test row.m_binaries_msun ≈ zmbar * sum(sys_m[sel .& sys_bin]; init = 0.0) rtol =
                    1e-5
                @test row.m_singles_msun ≈ zmbar * sum(sys_m[sel .& .!sys_bin]; init = 0.0) rtol = 1e-5
                b > 0 && @test row.r_lo_nb ≈ edges[b] * r_h rtol = 1e-6
                b > 0 && @test row.edge_lo == edges[b] && row.edge_hi == edges[b + 1]
            end
        end
        # Level E of the snapshot without KS pairs is empty
        @test pick(2, :ks, 0).n_binaries == 0 && pick(2, :ks, 0).n_singles == length(bodies)
        # Shells partition the population
        for (s, lev) in ((1, :ks), (2, :bound))
            @test sum(pick(s, lev, b).n_binaries for b in 1:4) == pick(s, lev, 0).n_binaries
            @test sum(pick(s, lev, b).n_singles for b in 1:4) == pick(s, lev, 0).n_singles
        end
        # The radial dependence: more binaries per system inside r_h than outside 2 r_h
        @test pick(1, :ks, 1).f_b_number > 2 * pick(1, :ks, 4).f_b_number
    end

    @testset "Fraction definitions" begin
        row = pick(1, :ks, 0)
        f = n_b / n_sys
        @test row.f_b_number ≈ f
        @test row.f_b_stars ≈ 2f / (1 + f)
        @test row.f_b_mass ≈ sum(sys_m[sys_bin]) / sum(sys_m) rtol = 1e-5
        @test row.f_b_number_se ≈ sqrt(f * (1 - f) / n_sys)
        # q > 0.5 analogue: systems whose single or primary mass lies in the window [M☉]
        inwin = window[1] .≤ zmbar .* sys_m1 .≤ window[2]
        @test row.f_b_q ≈ count(inwin .& sys_bin .& (sys_q .> 0.5)) / count(inwin)
        # Half-mass radii of binaries and singles on the all-radii row only
        @test row.r_h_binaries_nb < row.r_h_singles_nb
        @test isnan(pick(1, :ks, 2).r_h_binaries_nb)
        @test row.t_nb == 0.0 && pick(2, :bound, 0).t_nb == 1.0
        @test row.n_hierarchies == 0
    end

    @testset "Lagrangian shells" begin
        fr = [0.0, 0.25, 0.5, 0.75, 1.0]
        lrows = nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :lagrangian,
            edges = fr,
            centre = :origin,
        )
        @test length(lrows) == 5
        shell(b) = only(filter(r -> r.bin == b, lrows))
        @test sum(shell(b).n_binaries + shell(b).n_singles for b in 1:4) == n_sys
        for b in 1:4
            msh = (shell(b).m_binaries_msun + shell(b).m_singles_msun) / zmbar
            # Each shell holds a quarter of the mass to within one system
            @test abs(msh - 0.25 * sum(sys_m)) ≤ maximum(sys_m) + 1e-9
            @test shell(b).edge_lo == fr[b] && shell(b).edge_hi == fr[b + 1]
        end
        @test shell(1).r_lo_nb == 0.0 && shell(2).r_lo_nb == shell(1).r_hi_nb
    end

    @testset "Stellar classes" begin
        # Black holes: the 40 heaviest bodies of the snapshot; every other body a main-sequence star
        heavy = Set(Int.(s_ks.name[partialsortperm(s_ks.mass, 1:40; rev = true)]))
        kmap = Dict(Int(nm) => (Int(nm) in heavy ? 14 : 1) for nm in s_ks.name)
        crows = nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :rh,
            edges = edges,
            centre = :origin,
            kstar = [kmap],
        )
        @test Set(r.class for r in crows) == Set([:all, :main_sequence, :black_hole])
        @test length(crows) == 5 * 3
        c(cl) = only(filter(r -> r.bin == 0 && r.class == cl, crows))
        isbh(i) = Int(s_ks.name[i]) in heavy
        # Binaries counted by the class of the primary (the heavier component)
        n_bh_primary = count(k -> isbh(mass[2k - 1] ≥ mass[2k] ? 2k - 1 : 2k), 1:n_b)
        @test c(:black_hole).n_binaries == n_bh_primary
        @test c(:main_sequence).n_binaries == n_b - n_bh_primary
        # Objects of the class in binaries (any role) over all objects of the class
        n_bh_in_bin = count(isbh, 1:(2n_b))
        @test c(:black_hole).n_in_binaries == n_bh_in_bin
        @test c(:black_hole).n_singles == count(isbh, (2n_b + 1):length(bodies))
        @test c(:black_hole).f_b_stars ≈ n_bh_in_bin / 40
        @test c(:all).n_binaries == n_b
        # The class rows are those of the whole sequence: a class absent from one snapshot keeps zero rows
        ms_only = Dict(k => 1 for k in keys(kmap))
        two = nd.binary_population_series(
            [s_ks, s_ks];
            levels = (:ks,),
            radius_frame = :rh,
            edges = edges,
            centre = :origin,
            kstar = [kmap, ms_only],
        )
        @test length(two) == 2 * 5 * 3
        bh2 = only(filter(r -> r.snapshot == 2 && r.bin == 0 && r.class == :black_hole, two))
        @test bh2.n_singles == 0 && bh2.n_binaries == 0 && isnan(bh2.f_b_number)
        # More untyped bodies than max_untyped_fraction (default 1 %) means mismatched epochs: an error
        bad = copy(kmap)
        for nm in s_ks.name[(end - 59):end]
            delete!(bad, Int(nm))
        end
        @test_throws ArgumentError nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            centre = :origin,
            kstar = [bad],
        )
        # A few untyped bodies (outer bodies of merged hierarchies, chain representatives) count under :all
        # only; a massless ghost is no system at all
        few = copy(kmap)
        delete!(few, Int(s_ks.name[end]))
        ghost = (Int32(99_999), 0.0f0, [0.0, 0.0, 0.0], zeros(3))
        s_g = snap(0.0, vcat(bodies, [ghost]); npairs = n_b)
        orows = nd.binary_population_series([s_g]; levels = (:ks,), centre = :origin, kstar = [few])
        o(cl) = only(filter(r -> r.bin == 0 && r.class == cl, orows))
        @test o(:all).n_singles == n_sys - n_b
        @test o(:main_sequence).n_singles + o(:black_hole).n_singles == n_sys - n_b - 1
        # A component of a merged hierarchy (negative pair name, as the engine writes it to conf.3) is flagged
        # (the engine names a merged hierarchy minus the name of the slot's first star)
        pn = Int32.(collect(1:n_b) .+ 100_000)
        pn[1] = -s_ks.name[1]
        # The slot's stars are the first inner component and the outer body; the second inner component is
        # a single inside the slot (here the last star, a quarter of the slot's separation from the first)
        pos_h = copy(s_ks.pos)
        pos_h[:, end] .= s_ks.pos[:, 1] .+ 0.25f0 .* (s_ks.pos[:, 2] .- s_ks.pos[:, 1])
        hier_snap(pos) = Snapshot(
            s_ks.header,
            s_ks.name,
            s_ks.mass,
            pos,
            s_ks.vel,
            Float32[],
            Float32[],
            n_b,
            pn,
        )
        s_h = hier_snap(pos_h)
        hmap = copy(kmap)
        delete!(hmap, Int(s_ks.name[1]))
        hier_rows(snap_h) = nd.binary_population_series(
            [snap_h];
            levels = (:ks,),
            radius_frame = :rh,
            edges = edges,
            centre = :origin,
            kstar = [hmap],
        )
        hrows = hier_rows(s_h)
        h(cl) = only(filter(r -> r.bin == 0 && r.class == cl, hrows))
        @test h(:all).n_binaries == n_b && h(:all).n_in_binaries == 2n_b
        @test sum(h(cl).n_in_binaries for cl in (:main_sequence, :black_hole)) == 2n_b - 1
        @test h(:all).n_hierarchies == 1
        # Without a single inside the slot (a quadruple of two pairs, a hierarchy of a hierarchy: the file
        # holds no second inner component among the singles) the slot forms no binary and both its stars are
        # singles; the nearest single, an unrelated star, is not taken
        lone = only(filter(r -> r.bin == 0 && r.class == :all, hier_rows(hier_snap(s_ks.pos))))
        @test lone.n_binaries == n_b - 1 && lone.n_hierarchies == 0
        @test lone.n_singles == h(:all).n_singles + 2   # the two stars of the unformed binary
        # The slot of a hierarchy of a hierarchy (another negative name) has its further members as ghosts
        # without a position: it forms no binary, even with a single inside the slot
        pn_deep = copy(pn)
        pn_deep[1] = pn[1] - Int32(2 * 100_000)
        s_deep = Snapshot(
            s_ks.header,
            s_ks.name,
            s_ks.mass,
            pos_h,
            s_ks.vel,
            Float32[],
            Float32[],
            n_b,
            pn_deep,
        )
        deep_row = only(filter(r -> r.bin == 0 && r.class == :all, hier_rows(s_deep)))
        @test deep_row.n_binaries == n_b - 1 && deep_row.n_hierarchies == 0
    end

    @testset "Arguments and writer" begin
        @test_throws ArgumentError nd.binary_population_series([s_ks]; levels = (:other,))
        @test_throws ArgumentError nd.binary_population_series([s_ks]; levels = (:ks, :ks))
        @test length(nd.binary_population_series([s_ks]; levels = :ks, centre = :origin)) == 7
        @test_throws ArgumentError nd.binary_population_series([s_ks]; radius_frame = :other)
        @test_throws ArgumentError nd.binary_population_series(
            [s_ks];
            radius_frame = :lagrangian,
            edges = [0.0, 0.6, 0.5, 1.0],
        )
        @test_throws ArgumentError nd.binary_population_series(
            [s_ks];
            kstar = [Dict{Int,Int}(), Dict{Int,Int}()],
        )
        @test_throws ArgumentError nd.binary_population_series(Snapshot[])
        # Default frame and edges, shrinking-sphere centre: runs and partitions the systems
        drows = nd.binary_population_series([s_ks]; levels = (:ks,))
        @test drows[1].radius_frame == :lagrangian && drows[1].bin == 0
        @test sum(r.n_binaries for r in drows if r.bin > 0) == n_b
        path = joinpath(mktempdir(), "binary_population.csv")
        @test nd.write_binary_population(path, rows) == path
        lines = readlines(path)
        @test lines[1] == join(string.(fieldnames(nd.BinaryPopulationRow)), ",")
        @test length(lines) == length(rows) + 1
    end

    @testset "Stellar-type map" begin
        fx = joinpath(@__DIR__, "fixtures")
        sev = nd.read_stellar_evolution(joinpath(fx, "sev.83_0"))
        bev = nd.read_binary_evolution(joinpath(fx, "bev.82_0"))
        @test nd.stellar_type_map(sev, nothing) ==
              Dict(Int(r.name) => Int(r.stellar_type) for r in sev.records)
        m = nd.stellar_type_map(sev, bev)
        # The pair components of bev.82 take precedence over sev.83
        bev_names = Set(Iterators.flatten((Int(r.name1), Int(r.name2)) for r in bev.records))
        @test all(
            m[Int(r.name1)] == r.stellar_type1 && m[Int(r.name2)] == r.stellar_type2 for
            r in bev.records
        )
        @test all(
            m[Int(r.name)] == r.stellar_type for r in sev.records if !(Int(r.name) in bev_names)
        )
        @test keys(m) == union(bev_names, Set(Int(r.name) for r in sev.records))
    end

    # Circular pair of masses m1, m2 and separation a about the centre of mass x moving with v
    function circular_pair(name0, m1, m2, a, x, v)
        m = m1 + m2
        vrel = sqrt(m / a)
        ehat = [1.0, 0, 0]
        uhat = [0, 1.0, 0]
        return [
            (name0, m1, x .- (m2 / m) * a .* ehat, v .- (m2 / m) * vrel .* uhat),
            (name0 + 1, m2, x .+ (m1 / m) * a .* ehat, v .+ (m1 / m) * vrel .* uhat),
        ]
    end
    # Systems (masses, centre-of-mass positions and velocities) of a snapshot whose first npairs KS slots are pairs
    function systems_of(s, npairs)
        m = Float64.(s.mass)
        x = Float64.(s.pos)
        v = Float64.(s.vel)
        ms = [m[2p - 1] + m[2p] for p in 1:npairs]
        cm(u) = reduce(
            hcat,
            [(m[2p - 1] .* u[:, 2p - 1] .+ m[2p] .* u[:, 2p]) ./ ms[p] for p in 1:npairs],
        )
        tail = (2npairs + 1):length(m)
        return vcat(ms, m[tail]), hcat(cm(x), x[:, tail]), hcat(cm(v), v[:, tail])
    end
    # Hard/soft boundary kT = ⟨m v²⟩/3 (Heggie 1975) of the systems inside the half-mass radius,
    # velocities about their mass-weighted mean
    function ehs_of(m, x, v)
        r = vec(sqrt.(sum(abs2, x; dims = 1)))
        o = sortperm(r)
        inside = r .≤ r[o[findfirst(≥(0.5), cumsum(m[o]) ./ sum(m))]]
        mi, vi = m[inside], v[:, inside]
        v̄ = sum(vi .* mi'; dims = 2) ./ sum(mi)
        return sum(mi' .* sum(abs2, vi .- v̄; dims = 1)) / (3 * count(inside))
    end
    # Equipartition of two mass classes (m v² = 1 for every system, random directions): kT =
    # ⟨m v²⟩/3 = 1/3, where ⟨m⟩ times the unweighted dispersion would give ⟨m⟩⟨1/m⟩/3 = 5/12 · 2.0
    rng_q = StableRNG(1033)
    n_q = 4000
    m_q = [isodd(i) ? 1.0 : 4.0 for i in 1:n_q]
    dir_q = randn(rng_q, 3, n_q)
    dir_q ./= sqrt.(sum(abs2, dir_q; dims = 1))
    v_q = dir_q ./ sqrt.(m_q')
    x_q = randn(rng_q, 3, n_q)
    sys_q = nd._BpopSystems(
        m_q,
        fill(NaN, n_q),
        collect(1:n_q),
        zeros(Int, n_q),
        falses(n_q),
        fill(NaN, n_q),
        fill(NaN, n_q),
        fill(NaN, n_q),
        vec(sqrt.(sum(abs2, x_q; dims = 1))),
        v_q,
    )
    @test nd._bpop_hard_soft_energy(sys_q) ≈ 1 / 3 rtol = 0.02
    # Plummer systems of equal mass in virial equilibrium for the pair-type, hardness and distribution cases
    rng_h = StableRNG(1032)
    n_h = 200
    xh, vh = nd.sample_plummer(n_h, 1.0; rng = rng_h)
    mh = fill(1.0 / n_h, n_h)

    @testset "Pair types" begin
        kinds = [(1, 1), (0, 1), (1, 11), (10, 11), (14, 14), (14, 1), (13, 0), (3, 4)]
        np = length(kinds)
        tb = vcat(
            reduce(
                vcat,
                [
                    circular_pair(2p - 1, mh[p] / 2, mh[p] / 2, 1.0e-3, xh[:, p], vh[:, p]) for
                    p in 1:np
                ],
            ),
            [(1000 + i, mh[i], xh[:, i], vh[:, i]) for i in (np + 1):n_h],
        )
        s_t = snap(0.0, tb; npairs = np)
        kmap_t = Dict{Int,Int}(1000 + i => 1 for i in (np + 1):n_h)
        for (p, (k1, k2)) in enumerate(kinds)
            kmap_t[2p - 1] = k1
            kmap_t[2p] = k2
        end
        trows = nd.binary_pair_type_series(
            [s_t];
            levels = (:ks,),
            radius_frame = :rh,
            centre = :origin,
            kstar = [kmap_t],
        )
        @test trows isa Vector{nd.BinaryPairTypeRow}
        # Bin 0 and the five default shells in r/r_h
        @test length(trows) == 6
        t0 = only(filter(r -> r.bin == 0, trows))
        @test t0.n_binaries == np
        @test (t0.n_ms_ms, t0.n_ms_wd, t0.n_wd_wd, t0.n_bh_bh, t0.n_bh_star, t0.n_ns_any) ==
              (2, 1, 1, 1, 1, 1)
        @test t0.n_other == 1 && t0.n_ms_evolved == 0 && t0.n_untyped == 0
        ncols(r) =
            r.n_ms_ms +
            r.n_ms_evolved +
            r.n_ms_wd +
            r.n_wd_wd +
            r.n_ns_any +
            r.n_bh_bh +
            r.n_bh_star +
            r.n_other +
            r.n_untyped
        @test all(r -> ncols(r) == r.n_binaries, trows)
        @test sum(r.n_binaries for r in trows if r.bin > 0) == np
        @test t0.median_q ≈ 1.0 rtol = 1e-6
        @test t0.median_a_nb ≈ 1.0e-3 rtol = 1e-2
        # Without stellar types every binary is untyped
        urows = nd.binary_pair_type_series([s_t]; levels = (:ks,), centre = :origin)
        @test only(filter(r -> r.bin == 0, urows)).n_untyped == np
    end

    @testset "Hardness" begin
        e_guess = ehs_of(mh, xh, vh)
        # |E_b| = 10 ⟨m⟩σ² for three pairs and 0.1 ⟨m⟩σ² for two
        fac = [10.0, 10.0, 10.0, 0.1, 0.1]
        hb = vcat(
            reduce(
                vcat,
                [
                    circular_pair(
                        2p - 1,
                        mh[p] / 2,
                        mh[p] / 2,
                        (mh[p] / 2)^2 / (2fac[p] * e_guess),
                        xh[:, p],
                        vh[:, p],
                    ) for p in 1:5
                ],
            ),
            [(1000 + i, mh[i], xh[:, i], vh[:, i]) for i in 6:n_h],
        )
        s_hd = snap(0.0, hb; npairs = 5)
        hrows = nd.binary_pair_type_series(
            [s_hd];
            levels = (:ks,),
            radius_frame = :rh,
            centre = :origin,
        )
        hrow = only(filter(r -> r.bin == 0, hrows))
        @test hrow.e_hs_nb ≈ ehs_of(systems_of(s_hd, 5)...) rtol = 1e-10
        @test hrow.n_hard == 3 && hrow.n_soft == 2
        @test hrow.f_hard == 0.6
    end

    @testset "Projected frames" begin
        ring = [
            (5, 0),
            (-5, 0),
            (0, 5),
            (0, -5),
            (3, 4),
            (-3, 4),
            (3, -4),
            (-3, -4),
            (4, 3),
            (-4, 3),
            (4, -3),
            (-4, -3),
        ]
        s_ring = snap(
            0.0,
            [
                (i, 0.05 + 0.01i, [Float64(p[1]), Float64(p[2]), 0.0], zeros(3)) for
                (i, p) in enumerate(ring)
            ],
        )
        projected(axis) = nd.binary_population_series(
            [s_ring];
            levels = (:ks,),
            radius_frame = :projected_rh,
            centre = :origin,
            projection_axis = axis,
        )
        # Bin 3 of the default edges spans [R_h, 2R_h)
        rh_of(prows) = only(filter(r -> r.bin == 3, prows)).r_lo_nb
        p3 = projected(3)
        @test all(r -> r.radius_frame == :projected_rh, p3)
        @test only(filter(r -> r.bin == 3, p3)).edge_lo == 1.0
        @test rh_of(p3) ≈ 5.0 atol = 1e-12
        # Seen along x the ring projects onto the y axis: R = |y|
        mr = Float64.(s_ring.mass)
        Ry = abs.(Float64.(s_ring.pos[2, :]))
        oy = sortperm(Ry)
        R_h1 = Ry[oy[findfirst(≥(0.5), cumsum(mr[oy]) ./ sum(mr))]]
        @test rh_of(projected(1)) ≈ R_h1 atol = 1e-12
        @test R_h1 < 5.0
        @test_throws ArgumentError projected(4)

        # Milone regions on the injected Plummer population
        mrows = nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :milone,
            centre = :origin,
        )
        @test length(mrows) == 4
        mb(b) = only(filter(r -> r.bin == b, mrows))
        Rp = vec(sqrt.(sum(abs2, sys_x[1:2, :]; dims = 1)))
        oR = sortperm(Rp)
        R_h = Rp[oR[findfirst(≥(0.5), cumsum(sys_m[oR]) ./ sum(sys_m))]]
        @test mb(3).r_lo_nb ≈ R_h && mb(3).r_hi_nb ≈ 2R_h
        @test (mb(3).edge_lo, mb(3).edge_hi) == (1.0, 2.0)
        @test 0 < mb(1).r_hi_nb < R_h
        @test mb(2).r_lo_nb == mb(1).r_hi_nb && mb(2).r_hi_nb ≈ R_h
        @test mb(1).edge_hi ≈ mb(1).r_hi_nb / R_h
        n_of(r) = r.n_singles + r.n_binaries
        @test sum(n_of(mb(b)) for b in 1:3) == count(Rp .< 2R_h)
        @test n_of(mb(0)) == n_sys
        @test_throws ArgumentError nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :milone,
            edges = [0.0, 1.0, 2.0],
        )
    end

    @testset "Tidal filter" begin
        o_r = sortperm(sys_r)
        far = o_r[end]
        r_t = 0.5 * (sys_r[o_r[end - 1]] + sys_r[far])
        n_b_in = n_b - sys_bin[far]
        frows = @test_logs (:info, r"tidal filter") match_mode = :any nd.binary_population_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :rh,
            edges = edges,
            centre = :origin,
            r_tide_nb = r_t,
        )
        f0 = only(filter(r -> r.bin == 0, frows))
        @test f0.n_singles + f0.n_binaries == n_sys - 1
        @test f0.n_binaries == n_b_in
        @test sum(r.n_singles + r.n_binaries for r in frows if r.bin > 0) == n_sys - 1
        prows = @test_logs (:info, r"tidal filter") match_mode = :any nd.binary_pair_type_series(
            [s_ks];
            levels = (:ks,),
            centre = :origin,
            r_tide_nb = r_t,
        )
        @test only(filter(r -> r.bin == 0, prows)).n_binaries == n_b_in
        drows = @test_logs (:info, r"tidal filter") match_mode = :any nd.binary_distribution_series(
            [s_ks];
            levels = (:ks,),
            centre = :origin,
            r_tide_nb = r_t,
        )
        @test sum(r.count for r in drows if r.quantity == :e) == n_b_in
        for f in
            (nd.binary_population_series, nd.binary_pair_type_series, nd.binary_distribution_series)
            @test_throws ArgumentError f([s_ks]; r_tide_nb = 0)
            @test_throws ArgumentError f([s_ks]; r_tide_nb = -1.0)
        end
    end

    @testset "Distributions" begin
        # log10(a/au) at the centres of the bins [2, 2.25) and [2.5, 2.75); rbar = 1 pc
        log_a = (2.125, 2.625)
        np = 40
        qd = 0.55
        db = vcat(
            reduce(
                vcat,
                [
                    circular_pair(
                        2p - 1,
                        mh[p] / (1 + qd),
                        qd * mh[p] / (1 + qd),
                        10^log_a[isodd(p) ? 1 : 2] / 206264.806,
                        xh[:, p],
                        vh[:, p],
                    ) for p in 1:np
                ],
            ),
            [(1000 + i, mh[i], xh[:, i], vh[:, i]) for i in (np + 1):n_h],
        )
        s_d = snap(0.0, db; npairs = np)
        drows = nd.binary_distribution_series([s_d]; levels = (:ks,), centre = :origin)
        @test drows isa Vector{nd.BinaryDistributionRow}
        dq(qty) = filter(r -> r.quantity == qty, drows)
        @test [length(dq(qty)) for qty in (:log_a_au, :e, :q, :log_eb)] == [25, 11, 11, 25]
        # Every binary has finite elements here, so each histogram with its out-of-range row counts all of them
        @test all(qty -> sum(r.count for r in dq(qty)) == np, (:log_a_au, :e, :q, :log_eb))
        @test only(filter(r -> r.bin == 1, dq(:e))).count == np
        q6 = only(filter(r -> r.bin == 6, dq(:q)))
        @test q6.edge_lo ≈ 0.5 && q6.edge_hi ≈ 0.6 && q6.count == np
        la(lo) = only(filter(r -> r.edge_lo == lo, dq(:log_a_au))).count
        @test la(2.0) == np ÷ 2 && la(2.5) == np ÷ 2
        @test sum(r.count for r in dq(:log_a_au) if r.bin > 0) == np
        out_a = only(filter(r -> r.bin == 0, dq(:log_a_au)))
        @test out_a.count == 0 && isnan(out_a.edge_lo) && isnan(out_a.edge_hi)
        # Values beyond the edges are counted in bin 0
        far_rows = nd.binary_distribution_series(
            [s_d];
            levels = (:ks,),
            centre = :origin,
            edges_log_eb = [100.0, 101.0],
        )
        @test only(filter(r -> r.quantity == :log_eb && r.bin == 0, far_rows)).count == np
        @test_throws ArgumentError nd.binary_distribution_series(
            [s_d];
            levels = (:ks,),
            centre = :origin,
            edges_e = [0.5, 0.2],
        )
    end

    @testset "Pair-type and distribution writers" begin
        dir = mktempdir()
        prows = nd.binary_pair_type_series(
            [s_ks];
            levels = (:ks,),
            radius_frame = :rh,
            edges = edges,
            centre = :origin,
        )
        p_path = joinpath(dir, "binary_pair_types.csv")
        @test nd.write_binary_pair_types(p_path, prows) == p_path
        p_lines = readlines(p_path)
        @test p_lines[1] == join(string.(fieldnames(nd.BinaryPairTypeRow)), ",")
        @test length(p_lines) == length(prows) + 1
        drows = nd.binary_distribution_series([s_ks]; levels = (:ks,), centre = :origin)
        d_path = joinpath(dir, "binary_distributions.csv")
        @test nd.write_binary_distributions(d_path, drows) == d_path
        d_lines = readlines(d_path)
        @test d_lines[1] == join(string.(fieldnames(nd.BinaryDistributionRow)), ",")
        @test length(d_lines) == length(drows) + 1
    end
end
