# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# IMBH diagnostics: the mbh.45 reader, the trajectory about the stellar
# density centre on synthetic Gaussian clouds (StableRNGs), the wandering
# moments and the Brownian predictions, the bound-companion search on a
# circular test orbit and its perturbation criterion, the elements of IMBH
# pairs on a circular binary, the hardening estimator on a synthetic pair
# series, the event list from synthetic engine records, the IC record lookup
# and the CSV writers.

using Printf: @sprintf
using StableRNGs: StableRNG

@testset "IMBH diagnostics" begin
    nd = Nbody6Dynamics
    G = nd._G_PC_KMS2_MSUN
    M_tot = 1.0e5                       # mass unit [M☉]
    v_unit = sqrt(G * M_tot / 1.0)      # G = 1 with RBAR = 1 pc
    vs = Float64(Float32(v_unit))       # the header holds VSTAR in single precision
    function mksnap(t, names, mass, pos, vel; npairs = 0)
        params = zeros(Float32, 20)
        params[1] = t
        params[3] = 1.0f0
        params[4] = Float32(M_tot)
        params[11] = 1.0f0
        params[12] = Float32(v_unit)
        return nd.Snapshot(
            nd.SnapshotHeader(Int32(length(mass)), Int32(1), Int32(1), Int32(20), params),
            Int32.(collect(names)),
            Float32.(mass),
            Float32.(pos),
            Float32.(vel),
            Float32[],
            Float32[],
            npairs,
        )
    end

    @testset "mbh.45 reader" begin
        mktempdir() do dir
            record(which, t, ibh, n) =
                " $which $t $ibh 0.1 -0.2 0.3 1.0 2.0 3.0 12 " * join(fill("0.5", n - 9), " ")
            path = joinpath(dir, "mbh.45")
            write(
                path,
                "     STAT         Time[Myr]                 IBH         X(1)[PC]\n" *
                record("BINARY", 1.5, 1000, 20) *
                "\n\n" *
                record("SINGLE", 2.5, 999, 20) *
                "\n",
            )
            rows = nd.read_mbh45(path)
            @test length(rows) == 2
            @test rows[1].state === :binary && rows[2].state === :single
            @test rows[1].time_myr == 1.5 && rows[2].time_myr == 2.5
            @test rows[1].index == 1000 && rows[2].index == 999
            @test rows[1].pos_pc == (0.1, -0.2, 0.3)
            @test rows[1].vel_kms == (1.0, 2.0, 3.0)
            @test rows[1].n_neighbours == 12
            @test rows[1].vsigma_km2s2 == (0.5, 0.5, 0.5)
            @test rows[1].name == 0 && rows[2].name == 0
            # fork v2026.07.11 on: the body name as a 21st number, integer or real
            named = joinpath(dir, "named.45")
            write(
                named,
                record("SINGLE", 3.5, 998, 20) *
                " 8193\n" *
                record("BINARY", 4.5, 997, 20) *
                " 8.193000000000000E+03\n",
            )
            rows_named = nd.read_mbh45(named)
            @test length(rows_named) == 2
            @test all(r -> r.name == 8193, rows_named)
            @test rows_named[1].index == 998 && rows_named[1].vsigma_km2s2 == (0.5, 0.5, 0.5)
            bad = joinpath(dir, "bad.45")
            write(bad, record("SINGLE", 1.0, 5, 20) * "\n" * record("SINGLE", 2.0, 5, 19) * "\n")
            @test_throws ArgumentError nd.read_mbh45(bad)
            @test_throws ErrorException nd.read_mbh45(joinpath(dir, "absent.45"))
        end
    end

    # Gaussian star cloud of σ = 0.5 pc with the IMBH (1 % of the mass) offset
    N = 3000
    rng = StableRNG(3)
    pos_s = 0.5 .* randn(rng, 3, N)
    vel_s = 0.1 .* randn(rng, 3, N)
    m_s = fill(0.99 / N, N)
    bh = N + 1
    pos_all = hcat(pos_s, [0.3, 0.0, 0.0])
    vel_all = hcat(vel_s, [0.0, 0.2, 0.0])
    mass_all = vcat(m_s, 0.01)
    snaps = [
        mksnap(0.0, 1:(N + 1), mass_all, pos_all, vel_all),
        mksnap(1.0, 1:(N + 1), mass_all, pos_all, vel_all),
        mksnap(2.0, 1:N, m_s, pos_s, vel_s),
    ]

    @testset "Trajectory" begin
        traj = nd.imbh_trajectory(snaps, bh)
        @test length(traj) == 2
        s = traj[1]
        @test s.index == N + 1
        @test s.time_nb == 0.0 && traj[2].time_myr == 1.0
        @test isapprox(s.mass_msun, 0.01 * M_tot; rtol = 1e-6)
        @test isapprox(s.r_pc, 0.3; atol = 0.1)   # density-centre noise of a 3000-star Gaussian cloud
        @test isapprox(s.v_kms[2], 0.2 * vs; atol = 0.02 * vs)
        @test !s.in_pair && s.partner_name == 0
        @test isapprox(s.r_half_pc, 1.538 * 0.5; rtol = 0.2)
        # Core radius of the stars from their own densities: the IMBH is no neighbour
        ρ_s = nd.local_density(Float64.(Float32.(pos_s)), Float64.(Float32.(m_s)))
        @test isapprox(
            s.r_core_pc,
            nd.core_radius(Float64.(Float32.(pos_s)), ρ_s).r_core;
            rtol = 1e-10,
        )
        @test isapprox(s.r_cm_pc, 0.3; atol = 0.05)
        # A tight cusp of 30 stars about the IMBH pulls the core radius to the cusp; without the stars inside
        # the influence radius (stellar mass 2 M• about the IMBH) it is the cloud's again
        cusp = [0.3, 0.0, 0.0] .+ 0.003 .* randn(rng, 3, 30)
        pos_c = hcat(pos_s, cusp, [0.3, 0.0, 0.0])
        snap_c = mksnap(
            0.0,
            1:(N + 31),
            vcat(m_s, fill(0.99 / N, 30), 0.01),
            pos_c,
            hcat(vel_s, zeros(3, 31)),
        )
        s_c = only(nd.imbh_trajectory([snap_c], N + 31))
        @test s_c.r_core_pc < 0.5 * s.r_core_pc
        @test isapprox(s_c.r_core_out_pc, s.r_core_pc; rtol = 0.15)
        @test isfinite(s.r_core_out_pc)
        # KS component: the IMBH in column 1 of a snapshot with one pair
        ks = mksnap(
            0.0,
            vcat(bh, 1:N),
            vcat(0.01, m_s),
            hcat([0.3, 0.0, 0.0], pos_s),
            hcat([0.0, 0.2, 0.0], vel_s);
            npairs = 1,
        )
        s_ks = only(nd.imbh_trajectory([ks], bh))
        @test s_ks.index == 1
        @test s_ks.in_pair
        @test s_ks.partner_name == 1
        @test_throws ArgumentError nd.imbh_trajectory(nd.Snapshot[], bh)
        # A massless entry under the IMBH's name is a ghost (absorbed in a merger, or a chain member whose
        # data an old file does not hold): the body counts as absent and the snapshot gives no row
        ghost = mksnap(
            2.0,
            1:(N + 1),
            vcat(m_s, 0.0),
            hcat(pos_s, [1.0e6, 0.0, 0.0]),
            hcat(vel_s, zeros(3)),
        )
        @test nd._imbh_index(ghost, bh) == 0
        @test nd._imbh_index(snaps[1], bh) == N + 1
        # The engine writes a member of a merged hierarchy of four or more bodies with its mass at the ghost
        # coordinate, at rest: no position, no row (it gave a row at 10⁶ N-body lengths and a wandering
        # radius of that order). A body that travelled to that coordinate is a body
        parked =
            mksnap(2.0, 1:(N + 1), mass_all, hcat(pos_s, [1.0e6, 0.2, -0.1]), hcat(vel_s, zeros(3)))
        @test nd._imbh_index(parked, bh) == 0
        moving = mksnap(
            2.0,
            1:(N + 1),
            mass_all,
            hcat(pos_s, [1.0e6, 0.2, -0.1]),
            hcat(vel_s, [0.0, 30.0, 0.0]),
        )
        @test nd._imbh_index(moving, bh) == N + 1
        @test length(nd.imbh_trajectory([snaps[1], parked, snaps[2]], bh)) == 2
        @test nd._imbh_index(snaps[1], N + 7) == 0
        @test length(nd.imbh_trajectory([snaps[1], ghost, snaps[2]], bh)) == 2
        # Effective mass of the stage over the stars inside the core radius (equal masses)
        @test isapprox(nd._imbh_core_effective_mass(snaps, bh, traj), 0.99 / N * M_tot; rtol = 1e-5)
    end

    @testset "Reference stars of the trajectory" begin
        # Values as the snapshot stores them (single precision), sums in double precision
        p32, v32, m32 =
            Float64.(Float32.(pos_s)), Float64.(Float32.(vel_s)), Float64.(Float32.(m_s))
        x_cloud = [sum(m32 .* p32[k, :]) / sum(m32) for k in 1:3]
        v_cloud = [sum(m32 .* v32[k, :]) / sum(m32) for k in 1:3]
        xb = Float64.(Float32.([0.3, 0.0, 0.0]))
        vb = Float64.(Float32.([0.0, 0.2, 0.0]))
        s0 = only(nd.imbh_trajectory([snaps[1]], bh))
        @test s0.reference === :cluster && s0.bound_status === :converged
        @test s0.n_reference == N && s0.n_frame == N && !s0.in_hierarchy
        @test collect(s0.v_body_kms) == collect(s0.v_kms)
        @test isapprox(s0.body_mass_msun, 0.01 * M_tot; rtol = 1e-6)

        # Distant unbound bodies with a fifth of the cloud's mass and a large momentum: every other
        # body of the snapshot has its centre of mass 50 pc away and a mean velocity of 0.5; the
        # reference is the cloud
        rng_r = StableRNG(31)
        n_far = 300
        far = mksnap(
            0.0,
            1:(N + 1 + n_far),
            vcat(mass_all, fill(0.2 / n_far, n_far)),
            hcat(pos_all, [300.0, 0.0, 0.0] .+ 5.0 .* randn(rng_r, 3, n_far)),
            hcat(vel_all, [0.0, 3.0, 0.0] .+ 0.5 .* randn(rng_r, 3, n_far)),
        )
        s_far = only(nd.imbh_trajectory([far], bh))
        @test s_far.n_reference == N && s_far.n_frame == N
        @test isapprox(collect(s_far.x_cm_pc), xb .- x_cloud; atol = 1e-9)
        @test isapprox(collect(s_far.v_kms), (vb .- v_cloud) .* vs; rtol = 1e-9)
        @test s_far.r_pc == s0.r_pc && s_far.r_half_pc == s0.r_half_pc
        @test s_far.r_core_pc == s0.r_core_pc

        # Bound stars far out are reference stars and no frame stars: thirty light stars at rest
        # at 15 pc, twenty half-mass radii from the centre, leave centre of mass and reference
        # velocity those of the cloud
        halo = 15.0 .* [cos.(2π .* (1:30) ./ 30)'; sin.(2π .* (1:30) ./ 30)'; zeros(30)']
        with_halo = mksnap(
            0.0,
            1:(N + 31),
            vcat(mass_all, fill(1e-6, 30)),
            hcat(pos_all, halo),
            hcat(vel_all, zeros(3, 30)),
        )
        s_halo = only(nd.imbh_trajectory([with_halo], bh))
        @test s_halo.n_reference == N + 30 && s_halo.n_frame == N
        @test isapprox(collect(s_halo.x_cm_pc), xb .- x_cloud; atol = 1e-9)
        @test isapprox(collect(s_halo.v_kms), (vb .- v_cloud) .* vs; rtol = 1e-9)

        # A second IMBH is no reference star of the first: both rows share centre and radii, which
        # are those of the cloud alone, and differ by the separation of the two bodies
        xb2 = Float64.(Float32.([-0.4, 0.2, 0.0]))
        two = mksnap(
            0.0,
            1:(N + 2),
            vcat(mass_all, 0.01),
            hcat(pos_all, [-0.4, 0.2, 0.0]),
            hcat(vel_all, [0.1, 0.0, 0.0]),
        )
        both = [N + 1, N + 2]
        s_a = only(nd.imbh_trajectory([two], N + 1; imbh_names = both))
        s_b = only(nd.imbh_trajectory([two], N + 2; imbh_names = both))
        c_cloud = nd.shrinking_sphere_centre(p32, m32).centre
        @test s_a.n_reference == N && s_b.n_reference == N
        @test isapprox(collect(s_a.x_pc), xb .- c_cloud; atol = 1e-12)
        @test isapprox(collect(s_a.x_pc) .- collect(s_b.x_pc), xb .- xb2; atol = 1e-12)
        @test s_a.r_half_pc == s_b.r_half_pc
        @test isapprox(
            s_a.r_half_pc,
            nd._lagrangian_radii(p32, m32, c_cloud, (0.5,))[1];
            rtol = 1e-12,
        )
        @test isapprox(
            s_a.r_core_pc,
            nd.core_radius(p32, nd.local_density(p32, m32)).r_core;
            rtol = 1e-10,
        )
        # The body asked for has to be among the names given
        @test_throws ArgumentError nd.imbh_trajectory([two], N + 2; imbh_names = [N + 1])

        # Two clouds, one IMBH each: before the coalescence index the reference of an IMBH is its
        # host, from it on every bound star
        pos_2 = 0.5 .* randn(rng_r, 3, N) .+ [40.0, 0.0, 0.0]
        vel_2 = 0.1 .* randn(rng_r, 3, N)
        pair_snap = mksnap(
            0.0,
            1:(2N + 2),
            vcat(m_s, m_s, 0.01, 0.01),
            hcat(pos_s, pos_2, [0.3, 0.0, 0.0], [39.8, 0.0, 0.0]),
            hcat(vel_s, vel_2, zeros(3, 2)),
        )
        ranges = [collect(1:N), collect((N + 1):(2N))]
        kw = (; imbh_names = [2N + 1, 2N + 2], cluster_ranges = ranges)
        t_a = nd.imbh_trajectory(
            [pair_snap, pair_snap],
            2N + 1;
            kw...,
            host = 1,
            coalescence_index = 2,
        )
        @test t_a[1].reference === :host && t_a[1].n_reference == N
        @test isapprox(collect(t_a[1].x_pc), xb .- c_cloud; atol = 1e-12)
        @test t_a[2].reference === :remnant && t_a[2].n_reference == 2N
        t_b = nd.imbh_trajectory([pair_snap, pair_snap], 2N + 2; kw..., host = 2)
        @test all(s -> s.reference === :host && s.n_reference == N, t_b)
        p32_2 = Float64.(Float32.(pos_2))
        @test isapprox(
            collect(t_b[1].x_pc),
            Float64.(Float32.([39.8, 0.0, 0.0])) .- nd.shrinking_sphere_centre(p32_2, m32).centre;
            atol = 1e-12,
        )
        @test_throws ArgumentError nd.imbh_trajectory([pair_snap], 2N + 1; kw..., host = 3)
        @test_throws ArgumentError nd.imbh_trajectory(
            [pair_snap],
            2N + 1;
            kw...,
            coalescence_index = -1,
        )
        @test_throws DimensionMismatch nd.imbh_trajectory(
            [pair_snap, pair_snap],
            2N + 1;
            kw...,
            bound_sets = [nd.bound_set(pair_snap)],
        )

        # The IMBH as a KS component with a companion of a tenth of its mass at a relative speed of 3:
        # the body is the pair at its centre of mass, the partner is no frame star, and the IMBH's own
        # velocity carries the reflex motion
        function pair_listing(pair_name)
            m_i, m_c = 0.01, 0.001
            v_cm = [0.0, 0.2, 0.0]
            w = [0.0, 0.0, 3.0]
            params = zeros(Float32, 20)
            params[3] = 1.0f0
            params[4] = Float32(M_tot)
            params[11] = 1.0f0
            params[12] = Float32(v_unit)
            mass = vcat(m_i, m_c, m_s)
            return nd.Snapshot(
                nd.SnapshotHeader(Int32(length(mass)), Int32(1), Int32(1), Int32(20), params),
                Int32.(vcat(bh, N + 5, 1:N)),
                Float32.(mass),
                Float32.(hcat([0.3, 0.0, 0.0], [0.3005, 0.0, 0.0], pos_s)),
                Float32.(
                    hcat(v_cm .+ m_c / (m_i + m_c) .* w, v_cm .- m_i / (m_i + m_c) .* w, vel_s),
                ),
                Float32[],
                Float32[],
                1,
                Int32[pair_name],
            )
        end
        ks2 = pair_listing(N + 9)
        m_i32, m_c32 = Float64(ks2.mass[1]), Float64(ks2.mass[2])
        v_i32, v_c32 = Float64.(ks2.vel[:, 1]), Float64.(ks2.vel[:, 2])
        v_pair = (m_i32 .* v_i32 .+ m_c32 .* v_c32) ./ (m_i32 + m_c32)
        s_k = only(nd.imbh_trajectory([ks2], bh))
        @test s_k.in_pair && s_k.partner_name == N + 5 && !s_k.in_hierarchy
        @test s_k.n_reference == N + 1 && s_k.n_frame == N
        @test isapprox(collect(s_k.v_body_kms), (v_pair .- v_cloud) .* vs; rtol = 1e-9)
        @test isapprox(collect(s_k.v_kms), (v_i32 .- v_cloud) .* vs; rtol = 1e-9)
        @test isapprox(
            s_k.body_mass_msun,
            (m_i32 + m_c32) * vs^0 * Float64(Float32(M_tot));
            rtol = 1e-9,
        )
        @test abs(s_k.v_kms[3]) > 10 * abs(s_k.v_body_kms[3])
        w_k = only(nd.imbh_wandering([s_k]))
        @test isapprox(w_k.v2_body_mean_km2s2, sum(abs2, s_k.v_body_kms); rtol = 1e-12)
        @test isapprox(w_k.v2_mean_km2s2, sum(abs2, s_k.v_kms); rtol = 1e-12)
        @test w_k.n_body == 1
        # The same two columns as the slot of a merged hierarchy are no pair: no partner, the
        # companion stays a frame star, the body is the IMBH
        s_h = only(nd.imbh_trajectory([pair_listing(-7)], bh))
        @test s_h.in_pair && s_h.in_hierarchy && s_h.partner_name == 0
        @test s_h.n_frame == N + 1
        @test collect(s_h.v_body_kms) == collect(s_h.v_kms)
        @test isapprox(s_h.body_mass_msun, m_i32 * Float64(Float32(M_tot)); rtol = 1e-9)
        # Its row counts in the IMBH's moment and not in the body's
        w_h = only(nd.imbh_wandering([s_h, s_k]))
        @test w_h.n == 2 && w_h.n_body == 1
        @test isapprox(w_h.v2_body_mean_km2s2, sum(abs2, s_k.v_body_kms); rtol = 1e-12)
        @test isnan(only(nd.imbh_wandering([s_h])).v2_body_mean_km2s2)

        # The partner of another IMBH is no frame star of this one's row either, and the second
        # inner component of a hierarchy slot, which a snapshot lists among the singles, is marked
        ks_other = pair_listing(N + 9)
        two_names = [bh, N + 6]
        with_second = nd.Snapshot(
            nd.SnapshotHeader(
                Int32(length(ks_other.mass) + 1),
                Int32(1),
                Int32(1),
                Int32(20),
                ks_other.header.params,
            ),
            vcat(ks_other.name, Int32(N + 6)),
            vcat(ks_other.mass, 0.01f0),
            hcat(ks_other.pos, Float32[-0.4, 0.2, 0.0]),
            hcat(ks_other.vel, Float32[0.1, 0.0, 0.0]),
            Float32[],
            Float32[],
            1,
            ks_other.pair_name,
        )
        s_second = only(nd.imbh_trajectory([with_second], N + 6; imbh_names = two_names))
        @test !s_second.in_pair && s_second.partner_name == 0
        @test s_second.n_reference == N + 1 && s_second.n_frame == N
        @test isapprox(collect(s_second.v_kms), ([0.1, 0.0, 0.0] .- v_cloud) .* vs; rtol = 1e-6)
        # A hierarchy slot whose first column is a star next to the IMBH: the IMBH, a single in
        # the listing, is the second inner component
        inner = nd.Snapshot(
            ks_other.header,
            Int32.(vcat(N + 5, N + 7, bh, 1:(N - 1))),
            Float32.(vcat(0.001, 0.001, 0.01, m_s[1:(N - 1)])),
            Float32.(
                hcat([0.3005, 0.0, 0.0], [0.31, 0.0, 0.0], [0.3, 0.0, 0.0], pos_s[:, 1:(N - 1)]),
            ),
            Float32.(hcat([0.0, 0.2, 3.0], [0.0, 0.2, 0.0], [0.0, 0.2, 0.0], vel_s[:, 1:(N - 1)])),
            Float32[],
            Float32[],
            1,
            Int32[-(N + 5)],
        )
        s_inner = only(nd.imbh_trajectory([inner], bh))
        @test !s_inner.in_pair && s_inner.in_hierarchy && s_inner.partner_name == 0
        @test only(nd.imbh_wandering([s_inner])).n_body == 0
        # Two hierarchy slots whose first columns have the same nearest single: the first slot
        # takes it, the second takes the next nearest, here the IMBH
        claim = nd.Snapshot(
            nd.SnapshotHeader(Int32(N + 6), Int32(1), Int32(1), Int32(20), ks_other.header.params),
            Int32.(vcat(N + 11, N + 12, N + 13, N + 14, N + 15, bh, 1:N)),
            Float32.(vcat(fill(0.001, 5), 0.01, m_s)),
            Float32.(
                hcat(
                    [0.3000, 0.0, 0.0],
                    [0.32, 0.0, 0.0],
                    [0.3004, 0.0, 0.0],
                    [0.33, 0.0, 0.0],
                    [0.3002, 0.0, 0.0],
                    [0.3008, 0.0, 0.0],
                    pos_s,
                ),
            ),
            Float32.(hcat(zeros(3, 6), vel_s)),
            Float32[],
            Float32[],
            2,
            Int32[-(N + 11), -(N + 13)],
        )
        @test nd._imbh_in_hierarchy(claim, 5)                   # the single nearest to both first columns
        @test nd._imbh_in_hierarchy(claim, 6)
        @test !nd._imbh_in_hierarchy(claim, 7)
        # The nearest single is the second inner component only inside the slot: with the slot's second
        # star nearer to the first than any single (a quadruple of two pairs, a hierarchy of a hierarchy,
        # whose second inner component the file does not hold among the singles) the slot claims none
        tight = nd.Snapshot(
            claim.header,
            claim.name,
            claim.mass,
            Float32.(
                hcat(
                    [0.3000, 0.0, 0.0],
                    [0.30005, 0.0, 0.0],
                    [0.3004, 0.0, 0.0],
                    [0.33, 0.0, 0.0],
                    [0.3002, 0.0, 0.0],
                    [0.3008, 0.0, 0.0],
                    pos_s,
                ),
            ),
            claim.vel,
            Float32[],
            Float32[],
            2,
            claim.pair_name,
        )
        @test nd._bpop_second_inner(tight, 1, 4, falses(N + 6)) == 0
        @test nd._bpop_second_inner(claim, 1, 4, falses(N + 6)) == 5
        # the slot of a hierarchy of a hierarchy claims none, wherever the singles are
        deep_claim = nd.Snapshot(
            claim.header,
            claim.name,
            claim.mass,
            claim.pos,
            claim.vel,
            Float32[],
            Float32[],
            2,
            Int32[-(N + 11) - 2 * (N + 20), -(N + 13)],
        )
        @test nd._bpop_second_inner(deep_claim, 1, 4, falses(N + 6)) == 0
        @test nd._bpop_second_inner(deep_claim, 2, 4, falses(N + 6)) == 5
        # A slot whose first star is massless (a hierarchy absorbed by another one, kept as a ghost at the
        # place where it was absorbed) claims no single: the single nearest to it belongs to the next slot
        ghost_first = nd.Snapshot(
            claim.header,
            claim.name,
            Float32.(vcat(0.0, claim.mass[2:end])),
            claim.pos,
            claim.vel,
            Float32[],
            Float32[],
            2,
            claim.pair_name,
        )
        @test nd._imbh_in_hierarchy(ghost_first, 5)             # claimed by the second slot now
        @test !nd._imbh_in_hierarchy(ghost_first, 6)
        @test nd._imbh_in_hierarchy(tight, 5)                   # now the nearest single of the second slot
        @test !nd._imbh_in_hierarchy(tight, 6)
        # Companions and pairs read a hierarchy slot as no KS pair
        c_h = only(nd.imbh_companions([pair_listing(-bh)], bh))
        @test c_h.companion_name == N + 5 && !c_h.in_pair
        @test only(nd.imbh_companions([ks2], bh)).in_pair
        both_in_slot(pair_name) = nd.Snapshot(
            nd.SnapshotHeader(Int32(N + 2), Int32(1), Int32(1), Int32(20), ks_other.header.params),
            Int32.(vcat(bh, N + 6, 1:N)),
            Float32.(vcat(0.01, 0.01, m_s)),
            Float32.(hcat([0.3, 0.0, 0.0], [0.3005, 0.0, 0.0], pos_s)),
            Float32.(hcat([0.0, 0.2, 1.0], [0.0, 0.2, -1.0], vel_s)),
            Float32[],
            Float32[],
            1,
            Int32[pair_name],
        )
        @test only(nd.imbh_pairs([both_in_slot(N + 9)], [bh, N + 6])).in_pair
        @test !only(nd.imbh_pairs([both_in_slot(-bh)], [bh, N + 6])).in_pair
        # The slot of a hierarchy of a hierarchy (its name is not minus the name of its first star): the
        # first star stands for the inner system and has a row; the second carries the data of another
        # member, so an IMBH under that name is absent
        deep = both_in_slot(-(2 * (N + 6) + bh))
        @test nd._is_deep_slot(deep, 1) && !nd._is_deep_slot(both_in_slot(-bh), 1)
        @test nd._imbh_index(deep, bh) == 1 && nd._imbh_index(deep, N + 6) == 0
        @test nd._imbh_index(both_in_slot(-bh), N + 6) == 2
        @test only(nd.imbh_trajectory([deep], bh; imbh_names = [bh, N + 6])).in_hierarchy
        @test isempty(nd.imbh_trajectory([deep], N + 6; imbh_names = [bh, N + 6]))
        # A star with a mass in a pair whose entry carries none is a ghost at a stale place (a snapshot read
        # alone; the series reads it as massless): no row. With a mass on the entry the same star has its row
        ghost_pair(entry_mass) = nd.Snapshot(
            deep.header,
            deep.name,
            deep.mass,
            deep.pos,
            deep.vel,
            Float32[],
            Float32[],
            1,
            Int32[N + 9],
            Float32[entry_mass],
        )
        @test nd._imbh_index(ghost_pair(0.0), bh) == 0 &&
              nd._imbh_index(ghost_pair(0.0), N + 6) == 0
        @test nd._imbh_index(ghost_pair(0.02), bh) == 1 &&
              nd._imbh_index(ghost_pair(0.02), N + 6) == 2

        # Several clusters and no host: every bound star, labelled as the system before the
        # coalescence index and as the remnant from it on
        t_sys = nd.imbh_trajectory([pair_snap, pair_snap], 2N + 2; kw..., coalescence_index = 2)
        @test t_sys[1].reference === :system && t_sys[2].reference === :remnant
        @test all(s -> s.n_reference == 2N, t_sys)

        # The effective mass of the stage is that of the reference stars: unbound heavy bodies
        # inside the core do not enter it
        heavy = mksnap(
            0.0,
            1:(N + 6),
            vcat(mass_all, fill(0.01, 5)),
            hcat(pos_all, 0.05 .* randn(rng_r, 3, 5)),
            hcat(vel_all, [0.0 0.0 0.0 0.0 0.0; 0.0 0.0 0.0 0.0 0.0; 40.0 -40.0 40.0 -40.0 40.0]),
        )
        traj_heavy = nd.imbh_trajectory([heavy], bh)
        @test only(traj_heavy).n_reference == N
        @test isapprox(
            nd._imbh_core_effective_mass([heavy], bh, traj_heavy),
            0.99 / N * M_tot;
            rtol = 1e-5,
        )

        # No usable reference: a dissolved bound set, and no bound set at all. The rows keep the
        # body and say why; the moments of the wandering leave them out
        hot = mksnap(0.0, 1:(N + 1), mass_all, pos_all, hcat(100 .* vel_s, [0.0, 0.2, 0.0]))
        s_hot = only(nd.imbh_trajectory([hot], bh))
        @test s_hot.bound_status === :dissolved && s_hot.n_frame == 0
        @test isnan(s_hot.r_pc) && isnan(s_hot.r_half_pc) && all(isnan, s_hot.v_kms)
        @test all(isnan, s_hot.x_cm_pc) && all(isnan, s_hot.v_body_kms)
        @test isapprox(s_hot.body_mass_msun, 0.01 * M_tot; rtol = 1e-6)
        s_none = only(nd.imbh_trajectory([snaps[1]], bh; compute_bound_sets = false))
        @test s_none.reference === :none && s_none.bound_status === :none && isnan(s_none.r_pc)
        @test only(nd.imbh_wandering([s_hot, s0])).n == 1
        @test isempty(nd.imbh_wandering([s_hot, s_none]))
        @test isnan(nd._imbh_core_effective_mass([hot], bh, [s_hot]))
        # Bound sets handed in are used as they are
        @test only(nd.imbh_trajectory([far], bh; bound_sets = [nd.bound_set(far)])).x_cm_pc ==
              s_far.x_cm_pc

        # Hosts of the IMBHs from the record of the initial conditions
        mktempdir() do dir
            record = joinpath(dir, "merger_ic.toml")
            write(
                record,
                "[imbh]\nnames = [7, 9, 11]\n[[imbh.bodies]]\nname = 9\ncluster = 2\n" *
                "[[imbh.bodies]]\nname = 7\ncluster = 1\n[[imbh.bodies]]\nname = 11\n",
            )
            @test nd._imbh_hosts(record) == [1, 2, 0]
            write(record, "[imbh]\nname = 7\ncluster = 3\n")
            @test nd._imbh_hosts(record) == [3]
            @test isempty(nd._imbh_hosts(joinpath(dir, "absent.toml")))
            path = nd.write_imbh_trajectory(joinpath(dir, "trajectory.csv"), [s_k]; name = bh)
            lines = readlines(path)
            @test endswith(
                lines[2],
                "vx_body_kms,vy_body_kms,vz_body_kms,body_mass_msun,in_hierarchy,n_reference," *
                "n_frame,reference,bound_status",
            )
            @test endswith(lines[3], "false,$(N + 1),$N,cluster,converged")
        end
    end

    @testset "Wandering and Brownian predictions" begin
        rng5 = StableRNG(5)
        n_w = 2000
        states = map(1:n_w) do k
            x = Tuple(0.2 .* randn(rng5, 3))
            nd.IMBHState(;
                time_nb = k - 1.0,
                time_myr = k - 1.0,
                index = 1,
                mass_msun = 1.0,
                r_pc = sqrt(sum(abs2, x)),
                x_pc = x,
                v_kms = (0.0, 0.0, 0.0),
                r_cm_pc = NaN,
                r_core_pc = NaN,
                r_half_pc = NaN,
                in_pair = false,
                partner_name = 0,
            )
        end
        w = only(nd.imbh_wandering(states))
        @test w.frame === :density_centre
        @test w.n == n_w
        # centre-of-mass frame: components from x_cm_pc (half the density-centre offsets here)
        states_cm = [
            nd.IMBHState(;
                (f => getfield(st, f) for f in fieldnames(nd.IMBHState))...,
                x_cm_pc = st.x_pc ./ 2,
            ) for st in states
        ]
        w_cm = only(nd.imbh_wandering(states_cm; frame = :centre_of_mass))
        @test w_cm.frame === :centre_of_mass
        @test isapprox(w_cm.x2_mean_pc2, w.x2_mean_pc2 / 4; rtol = 1e-12)
        @test_throws ArgumentError nd.imbh_wandering(states; frame = :barycentre)
        @test w.t_start_myr == 0.0 && w.t_end_myr == n_w - 1.0
        @test isapprox(w.x2_mean_pc2, 0.04; rtol = 0.1)
        @test isapprox(w.r2_mean_pc2, 0.12; rtol = 0.1)
        @test w.r_rms_pc ≈ sqrt(w.r2_mean_pc2)
        @test isapprox(w.kurtosis, 3.0; atol = 0.3)
        @test w.v2_mean_km2s2 == 0.0
        halves = nd.imbh_wandering(states; window_myr = (n_w - 1) / 2)
        @test length(halves) == 2
        @test halves[1].n + halves[2].n ≥ n_w - 2
        @test isempty(nd.imbh_wandering(nd.IMBHState[]))
        @test isapprox(nd.brownian_rms_plummer(3π / 16, 8.0e-5, 0.01), 0.02483; rtol = 1e-3)
        @test isapprox(nd.brownian_rms_core(1.0, 1.0, 1.0, 1.0), 7.450; atol = 0.005)
        # Σm²/Σm = 6/4
        @test nd.effective_mass([1, 1, 2]) == 1.5
        @test nd.effective_mass(fill(0.3, 10)) ≈ 0.3
        @test_throws ArgumentError nd.effective_mass(Float64[])
        @test_throws ArgumentError nd.brownian_rms_core(1.0, 0.0, 1.0, 1.0)
    end

    @testset "Companions" begin
        # IMBH at rest at the origin, a test star on a circular orbit of 10⁻³ pc
        m_c = 1 / N
        v_circ = sqrt((0.01 + m_c) / 1.0e-3)
        comp_snap(v) = mksnap(
            0.0,
            1:(N + 2),
            vcat(m_s, 0.01, m_c),
            hcat(pos_s, [0.0, 0.0, 0.0], [1.0e-3, 0.0, 0.0]),
            hcat(vel_s, [0.0, 0.0, 0.0], [0.0, v, 0.0]),
        )
        c = only(nd.imbh_companions([comp_snap(v_circ)], bh))
        @test c.companion_name == N + 2
        @test isapprox(c.companion_mass_msun, m_c * M_tot; rtol = 1e-6)
        @test isapprox(c.semi_major_axis_au, 1.0e-3 * 206264.806; rtol = 1e-5)
        @test isapprox(c.separation_pc, 1.0e-3; rtol = 1e-6)
        @test c.eccentricity < 1e-5
        @test c.specific_energy_km2s2 < 0
        @test !c.in_pair
        @test isfinite(c.t_gw_myr) && c.t_gw_myr > 0
        # Twice the circular speed: unbound. The cloud lies inside the IMBH's
        # radius of influence, so its nearest stars are two-body bound; k = 1
        # restricts the candidates to the test star.
        u = only(nd.imbh_companions([comp_snap(2v_circ)], bh; k = 1))
        @test u.companion_name == 0
        @test isnan(u.semi_major_axis_au) && isnan(u.eccentricity)
        @test isnan(u.specific_energy_km2s2) && isnan(u.t_gw_myr)
        @test isempty(nd.imbh_companions([snaps[3]], bh))
        @test_throws ArgumentError nd.imbh_companions(snaps, bh; k = -1)

        bound(t, n) = nd.IMBHCompanion(t, n, 1.0, 1.0e-3, 200.0, 0.1, -1.0, false, 1.0, 0.0)
        unbound(t) = nd.IMBHCompanion(t, 0, NaN, NaN, NaN, NaN, NaN, false, NaN, NaN)
        s = nd.imbh_companion_summary([bound(1.0, 7), bound(2.0, 8), unbound(3.0)])
        @test s.n_snapshots == 3
        @test s.fraction_bound ≈ 2 / 3
        @test s.n_exchanges == 1
        @test s.longest_name == 7 && s.longest_span_myr == 0.0
        s2 = nd.imbh_companion_summary([bound(1.0, 7), unbound(2.0), bound(3.0, 8), bound(5.0, 8)])
        @test s2.longest_name == 8 && s2.longest_span_myr == 2.0
        @test s2.n_exchanges == 1
        s0 = nd.imbh_companion_summary([unbound(1.0)])
        @test s0.fraction_bound == 0.0 && s0.longest_name == 0 && isnan(s0.longest_span_myr)

        # Stellar type of the companion: the last one on record, from the last epoch of the
        # stellar-evolution files at or before the snapshot that holds the name. Epochs and
        # snapshots are matched by N-body time (the snapshots of these tests have T* = 1)
        comp_at(t) = mksnap(
            t,
            1:(N + 2),
            vcat(m_s, 0.01, m_c),
            hcat(pos_s, [0.0, 0.0, 0.0], [1.0e-3, 0.0, 0.0]),
            hcat(vel_s, [0.0, 0.0, 0.0], [0.0, v_circ, 0.0]),
        )
        epochs = [(0.0, Dict(N + 2 => 1)), (10.0, Dict(N + 2 => 14))]
        row_at(t; types = epochs) = only(nd.imbh_companions([comp_at(t)], bh; type_epochs = types))
        kstar_at(t; types = epochs) = row_at(t; types).companion_kstar
        lag_at(t; types = epochs) = row_at(t; types).companion_kstar_lag_myr
        @test isapprox(row_at(4.9).time_myr, 4.9; rtol = 1e-6)
        @test kstar_at(4.9) == 1 &&
              kstar_at(9.9) == 1 &&
              kstar_at(10.0) == 14 &&
              kstar_at(12.0) == 14
        @test isapprox(lag_at(4.9), 4.9; rtol = 1e-6) && lag_at(10.0) == 0.0 && lag_at(12.0) == 2.0
        # an epoch after the snapshot is not consulted, however near: its type is a later one
        @test kstar_at(9.995) == 1
        late =
            [(1000.0, Dict(N + 2 => 1)), (1000.5, Dict(N + 2 => 13)), (1001.0, Dict(N + 2 => 14))]
        @test kstar_at(1000.0; types = late) == 1 && lag_at(1000.0; types = late) == 0.0
        @test kstar_at(1000.5; types = late) == 13 && kstar_at(1000.75; types = late) == 13
        # the files print TTOT with six digits, the snapshot header holds it in single precision:
        # 1234.5678 is 1.23457E+03 in the record and counts as the same time
        printed = [(1230.0, Dict(N + 2 => 1)), (1234.57, Dict(N + 2 => 14))]
        @test kstar_at(1234.5678; types = printed) == 14 &&
              lag_at(1234.5678; types = printed) == 0.0
        # a name the files of the output leave out (chain member, outer body of a hierarchy):
        # the type of the last epoch that holds it, with its lag
        gap = [(0.0, Dict(N + 2 => 14)), (2.0, Dict{Int,Int}())]
        @test kstar_at(2.0; types = gap) == 14 && lag_at(2.0; types = gap) == 2.0
        # an epoch printed below the snapshot time is the snapshot's own as well: 1004.0625 is
        # 1.00406E+03 in the record
        below = [(1000.0, Dict(N + 2 => 1)), (1004.06, Dict(N + 2 => 14))]
        @test kstar_at(1004.0625; types = below) == 14 && lag_at(1004.0625; types = below) == 0.0
        @test nd._stellar_type_at_epoch([(1004.06, Dict(7 => 1))], 7, 1004.0625) == (1, 0.0)
        # the order of the epochs does not matter
        @test kstar_at(12.0; types = reverse(epochs)) == 14 &&
              kstar_at(4.9; types = reverse(epochs)) == 1
        # no epoch at or before the snapshot, no epochs, a name in no epoch: no type and no lag
        future = [(2.0, Dict(N + 2 => 7)), (4.0, Dict(N + 2 => 13))]
        @test kstar_at(0.0; types = future) == nd.KSTAR_ABSENT && isnan(lag_at(0.0; types = future))
        @test kstar_at(4.9; types = nothing) == nd.KSTAR_ABSENT
        @test kstar_at(4.9; types = Tuple{Float64,Dict{Int,Int}}[]) == nd.KSTAR_ABSENT
        @test kstar_at(4.9; types = [(0.0, Dict(1 => 14))]) == nd.KSTAR_ABSENT
        @test c.companion_kstar == nd.KSTAR_ABSENT && isnan(c.companion_kstar_lag_myr)
        @test u.companion_kstar == nd.KSTAR_ABSENT

        # Epochs from files in the engine's formats (hrplot.F: header I8,F9.1 with the time in Myr,
        # records 1X,1P,E13.5,2I8,I3,11E13.5 and 1X,1P,E13.5,4I8,2I3,I4,24E13.5). The header time
        # has one decimal and rounds either way; the epoch is timed by TTOT of the records
        mktempdir() do dir
            reals(n) = join((@sprintf("%13.5E", 1.0 + q) for q in 1:n))
            sev_line(ttot, name, kw) =
                @sprintf(" %13.5E%8d%8d%3d", ttot, name, name, kw) * reals(11)
            bev_line(ttot, n1, n2, k1, k2) =
                @sprintf(" %13.5E%8d%8d%8d%8d%3d%3d%4d", ttot, n1, n2, n1, n2, k1, k2, 0) *
                reals(24)
            function files(ttot, header_myr, singles, pairs)
                sev = joinpath(dir, "sev.83_$ttot")
                bev = joinpath(dir, "bev.82_$ttot")
                write(
                    sev,
                    @sprintf("%8d%9.1f\n", length(singles), header_myr) *
                    join((sev_line(ttot, n, k) * "\n" for (n, k) in singles)),
                )
                write(
                    bev,
                    @sprintf("%8d%9.1f\n", length(pairs), header_myr) *
                    join((bev_line(ttot, n1, n2, k1, k2) * "\n" for (n1, n2, k1, k2) in pairs)),
                )
                return nd.read_stellar_evolution(sev), nd.read_binary_evolution(bev)
            end
            # three outputs: 20.0 Myr printed for TTOT 40.625; 22.0 printed for 44.6875, which is
            # 21.97 Myr; and 22.0 again for 44.75, a second output inside the same tenth of a Myr.
            # The companion N + 2 is a single star of type 1, then a KS component of type 4 (the
            # single-star file of that output leaves it out), then of type 5
            sev_a, bev_a = files(40.625, 20.0, [(N + 2, 1), (5, 1)], [(6, 7, 1, 1)])
            sev_b, bev_b = files(44.6875, 22.0, [(5, 1)], [(N + 2, 6, 4, 1)])
            sev_c, bev_c = files(44.75, 22.0, [(5, 2)], [(N + 2, 6, 5, 1)])
            @test sev_a.time_myr == 20.0 && sev_b.time_myr == 22.0 && sev_c.time_myr == 22.0
            from_files = nd.stellar_type_epochs([sev_c, sev_a, sev_b], [bev_b, bev_c, bev_a])
            @test [e[1] for e in from_files] == [40.625, 44.6875, 44.75]
            @test from_files[1][2] == Dict(N + 2 => 1, 5 => 1, 6 => 1, 7 => 1)
            @test from_files[2][2] == Dict(5 => 1, N + 2 => 4, 6 => 1)
            @test from_files[3][2] == Dict(5 => 2, N + 2 => 5, 6 => 1)
            # the snapshot of an output takes the files of that output
            @test kstar_at(40.625; types = from_files) == 1
            @test kstar_at(44.6875; types = from_files) == 4 &&
                  lag_at(44.6875; types = from_files) == 0.0
            @test kstar_at(44.75; types = from_files) == 5
            @test kstar_at(42.0; types = from_files) == 1 &&
                  isapprox(lag_at(42.0; types = from_files), 42.0 - 40.625; rtol = 1e-6)
            # without the pair files the KS component has the type of the output that held it
            singles_only = nd.stellar_type_epochs([sev_a, sev_b, sev_c])
            @test kstar_at(44.75; types = singles_only) == 1 &&
                  isapprox(lag_at(44.75; types = singles_only), 44.75 - 40.625; rtol = 1e-6)
            # a file without records has no time: left out
            empty_sev = nd.StellarEvolutionSnapshot(30.0, 0, nd.StellarRecord[])
            @test length(nd.stellar_type_epochs([sev_a, empty_sev])) == 1
        end
        @test isempty(nd.stellar_type_epochs(nd.StellarEvolutionSnapshot[]))

        # Black-hole companions in the summary: fraction of all rows, first time, tightest orbit;
        # then how far the types reach
        typed(t, n, k, a, tgw; lag = 0.0) =
            nd.IMBHCompanion(t, n, 1.0, 1.0e-3, a, 0.1, -1.0, false, tgw, 0.0, k, lag)
        sk = nd.imbh_companion_summary([
            typed(3.0, 7, 14, 50.0, 8.0e3),
            typed(5.0, 7, 14, 20.0, 2.0e2; lag = 1.5),
            typed(7.0, 8, 1, 5.0, 1.0; lag = 0.5),
            typed(8.0, 9, nd.KSTAR_ABSENT, 5.0, 1.0; lag = NaN),
            unbound(9.0),
        ])
        @test sk.fraction_black_hole == 0.4 && sk.t_first_black_hole_myr == 3.0
        @test sk.a_min_black_hole_au == 20.0 && sk.t_gw_min_black_hole_myr == 2.0e2
        @test sk.fraction_bound == 0.8 && sk.n_exchanges == 2
        @test sk.fraction_typed == 0.75 && sk.fraction_black_hole_typed ≈ 2 / 3
        @test sk.max_type_lag_myr == 1.5
        # no black hole among the companions; no type known at all; no companion
        none = nd.imbh_companion_summary([typed(3.0, 7, 1, 50.0, 1.0), unbound(4.0)])
        @test none.fraction_black_hole == 0.0 && isnan(none.t_first_black_hole_myr)
        @test isnan(none.a_min_black_hole_au) && isnan(none.t_gw_min_black_hole_myr)
        @test none.fraction_typed == 1.0 && none.fraction_black_hole_typed == 0.0
        @test isnan(s.fraction_black_hole) && isnan(s0.fraction_black_hole)
        @test s.fraction_typed == 0.0 &&
              isnan(s.fraction_black_hole_typed) &&
              isnan(s.max_type_lag_myr)
        @test isnan(s0.fraction_typed)
        # the constructor of ten values and that of eleven
        @test bound(1.0, 7).companion_kstar == nd.KSTAR_ABSENT &&
              isnan(bound(1.0, 7).companion_kstar_lag_myr)
        eleven = nd.IMBHCompanion(1.0, 7, 1.0, 1.0e-3, 200.0, 0.1, -1.0, false, 1.0, 0.0, 14)
        @test eleven.companion_kstar == 14 && isnan(eleven.companion_kstar_lag_myr)

        # the summary file: one row per IMBH, the name and the companion summary
        file = joinpath(mktempdir(), "imbh_summary.csv")
        @test nd.write_imbh_summary(
            file,
            [merge((imbh_name = 777,), sk), merge((imbh_name = 778,), s0)],
        ) == file
        lines = filter(l -> !startswith(l, '#'), readlines(file))
        @test length(lines) == 3
        header = split(lines[1], ',')
        @test first(header) == "imbh_name" && last(header) == "max_type_lag_myr"
        cells = split(lines[2], ',')
        cell(name) = cells[findfirst(==(name), header)]
        @test length(cells) == length(header) && cells[1] == "777"
        @test parse(Float64, cell("fraction_black_hole")) == 0.4 &&
              parse(Float64, cell("fraction_typed")) == 0.75
        @test parse(Float64, cell("max_type_lag_myr")) == 1.5
        @test split(lines[3], ',')[1] == "778" && last(split(lines[3], ',')) == ""
        @test_throws ArgumentError nd.write_imbh_summary(file, [(imbh_name = 1, n_snapshots = 3)])
    end

    @testset "IMBH stage of the pipeline" begin
        # A run directory in the engine's formats: three snapshots (TTOT 1, 2, 3) of a star cloud with
        # the IMBH at rest at the origin and a star on a circular orbit of 10⁻³ pc about it, and the
        # stellar-evolution files of the first and the third output. The companion is a single star
        # of type 1 at the first output and a KS component of type 14 at the third; the headers of
        # the files carry a time that fits neither snapshot. The stage has to read the files, time the
        # epochs by their records and hand them to the companion series and its summary
        m_c = 1 / N
        v_circ = sqrt((0.01 + m_c) / 1.0e-3)
        function write_snapshot(path, t)
            mass = vcat(m_s, 0.01, m_c)
            pos = hcat(pos_s, [0.0, 0.0, 0.0], [1.0e-3, 0.0, 0.0])
            vel = hcat(vel_s, [0.0, 0.0, 0.0], [0.0, v_circ, 0.0])
            open(path, "w") do io
                _write_fortran_record(io, Int32[length(mass), 1, 1, 20])
                params = zeros(Float32, 20)
                params[1] = t
                params[3] = 1.0f0
                params[4] = Float32(M_tot)
                params[11] = 1.0f0
                params[12] = Float32(v_unit)
                _write_fortran_record(io, params)
                for q in eachindex(mass)
                    buf = IOBuffer()
                    write(
                        buf,
                        Float32(mass[q]),
                        Float32.(pos[:, q])...,
                        Float32.(vel[:, q])...,
                        Int32(q),
                    )
                    _write_fortran_record(io, take!(buf))
                end
            end
        end
        reals(n) = join((@sprintf("%13.5E", 1.0 + q) for q in 1:n))
        sev_line(ttot, name, kw) = @sprintf(" %13.5E%8d%8d%3d", ttot, name, name, kw) * reals(11)
        bev_line(ttot, n1, n2, k1, k2) =
            @sprintf(" %13.5E%8d%8d%8d%8d%3d%3d%4d", ttot, n1, n2, n1, n2, k1, k2, 0) * reals(24)
        run_dir = mktempdir()
        sim = joinpath(run_dir, "output")
        mkpath(sim)
        for k in 1:3
            write_snapshot(joinpath(sim, "conf.3_$(k).00000"), Float32(k))
        end
        companion = N + 2
        write(
            joinpath(sim, "sev.83_1.0000"),
            "       2      0.4\n" * sev_line(1.0, companion, 1) * "\n" * sev_line(1.0, 5, 1) * "\n",
        )
        write(joinpath(sim, "bev.82_1.0000"), "       0      0.4\n")
        write(joinpath(sim, "sev.83_3.0000"), "       1      0.4\n" * sev_line(3.0, 5, 1) * "\n")
        write(
            joinpath(sim, "bev.82_3.0000"),
            "       1      0.4\n" * bev_line(3.0, companion, 6, 14, 1) * "\n",
        )
        write(joinpath(sim, "merger_ic.toml"), "[imbh]\nnames = [$(N + 1)]\n")
        imbh = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            postprocess(
                Nbody6Config(
                    InstallConfig(; enabled = false),
                    BuildConfig(),
                    SimulationConfig(; run_test = false),
                    PostprocessConfig(;
                        enabled = true,
                        parse_stdout = false,
                        read_lagr = false,
                        read_escapers = false,
                        snapshot_integrals = false,
                    ),
                    VisualizationConfig(; enabled = false),
                    MergerPipelineConfig(),
                );
                run_dir,
            )[:imbh]
        end
        body = only(imbh.bodies)
        @test body.name == N + 1 && length(body.companions) == 3
        @test all(r -> r.companion_name == companion, body.companions)
        @test [r.companion_kstar for r in body.companions] == [1, 1, 14]
        @test [r.companion_kstar_lag_myr for r in body.companions] == [0.0, 1.0, 0.0]
        @test body.summary.fraction_bound == 1.0 && body.summary.fraction_black_hole ≈ 1 / 3
        @test body.summary.fraction_typed == 1.0 && body.summary.max_type_lag_myr == 1.0
        @test body.summary.t_first_black_hole_myr == 3.0
        # The stage computes the bound sets itself here (no snapshot integrals): the reference of
        # every row is the cloud and the companion star
        @test length(body.trajectory) == 3
        @test all(s -> s.reference === :cluster && s.bound_status === :converged, body.trajectory)
        @test all(s -> s.n_reference == N + 1, body.trajectory)
        # The departure step: without the options echo the class of the field is unknown
        @test length(body.departure.rows) == 3 &&
              body.departure.summary.external_field === :unknown &&
              all(r -> r.external_field === :unknown, body.departure.rows)
    end

    @testset "Companion perturbation criterion" begin
        # The circular test star at d = 10⁻³ pc and a perturber of mass 1/N at
        # rest at 10⁻² pc, the IMBH at rest at the origin
        m_c = 1 / N
        d_c = 1.0e-3
        v_circ = sqrt((0.01 + m_c) / d_c)
        x_p = 1.0e-2
        function pert_snap(with_perturber)
            n_p = with_perturber ? 1 : 0
            return mksnap(
                0.0,
                1:(N + 2 + n_p),
                vcat(m_s, 0.01, m_c, fill(m_c, n_p)),
                hcat(pos_s, [0.0, 0.0, 0.0], [d_c, 0.0, 0.0], repeat([x_p, 0.0, 0.0], 1, n_p)),
                hcat(vel_s, [0.0, 0.0, 0.0], [0.0, v_circ, 0.0], zeros(3, n_p)),
            )
        end
        # Expected γ from the single-precision masses and positions of the snapshot
        f32(x) = Float64(Float32(x))
        M_b, m_j, m_p, x_j = f32(0.01), f32(m_c), f32(m_c), f32(d_c)
        x_cm = m_j * x_j / (M_b + m_j)
        γ_exp = 2 * m_p * x_j^3 / ((M_b + m_j) * (f32(x_p) - x_cm)^3)
        c = only(nd.imbh_companions([pert_snap(true)], bh))
        @test c.companion_name == N + 2
        @test isapprox(c.gamma, γ_exp; rtol = 1e-6)
        r = only(nd.imbh_companions([pert_snap(true)], bh; gamma_max = 1.0e-5))
        @test r.companion_name == 0
        @test isnan(r.semi_major_axis_au)
        @test r.gamma == c.gamma
        # Without the perturber the cloud stars are far
        c0 = only(nd.imbh_companions([pert_snap(false)], bh))
        @test c0.companion_name == N + 2
        @test c0.gamma < 1.0e-5
        s = nd.imbh_companion_summary([c, r])
        @test s.fraction_bound == 0.5
    end

    # Two IMBHs (names N + 1, N + 2) on a circular orbit of separation d about
    # their common centre of mass, inside the cloud; an optional third at 1 pc
    d_pair = 0.05
    m_pair = 0.01
    v_pair = sqrt(2m_pair / d_pair)     # relative circular speed, G = 1
    function pair_snap(t, v_rel; third = false)
        names = third ? (1:(N + 3)) : (1:(N + 2))
        mass = vcat(m_s, m_pair, m_pair, third ? [m_pair] : Float64[])
        pos = hcat(
            pos_s,
            [-d_pair / 2, 0.0, 0.0],
            [d_pair / 2, 0.0, 0.0],
            third ? reshape([1.0, 0.0, 0.0], 3, 1) : zeros(3, 0),
        )
        vel = hcat(
            vel_s,
            [0.0, -v_rel / 2, 0.0],
            [0.0, v_rel / 2, 0.0],
            third ? zeros(3, 1) : zeros(3, 0),
        )
        return mksnap(t, names, mass, pos, vel)
    end

    @testset "Influence radius against the Plummer closed forms" begin
        # Plummer sphere (G = M = a = 1) with two bodies of 0.005 at the centre: the
        # radius enclosing 0.02 in stars is r = x/√(1 − x²) with x = 0.02^{1/3}; there
        # ρ = (3/4π)(1 + r²)^{−5/2} and σ² = 1/(6√(1 + r²)). The mean density inside
        # that radius is 8 % higher than the density at it.
        n_pl = 200_000
        pos_pl, vel_pl = nd.sample_plummer(n_pl, 1.0; rng = StableRNG(21))
        mass_pl = vcat(fill(1 / n_pl, n_pl), 0.005, 0.005)
        snap_pl = mksnap(
            0.0,
            1:(n_pl + 2),
            mass_pl,
            hcat(pos_pl, [-1.0e-3, 0.0, 0.0], [1.0e-3, 0.0, 0.0]),
            hcat(vel_pl, zeros(3, 2)),
        )
        r_pc, σ_kms, ρ_msun_pc3 =
            nd._imbh_influence(snap_pl, n_pl + 1, n_pl + 2, Set([n_pl + 1, n_pl + 2]))
        x = cbrt(0.02)
        r_exact = x / sqrt(1 - x^2)
        ρ_exact = 3 / (4π) * (1 + r_exact^2)^(-2.5)
        σ_exact = sqrt(1 / (6 * sqrt(1 + r_exact^2)))
        ρ_inside = 0.02 / (4π / 3 * r_exact^3)
        @test ρ_inside > 1.07 * ρ_exact
        @test r_pc ≈ r_exact rtol = 0.02
        @test ρ_msun_pc3 / M_tot ≈ ρ_exact rtol = 0.05
        @test abs(ρ_msun_pc3 / M_tot - ρ_exact) < abs(ρ_msun_pc3 / M_tot - ρ_inside)
        @test σ_kms / vs ≈ σ_exact rtol = 0.03
        # A cusp ρ ∝ r⁻² of unit mass inside r = 1 (M(r) = r): the radius enclosing 0.02 is
        # r = 0.02, where ρ = 1/(4π r²). The mean density inside it is three times that.
        rng_c = StableRNG(22)
        n_c = 200_000
        r_c = rand(rng_c, n_c)
        μ_c = 2 .* rand(rng_c, n_c) .- 1
        φ_c = 2π .* rand(rng_c, n_c)
        s_c = sqrt.(1 .- μ_c .^ 2)
        pos_c = permutedims(hcat(r_c .* s_c .* cos.(φ_c), r_c .* s_c .* sin.(φ_c), r_c .* μ_c))
        snap_c = mksnap(
            0.0,
            1:(n_c + 2),
            vcat(fill(1 / n_c, n_c), 0.005, 0.005),
            hcat(pos_c, [-1.0e-5, 0.0, 0.0], [1.0e-5, 0.0, 0.0]),
            zeros(3, n_c + 2),
        )
        r_cusp, _, ρ_cusp = nd._imbh_influence(snap_c, n_c + 1, n_c + 2, Set([n_c + 1, n_c + 2]))
        @test r_cusp ≈ 0.02 rtol = 0.02
        @test ρ_cusp / M_tot ≈ 1 / (4π * 0.02^2) rtol = 0.08
        # Too few stars on either side of the radius: the radius alone
        few = mksnap(
            0.0,
            1:5,
            [0.5, 0.4, 0.3, 0.25, 0.25],
            hcat([0.1, 0.0, 0.0], [0.0, 0.2, 0.0], [0.0, 0.0, 0.3], zeros(3), [0.01, 0.0, 0.0]),
            zeros(3, 5),
        )
        rf = nd._imbh_influence(few, 4, 5, Set([4, 5]))
        @test rf[1] > 0 && isnan(rf[2]) && isnan(rf[3])
    end

    @testset "IMBH pairs" begin
        pair_names = [N + 1, N + 2]
        rows = nd.imbh_pairs([pair_snap(t, v_pair) for t in 0.0:2.0], pair_names)
        @test length(rows) == 3
        @test all(r -> r.name1 == N + 1 && r.name2 == N + 2, rows)
        @test [r.time_myr for r in rows] == [0.0, 1.0, 2.0]
        r = rows[1]
        @test r.bound && !r.in_pair
        @test r.specific_energy_km2s2 < 0
        @test isapprox(r.separation_pc, d_pair; rtol = 1e-6)
        @test isapprox(r.semi_major_axis_au, d_pair * 1.0 * 206264.806; rtol = 1e-5)
        @test r.eccentricity < 1e-5
        M12 = 2 * Float64(Float32(m_pair)) * M_tot
        a_pc = r.semi_major_axis_au / 206264.806
        P = 2π * sqrt(a_pc^3 / (G * M12)) * (3.0856775814913673e13 / 3.15576e13)
        @test isapprox(r.period_myr, P; rtol = 1e-9)
        @test isfinite(r.t_gw_myr) && r.t_gw_myr > 0
        # Influence radius: the stars nearest the pair's centre of mass (the origin) holding 2 (M₁ + M₂)
        ps = Float64.(Float32.(pos_s))
        ms_s = Float64.(Float32.(m_s))
        mp = Float64(Float32(m_pair))
        dist = vec(sqrt.(sum(abs2, ps; dims = 1)))
        o = sortperm(dist)
        n_in = findfirst(≥(4mp), cumsum(ms_s[o]))
        @test isapprox(r.r_infl_pc, dist[o[n_in]]; rtol = 1e-6)
        @test isfinite(r.sigma_infl_kms) && isfinite(r.rho_infl_msun_pc3)
        # Twice the circular speed: unbound
        u = only(nd.imbh_pairs([pair_snap(0.0, 2v_pair)], pair_names))
        @test !u.bound && u.specific_energy_km2s2 > 0
        @test isnan(u.semi_major_axis_au) && isnan(u.eccentricity)
        @test isnan(u.period_myr) && isnan(u.t_gw_myr)
        # Three names: three pairs, sorted by the names
        rows3 = nd.imbh_pairs([pair_snap(0.0, v_pair; third = true)], [N + 3, N + 1, N + 2])
        @test length(rows3) == 3
        @test [(q.name1, q.name2) for q in rows3] == [(N + 1, N + 2), (N + 1, N + 3), (N + 2, N + 3)]
        @test rows3[1].r_infl_pc == r.r_infl_pc               # the third IMBH is no star
        @test isempty(nd.imbh_pairs([pair_snap(0.0, v_pair)], [N + 1]))
        @test isempty(nd.imbh_pairs([snaps[1]], pair_names))   # N + 2 absent
        # The two IMBHs as the components of the first KS pair
        ks = mksnap(
            0.0,
            vcat(N + 1, N + 2, 1:N),
            vcat(m_pair, m_pair, m_s),
            hcat([-d_pair / 2, 0.0, 0.0], [d_pair / 2, 0.0, 0.0], pos_s),
            hcat([0.0, -v_pair / 2, 0.0], [0.0, v_pair / 2, 0.0], vel_s);
            npairs = 1,
        )
        @test only(nd.imbh_pairs([ks], pair_names)).in_pair
        s = nd.imbh_pair_summary(rows)
        @test s.n_snapshots == 3
        @test s.fraction_bound == 1
        @test s.t_first_bound_myr == 0.0 && s.t_last_bound_myr == 2.0
        @test isapprox(s.a_min_au, d_pair * 206264.806; rtol = 1e-5)
        @test s.e_at_a_min < 1e-5
        @test_throws ArgumentError nd.imbh_pair_summary(rows3)
        s0 = nd.imbh_pair_summary(nd.IMBHPair[])
        @test s0.n_snapshots == 0 && isnan(s0.t_first_bound_myr) && isnan(s0.a_min_au)
    end

    @testset "IMBH pair hardening" begin
        # 1/a = 10⁻³ + 5×10⁻⁴ t [au⁻¹], e = 0.3 + 0.1 ln(1/a)
        function hrow(t; bound = true, name2 = N + 2)
            inv_a = 1.0e-3 + 5.0e-4 * t
            return nd.IMBHPair(;
                time_myr = t,
                name1 = N + 1,
                name2 = name2,
                separation_pc = 1.0e-3,
                specific_energy_km2s2 = bound ? -1.0 : 1.0,
                bound = bound,
                semi_major_axis_au = bound ? 1 / inv_a : NaN,
                eccentricity = bound ? 0.3 + 0.1 * log(inv_a) : NaN,
                period_myr = NaN,
                t_gw_myr = NaN,
                in_pair = false,
                sigma_infl_kms = 3.0,
                rho_infl_msun_pc3 = 2.0e3,
            )
        end
        rows = [hrow(t) for t in 0.0:1.0:20.0]
        h = only(nd.imbh_pair_hardening(rows))
        @test h.name1 == N + 1 && h.name2 == N + 2
        @test h.n == 21
        @test h.t_start_myr == 0.0 && h.t_end_myr == 20.0
        @test isapprox(h.a_mean_au, sum(r -> r.semi_major_axis_au, rows) / 21; rtol = 1e-12)
        @test isapprox(h.s_au_per_myr, 5.0e-4; rtol = 1e-9)
        @test isapprox(h.s_err_au_per_myr, 0.0; atol = 1e-12)
        @test isapprox(h.k_de_dlninva, 0.1; rtol = 1e-9)
        @test h.sigma_infl_kms == 3.0 && h.rho_infl_msun_pc3 == 2.0e3
        @test isapprox(
            h.h_dimensionless,
            nd.hardening_rate_dimensionless(h.s_au_per_myr, 3.0, 2.0e3);
            rtol = 1e-12,
        )
        hw = nd.imbh_pair_hardening(rows; window_myr = 7)
        @test length(hw) == 3
        @test [q.t_start_myr for q in hw] == [0.0, 7.0, 14.0]
        @test [q.t_end_myr for q in hw] == [7.0, 14.0, 20.0]
        @test [q.n for q in hw] == [7, 7, 7]
        @test all(q -> isapprox(q.s_au_per_myr, 5.0e-4; rtol = 1e-9), hw)
        # Unbound rows are ignored
        with_unbound =
            vcat(rows[1:5], [hrow(4.5; bound = false), hrow(10.5; bound = false)], rows[6:end])
        hu = only(nd.imbh_pair_hardening(with_unbound))
        @test hu.n == 21
        @test hu.s_au_per_myr == h.s_au_per_myr
        @test_throws ArgumentError nd.imbh_pair_hardening(vcat(rows, [hrow(0.0; name2 = N + 3)]))
        @test isempty(nd.imbh_pair_hardening(vcat(rows[1:2], [hrow(3.0; bound = false)])))
        @test isempty(nd.imbh_pair_hardening(nd.IMBHPair[]))
        @test isapprox(nd.hardening_rate_dimensionless(1.0e-3, 10.0, 1.0e4), 46.89; rtol = 1e-3)
        @test_throws ArgumentError nd.hardening_rate_dimensionless(1.0e-3, 0.0, 1.0e4)
    end

    @testset "Events" begin
        imbh = 5001
        coll(t, n1, n2, k2) = nd.CollisionRecord(;
            time_nb = t,
            name1 = n1,
            name2 = n2,
            kstar1 = 14,
            kstar2 = k2,
            kstar_product = 14,
            mass1_msun = 1000.0,
            mass2_msun = 0.5,
            mass_product_msun = 1000.2,
            mass_lost_msun = 0.3,
            radius1_rsun = 0.0,
            radius2_rsun = 0.5,
            distance_over_core_radius = 0.1,
            separation_rsun = 1.0,
            eccentricity = 0.9,
            period_d = 1.0,
        )
        coal = nd.CoalescenceRecord(;
            channel = :binary,
            iqcoll = 0,
            time_nb = 3.0,
            name1 = 60,
            name2 = imbh,
            kstar1 = 13,
            kstar2 = 14,
            kstar_product = 14,
            mass1_bse_msun = 1.4,
            mass2_bse_msun = 1000.0,
            separation_nb = 1e-8,
            eccentricity = 0.0,
            semi_major_axis_nb = 1e-8,
            binding_energy_nb = -1.0,
            tidal_potential_correction_nb = 0.0,
            period_d = 1e-4,
            mass1_msun = 1.4,
            mass2_msun = 1000.0,
            mass_product_msun = 1001.3,
            mass_lost_msun = 0.1,
            radius_survivor_rsun = 1e-5,
            collision_distance_rsun = 1e-4,
            velocity_infinity_kms = 0.0,
            distance_density_centre_nb = 0.1,
            speed_nb = 1.0,
        )
        recoil = nd.GWEvent(;
            line = 1,
            interval = 1,
            time_nb = 4.0,
            kind = :gw_recoil,
            time_myr = 8.0,
            name1 = imbh,
            name2 = 77,
            kstar1 = 14,
            kstar2 = 14,
            m1_msun = 1000.0,
            m2_msun = 10.0,
        )
        other_gw =
            nd.GWEvent(; line = 2, interval = 1, time_nb = 4.5, kind = :gw_ksint, name1 = imbh)
        escape = nd.EscaperRecord(10.0, 1001.3, 1.0, 50.0, 14, imbh, 0.0, 0.0)
        collisions = [coll(2.0, imbh, 43, 13), coll(1.0, imbh, 42, 1), coll(0.5, 3, 4, 1)]
        kw = (
            collisions = collisions,
            coalescences = [coal],
            escapers = [escape],
            gw_events = [recoil, other_gw],
        )
        ev = nd.imbh_events(imbh; kw..., tstar_myr = 2.0)
        @test length(ev) == 5
        @test [r.kind for r in ev] == [:tde, :collision, :coalescence, :recoil, :escape]
        @test [r.time_myr for r in ev] == [2.0, 4.0, 6.0, 8.0, 10.0]
        @test ev[1].partner_name == 42 && ev[1].partner_kstar == 1 && ev[1].partner_mass_msun == 0.5
        @test ev[2].partner_name == 43 && ev[2].partner_kstar == 13
        @test ev[3].partner_name == 60 &&
              ev[3].partner_kstar == 13 &&
              ev[3].partner_mass_msun == 1.4
        @test ev[4].partner_name == 77 && ev[4].partner_mass_msun == 10.0
        @test ev[5].partner_name == 0 && ev[5].partner_kstar == nd.KSTAR_ABSENT
        @test isnan(ev[5].partner_mass_msun)
        # Without T* the N-body-timed records have no time and sort last
        ev_nan = nd.imbh_events(imbh; kw...)
        @test [r.kind for r in ev_nan][1:2] == [:recoil, :escape]
        @test count(r -> isnan(r.time_myr), ev_nan) == 3
        @test isempty(nd.imbh_events(imbh))
    end

    @testset "IC record lookup" begin
        mktempdir() do dir
            path = joinpath(dir, "merger_ic.toml")
            @test nd._imbh_name(path) == 0
            write(path, "[meta]\nnbin0 = 0\n")
            @test nd._imbh_name(path) == 0
            write(path, "[meta]\nnbin0 = 0\n\n[imbh]\nname = 3001\nmass_msun = 1000.0\n")
            @test nd._imbh_name(path) == 3001
            # Names of several IMBHs from the run record
            names_path = joinpath(dir, "names.toml")
            write(names_path, "[imbh]\nname = 5\nnames = [5, 9]\n")
            @test nd._imbh_names(names_path) == [5, 9]
            @test nd._imbh_name(names_path) == 5
            write(names_path, "[imbh]\nname = 5\n")
            @test nd._imbh_names(names_path) == [5]
            write(names_path, "[meta]\nnbin0 = 0\n")
            @test nd._imbh_names(names_path) == Int[]
            @test nd._imbh_names(joinpath(dir, "absent.toml")) == Int[]
        end
    end

    @testset "Writers" begin
        mktempdir() do dir
            traj = nd.imbh_trajectory(snaps, bh)
            wand = nd.imbh_wandering(traj)
            comp = nd.imbh_companions(snaps, bh)
            ev = nd.imbh_events(
                bh;
                escapers = [nd.EscaperRecord(3.0, 1000.0, 1.0, 50.0, 14, bh, 0.0, 0.0)],
            )
            files = [
                (
                    nd.write_imbh_trajectory(joinpath(dir, "imbh_trajectory.csv"), traj; name = bh),
                    "time_nb,",
                    2,
                ),
                (
                    nd.write_imbh_wandering(joinpath(dir, "imbh_wandering.csv"), wand; name = bh),
                    "frame,t_start_myr,",
                    1,
                ),
                (
                    nd.write_imbh_companions(joinpath(dir, "imbh_companions.csv"), comp; name = bh),
                    "time_myr,",
                    2,
                ),
                (nd.write_imbh_events(joinpath(dir, "imbh_events.csv"), ev; name = bh), "kind,", 1),
            ]
            for (path, head, n_rows) in files
                @test isfile(path)
                lines = readlines(path)
                @test startswith(lines[1], "# imbh_name=$bh")
                @test startswith(lines[2], "imbh_name," * head)
                @test length(lines) == 2 + n_rows
                @test length(split(lines[3], ",")) == length(split(lines[2], ","))
                @test first(split(lines[3], ",")) == string(bh)
            end
            nd.write_imbh_events(joinpath(dir, "imbh_events.csv"), ev; name = bh)
            @test isfile(joinpath(dir, "imbh_events#1.csv"))
            # Two IMBHs in one product: the name column separates the series
            two = nd.write_imbh_trajectory(
                joinpath(dir, "imbh_trajectory_two.csv"),
                [(bh, traj), (bh + 1, traj)],
            )
            lt = readlines(two)
            @test startswith(lt[1], "# imbh_name=$bh;$(bh + 1) n_states=4")
            @test startswith(lt[2], "imbh_name,time_nb,")
            @test length(lt) == 2 + 4
            @test [first(split(l, ",")) for l in lt[3:end]] == string.([bh, bh, bh + 1, bh + 1])
            le = readlines(
                nd.write_imbh_events(
                    joinpath(dir, "imbh_events_two.csv"),
                    [(bh, ev), (bh + 1, ev)],
                ),
            )
            @test startswith(le[1], "# imbh_name=$bh;$(bh + 1) n_events=2")
            @test length(le) == 2 + 2
            # Pair states
            prow = nd.imbh_pairs([pair_snap(t, v_pair) for t in 0.0:1.0], [N + 1, N + 2])
            lp = readlines(
                nd.write_imbh_pairs(joinpath(dir, "imbh_pairs.csv"), prow; names = [N + 1, N + 2]),
            )
            @test lp[1] == "# imbh_name=$(N + 1);$(N + 2) n_pairs=1 n_rows=2"
            @test lp[2] == join(string.(fieldnames(nd.IMBHPair)), ",")
            @test length(lp) == 2 + 2
            cells = split(lp[3], ",")
            @test length(cells) == fieldcount(nd.IMBHPair)
            @test cells[2:3] == [string(N + 1), string(N + 2)]
            @test cells[6] == "true"
            lp_default =
                readlines(nd.write_imbh_pairs(joinpath(dir, "imbh_pairs_default.csv"), prow))
            @test lp_default[1] == lp[1]
            # Hardening rows: four snapshots of the same circular pair, 1/a constant
            hrows = nd.imbh_pair_hardening(
                nd.imbh_pairs([pair_snap(t, v_pair) for t in 0.0:3.0], [N + 1, N + 2]),
            )
            lh = readlines(
                nd.write_imbh_pair_hardening(
                    joinpath(dir, "imbh_pair_hardening.csv"),
                    hrows;
                    names = [N + 1, N + 2],
                ),
            )
            @test lh[1] == "# imbh_name=$(N + 1);$(N + 2) n_pairs=1 n_rows=1"
            @test lh[2] ==
                  "name1,name2,t_start_myr,t_end_myr,n,a_mean_au,s_au_per_myr," *
                  "s_err_au_per_myr,k_de_dlninva,sigma_infl_kms,rho_infl_msun_pc3,h_dimensionless"
            @test length(lh) == 3
            hc = split(lh[3], ",")
            @test length(hc) == 12
            @test hc[1:2] == [string(N + 1), string(N + 2)]
            @test hc[5] == "4"
            @test hc[9] == ""   # K undefined for a constant 1/a
            @test parse(Float64, hc[10]) > 0 && parse(Float64, hc[11]) > 0
            @test parse(Float64, hc[12]) == 0   # no hardening
        end
    end
end

@testset "TDE events at the static black hole" begin
    nd = Nbody6Dynamics
    mktempdir() do dir
        path = joinpath(dir, "out")
        write(
            path,
            """
             ADJUST:  TIME    1.00000E-02  T[Myr]   0.100E+00
             TDE PARTIAL T[NB] NAME K* M[M*] R*[R*] Q[PC] RT[PC] BETA E[NB] DM[M*] 8.2855224609E-03         1   0  9.99975E-01  0.00000E+00  1.00007E-02  1.00000E-02  9.999E-01 -5.34077E-03  8.08630E-02
             TDE        T[NB] NAME K* M[M*] R*[R*] Q[PC] RT[PC] BETA E[NB] MBH[M*] 4.1399511229E-02       142   1  9.99975E-03  1.20000E+00  3.31501E-06  1.00000E-05  3.017E+00 -7.39236E+00  1.00000E+04
             TDE PLUNGE T[NB] NAME K* M[M*] R*[R*] Q[PC] RT[PC] BETA E[NB] MBH[M*] 6.7252578025E-02       140  13  1.40000E+00  1.00000E-05  4.36891E-10  1.00000E-11  2.289E-02 -5.57977E+00  1.00000E+04
             TDE        T[NB] NAME K* M[M*] R*[R*] Q[PC] RT[PC] BETA E[NB] MBH[M*] ****************       141   1  1.0E+00
            """,
        )
        ev = @test_logs (:warn, r"1 TDE lines") nd.read_tde_events(path; tstar_myr = 2.0)
        @test [e.kind for e in ev] == [:partial, :full, :plunge]
        p, f, g = ev
        @test p.name == 1 &&
              p.kstar == 0 &&
              p.time_nb ≈ 8.2855224609e-3 &&
              p.time_myr ≈ 2 * p.time_nb
        @test p.dm_msun ≈ 8.0863e-2 && isnan(p.mbh_msun) && p.beta ≈ 0.9999
        @test f.name == 142 && f.kstar == 1 && f.radius_rsun ≈ 1.2 && f.q_pc ≈ 3.31501e-6
        @test f.r_t_pc ≈ 1.0e-5 &&
              f.e_nb ≈ -7.39236 &&
              f.dm_msun == f.mass_msun &&
              f.mbh_msun ≈ 1.0e4
        @test g.kstar == 13 && g.dm_msun ≈ 1.4
        s = nd.tde_summary(ev)
        @test (s.n_full, s.n_partial, s.n_plunge) == (1, 1, 1)
        @test s.dm_msun ≈ 8.0863e-2 + 9.99975e-3 + 1.4
        @test s.rate_per_myr ≈ 2 / (2 * (6.7252578025e-2 - 8.2855224609e-3))
        @test isnan(nd.tde_summary(ev[1:1]).rate_per_myr)
        @test_throws ErrorException nd.read_tde_events(joinpath(dir, "absent"))
        csv = joinpath(dir, "tde_events.csv")
        nd.write_tde_events(csv, ev)
        lines = readlines(csv)
        @test lines[1] == "# n_full=1 n_partial=1 n_plunge=1 dm_msun=$(s.dm_msun)"
        @test split(lines[2], ',') == string.(collect(fieldnames(nd.TDEEvent)))
        @test length(lines) == 5
        @test split(lines[3], ',')[1] == "partial" && split(lines[3], ',')[end] == ""
        rates = nd.tde_rate_series(ev; bin_myr = 0.05)
        @test length(rates) == 3
        @test [(r.n_partial, r.n_full, r.n_plunge) for r in rates] == [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        @test all(r -> r.rate_per_myr ≈ 20.0, rates) && rates[3].dm_msun ≈ 1.4
        @test length(nd.tde_rate_series(ev; bin_myr = 0.05, t_end_myr = 1.0)) == 20
        @test_throws ArgumentError nd.tde_rate_series(ev; bin_myr = 0.0)
        @test_throws ArgumentError nd.tde_rate_series(nd.read_tde_events(path); bin_myr = 1.0)
        nd.write_tde_events(csv, ev[2:2])
        @test isfile(joinpath(dir, "tde_events#1.csv")) && length(readlines(csv)) == 3
    end
end
