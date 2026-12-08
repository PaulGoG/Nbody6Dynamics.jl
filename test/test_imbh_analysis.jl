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
        # Effective mass of the stage over the stars inside the core radius (equal masses)
        @test isapprox(nd._imbh_core_effective_mass(snaps, bh, traj), 0.99 / N * M_tot; rtol = 1e-5)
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
        @test nd._imbh_companion_type([(1004.06, Dict(7 => 1))], 7, 1004.0625) == (1, 0.0)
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
    end

    @testset "Departure of the IMBH" begin
        # A hundred stars of equal mass at rest on three shells about the origin, in pairs of opposite
        # directions: 40 at 0.5 pc, 20 at 1 pc, 40 at 2 pc. Density centre and mean velocity are zero,
        # half of the mass is reached on the middle shell (r_h = 1 pc); the first 60 stars alone, the
        # two inner shells, have r_h = 0.5 pc
        rng_d = StableRNG(14)
        function shell(n, r)
            x = zeros(3, n)
            for q in 1:2:n
                u = randn(rng_d, 3)
                u ./= sqrt(sum(abs2, u))
                x[:, q] .= r .* u
                x[:, q + 1] .= -r .* u
            end
            return x
        end
        n_d = 100
        m_d = 0.5 / n_d                                  # the stars hold half of the mass unit
        pos_d = hcat(shell(40, 0.5), shell(20, 1.0), shell(40, 2.0))
        vel_d = zeros(3, n_d)
        m_bh = 0.01
        star = n_d + 1                                   # body name of the IMBH
        # the stars, then the given bodies (name, mass, position, velocity)
        cloud(t, bodies...) = mksnap(
            t,
            vcat(1:n_d, [b[1] for b in bodies]),
            vcat(fill(m_d, n_d), [b[2] for b in bodies]),
            hcat(pos_d, [b[3] for b in bodies]...),
            hcat(vel_d, [b[4] for b in bodies]...),
        )
        # the IMBH at distance d [pc] on the x axis with speed v [N-body units] along y
        at(t, d, v) = cloud(t, (star, m_bh, [d, 0.0, 0.0], [0.0, v, 0.0]))
        path(ds, v) = [at(Float64(k), d, v) for (k, d) in enumerate(ds)]
        # The density centre as the centre of mass of the reference stars, which is the origin by
        # construction: with stop_fraction = 1 the shrinking sphere keeps every star (it sheds stars
        # by number, which would cut a shell of equal radii at an arbitrary place)
        departure(args...; kwargs...) = nd.imbh_departure(args...; stop_fraction = 1.0, kwargs...)
        # escape speed of the relative orbit of two point masses, in N-body units (G = 1)
        v_esc(m_cluster, m_body, d) = sqrt(2 * (m_cluster + m_body) / d)
        v30 = v_esc(0.5, m_bh, 30.0)
        gone = departure(path([3.0, 12.0, 15.0, 30.0], 1.5 * v30), star)
        @test gone.present_at_end && gone.t_final_myr == 4.0 && gone.reference === :all
        @test gone.external_field === :none && gone.factor == 10.0
        @test isapprox(gone.stellar_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        @test isapprox(gone.body_mass_msun, m_bh * M_tot; rtol = 1e-6) && gone.n_body_members == 0
        @test gone.other_imbh_mass_msun == 0.0
        @test gone.beyond && gone.unbound && gone.departed && gone.t_beyond_myr == 2.0
        @test isapprox(gone.r_final_pc, 30.0; rtol = 1e-6)
        @test isapprox(gone.r_final_over_rh, 30.0; rtol = 1e-6)
        @test isapprox(gone.v_final_kms, 1.5 * v30 * vs; rtol = 1e-6)
        @test isapprox(gone.v_escape_kms, v30 * vs; rtol = 1e-6)
        # beyond the radius but below the escape speed: an excursion, not a departure
        out = departure(path([3.0, 12.0, 15.0, 30.0], 0.9 * v30), star)
        @test out.beyond && !out.unbound && !out.departed
        # the stretch that reaches to the end counts, not an earlier one that was left again
        @test departure(path([12.0, 3.0, 15.0, 30.0], 1.5 * v30), star).t_beyond_myr == 3.0
        # inside the radius at the end, at any speed
        inside = departure(path([12.0, 15.0, 5.0], 9.0), star)
        @test !inside.beyond && !inside.departed && isnan(inside.t_beyond_myr) && inside.unbound
        # another radius; the class of the external field is passed through
        far = departure(
            path([3.0, 12.0, 15.0, 30.0], 1.5 * v30),
            star;
            factor = 20.0,
            external_field = :linearised,
        )
        @test far.t_beyond_myr == 4.0 && far.factor == 20.0 && far.external_field === :linearised

        # The IMBH with what is bound to it is one body. A companion of a tenth of its mass on a circular
        # orbit of 10⁻³ pc, the centre of mass of the two at rest at 40 pc: the IMBH alone moves at the
        # reflex speed, which is above the escape speed of the pair from the stars
        m_c = 0.1 * m_bh
        sep = 1.0e-3
        v_rel = sqrt((m_bh + m_c) / sep)
        reflex = v_rel * m_c / (m_bh + m_c)
        @test reflex > 1.5 * v_esc(0.5, m_bh + m_c, 40.0)
        x_bh = 40.0 - sep * m_c / (m_bh + m_c)
        pair_snap(v_companion) = cloud(
            1.0,
            (star, m_bh, [x_bh, 0.0, 0.0], [0.0, reflex, 0.0]),
            (star + 1, m_c, [x_bh + sep, 0.0, 0.0], [0.0, v_companion, 0.0]),
        )
        pair = departure([pair_snap(reflex - v_rel)], star)
        @test pair.n_body_members == 1 &&
              isapprox(pair.body_mass_msun, (m_bh + m_c) * M_tot; rtol = 1e-6)
        @test pair.beyond && !pair.unbound && !pair.departed
        @test pair.v_final_kms < 1.0e-4 * vs && isapprox(pair.r_final_pc, 40.0; rtol = 1e-6)
        @test isapprox(pair.v_escape_kms, v_esc(0.5, m_bh + m_c, 40.0) * vs; rtol = 1e-6)
        @test isapprox(pair.stellar_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        # the same neighbour passing at three times the circular speed is not bound to the IMBH: the
        # IMBH is the body, the neighbour counts among the stars
        passing = departure([pair_snap(reflex - 3 * v_rel)], star)
        @test passing.n_body_members == 0 && passing.unbound
        @test isapprox(passing.stellar_mass_msun, (0.5 + m_c) * M_tot; rtol = 1e-6)

        # Two bodies bound to the IMBH: a light star close in, which is the most bound by specific
        # energy, and a heavier one farther out, which sets the reflex speed. All three are the body;
        # their barycentre is at rest at 40 pc
        let masses = [m_bh, 1.0e-4 * m_bh, 0.1 * m_bh]
            x = hcat(zeros(3), [2.0e-4, 0.0, 0.0], [0.0, 1.0e-3, 0.0])
            u = hcat(
                zeros(3),
                [0.0, sqrt((masses[1] + masses[2]) / 2.0e-4), 0.0],
                [-sqrt((masses[1] + masses[3]) / 1.0e-3), 0.0, 0.0],
            )
            x .-= (x * masses) ./ sum(masses)
            u .-= (u * masses) ./ sum(masses)
            x .+= [40.0, 0.0, 0.0]
            @test sqrt(sum(abs2, u[:, 1])) > 1.2 * v_esc(0.5, sum(masses), 40.0)
            triple = departure(
                [cloud(1.0, ((star + q - 1, masses[q], x[:, q], u[:, q]) for q in 1:3)...)],
                star,
            )
            @test triple.n_body_members == 2 && triple.beyond && !triple.unbound && !triple.departed
            @test triple.v_final_kms < 1.0e-4 * vs
            @test isapprox(triple.body_mass_msun, sum(masses) * M_tot; rtol = 1e-6)
        end

        # A second IMBH as massive as the stars, named among the IMBHs of the run. At rest at the centre
        # it belongs to the cluster: it does not move the centre or the half-mass radius, and its mass
        # counts in the escape speed, so a body that would escape from the stars alone is bound
        second(x) = (star + 5, 0.5, x, [0.0, 0.0, 0.0])
        v_two = 1.2 * v30
        @test 0.5 * v_two^2 - (0.5 + 0.5 + m_bh) / 30.0 < 0 < 0.5 * v_two^2 - (0.5 + m_bh) / 30.0
        central =
            [cloud(1.0, (star, m_bh, [30.0, 0.0, 0.0], [0.0, v_two, 0.0]), second([0.0, 0.0, 0.0]))]
        named = departure(central, star; imbh_names = [star, star + 5])
        @test isapprox(named.r_final_over_rh, 30.0; rtol = 1e-6)
        @test isapprox(named.stellar_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        @test isapprox(named.other_imbh_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        @test isapprox(named.v_escape_kms, v_esc(1.0, m_bh, 30.0) * vs; rtol = 1e-6)
        @test named.beyond && !named.unbound && !named.departed
        # Far outside the body it is not part of the cluster the body could leave
        outer = [
            cloud(
                1.0,
                (star, m_bh, [30.0, 0.0, 0.0], [0.0, v_two, 0.0]),
                second([0.0, 500.0, 0.0]),
            ),
        ]
        apart = departure(outer, star; imbh_names = [star, star + 5])
        @test apart.other_imbh_mass_msun == 0.0 && apart.unbound && apart.departed
        @test isapprox(apart.r_final_over_rh, 30.0; rtol = 1e-6)
        @test isapprox(apart.v_escape_kms, v30 * vs; rtol = 1e-6)
        # Unnamed, it is half of the mass of "the stars", and the half-mass radius reaches out to it
        unnamed = departure(outer, star)
        @test isapprox(unnamed.stellar_mass_msun, 1.0 * M_tot; rtol = 1e-6)
        @test unnamed.r_final_over_rh < 0.6 * apart.r_final_over_rh

        # Bound sets: the two inner shells bound, the outer shell kept by the engine but unbound
        bset(stars; status = :converged) =
            nd.BoundSet(collect(stars), Int[], 1, status, (0.0, 0.0, 0.0), 0.0, 0.0, Int[])
        series = path([3.0, 12.0, 30.0], 1.5 * v30)
        inner = departure(series, star; bound_sets = [bset(1:60) for _ in series])
        @test inner.reference === :bound &&
              isapprox(inner.stellar_mass_msun, 0.3 * M_tot; rtol = 1e-6)
        @test isapprox(inner.r_final_over_rh, 60.0; rtol = 1e-6)
        @test isapprox(inner.v_escape_kms, v_esc(0.3, m_bh, 30.0) * vs; rtol = 1e-6)
        @test inner.t_beyond_myr == 2.0    # 12 pc is beyond ten times 0.5 pc as well; 3 pc is not
        # the IMBH is left out of the reference stars when the bound set holds it
        with_bh = departure(series, star; bound_sets = [bset(vcat(1:60, n_d + 1)) for _ in series])
        @test with_bh.stellar_mass_msun == inner.stellar_mass_msun
        # another IMBH counts in the escape speed when it is a member of the bound set, wherever it is,
        # and not when the bound set does not hold it
        member = departure(
            outer,
            star;
            imbh_names = [star, star + 5],
            bound_sets = [bset(vcat(1:60, n_d + 2))],
        )
        @test isapprox(member.other_imbh_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        stranger = departure(outer, star; imbh_names = [star, star + 5], bound_sets = [bset(1:60)])
        @test stranger.other_imbh_mass_msun == 0.0
        # no cluster to leave: an empty bound set, and one the finder ended as dissolved with a few
        # stars left in it
        for sets in
            ([bset(Int[]) for _ in series], [bset(1:3; status = :dissolved) for _ in series])
            dissolved = departure(series, star; bound_sets = sets)
            @test dissolved.reference === :none &&
                  dissolved.present_at_end &&
                  dissolved.t_final_myr == 3.0
            @test !dissolved.beyond &&
                  !dissolved.unbound &&
                  !dissolved.departed &&
                  isnan(dissolved.r_final_pc)
        end
        # a snapshot without a cluster ends the stretch that is counted back from the end
        gap = departure(
            series,
            star;
            bound_sets = [bset(1:60), bset(1:3; status = :dissolved), bset(1:60)],
        )
        @test gap.beyond && gap.t_beyond_myr == 3.0

        # The IMBH absent from the last snapshot: the state is that of its last one
        stars_only = mksnap(5.0, 1:n_d, fill(m_d, n_d), pos_d, vel_d)
        left = departure(vcat(path([3.0, 30.0], 1.5 * v30), [stars_only]), star)
        @test !left.present_at_end && left.t_final_myr == 2.0 && left.departed
        never = departure([stars_only], star)
        @test !never.present_at_end && never.reference === :none && isnan(never.t_final_myr)
        @test !never.beyond && !never.unbound && !never.departed && isnan(never.v_escape_kms)
        @test keys(never) == nd._IMBH_DEPARTURE_FIELDS && keys(gone) == nd._IMBH_DEPARTURE_FIELDS
        @test_throws ArgumentError departure(series, star; factor = -1.0)
        @test_throws ArgumentError departure(series, star; bound_sets = [bset(1:60)])

        # the summary file: one row per IMBH, the companion summary and the departure
        summary = nd.imbh_companion_summary(nd.IMBHCompanion[])
        row = merge((imbh_name = 777,), summary, gone)
        file = joinpath(mktempdir(), "imbh_summary.csv")
        @test nd.write_imbh_summary(file, [row]) == file
        lines = filter(l -> !startswith(l, '#'), readlines(file))
        @test length(lines) == 2
        header = split(lines[1], ',')
        @test first(header) == "imbh_name" && last(header) == "departed"
        cells = split(lines[2], ',')
        cell(name) = cells[findfirst(==(name), header)]
        @test length(cells) == length(header) && cells[1] == "777"
        @test parse(Float64, cell("t_beyond_myr")) == 2.0 && cell("reference") == "all"
        @test cell("external_field") == "none" && cell("n_body_members") == "0"
        @test cell("present_at_end") == "true" && parse(Float64, cell("t_final_myr")) == 4.0
        @test parse(Float64, cell("factor")) == 10.0 && cell("fraction_typed") == ""
        @test_throws ArgumentError nd.write_imbh_summary(file, [(imbh_name = 1, departed = true)])
    end

    @testset "IMBH stage of the pipeline" begin
        # A run directory with three snapshots: a hundred stars at rest on three shells (r_h = 1 pc,
        # half of the mass unit), twenty stars that left at high speed and that the engine has kept,
        # an IMBH of 0.05 at rest at the centre, and an IMBH of 0.01 at 3, 12 and 30 pc with 1.5 times
        # the escape speed from the stars alone. The bound sets of the integrals stage hold the shells
        # and the central IMBH; the stage has to pass them, the IMBH names of the run, the centre keys
        # and the radius factor to the departure
        rng_p = StableRNG(21)
        function shell_p(n, r)
            x = zeros(3, n)
            for q in 1:2:n
                u = randn(rng_p, 3)
                u ./= sqrt(sum(abs2, u))
                x[:, q] .= r .* u
                x[:, q + 1] .= -r .* u
            end
            return x
        end
        n_p = 100
        m_p = 0.5 / n_p
        shells = hcat(shell_p(40, 0.5), shell_p(20, 1.0), shell_p(40, 2.0))
        gone_dir = shell_p(20, 1.0)
        v30 = sqrt(2 * (0.5 + 0.01) / 30.0)
        function write_snapshot(path, t, d)
            mass = vcat(fill(m_p, n_p), fill(m_p, 20), 0.01, 0.05)
            pos = hcat(shells, (50.0 + 5.0 * t) .* gone_dir, [d, 0.0, 0.0], [0.0, 0.0, 0.0])
            vel = hcat(zeros(3, n_p), 5.0 .* gone_dir, [0.0, 1.5 * v30, 0.0], [0.0, 0.0, 0.0])
            names = vcat(1:(n_p + 20), 201, 202)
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
                        Int32(names[q]),
                    )
                    _write_fortran_record(io, take!(buf))
                end
            end
        end
        run_dir = mktempdir()
        sim = joinpath(run_dir, "output")
        mkpath(sim)
        for (k, d) in enumerate((3.0, 12.0, 30.0))
            write_snapshot(joinpath(sim, "conf.3_$(k).00000"), Float32(k), d)
        end
        write(joinpath(sim, "merger_ic.toml"), "[imbh]\nnames = [201, 202]\n")
        stage(; kwargs...) = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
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
                        centre_stop_fraction = 1.0,
                        kwargs...,
                    ),
                    VisualizationConfig(; enabled = false),
                    MergerPipelineConfig(),
                );
                run_dir,
            )[:imbh]
        end
        imbh = stage()
        @test imbh.names == [201, 202]
        thrown, central = imbh.bodies[1].departure, imbh.bodies[2].departure
        @test imbh.bodies[1].name == 201 && imbh.bodies[2].name == 202
        # the bound sets were passed: the stars that left do not count, in mass or in the half-mass radius
        @test thrown.reference === :bound && thrown.external_field === :none
        @test isapprox(thrown.stellar_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        @test isapprox(thrown.r_final_pc, 30.0; rtol = 1e-6)
        @test isapprox(thrown.r_final_over_rh, 30.0; rtol = 1e-6)
        # the names were passed: the central IMBH is no star, and it counts in the escape speed
        @test isapprox(thrown.other_imbh_mass_msun, 0.05 * M_tot; rtol = 1e-6)
        @test isapprox(thrown.v_escape_kms, sqrt(2 * (0.5 + 0.05 + 0.01) / 30.0) * vs; rtol = 1e-6)
        @test isapprox(thrown.v_final_kms, 1.5 * v30 * vs; rtol = 1e-6)
        @test thrown.present_at_end && thrown.t_final_myr == 3.0 && thrown.factor == 10.0
        @test thrown.beyond && thrown.unbound && thrown.departed && thrown.t_beyond_myr == 2.0
        @test !central.beyond && !central.departed && central.reference === :bound
        @test isapprox(central.stellar_mass_msun, 0.5 * M_tot; rtol = 1e-6)
        # the radius factor is the configuration key
        wide = stage(; imbh_departure_factor = 40.0).bodies[1].departure
        @test wide.factor == 40.0 && !wide.beyond && !wide.departed && wide.unbound
        # without the integrals stage every other body is a star, and the row says so
        every = stage(; snapshot_integrals = false).bodies[1].departure
        @test every.reference === :all
        @test isapprox(every.stellar_mass_msun, (0.5 + 20 * m_p) * M_tot; rtol = 1e-6)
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
