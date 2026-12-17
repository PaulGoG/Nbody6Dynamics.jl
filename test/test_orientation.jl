# Included by runtests.jl inside its top-level test set.
#
# Orientations against the spin axis of the bound set: the statistic against its stated errors on isotropic
# samples and on planted patterns; escape directions and the sense of rotation of escapers on a ring of
# stars that rotates about +y; orbit normals of bound pairs built with a known normal, their uncertainty
# from the single-precision positions of a snapshot, the selection by stellar type; the writers.

using StableRNGs: StableRNG
using LinearAlgebra: norm
# sample mean and standard deviation (Statistics is no test dependency)
orientation_test_mean(v) = sum(v) / length(v)
orientation_test_std(v) = sqrt(sum(abs2, v .- orientation_test_mean(v)) / (length(v) - 1))

@testset "Orientations against the cluster spin" begin
    nd = Nbody6Dynamics

    @testset "Orientation statistic" begin
        s = orientation_statistics([1.0, -1.0, 0.0, NaN])
        @test s.n == 3 && s.mean_cos == 0.0 && s.mean_p2 ≈ 0.5
        @test s.se_cos ≈ 1 / 3 && s.se_p2 ≈ 1 / sqrt(15)
        @test s.z_cos == 0.0 && s.z_p2 ≈ 0.5 * sqrt(15)
        none = orientation_statistics(Float64[])
        @test none.n == 0 && isnan(none.mean_cos) && isnan(none.se_p2) && isnan(none.z_p2)
        @test isnan(none.p_cos) && isnan(none.se_sample_cos)
        # Probabilities against exact values. Sum of two uniform variates on [−1, 1]: P(|c₁ + c₂| ≥ x) =
        # (2 − x)²/4. One direction: P(|c| ≥ x) = 1 − x, and P₂ ≤ −0.4 or ≥ 0.4 for |c| ≤ √(0.2/3) or
        # |c| ≥ √(0.6). 10⁵ draws know a probability p to √(p/10⁵)
        two = orientation_statistics([-0.95, -0.95])
        @test isapprox(two.p_cos, 0.1^2 / 4; atol = 4 * sqrt(0.0025 / 1e5))
        @test two.z_cos ≈ -0.95 * sqrt(6) && two.se_sample_cos == 0.0
        @test isapprox(orientation_statistics([0.3]).p_cos, 0.7; atol = 0.006)
        c0 = sqrt(0.2 / 3)                                  # P₂(c₀) = −0.4
        @test isapprox(orientation_statistics([c0]).p_p2, c0 + 1 - sqrt(0.6); atol = 0.006)
        @test isnan(orientation_statistics([0.3]).se_sample_cos)
        # the normal limit: at n = 30 the Irwin–Hall tail at z = 2 is within 3 % of erfc(√2) = 0.0455
        @test orientation_statistics(fill(2 / sqrt(90), 30)).p_cos ≈ 0.04550026389635842
        @test isapprox(orientation_statistics(fill(2 / sqrt(87), 29)).p_cos, 0.0455; rtol = 0.06)
        # the error of the sample itself, against its definition
        three = orientation_statistics([0.1, 0.4, 0.7])
        @test three.se_sample_cos ≈ 0.3 / sqrt(3)
        @test orientation_statistics([NaN, Inf]).n == 0
        @test_throws ArgumentError orientation_statistics([0.2, 1.1])
        @test orientation_statistics([1.0 + 1.0e-12, -1.0 - 1.0e-12]).mean_p2 == 1.0
        # planted patterns: every direction in the equatorial plane, every direction along the axis
        @test orientation_statistics(zeros(50)).mean_p2 == -0.5
        @test orientation_statistics(vcat(ones(25), -ones(25))).mean_p2 == 1.0
        # An isotropic sample: cos uniform on [−1, 1]. Its means lie within three of the stated errors
        rng = StableRNG(1019)
        iso = orientation_statistics(2 .* rand(rng, 20_000) .- 1)
        @test abs(iso.z_cos) < 3 && abs(iso.z_p2) < 3
        # The stated errors are the scatter of the means: 400 samples of 500 directions. The standard
        # deviation of 400 values is itself known to 1/√800 = 3.5 %; 12 % is more than three of that
        draws = [orientation_statistics(2 .* rand(rng, 500) .- 1) for _ in 1:400]
        @test isapprox(
            orientation_test_std([d.mean_cos for d in draws]),
            1 / sqrt(3 * 500);
            rtol = 0.12,
        )
        @test isapprox(
            orientation_test_std([d.mean_p2 for d in draws]),
            1 / sqrt(5 * 500);
            rtol = 0.12,
        )
        @test all(d -> d.se_cos == 1 / sqrt(3 * 500) && d.se_p2 == 1 / sqrt(5 * 500), draws)
    end

    # Snapshots: sixty stars of equal mass on a ring of radius 1 in the x–z plane, moving so that their
    # angular momentum is along +y (the bound set); a body at x = 3 that orbits in the same sense (name
    # 101) and one in the opposite sense (102); three tight pairs with their centres of mass at rest:
    # A (201, 202) at (10, 0, 0) with its normal along +z, B (203, 204) at (0, 5, 0) with its normal along
    # +y, C (205, 206) at (0, −5, 0) with its normal along −y. The third snapshot lacks body 206.
    n_ring = 60
    m_ring = 1 / 100
    α = [2π * (q - 1) / n_ring for q in 1:n_ring]
    ring_pos = permutedims(hcat(cos.(α), zeros(n_ring), sin.(α)))
    ring_vel = 0.7 .* permutedims(hcat(sin.(α), zeros(n_ring), -cos.(α)))
    sep = 1.0e-3
    u = 2.0
    half(c, d) = (c .+ d ./ 2, c .- d ./ 2)
    a1, a2 = half([10.0, 0.0, 0.0], [sep, 0.0, 0.0])
    b1, b2 = half([0.0, 5.0, 0.0], [sep, 0.0, 0.0])
    c1, c2 = half([0.0, -5.0, 0.0], [sep, 0.0, 0.0])
    extra_names = [101, 102, 201, 202, 203, 204, 205, 206]
    extra_pos = hcat([3.0, 0.0, 0.0], [3.0, 0.0, 0.5], a1, a2, b1, b2, c1, c2)
    extra_vel = hcat(
        [0.0, 0.0, -1.0],                       # r × v along +y
        [0.0, 0.0, 1.0],                        # along −y
        [0.0, u / 2, 0.0],
        [0.0, -u / 2, 0.0],                     # A: (s, 0, 0) × (0, u, 0) along +z
        [0.0, 0.0, -u / 2],
        [0.0, 0.0, u / 2],                      # B: (s, 0, 0) × (0, 0, −u) along +y
        [0.0, 0.0, u / 2],
        [0.0, 0.0, -u / 2],                     # C: along −y
    )
    m_unit = 1000.0
    function orientation_snapshot(t; without = Int[])
        keep = [q for q in eachindex(extra_names) if !(extra_names[q] in without)]
        names = vcat(1:n_ring, extra_names[keep])
        mass = vcat(fill(m_ring, n_ring), fill(2.0e-3, length(keep)))
        params = zeros(Float32, 20)
        params[1] = t
        params[3] = 1.0f0
        params[4] = Float32(m_unit)
        params[11] = 1.0f0
        params[12] = 1.0f0
        return Snapshot(
            SnapshotHeader(Int32(length(mass)), Int32(1), Int32(1), Int32(20), params),
            Int32.(names),
            Float32.(mass),
            Float32.(hcat(ring_pos, extra_pos[:, keep])),
            Float32.(hcat(ring_vel, extra_vel[:, keep])),
            Float32[],
            Float32[],
            0,
            Int32[],
        )
    end
    snaps = [
        orientation_snapshot(1.0),
        orientation_snapshot(2.0),
        orientation_snapshot(3.0; without = [206]),
    ]
    ring_set = BoundSet(collect(1:n_ring), Int[], 1, :converged, (0.0, 0.0, 0.0), 0.0, 0.0, Int[])
    bsets = [ring_set, ring_set, ring_set]
    budget = angular_momentum_budget(snaps, bsets, UnitScaling(1.0, m_unit, 1.0, 1.0))
    @test all(k -> isapprox(budget.axis[:, k], [0.0, 1.0, 0.0]; atol = 1e-6), 1:3)
    # thirty stars are too few for a rotation parameter: one value per snapshot is put in by hand
    i_half = findfirst(==(0.5), budget.fractions)
    λ, λ_floor = copy(budget.lambda_r_radius), copy(budget.lambda_r_radius_floor)
    λ[i_half, :] .= [0.6, 0.7, 0.8]
    λ_floor[i_half, :] .= [0.1, 0.2, 0.3]
    budget = AngularMomentumBudget(
        (
            f === :lambda_r_radius ? λ :
            f === :lambda_r_radius_floor ? λ_floor : getfield(budget, f) for
            f in fieldnames(AngularMomentumBudget)
        )...,
    )

    @testset "Escape directions" begin
        @test all(
            isapprox.(
                escape_direction(EscaperRecord(1.0, 1.0, 0.1, 5.0, 1, 7, 90.0, 0.0)),
                (0.0, 1.0, 0.0);
                atol = 1e-12,
            ),
        )
        @test all(
            isapprox.(
                escape_direction(EscaperRecord(1.0, 1.0, 0.1, 5.0, 1, 7, 0.0, 90.0)),
                (0.0, 0.0, 1.0);
                atol = 1e-12,
            ),
        )
        @test all(
            isapprox.(
                escape_direction(EscaperRecord(1.0, 1.0, 0.1, 5.0, 1, 7, 225.0, -45.0)),
                (-0.5, -0.5, -sqrt(0.5));
                atol = 1e-12,
            ),
        )
        @test all(isnan, escape_direction(EscaperRecord(1.0, 1.0, 0.1, 5.0, 1, 7, NaN, 0.0)))

        escapers = [
            EscaperRecord(1.5, 0.5, 0.1, 5.0, 1, 101, 90.0, 0.0),     # along +y, body in the sense of the ring
            EscaperRecord(2.0, 9.0, 0.1, 50.0, 14, 102, 270.0, 0.0),  # along −y, body against it
            EscaperRecord(2.2, 1.4, 0.1, 80.0, 13, 5, 0.0, 0.0),      # along +x, a star of the ring
            EscaperRecord(0.5, 0.5, 0.1, 5.0, 1, 101, 90.0, 0.0),     # before the first snapshot
            EscaperRecord(3.5, 0.6, 0.1, 5.0, 11, 999, 0.0, 90.0),    # along +z, a name no snapshot holds
            EscaperRecord(3.5, 0.5, 0.1, 5.0, 1, 101, NaN, NaN),      # no direction
            # removed at the time of the third snapshot, which no longer holds it (the engine removes
            # before it writes): the sense comes from the second. Body 206 at (−s/2, −5, 0) with
            # velocity (0, 0, −u/2): r × v = (5u/2, −s u/4, 0), against the axis +y
            EscaperRecord(3.0, 0.5, 0.1, 5.0, 1, 206, 0.0, 0.0),
        ]
        rows = escape_directions(escapers, snaps, bsets, budget; n_zero = 900)   # N₀ of the made-up names
        @test length(rows) == 7 && [r.name for r in rows] == [101, 102, 5, 101, 999, 101, 206]
        @test [r.k_axis for r in rows] == [1, 2, 2, 0, 3, 3, 3]
        @test [r.k_body for r in rows] == [1, 2, 2, 0, 0, 3, 2]
        @test rows[1].cos_spin ≈ 1 && rows[2].cos_spin ≈ -1 && abs(rows[3].cos_spin) < 1e-6
        @test isnan(rows[4].cos_spin) && abs(rows[5].cos_spin) < 1e-6 && isnan(rows[6].cos_spin)
        @test abs(rows[7].cos_spin) < 1e-6
        @test [r.prograde for r in rows] == [1, -1, 1, 0, 0, 1, -1]
        @test rows[2].mass_msun == 9.0 && rows[2].speed_kms == 50.0 && rows[2].kstar1 == 14
        @test !any(r -> r.pair, rows[[1, 2, 3, 4, 6, 7]]) &&
              all(r -> r.kstar2 == nd.KSTAR_ABSENT, rows)
        # the rotation parameter at the snapshot of the axis
        @test isequal([r.lambda_r for r in rows], [0.6, 0.7, 0.7, NaN, 0.8, 0.8, 0.8])
        @test isequal([r.lambda_r_floor for r in rows], [0.1, 0.2, 0.2, NaN, 0.3, 0.3, 0.3])
        @test all(r -> isnan(r.cos_orbit) && r.prograde_orbit == 0, rows)

        # Escaping pairs: the record is named N₀ + name of the first component, 900 + 201 for the pair A
        # (201, 202). Its type in esc.11 is a state code (14 here) and no stellar type. The third record has
        # no line in escbin.31 at its time
        nz = 900
        binary(t, n1, n2, k1, k2) = EscapedBinaryRecord(;
            (
                f => (f in (:name1, :name2, :kstar1, :kstar2) ? 0 : 0.0) for
                f in fieldnames(EscapedBinaryRecord) if f !== :overflow
            )...,
            time_nb = t,
            name1 = n1,
            name2 = n2,
            kstar1 = k1,
            kstar2 = k2,
        )
        record(t, name) = EscaperRecord(t, 4.0, 0.1, 9.0, 14, name, 90.0, 0.0, t, 1.0, -1.0, 1.0)
        pair_rows = escape_directions(
            [record(2.5, nz + 205), record(2.5, nz + 201), record(2.5, nz + 203)],
            snaps,
            bsets,
            budget;
            escaped_binaries = [
                binary(1.0, 203, 204, 14, 14),              # another time
                binary(2.5, 201, 202, 14, 13),
                binary(2.5, 205, 206, 14, 14),
            ],
            n_zero = nz,
        )
        @test all(r -> r.pair, pair_rows)
        @test [(r.kstar1, r.kstar2) for r in pair_rows] == [(14, 14), (14, 13), (nd.KSTAR_ABSENT, nd.KSTAR_ABSENT)]
        # the components are in the second snapshot, the unmatched record has no body
        @test [r.k_body for r in pair_rows] == [2, 2, 0]
        classes = Dict(x.class => x for x in escape_direction_summary(pair_rows))
        @test classes[:pair].n == 3 && classes[:black_hole_pair].n == 1
        @test classes[:black_hole].n == 0 && classes[:luminous].n == 0 && classes[:all].n == 3
        @test isapprox([rows[1].nx, rows[1].ny, rows[1].nz], [0.0, 1.0, 0.0]; atol = 1e-12)
        @test isempty(escape_directions(EscaperRecord[], snaps, bsets, budget))
        @test_throws ArgumentError escape_directions(escapers, snaps[1:2], bsets, budget)
        @test_throws ArgumentError escape_directions(escapers, snaps, bsets[1:2], budget)
        # The axis of the cosine is that of the snapshot before the removal, the axis of the sense that of the
        # snapshot that holds the body: with the axis turned over in the third snapshot only, the cosine of
        # body 206 (removed at its time, last held by the second) changes sign and its sense does not
        turned = deepcopy(budget)
        turned.axis[:, 3] .*= -1
        leaves_y = [EscaperRecord(3.0, 0.5, 0.1, 5.0, 1, 206, 90.0, 0.0)]
        before = only(escape_directions(leaves_y, snaps, bsets, budget; n_zero = 900))
        after = only(escape_directions(leaves_y, snaps, bsets, turned; n_zero = 900))
        @test (before.k_axis, before.k_body) == (after.k_axis, after.k_body) == (3, 2)
        @test before.cos_spin ≈ 1 && after.cos_spin ≈ -1 && before.prograde == after.prograde == -1
        # an empty bound set at the snapshot: no sense of rotation
        empty_set = BoundSet(Int[], Int[], 1, :dissolved, (0.0, 0.0, 0.0), 0.0, 0.0, Int[])
        @test only(
            escape_directions(
                escapers[1:1],
                snaps,
                [empty_set, ring_set, ring_set],
                budget;
                n_zero = 900,
            ),
        ).prograde == 0

        summary = escape_direction_summary(rows)
        @test [s.class for s in summary] == [:all, :luminous, :white_dwarf, :neutron_star, :black_hole, :pair, :black_hole_pair]
        all_rows = summary[1]
        # cosines 1, −1, 0, 0, 0 (two rows have none); senses +, −, +, +, − (two rows have none)
        @test all_rows.n == 5 &&
              abs(all_rows.mean_cos) < 1e-6 &&
              isapprox(all_rows.mean_p2, 0.1; atol = 1e-6)
        @test all_rows.n_prograde == 3 && all_rows.n_retrograde == 2
        @test all_rows.prograde_fraction == 0.6 &&
              all_rows.se_prograde ≈ 0.5 / sqrt(5) &&
              all_rows.p_prograde == 1.0                # three of five: the most even split there is
        # exact binomial tails: 0 of 5 has 2/2⁵, 1 of 8 has 2 (1 + 8)/2⁸
        @test nd._sense_statistics(fill(1, 5))[5] ≈ 2 / 32
        @test nd._sense_statistics([fill(-1, 7); 1; 0])[5] ≈ 18 / 256
        # over the five rows with a cosine
        @test all_rows.mean_lambda_r ≈ (0.6 + 2 * 0.7 + 2 * 0.8) / 5 && all_rows.n_orbit == 0
        @test all_rows.mean_lambda_r_floor ≈ (0.1 + 2 * 0.2 + 2 * 0.3) / 5
        @test summary[2].n == 2 && summary[2].n_prograde == 2 && summary[2].n_retrograde == 1
        # name 999 is above N₀ = 900: a centre of mass without a line in escbin.31
        @test summary[3].n == 0 && summary[6].n == 1 && summary[7].n == 0
        @test isnan(summary[3].prograde_fraction) && isnan(summary[3].p_prograde)
        @test summary[4].n == 1 && summary[4].n_prograde == 1
        @test summary[5].n == 1 && summary[5].mean_cos ≈ -1 && summary[5].prograde_fraction == 0.0

        dir = mktempdir()
        file = joinpath(dir, "escape_directions.csv")
        @test write_escape_directions(file, rows) == file
        lines = readlines(file)
        @test split(lines[1], ',') == String.(collect(fieldnames(EscapeDirectionRow)))
        @test length(lines) == 8 && split(lines[2], ',')[2] == "101"
        sfile = joinpath(dir, "escape_direction_summary.csv")
        @test write_escape_direction_summary(sfile, summary) == sfile
        slines = readlines(sfile)
        @test first(split(slines[1], ',')) == "class" && length(slines) == 8
        @test first(split(slines[2], ',')) == "all" && first(split(slines[6], ',')) == "black_hole"
    end

    @testset "Sense of an escaper in the frame of a linearised tide" begin
        # A ring that rotates about +z with speed 0.7 at radius 1, and a body at x = 3 that orbits against
        # it with speed 0.5, seen from a frame that rotates about +z with Ω = 1 (stored velocities
        # v − Ω ẑ × r, TIDAL(4) = 2 in the header). In that frame the ring moves at −0.3 and the body at
        # −3.5: taken as stored, the axis would be −z and the body would move "with" the ring
        Ω = 1.0
        β = [2π * (q - 1) / n_ring for q in 1:n_ring]
        x = hcat(permutedims(hcat(cos.(β), sin.(β), zeros(n_ring))), [3.0, 0.0, 0.0])
        v = hcat(0.7 .* permutedims(hcat(-sin.(β), cos.(β), zeros(n_ring))), [0.0, -0.5, 0.0])
        v_stored = vcat((v[1, :] .+ Ω .* x[2, :])', (v[2, :] .- Ω .* x[1, :])', v[3, :]')
        function tide_snapshot(t)
            params = zeros(Float32, 20)
            params[1] = t
            params[3] = 1.0f0
            params[4] = Float32(m_unit)
            params[6] = Float32(2Ω)
            params[11] = 1.0f0
            params[12] = 1.0f0
            return Snapshot(
                SnapshotHeader(Int32(n_ring + 1), Int32(1), Int32(1), Int32(20), params),
                Int32.(vcat(1:n_ring, 101)),
                Float32.(vcat(fill(m_ring, n_ring), 2.0e-3)),
                Float32.(x),
                Float32.(v_stored),
                Float32[],
                Float32[],
                0,
                Int32[],
            )
        end
        tide_snaps = [tide_snapshot(1.0), tide_snapshot(2.0)]
        tide_sets = [ring_set, ring_set]
        units = UnitScaling(1.0, m_unit, 1.0, 1.0)
        escaper = [EscaperRecord(1.5, 0.5, 0.1, 5.0, 1, 101, 0.0, 90.0)]    # leaves along +z
        in_frame =
            angular_momentum_budget(tide_snaps, tide_sets, units; external_field = :linearised)
        @test isapprox(in_frame.axis[:, 1], [0.0, 0.0, 1.0]; atol = 1e-6)
        row = only(
            escape_directions(
                escaper,
                tide_snaps,
                tide_sets,
                in_frame;
                external_field = :linearised,
                n_zero = 900,
            ),
        )
        @test row.cos_spin ≈ 1 && row.prograde == -1
        # against the axis of the Galactic orbit, +z
        @test row.cos_orbit ≈ 1 && row.prograde_orbit == -1
        @test only(x for x in escape_direction_summary([row]) if x.class === :all).n_retrograde_orbit ==
              1

        # The class of the field must be that of the budget
        @test_throws ArgumentError escape_directions(
            escaper,
            tide_snaps,
            tide_sets,
            in_frame;
            external_field = :none,
            n_zero = 900,
        )

        # A spin that is not along z. The same ring turned to spin about the x-axis of the non-rotating
        # frame, stored at t = 2.5 in the frame that has turned by Ω t = 2.5 about z since t = 0: positions
        # R(−Ωt) x, velocities R(−Ωt) v − Ω ẑ × x_stored. The budget turns them back onto the axes of t = 0.
        # An escaper along that axis (direction written on the stored axes) has cos_spin = 1; taken on the
        # stored axes it would be cos 2.5 = −0.80, and the sense of a ring star taken there would be −1
        t1 = 2.5
        xin = permutedims(hcat(zeros(n_ring), cos.(β), sin.(β)))
        vin = 0.7 .* permutedims(hcat(zeros(n_ring), -sin.(β), cos.(β)))       # l along +x
        turn(a, φ) = vcat(
            (cos(φ) .* a[1, :] .- sin(φ) .* a[2, :])',
            (sin(φ) .* a[1, :] .+ cos(φ) .* a[2, :])',
            a[3, :]',
        )
        xs = turn(xin, -Ω * t1)
        vs = turn(vin, -Ω * t1)
        vs = vcat((vs[1, :] .+ Ω .* xs[2, :])', (vs[2, :] .- Ω .* xs[1, :])', vs[3, :]')
        tilted_snap(t) = Snapshot(
            SnapshotHeader(
                Int32(n_ring),
                Int32(1),
                Int32(1),
                Int32(20),
                Float32[t, 0, 1, m_unit, 0, 2Ω, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0],
            ),
            Int32.(1:n_ring),
            Float32.(fill(m_ring, n_ring)),
            Float32.(xs),
            Float32.(vs),
            Float32[],
            Float32[],
            0,
            Int32[],
        )
        tilted = [tilted_snap(t1), tilted_snap(t1)]
        b_tilt = angular_momentum_budget(tilted, tide_sets, units; external_field = :linearised)
        @test isapprox(b_tilt.axis[:, 1], [1.0, 0.0, 0.0]; atol = 1e-5)
        # the direction +x of t = 0 is written on the stored axes at the azimuth −Ω t (in degrees)
        along = EscaperRecord(
            t1,
            0.5,
            0.1,
            5.0,
            1,
            7,
            mod(-rad2deg(Ω * t1), 360),
            0.0,
            t1,
            1.0,
            -1.0,
            1.0,
        )
        row_t = only(
            escape_directions(
                [along],
                tilted,
                tide_sets,
                b_tilt;
                external_field = :linearised,
                n_zero = 900,
            ),
        )
        @test isapprox(row_t.cos_spin, 1.0; atol = 1e-5) && isapprox(row_t.nx, 1.0; atol = 1e-5)
        @test isapprox(row_t.cos_orbit, 0.0; atol = 1e-6)
        # star 7 of the ring turns about +x with the rest; the later of the two equal snapshots is taken
        @test row_t.k_body == 2 && row_t.prograde == 1
        # the normal of two opposite ring stars, 1 and 31, is +x of the non-rotating axes as well
        ring_pair = BoundSpan(;
            name1 = 1,
            name2 = 31,
            primordial = false,
            j_first = 1,
            j_last = 2,
            t_form_lo = NaN,
            t_form_hi = t1,
            t_end_lo = t1,
            t_end_hi = NaN,
            left_censored = true,
            right_censored = true,
            n_snapshots = 2,
            n_missed = 0,
            ks_fraction = 0.0,
            hierarchy_flag = false,
            outer_name = 0,
            a_first = 1.0,
            e_first = 0.0,
            a_last = 1.0,
            e_last = 0.0,
            m1 = m_ring,
            m2 = m_ring,
            end_unbound = false,
        )
        normals = binary_orientations([ring_pair], tilted, b_tilt; external_field = :linearised)
        @test length(normals) == 2
        @test isapprox([normals[1].lx, normals[1].ly, normals[1].lz], [1.0, 0.0, 0.0]; atol = 1e-5)
        @test isapprox(normals[1].cos_spin, 1.0; atol = 1e-5) &&
              isapprox(normals[1].cos_orbit, 0.0; atol = 1e-5)

        # The sense of an escaper is that of the last snapshot in which it is inside the tidal radius. The
        # body is at x = 3: with a tidal radius of 4 in the first header and 2 in the second the first is
        # taken, where the body moves the other way (v_y = +0.5 in the non-rotating frame)
        function with_tide_radius(snap, r_t, v_y)
            params = copy(snap.header.params)
            params[5] = Float32(r_t)
            vel = copy(snap.vel)
            vel[2, end] = Float32(v_y - Ω * 3.0)
            h = snap.header
            return Snapshot(
                SnapshotHeader(h.ntot, h.model, h.nrun, h.nk, params),
                snap.name,
                snap.mass,
                snap.pos,
                vel,
                Float32[],
                Float32[],
                0,
                Int32[],
            )
        end
        radii =
            [with_tide_radius(tide_snaps[1], 4.0, 0.5), with_tide_radius(tide_snaps[2], 2.0, -0.5)]
        late = [EscaperRecord(2.5, 0.5, 0.1, 5.0, 1, 101, 0.0, 90.0)]
        b2 = angular_momentum_budget(radii, tide_sets, units; external_field = :linearised)
        inside = only(
            escape_directions(
                late,
                radii,
                tide_sets,
                b2;
                external_field = :linearised,
                n_zero = 900,
            ),
        )
        @test inside.k_axis == 2 && inside.k_body == 1
        @test inside.prograde == 1 && inside.prograde_orbit == 1
        # the same series taken on its stored axes (the class of a field without a frame of its own)
        as_stored = angular_momentum_budget(tide_snaps, tide_sets, units; external_field = :orbit)
        @test isapprox(as_stored.axis[:, 1], [0.0, 0.0, -1.0]; atol = 1e-6)
        wrong = only(
            escape_directions(
                escaper,
                tide_snaps,
                tide_sets,
                as_stored;
                external_field = :orbit,
                n_zero = 900,
            ),
        )
        @test wrong.cos_spin ≈ -1 && wrong.prograde == 1
    end

    @testset "Orbit normals of bound pairs" begin
        span(n1, n2, j1, j2) = BoundSpan(;
            name1 = n1,
            name2 = n2,
            primordial = false,
            j_first = j1,
            j_last = j2,
            t_form_lo = NaN,
            t_form_hi = 1.0,
            t_end_lo = 3.0,
            t_end_hi = NaN,
            left_censored = true,
            right_censored = true,
            n_snapshots = j2 - j1 + 1,
            n_missed = 0,
            ks_fraction = 0.5,
            hierarchy_flag = false,
            outer_name = 0,
            a_first = 5.0e-4,
            e_first = 0.1,
            a_last = 4.0e-4,
            e_last = 0.2,
            m1 = 2.0e-3,
            m2 = 2.0e-3,
            end_unbound = false,
        )
        spans = [span(201, 202, 1, 3), span(203, 204, 2, 2), span(205, 206, 1, 3)]
        types = [(1.0, Dict(201 => 14, 202 => 14, 203 => 14, 204 => 14, 205 => 14, 206 => 1))]
        rows = binary_orientations(spans, snaps, budget; type_epochs = types)
        # A at its first and last snapshot, B at its one snapshot under both epochs; C is no pair of black holes
        @test [(r.name1, r.name2, r.epoch, r.k) for r in rows] == [
            (201, 202, :first, 1),
            (201, 202, :last, 3),
            (203, 204, :first, 2),
            (203, 204, :last, 2),
        ]
        @test [r.n_snapshots for r in rows] == [3, 3, 1, 1]
        @test [r.time_myr for r in rows] == [1.0, 3.0, 2.0, 2.0]
        @test all(r -> r.kstar1 == 14 && r.kstar2 == 14 && !r.hierarchy, rows)
        for r in rows[1:2]
            @test isapprox([r.lx, r.ly, r.lz], [0.0, 0.0, 1.0]; atol = 1e-6) &&
                  abs(r.cos_spin) < 1e-6
        end
        @test isapprox([rows[3].lx, rows[3].ly, rows[3].lz], [0.0, 1.0, 0.0]; atol = 1e-6)
        @test rows[3].cos_spin ≈ 1 && all(r -> isnan(r.cos_orbit), rows)
        @test isapprox(rows[1].m1_msun, 2.0; rtol = 1e-6) &&
              (rows[2].lambda_r, rows[2].lambda_r_floor) == (0.8, 0.3)
        # elements from the relative state: r = s, v = u, m₁ + m₂ = 4×10⁻³ [NB]: h = u²/2 − M/s = 2 − 4 < 0
        a_nb = 4.0e-3 / (2 * 2.0)
        @test isapprox(rows[1].a_au, a_nb * 206264.806; rtol = 1e-2)
        @test isapprox(rows[1].e, sqrt(1 - 2 * 2.0 * (sep * u)^2 / 4.0e-3^2); atol = 1e-2)
        # r ⊥ v: the spacing of positions at 10 is 2⁻²⁰, at 5 it is 2⁻²¹, that of velocities of size 1 is 2⁻²³
        @test isapprox(rows[1].angle_error_rad, hypot(2.0^-20 / sep, 2.0^-23 / u); rtol = 3e-3)
        @test isapprox(rows[3].angle_error_rad, hypot(2.0^-21 / sep, 2.0^-23 / u); rtol = 3e-3)
        # every pair, whatever its types: C up to the last snapshot that holds both (206 is gone from the third)
        every = binary_orientations(spans, snaps, budget; type_epochs = types, kstar = nothing)
        @test [(r.name1, r.epoch, r.k) for r in every[5:6]] == [(205, :first, 1), (205, :last, 2)]
        @test every[5].cos_spin ≈ -1 && (every[5].kstar1, every[5].kstar2) == (14, 1)
        untyped = binary_orientations(spans, snaps, budget)
        @test length(untyped) == 6 && all(r -> r.kstar1 == nd.KSTAR_ABSENT, untyped)
        @test isempty(binary_orientations(BoundSpan[], snaps, budget))
        @test_throws ArgumentError binary_orientations(spans, snaps[1:2], budget)
        @test_throws ArgumentError binary_orientations([span(201, 202, 1, 4)], snaps, budget)
        # a star that becomes a black hole during the span: the pair starts where both are black holes. Two
        # spans of one pair are one pair
        later = [(1.0, Dict(201 => 14, 202 => 4)), (2.0, Dict(201 => 14, 202 => 14))]
        split_spans = [span(201, 202, 1, 1), span(201, 202, 2, 3)]
        turned = binary_orientations(split_spans, snaps, budget; type_epochs = later)
        @test [(r.epoch, r.k) for r in turned] == [(:first, 2), (:last, 3)]

        summary = binary_orientation_summary(rows)
        @test [x.epoch for x in summary] == [:first, :last]
        @test all(
            x -> x.n_pairs == 2 && x.n_used == 2 && x.mean_cos ≈ 0.5 && x.n_shared == 0,
            summary,
        )
        @test summary[1].max_angle_error == 0.1 && summary[1].n_hierarchy == 0
        # a limit between the uncertainties of A (9.5×10⁻⁴) and B (4.8×10⁻⁴)
        tight = binary_orientation_summary(rows; max_angle_error = 6.0e-4)
        @test tight[1].n_pairs == 2 && tight[1].n_used == 1 && tight[1].mean_cos ≈ 1
        none_used = binary_orientation_summary(rows; max_angle_error = 1.0e-5)
        @test none_used[2].n_used == 0 && isnan(none_used[2].mean_cos)
        @test_throws ArgumentError binary_orientation_summary(rows; max_angle_error = 0.0)
        # an empty list of type epochs is no list of types: every pair is taken
        @test length(
            binary_orientations(spans, snaps, budget; type_epochs = Tuple{Float64,Dict{Int,Int}}[]),
        ) == 6
        @test_throws ArgumentError binary_orientations(
            spans,
            snaps,
            budget;
            external_field = :linearised,
        )
        # the inner pair of a merged hierarchy is left out, and pairs that share a body are counted
        altered(r; kw...) = BinaryOrientationRow(;
            (f => get(kw, f, getfield(r, f)) for f in fieldnames(BinaryOrientationRow))...,
        )
        merged = binary_orientation_summary([altered(rows[1]; hierarchy = true), rows[3]])
        @test merged[1].n_pairs == 2 && merged[1].n_hierarchy == 1 && merged[1].n_used == 1
        shared = binary_orientation_summary([rows[1], altered(rows[3]; name1 = 202)])
        @test shared[1].n_shared == 2
        # a missing rotation parameter is left out of the mean, not carried into it
        nan_rows = [altered(rows[1]; lambda_r = NaN), rows[3]]
        @test binary_orientation_summary(nan_rows)[1].mean_lambda_r == rows[3].lambda_r

        # The uncertainty of a normal against its scatter: an orbit with e = 0.9 near pericentre passage at
        # 10 length units from the origin, rounded to single precision after random shifts of the origin
        rng = StableRNG(77)
        a_ref, e_ref, m_ref = 1.0e-4, 0.9, 4.0e-3
        E = 0.9                                             # eccentric anomaly
        xy = [a_ref * (cos(E) - e_ref), a_ref * sqrt(1 - e_ref^2) * sin(E), 0.0]
        speed = sqrt(m_ref / a_ref) / (1 - e_ref * cos(E))
        uv = [-speed * sin(E), speed * sqrt(1 - e_ref^2) * cos(E), 0.0]
        # an orbital plane that is none of the coordinate planes, with the normal w
        basis = hcat([1, 2, 2] ./ 3, [2, 1, -2] ./ 3, [-2, 2, -1] ./ 3)
        xy, uv, w = basis * xy, basis * uv, basis[:, 3]
        angles, errors = Float64[], Float64[]
        for _ in 1:400
            shift = 10 .* (0.82 .+ 0.35 .* rand(rng, 3))    # all between 8 and 16: one spacing, 2⁻²⁰
            drift = rand(rng, 3)
            s1 = Snapshot(
                SnapshotHeader(Int32(2), Int32(1), Int32(1), Int32(20), snaps[1].header.params),
                Int32[1, 2],
                Float32[m_ref / 2, m_ref / 2],
                Float32.(hcat(shift .+ xy ./ 2, shift .- xy ./ 2)),
                Float32.(hcat(drift .+ uv ./ 2, drift .- uv ./ 2)),
                Float32[],
                Float32[],
                0,
                Int32[],
            )
            orbit = nd._pair_orbit(s1, 1, 2, :none)
            push!(angles, acos(clamp(sum(orbit.normal .* Tuple(w)), -1.0, 1.0)))
            push!(errors, orbit.angle_error)
        end
        # rounding errors are uniform within half a spacing (σ = s/√12 each, √(s²/6) for a difference): the
        # tilt has two components; the stated error is an upper scale of it, within a factor of three
        rms = sqrt(sum(abs2, angles) / length(angles))
        @test 0.3 < rms / orientation_test_mean(errors) < 1.0
        # the factor 1/sin ψ: without it the estimate would be too small
        @test orientation_test_mean(errors) > 1.5 * 2.0^-20 / norm(xy)

        dir = mktempdir()
        file = joinpath(dir, "binary_orientations.csv")
        @test write_binary_orientations(file, rows) == file
        lines = readlines(file)
        @test split(lines[1], ',') == String.(collect(fieldnames(BinaryOrientationRow)))
        @test length(lines) == 5 && split(lines[2], ',')[3] == "first"
        sfile = joinpath(dir, "binary_orientation_summary.csv")
        @test write_binary_orientation_summary(sfile, summary) == sfile
        @test first(split(readlines(sfile)[2], ',')) == "first" && length(readlines(sfile)) == 3
    end
end
