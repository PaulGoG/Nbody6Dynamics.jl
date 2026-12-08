# Included by runtests.jl inside its top-level test set.
#
# Orientations against the spin axis of the bound set: the statistic against its stated errors on isotropic
# samples and on planted patterns; escape directions and the sense of rotation of escapers on a ring of
# stars that rotates about +y; orbit normals of bound pairs built with a known normal, their uncertainty
# from the single-precision positions of a snapshot, the selection by stellar type; the writers.

using StableRNGs: StableRNG
using Statistics: mean, std

@testset "Orientations against the cluster spin" begin
    nd = Nbody6Dynamics

    @testset "Orientation statistic" begin
        s = orientation_statistics([1.0, -1.0, 0.0, NaN])
        @test s.n == 3 && s.mean_cos == 0.0 && s.mean_p2 ≈ 0.5
        @test s.se_cos ≈ 1 / 3 && s.se_p2 ≈ 1 / sqrt(15)
        @test s.z_cos == 0.0 && s.z_p2 ≈ 0.5 * sqrt(15)
        none = orientation_statistics(Float64[])
        @test none.n == 0 && isnan(none.mean_cos) && isnan(none.se_p2) && isnan(none.z_p2)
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
        @test isapprox(std([d.mean_cos for d in draws]), 1 / sqrt(3 * 500); rtol = 0.12)
        @test isapprox(std([d.mean_p2 for d in draws]), 1 / sqrt(5 * 500); rtol = 0.12)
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
        rows = escape_directions(escapers, snaps, bsets, budget)
        @test length(rows) == 7 && [r.name for r in rows] == [101, 102, 5, 101, 999, 101, 206]
        @test [r.k_axis for r in rows] == [1, 2, 2, 0, 3, 3, 3]
        @test [r.k_body for r in rows] == [1, 2, 2, 0, 0, 3, 2]
        @test rows[1].cos_spin ≈ 1 && rows[2].cos_spin ≈ -1 && abs(rows[3].cos_spin) < 1e-6
        @test isnan(rows[4].cos_spin) && abs(rows[5].cos_spin) < 1e-6 && isnan(rows[6].cos_spin)
        @test abs(rows[7].cos_spin) < 1e-6
        @test [r.prograde for r in rows] == [1, -1, 1, 0, 0, 1, -1]
        @test rows[2].mass_msun == 9.0 && rows[2].speed_kms == 50.0 && rows[2].stellar_type == 14
        @test isapprox([rows[1].nx, rows[1].ny, rows[1].nz], [0.0, 1.0, 0.0]; atol = 1e-12)
        @test isempty(escape_directions(EscaperRecord[], snaps, bsets, budget))
        @test_throws ArgumentError escape_directions(escapers, snaps[1:2], bsets, budget)
        @test_throws ArgumentError escape_directions(escapers, snaps, bsets[1:2], budget)
        # an empty bound set at the snapshot: no sense of rotation
        empty_set = BoundSet(Int[], Int[], 1, :dissolved, (0.0, 0.0, 0.0), 0.0, 0.0, Int[])
        @test escape_directions(escapers[1:1], snaps, [empty_set, ring_set, ring_set], budget)[1].prograde ==
              0

        summary = escape_direction_summary(rows)
        @test [s.class for s in summary] == [:all, :luminous, :white_dwarf, :neutron_star, :black_hole]
        all_rows = summary[1]
        # cosines 1, −1, 0, 0, 0 (two rows have none); senses +, −, +, +, − (two rows have none)
        @test all_rows.n == 5 &&
              abs(all_rows.mean_cos) < 1e-6 &&
              isapprox(all_rows.mean_p2, 0.1; atol = 1e-6)
        @test all_rows.n_prograde == 3 && all_rows.n_retrograde == 2
        @test all_rows.prograde_fraction == 0.6 &&
              all_rows.se_prograde ≈ 0.5 / sqrt(5) &&
              all_rows.z_prograde ≈ 0.2 * sqrt(5)
        @test summary[2].n == 2 && summary[2].n_prograde == 2 && summary[2].n_retrograde == 1
        @test summary[3].n == 1 && summary[3].n_prograde + summary[3].n_retrograde == 0
        @test isnan(summary[3].prograde_fraction) && isnan(summary[3].z_prograde)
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
        @test first(split(slines[1], ',')) == "class" && length(slines) == 6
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
            ),
        )
        @test row.cos_spin ≈ 1 && row.prograde == -1
        # the same series taken on its stored axes (the class of a field without a frame of its own)
        as_stored = angular_momentum_budget(tide_snaps, tide_sets, units; external_field = :orbit)
        @test isapprox(as_stored.axis[:, 1], [0.0, 0.0, -1.0]; atol = 1e-6)
        wrong = only(
            escape_directions(escaper, tide_snaps, tide_sets, as_stored; external_field = :orbit),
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
        # A at its first and last snapshot, B at its one snapshot; C is no pair of black holes
        @test [(r.name1, r.name2, r.epoch) for r in rows] == [(201, 202, :first), (201, 202, :last), (203, 204, :first)]
        @test [r.time_myr for r in rows] == [1.0, 3.0, 2.0]
        @test all(r -> r.kstar1 == 14 && r.kstar2 == 14, rows)
        for r in rows[1:2]
            @test isapprox([r.lx, r.ly, r.lz], [0.0, 0.0, 1.0]; atol = 1e-6) &&
                  abs(r.cos_spin) < 1e-6
        end
        @test isapprox([rows[3].lx, rows[3].ly, rows[3].lz], [0.0, 1.0, 0.0]; atol = 1e-6)
        @test rows[3].cos_spin ≈ 1
        @test rows[1].a_au ≈ 5.0e-4 * 206264.806 && rows[1].e == 0.1
        @test rows[2].a_au ≈ 4.0e-4 * 206264.806 && rows[2].e == 0.2
        @test isapprox(rows[1].m1_msun, 2.0; rtol = 1e-6) && rows[1].ks_fraction == 0.5
        # the spacing of single precision at 10 is 2⁻²⁰, at 5 it is 2⁻²¹; the stored separation is 10⁻³ to
        # within one spacing
        @test isapprox(rows[1].angle_error_rad, 2.0^-20 / sep; rtol = 3e-3)
        @test isapprox(rows[3].angle_error_rad, 2.0^-21 / sep; rtol = 3e-3)
        # every pair, whatever its types: C at its first snapshot only (body 206 is gone from the last),
        # with its normal along −y
        every = binary_orientations(spans, snaps, budget; type_epochs = types, kstar = nothing)
        @test length(every) == 4 &&
              (every[4].name1, every[4].name2, every[4].epoch) == (205, 206, :first)
        @test every[4].cos_spin ≈ -1 && (every[4].kstar1, every[4].kstar2) == (14, 1)
        untyped = binary_orientations(spans, snaps, budget)
        @test length(untyped) == 4 && all(r -> r.kstar1 == nd.KSTAR_ABSENT, untyped)
        @test isempty(binary_orientations(BoundSpan[], snaps, budget))
        @test_throws ArgumentError binary_orientations(spans, snaps[1:2], budget)
        @test_throws ArgumentError binary_orientations([span(201, 202, 1, 4)], snaps, budget)

        summary = binary_orientation_summary(rows)
        @test [s.epoch for s in summary] == [:first, :last]
        @test summary[1].n_pairs == 2 && summary[1].n_used == 2 && summary[1].mean_cos ≈ 0.5
        @test summary[2].n_pairs == 1 && summary[2].n_used == 1 && abs(summary[2].mean_cos) < 1e-6
        @test summary[1].max_angle_error == 0.1
        # a limit between the uncertainties of A (9.5×10⁻⁴) and B (4.8×10⁻⁴)
        tight = binary_orientation_summary(rows; max_angle_error = 6.0e-4)
        @test tight[1].n_pairs == 2 && tight[1].n_used == 1 && tight[1].mean_cos ≈ 1
        @test tight[2].n_pairs == 1 && tight[2].n_used == 0 && isnan(tight[2].mean_cos)
        @test_throws ArgumentError binary_orientation_summary(rows; max_angle_error = 0.0)

        dir = mktempdir()
        file = joinpath(dir, "binary_orientations.csv")
        @test write_binary_orientations(file, rows) == file
        lines = readlines(file)
        @test split(lines[1], ',') == String.(collect(fieldnames(BinaryOrientationRow)))
        @test length(lines) == 4 && split(lines[2], ',')[3] == "first"
        sfile = joinpath(dir, "binary_orientation_summary.csv")
        @test write_binary_orientation_summary(sfile, summary) == sfile
        @test first(split(readlines(sfile)[2], ',')) == "first" && length(readlines(sfile)) == 3
    end
end
