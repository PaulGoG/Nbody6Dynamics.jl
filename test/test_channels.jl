# Included by runtests.jl inside its top-level test set.
#
# The split of the angular momentum that departing stars carry off into channels (kick, ejection,
# evaporation, other): the excess energy of an escaper record, the reader of the record's energy tokens,
# and a series built with one case per rule, whose terms are compared with a sequential removal written
# out in the test.

using StableRNGs: StableRNG

@testset "Channels of the angular-momentum loss" begin
    nd = Nbody6Dynamics
    # internal angular momentum of the bodies `idx` about their centre of mass and mean velocity,
    # written out here independently of the package
    function internal_l(pos, vel, mass, idx)
        M = sum(mass[idx])
        c = sum(mass[i] .* pos[:, i] for i in idx) ./ M
        w = sum(mass[i] .* vel[:, i] for i in idx) ./ M
        l = zeros(3)
        for i in idx
            r = pos[:, i] .- c
            v = vel[:, i] .- w
            l .+=
                mass[i] .*
                [r[2] * v[3] - r[3] * v[2], r[3] * v[1] - r[1] * v[3], r[1] * v[2] - r[2] * v[1]]
        end
        return l
    end

    # Excess energy of a record: specific energy above the critical energy over the mean specific
    # kinetic energy of the cluster
    rec(name, t_nb, e; kin = 0.25, ecrit = NaN, mass = 1.0) =
        EscaperRecord(t_nb, 0.5, e, 5.0, 1, name, 0.0, 0.0, t_nb, kin, ecrit, mass)
    @test escape_excess_energy(rec(7, 1.0, 0.3)) ≈ 1.2
    @test escape_excess_energy(rec(7, 1.0, 0.3; ecrit = -0.2); external_field = :linearised) ≈ 2.0
    @test escape_excess_energy(rec(7, 1.0, 0.3; ecrit = -0.2)) ≈ 1.2          # no field: zero, whatever the token holds
    @test isnan(escape_excess_energy(rec(7, 1.0, 0.3; ecrit = -0.2); external_field = :orbit))
    @test isnan(escape_excess_energy(rec(7, 1.0, 0.3); external_field = :linearised))   # no critical energy on record
    @test isnan(escape_excess_energy(rec(7, 1.0, 0.3; kin = 0.0)))
    old = EscaperRecord(1.0, 1.0, 0.1, 5.0, 1, 7, 90.0, 0.0)
    @test isnan(old.time_nb) &&
          isnan(old.kinetic_energy_nb) &&
          isnan(old.e_crit_nb) &&
          isnan(old.cluster_mass_nb)
    @test isnan(escape_excess_energy(old))

    # The reader: the four quantities from tokens 1, 20, 22 and 23 of a full line; a line that ends at the
    # angles keeps its time
    mktempdir() do dir
        full = join(
            vcat(
                [
                    "1.50000E+00",
                    "5.0E-04",
                    "2.0E+01",
                    "1.4E+00",
                    "3.1E-02",
                    "2.7E+00",
                    "5.0E-01",
                    "-1.60000E-01",
                    "1.45E+00",
                    "0",
                    "2444",
                    "1.2E+01",
                    "2.5E+01",
                ],
                ["1.0E+00" for _ in 14:19],
                ["2.40000E-01"],
                ["-4.9E-01"],
                ["-2.56000E-01"],
                ["9.80000E-01"],
                ["1.0E-03" for _ in 24:27],
            ),
            "  ",
        )
        short = join(
            [
                "2.50000E+00",
                "5.0E-04",
                "2.0E+01",
                "1.4E+00",
                "3.1E-02",
                "4.5E+00",
                "5.0E-01",
                "1.0E-01",
                "1.45E+00",
                "1",
                "2445",
                "1.2E+01",
                "2.5E+01",
            ],
            "  ",
        )
        path = joinpath(dir, "esc.11")
        write(path, " TTOT BODY RI VI\n  " * full * "\n  " * short * "\n")
        r = read_escapers(path)
        @test length(r) == 2
        @test r[1].time_nb == 1.5 && r[1].kinetic_energy_nb == 0.24 && r[1].e_crit_nb == -0.256
        @test r[1].cluster_mass_nb == 0.98 && r[1].escape_energy == -0.16 && r[1].name == 2444
        @test escape_excess_energy(r[1]; external_field = :linearised) ≈
              (-0.16 + 0.256) / (0.24 / 0.98)
        @test r[2].time_nb == 2.5 &&
              isnan(r[2].kinetic_energy_nb) &&
              isnan(r[2].e_crit_nb) &&
              r[2].name == 2445
    end

    # A series of three snapshots. Columns 1 and 2 are a KS pair (names 2001, 2002); then 300 cluster
    # stars (names 1 to 300), which are the bound set; then five single bodies:
    #   1001  a remnant kicked at t = 0.4 and unbound since                      → kick
    #   1002  an escaper with five times the mean kinetic energy in excess        → ejection
    #   1003  one with a fifth of it                                              → evaporation
    #   1004  a body that leaves the snapshots without an escaper record          → other
    #   1005  a remnant kicked at t = 0.2 that is in the bound set at t = 1       → by its energy: evaporation
    # All seven leave between the second snapshot (t = 1) and the third (t = 2); the pair leaves as one
    # body, with a record under the name of its centre of mass and three times the unit in excess → ejection
    rng = StableRNG(1904)
    n_c = 300
    names = vcat(2001, 2002, 1:n_c, 1001:1005)
    n = length(names)
    mass = vcat(0.004, 0.003, fill(0.9 / n_c, n_c), 0.006, 0.002, 0.002, 0.001, 0.005)
    pos =
        hcat([4.0, 0.0, 0.0], [4.001, 0.0, 0.0], 0.6 .* randn(rng, 3, n_c), 3.0 .* randn(rng, 3, 5))
    vel =
        hcat([0.0, 0.4, 0.1], [0.0, 0.5, -0.2], 0.4 .* randn(rng, 3, n_c), 0.8 .* randn(rng, 3, 5))
    function channel_snapshot(t, cols; npairs = 0, tidal4 = 0.0)
        params = zeros(Float32, 20)
        params[1] = t
        params[3] = 1.0f0
        params[4] = 1.0f0
        params[6] = tidal4
        params[11] = 1.0f0
        params[12] = 1.0f0
        return Snapshot(
            SnapshotHeader(Int32(length(cols)), Int32(1), Int32(1), Int32(20), params),
            Int32.(names[cols]),
            Float32.(mass[cols]),
            Float32.(pos[:, cols]),
            Float32.(vel[:, cols]),
            Float32[],
            Float32[],
            npairs,
            Int32[],
        )
    end
    stay = collect(3:(n_c + 2))
    snaps = [
        channel_snapshot(0.0, 1:n; npairs = 1),
        channel_snapshot(1.0, 1:n; npairs = 1),
        channel_snapshot(2.0, stay),
    ]
    col(name) = findfirst(==(name), names)
    bound(cols) =
        BoundSet(sort(collect(cols)), Int[], 1, :converged, (0.0, 0.0, 0.0), 0.0, 0.0, Int[])
    bsets = [bound(vcat(stay, col(1001), col(1005))), bound(vcat(stay, col(1005))), bound(1:n_c)]
    events = [
        EngineEvent(; time_nb = 0.4, kind = :kick_full, interval = 1, line = 1, name1 = 1001),
        EngineEvent(; time_nb = 0.2, kind = :kick_low, interval = 1, line = 2, name1 = 1005),
    ]
    escapers = [
        rec(1001, 1.5, 9.0),
        rec(1002, 1.5, 1.25),                    # excess 5
        rec(1003, 2.0, 0.05),                    # excess 0.2
        rec(1005, 1.5, 0.025),                   # excess 0.1
        rec(n + 2001, 1.5, 0.75),                # the centre of mass of the pair: NZERO + name of its first component
        rec(1003, 0.5, 50.0),                    # a record of the same name outside the interval: not used
    ]
    units = UnitScaling(1.0, 1000.0, 1.0, 1.0)
    b = angular_momentum_budget(snaps, bsets, units; events, escapers)
    @test b.channels == [:kick, :ejection, :evaporation, :other]
    @test size(b.l_removed_channel) == (3, 4, 3) && size(b.n_removed_channel) == (4, 3)
    @test all(iszero, b.l_removed_channel[:, :, 1:2]) && all(iszero, b.n_removed_channel[:, 1:2])
    @test b.n_removed_channel[:, 3] == [1, 3, 2, 1]
    # the terms by sequential removal, from the stored single-precision values of the second snapshot
    p64 = Float64.(Float32.(pos))
    v64 = Float64.(Float32.(vel))
    m64 = Float64.(Float32.(mass))
    groups = [[col(1001)], [col(1002), 1, 2], [col(1003), col(1005)], [col(1004)]]
    left = collect(1:n)
    L = internal_l(p64, v64, m64, left)
    for (j, g) in enumerate(groups)
        left = setdiff(left, g)
        L_next = internal_l(p64, v64, m64, left)
        @test isapprox(b.l_removed_channel[:, j, 3], L .- L_next; atol = 1e-12, rtol = 1e-9)
        L = L_next
    end
    @test isapprox(
        vec(sum(b.l_removed_channel[:, :, 3]; dims = 2)),
        b.l_removed[:, 3];
        atol = 1e-14,
        rtol = 1e-12,
    )
    # the budget itself is what it was without the records
    plain = angular_momentum_budget(snaps, bsets, units; events)
    @test plain.l_removed == b.l_removed &&
          plain.residual == b.residual &&
          plain.l_remnant == b.l_remnant
    # without records every departed star is in the last channel
    @test plain.n_removed_channel[:, 3] == [0, 0, 0, 7]
    @test isapprox(
        plain.l_removed_channel[:, 4, 3],
        plain.l_removed[:, 3];
        atol = 1e-14,
        rtol = 1e-12,
    )
    # a higher threshold moves the star with an excess of 5 and the pair (3) to evaporation
    high =
        angular_momentum_budget(snaps, bsets, units; events, escapers, ejection_energy_ratio = 6.0)
    @test high.n_removed_channel[:, 3] == [1, 0, 5, 1]
    # a formation without a kick event and a kick of zero speed are no kick: the remnant goes by its
    # energy, an excess of 36
    for kind in (:remnant_formation, :kick_zero)
        quiet =
            [EngineEvent(; time_nb = 0.4, kind, interval = 1, line = 1, name1 = 1001), events[2]]
        @test angular_momentum_budget(snaps, bsets, units; events = quiet, escapers).n_removed_channel[
            :,
            3,
        ] == [0, 4, 2, 1]
    end
    # nor is the kick of a star outside the bound set of the snapshot before it
    outside = [bound(vcat(stay, col(1005))), bsets[2], bsets[3]]
    @test angular_momentum_budget(snaps, outside, units; events, escapers).n_removed_channel[
        :,
        3,
    ] == [0, 4, 2, 1]
    # a snapshot at the time of the kick is written after it: a star bound there was bound after the kick
    at_first =
        [EngineEvent(; time_nb = 0.0, kind = :kick_full, interval = 1, line = 1, name1 = 1001)]
    @test angular_momentum_budget(snaps, bsets, units; events = at_first, escapers).n_removed_channel[
        :,
        3,
    ] == [0, 4, 2, 1]
    @test angular_momentum_budget(snaps, outside, units; events = at_first, escapers).n_removed_channel[
        :,
        3,
    ] == [1, 3, 2, 1]
    # a kick line holds ten digits, a header the exact time: a kick a rounding after the snapshot of t = 1 is
    # at that snapshot, which follows it; the star, bound at t = 0 and not at t = 1, is a kick escaper
    tied = [
        EngineEvent(;
            time_nb = 1.0 + 1e-10,
            kind = :kick_full,
            interval = 1,
            line = 1,
            name1 = 1001,
        ),
    ]
    @test angular_momentum_budget(snaps, bsets, units; events = tied, escapers).n_removed_channel[
        :,
        3,
    ] == [1, 3, 2, 1]
    # late in a run a kick one step of the mass-loss grid (2⁻¹³) after a snapshot is no tie: the star, bound
    # in that snapshot, left after the kick
    late_snaps = [
        channel_snapshot(2047.0, 1:n; npairs = 1),
        channel_snapshot(2048.0, 1:n; npairs = 1),
        channel_snapshot(2049.0, stay),
    ]
    late_sets = [bsets[1], bound(vcat(stay, col(1001), col(1005))), bsets[3]]
    late_records = [
        EscaperRecord(
            e.time_myr + 2047,
            e.mass_solar,
            e.escape_energy,
            e.velocity_kms,
            e.stellar_type,
            e.name,
            e.phi_deg,
            e.theta_deg,
            e.time_nb + 2047,
            e.kinetic_energy_nb,
            e.e_crit_nb,
            e.cluster_mass_nb,
        ) for e in escapers
    ]
    late_kick = [
        EngineEvent(;
            time_nb = 2048.0 + 2.0^-13,
            kind = :kick_full,
            interval = 1,
            line = 1,
            name1 = 1001,
        ),
    ]
    @test angular_momentum_budget(
        late_snaps,
        late_sets,
        units;
        events = late_kick,
        escapers = late_records,
    ).n_removed_channel[
        :,
        3,
    ] == [1, 3, 2, 1]
    # the record of a pair under the name of its second component (regularised again the other way round)
    swapped = [e.name == n + 2001 ? rec(n + 2002, 1.5, 0.75) : e for e in escapers]
    @test angular_momentum_budget(snaps, bsets, units; events, escapers = swapped).n_removed_channel[
        :,
        3,
    ] == b.n_removed_channel[:, 3]
    # a kick before the first snapshot is taken as one of a bound star
    early = [EngineEvent(; time_nb = -0.1, kind = :kick_full, interval = 1, line = 1, name1 = 1001)]
    @test angular_momentum_budget(snaps, outside, units; events = early, escapers).n_removed_channel[
        :,
        3,
    ] == [1, 3, 2, 1]
    # under a linearised tide the critical energy of the record enters: without one on record the
    # excess is undefined and the star is in the last channel. The same bodies as a series of a run
    # in the tide (TIDAL(4) in the headers)
    tide_snaps = [
        channel_snapshot(0.0, 1:n; npairs = 1, tidal4 = 0.02),
        channel_snapshot(1.0, 1:n; npairs = 1, tidal4 = 0.02),
        channel_snapshot(2.0, stay; tidal4 = 0.02),
    ]
    tide = angular_momentum_budget(
        tide_snaps,
        bsets,
        units;
        events,
        escapers,
        external_field = :linearised,
    )
    @test tide.n_removed_channel[:, 3] == [1, 0, 0, 6]
    @test_throws ArgumentError angular_momentum_budget(
        snaps,
        bsets,
        units;
        escapers,
        ejection_energy_ratio = 0.0,
    )

    # the file: the channel columns behind the former ones
    file = joinpath(mktempdir(), "angular_momentum.csv")
    write_angular_momentum(file, b)
    lines = filter(l -> !startswith(l, '#'), readlines(file))
    header = split(lines[1], ',')
    @test header[(end - 15):end] == vcat(
        [
            "l_removed_$(c)_$(d)" for c in (:kick, :ejection, :evaporation, :other) for
            d in (:x, :y, :z)
        ],
        ["n_removed_$(c)" for c in (:kick, :ejection, :evaporation, :other)],
    )
    last_row = split(lines[end], ',')
    @test parse.(Int, last_row[(end - 3):end]) == [1, 3, 2, 1]
    @test parse(Float64, last_row[end - 15]) ≈ b.l_removed_channel[1, 1, 3]

    # escape directions carry the excess energy
    rows = escape_directions(escapers[2:3], snaps, bsets, b)
    @test [r.excess_energy for r in rows] ≈ [5.0, 0.2]
end
