# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# Remnant of a black-hole merger (roadmap 10.13): the three fits against values that do
# not come from this implementation. The recoil routine of the engine fork at its tag
# v2026.07.28 (`kickGW.f`, functions KGWMAS and KGWSPN and the record line of KICKGW,
# run through small Fortran drivers) is an independent implementation whose coefficients
# were read against the papers; published values pin the fits where the papers print
# one. The natal spin fits are checked against the branches of `kick.F` evaluated by
# hand. The retention probability is compared with 10⁵ calls of the engine routine,
# within four standard errors of the two samples.

using StableRNGs: StableRNG

@testset "Black-hole merger remnants" begin
    nd = Nbody6Dynamics

    @testset "Remnant mass (Jiménez-Forteza et al. 2017)" begin
        # KGWMAS(m1, m2, χ1, χ2) of the engine, m1 ≥ m2
        engine = (
            ((30.0, 20.0, 0.0, 0.0), 47.761536457789013),
            ((1.0, 1.0, 0.0, 0.0), 1.9031678857113175),
            ((30.0, 20.0, 0.7, 0.3), 46.655276286111103),
            ((40.0, 10.0, -0.5, 0.9), 49.086524644497246),
            ((25.0, 25.0, 0.95, 0.95), 44.680152499419478),
        )
        for (args, expected) in engine
            @test isapprox(bh_remnant_mass(args...), expected; rtol = 1e-13)
        end
        # the paper's constant for equal masses without spins (its Eq. 22): 0.0484161
        @test isapprox(1 - bh_remnant_mass(1.0, 1.0, 0.0, 0.0) / 2, 0.0484161; atol = 5e-8)
        # radiated fraction of the planted pair of the engine test, by hand from the fit
        @test isapprox(1 - bh_remnant_mass(30.0, 20.0, 0.0, 0.0) / 50, 0.0447692708; atol = 1e-10)
        # test-particle limit: the binding energy of the Schwarzschild ISCO per unit mass
        m_small = 1.0e-6
        radiated = 1 + m_small - bh_remnant_mass(1.0, m_small, 0.0, 0.0)
        @test isapprox(radiated / m_small, 1 - 2 * sqrt(2) / 3; rtol = 1e-4)
        # and of the prograde ISCO of an extreme Kerr hole, 1 - 1/√3 (equal spins: the
        # spin-difference terms of the fit vanish)
        radiated = 1 + m_small - bh_remnant_mass(1.0, m_small, 1.0, 1.0)
        @test isapprox(radiated / m_small, 1 - 1 / sqrt(3); rtol = 2e-4)
        # either order of the bodies, the spins with their masses
        @test bh_remnant_mass(20.0, 30.0, 0.3, 0.7) == bh_remnant_mass(30.0, 20.0, 0.7, 0.3)
        # any one unit of mass
        @test isapprox(bh_remnant_mass(3.0, 2.0, 0.7, 0.3), 46.655276286111103 / 10; rtol = 1e-13)
        @test bh_remnant_mass(30, 20, 0, 0) isa Float64
        @test_throws ArgumentError bh_remnant_mass(0.0, 20.0, 0.0, 0.0)
        @test_throws ArgumentError bh_remnant_mass(30.0, -1.0, 0.0, 0.0)
        @test_throws ArgumentError bh_remnant_mass(30.0, 20.0, 1.2, 0.0)
        @test_throws ArgumentError bh_remnant_mass(30.0, 20.0, 0.0, NaN)
    end

    @testset "Remnant spin (Hofmann, Barausse & Rezzolla 2016)" begin
        # KGWSPN(q, χ1, χ2, cos θ1, cos θ2, cos θ12) of the engine
        engine = (
            ((1.0, 0.0, 0.0, 1.0, 1.0, 1.0), 0.68646),
            ((2 / 3, 0.7, 0.3, 0.5, -0.25, 0.1), 0.77434306953927545),
            ((0.25, 0.9, 0.6, -0.8, 0.3, -0.5), 0.33882966538528797),
            ((1.0, 0.95, 0.95, 1.0, 1.0, 1.0), 0.94097550458777413),
            ((0.1, 0.0, 0.8, 1.0, -1.0, -1.0), 0.25565447029668309),
            ((0.5, 0.4, 0.0, 0.0, 1.0, 0.0), 0.64531096823945999),
        )
        for (args, expected) in engine
            @test isapprox(bh_remnant_spin(args...), expected; atol = 1e-13)
        end
        # test-particle limit: the spin of the heavier hole
        @test isapprox(bh_remnant_spin(1.0e-9, 0.7, 0.3, 0.2, -0.4, 0.1), 0.7; atol = 1e-7)
        # Around the zero of the remnant spin the bracket under the square root is negative
        # (the angle correction makes it no squared norm) and KGWSPN returns zero; values of
        # the engine function at such a point and at two points beside it
        @test bh_remnant_spin(0.25, 0.85, 0.85, -0.998369, -0.407, 0.35419) == 0.0
        @test isapprox(
            bh_remnant_spin(0.25, 0.85, 0.85, -0.99, -0.407, 0.35419),
            6.3956479570457039e-2;
            atol = 1e-13,
        )
        @test isapprox(
            bh_remnant_spin(0.25, 0.85, 0.85, -0.9, -0.5, 0.2),
            2.1657137022160453e-1;
            atol = 1e-13,
        )
        r0 = bh_merger_remnant(
            32.0,
            8.0,
            0.85,
            0.85;
            cos_theta1 = -0.998369,
            cos_theta2 = -0.407,
            delta_phi = π,
        )
        @test r0.chi_remnant == 0.0
        # the natal pair of the Geneva model for 32 + 8 M☉ at Z = 0.0005 (0.85, 0.85) reaches
        # that region in 4 of 10⁴ isotropic draws: the probability has to come back
        geneva = bh_retention_probability(
            32.0,
            8.0,
            100.0;
            rng = StableRNG(1),
            n_draws = 20_000,
            spin_model = :geneva,
            metallicity = 0.0005,
        )
        @test 0 ≤ geneva.p_retained ≤ 1
        @test 0 ≤ bh_remnant_spin(1.0, 1.0, 1.0, 1.0, 1.0, 1.0) ≤ 1
        @test_throws ArgumentError bh_remnant_spin(0.0, 0.5, 0.5, 1.0, 1.0, 1.0)
        @test_throws ArgumentError bh_remnant_spin(1.5, 0.5, 0.5, 1.0, 1.0, 1.0)
        @test_throws ArgumentError bh_remnant_spin(0.5, -0.1, 0.5, 1.0, 1.0, 1.0)
        @test_throws ArgumentError bh_remnant_spin(0.5, 0.5, 0.5, 1.1, 1.0, 1.0)
        @test_throws ArgumentError bh_remnant_spin(0.5, 0.5, 0.5, 1.0, 1.0, NaN)
    end

    @testset "Recoil (Lousto et al. 2012)" begin
        # Lousto & Zlochower 2011 (DOI 10.1103/PhysRevLett.107.231102), Table I: equal masses, maximal
        # spins at 51.22° from the orbital angular momentum with opposite in-plane components: 4915.22 km/s
        hang_up = bh_recoil(1.0, 1.0, 1.0, cosd(51.22), cosd(51.22), π, 0.0)
        @test isapprox(hang_up.v_kms, 4915.22; atol = 0.02)
        @test hang_up.v_m_kms == 0.0 && isapprox(hang_up.v_perp_kms, 0.0; atol = 1e-9)
        # González et al. 2007: without spins the largest kick is 175.2 ± 11 km/s at η = 0.195 ± 0.005
        qs = range(0.05, 1.0; length = 2000)
        speeds = [bh_recoil(q, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0).v_kms for q in qs]
        v_max, i_max = findmax(speeds)
        η_max = qs[i_max] / (1 + qs[i_max])^2
        @test isapprox(v_max, 175.2; atol = 0.1)
        @test 0.190 ≤ η_max ≤ 0.200
        @test bh_recoil(1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0).v_kms == 0.0
        # the merger phase scales the term along the orbital angular momentum alone
        a = bh_recoil(0.6, 0.8, 0.5, 0.3, -0.6, 1.1, 0.0)
        b = bh_recoil(0.6, 0.8, 0.5, 0.3, -0.6, 1.1, π / 3)
        @test isapprox(b.v_par_kms, a.v_par_kms / 2; rtol = 1e-12)
        @test b.v_m_kms == a.v_m_kms && b.v_perp_kms == a.v_perp_kms
        @test isapprox(
            a.v_kms,
            sqrt(
                (a.v_m_kms + a.v_perp_kms * cosd(145))^2 +
                (a.v_perp_kms * sind(145))^2 +
                a.v_par_kms^2,
            );
            rtol = 1e-12,
        )
        # the relative azimuth enters through its cosine
        @test isapprox(
            bh_recoil(0.6, 0.8, 0.5, 0.3, -0.6, -1.1, 0.4).v_kms,
            bh_recoil(0.6, 0.8, 0.5, 0.3, -0.6, 1.1, 0.4).v_kms;
            rtol = 1e-12,
        )
        @test_throws ArgumentError bh_recoil(0.6, 0.8, 0.5, 0.3, -0.6, Inf, 0.0)
        @test_throws ArgumentError bh_recoil(0.6, 0.8, 1.5, 0.3, -0.6, 0.0, 0.0)
        @test_throws ArgumentError bh_recoil(1.2, 0.8, 0.5, 0.3, -0.6, 0.0, 0.0)
    end

    @testset "Record lines of the engine routine" begin
        # `GW remnant:` lines of KICKGW (kicktype 1) for three mergers with spins: masses, spins, the two
        # cosines, the relative azimuth and the phase as printed (six digits), then the printed terms of the
        # recoil, the remnant mass, its spin and the radiated mass
        lines = (
            (
                m = (30.0, 20.0),
                χ = (0.7, 0.3),
                cosθ = (-4.37695e-1, -3.40201e-1),
                Δφ = 2.47831,
                phase = 2.19644e-1,
                q = 6.66667e-1,
                η = 0.24,
                v_m = 107.385,
                v_perp = -56.8370,
                v_par = 1332.15,
                v = 1341.41,
                m_f = 48.031244,
                χ_f = 6.05443e-1,
                dm = 1.96876,
            ),
            (
                m = (40.0, 10.0),
                χ = (0.95, 0.2),
                cosθ = (-5.30398e-1, 4.76154e-1),
                Δφ = 1.95435,
                phase = 5.09064,
                q = 0.25,
                η = 0.16,
                v_m = 156.893,
                v_perp = -74.5683,
                v_par = 242.397,
                v = 328.785,
                m_f = 49.134621,
                χ_f = 5.42538e-1,
                dm = 8.65379e-1,
            ),
            (
                m = (25.0, 25.0),
                χ = (0.5, 0.5),
                cosθ = (-1.71179e-1, 6.76425e-1),
                Δφ = 4.65754,
                phase = 5.48090,
                q = 1.0,
                η = 0.25,
                v_m = 0.0,
                v_perp = -91.3823,
                v_par = 882.190,
                v = 886.911,
                m_f = 47.393194,
                χ_f = 7.37535e-1,
                dm = 2.60681,
            ),
        )
        for l in lines
            r = bh_merger_remnant(
                l.m...,
                l.χ...;
                cos_theta1 = l.cosθ[1],
                cos_theta2 = l.cosθ[2],
                delta_phi = l.Δφ,
                phase = l.phase,
            )
            @test isapprox(r.q, l.q; atol = 1e-6) && isapprox(r.eta, l.η; atol = 1e-6)
            @test isapprox(r.v_m_kms, l.v_m; rtol = 1e-5, atol = 1e-9)
            @test isapprox(r.v_perp_kms, l.v_perp; rtol = 1e-4)
            @test isapprox(r.v_par_kms, l.v_par; rtol = 1e-4)
            @test isapprox(r.v_kms, l.v; rtol = 1e-4)
            @test isapprox(r.m_remnant, l.m_f; rtol = 1e-6)
            @test isapprox(r.chi_remnant, l.χ_f; atol = 2e-5)
            @test isapprox(r.mass_radiated, l.dm; rtol = 1e-4)
            @test r.mass_radiated == sum(l.m) - r.m_remnant
        end
        # the bodies in the other order, each with its spin and its angle
        l = lines[1]
        direct = bh_merger_remnant(
            30.0,
            20.0,
            0.7,
            0.3;
            cos_theta1 = l.cosθ[1],
            cos_theta2 = l.cosθ[2],
            delta_phi = l.Δφ,
            phase = l.phase,
        )
        exchanged = bh_merger_remnant(
            20.0,
            30.0,
            0.3,
            0.7;
            cos_theta1 = l.cosθ[2],
            cos_theta2 = l.cosθ[1],
            delta_phi = l.Δφ,
            phase = l.phase,
        )
        @test exchanged == direct
        # defaults: spins along the orbital angular momentum
        aligned = bh_merger_remnant(30.0, 20.0, 0.7, 0.3)
        @test aligned.v_par_kms == 0.0
        @test aligned.m_remnant == bh_remnant_mass(30.0, 20.0, 0.7, 0.3)
        @test aligned.chi_remnant == bh_remnant_spin(2 / 3, 0.7, 0.3, 1.0, 1.0, 1.0)
        # the planted pair of the engine test: kick 107.385 km/s, remnant spin 0.663874
        planted = bh_merger_remnant(30.0, 20.0, 0.0, 0.0)
        @test isapprox(planted.v_kms, 107.385; atol = 5e-4) &&
              isapprox(planted.chi_remnant, 0.663874; atol = 1e-6)
    end

    @testset "Natal spins (Belczynski et al. 2020 as in kick.F)" begin
        @test BH_NATAL_SPIN_MODELS == (:zero, :fuller, :mesa, :geneva)
        # black-hole mass of a CO-core mass under the direct-collapse estimate of the module
        m_of(mco) = (mco + 0.35) * 0.9 / 0.773
        geneva = (
            (0.0005, 20.0, 0.85),
            (0.0005, 32.0, 0.85),
            (0.0005, 35.0, 0.586),
            (0.0005, 39.0, 0.25),
            (0.0005, 60.0, 0.25),
            (0.001, 10.0, 0.85),
            (0.001, 20.0, 0.674),
            (0.002, 30.0, 0.0),
            (0.004, 34.0, 0.586),
            (0.006, 40.0, 0.25),
            (0.01, 20.0, 0.498),
            (0.02, 25.0, 0.13),
            (0.02, 16.0, 0.85),
        )
        for (z, mco, expected) in geneva
            @test isapprox(bh_natal_spin(:geneva, m_of(mco), z), expected; atol = 1e-12)
        end
        mesa = (
            (0.0005, 20.0, 0.105),
            (0.0005, 80.0, 0.045),
            (0.001, 10.0, 0.126),
            (0.001, 12.0, 0.1412),
            (0.001, 12.2, 0.14182),
            (0.002, 20.0, 0.127),
            (0.002, 90.0, 0.0),
            (0.004, 20.0, 0.093),
            (0.01, 20.0, 0.083),
            (0.02, 80.0, 0.0),
        )
        for (z, mco, expected) in mesa
            @test isapprox(bh_natal_spin(:mesa, m_of(mco), z), expected; atol = 1e-12)
        end
        @test bh_natal_spin(:zero, 30.0, 0.001) == 0.0
        @test bh_natal_spin(:fuller, 30.0, 0.001) == 0.01
        # the factor scales the CO-core mass
        @test bh_natal_spin(:mesa, m_of(20.0), 0.0005; mco_factor = 0.5) ≈ -0.0010 * 10.0 + 0.125
        @test_throws ArgumentError bh_natal_spin(:gauss, 30.0, 0.001)
        @test_throws ArgumentError bh_natal_spin(:mesa, 0.0, 0.001)
        @test_throws ArgumentError bh_natal_spin(:mesa, 30.0, -0.001)
        @test_throws ArgumentError bh_natal_spin(:mesa, 30.0, 0.001; mco_factor = 0.0)
    end

    @testset "Retention probability" begin
        # 10⁵ calls of KICKGW for 30 + 20 M☉ with spins 0.7 and 0.3 (engine generator, seed 20261206):
        # fractions below 300 and 1000 km/s, quantiles of the kick, means and scatter of the remnant
        n = 100_000
        engine = (
            p300 = 0.16741,
            p1000 = 0.67530,
            median = 738.559,
            q05 = 169.092,
            q95 = 1591.450,
            m_mean = 47.696023,
            m_sd = 0.383985,
            χ_mean = 0.691530,
            χ_sd = 0.097786,
        )
        se(p) = sqrt(2 * p * (1 - p) / n)          # two samples of n
        low = bh_retention_probability(
            30.0,
            20.0,
            300.0;
            rng = StableRNG(1013),
            n_draws = n,
            chi1 = 0.7,
            chi2 = 0.3,
        )
        high = bh_retention_probability(
            30.0,
            20.0,
            1000.0;
            rng = StableRNG(1013),
            n_draws = n,
            chi1 = 0.7,
            chi2 = 0.3,
        )
        @test abs(low.p_retained - engine.p300) ≤ 4 * se(engine.p300)
        @test abs(high.p_retained - engine.p1000) ≤ 4 * se(engine.p1000)
        @test isapprox(
            low.standard_error,
            sqrt(low.p_retained * (1 - low.p_retained) / n);
            rtol = 1e-12,
        )
        @test abs(low.v_median_kms - engine.median) ≤ 15.0
        @test abs(low.v_q05_kms - engine.q05) ≤ 7.0
        @test abs(low.v_q95_kms - engine.q95) ≤ 25.0
        @test abs(low.m_remnant_mean - engine.m_mean) ≤ 4 * engine.m_sd * sqrt(2 / n)
        @test abs(low.chi_remnant_mean - engine.χ_mean) ≤ 4 * engine.χ_sd * sqrt(2 / n)
        @test (low.chi1, low.chi2, low.n_draws) == (0.7, 0.3, n)
        # one stream, one sample: the same draws whatever the escape speed
        @test (low.v_median_kms, low.m_remnant_mean) == (high.v_median_kms, high.m_remnant_mean)

        # the draws in the documented order: cos θ1, cos θ2, relative azimuth, phase
        rng = StableRNG(7)
        speeds = map(1:500) do _
            c1, c2 = 2rand(rng) - 1, 2rand(rng) - 1
            Δφ, phase = 2π * rand(rng), 2π * rand(rng)
            bh_recoil(0.5, 0.6, 0.9, c1, c2, Δφ, phase).v_kms
        end
        follow = rand(rng)
        rng = StableRNG(7)
        r = bh_retention_probability(40.0, 20.0, 400.0; rng, n_draws = 500, chi1 = 0.6, chi2 = 0.9)
        @test r.p_retained == count(<(400.0), speeds) / 500
        @test r.v_median_kms == sort(speeds)[250]
        @test r.v_q05_kms == sort(speeds)[25] && r.v_q95_kms == sort(speeds)[475]
        # the nearest-rank rule at small samples
        for n_small in (1, 3, 15)
            rng_small = StableRNG(7)
            few = sort(speeds[1:n_small])
            got = bh_retention_probability(
                40.0,
                20.0,
                400.0;
                rng = rng_small,
                n_draws = n_small,
                chi1 = 0.6,
                chi2 = 0.9,
            )
            rank(p) = few[clamp(ceil(Int, p * n_small), 1, n_small)]
            @test (got.v_q05_kms, got.v_median_kms, got.v_q95_kms) ==
                  (rank(0.05), rank(0.5), rank(0.95))
        end
        @test rand(rng) == follow
        # the lighter body named first: its spin stays with it
        rng = StableRNG(7)
        swapped =
            bh_retention_probability(20.0, 40.0, 400.0; rng, n_draws = 500, chi1 = 0.9, chi2 = 0.6)
        @test swapped == r

        # without spins the kick is the mass-asymmetry term: retained or not, no scatter
        zero_in = bh_retention_probability(
            30.0,
            20.0,
            120.0;
            rng = StableRNG(1),
            n_draws = 200,
            spin_model = :zero,
        )
        zero_out = bh_retention_probability(
            30.0,
            20.0,
            100.0;
            rng = StableRNG(1),
            n_draws = 200,
            spin_model = :zero,
        )
        @test zero_in.p_retained == 1.0 && zero_out.p_retained == 0.0
        @test zero_in.standard_error == 0.0 && zero_in.chi1 == 0.0 && zero_in.chi2 == 0.0
        @test zero_out.standard_error == 0.0
        # nothing stays at an escape speed of zero, also a remnant without recoil
        @test bh_retention_probability(
            30.0,
            30.0,
            0.0;
            rng = StableRNG(1),
            n_draws = 10,
            spin_model = :zero,
        ).p_retained == 0.0
        @test isapprox(zero_in.v_median_kms, 107.385; atol = 5e-4) &&
              zero_in.v_q05_kms == zero_in.v_q95_kms
        @test isapprox(zero_in.m_remnant_mean, 47.761536457789013; rtol = 1e-12)

        # aligned spins: no term along the orbital angular momentum, one number per draw
        rng = StableRNG(3)
        al = bh_retention_probability(
            30.0,
            20.0,
            150.0;
            rng,
            n_draws = 50,
            orientation = :aligned,
            chi1 = 0.7,
            chi2 = 0.3,
        )
        expected = bh_recoil(2 / 3, 0.7, 0.3, 1.0, 1.0, 0.0, 0.0).v_kms
        @test isapprox(al.v_median_kms, expected; rtol = 1e-12) && al.v_q05_kms ≈ al.v_q95_kms
        @test al.p_retained == (expected < 150.0 ? 1.0 : 0.0)
        reference = StableRNG(3)
        foreach(_ -> rand(reference), 1:50)
        @test rand(rng) == rand(reference)

        # natal spins of the model, heavier body first: 0.0005 puts the MESA fit on its first branch
        natal = bh_retention_probability(
            20.0,
            30.0,
            50.0;
            rng = StableRNG(5),
            n_draws = 10,
            spin_model = :mesa,
            metallicity = 0.0005,
        )
        @test natal.chi1 == bh_natal_spin(:mesa, 30.0, 0.0005) &&
              natal.chi2 == bh_natal_spin(:mesa, 20.0, 0.0005)

        @test_throws ArgumentError bh_retention_probability(30.0, 20.0, -1.0; rng = StableRNG(1))
        @test_throws ArgumentError bh_retention_probability(
            30.0,
            20.0,
            50.0;
            rng = StableRNG(1),
            n_draws = 0,
        )
        @test_throws ArgumentError bh_retention_probability(
            30.0,
            20.0,
            50.0;
            rng = StableRNG(1),
            orientation = :planar,
        )
        @test_throws ArgumentError bh_retention_probability(
            30.0,
            20.0,
            50.0;
            rng = StableRNG(1),
            spin_model = :gauss,
        )
        @test_throws ArgumentError bh_retention_probability(
            30.0,
            20.0,
            50.0;
            rng = StableRNG(1),
            chi1 = 1.5,
        )
    end

    @testset "Retention of the recorded mergers" begin
        merger(; kw...) = nd.GWMergerRow(;
            t_merge_nb = 10.0,
            t_merge_myr = 2.0,
            name1 = 1,
            name2 = 2,
            kstar1 = 14,
            kstar2 = 14,
            pair_class = :bhbh,
            m1_msun = 20.0,
            m2_msun = 30.0,
            m_remnant_msun = 47.7,
            mass_lost_msun = 2.3,
            channel = :binary,
            a_trigger_au = NaN,
            e_trigger = NaN,
            q_peri_trigger_rs = NaN,
            trigger_kind = :unknown,
            v_kick_kms = 107.4,
            spin1 = NaN,
            spin2 = NaN,
            v_esc_kms = NaN,
            retained = false,
            e_at_fref_hi = NaN,
            generation = 1,
            span_primordial = false,
            chi_remnant = NaN,
            mass_radiated_msun = NaN,
            kick_option = 1,
            bh_spin_option = 5,
            v_esc_cluster_kms = 300.0,
            kw...,
        )
        same_result(row, r) =
            (
                row.chi1,
                row.chi2,
                row.p_retained,
                row.standard_error,
                row.v_median_kms,
                row.v_q05_kms,
                row.v_q95_kms,
            ) == (
                r.chi1,
                r.chi2,
                r.p_retained,
                r.standard_error,
                r.v_median_kms,
                r.v_q05_kms,
                r.v_q95_kms,
            ) &&
            row.m_remnant_mean_msun == r.m_remnant_mean &&
            row.chi_remnant_mean == r.chi_remnant_mean

        # A first-generation merger with stored spins: the natal models by orientation, then the stored spins,
        # all from one stream in that order
        first_gen = merger(; spin1 = 0.3, spin2 = 0.7)
        rows = bh_merger_retention(
            [first_gen];
            rng = StableRNG(21),
            metallicity = 0.0005,
            n_draws = 400,
            spin_models = (:zero, :mesa),
        )
        @test [(r.spin_model, r.orientation) for r in rows] == [
            (:zero, :isotropic),
            (:zero, :aligned),
            (:mesa, :isotropic),
            (:mesa, :aligned),
            (:recorded, :isotropic),
        ]
        rng = StableRNG(21)
        for (row, (model, orientation)) in zip(
            rows,
            ((:zero, :isotropic), (:zero, :aligned), (:mesa, :isotropic), (:mesa, :aligned)),
        )
            r = bh_retention_probability(
                20.0,
                30.0,
                300.0;
                rng,
                n_draws = 400,
                spin_model = model,
                orientation,
                metallicity = 0.0005,
            )
            @test same_result(row, r)
        end
        r = bh_retention_probability(20.0, 30.0, 300.0; rng, n_draws = 400, chi1 = 0.3, chi2 = 0.7)
        @test same_result(rows[5], r)
        # the stored spins stay with their bodies: 0.7 belongs to the hole of 30 M☉, named first in the row
        @test (rows[5].chi1, rows[5].chi2) == (0.7, 0.3)
        @test rows[3].chi1 == bh_natal_spin(:mesa, 30.0, 0.0005) &&
              rows[3].chi2 == bh_natal_spin(:mesa, 20.0, 0.0005)
        @test all(
            r ->
                (r.t_merge_myr, r.name1, r.name2, r.m1_msun, r.m2_msun, r.generation) ==
                (2.0, 1, 2, 20.0, 30.0, 1) &&
                (r.v_esc_cluster_kms, r.v_kick_kms, r.kick_option, r.upper_limit) ==
                (300.0, 107.4, 1, false),
            rows,
        )
        # without spins the kick of 30 + 20 M☉ is 107.4 km/s: retained below 300 km/s in every draw
        @test rows[1].p_retained == 1.0 && rows[2].p_retained == 1.0
        # default models and orientations: four by two, and the stored spins
        @test length(
            bh_merger_retention([first_gen]; rng = StableRNG(1), metallicity = 0.001, n_draws = 5),
        ) == 9

        # A later generation: the stored spins alone; an upper limit in a run without recoil
        later = merger(; generation = 2, spin1 = 0.69, spin2 = 0.1, kick_option = -2)
        only_row = only(
            bh_merger_retention([later]; rng = StableRNG(2), metallicity = 0.001, n_draws = 50),
        )
        @test only_row.spin_model === :recorded && only_row.upper_limit && only_row.generation == 2
        @test (only_row.chi1, only_row.chi2) == (0.1, 0.69)
        kicked = merger(; generation = 2, spin1 = 0.69, spin2 = 0.1, kick_option = 1)
        @test !only(
            bh_merger_retention([kicked]; rng = StableRNG(2), metallicity = 0.001, n_draws = 50),
        ).upper_limit
        @test isempty(
            bh_merger_retention(
                [merger(; generation = 2)];
                rng = StableRNG(2),
                metallicity = 0.001,
                n_draws = 5,
            ),
        )

        # No escape speed: no probability, the kicks all the same, and the same stream for what follows
        blind = merger(; spin1 = 0.3, spin2 = 0.7, v_esc_cluster_kms = NaN)
        pair = bh_merger_retention(
            [blind, first_gen];
            rng = StableRNG(21),
            metallicity = 0.0005,
            n_draws = 400,
            spin_models = (:mesa,),
        )
        seen = bh_merger_retention(
            [first_gen, first_gen];
            rng = StableRNG(21),
            metallicity = 0.0005,
            n_draws = 400,
            spin_models = (:mesa,),
        )
        @test length(pair) == 6 &&
              all(r -> isnan(r.p_retained) && isnan(r.standard_error), pair[1:3])
        @test [r.v_median_kms for r in pair] == [r.v_median_kms for r in seen]
        @test [r.p_retained for r in pair[4:6]] == [r.p_retained for r in seen[4:6]]
        @test isnan(pair[1].v_esc_cluster_kms)

        # skipped mergers take nothing from the stream
        mixed =
            [merger(; kstar1 = 13), merger(; m1_msun = NaN), merger(; generation = 2), first_gen]
        after_skips = bh_merger_retention(
            mixed;
            rng = StableRNG(21),
            metallicity = 0.0005,
            n_draws = 400,
            spin_models = (:zero, :mesa),
        )
        @test [(r.spin_model, r.p_retained, r.v_median_kms) for r in after_skips] == [(r.spin_model, r.p_retained, r.v_median_kms) for r in rows]
        # a first-generation merger in a run without recoil is no upper limit; a negative spin
        # of the record is taken as zero
        unkicked = only(
            bh_merger_retention(
                [merger(; kick_option = -2, spin1 = -0.2, spin2 = 0.4)];
                rng = StableRNG(1),
                metallicity = 0.001,
                n_draws = 5,
                spin_models = (),
            ),
        )
        @test !unkicked.upper_limit && (unkicked.chi1, unkicked.chi2) == (0.4, 0.0)
        # Before the engine tag with the remnant line the spins of the catalogue are the
        # remnant's, written twice: no row from them
        old_tag = merger(;
            spin1 = 0.7,
            spin2 = 0.7,
            kick_option = nd.KICK_OPTION_ABSENT,
            bh_spin_option = -1,
        )
        old_rows = bh_merger_retention(
            [old_tag];
            rng = StableRNG(1),
            metallicity = 0.001,
            n_draws = 5,
            spin_models = (:zero,),
        )
        @test [r.spin_model for r in old_rows] == [:zero, :zero]
        @test isempty(
            bh_merger_retention(
                [
                    merger(;
                        generation = 2,
                        spin1 = 0.7,
                        spin2 = 0.7,
                        kick_option = nd.KICK_OPTION_ABSENT,
                    ),
                ];
                rng = StableRNG(1),
                metallicity = 0.001,
                n_draws = 5,
            ),
        )

        # Pairs that are not two black holes and records without masses give no rows
        @test isempty(
            bh_merger_retention(
                [merger(; kstar1 = 13)];
                rng = StableRNG(3),
                metallicity = 0.001,
                n_draws = 5,
            ),
        )
        @test isempty(
            bh_merger_retention(
                [merger(; m1_msun = NaN)];
                rng = StableRNG(3),
                metallicity = 0.001,
                n_draws = 5,
            ),
        )
        @test isempty(
            bh_merger_retention(nd.GWMergerRow[]; rng = StableRNG(3), metallicity = 0.001),
        )
        # a stored spin above one (a tag that printed it so) is taken as one
        capped = only(
            bh_merger_retention(
                [merger(; generation = 3, spin1 = 1.2, spin2 = 0.4)];
                rng = StableRNG(4),
                metallicity = 0.001,
                n_draws = 5,
            ),
        )
        @test (capped.chi1, capped.chi2) == (0.4, 1.0)

        @test_throws ArgumentError bh_merger_retention(
            [first_gen];
            rng = StableRNG(1),
            metallicity = 0.001,
            spin_models = (:gauss,),
        )
        @test_throws ArgumentError bh_merger_retention(
            [first_gen];
            rng = StableRNG(1),
            metallicity = 0.001,
            orientations = (:planar,),
        )
        @test_throws ArgumentError bh_merger_retention(
            [first_gen];
            rng = StableRNG(1),
            metallicity = 0.001,
            n_draws = 0,
        )
        @test_throws ArgumentError bh_merger_retention(
            [first_gen];
            rng = StableRNG(1),
            metallicity = -0.001,
        )

        path = write_bh_merger_retention(joinpath(mktempdir(), "bh_merger_retention.csv"), rows)
        lines = readlines(path)
        @test first(lines) == join(fieldnames(BHMergerRetentionRow), ",")
        @test length(lines) == 6 &&
              all(l -> count(==(','), l) == fieldcount(BHMergerRetentionRow) - 1, lines)
        @test occursin(",recorded,isotropic,0.7,0.3,", lines[6])
    end
end
