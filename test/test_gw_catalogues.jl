# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# Gravitational-wave catalogues: pair classes, the Peters track, band
# residence against the circular closed forms, the state after GW decay, and
# the compact-binary, escaped-binary and merger rows of a synthetic event log.

using StableRNGs: StableRNG

@testset "GW catalogues" begin
    nd = Nbody6Dynamics

    @testset "Pair classes" begin
        @test nd.pair_class(14, 14) === :bhbh
        @test nd.pair_class(14, 13) === :bhns
        @test nd.pair_class(13, 14) === :bhns
        @test nd.pair_class(13, 13) === :nsns
        @test nd.pair_class(11, 14) === :bhwd
        @test nd.pair_class(13, 12) === :nswd
        @test nd.pair_class(10, 12) === :wdwd
        @test nd.pair_class(14, 1) === :bh_star
        @test nd.pair_class(4, 13) === :ns_star
        @test nd.pair_class(11, 0) === :wd_star
        @test nd.pair_class(0, 9) === :star_star
        @test nd.pair_class(KSTAR_ABSENT, 14) === :unknown
        @test nd.pair_class(14, 15) === :unknown
    end

    @testset "Peters track" begin
        g(e) = e^(12 / 19) * (1 + 121 * e^2 / 304)^(870 / 2299) / (1 - e^2)
        @test nd.peters_semi_major_axis(0.3, 0.9, 0.9) == 0.3
        @test nd.peters_semi_major_axis(0.2, 0.0, 0.0) == 0.2
        @test nd.peters_semi_major_axis(1.0, 0.9, 0.5) ≈ g(0.5) / g(0.9) rtol = 1e-12
        @test nd.peters_semi_major_axis(1.0, 0.9, 0.0) == 0.0
        @test_throws ArgumentError nd.peters_semi_major_axis(1.0, 0.5, 0.6)
        @test_throws ArgumentError nd.peters_semi_major_axis(1.0, 0.5, -0.1)
        @test_throws ArgumentError nd.peters_semi_major_axis(1.0, 1.0, 0.5)
        @test_throws ArgumentError nd.peters_semi_major_axis(0.0, 0.5, 0.1)
        @test_throws ArgumentError nd.peters_semi_major_axis(1.0, 0.0, 0.1)
    end

    @testset "Band residence, circular references" begin
        # 30 + 30 M☉, f₂₂: τ(f) = (5/256)(G𝓜/c³)^{−5/3}(πf)^{−8/3}
        b = nd.band_residence(30, 30, 0.1, 0.0, 1e-4, 1e-1)
        @test b.t_in_yr ≈ 5.905668e8 rtol = 1e-4
        @test b.t_out_yr ≈ 5.947063e8 rtol = 1e-4
        @test !b.above_lo && !b.above_hi
        # a₀ of f₂₂ = 10⁻⁴ Hz, rounded down: already in band
        @test gw_frequency(30, 30, 0.02888433, 0.0) ≈ 1e-4 rtol = 1e-6
        b = nd.band_residence(30, 30, 0.02888433, 0.0, 1e-4, 1e-1)
        @test b.t_in_yr == 0
        @test b.above_lo && !b.above_hi
        @test b.t_out_yr ≈ 4.1395e6 rtol = 1e-3
        # Coalescence times from f₂₂ = 10⁻³ and 10⁻² Hz
        @test gw_frequency(30, 30, 0.0062229403, 0.0) ≈ 1e-3 rtol = 1e-6
        @test gw_inspiral_time(30, 30, 0.0062229403, 0.0) ≈ 8918.36 rtol = 1e-4
        @test gw_frequency(30, 30, 0.0013406918, 0.0) ≈ 1e-2 rtol = 1e-6
        @test gw_inspiral_time(30, 30, 0.0013406918, 0.0) ≈ 19.214 rtol = 1e-3
        @test chirp_mass(30, 30) ≈ 26.1165 rtol = 1e-4
        @test nd._gwcat_fdot_circular(26.1165, 1e-3) ≈ 1.33242e-15 rtol = 1e-4
        # Above both edges
        b = nd.band_residence(30, 30, 1e-5, 0.0, 1e-4, 1e-1)
        @test b.above_lo && b.above_hi && b.t_in_yr == 0 && b.t_out_yr == 0
        @test_throws ArgumentError nd.band_residence(30, 30, 0.1, 0.0, 1e-1, 1e-4)
        @test_throws ArgumentError nd.band_residence(30, 30, 0.1, 0.0, 0.0, 1e-1)
        @test_throws ArgumentError nd.band_residence(
            30,
            30,
            0.1,
            0.0,
            1e-4,
            1e-1;
            definition = :none,
        )
    end

    @testset "Eccentric track and the state after GW decay" begin
        T = gw_inspiral_time(30, 30, 0.1, 0.9)
        b = nd.band_residence(30, 30, 0.1, 0.9, 1e-3, 1e-1)
        r = eccentricity_at_frequency(30, 30, 0.1, 0.9, 1e-3)
        a_f = nd.peters_semi_major_axis(0.1, 0.9, r.e)
        @test b.t_in_yr + gw_inspiral_time(30, 30, a_f, r.e) ≈ T rtol = 1e-8
        @test 0 < b.t_in_yr < b.t_out_yr < T
        @test !b.above_lo && !b.above_hi

        a, e = nd.eccentricity_after(30, 30, 0.1, 0.9, 0.3T)
        @test gw_inspiral_time(30, 30, a, e) ≈ 0.7T rtol = 1e-8
        @test a == nd.peters_semi_major_axis(0.1, 0.9, e)
        @test 0 < e < 0.9
        @test nd.eccentricity_after(30, 30, 0.1, 0.9, 0.0) == (0.1, 0.9)
        @test all(isnan, nd.eccentricity_after(30, 30, 0.1, 0.9, T))
        @test all(isnan, nd.eccentricity_after(30, 30, 0.1, 0.9, 1.01T))
        T₀ = gw_inspiral_time(30, 30, 0.1, 0.0)
        a, e = nd.eccentricity_after(30, 30, 0.1, 0.0, 0.3T₀)
        @test e == 0.0
        @test a ≈ 0.1 * 0.7^(1 / 4) rtol = 1e-12
        @test_throws ArgumentError nd.eccentricity_after(30, 30, 0.1, 0.9, -1.0)
    end

    @testset "Catalogues of a synthetic log" begin
        tstar, rbar, vstar = 0.2, 1.0, 5.0
        au_per_nb = 206264.806
        evlog = BinaryEventLog()
        # Applied Peters steps of the pair (7, 3), name 3 the heavier component
        decay(t, semi, ecc) = GWEvent(;
            line = 1,
            interval = 1,
            time_nb = t,
            kind = :gw_ksint,
            res = 1,
            name1 = 7,
            name2 = 3,
            kstar1 = 14,
            kstar2 = 14,
            m1_msun = 20.0,
            m2_msun = 30.0,
            ecc = ecc,
            semi_nb = semi,
            gamma = 0.01,
            t_orb_nb = 1e-6,
            t_gr_nb = 10.0,
        )
        push!(evlog.gw, decay(200.0, 1e-10, 0.01))
        push!(evlog.gw, decay(100.0, 1e-7, 0.5))
        # A decay record with an absent type is dropped
        push!(
            evlog.gw,
            GWEvent(;
                line = 2,
                interval = 1,
                time_nb = 150.0,
                kind = :gw_tides,
                name1 = 7,
                name2 = 3,
                kstar2 = 14,
                m1_msun = 20.0,
                m2_msun = 30.0,
                ecc = 0.4,
                semi_nb = 1e-8,
            ),
        )
        push!(
            evlog.ks,
            KSEvent(;
                line = 3,
                interval = 1,
                time_nb = 50.0,
                kind = :ks_new_compact,
                name1 = 7,
                name2 = 3,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 20.0,
                m2_msun = 30.0,
                ecc = 0.3,
                semi_nb = 2e-7,
                gamma = 0.2,
            ),
        )
        push!(
            evlog.gw,
            GWEvent(;
                line = 4,
                interval = 1,
                time_nb = 250.0,
                kind = :gw_recoil,
                time_myr = 250.0 * tstar,
                name1 = 3,
                name2 = 7,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 30.0,
                m2_msun = 20.0,
                spin1 = 0.7,
                spin2 = 0.7,
                v_kick_kms = 100.0,
                v_esc_kms = 50.0,
            ),
        )
        push!(
            evlog.escape,
            BinaryEscapeEvent(;
                line = 5,
                interval = 1,
                time_nb = 250.5,
                kind = :binary_escape,
                name1 = 7,
                name2 = 3,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 20.0,
                m2_msun = 30.0,
                semi_nb = 1e-7,
                ecc = 0.5,
                eb_nb = -1.0,
                period_d = 1.0,
                v_nb = 2.0,
                r_nb = 3.0,
            ),
        )
        span = BinarySpan(;
            name1 = 3,
            name2 = 7,
            primordial = true,
            hierarchy_outer = false,
            origin = :primordial,
            origin_sublabel = :none,
            mixed = false,
            t_form_nb = 40.0,
            t_end_nb = 250.0,
            t_form_myr = 40.0 * tstar,
            t_end_myr = 250.0 * tstar,
            left_censored = false,
            right_censored = false,
            end_class = :gw_merger,
            n_ks_episodes = 1,
            n_gaps_merged = 0,
            max_gap_nb = 0.0,
            ks_time_fraction = 1.0,
            in_chain_count = 0,
            hierarchy_flag = false,
            outer_partner_name = 0,
            ecc_form = 0.3,
            semi_form_nb = 2e-7,
            period_form_d = NaN,
            eb_form_nb = NaN,
            m1_form_msun = 30.0,
            m2_form_msun = 20.0,
            kstar1_form = 14,
            kstar2_form = 14,
            kstar_cm_form = 0,
            r_cm_form_nb = NaN,
            gamma_form = 0.2,
            ecc_end = NaN,
            semi_end_nb = NaN,
            period_end_d = NaN,
            eb_end_nb = NaN,
            m1_end_msun = NaN,
            m2_end_msun = NaN,
            kstar1_end = KSTAR_ABSENT,
            kstar2_end = KSTAR_ABSENT,
            kstar_cm_end = KSTAR_ABSENT,
            r_cm_end_nb = NaN,
            gamma_end = NaN,
            line_form = 3,
            line_end = 0,
        )
        # One bev.82 record of the pair: a = 10^{log₁₀(a/R☉)} R☉ with the engine's R☉ = 6.955×10¹⁰ cm (units.f)
        a_bev = 1e-7 * au_per_nb
        bev = BinaryEvolutionSnapshot(
            120.0 * tstar,
            1,
            [
                BinaryRecord(
                    120.0,
                    1,
                    2,
                    7,
                    3,
                    14,
                    14,
                    0,
                    0.1,
                    0.4,
                    0.0,
                    log10(a_bev * (1.495978707e13 / 6.955e10)),
                    20.0,
                    30.0,
                    ntuple(_ -> 0.0, 18)...,
                ),
            ],
        )

        # Compact-binary catalogue
        rows = nd.compact_binary_catalogue(
            evlog,
            [span];
            tstar_myr = tstar,
            rbar_pc = rbar,
            binary_evo = [bev],
        )
        @test length(rows) == 4
        @test [r.time_nb for r in rows] == [50.0, 100.0, 120.0, 200.0]
        @test [r.record_source for r in rows] == [:ns_bh_binary, :gw_decay, :bev82, :gw_decay]
        for r in rows
            @test (r.name1, r.name2) == (3, 7)
            @test (r.m1_msun, r.m2_msun) == (30.0, 20.0)
            @test r.q ≤ 1
            @test r.pair_class === :bhbh
            @test r.channel === :primordial
            @test r.span_origin === :primordial
            @test r.time_myr == r.time_nb * tstar
            @test r.t_merge_abs_myr == r.time_myr + r.t_gw_peters_myr
            @test isfinite(r.t_gw_peters_myr)
        end
        @test rows[1].a_au ≈ 2e-7 * au_per_nb rtol = 1e-14
        @test rows[2].a_au ≈ 1e-7 * au_per_nb rtol = 1e-14
        @test rows[3].a_au ≈ a_bev rtol = 1e-12
        @test rows[2].mchirp_msun ≈ chirp_mass(30, 20) rtol = 1e-14
        @test rows[2].t_gw_peters_myr ≈ gw_inspiral_time(30, 20, 1e-7 * au_per_nb, 0.5) / 1e6 rtol =
            1e-14
        @test rows[2].tgr_engine_nb == 10.0
        @test isnan(rows[1].tgr_engine_nb) && isnan(rows[3].gamma_pert)
        @test rows[1].flag_perturbed_no_brake && !rows[2].flag_perturbed_no_brake
        # The last decay record lies inside 25 Schwarzschild radii: post-Newtonian regime, above the band
        @test rows[4].flag_pn_regime && rows[4].above_band_hi
        @test isnan(rows[4].e_at_fref_lo) && 0 < rows[4].e_at_fref_hi < 0.01

        # Escaped-binary catalogue
        escaped =
            nd.escaped_binary_catalogue(evlog; tstar_myr = tstar, rbar_pc = rbar, vstar_kms = vstar)
        @test length(escaped) == 1
        x = only(escaped)
        @test (x.name1, x.name2) == (3, 7)
        @test x.escape_mode === :gw_recoil
        @test x.flag_kept_in_sim
        @test x.r_esc_pc == 3.0 * rbar && x.v_esc_kms == 2.0 * vstar
        @test x.t_merge_abs_myr == x.t_esc_myr + x.t_gw_peters_myr
        @test isnan(x.e_now) && isnan(x.t_to_merge_from_now_myr)
        escapers = [EscaperRecord(250.5 * tstar, 20.0, 0.0, 10.0, 14, 7, 0.0, 0.0)]
        x = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers,
            ),
        )
        @test !x.flag_kept_in_sim
        # the engine lists a removed pair under the name of its centre of mass
        as_logged = evlog.escape[end]
        evlog.escape[end] = BinaryEscapeEvent(;
            (
                k => getfield(as_logged, k) for
                k in fieldnames(BinaryEscapeEvent) if k !== :name_cm
            )...,
            name_cm = 10007,
        )
        by_cm = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [EscaperRecord(250.5 * tstar, 50.0, 0.0, 10.0, 14, 10007, 0.0, 0.0)],
            ),
        )
        @test !by_cm.flag_kept_in_sim
        other = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [EscaperRecord(250.5 * tstar, 50.0, 0.0, 10.0, 14, 10008, 0.0, 0.0)],
            ),
        )
        @test other.flag_kept_in_sim
        # the two escape times are printed to six digits each: equal within 2×10⁻⁵
        at(t_myr) = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [EscaperRecord(t_myr, 50.0, 0.0, 10.0, 14, 10007, 0.0, 0.0)],
            ),
        )
        @test !at(250.5 * tstar * (1 + 8.0e-6)).flag_kept_in_sim
        @test at(250.5 * tstar * (1 + 1.0e-4)).flag_kept_in_sim
        # The line of an escaping hierarchy names the inner pair and no centre of mass; esc.11
        # lists the hierarchy under the negative name of its centre of mass
        evlog.escape[end] = BinaryEscapeEvent(;
            (k => getfield(as_logged, k) for k in fieldnames(BinaryEscapeEvent) if k !== :kind)...,
            kind = :hierarchy_escape,
        )
        in_hierarchy(name) = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [EscaperRecord(250.5 * tstar, 60.0, 0.0, 10.0, 14, name, 0.0, 0.0)],
            ),
        )
        @test !in_hierarchy(-10007).flag_kept_in_sim
        @test in_hierarchy(10008).flag_kept_in_sim
        evlog.escape[end] = as_logged
        # for the line of a pair a negative name at that time is another system's
        @test only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [EscaperRecord(250.5 * tstar, 60.0, 0.0, 10.0, 14, -10007, 0.0, 0.0)],
            ),
        ).flag_kept_in_sim
        x = only(
            nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                t_now_myr = 250.5 * tstar + 0.1,
            ),
        )
        @test x.e_now < x.e && x.a_now_au < x.a_au
        @test x.t_to_merge_from_now_myr ≈ x.t_gw_peters_myr - 0.1 rtol = 1e-6

        # GW-merger catalogue
        coal(t, n1, n2) = CoalescenceRecord(;
            channel = :binary,
            iqcoll = 0,
            time_nb = t,
            name1 = n1,
            name2 = n2,
            kstar1 = 14,
            kstar2 = 14,
            kstar_product = 14,
            mass1_bse_msun = 30.0,
            mass2_bse_msun = 20.0,
            separation_nb = 1e-10,
            eccentricity = 0.0,
            semi_major_axis_nb = 1e-10,
            binding_energy_nb = -1.0,
            tidal_potential_correction_nb = 0.0,
            period_d = 1e-6,
            mass1_msun = 30.0,
            mass2_msun = 20.0,
            mass_product_msun = 50.0,
            mass_lost_msun = 0.0,
            radius_survivor_rsun = 1e-5,
            collision_distance_rsun = 1e-4,
            velocity_infinity_kms = 0.0,
            distance_density_centre_nb = 0.1,
            speed_nb = 1.0,
        )
        mergers = nd.gw_merger_catalogue(
            evlog,
            [coal(400.0, 3, 11), coal(250.0, 3, 7)],
            [span];
            tstar_myr = tstar,
            rbar_pc = rbar,
            vstar_kms = vstar,
        )
        @test length(mergers) == 2
        first_merger, second_merger = mergers
        @test first_merger.t_merge_nb == 250.0 && first_merger.t_merge_myr == 250.0 * tstar
        @test first_merger.pair_class === :bhbh && first_merger.channel === :binary
        @test first_merger.a_trigger_au ≈ 1e-10 * au_per_nb rtol = 1e-14
        @test first_merger.e_trigger == 0.01
        @test first_merger.q_peri_trigger_rs < 25
        @test first_merger.trigger_kind === :q25rs
        @test first_merger.v_kick_kms == 100.0 && first_merger.spin1 == 0.7
        @test !first_merger.retained
        @test 0 < first_merger.e_at_fref_hi < 0.01
        @test first_merger.generation == 1
        @test first_merger.span_primordial
        @test second_merger.generation == 2
        # coal.f may give the remnant the second name (larger BODY0): a later merger naming it counts
        swapped = nd.gw_merger_catalogue(
            evlog,
            [coal(250.0, 3, 7), coal(600.0, 7, 12)],
            [span];
            tstar_myr = tstar,
            rbar_pc = rbar,
            vstar_kms = vstar,
        )
        @test [m.generation for m in swapped] == [1, 2]
        @test second_merger.trigger_kind === :unknown
        @test isnan(second_merger.a_trigger_au) && isnan(second_merger.v_kick_kms)
        @test !second_merger.retained && !second_merger.span_primordial
        # Without a GW remnant line (engine fork before v2026.07.28) the remnant columns are
        # absent and the spins are those of the recoil line as printed
        @test isnan(first_merger.chi_remnant) && isnan(first_merger.mass_radiated_msun)
        @test first_merger.kick_option == nd.KICK_OPTION_ABSENT && first_merger.bh_spin_option == -1
        @test first_merger.spin2 == 0.7
        # With one, which names the heavier body first: the spins follow the names of the row
        push!(
            evlog.gw,
            GWEvent(;
                line = 5,
                interval = 1,
                time_nb = 250.0,
                kind = :gw_remnant,
                name1 = 7,
                name2 = 3,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 30.0,
                m2_msun = 20.0,
                spin1 = 0.2,
                spin2 = 0.9,
                v_kick_kms = 100.0,
                kick_option = 1,
                bh_spin_option = 5,
                m_remnant_msun = 47.6,
                chi_remnant = 0.69,
                mass_radiated_msun = 2.4,
            ),
        )
        fitted = first(
            nd.gw_merger_catalogue(
                evlog,
                [coal(250.0, 3, 7)],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
            ),
        )
        @test (fitted.name1, fitted.name2) == (3, 7)
        @test (fitted.spin1, fitted.spin2) == (0.9, 0.2)
        @test fitted.chi_remnant == 0.69 && fitted.mass_radiated_msun == 2.4
        @test (fitted.kick_option, fitted.bh_spin_option) == (1, 5)
        @test fitted.v_kick_kms == 100.0
        pop!(evlog.gw)

        # Escape speed of the cluster at the place of the merger, and the escape of the remnant:
        # the provider is asked once, for the merger whose recoil line has a position
        push!(
            evlog.gw,
            GWEvent(;
                line = 6,
                interval = 1,
                time_nb = 700.0,
                kind = :gw_recoil,
                name1 = 21,
                name2 = 22,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 30.0,
                m2_msun = 20.0,
                spin1 = 0.0,
                spin2 = 0.0,
                v_kick_kms = 107.4,
                x1_pc = (1.0, -0.5, 0.25),
                x2_pc = (1.0, -0.5, 0.25),
            ),
        )
        calls = Tuple{Float64,NTuple{3,Float64},Vector{Int}}[]
        escape(t, point, names) = (push!(calls, (t, point, names)); (2.5f0, 699))
        gone(t_nb, name, mass) = EscaperRecord(t_nb * tstar, mass, 0.1, 50.0, 14, name, 0.0, 0.0)
        located = nd.gw_merger_catalogue(
            evlog,
            [coal(250.0, 3, 7), coal(700.0, 21, 22)],
            [span];
            tstar_myr = tstar,
            rbar_pc = 2.0,
            vstar_kms = vstar,
            cluster_escape = escape,
            escapers = [
                gone(690.0, 21, 30.0),
                gone(705.0, 22, 0.0),
                gone(730.0, 21, 47.7),
                gone(720.0, 21, 47.7),
                gone(710.0, 99, 1.0),
            ],
        )
        # the position in N-body length (2 pc per unit here), the names of the record
        @test calls == [(700.0, (0.5, -0.25, 0.125), [21, 22])]
        # behind the two names come the bodies the two absorbed before (here a star taken by
        # body 21 in a collision), which the provider leaves out as sources
        absorbed = CollisionRecord(;
            time_nb = 650.0,
            name1 = 90,
            name2 = 21,
            kstar1 = 1,
            kstar2 = 14,
            kstar_product = 14,
            mass1_msun = 1.0,
            mass2_msun = 30.0,
            mass_product_msun = 31.0,
            mass_lost_msun = 0.0,
            radius1_rsun = 1.0,
            radius2_rsun = 1e-4,
            distance_over_core_radius = 0.4,
            separation_rsun = 5e-3,
            eccentricity = 0.0,
            period_d = 1e-5,
        )
        empty!(calls)
        nd.gw_merger_catalogue(
            evlog,
            [coal(700.0, 21, 22)],
            [span];
            tstar_myr = tstar,
            rbar_pc = 2.0,
            vstar_kms = vstar,
            cluster_escape = escape,
            collisions = [absorbed],
        )
        @test calls == [(700.0, (0.5, -0.25, 0.125), [21, 22, 90])]
        @test located[2].v_esc_cluster_kms == 2.5 * vstar
        @test located[2].t_potential_myr == 699.0 * tstar
        # not the record before the merger, not the massless ghost, the earlier of the two behind it
        @test located[2].t_remnant_escape_myr == 720.0 * tstar
        @test isnan(located[1].v_esc_cluster_kms) && isnan(located[1].t_potential_myr)
        # the escape line of a pair names its components: the pair (7, 3) of this log leaves at 250.5
        @test located[1].t_remnant_escape_myr == 250.5 * tstar
        # a record at the time of the merger counts, under the second name as well; no provider, no speed
        same = only(
            nd.gw_merger_catalogue(
                evlog,
                [coal(700.0, 21, 22)],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = [gone(700.0, 22, 47.7)],
            ),
        )
        @test same.t_remnant_escape_myr == 700.0 * tstar && isnan(same.v_esc_cluster_kms)
        # a provider that has no snapshot
        none = only(
            nd.gw_merger_catalogue(
                evlog,
                [coal(700.0, 21, 22)],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                cluster_escape = (t, point, names) -> (NaN, NaN),
            ),
        )
        @test isnan(none.v_esc_cluster_kms) && isnan(none.t_potential_myr)
        pop!(evlog.gw)
        # A remnant that leaves inside a pair is in esc.11 under the name of the centre of mass
        # (NZERO + a component); the escape line of the pair names it
        escaping(t, n1, n2) = BinaryEscapeEvent(;
            line = 8,
            interval = 1,
            time_nb = t,
            kind = :binary_escape,
            name1 = n1,
            name2 = n2,
            kstar1 = 14,
            kstar2 = 1,
            m1_msun = 47.7,
            m2_msun = 1.0,
            semi_nb = 1e-4,
            ecc = 0.3,
            eb_nb = -1.0,
            period_d = 1.0e3,
        )
        escape_of(records, escapers) = [
            m.t_remnant_escape_myr for m in nd.gw_merger_catalogue(
                evlog,
                records,
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                escapers = escapers,
            )
        ]
        push!(evlog.escape, escaping(760.0, 77, 22))
        @test escape_of([coal(700.0, 21, 22)], [gone(770.0, 10021, 48.7)]) == [760.0 * tstar]
        @test escape_of([coal(700.0, 21, 22)], [gone(750.0, 21, 47.7)]) == [750.0 * tstar]
        pop!(evlog.escape)
        # A remnant that merges again has not left before: the search ends at the next merger that
        # names one of the two bodies, whichever name the later remnant carries
        again = [coal(700.0, 21, 22), coal(900.0, 21, 30)]
        times = escape_of(again, [gone(1000.0, 21, 70.0)])
        @test isnan(times[1]) && times[2] == 1000.0 * tstar
        times = escape_of(again, [gone(1000.0, 30, 70.0)])
        @test isnan(times[1]) && times[2] == 1000.0 * tstar
        times = escape_of([coal(700.0, 21, 22), coal(900.0, 40, 41)], [gone(1000.0, 21, 47.7)])
        @test times[1] == 1000.0 * tstar && isnan(times[2])

        # Mergers of KS pairs under stellar evolution are records of coll.13: rows of the channel
        # :collision beside those of coal.24, compact pairs only, in time order, generations over both
        collision(t, n1, n2; k1 = 14, k2 = 14) = CollisionRecord(;
            time_nb = t,
            name1 = n1,
            name2 = n2,
            kstar1 = k1,
            kstar2 = k2,
            kstar_product = max(k1, k2),
            mass1_msun = 28.0,
            mass2_msun = 40.0,
            mass_product_msun = 64.9,
            mass_lost_msun = 3.1,
            radius1_rsun = 1e-4,
            radius2_rsun = 2e-4,
            distance_over_core_radius = 0.4,
            separation_rsun = 5e-3,
            eccentricity = 0.0,
            period_d = 1e-5,
        )
        both = nd.gw_merger_catalogue(
            evlog,
            [coal(400.0, 3, 11)],
            [span];
            tstar_myr = tstar,
            rbar_pc = rbar,
            vstar_kms = vstar,
            collisions = [
                collision(500.0, 3, 12),
                collision(250.0, 3, 7),
                collision(100.0, 41, 42; k1 = 1, k2 = 0),
            ],
        )
        @test [(m.t_merge_nb, m.channel) for m in both] == [(250.0, :collision), (400.0, :binary), (500.0, :collision)]
        @test [m.generation for m in both] == [1, 2, 3]
        @test (both[1].name1, both[1].name2, both[1].m1_msun, both[1].m2_msun) == (3, 7, 28.0, 40.0)
        @test both[1].m_remnant_msun == 64.9 && both[1].mass_lost_msun == 3.1
        # the event lines of the pair are found as for a coal.24 record
        @test both[1].v_kick_kms == 100.0 && both[1].trigger_kind === :q25rs
        @test both[1].span_primordial
        # The engine tests for the coalescence behind the last decay it applied: a record just above
        # the test whose Peters time ends before the merger record is an inspiral that ran into it;
        # a wide pair that merges a time unit behind its last record is not
        near(semi, ecc) = GWEvent(;
            line = 7,
            interval = 1,
            time_nb = 300.0,
            kind = :gw_ksint,
            res = 1,
            name1 = 51,
            name2 = 52,
            kstar1 = 14,
            kstar2 = 14,
            m1_msun = 30.0,
            m2_msun = 20.0,
            ecc = ecc,
            semi_nb = semi,
            gamma = 0.0,
            t_orb_nb = 1e-14,
            t_gr_nb = 1e-11,
        )
        merged_at(t) = only(
            nd.gw_merger_catalogue(
                evlog,
                CoalescenceRecord[],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                collisions = [collision(t, 51, 52)],
            ),
        )
        push!(evlog.gw, near(1.3e-10, 0.0))
        ran_in = merged_at(300.0)
        @test 25 < ran_in.q_peri_trigger_rs < 28 && ran_in.trigger_kind === :inspiral
        pop!(evlog.gw)
        push!(evlog.gw, near(1e-7, 0.5))
        @test merged_at(301.0).trigger_kind === :unknown
        pop!(evlog.gw)
        # nor is a pair whose last record lies far before the merger, with a Peters time that
        # ended long ago: something else brought the two bodies together
        push!(evlog.gw, near(1.3e-10, 0.0))
        @test merged_at(800.0).trigger_kind === :unknown
        pop!(evlog.gw)
        # the engine's second test: a decay time below one period, at any pericentre
        push!(
            evlog.gw,
            GWEvent(;
                (
                    k => getfield(near(1e-7, 0.5), k) for k in fieldnames(GWEvent) if k !== :t_gr_nb
                )...,
                t_gr_nb = 1e-15,
            ),
        )
        @test merged_at(301.0).trigger_kind === :tgr_lt_torb
        pop!(evlog.gw)

        # The engine's own test is on the pericentre behind the decay step, which the record
        # prints with the Schwarzschild radius: 24.99 of them here, where a(1 − e) is above 25
        push!(
            evlog.gw,
            GWEvent(;
                (
                    k => getfield(near(1.3e-10, 0.0), k) for
                    k in fieldnames(GWEvent) if !(k in (:qperi_nb, :rschw_nb))
                )...,
                qperi_nb = 24.99 * 4.8e-12,
                rschw_nb = 4.8e-12,
            ),
        )
        @test merged_at(300.0).trigger_kind === :q25rs
        pop!(evlog.gw)
        # A decay line prints six digits of its time: at 300.001 it is the last state of a
        # merger recorded at 300.0006, not a record behind it
        push!(
            evlog.gw,
            GWEvent(;
                (
                    k => getfield(near(1.3e-10, 0.0), k) for
                    k in fieldnames(GWEvent) if k !== :time_nb
                )...,
                time_nb = 300.001,
            ),
        )
        rounded_up = merged_at(300.0006)
        @test rounded_up.trigger_kind === :inspiral && isfinite(rounded_up.a_trigger_au)
        pop!(evlog.gw)
        # a chain coalescence of coal.24 stays one, whatever the last decay record says
        push!(evlog.gw, near(1.3e-10, 0.0))
        chain_record = CoalescenceRecord(;
            (
                k => getfield(coal(300.0, 51, 52), k) for
                k in fieldnames(CoalescenceRecord) if k !== :channel
            )...,
            channel = :chain,
        )
        @test only(
            nd.gw_merger_catalogue(
                evlog,
                [chain_record],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
            ),
        ).trigger_kind === :chain
        pop!(evlog.gw)
        # Generations: the remnant carries the mergers of both bodies under either name
        tree(records) = [
            m.generation for m in nd.gw_merger_catalogue(
                evlog,
                CoalescenceRecord[],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                collisions = records,
            )
        ]
        @test tree([
            collision(100.0, 61, 62),
            collision(200.0, 61, 63),
            collision(300.0, 63, 64),
        ]) == [1, 2, 3]
        @test tree([
            collision(100.0, 61, 62),
            collision(150.0, 63, 64),
            collision(200.0, 61, 63),
            collision(300.0, 63, 65),
        ]) == [1, 1, 3, 4]
        # A remnant can continue under the name of a body that is not compact: the engine gives the
        # product of a collision the name of the heavier body (here name 70 of the star, mass2 >
        # mass1). The count follows it, and the collision with the star adds no generation
        renamed = [
            collision(100.0, 61, 62),
            collision(200.0, 61, 70; k1 = 14, k2 = 1),
            collision(300.0, 70, 63),
        ]
        @test tree(renamed) == [1, 2]
        # the escape of the remnant is found under the name it took, up to its next merger
        through(records, escapers) = [
            m.t_remnant_escape_myr for m in nd.gw_merger_catalogue(
                evlog,
                CoalescenceRecord[],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                collisions = records,
                escapers = escapers,
            )
        ]
        times = through(renamed[1:2], [gone(250.0, 70, 75.0)])
        @test times == [250.0 * tstar]
        times = through(renamed, [gone(250.0, 70, 75.0)])
        @test times[1] == 250.0 * tstar && isnan(times[2])
        # behind the next compact merger of the product the escape is that merger's
        times = through(renamed, [gone(350.0, 70, 100.0)])
        @test isnan(times[1]) && times[2] == 350.0 * tstar
        # a collision of two stars that names none of the bodies changes nothing
        @test tree([
            collision(100.0, 61, 62),
            collision(150.0, 81, 82; k1 = 1, k2 = 1),
            collision(300.0, 61, 63),
        ]) == [1, 2]
        # a collision with a star that stands twice in a file counts once; a merger of two
        # compact bodies that stands twice is two rows, the second with the next generation
        # (the pipeline removes the duplicates of a restart before the catalogue is made)
        @test tree([renamed[1], renamed[2], renamed[2], renamed[3]]) == [1, 2]
        @test tree([renamed[1], renamed[1], collision(300.0, 61, 63)]) == [1, 2, 3]
        # a name that is not positive identifies no body: such records are not linked
        @test tree([collision(100.0, 0, 62), collision(200.0, 0, 63)]) == [1, 1]
        # Escape times are printed to six digits: one at the time of the merger can lie just
        # below it, and one at the time of the next merger belongs to that one
        @test escape_of([coal(700.0004, 21, 22)], [gone(700.0, 21, 47.7)]) == [700.0 * tstar]
        times = escape_of([coal(700.0, 21, 22), coal(900.0004, 21, 30)], [gone(900.0, 21, 70.0)])
        @test isnan(times[1]) && times[2] == 900.0 * tstar
        # Without a remnant line the spins of the recoil line go to its names
        push!(
            evlog.gw,
            GWEvent(;
                line = 9,
                interval = 1,
                time_nb = 800.0,
                kind = :gw_recoil,
                name1 = 72,
                name2 = 71,
                kstar1 = 14,
                kstar2 = 14,
                m1_msun = 20.0,
                m2_msun = 30.0,
                spin1 = 0.2,
                spin2 = 0.9,
                v_kick_kms = 50.0,
            ),
        )
        by_name = only(
            nd.gw_merger_catalogue(
                evlog,
                [coal(800.0, 71, 72)],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
            ),
        )
        @test (by_name.spin1, by_name.spin2) == (0.9, 0.2)
        pop!(evlog.gw)

        # a run whose mergers all went through CMBODY has no row without the collision records
        @test isempty(
            nd.gw_merger_catalogue(
                evlog,
                CoalescenceRecord[],
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
            ),
        )

        @testset "Writers" begin
            dir = mktempdir()
            for (writer, name, data, T) in (
                (nd.write_compact_binary_catalogue, "compact.csv", rows, nd.CompactBinaryRow),
                (nd.write_escaped_binary_catalogue, "escaped.csv", escaped, nd.EscapedBinaryRow),
                (nd.write_gw_merger_catalogue, "mergers.csv", mergers, nd.GWMergerRow),
            )
                path = writer(joinpath(dir, name), data)
                @test path == joinpath(dir, name)
                lines = readlines(path)
                @test first(lines) == join(fieldnames(T), ",")
                @test length(lines) == 1 + length(data)
                @test all(l -> count(==(','), l) == fieldcount(T) - 1, lines)
            end
            lines = readlines(joinpath(dir, "compact.csv"))
            cells = split(lines[2], ",")
            header = split(lines[1], ",")
            @test cells[findfirst(==("record_source"), header)] == "ns_bh_binary"
            @test cells[findfirst(==("tgr_engine_nb"), header)] == "NaN"
            @test cells[findfirst(==("flag_perturbed_no_brake"), header)] == "true"
        end

        @testset "Argument checks" begin
            @test_throws ArgumentError nd.compact_binary_catalogue(
                evlog,
                [span];
                tstar_myr = 0.0,
                rbar_pc = rbar,
            )
            @test_throws ArgumentError nd.compact_binary_catalogue(
                evlog,
                [span];
                tstar_myr = tstar,
                rbar_pc = -1.0,
            )
            @test_throws ArgumentError nd.compact_binary_catalogue(
                evlog,
                [span];
                tstar_myr = tstar,
                rbar_pc = rbar,
                band_hz = (1e-1, 1e-4),
            )
            @test_throws ArgumentError nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = 0.0,
            )
            @test_throws ArgumentError nd.escaped_binary_catalogue(
                evlog;
                tstar_myr = tstar,
                rbar_pc = rbar,
                vstar_kms = vstar,
                f_ref_hz = (10.0, 1e-2),
            )
            @test_throws ArgumentError nd.gw_merger_catalogue(
                evlog,
                CoalescenceRecord[],
                [span];
                tstar_myr = -1.0,
                rbar_pc = rbar,
                vstar_kms = vstar,
            )
        end
    end

    @testset "One row per application" begin
        # The decision line (GR KSINT2) and the KSTIDE line of one application share the time
        # and the state: only the KSTIDE row is kept unless decision_lines = true.
        log2 = nd.BinaryEventLog()
        common = (
            interval = 1,
            name1 = 5,
            name2 = 9,
            kstar1 = 14,
            kstar2 = 14,
            m1_msun = 30.0,
            m2_msun = 30.0,
            semi_nb = 1.0e-6,
            ecc = 0.5,
            gamma = 1.0e-9,
            t_gr_nb = 100.0,
        )
        push!(log2.gw, nd.GWEvent(; line = 1, time_nb = 2.0, kind = :gw_ksint, common...))
        push!(log2.gw, nd.GWEvent(; line = 2, time_nb = 2.0, kind = :gw_decay_step, common...))
        push!(log2.gw, nd.GWEvent(; line = 3, time_nb = 3.0, kind = :gw_ksint, common...))
        rows2 = compact_binary_catalogue(log2, BinarySpan[]; tstar_myr = 0.2, rbar_pc = 1.0)
        @test [r.record_kind for r in rows2] == [:gw_decay_step, :gw_ksint]
        rows3 = compact_binary_catalogue(
            log2,
            BinarySpan[];
            tstar_myr = 0.2,
            rbar_pc = 1.0,
            decision_lines = true,
        )
        @test length(rows3) == 3
    end

    @testset "Strain columns and LDC export" begin
        log3 = nd.BinaryEventLog()
        # Three compact pairs, two of them quasi-circular
        for (i, (n1, n2, ecc)) in enumerate(((1, 2, 0.001), (3, 4, 0.005), (5, 6, 0.5)))
            push!(
                log3.gw,
                nd.GWEvent(;
                    line = i,
                    interval = 1,
                    time_nb = 10.0 * i,
                    kind = :gw_decay_step,
                    name1 = n1,
                    name2 = n2,
                    kstar1 = 14,
                    kstar2 = 13,
                    m1_msun = 20.0,
                    m2_msun = 1.4,
                    semi_nb = 1.0e-8,
                    ecc = ecc,
                    gamma = 1.0e-9,
                    t_gr_nb = 100.0,
                ),
            )
        end
        rows = compact_binary_catalogue(log3, BinarySpan[]; tstar_myr = 0.2, rbar_pc = 1.0)
        @test length(rows) == 3
        for r in rows
            @test isfinite(r.amp_ldc22_kpc) && isfinite(r.h2_avg_kpc) && isfinite(r.hc2_kpc)
            @test r.amp_ldc22_kpc ≈ gw_amplitude_ldc(r.mchirp_msun, r.f_gw22_hz) rtol = 1e-12
            @test r.h2_avg_kpc ≈ gw_harmonic_strain(r.m1_msun, r.m2_msun, r.a_au, r.e, 2) rtol =
                1e-12
            snr_ok = r.e ≤ 0.99 && 1e-5 ≤ r.f_gw22_hz ≤ 1.0
            @test snr_ok ? r.snr_lisa_kpc ≈ gw_snr(r.m1_msun, r.m2_msun, r.a_au, r.e) :
                  isnan(r.snr_lisa_kpc)
        end

        ldc_names = [
            "EclipticLatitude",
            "EclipticLongitude",
            "Amplitude",
            "Frequency",
            "FrequencyDerivative",
            "Inclination",
            "Polarization",
            "InitialPhase",
            "ObservationDuration",
            "Cadence",
        ]
        dir = mktempdir()
        path = write_ldc_galactic_binaries(
            joinpath(dir, "ldc.csv"),
            rows;
            distance_kpc = 8.0,
            rng = StableRNG(2),
        )
        @test path == joinpath(dir, "ldc.csv")
        lines = readlines(path)
        @test startswith(lines[1], "#")
        @test occursin("n_pairs=3", lines[1]) && occursin("n_exported=2", lines[1])
        @test split(lines[2], ",") == ldc_names
        body = [split(l, ",") for l in lines[3:end]]
        @test length(body) == 2
        col(name) = findfirst(==(name), ldc_names)
        circular = filter(r -> r.e ≤ 0.01, rows)
        for (cells, r) in zip(body, sort(circular; by = r -> (r.name1, r.name2)))
            value(name) = parse(Float64, cells[col(name)])
            @test value("Amplitude") ≈ r.amp_ldc22_kpc / 8 rtol = 1e-12
            @test value("Frequency") == r.f_gw22_hz
            @test value("FrequencyDerivative") ≈ nd._gwcat_fdot_circular(r.mchirp_msun, r.f_gw22_hz) rtol =
                1e-12
            @test -π / 2 ≤ value("EclipticLatitude") ≤ π / 2
            @test 0 ≤ value("EclipticLongitude") < 2π
            @test 0 ≤ value("Inclination") ≤ π
            @test 0 ≤ value("Polarization") < π
            @test 0 ≤ value("InitialPhase") < 2π
            @test value("ObservationDuration") == 4 * 365.25 * 86400
            @test value("Cadence") == 15.0
        end

        # Without a generator the angle cells stay empty
        path = write_ldc_galactic_binaries(joinpath(dir, "ldc_norng.csv"), rows; distance_kpc = 8.0)
        lines = readlines(path)
        @test length(lines) == 2 + 2
        angles =
            ("EclipticLatitude", "EclipticLongitude", "Inclination", "Polarization", "InitialPhase")
        for l in lines[3:end]
            cells = split(l, ",")
            @test all(name -> cells[col(name)] == "", angles)
            @test !isempty(cells[col("Amplitude")])
        end

        # A looser cut exports every pair
        path = write_ldc_galactic_binaries(
            joinpath(dir, "ldc_all.csv"),
            rows;
            distance_kpc = 8.0,
            e_max = 0.6,
        )
        @test length(readlines(path)) == 2 + 3

        @test_throws ArgumentError write_ldc_galactic_binaries(
            joinpath(dir, "bad.csv"),
            rows;
            distance_kpc = 0.0,
        )
        @test_throws ArgumentError write_ldc_galactic_binaries(
            joinpath(dir, "bad.csv"),
            rows;
            distance_kpc = 8.0,
            e_max = 1.0,
        )

        # Observer-dependent catalogue: distance, redshift, drawn angles, inclination-dependent SNR
        obs = gw_observer_catalogue(rows; distance_kpc = 8.0, rng = StableRNG(7))
        @test length(obs) == 3 && [(o.name1, o.name2) for o in obs] == [(1, 2), (3, 4), (5, 6)]
        c_kms = 299792.458
        @test all(o -> o.d_l_mpc == 0.008 && isapprox(o.z, 67.66 * 0.008 / c_kms; rtol = 1e-4), obs)
        @test all(
            o -> abs(o.ecl_lat_rad) ≤ π / 2 && 0 ≤ o.ecl_lon_rad < 2π && 0 ≤ o.incl_rad ≤ π,
            obs,
        )
        @test all(
            o -> 0 ≤ o.psi_rad < π && 0 ≤ o.phi0_rad < 2π && o.noise_model === :robson2019,
            obs,
        )
        for (o, r) in zip(obs, rows)
            @test o.f_gw22_obs_hz ≈ r.f_gw22_hz / (1 + o.z) rtol = 1e-12
            zf = 1 + o.z
            ρ̄ = gw_snr(r.m1_msun * zf, r.m2_msun * zf, r.a_au * zf, r.e; distance_kpc = 8.0)
            ci = cos(o.incl_rad)
            @test o.snr_lisa ≈ ρ̄ * sqrt((((1 + ci^2) / 2)^2 + ci^2) / 0.8) rtol = 1e-10
        end
        # Same seed, same draws; the low-redshift expansion of d_L in the Planck 2018 cosmology
        @test [
            o.incl_rad for o in gw_observer_catalogue(rows; distance_kpc = 8.0, rng = StableRNG(7))
        ] == [o.incl_rad for o in obs]
        q0 = 1.5 * 0.3111 - 1
        zt = 0.01   # third-order expansion, j₀ = 1 in flat ΛCDM
        @test nd._gwcat_luminosity_distance_mpc(zt) ≈
              c_kms / 67.66 * zt * (1 + (1 - q0) * zt / 2 - (1 - q0 - 3q0^2 + 1) * zt^2 / 6) rtol =
            1e-6
        @test nd._gwcat_redshift(nd._gwcat_luminosity_distance_mpc(0.5)) ≈ 0.5 rtol = 1e-9
        far =
            gw_observer_catalogue(rows; distance_kpc = 1.0e5, confusion = false, rng = StableRNG(7))
        @test all(o -> o.noise_model === :robson2019_noconf && o.z > 0.02, far)
        po = write_gw_observer_catalogue(joinpath(dir, "obs.csv"), obs)
        lo = readlines(po)
        @test length(lo) == 4 && startswith(lo[1], "name1,name2,time_nb")
        @test_throws ArgumentError gw_observer_catalogue(
            rows;
            distance_kpc = 0.0,
            rng = StableRNG(1),
        )
        @test_throws ArgumentError gw_observer_catalogue(
            rows;
            distance_kpc = 8.0,
            t_obs_yr = 3.0,
            rng = StableRNG(1),
        )
    end
end
