# Hand-off records of compact pairs (gwhand.47): reader and table of orbital states.

@testset "GW hand-off records" begin
    nd = Nbody6Dynamics
    # Lines the engine wrote (scratch build of the fork with the hand-off record, roadmap 9.43) for a
    # planted pair of black holes of 30 + 20 M☉ on a circular orbit at the centre of 256 stars of
    # 1 M☉: five rungs of the frequency ladder and the record of the coalescence test, all on the
    # unperturbed route; the same run restarted from a dump at t = 1.5; and a pair of 30.5 + 20 M☉
    # that the engine merged on a hyperbolic orbit behind a chain
    planted = [
        "  4  1  6.8917242999876903E-009         1         2       259  14  14   0  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -9.1573164460188297E-008  0.0000000000000000E+000  0.000" *
        "0000000000000E+000  0.0000000000000000E+000 -1.3357961205017384E+003  0.0000000000000000E+" *
        "000  9.1573164460188270E-008  2.2204460492503131E-016  9.1573164460188297E-008  9.15731644" *
        "60188297E-008  0.0000000000000000E+000 -5.0623453488245295E-024  0.0000000000000000E+000  " *
        "0.0000000000000000E+000  0.0000000000000000E+000  4.3485215428518132E-014  0.0000000000000" *
        "000E+000 -6.2103996304617293E-001 -1.2210503069268492E+000  1.4326804065911199E-002  2.310" *
        "3751960348062E+000  2.1934313644181387E+000  1.5728483642645537E+000     0  0.000000000000" *
        "0000E+000   1   2       127  3.2679738562091500E-003  9.9734289679214744E-002  1.000000000" *
        "0000000E-004",
        "  4  2  1.5842691690755708E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -2.8192706848281208E-008 -1.4645793050904875E-046  0.000" *
        "0000000000000E+000  2.8424982320918940E-044 -2.4074423783608968E+003  0.0000000000000000E+" *
        "000  2.8192706848281241E-008  1.2212453270876722E-015  2.8192706848281208E-008  2.81927068" *
        "48281208E-008  1.5842285156250000E+000  1.1553001901468440E-002 -1.1200825293145436E-001 -" *
        "3.2290143027657141E-002  1.3655132429855435E-001 -4.7720589552433183E-002  1.6722631971629" *
        "415E-001  1.0480525736819306E-001 -6.6025653102678392E+000  6.1536272066110032E-001  6.741" *
        "9831796273843E+002  6.1379752476121303E+002  1.1452686546107047E+003     0  0.000000000000" *
        "0000E+000   1   2       125  3.2679738562091500E-003  2.2304341711197297E-002  1.000000000" *
        "0000000E-003",
        "  4  3  1.5985996244391445E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -6.1164264924930550E-009 -7.2524866422011328E-056  0.000" *
        "0000000000000E+000  6.1026993389078576E-044 -5.1686295781826720E+003  0.0000000000000000E+" *
        "000  6.1164264924930599E-009  7.7715611723760958E-016  6.1164264924930550E-009  6.11642649" *
        "24930550E-009  1.5985870361328125E+000  1.3450094875671973E-002 -1.1316274559692588E-001 -" *
        "2.9713918404573800E-002  2.8199014607460732E-001 -9.1080965746761125E-002  5.0034133162797" *
        "638E-002 -3.3466612520725903E+001  6.8126207850873470E+000  9.0440111204929053E+001  5.472" *
        "8700426340096E+004 -3.2087972145825624E+004 -2.2643975485900042E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  5.8464836896591843E-003  1.000000000" *
        "0000000E-002",
        "  4  4  1.5986313748421288E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -1.3108738793284805E-009 -4.4676825646068453E-057  0.000" *
        "0000000000000E+000  3.8050926216140134E-044 -1.1164617123012365E+004  0.0000000000000000E+" *
        "000  1.3108738793284823E-009  1.4432899320127035E-015  1.3108738793284805E-009  1.31087387" *
        "93284805E-009  1.5986175537109375E+000  1.3458685202248322E-002 -1.1316552214128330E-001 -" *
        "2.9712350408072657E-002  2.8099367449971885E-001 -9.0887256313547132E-002  5.2693133043181" *
        "808E-002 -3.1858572475179244E+001  5.9055756106972694E+000  8.3958880092543041E+001  5.071" *
        "0692611217499E+004 -2.7511903275549408E+004 -1.9913540257737038E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1425865021244638E-003  1.000000000" *
        "0000001E-001",
        "  4  5  1.5986314418287981E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -2.8201542509788950E-010 -2.0545962247644966E-057  0.000" *
        "0000000000000E+000  1.7536441872943460E-043 -2.4070652179210789E+004  0.0000000000000000E+" *
        "000  2.8201542509788991E-010  1.4432899320127035E-015  2.8201542509788950E-010  2.82015425" *
        "09788950E-010  1.5986175537109375E+000  1.3458685202248322E-002 -1.1316552214128330E-001 -" *
        "2.9712350408072657E-002  2.8099367449971885E-001 -9.0887256313547132E-002  5.2693133043181" *
        "808E-002 -3.1858572475179244E+001  5.9055756106972694E+000  8.3958880092543041E+001  5.071" *
        "0692611217499E+004 -2.7511903275549408E+004 -1.9913540257737038E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1430479970759708E-003  1.000000000" *
        "0000000E+000",
        "  2  0  1.5986314419680074E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -1.1956393450794707E-010 -8.7107153224951510E-058  0.000" *
        "0000000000000E+000  2.6932570949504137E-043 -3.6967849710587783E+004  0.0000000000000000E+" *
        "000  1.1956393450794769E-010  5.2180482157382357E-015  1.1956393450794707E-010  1.19563934" *
        "50794707E-010  1.5986175537109375E+000  1.3458685202248322E-002 -1.1316552214128330E-001 -" *
        "2.9712350408072657E-002  2.8099367449971885E-001 -9.0887256313547132E-002  5.2693133043181" *
        "808E-002 -3.1858572475179244E+001  5.9055756106972694E+000  8.3958880092543041E+001  5.071" *
        "0692611217499E+004 -2.7511903275549408E+004 -1.9913540257737038E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1430489561205229E-003  0.000000000" *
        "0000000E+000",
    ]
    restarted = [
        "  4  1  1.5000406449732073E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -4.5634162218863350E-008 -4.0650527674962879E-044  0.000" *
        "0000000000000E+000  2.2335760129298461E-044 -1.8922531984216328E+003  0.0000000000000000E+" *
        "000  4.5634162218863370E-008  4.4408920985006262E-016  4.5634162218863350E-008  4.56341622" *
        "18863350E-008  1.5000000000000000E+000 -2.0194657393735951E-003 -1.0548616306317199E-001 -" *
        "4.3373285045857357E-002  1.0040143619353491E-001 -6.2051499702035988E-002  1.1297421778675" *
        "615E-001  1.8937828820170099E+000 -5.4945038006528635E-001 -4.4789743618718625E-001 -4.073" *
        "1255434913241E+000 -1.3122734998213207E+002  7.3102462887981488E+001     0  0.000000000000" *
        "0000E+000   1   2       123  3.2679738562091500E-003  4.2211257249931383E-002  1.000000000" *
        "0000000E-004",
        "  4  2  1.5842691690755708E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -2.8192706848281208E-008 -1.4645793050904875E-046  0.000" *
        "0000000000000E+000  2.8424982320918940E-044 -2.4074423783608968E+003  0.0000000000000000E+" *
        "000  2.8192706848281241E-008  1.2212453270876722E-015  2.8192706848281208E-008  2.81927068" *
        "48281208E-008  1.5842285156250000E+000  1.1552928660499928E-002 -1.1200820418152162E-001 -" *
        "3.2290100525640172E-002  1.3654657794163899E-001 -4.7720599111588879E-002  1.6722972357255" *
        "197E-001  1.0403444206662393E-001 -6.6029045500406092E+000  6.1611355258659550E-001  6.740" *
        "1851359195166E+002  6.1381927101567373E+002  1.1453126748322723E+003     0  0.000000000000" *
        "0000E+000   1   2       125  3.2679738562091500E-003  2.2304376592181610E-002  1.000000000" *
        "0000000E-003",
        "  4  3  1.5985996244365734E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -6.1164262643277114E-009 -7.2979471752003194E-056  0.000" *
        "0000000000000E+000  6.1026996755584372E-044 -5.1686296745870650E+003  0.0000000000000000E+" *
        "000  6.1164262643277337E-009  3.6637359812630166E-015  6.1164262643277114E-009  6.11642626" *
        "43277114E-009  1.5985870361328125E+000  1.3451079024716078E-002 -1.1316260973667402E-001 -" *
        "2.9715062595375756E-002  2.8171296282079367E-001 -9.0991419687971281E-002  5.0758136121167" *
        "891E-002 -3.3020671726850196E+001  6.5324631559269619E+000  8.8605069109958094E+001  5.361" *
        "8677724957466E+004 -3.0696101504892111E+004 -2.1856527664285898E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  5.9046339983921132E-003  1.000000000" *
        "0000000E-002",
        "  4  4  1.5986313744819991E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -1.3126237476584282E-009  3.5504932629933718E-041  0.000" *
        "0000000000000E+000  7.4369712098646692E-041 -1.1157172824751884E+004  0.0000000000000000E+" *
        "000  1.3126237476584268E-009  1.1102230246251565E-015  1.3126237476584282E-009  1.31262374" *
        "76584282E-009  1.5986175537109375E+000  1.3459661094833727E-002 -1.1316538367248981E-001 -" *
        "2.9713473322897085E-002  2.8072959687382809E-001 -9.0805653514417842E-002  5.3364590020778" *
        "382E-002 -3.1445189615538766E+001  5.6638819054569467E+000  8.2343691789746117E+001  4.968" *
        "7805804133408E+004 -2.6372513225167986E+004 -1.9255439156752825E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1993480733009429E-003  1.000000000" *
        "0000001E-001",
        "  4  5  1.5986314418238972E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -2.8388427102381406E-010 -7.7505911186134791E-057  0.000" *
        "0000000000000E+000  6.5500877693874826E-043 -2.3991291284724895E+004  0.0000000000000000E+" *
        "000  2.8388427102382120E-010  2.5091040356528538E-014  2.8388427102381406E-010  2.83884271" *
        "02381406E-010  1.5986175537109375E+000  1.3459661094833727E-002 -1.1316538367248981E-001 -" *
        "2.9713473322897085E-002  2.8072959687382809E-001 -9.0805653514417842E-002  5.3364590020778" *
        "382E-002 -3.1445189615538766E+001  5.6638819054569467E+000  8.2343691789746117E+001  4.968" *
        "7805804133408E+004 -2.6372513225167986E+004 -1.9255439156752825E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1994848895831700E-003  1.000000000" *
        "0000000E+000",
        "  2  0  1.5986314419669023E+000         1         2       259  14  14  10  9.8039215686274" *
        "508E-002  6.5359477124183010E-002 -1.1958368649847825E-010 -3.2648665428470090E-057  0.000" *
        "0000000000000E+000  1.0092106291462398E-042 -3.6964796540050069E+004  0.0000000000000000E+" *
        "000  1.1958368649848216E-010  3.2640556923979602E-014  1.1958368649847825E-010  1.19583686" *
        "49847825E-010  1.5986175537109375E+000  1.3459661094833727E-002 -1.1316538367248981E-001 -" *
        "2.9713473322897085E-002  2.8072959687382809E-001 -9.0805653514417842E-002  5.3364590020778" *
        "382E-002 -3.1445189615538766E+001  5.6638819054569467E+000  8.2343691789746117E+001  4.968" *
        "7805804133408E+004 -2.6372513225167986E+004 -1.9255439156752825E+005     0  0.000000000000" *
        "0000E+000   1   2        77  3.2679738562091500E-003  6.1994848987295499E-003  0.000000000" *
        "0000000E+000",
    ]
    hyperbolic = [
        "  1  0  1.2438810300099561E-004         1         3       260  14  14   0  9.9348534201954" *
        "400E-002  6.5146579804560262E-002 -8.9129756310464667E-004 -2.1333796481826962E-008 -1.680" *
        "5230953006115E-010 -4.1392570124788946E+001 -1.9147245751132958E-003 -7.6606047930430707E-" *
        "006 -1.2237115918350671E-004  1.0000000168458454E+000  8.9129756335998170E-004  8.91297563" *
        "35998170E-004  1.2397766113281250E-004  3.3923298938675905E-006 -9.2726930696187160E-009  " *
        "1.1096215852779587E-010  1.6270967499698047E-001 -1.4337929471408867E-004  1.8136498907316" *
        "957E-006 -6.1846407907328527E-001 -1.2165237060663383E+000  1.4656452007592281E-002  2.129" *
        "1012142476968E+000  3.7689824579127125E+000  1.8635968532971221E+000    50  3.261714936341" *
        "9669E-008   1   1       128  3.2573289902280132E-003  9.9752548661154752E-002  0.000000000" *
        "0000000E+000",
    ]
    file_of(ls) = (p = joinpath(mktempdir(), "gwhand.47"); write(p, join(ls, "\n") * "\n"); p)
    # scaling of the run as its log prints it (PHYSICAL SCALING: R*, M*, V*, T*; the engine's Myr
    # is 3.15e13 s): 306 M☉ in 1 pc
    zmbar, rbar = 306.000126, 1.0
    vstar = 1.147202983553
    tstar = 0.8538856719520
    # V*/T* is the acceleration unit G M*/R*² in km/s per engine Myr
    @test isapprox(vstar / tstar, 4.30091e-3 * zmbar / rbar^2 * 3.15e13 / 3.0856776e13; rtol = 1e-4)
    au_per_nb = rbar * 206264.806
    c_nb = 2.99792458e5 / vstar
    table(ls) = gw_handoff_table(
        read_gw_handoff(file_of(ls));
        tstar_myr = tstar,
        rbar_pc = rbar,
        zmbar_msun = zmbar,
        vstar_kms = vstar,
    )

    @testset "reader" begin
        recs = read_gw_handoff(file_of(planted))
        @test length(recs) == 6
        @test handoff_kind.(recs) == [:ladder, :ladder, :ladder, :ladder, :ladder, :coalescence]
        @test all(==(:unperturbed), handoff_route.(recs))
        @test [r.rung for r in recs] == [1, 2, 3, 4, 5, 0]
        @test [r.f_rung_hz for r in recs] == [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 0.0]
        @test all(r -> (r.name1, r.name2, r.kstar1, r.kstar2) == (1, 2, 14, 14), recs)
        @test recs[1].name_cm == 259 && recs[1].kstar_cm == 0 && recs[2].kstar_cm == 10
        # masses in N-body units: 30 and 20 of 306 M☉
        @test recs[1].mass1_nb ≈ 30 / 306 && recs[1].mass2_nb ≈ 20 / 306
        @test recs[end].time_nb == 1.5986314419680074
        # an unperturbed pair has no perturber: the nearest body is from the neighbour list
        @test all(r -> r.n_perturbers == 0 && r.perturber_list == 2 && r.perturber_name > 0, recs)
        h = only(read_gw_handoff(file_of(hyperbolic)))
        @test handoff_kind(h) === :coalescence && handoff_route(h) === :perturbed
        @test (h.name1, h.name2) == (1, 3) && h.n_perturbers == 50 && h.perturber_list == 1
        @test h.semi_nb < 0 && h.ecc > 1
        # a line with a value missing, and one with a kind the engine does not write, are skipped
        cut = join(split(planted[1])[1:41], " ")
        other = "  7" * planted[2][4:end]
        skipped =
            @test_logs (:warn,) match_mode = :any read_gw_handoff(file_of([planted[1], cut, other]))
        @test length(skipped) == 1
        @test_throws Exception read_gw_handoff(joinpath(mktempdir(), "absent.47"))
    end

    @testset "table of the planted pair" begin
        recs = read_gw_handoff(file_of(planted))
        rows = table(planted)
        @test length(rows) == 6 && issorted([r.t_myr for r in rows])
        for (rec, row) in zip(recs, rows)
            # the elements formed from the state vectors are those the engine printed
            @test isapprox(row.a_au / au_per_nb, rec.semi_nb; rtol = 1e-9)
            @test isapprox(row.e, rec.ecc; atol = 1e-7)
            @test isapprox(row.r_au / au_per_nb, rec.r_nb; rtol = 1e-12)
            @test row.t_myr == rec.time_nb * tstar
            @test (row.m1_msun, row.m2_msun) == (rec.mass1_nb * zmbar, rec.mass2_nb * zmbar)
            # a circular orbit has no pericentre direction: no phase from it
            @test isnan(row.mean_anomaly_rad) &&
                  isnan(row.true_anomaly_rad) &&
                  isnan(row.arg_peri_rad)
            # the stored phase of an unperturbed pair is not that of the time of the record
            @test !row.phase_physical
            @test row.x_cm_pc == rec.x_cm_nb[1] * rbar && row.vx_cm_kms == rec.v_cm_nb[1] * vstar
            @test row.ax_cm_kms_myr ≈ rec.a_cm_nb[1] * vstar / tstar
            @test row.jx_cm_kms_myr2 ≈ rec.j_cm_nb[1] * vstar / tstar^2
            @test row.perturber_list === :neighbours
            @test row.perturber_mass_msun ≈ rec.perturber_mass_nb * zmbar
            @test !row.repeated
        end
        # f22 = 2 f_orb by hand from the engine's a, in the engine's Myr of 3.15e13 s: a rung is
        # written at the first check at or above its frequency (within 5 % here)
        for (rec, row) in zip(recs[1:5], rows[1:5])
            f22 = sqrt((rec.mass1_nb + rec.mass2_nb) / rec.semi_nb^3) / (π * tstar * 3.15e13)
            @test isapprox(row.f22_hz, f22; rtol = 1e-6)
            @test row.kind === :ladder && row.f_rung_hz ≤ row.f22_hz
            # with the engine's own time unit the frequency lies within 2 % above the rung (the
            # third rung by 4e-5: a time unit off by 0.2 % would put it below)
            row.rung > 1 && @test row.f22_hz < 1.02 * row.f_rung_hz
            @test (row.x_rel_au, row.vx_rel_kms) ==
                  (rec.x_rel_nb[1] * au_per_nb, rec.v_rel_nb[1] * vstar)
            @test (row.z_rel_au, row.vy_rel_kms) ==
                  (rec.x_rel_nb[3] * au_per_nb, rec.v_rel_nb[2] * vstar)
        end
        # the coalescence test of the engine: pericentre below 25 Schwarzschild radii 2 G M / c²
        last_rec = recs[end]
        rs_nb = 2 * (last_rec.mass1_nb + last_rec.mass2_nb) / c_nb^2
        @test isapprox(
            rows[end].q_peri_rs,
            last_rec.semi_nb * (1 - last_rec.ecc) / rs_nb;
            rtol = 2e-3,
        )
        @test 24.9 < rows[end].q_peri_rs < 25.1 && rows[end].kind === :coalescence
        # Peters' time of a circular pair, 5 a⁴ c⁵ / (256 m1 m2 M), by hand in N-body units
        t_peters_nb =
            5 * recs[1].semi_nb^4 * c_nb^5 /
            (256 * recs[1].mass1_nb * recs[1].mass2_nb * (50 / 306))
        @test isapprox(rows[1].t_peters_myr, t_peters_nb * tstar; rtol = 2e-3)
        # the orbital plane is the same in all records of the isolated pair
        l1 = (rows[1].l_x, rows[1].l_y, rows[1].l_z)
        @test isapprox(sum(abs2, l1), 1.0; atol = 1e-12)
        @test all(r -> isapprox(collect((r.l_x, r.l_y, r.l_z)), collect(l1); atol = 1e-9), rows)
        @test all(r -> isapprox(r.inclination_rad, acos(l1[3]); atol = 1e-9), rows)
    end

    @testset "restart duplicates" begin
        # a restart writes the present rung again, and the later records of the restarted run
        # repeat those of the first: of each pair and rung the earliest record counts
        @test !any(r -> r.repeated, table(restarted))
        both = table(vcat(planted, restarted))
        ladder = filter(r -> r.kind === :ladder, both)
        @test count(r -> r.repeated, ladder) == 5
        for rung in 1:5
            of_rung = filter(r -> r.rung == rung, ladder)
            @test length(of_rung) == 2 && !first(of_rung).repeated && last(of_rung).repeated
        end
        # a pair coalesces once: of the two records of the coalescence test the last one of the
        # file, that of the timeline that went on, is kept
        tests = filter(r -> r.kind === :coalescence, both)
        @test [r.repeated for r in tests] == [true, false] || [r.repeated for r in tests] == [false, true]
        @test only(r.time_nb for r in tests if !r.repeated) == 1.5986314419669023
    end

    @testset "hyperbolic pair" begin
        rec = only(read_gw_handoff(file_of(hyperbolic)))
        row = only(table(hyperbolic))
        @test row.e > 1 && row.a_au < 0 && isnan(row.t_peters_myr) && isnan(row.f22_hz)
        @test row.q_peri_au > 0
        # the pericentre the engine printed for this merger: 2.1e-12 N-body lengths
        @test isapprox(row.q_peri_au / au_per_nb, 2.06e-12; rtol = 0.02)
        @test row.phase_physical && row.perturber_list === :perturbers && row.n_perturbers == 50
        # the hyperbolic mean anomaly solves Kepler's equation e sinh H − H = M for the separation
        # of the record, r = a (1 − e cosh H): solved here for H by Newton's method
        @test isfinite(row.mean_anomaly_rad) && row.mean_anomaly_rad > 0   # receding
        H = asinh(row.mean_anomaly_rad / row.e)
        for _ in 1:60
            H -= (row.e * sinh(H) - H - row.mean_anomaly_rad) / (row.e * cosh(H) - 1)
        end
        @test isapprox(row.a_au * (1 - row.e * cosh(H)), row.r_au; rtol = 1e-6)
    end

    @testset "elements of a known orbit" begin
        # A Kepler orbit built from its elements (perifocal state rotated by Ω about z, i about
        # the node, ω about the angular momentum), G = 1: the table returns the elements
        function state(M, a, e, incl, Ω, ω, ν)
            p = a * (1 - e^2)
            r = p / (1 + e * cos(ν))
            xp = (r * cos(ν), r * sin(ν))
            vp = sqrt(M / p) .* (-sin(ν), e + cos(ν))
            rot(q) = (
                (cos(Ω) * cos(ω) - sin(Ω) * sin(ω) * cos(incl)) * q[1] +
                (-cos(Ω) * sin(ω) - sin(Ω) * cos(ω) * cos(incl)) * q[2],
                (sin(Ω) * cos(ω) + cos(Ω) * sin(ω) * cos(incl)) * q[1] +
                (-sin(Ω) * sin(ω) + cos(Ω) * cos(ω) * cos(incl)) * q[2],
                sin(ω) * sin(incl) * q[1] + cos(ω) * sin(incl) * q[2],
            )
            return rot(xp), rot(vp)
        end
        template = first(read_gw_handoff(file_of(hyperbolic)))
        with(x, v, m1, m2; kslow = 1) = GWHandoffRecord(;
            (
                k => getfield(template, k) for k in fieldnames(GWHandoffRecord) if
                !(k in (:x_rel_nb, :v_rel_nb, :mass1_nb, :mass2_nb, :kslow))
            )...,
            x_rel_nb = x,
            v_rel_nb = v,
            mass1_nb = m1,
            mass2_nb = m2,
            kslow = kslow,
        )
        m1, m2, a, e = 0.1, 0.05, 2.0e-6, 0.6
        # a prograde and a retrograde orbit, each receding from and approaching its pericentre
        for (incl, Ω, ω) in ((0.7, 1.1, 2.3), (2.4, 4.0, 5.5)), ν in (2.0, 4.5)
            x, v = state(m1 + m2, a, e, incl, Ω, ω, ν)
            row = only(
                gw_handoff_table(
                    [with(x, v, m1, m2)];
                    tstar_myr = tstar,
                    rbar_pc = rbar,
                    zmbar_msun = zmbar,
                    vstar_kms = vstar,
                ),
            )
            @test isapprox(row.a_au / au_per_nb, a; rtol = 1e-12)
            @test isapprox(row.e, e; atol = 1e-12)
            @test isapprox(row.inclination_rad, incl; atol = 1e-12)
            @test isapprox(row.node_rad, Ω; atol = 1e-12)
            @test isapprox(row.arg_peri_rad, ω; atol = 1e-11)
            @test isapprox(row.true_anomaly_rad, ν; atol = 1e-11)
            # mean anomaly by the half-angle relation of the eccentric anomaly
            E = mod2pi(2 * atan(sqrt((1 - e) / (1 + e)) * tan(ν / 2)))
            @test isapprox(row.mean_anomaly_rad, mod2pi(E - e * sin(E)); atol = 1e-11)
            @test isapprox(row.q_peri_au / au_per_nb, a * (1 - e); rtol = 1e-12)
            @test isapprox(row.arg_latitude_rad, mod2pi(ω + ν); atol = 1e-11)
            @test row.phase_physical
            @test isapprox(
                [row.l_x, row.l_y, row.l_z],
                [sin(Ω) * sin(incl), -cos(Ω) * sin(incl), cos(incl)];
                atol = 1e-12,
            )
        end
        incl, Ω, ω = 0.7, 1.1, 2.3
        gives(x, v) = only(
            gw_handoff_table(
                [with(x, v, m1, m2)];
                tstar_myr = tstar,
                rbar_pc = rbar,
                zmbar_msun = zmbar,
                vstar_kms = vstar,
            ),
        )
        # a hyperbola from its elements (a < 0, e = 1.5): hyperbolic anomaly by the half-angle
        # relation, mean anomaly e sinh H − H
        xh, vh = state(m1 + m2, -a, 1.5, incl, Ω, ω, 1.0)
        hyp = gives(xh, vh)
        @test isapprox(hyp.a_au / au_per_nb, -a; rtol = 1e-12) && isapprox(hyp.e, 1.5; atol = 1e-12)
        @test isapprox(hyp.node_rad, Ω; atol = 1e-12) && isapprox(hyp.arg_peri_rad, ω; atol = 1e-11)
        @test isapprox(hyp.true_anomaly_rad, 1.0; atol = 1e-11)
        H = 2 * atanh(sqrt((1.5 - 1) / (1.5 + 1)) * tan(1.0 / 2))
        @test isapprox(hyp.mean_anomaly_rad, 1.5 * sinh(H) - H; atol = 1e-11)
        @test isapprox(hyp.q_peri_au / au_per_nb, a * (1.5 - 1); rtol = 1e-12)
        # a circular inclined orbit has no pericentre: its phase is the argument of latitude
        xc, vc = state(m1 + m2, a, 0.0, incl, Ω, 0.0, 2.0)
        circ = gives(xc, vc)
        @test circ.e < 1e-12 && isnan(circ.arg_peri_rad) && isnan(circ.mean_anomaly_rad)
        @test isapprox(circ.arg_latitude_rad, 2.0; atol = 1e-11) &&
              isapprox(circ.node_rad, Ω; atol = 1e-12)
        # a circular orbit in the x-y plane has no node either: the state vectors stay in the row
        r0 = 3.0e-6
        flat = gives((r0, 0.0, 0.0), (0.0, sqrt((m1 + m2) / r0), 0.0))
        @test isnan(flat.node_rad) && isnan(flat.arg_latitude_rad) && flat.l_z == 1.0
        @test flat.x_rel_au == r0 * au_per_nb && flat.vy_rel_kms == sqrt((m1 + m2) / r0) * vstar
        @test isapprox(flat.q_peri_au / au_per_nb, r0; rtol = 1e-12)
        # a parabola at its pericentre: a is not finite, the pericentre is the separation
        para = gives((r0, 0.0, 0.0), (0.0, sqrt(2 * (m1 + m2) / r0), 0.0))
        @test isapprox(para.e, 1.0; atol = 1e-12) &&
              isapprox(para.q_peri_au / au_per_nb, r0; rtol = 1e-12)
        # with slow-down the stored phase is not that of the time of the record
        x, v = state(m1 + m2, a, e, incl, Ω, ω, 2.0)
        slowed = only(
            gw_handoff_table(
                [with(x, v, m1, m2; kslow = 3)];
                tstar_myr = tstar,
                rbar_pc = rbar,
                zmbar_msun = zmbar,
                vstar_kms = vstar,
            ),
        )
        @test !slowed.phase_physical
    end

    @testset "records of a restarted run" begin
        # The engine appends: the file of a run restarted from the dump at t = 1.5 holds the
        # records of the first segment and then those of the second. With the size of the file
        # at the restart in the run record, the records the first segment wrote behind 1.5 go,
        # the rung the restart writes again stays and is marked
        first_segment = read_gw_handoff(file_of(planted))
        second_segment = read_gw_handoff(file_of(restarted))
        records = vcat(first_segment, second_segment)
        width = 823
        positions = collect(width .* (0:(length(records) - 1)))
        run_info = Dict{String,Any}(
            "segments" => Any[
                Dict{String,Any}("status" => "killed", "t_start" => 0.0, "t_end" => 1.59),
                Dict{String,Any}(
                    "status" => "completed",
                    "t_start" => 1.5,
                    "rerun" => true,
                    "record_offsets" => Dict{String,Any}("gwhand.47" => 6 * width),
                ),
            ],
        )
        kept = nd._handoff_restart_dedup(records, positions, run_info, 12 * width)
        @test length(kept) == 7
        @test kept[1] === first_segment[1] && kept[2:end] == second_segment
        rows = gw_handoff_table(
            kept;
            tstar_myr = tstar,
            rbar_pc = rbar,
            zmbar_msun = zmbar,
            vstar_kms = vstar,
        )
        @test count(r -> r.kind === :coalescence, rows) == 1
        @test [(r.rung, r.repeated) for r in rows if r.kind === :ladder] == [(1, false), (1, true), (2, false), (3, false), (4, false), (5, false)]
        # without a run record, and with a restart launched without the size, nothing is inferred
        @test length(
            nd._handoff_restart_dedup(records, positions, Dict{String,Any}(), 12 * width),
        ) == 12
        no_size = deepcopy(run_info)
        delete!(no_size["segments"][2], "record_offsets")
        @test length(nd._handoff_restart_dedup(records, positions, no_size, 12 * width)) == 12
        # a rung and the coalescence test written at one check (one time, one pair) are both kept
        same_time = GWHandoffRecord(;
            (
                k => getfield(first_segment[5], k) for
                k in fieldnames(GWHandoffRecord) if k !== :time_nb
            )...,
            time_nb = first_segment[6].time_nb,
        )
        pair = [same_time, first_segment[6]]
        one_segment = Dict{String,Any}("segments" => Any[run_info["segments"][1]])
        @test nd._handoff_restart_dedup(pair, [0, width], one_segment, 2 * width) == pair
        # the file through the reader of the pipeline
        path = file_of(vcat(planted, restarted))
        @test length(nd._handoff_records(path, Dict{String,Any}())) == 12
    end

    @testset "arguments and writer" begin
        recs = read_gw_handoff(file_of(planted))
        for bad in (0.0, -1.0, NaN)
            @test_throws ArgumentError gw_handoff_table(
                recs;
                tstar_myr = bad,
                rbar_pc = 1.0,
                zmbar_msun = 1.0,
                vstar_kms = 1.0,
            )
            @test_throws ArgumentError gw_handoff_table(
                recs;
                tstar_myr = 1.0,
                rbar_pc = bad,
                zmbar_msun = 1.0,
                vstar_kms = 1.0,
            )
            @test_throws ArgumentError gw_handoff_table(
                recs;
                tstar_myr = 1.0,
                rbar_pc = 1.0,
                zmbar_msun = bad,
                vstar_kms = 1.0,
            )
            @test_throws ArgumentError gw_handoff_table(
                recs;
                tstar_myr = 1.0,
                rbar_pc = 1.0,
                zmbar_msun = 1.0,
                vstar_kms = bad,
            )
        end
        @test isempty(
            gw_handoff_table(
                GWHandoffRecord[];
                tstar_myr = 1.0,
                rbar_pc = 1.0,
                zmbar_msun = 1.0,
                vstar_kms = 1.0,
            ),
        )
        path = joinpath(mktempdir(), "gw_handoff.csv")
        @test write_gw_handoff(path, table(planted)) == path
        written = readlines(path)
        @test length(written) == 7
        # times with the digits that restore them: two records 1e-10 time units apart at t = 500
        # (the last rung and the coalescence test of a pair) stay apart in the file
        close_pair = [
            GWHandoffRecord(;
                (
                    k => getfield(recs[6], k) for
                    k in fieldnames(GWHandoffRecord) if k !== :time_nb
                )...,
                time_nb = t,
            ) for t in (500.0, 500.0 + 1.0e-10)
        ]
        close_path = joinpath(mktempdir(), "close.csv")
        write_gw_handoff(
            close_path,
            gw_handoff_table(
                close_pair;
                tstar_myr = 1.0,
                rbar_pc = 1.0,
                zmbar_msun = 1.0,
                vstar_kms = 1.0,
            ),
        )
        close_lines = readlines(close_path)
        column = findfirst(==("time_nb"), split(close_lines[1], ','))
        back = [parse(Float64, split(l, ',')[column]) for l in close_lines[2:3]]
        @test back == [500.0, 500.0 + 1.0e-10] && back[1] != back[2]
        @test all(l -> count(==(','), l) == fieldcount(GWHandoffRow) - 1, written)
        @test split(first(written), ',') == String.(collect(fieldnames(GWHandoffRow)))
    end
end
