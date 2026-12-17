# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.

@testset "Restart dump selection and join" begin
    record(payload::Vector{UInt8}) = vcat(
        reinterpret(UInt8, [Int32(length(payload))]),
        payload,
        reinterpret(UInt8, [Int32(length(payload))]),
    )
    dump_bytes() = vcat(record(collect(UInt8, 1:40)), record(zeros(UInt8, 16)), record(UInt8[7]))
    marker_lines(t, name, unit) =
        "  MYDUMP    $(t)      $(name)                         $(unit) $(name)                \n" *
        "  W MYDUMP J,II,NPARTMP=         $(unit)           1     1572864\n" *
        "  NA-NS=          85         168         530\n"
    adj(t) =
        " ADJUST:  TIME    $(t)  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00" *
        " DELTA   0.000E+00 DETOT   0.000E+00 E  -2.500E-01 EKIN   2.500E-01 POT   5.000E-01 ETIDE   0.000E+00 ETOT  -2.500E-01\n"
    first_line(s) = s[1:findfirst('\n', s)]
    NA_NS = "  NA-NS=          85         168         530\n"

    # The marker block parses to the dump's name and exact time
    d0 = mktempdir()
    write(joinpath(d0, "out1000"), marker_lines(1.5, "comm.2_1.5", 204))
    mk0 = Nbody6Dynamics._dump_markers(joinpath(d0, "out1000"))
    @test length(mk0) == 1 && mk0[1].file == "comm.2_1.5" && mk0[1].time_nb == 1.5

    # 1. Record walk of a dump file
    complete = Nbody6Dynamics._dump_complete
    d1 = mktempdir()
    probe(bytes) = (p = joinpath(d1, "probe"); write(p, bytes); complete(p))
    @test probe(dump_bytes())
    @test !probe(record(collect(UInt8, 1:40)))
    @test !probe(dump_bytes()[1:(end - 3)])
    @test !probe(vcat(dump_bytes(), UInt8[1, 2]))
    mismatched = vcat(
        reinterpret(UInt8, [Int32(4)]),
        zeros(UInt8, 4),
        reinterpret(UInt8, [Int32(5)]),
        record(zeros(UInt8, 16)),
    )
    @test !probe(mismatched)
    @test !probe(UInt8[])
    @test !complete(joinpath(d1, "absent"))

    # 2. Choice of the restart dump
    resume = Nbody6Dynamics._resume_dump
    d = mktempdir()
    so = joinpath(d, "out1000")
    head_a = adj("1.00000E+00") * marker_lines(1.0, "comm.2_1.0", 203) * adj("1.50000E+00")
    text_a =
        head_a *
        marker_lines(1.5, "comm.2_1.5", 204) *
        adj("2.00000E+00") *
        marker_lines(2.0, "comm.2_2.0", 205)
    write(so, text_a)
    write(joinpath(d, "comm.2_1.0"), dump_bytes())
    write(joinpath(d, "comm.2_1.5"), dump_bytes())
    write(joinpath(d, "comm.2_2.0"), dump_bytes()[1:20])
    mk_a = resume(d, so)
    @test mk_a !== nothing
    # The dump written after an energy halt holds the failed state: passed over, even as the only
    # reported dump, and the fallback by name does not take it either
    dh = mktempdir()
    soh = joinpath(dh, "out1000")
    halt = "         CALCULATIONS HALTED * * *\n"
    write(soh, head_a * halt * marker_lines(1.6, "comm.1_1.6", 201))
    write(joinpath(dh, "comm.2_1.0"), dump_bytes())
    write(joinpath(dh, "comm.1_1.6"), dump_bytes())
    mk_h = @test_logs (:warn, r"written by the energy halt") resume(dh, soh)
    @test mk_h !== nothing && mk_h.file == "comm.2_1.0"
    rm(joinpath(dh, "comm.2_1.0"))
    @test (@test_logs (:warn, r"written by the energy halt") resume(dh, soh)) === nothing
    @test mk_a.file == "comm.2_1.5" && mk_a.time_nb == 1.5
    @test mk_a.line_end == sizeof(head_a * first_line(marker_lines(1.5, "comm.2_1.5", 204)))
    write(joinpath(d, "comm.2_2.0"), dump_bytes())
    @test resume(d, so).file == "comm.2_2.0"

    # 3. End of the lines printed with a dump
    block_end = Nbody6Dynamics._marker_block_end
    pos = block_end(so, mk_a)
    @test endswith(text_a[1:pos], NA_NS)
    @test startswith(text_a[(pos + 1):end], " ADJUST:  TIME    2.00000E+00")
    @test block_end(so, (file = "comm.2_2.0", time_nb = 2.0, line_end = filesize(so))) ==
          filesize(so)
    @test_throws ArgumentError block_end(so, (file = "comm.2_1.5", time_nb = 1.5, line_end = -1))

    # 2c. A name written twice is judged by its last marker only
    d = mktempdir()
    so = joinpath(d, "out1000")
    write(
        so,
        marker_lines(1.0, "comm.2_1.0", 203) *
        marker_lines(13.390625, "comm.1_13.4", 228) *
        marker_lines(13.390625, "comm.1_13.4", 201),
    )
    write(joinpath(d, "comm.2_1.0"), dump_bytes())
    write(joinpath(d, "comm.1_13.4"), dump_bytes()[1:20])
    @test resume(d, so).file == "comm.2_1.0"

    # 2d. No marker: the latest complete dump by name
    d = mktempdir()
    so = joinpath(d, "out1000")
    write(so, adj("1.00000E+00"))
    write(joinpath(d, "comm.2_1.0"), dump_bytes())
    write(joinpath(d, "comm.2_10.0"), dump_bytes())
    @test resume(d, so) == (file = "comm.2_10.0", time_nb = 10.0, line_end = -1)

    # 2e. No marker and no complete dump
    d = mktempdir()
    so = joinpath(d, "out1000")
    write(so, adj("1.00000E+00"))
    @test resume(d, so) === nothing
    write(joinpath(d, "comm.2_1.0"), dump_bytes()[1:20])
    @test resume(d, so) === nothing

    # 2f. Dumps written inside a subsystem (NSUB > 0) are passed over (P2)
    # Second record as mydump.F writes it: NTOT NPAIRS NTTOT, then /NAMES/ from N
    names_record(; nsub, nmerge = 2) = record(
        collect(reinterpret(UInt8, Int32[6111, 1111, 0, 5000, 550, 10, 1, nmerge, nsub, 0, 0, 0])),
    )
    engine_dump(; nsub) =
        vcat(record(collect(UInt8, 1:40)), names_record(; nsub = nsub), record(UInt8[7]))
    counts = Nbody6Dynamics._dump_counts
    d = mktempdir()
    write(joinpath(d, "comm.1_2.0"), engine_dump(; nsub = 1))
    @test counts(joinpath(d, "comm.1_2.0")) ==
          (ntot = 6111, npairs = 1111, n = 5000, nmerge = 2, nsub = 1)
    write(joinpath(d, "short"), dump_bytes())
    @test counts(joinpath(d, "short")) === nothing
    @test counts(joinpath(d, "absent")) === nothing
    @test !Nbody6Dynamics._restartable(joinpath(d, "comm.1_2.0"))
    @test Nbody6Dynamics._restartable(joinpath(d, "short"))
    so = joinpath(d, "out1000")
    write(
        so,
        marker_lines(1.5, "comm.2_1.5", 204) *
        adj("2.00000E+00") *
        marker_lines(2.0, "comm.1_2.0", 201),
    )
    write(joinpath(d, "comm.2_1.5"), engine_dump(; nsub = 0))
    mk_f = @test_logs (:warn, r"inside a subsystem") resume(d, so)
    @test mk_f.file == "comm.2_1.5" && mk_f.time_nb == 1.5
    rm(joinpath(d, "comm.2_1.5"))
    @test (@test_logs (:warn, r"inside a subsystem") resume(d, so)) === nothing

    # A dump holds its time: TTOT is the REAL*8 word 158 of /PARAMS/ in the second
    # record, behind NTOT, NPAIRS, NTTOT, 85 integers and 168 four-byte words
    # (mydump.F). Its name holds the time rounded to the decimals of DTADJ, so a dump
    # without a stdout line takes the time of the file
    # The first record holds NMAX, KMAX, LMAX, MMAX, MLD, MLR, MLV, MCL, NCMAX, NTMAX; the
    # blocks behind /PARAMS/ have ND = 381 + MLR + MLD + MLV, NE = 24, NG = 132, NL = 99,
    # NM = 60, NO = 20 MCL + 16, NP = 32 NTMAX, NQ = 31 MMAX, NS = 44 MMAX four-byte words
    # (`extra` bytes more make a second record of another layout)
    timed_dump(t; extra = 0) = vcat(
        record(collect(reinterpret(UInt8, Int32[100, 10, 10, 1, 1, 1, 1, 1, 1, 1]))),
        record(
            vcat(
                collect(reinterpret(UInt8, Int32[6111, 1111, 0, 5000, 550, 10, 1, 2, 0])),
                zeros(UInt8, 4 * (3 + 85 + 168) - 36),
                collect(reinterpret(UInt8, vcat(zeros(157), [t], zeros(107)))),
                zeros(UInt8, 4 * (384 + 24 + 132 + 99 + 60 + 36 + 32 + 31 + 44) + extra),
            ),
        ),
        record(UInt8[7]),
    )
    ttot = Nbody6Dynamics._dump_ttot
    dt = mktempdir()
    write(joinpath(dt, "comm.1_13."), timed_dump(13.390625))         # DTADJ = 1
    write(joinpath(dt, "comm.1_13.4"), timed_dump(13.390625))        # DTADJ = 0.5
    write(joinpath(dt, "comm.1_14."), timed_dump(13.390625))         # not the time of the name
    write(joinpath(dt, "comm.2_2.0"), engine_dump(; nsub = 0))       # too short to hold it
    @test ttot(joinpath(dt, "comm.1_13.")) == 13.390625
    @test ttot(joinpath(dt, "comm.1_13.4")) == 13.390625
    @test isnan(ttot(joinpath(dt, "comm.1_14.")))
    @test isnan(ttot(joinpath(dt, "comm.2_2.0")))
    @test isnan(ttot(joinpath(dt, "absent")))
    @test Nbody6Dynamics._dump_time_exact(dt, "comm.1_13.") == 13.390625
    @test Nbody6Dynamics._dump_time_exact(dt, "comm.1_14.") == 14.0
    # The name as `string_left.f` writes it for DTADJ = 1 has no point. A second record
    # of another length is not this layout. A time half a unit from the name's, where
    # the name's own value is rounded to a Float64 (the difference computes to
    # 5.0000017e-7 against half a unit of 5e-7), is the dump's
    dt2 = mktempdir()
    t_half = 10000.0 + 274878 * 2.0^-39
    write(joinpath(dt2, "comm.1_13"), timed_dump(13.390625))
    write(joinpath(dt2, "comm.1_13.39"), timed_dump(13.390625; extra = 4))
    write(joinpath(dt2, "comm.1_10000.000001"), timed_dump(t_half))
    @test ttot(joinpath(dt2, "comm.1_13")) == 13.390625
    @test isnan(ttot(joinpath(dt2, "comm.1_13.39")))
    @test ttot(joinpath(dt2, "comm.1_10000.000001")) == t_half
    # Array sizes that give a second record shorter than the part read (1312 bytes
    # against 2288): refused, where the word would be taken from the third record
    odd_sizes = Int32[100, 10, 10, -9, -9, -9, -9, -9, 1, -9]
    @test Nbody6Dynamics._dump_record2_bytes(odd_sizes) == 1312
    write(
        joinpath(dt2, "comm.2_0"),
        vcat(
            record(collect(reinterpret(UInt8, odd_sizes))),
            record(zeros(UInt8, 1312)),
            record(zeros(UInt8, 2000)),
        ),
    )
    @test isnan(ttot(joinpath(dt2, "comm.2_0")))
    @test Nbody6Dynamics._dump_record2_bytes([100, 10, 10, 1, 1, 1, 1, 1, 1, 1]) == 4 * 1628
    # the sizes of the fork's params.h, and the record its dumps hold
    @test Nbody6Dynamics._dump_record2_bytes([
        1572864,
        524288,
        600,
        2048,
        22,
        600,
        200,
        10,
        10,
        10000,
    ]) == 1904480
    # Two dumps whose names carry one rounded time: the later by the times they hold
    dt3 = mktempdir()
    write(joinpath(dt3, "comm.1_13"), timed_dump(12.6))
    write(joinpath(dt3, "comm.2_13"), timed_dump(13.0))
    @test Nbody6Dynamics._latest_dump(dt3) == "comm.2_13"
    write(joinpath(dt3, "comm.1_13"), timed_dump(13.2))
    @test Nbody6Dynamics._latest_dump(dt3) == "comm.1_13"
    rm(joinpath(dt, "comm.1_14."))
    write(joinpath(dt, "out1000"), adj("1.30000E+01"))
    mk_t = resume(dt, joinpath(dt, "out1000"))
    @test mk_t.file == "comm.1_13.4" && mk_t.time_nb == 13.390625 && mk_t.line_end == -1

    # 4. Cut offset of a series file
    cut_offset = Nbody6Dynamics._series_cut_offset
    d4 = mktempdir()
    series_path = joinpath(d4, "lagr.7")
    series_lines = [
        "## header\n",
        "TIME   a   b\n",
        "0.00000000000000000E+00 1 2\n",
        "0.10000000000000000E+01 1 2\n",
        "0.20000000000000000E+01 1 2\n",
        "0.30000000000000000E+01 1 2\n",
    ]
    write(series_path, join(series_lines))
    off_2 = sum(sizeof, series_lines[1:4])
    off_3 = sum(sizeof, series_lines[1:5])
    @test cut_offset(series_path, 1.0) == off_2
    @test cut_offset(series_path, 3.0) === nothing
    @test cut_offset(series_path, 1.99) == off_2
    @test cut_offset(series_path, 2.0 - 1.0e-12) == off_3
    @test cut_offset(joinpath(d4, "absent"), 1.0) === nothing
    # A file that stamps its times with six digits (esc.11, 1P,E13.5; stamps as gfortran
    # prints them for DTADJ = 161/256): the records of the cut time stay, rounded up or not
    esc_path = joinpath(d4, "esc.11")
    esc_lines = [
        "         TTOT         BODY\n",
        "  1.25781E+00  1.00000E-03\n",       # 2 DTADJ = 1.2578125
        "  1.88672E+00  1.00000E-03\n",       # 3 DTADJ = 1.88671875
        "  1.88672E+00  2.00000E-03\n",
        "  2.51562E+00  1.00000E-03\n",       # 4 DTADJ = 2.515625
    ]
    write(esc_path, join(esc_lines))
    dt = 161 / 256
    @test cut_offset(esc_path, 3 * dt) == sum(sizeof, esc_lines[1:2])
    @test cut_offset(esc_path, 3 * dt; sigdigits = 6) == sum(sizeof, esc_lines[1:4])
    @test cut_offset(esc_path, 2 * dt; sigdigits = 6) == sum(sizeof, esc_lines[1:2])
    @test cut_offset(esc_path, 4 * dt; sigdigits = 6) === nothing
    # a stamp half a unit of the sixth digit above its time (1000.375, tie to even)
    tie_lines = ["  1.00038E+03  1.00000E-03\n", "  1.00050E+03  1.00000E-03\n"]
    write(esc_path, join(tie_lines))
    @test cut_offset(esc_path, 1000.375; sigdigits = 6) == sizeof(tie_lines[1])
    @test cut_offset(esc_path, 0.0; sigdigits = 6) == 0
    # a tie rounded down (gfortran prints 1000.125 as 1.00012E+03): the next stamp is a
    # later adjustment's and goes; so does the one after a time printed into the next
    # decade (9999.99609375 as 1.00000E+04)
    down_lines = ["  1.00012E+03  1.00000E-03\n", "  1.00013E+03  1.00000E-03\n"]
    write(esc_path, join(down_lines))
    @test cut_offset(esc_path, 1000.125; sigdigits = 6) == sizeof(down_lines[1])
    decade_lines = ["  1.00000E+04  1.00000E-03\n", "  1.00001E+04  1.00000E-03\n"]
    write(esc_path, join(decade_lines))
    @test cut_offset(esc_path, 9999.99609375; sigdigits = 6) == sizeof(decade_lines[1])
    # below 10⁻⁴ a unit of the sixth digit is finer than the 10⁻⁹ of the other files
    small_lines = ["  1.00000E-04  1.00000E-03\n", "  1.00001E-04  1.00000E-03\n"]
    write(esc_path, join(small_lines))
    @test cut_offset(esc_path, 1.0e-4; sigdigits = 6) == sizeof(small_lines[1])

    # 5. Moving a tail
    move_tail = Nbody6Dynamics._move_tail
    d5 = mktempdir()
    src = joinpath(d5, "a")
    dest = joinpath(d5, "tails", "a.tail")
    write(src, "abcdef")
    @test move_tail(src, 2, dest) == 4
    @test read(src, String) == "ab" && read(dest, String) == "cdef"
    src2 = joinpath(d5, "b")
    write(src2, "xyz")
    @test move_tail(src2, 1, dest) == 2
    @test read(src2, String) == "x" && read(dest, String) == "yz"
    @test read(joinpath(d5, "tails", "a#1.tail"), String) == "cdef"
    dest3 = joinpath(d5, "tails", "c.tail")
    @test move_tail(src2, filesize(src2), dest3) == 0
    @test !isfile(dest3) && read(src2, String) == "x"

    # 6. Time unit from global.30
    d6 = mktempdir()
    write(
        joinpath(d6, "global.30"),
        "TIME[NB} TIME[Myr] TCR[Myr]\n" * "0.0 0.0 1\n" * "0.5 3.25 1\n",
    )
    @test Nbody6Dynamics._time_unit_myr(d6) == 6.5
    @test isnan(Nbody6Dynamics._time_unit_myr(mktempdir()))

    # 7. Time in the name of a time-stamped file
    stamp = Nbody6Dynamics._timestamped_time
    @test stamp("conf.3_12.5") == 12.5
    @test stamp("comm.2_10.0") == 10.0
    @test stamp("sev.83_3") == 3.0
    for name in ("dat.10", "lagr.7", "merger_ic.toml", "telemetry_2.csv", "comm.2_notatime")
        @test isnan(stamp(name))
    end

    # 8. TCRIT of an engine input: of the &ININPUT group the engine reads
    d8 = mktempdir()
    inp = joinpath(d8, "a.inp")
    first_group = "&INNBODY6\nKSTART=1,TCOMP=1E+08 /\n"
    write(
        inp,
        "! TCRIT = 99 in words\n" *
        first_group *
        "&ININPUT\n" *
        "N=1000,DTADJ=0.5,DELTAT=1,TCRIT=40.00,QE=2.000E-04 /\n",
    )
    @test Nbody6Dynamics._tcrit_of(inp) == 40.0
    write(inp, first_group * "&ININPUT\nN=1000,TCRIT=1.5D+02,QE=2.000E-04 /\n")
    @test Nbody6Dynamics._tcrit_of(inp) == 150.0
    write(inp, first_group * "&ININPUT\nN=1000,QE=2.000E-04 /\n")
    @test_throws r"no TCRIT entry" Nbody6Dynamics._tcrit_of(inp)
    write(inp, "&ININPUT\nN=1000,TCRIT=40.00,QE=2.000E-04 /\n")
    @test_throws r"no &INNBODY6 block" Nbody6Dynamics._tcrit_of(inp)

    # 9. Join after a killed segment
    discard = Nbody6Dynamics._discard_after
    cut_names = ("out1000", "lagr.7", "global.30", "esc.11", "event.35")
    function build_killed(out)
        write(
            joinpath(out, "out1000"),
            adj("0.00000E+00") *
            adj("1.00000E+00") *
            adj("2.00000E+00") *
            marker_lines(2.0, "comm.2_2.0", 205) *
            " WD/NS/BH FORMATION T=  2.10000E+00\n" *
            adj("2.50000E+00") *
            marker_lines(2.5, "comm.2_2.5", 206) *
            adj("3.00000E+00"),
        )
        lagr_times = (
            "0.00000000000000000E+00",
            "0.10000000000000000E+01",
            "0.20000000000000000E+01",
            "0.25000000000000000E+01",
            "0.30000000000000000E+01",
        )
        write(joinpath(out, "lagr.7"), "## header\nTIME a\n" * join("$(t) 1\n" for t in lagr_times))
        times = (0.0, 1.0, 2.0, 3.0)
        write(
            joinpath(out, "global.30"),
            "TIME[NB} TIME[Myr]\n" * join("$(t) $(6.5 * t)\n" for t in times),
        )
        write(
            joinpath(out, "esc.11"),
            "         TTOT         BODY\n" * "  1.00000E+00 1\n" * "  2.50000E+00 2\n",
        )
        write(
            joinpath(out, "event.35"),
            "TIME[Myr] NDISS\n" * join("$(6.5 * t) 0\n" for t in times),
        )
        for f in ("conf.3_2", "conf.3_3", "sev.83_3", "comm.2_2.5", "comm.2_3.0")
            write(joinpath(out, f), "content of $f\n")
        end
        for f in ("coll.13", "err1000", "dat.10")
            write(joinpath(out, f), "content of $f\n")
        end
        write(joinpath(out, "comm.2_2.0"), dump_bytes())
        touch(joinpath(out, "status.36"))
        return Dict(name => read(joinpath(out, name), String) for name in cut_names)
    end

    out = mktempdir()
    orig = build_killed(out)
    untouched =
        Dict(f => read(joinpath(out, f)) for f in ("coll.13", "err1000", "dat.10", "status.36"))
    so9 = joinpath(out, "out1000")
    m = first(Nbody6Dynamics._dump_markers(so9))
    @test m.file == "comm.2_2.0"
    r = discard(out, so9, m; segment = 1, last_status = "killed")
    @test r["moved"] == sort([
        "out1000.tail",
        "lagr.7.tail",
        "global.30.tail",
        "esc.11.tail",
        "event.35.tail",
        "conf.3_3",
        "sev.83_3",
        "comm.2_2.5",
        "comm.2_3.0",
    ])
    @test r["dir"] == joinpath("discarded", "segment_1")
    @test r["t_from"] == 2.0 && r["t_to"] == 3.0
    @test r["uncut"] == ["coll.13", "err1000"]
    disc = joinpath(out, "discarded", "segment_1")
    so_text = read(so9, String)
    @test endswith(so_text, NA_NS)
    @test count("ADJUST:", so_text) == 3
    for name in cut_names
        @test read(joinpath(out, name), String) * read(joinpath(disc, name * ".tail"), String) ==
              orig[name]
    end
    lagr_kept = split(read(joinpath(out, "lagr.7"), String), '\n'; keepempty = false)
    @test startswith(last(lagr_kept), "0.20000000000000000E+01")
    @test read(joinpath(out, "esc.11"), String) == "         TTOT         BODY\n  1.00000E+00 1\n"
    @test read(joinpath(out, "event.35"), String) == "TIME[Myr] NDISS\n0.0 0\n6.5 0\n13.0 0\n"
    @test read(joinpath(out, "global.30"), String) ==
          "TIME[NB} TIME[Myr]\n0.0 0.0\n1.0 6.5\n2.0 13.0\n"
    @test isfile(joinpath(out, "conf.3_2")) && isfile(joinpath(out, "comm.2_2.0"))
    # The escapers of the dump's own adjustment are removed before the dump and stamped
    # with six digits: at t = 3·161/256 the stamp lies above the dump time, and stays
    out_esc = mktempdir()
    so_esc = joinpath(out_esc, "out1000")
    write(
        so_esc,
        adj("1.25781E+00") *
        adj("1.88672E+00") *
        marker_lines(1.88671875, "comm.2_1.88671875", 205) *
        adj("2.51562E+00"),
    )
    write(
        joinpath(out_esc, "esc.11"),
        "         TTOT         BODY\n  1.25781E+00 1\n  1.88672E+00 2\n  1.88672E+00 3\n  2.51562E+00 4\n",
    )
    r_esc = discard(
        out_esc,
        so_esc,
        only(Nbody6Dynamics._dump_markers(so_esc));
        segment = 1,
        last_status = "killed",
    )
    @test r_esc["moved"] == ["esc.11.tail", "out1000.tail"]
    @test read(joinpath(out_esc, "esc.11"), String) ==
          "         TTOT         BODY\n  1.25781E+00 1\n  1.88672E+00 2\n  1.88672E+00 3\n"
    @test read(joinpath(out_esc, "discarded", "segment_1", "esc.11.tail"), String) ==
          "  2.51562E+00 4\n"
    for f in ("conf.3_3", "sev.83_3", "comm.2_2.5", "comm.2_3.0")
        @test isfile(joinpath(disc, f)) && !isfile(joinpath(out, f))
    end
    for (f, bytes) in untouched
        @test read(joinpath(out, f)) == bytes
    end
    r2 = discard(out, so9, m; segment = 1, last_status = "killed")
    @test isempty(r2["moved"]) && r2["dir"] == ""

    # 10. Join after a stop
    out = mktempdir()
    so10 = joinpath(out, "out1000")
    after_block = "\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.0\n"
    write(
        so10,
        adj("1.00000E+00") *
        "         TERMINATION BY MANUAL INTERVENTION\n" *
        marker_lines(1.390625, "comm.1_1.4", 228) *
        after_block,
    )
    write(joinpath(out, "lagr.7"), "0.0 1\n1.0 1\n")
    write(joinpath(out, "conf.3_1"), "content of conf.3_1\n")
    write(joinpath(out, "comm.1_1.4"), dump_bytes())
    snapshot(dir) = Dict(f => read(joinpath(dir, f)) for f in readdir(dir))
    before = snapshot(out)
    m10 = only(Nbody6Dynamics._dump_markers(so10))
    r = discard(out, so10, m10; segment = 2, last_status = "stopped")
    @test isempty(r["moved"]) && r["dir"] == ""
    @test snapshot(out) == before
    r = discard(out, so10, m10; segment = 2, last_status = "killed")
    @test r["moved"] == ["out1000.tail"]
    @test read(joinpath(out, "discarded", "segment_2", "out1000.tail"), String) == after_block
    @test endswith(read(so10, String), NA_NS)

    # 11. A dump without a stdout line: the stdout capture is left whole
    out = mktempdir()
    orig = build_killed(out)
    so11 = joinpath(out, "out1000")
    m11 = (file = "comm.2_2.0", time_nb = 2.0, line_end = -1)
    r = discard(out, so11, m11; segment = 1, last_status = "killed")
    @test !("out1000.tail" in r["moved"])
    @test r["moved"] == sort([
        "lagr.7.tail",
        "global.30.tail",
        "esc.11.tail",
        "event.35.tail",
        "conf.3_3",
        "sev.83_3",
        "comm.2_2.5",
        "comm.2_3.0",
    ])
    @test read(so11, String) == orig["out1000"]
    disc = joinpath(out, "discarded", "segment_1")
    for name in ("lagr.7", "global.30", "esc.11", "event.35")
        @test read(joinpath(out, name), String) * read(joinpath(disc, name * ".tail"), String) ==
              orig[name]
    end
    @test read(joinpath(out, "esc.11"), String) == "         TTOT         BODY\n  1.00000E+00 1\n"
    for f in ("conf.3_3", "sev.83_3", "comm.2_2.5", "comm.2_3.0")
        @test isfile(joinpath(disc, f)) && !isfile(joinpath(out, f))
    end
end

@testset "A restart joins cleanly only on the dump the run ended with" begin
    marker_lines(t, name, unit) =
        "  MYDUMP    $(t)      $(name)                         $(unit) $(name)                \n" *
        "  W MYDUMP J,II,NPARTMP=         $(unit)           1     1572864\n" *
        "  NA-NS=          85         168         530\n"
    adj(t) = " ADJUST:  TIME    $(t)  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00\n"
    stop_line = "\n         TERMINATION BY MANUAL INTERVENTION\n"
    end_line = "\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000     10.50000000     10.50000000\n"
    function clean(text, status)
        out = mktempdir()
        so = joinpath(out, "out1000")
        write(so, text)
        m = last(Nbody6Dynamics._dump_markers(so))
        r = Nbody6Dynamics._discard_after(out, so, m; segment = 1, last_status = status)
        return r["clean"], r["moved"]
    end
    saved = "\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.00000000E+00  1.05000000E+01  1.05000000E+01\n"
    ckpt = adj("1.00000E+01") * marker_lines(10.0, "comm.2_10.0", 202)
    # Stopped and completed on their own dumps: the stop request (line 90, MYDUMP,
    # COMMON SAVED AT), the run-time limit (no line 90), END RUN followed by its dump
    stop_dump = marker_lines(10.5, "comm.1_10.5", 203) * saved
    @test clean(ckpt * adj("1.05000E+01") * stop_line * stop_dump, "stopped")[1]
    @test clean(ckpt * adj("1.05000E+01") * stop_dump, "stopped")[1]
    @test clean(
        ckpt * adj("1.05000E+01") * end_line * marker_lines(10.5, "comm.1_10.5", 204),
        "completed",
    )[1]
    # With KZ(1) = 0 the checkpoint of the last adjustment, at the END RUN time
    @test clean(
        ckpt * adj("1.05000E+01") * marker_lines(10.5, "comm.2_10.5", 202) * end_line,
        "completed",
    )[1]
    # A stop without a dump (KZ(1) = 0) and an end without one, after the checkpoint at
    # 10: the restart from it repeats (10, 10.5], whose stdout is moved aside
    for (tail, status) in ((stop_line, "stopped"), (end_line, "completed"))
        ok, moved = clean(ckpt * adj("1.05000E+01") * tail, status)
        @test !ok && "out1000.tail" in moved
    end
    # A dump of an earlier segment before the END RUN of this one
    @test !clean(
        ckpt * marker_lines(10.0, "comm.1_10.0", 203) * adj("1.05000E+01") * end_line,
        "completed",
    )[1]
    # FORMAT 65 prints TOFF, TIME, TTOT as 3F16.8: the time is compared to the 10⁻⁸ of
    # that field, so the checkpoint one DTADJ = 1/512 before an end at 20000 repeats it
    end_at(fields) =
        "\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=" *
        fields *
        "  CPUTOT =   12.3  ERRTOT = 1.00000D-05  DETOT = 2.00000D-05\n"
    end_20000 = end_at("      0.00000000  20000.00000000  20000.00000000")
    t_before = 20000.0 - 1 / 512
    @test clean(
        adj("2.00000E+04") * marker_lines(20000.0, "comm.2_20000.0", 202) * end_20000,
        "completed",
    )[1]
    @test !clean(
        adj("2.00000E+04") *
        marker_lines(t_before, "comm.2_$(t_before)", 202) *
        adj("2.00000E+04") *
        end_20000,
        "completed",
    )[1]
    # From 10⁶ time units on the three fields touch, from 10⁷ on they are asterisks
    # (lines as gfortran prints them): read by width, and no clean join on a time that
    # cannot be read
    end_1e6 = end_at("      0.000000001000000.000000001000000.00000000")
    end_1e7 = end_at("      0.00000000" * "*"^32)
    @test Nbody6Dynamics._end_run_ttot(end_line) == 10.5
    @test Nbody6Dynamics._end_run_ttot(end_1e6) == 1.0e6
    @test isnan(Nbody6Dynamics._end_run_ttot(end_1e7))
    @test isnan(Nbody6Dynamics._end_run_ttot("         END RUN DEFERRED   TTOT =  1.05000000E+01"))
    @test Nbody6Dynamics._end_run_ttot("END RUN  TOFF/TIME/TTOT= 0.0 8.0 8.0  CPUTOT = 1.0") == 8.0
    # a line cut inside TTOT = 100 holds no time, with its line end or without
    cut_line = "         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000    100.00000000    10"
    @test isnan(Nbody6Dynamics._end_run_ttot(cut_line))
    @test isnan(Nbody6Dynamics._end_run_ttot(cut_line * "\n"))
    ckpt_1e6 = adj("1.00000E+06") * marker_lines(1.0e6, "comm.2_1000000.0", 202)
    @test clean(ckpt_1e6 * end_1e6, "completed")[1]
    @test clean(ckpt_1e6 * end_1e6 * marker_lines(1.0e6, "comm.1_1000000.0", 204), "completed")[1]
    @test !clean(ckpt_1e6 * end_1e7, "completed")[1]
    @test clean(ckpt_1e6 * end_1e7 * marker_lines(1.0e7, "comm.1_10000000.0", 204), "completed")[1]

    # A record of 0.3.0/0.4.0 (a `completed` flag, no status, no stdout offset) is read
    # from the start of the capture: the END RUN of an earlier segment does not complete
    # a later one that was killed
    two_segments = mktempdir()
    so2 = joinpath(two_segments, "out1000")
    write(
        so2,
        adj("1.00000E+01") *
        end_at("      0.00000000     10.00000000     10.00000000") *
        marker_lines(10.0, "comm.1_10.0", 204) *
        marker_lines(10.0, "comm.1_10.0", 201) *
        adj("1.10000E+01") *
        marker_lines(11.0, "comm.2_11.0", 202) *
        adj("1.20000E+01"),
    )
    last_status = Nbody6Dynamics._last_status
    @test last_status(Dict{String,Any}("index" => 2, "completed" => false), so2) == "killed"
    @test last_status(Dict{String,Any}("index" => 1, "completed" => true), so2) == "completed"
    @test last_status(Dict{String,Any}("index" => 2, "status" => "stopped"), so2) == "stopped"
    # … and one that halted or stopped after it keeps that status
    so3 = joinpath(two_segments, "closed")
    write(so3, read(so2, String) * "\n   CALCULATIONS HALTED * * *\n")
    @test last_status(Dict{String,Any}("index" => 2, "completed" => false), so3) == "halted"
    write(
        so3,
        read(so2, String) *
        "\n         TERMINATION BY MANUAL INTERVENTION\n" *
        marker_lines(12.0, "comm.1_12.0", 203) *
        "\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.0\n",
    )
    @test last_status(Dict{String,Any}("index" => 2, "completed" => false), so3) == "stopped"
    # The same in a capture longer than the 64 KiB that are read, the END RUN inside them
    filler = adj("1.10000E+01")^1200
    long_text =
        filler *
        end_at("      0.00000000     11.00000000     11.00000000") *
        filler[1:20_000] *
        "\n   CALCULATIONS HALTED * * *\n"
    write(so3, long_text)
    @test sizeof(long_text) > 65536 + 30_000
    @test Nbody6Dynamics._after_last_end_run(so3) == last(findlast("END RUN", long_text))
    @test Nbody6Dynamics._after_last_end_run(joinpath(two_segments, "absent")) == 0
    @test last_status(Dict{String,Any}("index" => 2, "completed" => false), so3) == "halted"
    legacy = Nbody6Dynamics._discard_after(
        two_segments,
        so2,
        last(Nbody6Dynamics._dump_markers(so2));
        segment = 2,
        last_status = last_status(Dict{String,Any}("index" => 2, "completed" => false), so2),
    )
    @test !legacy["clean"] && "out1000.tail" in legacy["moved"]
end

@testset "Status of a restart for a shorter span" begin
    span_status = Nbody6Dynamics._span_status
    seg(kind, t0, Δt) = Dict{String,Any}("kind" => kind, "t_start" => t0, "tcrit_extra" => Δt)
    # the span ends before the run's end time, and so does the engine
    @test span_status("completed", seg("restart", 4.0, 3.0), 7.0, 12.0) == "span_end"
    # a span to the run's end time, and an extension beyond it
    @test span_status("completed", seg("restart", 4.0, 8.0), 12.0, 12.0) == "completed"
    @test span_status("completed", seg("restart", 12.0, 3.0), 15.0, 15.0) == "completed"
    # a first segment is never short, also when END RUN came for another reason
    @test span_status("completed", seg("initial", 0.0, 0.0), 12.0, 12.0) == "completed"
    @test span_status("completed", seg("initial", 0.0, 0.0), 5.0, 12.0) == "completed"
    # a span that ends between two adjustments: the engine runs to the later one
    @test span_status("completed", seg("restart", 10.0, 1.5), 12.0, 12.0) == "completed"
    @test span_status("completed", seg("restart", 10.0, 1.5), 11.5, 12.0) == "span_end"
    # no adjustment in the capture: the span decides
    @test span_status("completed", seg("restart", 4.0, 3.0), NaN, 12.0) == "span_end"
    @test span_status("completed", seg("restart", 4.0, 3.0), nothing, 12.0) == "span_end"
    # times compare to 1e-9 of the end time
    @test span_status("completed", seg("restart", 4.0, 8.0 - 1.0e-12), NaN, 12.0) == "completed"
    @test span_status("completed", seg("restart", 4.0, 3.0), 12.0 - 1.0e-12, 12.0) == "completed"
    @test span_status("completed", seg("restart", 4.0, 8.0 - 1.0e-7), NaN, 12.0) == "span_end"
    # The time the engine reached is known to the digits it is printed with. A run with
    # TCRIT = 1489.061 and adjustments every 1/16, restarted from 1480 for 9.03: the engine
    # ends at 1489.0625, behind the run's end. END RUN prints that time with eight
    # decimals; the ADJUST line prints 1.48906E+03, which is below the end time and
    # within its own precision of it
    late = seg("restart", 1480.0, 9.03)
    @test span_status("completed", late, 1489.0625, 1489.061) == "completed"
    @test span_status("completed", late, 1489.06, 1489.061) == "span_end"
    # the precision of an ADJUST line is half a unit of the last of its six digits
    resolution = Nbody6Dynamics._adjust_time_resolution
    @test resolution(1489.06) ≈ 0.005 && resolution(9999.90) ≈ 0.005 && resolution(0.5) ≈ 5.0e-7
    @test resolution(9.99991e7) ≈ 50.0 && resolution(0.0) == 0.0 && resolution(NaN) == 0.0
    @test span_status("completed", late, 1489.06, 1489.061; t_end_tol = resolution(1489.06)) ==
          "completed"
    @test span_status("completed", late, 1485.0, 1489.061; t_end_tol = resolution(1485.0)) ==
          "span_end"
    # an adjustment a tenth before the end of a long run is not its end
    long = seg("restart", 9000.0, 999.9)
    @test span_status("completed", long, 9999.90, 10000.0; t_end_tol = resolution(9999.90)) ==
          "span_end"
    # The engine ends a run at the first adjustment beyond TCRIT − 20 DTMIN. With TCRIT =
    # 1489.06253 off the grid of the adjustments and DTMIN = 1e-4, the adjustment at
    # 1489.0625 is the one an uninterrupted run ends at
    @test span_status("completed", late, 1489.0625, 1489.06253) == "span_end"
    @test span_status("completed", late, 1489.0625, 1489.06253; end_slack = 20 * 1.0e-4) ==
          "completed"
    @test span_status("completed", late, 1489.0, 1489.06253; end_slack = 20 * 1.0e-4) == "span_end"
    slack_dir = mktempdir()
    with_dtmin = joinpath(slack_dir, "a.inp")
    write(
        with_dtmin,
        """
        &INNBODY6
        KSTART=1, TCOMP=100.0, TCRTP0=1.0E5, isernb=40, iserreg=40, iserks=640 /

        &ININPUT
        N=1000, NFIX=1, NCRIT=10, NRAND=10000, NNBOPT=30, NRUN=1, NCOMM=10,
        ETAI=0.02, ETAR=0.02, RS0=0.19, DTADJ=0.0625, DELTAT=1.0, TCRIT=1489.06253,
        QE=1.0E-5, DTMIN=1.0E-04, RMIN=1.0E-03, Level='C' /
        """,
    )
    @test Nbody6Dynamics._end_slack(with_dtmin) ≈ 2.0e-3
    without_dtmin = joinpath(slack_dir, "b.inp")
    write(without_dtmin, replace(read(with_dtmin, String), "DTMIN=1.0E-04, " => ""))
    @test Nbody6Dynamics._end_slack(without_dtmin) == 0.0
    # every other status is kept
    for status in ("stopped", "killed", "failed", "halted", "stalled", "watchdog", "running")
        @test span_status(status, seg("restart", 4.0, 3.0), 7.0, 12.0) == status
    end
    # a record without the two entries, an end time that is not finite, integer entries
    @test span_status("completed", Dict{String,Any}("kind" => "restart"), 7.0, 12.0) == "completed"
    @test span_status("completed", seg("restart", 4.0, 3.0), 7.0, NaN) == "completed"
    @test span_status("completed", seg("restart", 4, 3), 7, 12.0) == "span_end"
    # a job chain goes on behind such a segment
    @test !("span_end" in Nbody6Dynamics._FINAL_STATUSES)
    # The record and the end time are read from the run directory. A run whose input the
    # package does not read (a comment inside &ININPUT) cannot be restarted by it: the
    # status stays as the capture shows it, and nothing is raised
    run_dir = mktempdir()
    mkpath(joinpath(run_dir, "output"))
    record(input) = write(
        joinpath(run_dir, "RUN_INFO.toml"),
        """
        [run]
        input_file = "$input"

        [[segments]]
        index = 1
        kind = "initial"

        [[segments]]
        index = 2
        kind = "restart"
        t_start = 4.0
        tcrit_extra = 3.0
        """,
    )
    head = "&INNBODY6\nKSTART=1,TCOMP=1E+08,TCRTP0=3600 /\n\n"
    write(
        joinpath(run_dir, "output", "plain.inp"),
        head * "&ININPUT\nN=100,NNBOPT=10,TCRIT=12.0 /\n",
    )
    write(
        joinpath(run_dir, "output", "noted.inp"),
        head * "&ININPUT\nN=100, ! bodies\nNNBOPT=10,TCRIT=12.0 /\n",
    )
    out = joinpath(run_dir, "output", "out1000")
    adjust(t) = " ADJUST:  TIME    " * t * "  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00\n"
    end_run(t) =
        "\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000" *
        lpad(t, 16) *
        lpad(t, 16) *
        "  CPUTOT =    0.0\n"
    # the time the engine reached: END RUN with eight decimals, else the last ADJUST line
    write(out, adjust("6.00000E+00") * adjust("7.00000E+00") * end_run("7.00000000"))
    @test Nbody6Dynamics._segment_reached(out) == (time = 7.0, tol = 1.0e-8)
    record("plain.inp")
    @test span_status("completed", run_dir, 2, out) == "span_end"
    @test span_status("completed", run_dir, 1, out) == "completed"
    @test span_status("completed", run_dir, 3, out) == "completed"
    @test span_status("stopped", run_dir, 2, out) == "stopped"
    record("noted.inp")
    @test span_status("completed", run_dir, 2, out) == "completed"
    record("absent.inp")
    @test span_status("completed", run_dir, 2, out) == "completed"
    @test span_status("completed", mktempdir(), 2, out) == "completed"
    record("plain.inp")
    # the span ends at 7; the engine ran to the run's end all the same
    write(out, adjust("1.20000E+01") * end_run("12.00000000"))
    @test span_status("completed", run_dir, 2, out) == "completed"
    # without an END RUN line the ADJUST line stands in, at its own precision
    write(out, adjust("7.00000E+00"))
    reached = Nbody6Dynamics._segment_reached(out)
    @test reached.time == 7.0 && reached.tol ≈ 5.0e-6
    @test span_status("completed", run_dir, 2, out) == "span_end"
    @test isnan(Nbody6Dynamics._segment_reached(joinpath(run_dir, "absent")).time)
    # an end deferred past the last adjustment (a subsystem active at the end time, fork v2026.07.33
    # on): the END RUN of the first block without one, after the ADJUST line of the end time
    deferred = "\n         END RUN DEFERRED   TTOT =  4.00000000E+00  NSUB =  1\n"
    write(out, adjust("4.00000E+00") * deferred * end_run("4.00036621"))
    @test Nbody6Dynamics._segment_reached(out) == (time = 4.00036621, tol = 1.0e-8)
    # behind an offset the earlier part of the capture does not count: the END RUN of an
    # earlier segment at the run's end, then this segment with its ADJUST line alone
    write(out, end_run("12.00000000") * adjust("7.00000E+00"))
    @test span_status("completed", run_dir, 2, out) == "completed"
    offset = ncodeunits(end_run("12.00000000"))
    @test span_status("completed", run_dir, 2, out; offset = offset) == "span_end"
    # The slack of the engine's end test, read in the run directory: TCRIT = 12.0005 lies off
    # the grid of the adjustments and DTMIN = 1e-4, so an END RUN at 12 is the end of the run.
    # The engine prints its own DTMIN with each adjustment, and changes it during a run when
    # KZ(16) is set: that value decides, here 1e-6, with which the same END RUN is short
    slack_inp = joinpath(run_dir, "output", "slack.inp")
    write(slack_inp, head * "&ININPUT\nN=100,NNBOPT=10,TCRIT=12.0005,DTMIN=1.0E-04 /\n")
    record("slack.inp")
    write(out, adjust("1.20000E+01") * end_run("12.00000000"))
    @test Nbody6Dynamics._end_slack(slack_inp, out) ≈ 2.0e-3
    @test span_status("completed", run_dir, 2, out) == "completed"
    dtmin_line(v) = "  RMIN = 3.6E-02  DTMIN = " * v * " RHOM = 1.1E+02 RSCALE = 8.7E-01\n"
    write(out, adjust("1.20000E+01") * dtmin_line("1.0E-06") * end_run("12.00000000"))
    @test Nbody6Dynamics._capture_dtmin(out) == 1.0e-6
    @test Nbody6Dynamics._end_slack(slack_inp, out) ≈ 2.0e-5
    @test span_status("completed", run_dir, 2, out) == "span_end"
    # The line prints two digits. Where they are those of the input's DTMIN the engine has not
    # changed it, and the input's value is the exact one: 1.24e-4 printed as 1.2E-04
    rounded_inp = joinpath(run_dir, "output", "rounded.inp")
    write(rounded_inp, head * "&ININPUT\nN=100,NNBOPT=10,TCRIT=12.00245,DTMIN=1.24E-04 /\n")
    write(out, adjust("1.20000E+01") * dtmin_line("1.2E-04") * end_run("12.00000000"))
    @test Nbody6Dynamics._end_slack(rounded_inp, out) ≈ 20 * 1.24e-4
    write(out, adjust("1.20000E+01") * dtmin_line("1.3E-04") * end_run("12.00000000"))
    @test Nbody6Dynamics._end_slack(rounded_inp, out) ≈ 20 * 1.3e-4
    # at a print of 1.0×10^k the values that round to it start half a unit of the last digit
    # below: 9.6e-5 prints as 9.6E-05, so a print of 1.0E-04 is another value
    write(rounded_inp, head * "&ININPUT\nN=100,NNBOPT=10,TCRIT=12.00245,DTMIN=9.6E-05 /\n")
    write(out, adjust("1.20000E+01") * dtmin_line("1.0E-04") * end_run("12.00000000"))
    @test Nbody6Dynamics._end_slack(rounded_inp, out) ≈ 20 * 1.0e-4
    write(out, adjust("1.20000E+01") * dtmin_line("9.6E-05") * end_run("12.00000000"))
    @test Nbody6Dynamics._end_slack(rounded_inp, out) ≈ 20 * 9.6e-5
    write(out, adjust("1.20000E+01") * dtmin_line("1.8E-03") * end_run("12.00000000"))
    @test span_status("completed", run_dir, 2, out) == "completed"
    @test isnan(Nbody6Dynamics._capture_dtmin(joinpath(run_dir, "absent")))
    record("plain.inp")
end

@testset "resume_run" begin
    fake_engine = raw"""
    #!/bin/bash
    # Stand-in for the engine in resume tests. Integer time, one step per 0.1 s.
    # Fresh start: t = 0 … TCRIT. Restart (KSTART=2 in the input): t0 from the
    # payload of comm.1, end = t0 + TCRIT. Per step: an ADJUST line, a record in
    # lagr.7, a snapshot conf.3_<t>, and with FAKE_CHECKPOINT a dump comm.2_<t>.0
    # with its three stdout lines, and from t = 1 on a collision in coll.13. STOP is
    # honoured with a dump comm.1_<t>.0; END RUN is followed by a dump
    # comm.1_<end>.0, as with KZ(1) = 1.
    input=$(cat)
    # FAKE_CLAIM_SEEN: note in that file the launch claims that lie beside the run directory
    [ -n "$FAKE_CLAIM_SEEN" ] && ls ../.. | grep '\.claim$' > "$FAKE_CLAIM_SEEN"
    tcrit=$(printf '%s' "$input" | grep -o 'TCRIT=[0-9.]*' | head -n 1 | cut -d= -f2)
    tcrit=${tcrit%.*}
    dump() {  # dump <file> <t>: two Fortran records, the first holding the time
        printf '\x04\x00\x00\x00%4d\x04\x00\x00\x00\x04\x00\x00\x00abcd\x04\x00\x00\x00' "$2" > "$1"
    }
    if printf '%s' "$input" | grep -q 'KSTART=2'; then
        t0=$(dd if=comm.1 bs=1 skip=4 count=4 2>/dev/null | tr -d ' ')
        dump "comm.1_$t0.0" "$t0"
        printf '  MYDUMP    %d.0000000000000000      %d.0                         201 comm.1_%d.0                \n' "$t0" "$t0" "$t0"
        printf '  W MYDUMP J,II,NPARTMP=         201\n  NA-NS=          85\n'
        t=$((t0 + 1))
        end=$((t0 + tcrit))
    else
        printf '## header\nTIME a\n' > lagr.7
        t=0
        end=$tcrit
    fi
    collision() {  # collision <t> <name>: one list-directed record of coll.13
        printf '%s %d %d 1 1 1 1.0 1.0 2.0 0.0 1.0 1.0 0.0 0.0 0.0 0.0\n' "$1" "$2" "$(($2 + 1))" >> coll.13
    }
    while [ "$t" -le "$end" ]; do
        printf ' ADJUST:  TIME    %d.00000E+00  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00 DELTA   0.000E+00 DETOT   0.000E+00 E  -2.500E-01 EKIN   2.500E-01 POT   5.000E-01 ETIDE   0.000E+00 ETOT  -2.500E-01\n' "$t"
        printf '%d.0 1\n' "$t" >> lagr.7
        [ "$t" -ge 1 ] && collision "$t.0" $((2 * t))
        : > "conf.3_$t"
        if [ -n "$FAKE_CHECKPOINT" ]; then
            dump "comm.2_$t.0" "$t"
            printf '  MYDUMP    %d.0000000000000000      %d.0                         202 comm.2_%d.0                \n' "$t" "$t" "$t"
            printf '  W MYDUMP J,II,NPARTMP=         202\n  NA-NS=          85\n'
        fi
        # like the engine: the end time is tested in the adjustment, before a
        # stop request is looked at
        [ "$t" -eq "$end" ] && break
        if [ -f STOP ]; then
            printf '\n         TERMINATION BY MANUAL INTERVENTION\n'
            dump "comm.1_$t.0" "$t"
            printf '  MYDUMP    %d.0000000000000000      %d.0                         203 comm.1_%d.0                \n' "$t" "$t" "$t"
            printf '  W MYDUMP J,II,NPARTMP=         203\n  NA-NS=          85\n'
            printf '\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.00000000E+00  TCOMP =  0.0\n'
            exit 0
        fi
        if [ -n "$FAKE_DIE_AT" ] && [ "$t" -eq "$FAKE_DIE_AT" ] && [ ! -f died ]; then
            : > died
            printf ' EVENT after the dump at T= %d\n' "$t"
            printf ' ADJUST:  TIME    %d.50000E+00  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00 DELTA   0.000E+00 DETOT   0.000E+00 E  -2.500E-01 EKIN   2.500E-01 POT   5.000E-01 ETIDE   0.000E+00 ETOT  -2.500E-01\n' "$t"
            printf '%d.5 1\n' "$t" >> lagr.7
            collision "$t.5" 90
            : > "conf.3_$t.5"
            kill -KILL $$
        fi
        if [ -n "$FAKE_STALL_AT" ] && [ "$t" -eq "$FAKE_STALL_AT" ]; then
            # block time stalled: no output until a stop request arrives
            while [ ! -f STOP ]; do sleep 0.1; done
            printf '\n         TERMINATION BY MANUAL INTERVENTION\n'
            dump "comm.1_$t.0" "$t"
            printf '  MYDUMP    %d.0000000000000000      %d.0                         203 comm.1_%d.0                \n' "$t" "$t" "$t"
            printf '  W MYDUMP J,II,NPARTMP=         203\n  NA-NS=          85\n'
            printf '\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.00000000E+00  TCOMP =  0.0\n'
            exit 0
        fi
        sleep 0.1
        t=$((t + 1))
    done
    if [ -n "$FAKE_DEFER" ]; then
        # an end deferred past the last adjustment (a subsystem active at the end time):
        # END RUN at the first block without one, a quarter of a time unit later
        printf '\n         END RUN DEFERRED   TTOT =  %d.00000000E+00  NSUB =  1\n' "$end"
        printf '\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000      %d.25000000      %d.25000000  CPUTOT =    0.0  ERRTOT = 0.00000D+00  DETOT = 0.00000D+00\n' "$end" "$end"
    else
        printf '\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000      %d.00000000      %d.00000000  CPUTOT =    0.0  ERRTOT = 0.00000D+00  DETOT = 0.00000D+00\n' "$end" "$end"
    fi
    dump "comm.1_$end.0" "$end"
    printf '  MYDUMP    %d.0000000000000000      %d.0                         204 comm.1_%d.0                \n' "$end" "$end" "$end"
    printf '  W MYDUMP J,II,NPARTMP=         204\n  NA-NS=          85\n'
    # FAKE_LINGER: stay alive behind END RUN, as an engine that writes its last dump
    [ -n "$FAKE_LINGER" ] && sleep "$FAKE_LINGER"
    exit 0
    """
    base = mktempdir()
    engine_path = joinpath(base, "engine", "build", "nbody6++")
    mkpath(dirname(engine_path))
    # `#!/bin/bash` at column 1, whether or not the literal was dedented.
    write(engine_path, replace(fake_engine, r"^ {4}"m => ""))
    chmod(engine_path, 0o755)
    write(
        joinpath(base, "in.inp"),
        """
        &INNBODY6
        KSTART=1,TCOMP=1E+08,TCRTP0=3600 /

        &ININPUT
        N=100,NFIX=1,NCRIT=10,NRAND=1,NNBOPT=10,NRUN=1,NCOMM=1,
        DTADJ=1,DELTAT=1,TCRIT=12.0,QE=1.0E-02
        Level='C' /
        """,
    )
    cfg_path = joinpath(base, "c.toml")
    function cfg(; wall_budget = 0.0, stop_margin = 120.0, stall_timeout = 0.0)
        write(
            cfg_path,
            """
            [install]
            enabled = false
            install_dir = "engine"

            [build]
            enable_mpi = false
            enable_gpu = false
            enable_hdf5 = false

            [simulation]
            input_file = "in.inp"
            runs_dir = "runs"
            binary_name = "nbody6++"
            omp_threads = 1
            monitor = false
            telemetry_interval = 0.0
            startup_timeout = 0.0
            exit_grace = 0.0
            wall_budget = $(Float64(wall_budget))
            stop_margin = $(Float64(stop_margin))
            stall_timeout = $(Float64(stall_timeout))

            [postprocess]
            enabled = false

            [visualization]
            enabled = false
            """,
        )
        return load_config(cfg_path)
    end
    info(run_dir) = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
    adjust_times(path) = [
        parse(Float64, match(r"TIME\s+([0-9.E+-]+)", l).captures[1]) for
        l in eachline(path) if startswith(lstrip(l), "ADJUST:")
    ]
    function lagr_times(path)
        times = Float64[]
        for l in eachline(path)
            tokens = split(l)
            isempty(tokens) && continue
            t = tryparse(Float64, first(tokens))
            t === nothing || push!(times, t)
        end
        return times
    end
    # Last segment of a copied run marked with `status`, and with this host
    # and `pid` when given; `run.status` follows.
    function mark_last!(run_dir; status, pid = nothing, fields...)
        path = joinpath(run_dir, "RUN_INFO.toml")
        d = Nbody6Dynamics.TOML.parsefile(path)
        seg = d["segments"][end]
        seg["status"] = status
        if pid !== nothing
            seg["host"] = gethostname()
            seg["pid"] = pid
        end
        for (key, value) in fields
            seg[String(key)] = value
        end
        d["run"]["status"] = status
        Nbody6Dynamics._atomic_write_toml(path, d)
        return seg
    end

    function refuse_cost!(run_dir)
        path = joinpath(run_dir, "config.toml")
        d = Nbody6Dynamics.TOML.parsefile(path)
        d["cost"] = merge(
            get(d, "cost", Dict{String,Any}()),
            Dict{String,Any}("enabled" => true, "budget_hours" => 1.0e-9, "on_exceed" => "refuse"),
        )
        open(io -> Nbody6Dynamics.TOML.print(io, d), path, "w")
        return run_dir
    end

    # 1. No segment record
    @test_throws ArgumentError resume_run(mktempdir())

    # 2. Chain of segments stopped at the wall budget. The stop request comes 0.2 s
    # after the launch (polled every 0.2 s): a segment covers a few 0.1 s steps, so
    # the 13 steps need at least two resumes with steps to spare. With 0.4 s the
    # first resume could finish the run inside its window.
    chain = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_simulation(cfg(; wall_budget = 0.9, stop_margin = 0.7); base_dir = base, run_id = "chain")
    end
    @test info(chain)["segments"][end]["status"] == "stopped"
    n_resumes = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        n = 0
        while n < 12 && info(chain)["run"]["status"] != "completed"
            resume_run(chain)
            n += 1
        end
        n
    end
    out = joinpath(chain, "output")
    @test info(chain)["run"]["status"] == "completed"
    @test n_resumes ≥ 2
    @test adjust_times(joinpath(out, "out1000")) == collect(0.0:12.0)   # every time once, in order
    @test lagr_times(joinpath(out, "lagr.7")) == collect(0.0:12.0)
    segs = info(chain)["segments"]
    for k in 2:length(segs)
        @test segs[k]["kind"] == "restart"
        @test segs[k]["t_start"] == segs[k - 1]["t_end"]
        @test !haskey(segs[k], "discarded")
        @test segs[k]["rerun"] == false          # each continues on its predecessor's stop dump
        @test segs[k]["record_offsets"]["coal.24"] == 0
    end
    coll_times(dir) =
        [r.time_nb for r in Nbody6Dynamics._collision_logs!(Dict{Symbol,Any}(), dir).collisions]
    @test coll_times(out) == collect(1.0:12.0)
    @test !isfile(joinpath(out, "comm.1"))
    @test !isdir(joinpath(out, "discarded"))
    @test isfile(joinpath(out, "comm.1_12.0"))
    n_segments = length(segs)
    @test resume_run(chain) == abspath(chain)
    @test length(info(chain)["segments"]) == n_segments

    # A fresh start records empty event files, whatever the output directory held: the
    # engine deletes them then
    left_over = joinpath(base, "runs", "left_over", "output")
    mkpath(left_over)
    write(joinpath(left_over, "coll.13"), "left by an earlier attempt\n")
    fresh = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_simulation(cfg(); base_dir = base, run_id = "left_over")
    end
    @test info(fresh)["segments"][1]["record_offsets"] ==
          Dict("coll.13" => 0, "coal.24" => 0, "gwhand.47" => 0)

    # 3. Killed segment of a checkpointed run
    killed = withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => "5") do
        run_simulation(cfg(); base_dir = base, run_id = "kill")
    end
    kout = joinpath(killed, "output")
    kseg = info(killed)["segments"][end]
    @test kseg["status"] == "killed"
    @test kseg["exit_status"] == -9
    @test adjust_times(joinpath(kout, "out1000"))[(end - 1):end] == [5.0, 5.5]
    @test lagr_times(joinpath(kout, "lagr.7"))[(end - 1):end] == [5.0, 5.5]
    @test isfile(joinpath(kout, "conf.3_5.5"))
    # A resume that the cost budget refuses moves nothing aside
    kill_refused = refuse_cost!(cp(killed, joinpath(base, "runs", "kill_refused")))
    refused_record = read(joinpath(kill_refused, "RUN_INFO.toml"), String)
    refused_files = sort(readdir(joinpath(kill_refused, "output")))
    @test_throws r"cost\.budget_hours" resume_run(kill_refused)
    @test read(joinpath(kill_refused, "RUN_INFO.toml"), String) == refused_record
    @test sort(readdir(joinpath(kill_refused, "output"))) == refused_files
    @test filesize(joinpath(kill_refused, "output", "out1000")) ==
          filesize(joinpath(kout, "out1000"))
    # A record left running stays as it is through a refused resume: one whose engine
    # has ended on this host is refused by the budget, one of another host because its
    # engine cannot be looked up from here. Nothing is written, and nothing is warned
    for (fields, reason) in (
        ((pid = 0,), r"cost\.budget_hours"),
        (
            (host = "another-node", pid = 1, slurm_job_id = "4242"),
            r"resume: segment 1 of kill_refused is recorded as running on another-node \(Slurm job 4242\), which cannot be checked from .* confirm_segment_ended\(",
        ),
    )
        mark_last!(kill_refused; status = "running", fields...)
        open_record = read(joinpath(kill_refused, "RUN_INFO.toml"), String)
        @test_logs min_level = Base.CoreLogging.Warn @test_throws reason resume_run(kill_refused)
        @test read(joinpath(kill_refused, "RUN_INFO.toml"), String) == open_record
        @test sort(readdir(joinpath(kill_refused, "output"))) == refused_files
    end
    # A recoil that the engine of the run cannot honour is refused before anything is written:
    # the binary of the run (the stand-in here) does not hold the record line of the corrected
    # routine. Record, output directory and binary stay as they are, for a resume and a restart
    kill_recoil = cp(killed, joinpath(base, "runs", "kill_recoil"))
    recoil_input = joinpath(kill_recoil, "output", info(kill_recoil)["run"]["input_file"])
    write(
        recoil_input,
        read(recoil_input, String) * "\n&INSSE /\n\n&INBSE kicktype=1 /\n\n&INCOLL /\n",
    )
    recoil_record = read(joinpath(kill_recoil, "RUN_INFO.toml"), String)
    recoil_files = sort(readdir(joinpath(kill_recoil, "output")))
    recoil_binary = read(joinpath(kill_recoil, "output", "nbody6++"))
    @test_throws r"does not hold the record line" resume_run(kill_recoil)
    @test_throws r"does not hold the record line" restart_simulation(kill_recoil; tcrit_extra = 1.0)
    # with the backend build in place of the run's copy, that build is tested before it is copied
    @test_throws r"does not hold the record line" restart_simulation(
        kill_recoil;
        tcrit_extra = 1.0,
        engine = :backend,
    )
    @test read(joinpath(kill_recoil, "RUN_INFO.toml"), String) == recoil_record
    @test sort(readdir(joinpath(kill_recoil, "output"))) == recoil_files
    @test read(joinpath(kill_recoil, "output", "nbody6++")) == recoil_binary
    # The first launch tests the binary it has copied into the run; an engine that holds the
    # line (here in a comment of the stand-in) is launched with the recoil
    plain_input = read(joinpath(base, "in.inp"), String)
    plain_engine = read(engine_path, String)
    write(
        joinpath(base, "in.inp"),
        plain_input * "\n&INSSE /\n\n&INBSE kicktype=1 /\n\n&INCOLL /\n",
    )
    @test_throws r"does not hold the record line" run_simulation(
        cfg();
        base_dir = base,
        run_id = "recoil_refused",
    )
    @test !isfile(joinpath(base, "runs", "recoil_refused", "output", "out1000"))
    write(engine_path, plain_engine * "# GW remnant:\n")
    recoil_run = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_simulation(cfg(); base_dir = base, run_id = "recoil_launched")
    end
    @test info(recoil_run)["run"]["status"] == "completed"
    write(engine_path, plain_engine)
    write(joinpath(base, "in.inp"), plain_input)
    # An exception between the start of the engine and the wait on it stops the engine. Here
    # the record cannot be written (a directory in the place of its scratch file): no engine is
    # left, no pid file, no record, nothing registered for the exit hook
    engines_of(dir) = read(ignorestatus(`pgrep -f $(joinpath(dir, "output"))`), String)
    blocked = joinpath(base, "runs", "blocked_record")
    mkpath(joinpath(blocked, "RUN_INFO.toml.tmp"))
    @test_logs (:warn, r"the engine was terminated before the driver waited on it") match_mode =
        :any @test_throws Exception run_simulation(
        cfg();
        base_dir = base,
        run_id = "blocked_record",
    )
    @test isempty(Nbody6Dynamics._ACTIVE_ENGINES[])
    @test !isfile(joinpath(blocked, "output", "engine.pid"))
    @test !isfile(joinpath(blocked, "RUN_INFO.toml"))
    @test isempty(engines_of(blocked))
    # One raised after the record was opened closes it: the telemetry sampler cannot open its
    # file (a directory in its place)
    sampled = joinpath(base, "runs", "blocked_sampler")
    mkpath(joinpath(sampled, "telemetry.csv"))
    cfg()
    write(
        cfg_path,
        replace(read(cfg_path, String), "telemetry_interval = 0.0" => "telemetry_interval = 0.2"),
    )
    @test_logs (:warn, r"the engine was terminated before the driver waited on it") match_mode =
        :any @test_throws Exception run_simulation(
        load_config(cfg_path);
        base_dir = base,
        run_id = "blocked_sampler",
    )
    sampled_segment = only(info(sampled)["segments"])
    @test sampled_segment["stop_requested"] == "exception"
    @test sampled_segment["status"] != "running"
    @test isempty(Nbody6Dynamics._ACTIVE_ENGINES[])
    @test isempty(engines_of(sampled))
    # The cost estimate is made from what the engine reads, for the original input as
    # for the restart input of the preflight: a note before the first group that names
    # N does not let a resume pass the budget, move output aside and be refused at the
    # launch
    kill_headed = cp(killed, joinpath(base, "runs", "kill_headed"))
    headed_config = joinpath(kill_headed, "config.toml")
    headed_input = joinpath(kill_headed, "output", info(kill_headed)["run"]["input_file"])
    headed_cfg = Nbody6Dynamics.load_config(headed_config)
    as_written = Nbody6Dynamics.estimate_cost(headed_cfg, headed_input; span_nb = 7.0).wall_s
    write(headed_input, "Run note: N=10 NNBOPT=5\n" * read(headed_input, String))
    as_noted = Nbody6Dynamics.estimate_cost(headed_cfg, headed_input; span_nb = 7.0).wall_s
    @test as_noted == as_written
    headed_toml = Nbody6Dynamics.TOML.parsefile(headed_config)
    headed_toml["cost"] = merge(
        get(headed_toml, "cost", Dict{String,Any}()),
        Dict{String,Any}(
            "enabled" => true,
            "budget_hours" => 0.5 * as_written / 3600,
            "on_exceed" => "refuse",
        ),
    )
    open(io -> Nbody6Dynamics.TOML.print(io, headed_toml), headed_config, "w")
    headed_record = read(joinpath(kill_headed, "RUN_INFO.toml"), String)
    @test_throws r"cost\.budget_hours" resume_run(kill_headed)
    @test read(joinpath(kill_headed, "RUN_INFO.toml"), String) == headed_record
    @test !isdir(joinpath(kill_headed, "output", "discarded"))
    @test !isfile(joinpath(kill_headed, "output", "restart.inp"))
    # The record of another host with nothing else to refuse the resume: refused all
    # the same, and nothing is launched or moved. Once the caller has stated that the
    # engine ended, the record is closed as the capture shows it and the run continues
    kill_remote = cp(killed, joinpath(base, "runs", "kill_remote"))
    mark_last!(
        kill_remote;
        status = "running",
        host = "another-node",
        pid = 1,
        slurm_job_id = "4242",
    )
    remote_record = read(joinpath(kill_remote, "RUN_INFO.toml"), String)
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => "5") do
        @test_throws r"recorded as running on another-node \(Slurm job 4242\)" resume_run(
            kill_remote,
        )
        @test_throws r"restart: segment 1 of kill_remote is recorded as running on another-node" restart_simulation(
            kill_remote;
            tcrit_extra = 1.0,
        )
    end
    @test read(joinpath(kill_remote, "RUN_INFO.toml"), String) == remote_record
    @test !isdir(joinpath(kill_remote, "output", "discarded"))
    @test confirm_segment_ended(kill_remote) == "killed"
    confirmed = info(kill_remote)["segments"][1]
    @test confirmed["status"] == "killed" && confirmed["reconciled"] == true
    @test endswith(confirmed["end_confirmed"], " on $(gethostname())")
    @test confirmed["host"] == "another-node" && confirmed["slurm_job_id"] == "4242"
    # a second statement finds the record closed and writes nothing
    confirmed_record = read(joinpath(kill_remote, "RUN_INFO.toml"), String)
    @test confirm_segment_ended(kill_remote) == "killed"
    @test read(joinpath(kill_remote, "RUN_INFO.toml"), String) == confirmed_record
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => "5") do
        resume_run(kill_remote)
    end
    remote_segments = info(kill_remote)["segments"]
    @test remote_segments[1]["status"] == "killed" && remote_segments[1]["reconciled"] == true
    @test length(remote_segments) == 2 && remote_segments[2]["dump"] == "comm.2_5.0"
    @test info(kill_remote)["run"]["status"] == "completed"
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => "5") do
        resume_run(killed)
    end
    kinfo = info(killed)
    @test kinfo["run"]["status"] == "completed"
    @test adjust_times(joinpath(kout, "out1000")) == collect(0.0:12.0)
    @test lagr_times(joinpath(kout, "lagr.7")) == collect(0.0:12.0)
    @test !isfile(joinpath(kout, "conf.3_5.5"))
    kseg2 = kinfo["segments"][2]
    @test kseg2["t_start"] == 5.0
    @test kseg2["dump"] == "comm.2_5.0"
    @test kseg2["discarded"]["moved"] == sort(["out1000.tail", "lagr.7.tail", "conf.3_5.5"])
    @test kseg2["discarded"]["dir"] == joinpath("discarded", "segment_1")
    # The restart repeats (5, 5.5]; coll.13 holds the killed segment's record at 5.5,
    # followed by the restart's own from 6 on: removed by its segment, not by the time
    # stamps, which do not fall back
    @test kseg2["rerun"] == true
    coll = read(joinpath(kout, "coll.13"), String)
    @test startswith(coll[(kseg2["record_offsets"]["coll.13"] + 1):end], "6.0 ")
    @test occursin("\n5.5 90 91 ", coll)
    @test coll_times(kout) == collect(1.0:12.0)
    disc = joinpath(kout, "discarded", "segment_1")
    stdout_tail = read(joinpath(disc, "out1000.tail"), String)
    @test occursin("EVENT after the dump", stdout_tail)
    @test occursin("5.50000E+00", stdout_tail)
    @test read(joinpath(disc, "lagr.7.tail"), String) == "5.5 1\n"
    @test !isfile(joinpath(kout, "comm.1"))

    # 4. A record left running by a driver that died
    stale = joinpath(base, "runs", "stale")
    cp(chain, stale; force = true)
    mark_last!(stale; status = "running", pid = 0)
    @test resume_run(stale) == abspath(stale)
    stale_segs = info(stale)["segments"]
    @test stale_segs[end]["status"] == "completed"
    @test stale_segs[end]["reconciled"] == true
    @test length(stale_segs) == n_segments
    # restart_simulation closes such a record too before it judges the join: the run
    # ended on its END RUN dump, so the continuation repeats nothing
    stale_restart = joinpath(base, "runs", "stale_restart")
    cp(chain, stale_restart; force = true)
    mark_last!(stale_restart; status = "running", pid = 0)
    withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        restart_simulation(stale_restart; tcrit_extra = 1.0)
    end
    restart_segs = info(stale_restart)["segments"]
    @test length(restart_segs) == n_segments + 1
    @test restart_segs[end - 1]["status"] == "completed"
    @test restart_segs[end - 1]["reconciled"] == true
    @test restart_segs[end]["rerun"] == false
    @test restart_segs[end]["dump"] == "comm.1_12.0"
    @test !haskey(restart_segs[end], "discarded")
    @test !isdir(joinpath(stale_restart, "output", "discarded"))
    # An argument that cannot start the engine is refused before the record is closed or
    # anything is moved, also for a restart from an older dump
    untouched = joinpath(base, "runs", "untouched")
    cp(chain, untouched; force = true)
    mark_last!(untouched; status = "running", pid = 0)
    record_before = read(joinpath(untouched, "RUN_INFO.toml"), String)
    files_before = sort(readdir(joinpath(untouched, "output")))
    older = info(untouched)["segments"][1]["stop_dump"]
    @test isfile(joinpath(untouched, "output", older)) && older != "comm.1_12.0"
    @test_throws ArgumentError restart_simulation(untouched; tcrit_extra = -1.0, dump = older)
    @test_throws ArgumentError restart_simulation(
        untouched;
        tcrit_extra = 1.0,
        dump = older,
        kz = Dict(99 => 1),
    )
    @test_throws r"dump not found" restart_simulation(
        untouched;
        tcrit_extra = 1.0,
        dump = "comm.2_99.0",
    )
    refuse_cost!(untouched)
    @test_throws r"cost\.budget_hours" restart_simulation(
        untouched;
        tcrit_extra = 1.0,
        dump = older,
    )
    @test read(joinpath(untouched, "RUN_INFO.toml"), String) == record_before
    @test sort(readdir(joinpath(untouched, "output"))) == files_before

    # 4b. A stop whose record was left open is closed with its stop dump and that dump's
    # time, as the driver that witnessed the stop recorded them
    stopped_run = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_simulation(
            cfg(; wall_budget = 0.9, stop_margin = 0.7);
            base_dir = base,
            run_id = "stopped_once",
        )
    end
    witnessed = info(stopped_run)["segments"][end]
    @test witnessed["status"] == "stopped" && !isempty(witnessed["stop_dump"])
    mark_last!(stopped_run; status = "running", pid = 0, stop_dump = "", t_end = -1.0)
    @test Nbody6Dynamics._settle_last_segment(
        stopped_run,
        joinpath(stopped_run, "output"),
        joinpath(stopped_run, "output", "out1000"),
        info(stopped_run)["segments"][end];
        caller = "test",
    ) == "stopped"
    closed = info(stopped_run)["segments"][end]
    @test closed["reconciled"] == true
    @test closed["stop_dump"] == witnessed["stop_dump"]
    @test closed["t_end"] == witnessed["t_end"]

    # 4b'. A deferred end: the driver records the time of the END RUN line, past the last
    # ADJUST line, and so does the reconciliation of a record left open
    deferred_run =
        withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing, "FAKE_DEFER" => "1") do
            run_simulation(cfg(); base_dir = base, run_id = "deferred_end")
        end
    witnessed_end = info(deferred_run)["segments"][end]
    @test witnessed_end["status"] == "completed" && witnessed_end["t_end"] == 12.25
    mark_last!(deferred_run; status = "running", pid = 0, stop_dump = "", t_end = -1.0)
    @test Nbody6Dynamics._settle_last_segment(
        deferred_run,
        joinpath(deferred_run, "output"),
        joinpath(deferred_run, "output", "out1000"),
        info(deferred_run)["segments"][end];
        caller = "test",
    ) == "completed"
    @test info(deferred_run)["segments"][end]["t_end"] == 12.25
    # A restart of a run whose input sets KZ(2) ≥ 2 is refused before anything is written,
    # and named with the override that continues it
    deferred_inp = joinpath(deferred_run, "output", info(deferred_run)["run"]["input_file"])
    write(
        deferred_inp,
        replace(
            read(deferred_inp, String),
            "DTADJ=1," => "KZ(1:10)=1 2 2 0 0 0 3 0 0 0,\nDTADJ=1,",
        ),
    )
    @test Nbody6Dynamics._input_kz(deferred_inp, 2) == 2
    deferred_record = read(joinpath(deferred_run, "RUN_INFO.toml"), String)
    @test_throws r"sets KZ\(2\) = 2.*kz = Dict\(2 => 1\)" restart_simulation(
        deferred_run;
        tcrit_extra = 1.0,
    )
    @test read(joinpath(deferred_run, "RUN_INFO.toml"), String) == deferred_record

    # 4c. resume_run reads the end of such a record without writing it. With the output
    # directory away at the call the refusal leaves the record open; the next call
    # closes it as the capture shows it and joins at the stop dump
    away = cp(stopped_run, joinpath(base, "runs", "stopped_away"))
    mark_last!(away; status = "running", pid = 0, stop_dump = "", t_end = -1.0)
    away_record = read(joinpath(away, "RUN_INFO.toml"), String)
    mv(joinpath(away, "output"), joinpath(away, "output.away"))
    @test_throws r"original input" resume_run(away)
    @test read(joinpath(away, "RUN_INFO.toml"), String) == away_record
    mv(joinpath(away, "output.away"), joinpath(away, "output"))
    n_away = length(info(away)["segments"])
    withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        resume_run(away)
    end
    away_segments = info(away)["segments"]
    @test length(away_segments) == n_away + 1
    @test away_segments[n_away]["status"] == "stopped"
    @test away_segments[n_away]["reconciled"] == true
    @test away_segments[n_away]["stop_dump"] == witnessed["stop_dump"]
    @test away_segments[end]["rerun"] == false
    @test !isdir(joinpath(away, "output", "discarded"))

    # 5. A live segment is refused
    live = joinpath(base, "runs", "live")
    cp(chain, live; force = true)
    live_out = joinpath(live, "output")
    p = run(Cmd(`sleep 30`; dir = live_out); wait = false)
    # A process with the output directory on its command line, as the engine
    # copy launched from there has: a path that exists in it. (Not `exec -a <path>
    # sleep`: where sleep is an applet of a multi-call binary, that name selects no
    # applet.) A second one is started through a symbolic link to the run directory.
    engine_copy = joinpath(live_out, "engine")
    ispath(engine_copy) || touch(engine_copy)
    alias = joinpath(mktempdir(), "alias")
    symlink(live, alias)
    sleeper(path) = run(`$(Base.julia_cmd()) --startup-file=no -e "sleep(30)" $path`; wait = false)
    q = sleeper(engine_copy)
    through_link = sleeper(joinpath(alias, "output", "engine"))
    try
        seg = mark_last!(live; status = "running", pid = Int(getpid(p)))
        @test Nbody6Dynamics._segment_liveness(seg, live_out) === :ended
        seg = mark_last!(live; status = "running", pid = Int(getpid(q)))
        @test Nbody6Dynamics._segment_liveness(seg, live_out) === :alive
        @test_throws ArgumentError resume_run(live)
        # restart_simulation refuses as well, before anything moves or starts
        @test_throws ArgumentError restart_simulation(live; tcrit_extra = 1.0)
        @test length(info(live)["segments"]) == n_segments
        @test info(live)["segments"][end]["status"] == "running"
        @test !isdir(joinpath(live_out, "discarded"))
        # The engine counts when its launch script is gone (a script killed alone)
        seg = mark_last!(live; status = "running", pid = 0, engine_pid = Int(getpid(q)))
        @test Nbody6Dynamics._segment_liveness(seg, live_out) === :alive
        @test_throws r"still running" restart_simulation(live; tcrit_extra = 1.0)
        # A run directory named through a symbolic link is the same directory: the paths
        # on the command line are compared with links resolved, whichever side has one
        @test Nbody6Dynamics._segment_liveness(seg, joinpath(alias, "output")) === :alive
        @test_throws r"still running" resume_run(alias)
        @test_throws r"still running" restart_simulation(alias; tcrit_extra = 1.0)
        seg = mark_last!(live; status = "running", pid = Int(getpid(through_link)), engine_pid = 0)
        @test Nbody6Dynamics._segment_liveness(seg, live_out) === :alive
        @test_throws r"still running" resume_run(live)
        @test_throws r"confirm_segment_ended: segment \d+ of live is still running" confirm_segment_ended(
            live,
        )
        @test info(live)["segments"][end]["status"] == "running"
        @test !isdir(joinpath(live_out, "discarded"))
        # A process of the record that is found on this host is the run's, whatever the
        # record calls the host (a name that changed since the launch): the statement
        # that it has ended is refused as well
        seg = mark_last!(live; status = "running", pid = Int(getpid(q)), host = "another-name")
        @test Nbody6Dynamics._segment_liveness(seg, live_out) === :alive
        @test_throws r"confirm_segment_ended: segment \d+ of live is still running" confirm_segment_ended(
            live,
        )
        @test_throws r"resume: segment \d+ of live is still running" resume_run(live)
        @test info(live)["segments"][end]["status"] == "running"
        # The directory is compared as a path: one beside it whose name begins with its
        # name is another directory, for the text of the arguments and for resolved paths
        beside = live_out * "_old"
        mkpath(beside)
        touch(joinpath(beside, "engine"))
        for names in (Nbody6Dynamics._names_literally, Nbody6Dynamics._names_resolved)
            # a path that does not exist counts as text only
            @test names("bash\0" * joinpath(live_out, "absent.sh"), live_out) ==
                  (names === Nbody6Dynamics._names_literally)
            @test names("stdbuf\0-oL\0$(engine_copy)", live_out)
            @test names("cd\0$(live_out)", live_out)
            @test !names("sleep\0" * joinpath(beside, "engine"), live_out)
            @test !names("sleep\0$(beside)", live_out)
        end
        @test Nbody6Dynamics._names_literally("sleep\0$(live_out)/", live_out * "/")
        @test !Nbody6Dynamics._names_literally("sleep\0--dir=$(live_out)", live_out)
        @test !Nbody6Dynamics._names_literally("sleep\0/x", "/")
        beside_engine = sleeper(joinpath(beside, "engine"))
        try
            seg = mark_last!(live; status = "running", pid = Int(getpid(beside_engine)))
            @test Nbody6Dynamics._process_names(Int(getpid(beside_engine)), beside)
            @test Nbody6Dynamics._segment_liveness(seg, live_out) === :ended
        finally
            kill(beside_engine)
        end
        seg = mark_last!(live; status = "running", pid = Int(getpid(through_link)), engine_pid = 0)
        @test !Nbody6Dynamics._names_resolved("sleep\0$(engine_copy)", mktempdir())
        @test !Nbody6Dynamics._names_resolved("sleep\0" * joinpath(live_out, ".."), live_out)
        @test Nbody6Dynamics._names_resolved("sleep\0" * joinpath(live_out, "."), live_out)
        # An engine copy that is a link to a file elsewhere is still a file of the
        # output directory
        engine_build = joinpath(mktempdir(), "nbody6++")
        touch(engine_build)
        symlink(engine_build, joinpath(live_out, "linked_engine"))
        @test Nbody6Dynamics._names_resolved(
            "stdbuf\0-oL\0" * joinpath(alias, "output", "linked_engine"),
            live_out,
        )
        @test !Nbody6Dynamics._names_resolved("sleep\0$(joinpath(live_out, "absent"))", live_out)
        # A running segment is refused before a dump is looked for, so also one that
        # has written none yet
        seg = mark_last!(live; status = "running", pid = Int(getpid(q)))
        foreach(f -> startswith(f, "comm.") && rm(joinpath(live_out, f)), readdir(live_out))
        @test_throws r"still running" restart_simulation(live; tcrit_extra = 1.0)
    finally
        kill(p)
        kill(q)
        kill(through_link)
    end

    # 5b. A record of another host cannot be checked from here: it is refused, and
    # closed once the caller states that its engine has ended
    remote = joinpath(base, "runs", "remote")
    cp(chain, remote; force = true)
    remote_out = joinpath(remote, "output")
    seg = mark_last!(
        remote;
        status = "running",
        host = "another-node",
        pid = 1,
        slurm_job_id = "4242",
    )
    @test Nbody6Dynamics._segment_liveness(seg, remote_out) === :unknown
    remote_record = read(joinpath(remote, "RUN_INFO.toml"), String)
    @test_throws r"test: segment \d+ of remote is recorded as running on another-node \(Slurm job 4242\)" Nbody6Dynamics._settle_last_segment(
        remote,
        remote_out,
        joinpath(remote_out, "out1000"),
        info(remote)["segments"][end];
        caller = "test",
    )
    @test read(joinpath(remote, "RUN_INFO.toml"), String) == remote_record
    # a record that names no host and no job is one of another host as well
    nameless = mark_last!(remote; status = "running", host = "", pid = 1, slurm_job_id = "")
    @test Nbody6Dynamics._segment_liveness(nameless, remote_out) === :unknown
    @test Nbody6Dynamics._recorded_place(nameless) == "an unknown host"
    @test_throws r"recorded as running on an unknown host, which cannot be checked" resume_run(
        remote,
    )
    @test confirm_segment_ended(remote) == "completed"
    @test info(remote)["segments"][end]["reconciled"] == true
    @test info(remote)["segments"][end]["stop_dump"] == ""
    @test occursin(
        r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d on ",
        info(remote)["segments"][end]["end_confirmed"],
    )
    @test_throws r"RUN_INFO.toml not found" confirm_segment_ended(mktempdir())
    # On the host of the record the processes are looked up, and the record of an
    # engine that has ended is closed without a statement
    own_host = joinpath(base, "runs", "own_host")
    cp(chain, own_host; force = true)
    mark_last!(own_host; status = "running", pid = 0)
    @test confirm_segment_ended(own_host) == "completed"
    @test info(own_host)["segments"][end]["reconciled"] == true
    @test !haskey(info(own_host)["segments"][end], "end_confirmed")
    # resume_run on such a record of a run that is complete refuses it too, and finds
    # the run complete once the record is closed
    remote_done = joinpath(base, "runs", "remote_done")
    cp(chain, remote_done; force = true)
    mark_last!(
        remote_done;
        status = "running",
        host = "another-node",
        pid = 1,
        slurm_job_id = "4242",
    )
    @test_throws r"recorded as running on another-node" resume_run(remote_done)
    @test info(remote_done)["segments"][end]["status"] == "running"
    @test confirm_segment_ended(remote_done) == "completed"
    @test resume_run(remote_done) == abspath(remote_done)
    @test info(remote_done)["segments"][end]["status"] == "completed"
    @test info(remote_done)["segments"][end]["reconciled"] == true
    @test length(info(remote_done)["segments"]) == length(info(chain)["segments"])

    # 6. Halted and watchdog runs are refused
    for status in ("halted", "watchdog")
        refused = joinpath(base, "runs", status)
        cp(chain, refused; force = true)
        mark_last!(refused; status = status)
        @test_throws ArgumentError resume_run(refused)
    end

    # 7. restart_simulation beyond the original end time
    # (on the run of case 3: the chained run keeps its wall budget of 0.9 s)
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        restart_simulation(killed; tcrit_extra = 3.0)
    end
    rinfo = info(killed)
    @test rinfo["run"]["status"] == "completed"
    @test adjust_times(joinpath(kout, "out1000")) == collect(0.0:15.0)
    @test rinfo["segments"][end]["t_start"] == 12.0
    @test rinfo["segments"][end]["dump"] == "comm.1_12.0"
    @test !haskey(rinfo["segments"][end], "discarded")
    @test rinfo["segments"][end]["rerun"] == false     # continued from the END RUN dump
    @test coll_times(kout) == collect(1.0:15.0)
    @test !isfile(joinpath(kout, "comm.1"))
    # A second restart with an option override on the backend build. The fake input has
    # no KZ lines; the run's input copy gains the five the generator writes.
    kinp = joinpath(kout, rinfo["run"]["input_file"])
    kz_lines = join(("KZ($(10b + 1):$(10b + 10))=" * join(fill(0, 10), " ") for b in 0:4), "\n")
    write(kinp, replace(read(kinp, String), "Level='C' /" => kz_lines * "\nLevel='C' /"))
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        restart_simulation(killed; tcrit_extra = 2.0, kz = Dict(15 => 2), engine = :backend)
    end
    @test info(killed)["segments"][end]["engine"] == "backend"
    @test info(killed)["segments"][end]["kz_overrides"] == Dict("15" => 2)
    @test occursin("KZ(11:20)=0 0 0 0 2 0 0 0 0 0", read(joinpath(kout, "restart.inp"), String))
    binary_copy = basename(engine_path)
    @test isfile(joinpath(kout, binary_copy))
    @test any(
        f -> startswith(f, binary_copy * ".") && occursin(r"^.+\.(previous|[0-9a-f]{7,40})$", f),
        readdir(kout),
    )

    # 7b. A dump written inside a subsystem (NSUB > 0) is refused before anything moves
    rec(p) = vcat(reinterpret(UInt8, [Int32(length(p))]), p, reinterpret(UInt8, [Int32(length(p))]))
    nsub_dump = vcat(
        rec(collect(UInt8, 1:40)),
        rec(reinterpret(UInt8, Int32[6111, 1111, 0, 5000, 550, 10, 1, 0, 1, 0])),
        rec(UInt8[7]),
    )
    write(joinpath(kout, "comm.2_14.0"), nsub_dump)
    n_before = length(readdir(kout))
    @test_throws ArgumentError restart_simulation(killed; tcrit_extra = 1.0, dump = "comm.2_14.0")
    @test length(readdir(kout)) == n_before
    # A dump cut inside its last record is refused as incomplete, also when it is named
    write(joinpath(kout, "comm.2_14.0"), nsub_dump[1:(end - 3)])
    cut_error = try
        restart_simulation(killed; tcrit_extra = 1.0, dump = "comm.2_14.0")
        nothing
    catch e
        e
    end
    @test cut_error isa ArgumentError && occursin("incomplete", cut_error.msg)
    @test length(readdir(kout)) == n_before
    rm(joinpath(kout, "comm.2_14.0"))

    # 7c. Stall watchdog: an engine whose output stops advancing after start-up is asked to
    # stop, the segment is recorded as stalled, and a resume is refused
    stall_run =
        withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing, "FAKE_STALL_AT" => "3") do
            @test_logs (:warn, r"Stall watchdog") match_mode = :any run_simulation(
                cfg(; stall_timeout = 1.0);
                base_dir = base,
                run_id = "stall",
            )
        end
    sseg = info(stall_run)["segments"][end]
    @test sseg["status"] == "stalled" && sseg["stalled"] == true
    @test sseg["stop_requested"] == "stall" && sseg["stop_dump"] == "comm.1_3.0"
    @test sseg["t_end"] == 3.0
    @test info(stall_run)["run"]["status"] == "stalled"
    @test_throws ArgumentError resume_run(stall_run)

    # 7d. Option overrides in the restart input; the original input is left as it is
    kz_dir = mktempdir()
    kz_original = """
        &INNBODY6
        KSTART=1,TCOMP=1E+08,TCRTP0=3600,isernb=40,iserreg=40,iserks=0 /

        &ININPUT
        N=100,NFIX=1,NCRIT=10,NRAND=1,NNBOPT=20,NRUN=1,NCOMM=1,
        ETAI=0.01,ETAR=0.02,RS0=0.5,DTADJ=1.0,DELTAT=2.0,TCRIT=10.0,QE=1.000E-02,RBAR=1.0,ZMBAR=1.0,
        KZ(1:10)=1 1 2 0 0 0 3 2 0 0
        KZ(11:20)=0 0 0 0 0 0 0 0 0 0
        KZ(21:30)=0 2 0 1 0 1 0 0 0 1
        KZ(31:40)=0 0 0 0 0 0 0 0 0 0
        KZ(41:50)=0 0 0 0 0 0 0 0 0 0
        DTMIN=1.0E-04,RMIN=1.0E-03,ETAU=0.1,ECLOSE=1,GMIN=1.000E-06,GMAX=0.01,SMAX=1,
        Level='C' /

        &INSSE /

        &INBSE /

        &INCOLL /
        """
    kz_orig = joinpath(kz_dir, "orig.inp")
    kz_out = joinpath(kz_dir, "restart.inp")
    write(kz_orig, kz_original)
    Nbody6Dynamics._write_restart_inp(
        kz_out,
        kz_orig,
        3.0;
        kz = Dict(15 => 2, 18 => 1, 26 => 2, 30 => 2),
    )
    kz_text = read(kz_out, String)
    @test occursin("KSTART=2", kz_text)
    @test occursin("TCRIT=3.0", kz_text)
    @test occursin("KZ(11:20)=0 0 0 0 2 0 0 1 0 0", kz_text)
    @test occursin("KZ(21:30)=0 2 0 1 0 2 0 0 0 2", kz_text)
    @test occursin("KZ(1:10)=1 1 2 0 0 0 3 2 0 0", kz_text)
    @test read(kz_orig, String) == kz_original
    @test_throws ArgumentError Nbody6Dynamics._write_restart_inp(
        kz_out,
        kz_orig,
        3.0;
        kz = Dict(51 => 1),
    )
    Nbody6Dynamics._write_restart_inp(kz_out, kz_orig, 3.0; kz = Dict(15 => -1))
    @test occursin("KZ(11:20)=0 0 0 0 -1 0 0 0 0 0", read(kz_out, String))
    @test_throws ArgumentError Nbody6Dynamics._write_restart_inp(
        kz_out,
        kz_orig,
        3.0;
        kz = Dict(15 => 2^31),
    )

    # 7e. A restart for a span short of the run's end time does not end the run
    short = withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        run_simulation(cfg(); base_dir = base, run_id = "short")
    end
    sout = joinpath(short, "output")
    @test info(short)["run"]["status"] == "completed"
    lingering = joinpath(base, "runs", "lingering")
    cp(short, lingering; force = true)
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        restart_simulation(short; tcrit_extra = 3.0, dump = "comm.2_4.0")
    end
    sinfo = info(short)
    seg_short = sinfo["segments"][end]
    @test sinfo["run"]["status"] == "span_end"
    @test seg_short["status"] == "span_end"
    @test seg_short["completed"] == false
    @test seg_short["t_start"] == 4.0
    @test seg_short["tcrit_extra"] == 3.0
    @test seg_short["t_end"] == 7.0
    @test adjust_times(joinpath(sout, "out1000")) == collect(0.0:7.0)
    @test lagr_times(joinpath(sout, "lagr.7")) == collect(0.0:7.0)
    @test Nbody6Dynamics._sweep_resume_state(short) == ("continue", "span_end")
    @test Nbody6Dynamics._engine_completed(short) == false
    # a copy whose record was left open is closed with the same status
    open_short = joinpath(base, "runs", "open_short")
    cp(short, open_short; force = true)
    mark_last!(open_short; status = "running", pid = 0)
    @test confirm_segment_ended(open_short) == "span_end"
    @test info(open_short)["segments"][end]["reconciled"] == true
    @test info(open_short)["run"]["status"] == "span_end"
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        resume_run(short)
    end
    sinfo = info(short)
    seg_resumed = sinfo["segments"][end]
    @test sinfo["run"]["status"] == "completed"
    @test length(sinfo["segments"]) == 3
    @test seg_resumed["t_start"] == 7.0
    @test seg_resumed["dump"] == "comm.1_7.0"
    @test seg_resumed["tcrit_extra"] == 5.0
    @test seg_resumed["rerun"] == false
    @test !haskey(seg_resumed, "discarded")
    @test adjust_times(joinpath(sout, "out1000")) == collect(0.0:12.0)
    @test lagr_times(joinpath(sout, "lagr.7")) == collect(0.0:12.0)
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        resume_run(short)
    end
    @test length(info(short)["segments"]) == 3
    # a restart from an earlier dump to the run's end time is complete
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        restart_simulation(short; tcrit_extra = 2.0, dump = "comm.2_10.0")
    end
    @test info(short)["run"]["status"] == "completed"
    @test info(short)["segments"][end]["status"] == "completed"
    # an interrupt between END RUN and the exit of the engine records the same status
    lout = joinpath(lingering, "output", "out1000")
    size_before = filesize(lout)
    saved_env = (get(ENV, "FAKE_CHECKPOINT", nothing), get(ENV, "FAKE_LINGER", nothing))
    ENV["FAKE_CHECKPOINT"] = "1"
    ENV["FAKE_LINGER"] = "60"
    interrupted = try
        task = @async restart_simulation(lingering; tcrit_extra = 3.0, dump = "comm.2_4.0")
        t_wait = time()
        while time() - t_wait < 60 && !(
            filesize(lout) > size_before &&
            occursin("END RUN", read(lout, String)[(size_before + 1):end])
        )
            sleep(0.1)
        end
        schedule(task, InterruptException(); error = true)
        try
            wait(task)
        catch
        end
        task
    finally
        for (key, value) in zip(("FAKE_CHECKPOINT", "FAKE_LINGER"), saved_env)
            value === nothing ? delete!(ENV, key) : (ENV[key] = value)
        end
    end
    @test istaskfailed(interrupted)
    linfo = info(lingering)
    @test linfo["segments"][end]["stop_requested"] == "interrupt"
    @test linfo["segments"][end]["status"] == "span_end"
    @test linfo["run"]["status"] == "span_end"
    @test !isfile(Nbody6Dynamics._claim_path(lingering))
    # A record that says span_end although the dump of its end lies at the run's end
    # time (the end was not read from the capture): the resume records the run as
    # completed and starts nothing
    at_end = joinpath(base, "runs", "at_end")
    cp(chain, at_end; force = true)
    n_at_end = length(info(at_end)["segments"])
    mark_last!(at_end; status = "span_end", kind = "restart", t_start = 4.0, tcrit_extra = 3.0)
    @test_logs (:info, r"is at its end time .* recorded as completed") match_mode = :any resume_run(
        at_end,
    )
    @test info(at_end)["run"]["status"] == "completed"
    @test info(at_end)["segments"][end]["completed_at_resume"] == true
    @test length(info(at_end)["segments"]) == n_at_end
    # the pipeline form neither post-processes nor stamps
    piped_short = joinpath(base, "runs", "piped_short")
    cp(short, piped_short; force = true)
    result = withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        restart_pipeline(piped_short; tcrit_extra = 2.0, dump = "comm.2_5.0")
    end
    @test isempty(result)
    @test Nbody6Dynamics._run_status(piped_short) == "span_end"
    @test !Nbody6Dynamics._pipeline_completed(piped_short)
    withenv("FAKE_CHECKPOINT" => "1", "FAKE_DIE_AT" => nothing) do
        resume_pipeline(piped_short)
    end
    @test Nbody6Dynamics._run_status(piped_short) == "completed"
    @test Nbody6Dynamics._pipeline_completed(piped_short)
    @test adjust_times(joinpath(piped_short, "output", "out1000")) == collect(0.0:12.0)

    # 7f. The launch claim: a run that another process is starting, continuing or
    # settling is refused by every entry point, whatever its record says
    claimed = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_simulation(cfg(; wall_budget = 0.9, stop_margin = 0.7); base_dir = base, run_id = "claimed")
    end
    @test info(claimed)["run"]["status"] == "stopped"
    claim_path = Nbody6Dynamics._claim_path(claimed)
    @test !isfile(claim_path)
    holder = run(`sleep 300`; wait = false)
    write(
        claim_path,
        "host = \"$(gethostname())\"\npid = $(getpid(holder))\n" *
        "started = \"$(Nbody6Dynamics._process_start(getpid(holder)))\"\n" *
        "time = \"2026-12-06 09:00:00\"\nentry = \"resume_pipeline\"\n",
    )
    held = r"the run claimed is being started, continued or post-processed by process \d+ on "
    @test_throws held resume_run(claimed)
    @test_throws held restart_simulation(claimed; tcrit_extra = 1.0)
    @test_throws held resume_pipeline(claimed)
    @test_throws held restart_pipeline(claimed; tcrit_extra = 1.0)
    @test_throws held confirm_segment_ended(claimed)
    @test length(info(claimed)["segments"]) == 1
    @test !isfile(joinpath(claimed, "output", "restart.inp"))
    # a given run id is tested under the claim as well, before any record exists, and
    # the post-processing phases take the claim of the run they write to
    fresh = joinpath(base, "runs", "fresh")
    cp(claim_path, Nbody6Dynamics._claim_path(fresh))
    @test_throws r"run_simulation: the run fresh is being started, continued or post-processed" run_simulation(
        cfg();
        base_dir = base,
        run_id = "fresh",
    )
    @test_throws r"run_pipeline: the run fresh is being started, continued or post-processed" run_pipeline(
        cfg();
        base_dir = base,
        run_id = "fresh",
    )
    @test !ispath(fresh)
    rm(Nbody6Dynamics._claim_path(fresh))
    # The engine runs under the claim also in the first run of a project, whose directory
    # of the runs does not exist yet, and in a pipeline that generates the id of its run
    seen = joinpath(base, "claim_seen")
    first_cfg_path = joinpath(base, "first.toml")
    cfg()
    write(
        first_cfg_path,
        replace(read(cfg_path, String), "runs_dir = \"runs\"" => "runs_dir = \"runs_first\""),
    )
    first_cfg = load_config(first_cfg_path)
    @test !ispath(joinpath(base, "runs_first"))
    first_run = withenv(
        "FAKE_CLAIM_SEEN" => seen,
        "FAKE_CHECKPOINT" => nothing,
        "FAKE_DIE_AT" => nothing,
    ) do
        run_simulation(first_cfg; base_dir = base)
    end
    @test strip(read(seen, String)) == basename(first_run) * ".claim"
    @test !isfile(Nbody6Dynamics._claim_path(first_run))
    rm(seen)
    withenv("FAKE_CLAIM_SEEN" => seen, "FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        run_pipeline(first_cfg; base_dir = base)
    end
    piped_run = only(setdiff(readdir(joinpath(base, "runs_first")), [basename(first_run)]))
    @test strip(read(seen, String)) == piped_run * ".claim"
    @test isempty(filter(endswith(".claim"), readdir(joinpath(base, "runs_first"))))
    # data named by postprocess.data_dir: the output of a run directory is claimed like the run
    data_cfg_path = joinpath(base, "data.toml")
    write(
        data_cfg_path,
        replace(
            read(cfg_path, String),
            "[simulation]\n" => "[simulation]\nrun_test = false\n",
            "[postprocess]\nenabled = false" => "[postprocess]\nenabled = false\ndata_dir = \"runs/claimed/output\"",
        ),
    )
    @test_throws r"post-processing: the run claimed is being started, continued or post-processed" Nbody6Dynamics._finish_pipeline(
        load_config(data_cfg_path),
        "",
        base,
        nothing,
        String[],
        time(),
    )
    # a directory named output that is no run of the package is not claimed: nothing is
    # written beside its parent
    foreign = joinpath(base, "foreign", "set")
    mkpath(joinpath(foreign, "output"))
    write(
        data_cfg_path,
        replace(read(data_cfg_path, String), "runs/claimed/output" => "foreign/set/output"),
    )
    @test isempty(
        Nbody6Dynamics._finish_pipeline(
            load_config(data_cfg_path),
            "",
            base,
            nothing,
            String[],
            time(),
        ),
    )
    @test readdir(joinpath(base, "foreign")) == ["set"]
    @test_throws r"post-processing: the run claimed is being started, continued or post-processed" Nbody6Dynamics._finish_pipeline(
        cfg(),
        claimed,
        base,
        nothing,
        String[],
        time(),
    )
    @test !Nbody6Dynamics._pipeline_completed(claimed)
    kill(holder)
    wait(holder)
    # a claim of another host cannot be checked: refused until the caller states its end
    write(
        claim_path,
        "host = \"another-node\"\npid = 1\nstarted = \"1\"\n" *
        "time = \"2026-12-06 09:00:00\"\nentry = \"cluster_segment\"\nslurm_job_id = \"4242\"\n",
    )
    @test_throws r"resume_run: the run claimed is claimed by process 1 on another-node \(Slurm job 4242\) since .*, which cannot be checked from .* confirm_segment_ended\(" resume_run(
        claimed,
    )
    @test length(info(claimed)["segments"]) == 1
    @test_logs (:info, r"Launch claim of claimed removed on the caller's statement") match_mode =
        :any @test confirm_segment_ended(claimed) == "stopped"
    @test !isfile(claim_path)
    withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        resume_run(claimed)
    end
    @test length(info(claimed)["segments"]) == 2
    # no entry point leaves a claim behind, also not one that raised
    @test !isfile(claim_path)
    @test_throws ArgumentError restart_simulation(claimed; tcrit_extra = -1.0)
    @test !isfile(claim_path)
    @test !any(endswith(".claim"), readdir(joinpath(base, "runs")))

    # 8. Pipeline: a stop request ends it without a stamp; resume_pipeline finishes it
    @test Nbody6Dynamics._run_status(mktempdir()) == ""
    @test Nbody6Dynamics._run_status("") == ""
    pipe_results = withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        @test_logs (:info, r"stopped on request before its end time") match_mode = :any run_pipeline(
            cfg(; wall_budget = 0.9, stop_margin = 0.7);
            base_dir = base,
            run_id = "pipe",
        )
    end
    piped = joinpath(base, "runs", "pipe")
    @test isempty(pipe_results)
    @test Nbody6Dynamics._run_status(piped) == "stopped"
    @test !Nbody6Dynamics._pipeline_completed(piped)
    n_calls = 0
    withenv("FAKE_CHECKPOINT" => nothing, "FAKE_DIE_AT" => nothing) do
        while !Nbody6Dynamics._pipeline_completed(piped) && n_calls < 12
            resume_pipeline(piped)
            n_calls += 1
        end
    end
    @test n_calls ≥ 2
    pinfo = info(piped)
    @test pinfo["run"]["status"] == "completed"
    @test pinfo["pipeline"]["completed"] == true
    @test pinfo["pipeline"]["phases"] == ["simulation"]
    @test pinfo["pipeline"]["engine_completed"] == true
    @test adjust_times(joinpath(piped, "output", "out1000")) == collect(0.0:12.0)
    n_segments = length(pinfo["segments"])
    @test isempty(resume_pipeline(piped))
    @test length(info(piped)["segments"]) == n_segments
end
