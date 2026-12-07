# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope. Run-infrastructure safeguards that need
# no engine: hand-written RUN_INFO.toml records and in-memory configurations.

@testset "Run safety" begin
    TOMLlib = Nbody6Dynamics.TOML
    in_memory(; install = InstallConfig(), build = BuildConfig(), sim = SimulationConfig()) =
        Nbody6Config(
            install,
            build,
            sim,
            PostprocessConfig(),
            VisualizationConfig(),
            MergerPipelineConfig(),
        )

    @testset "Resubmit chain stops after a deterministic failure" begin
        dir = mktempdir()
        info = joinpath(dir, "RUN_INFO.toml")
        record(segments...) = write(
            info,
            "[run]\nstatus = \"$(last(segments).status)\"\n\n" * join(
                (
                    "[[segments]]\nindex = $k\nstatus = \"$(s.status)\"\nt_start = $(s.t_start)\n" *
                    (s.t_end === nothing ? "" : "t_end = $(s.t_end)\n") for
                    (k, s) in enumerate(segments)
                ),
                "\n",
            ),
        )
        seg(status, t_start, t_end) = (status = status, t_start = t_start, t_end = t_end)
        reason = Nbody6Dynamics._chain_stop_reason

        @test reason(joinpath(dir, "absent.toml")) == ""
        # No progress: t_end not beyond t_start, or no t_end at all
        record(seg("failed", 5.0, 5.0))
        @test occursin("without progress", reason(info)) && occursin("segment 1", reason(info))
        record(seg("stopped", 0.0, 4.0), seg("killed", 4.0, nothing))
        @test occursin("without progress", reason(info)) && occursin("killed", reason(info))
        # Progress after a segment that ended normally: the chain continues
        record(seg("stopped", 0.0, 4.0), seg("failed", 4.0, 6.0))
        @test reason(info) == ""
        # Two failed or killed segments in a row stop it even with progress
        record(seg("killed", 0.0, 4.0), seg("failed", 4.0, 6.0))
        @test occursin("both", reason(info))
        # Statuses that are not failures never stop it here
        record(seg("stopped", 0.0, 0.0))
        @test reason(info) == ""

        # The ledger event the chain records when it stops
        Nbody6Dynamics._record_job(
            dir,
            dir;
            event = "chain_stopped",
            job_id = "7",
            segment = "2",
            status = "failed",
            note = "segment 2 ended failed without progress",
        )
        rows = Nbody6Dynamics.read_job_ledger(joinpath(dir, "cluster", "jobs.csv"))
        @test length(rows) == 1 && rows[1].event == "chain_stopped" && rows[1].status == "failed"
        @test "stalled" in Nbody6Dynamics._FINAL_STATUSES
    end

    @testset "A fresh run never reuses a run directory" begin
        dir = mktempdir()
        input = joinpath(dir, "case.inp")
        write(input, "1 100.0\n")
        run_dir = joinpath(dir, "runs", "r1")
        mkpath(run_dir)
        write(joinpath(run_dir, "RUN_INFO.toml"), "[run]\nid = \"r1\"\nstatus = \"stopped\"\n")
        cfg = in_memory(;
            install = InstallConfig(; enabled = false, install_dir = joinpath(dir, "engine")),
            sim = SimulationConfig(; input_file = input, runs_dir = joinpath(dir, "runs")),
        )
        err = try
            Nbody6Dynamics.run_simulation(cfg; base_dir = dir, run_id = "r1")
            nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin(run_dir, err.msg) &&
              occursin("resume_run", err.msg) &&
              occursin("restart_simulation", err.msg)
        @test !isdir(joinpath(run_dir, "output"))   # refused before anything is created
    end

    @testset "Sweep points are done only when their run completed" begin
        sdir = mktempdir()
        write_status(id, status) = begin
            run = joinpath(sdir, id, "run")
            mkpath(run)
            isempty(status) ||
                write(joinpath(run, "RUN_INFO.toml"), "[run]\nstatus = \"$status\"\n")
            joinpath(sdir, id)
        end
        point_status = Nbody6Dynamics._sweep_point_status
        @test point_status(0, joinpath(write_status("a", "completed"), "run")) == "done"
        @test point_status(0, joinpath(write_status("b", "halted"), "run")) == "halted"
        @test point_status(1, joinpath(write_status("c", "failed"), "run")) == "failed"
        @test point_status(1, joinpath(sdir, "a", "run")) == "failed"   # post-processing failed
        @test point_status(0, joinpath(write_status("d", ""), "run")) == "done"   # no record
        @test point_status(2, joinpath(sdir, "d", "run")) == "failed"

        # An index whose points were all marked done before the run status counted
        points = join(
            (
                "[[points]]\nindex = $k\nid = \"$id\"\nkind = \"merger\"\nstatus = \"done\"\n" *
                "dir = \"$(joinpath(sdir, id))\"\n" for
                (k, id) in enumerate(("a", "b", "c", "d"))
            ),
            "\n",
        )
        write(joinpath(sdir, "sweep_index.toml"), "[sweep]\nname = \"safety\"\n\n" * points)
        _, done =
            @test_logs (:warn, r"2 point\(s\) marked done") match_mode = :any Nbody6Dynamics._sweep_done_points(
                sdir,
            )
        @test [p["id"] for (p, _) in done] == ["a", "d"]
        @test all(r -> basename(r) == "run", last.(done))
    end

    @testset "Configuration combinations and defaults" begin
        dir = mktempdir()
        refused(body, key) = begin
            path = joinpath(dir, "case.toml")
            write(path, body)
            try
                load_config(path)
                false
            catch e
                e isa ArgumentError && occursin(key, e.msg)
            end
        end
        @test refused(
            "[simulation]\nrun_test = true\n\n[postprocess]\ndata_dir = \"elsewhere\"\n",
            "postprocess.data_dir",
        )
        @test !refused(
            "[simulation]\nrun_test = false\n\n[postprocess]\ndata_dir = \"elsewhere\"\n",
            "postprocess",
        )
        @test refused(
            "[postprocess]\nbinary_spans = true\nparse_stdout = false\n",
            "postprocess.binary_spans",
        )
        @test !refused("[postprocess]\nbinary_spans = true\n", "postprocess")
        # stages that read another stage's product refuse to run without it
        for key in ("ldc_export", "gw_observer", "gw_retention")
            @test refused("[postprocess]\n$key = true\n", "postprocess.$key")
            @test !refused("[postprocess]\n$key = true\ngw_catalogues = true\n", "postprocess")
        end
        @test refused("[postprocess]\nbinary_survival = true\n", "postprocess.binary_survival")
        @test !refused(
            "[postprocess]\nbinary_survival = true\nbinary_spans = true\n",
            "postprocess",
        )
        @test refused("[simulation]\nbinary_name = \"\"\n", "simulation.binary_name")
        @test refused("[visualization.style]\nmarker_min = 0.0\n", "visualization.style.marker_min")
        @test refused(
            "[visualization.style]\nmarker_min = 10.0\nmarker_max = 4.0\n",
            "visualization.style.marker_max",
        )
        @test refused("[postprocess]\ngw_retention_draws = 0\n", "postprocess.gw_retention_draws")
        @test refused("[postprocess]\ngw_retention_seed = -1\n", "postprocess.gw_retention_seed")
        @test refused(
            "[postprocess]\ngw_retention_metallicity = -0.001\n",
            "postprocess.gw_retention_metallicity",
        )
        pp = PostprocessConfig()
        @test pp.population_m1_min == 0.47 && pp.population_m1_max == 0.76
        @test (pp.gw_retention, pp.gw_retention_draws, pp.gw_retention_seed) == (false, 20000, 1)
        @test pp.gw_retention_metallicity == 0.001
    end

    @testset "CUDA toolkit of the launch" begin
        out = mktempdir()
        cuda_of = Nbody6Dynamics._launch_cuda_path
        @test cuda_of(BuildConfig(; enable_gpu = true, cuda_path = "/opt/cuda-x"), out) ==
              "/opt/cuda-x"
        gpu = BuildConfig(; enable_gpu = true)
        @test cuda_of(gpu, out) == detect_cuda_path()      # no build record
        write(joinpath(out, "BUILD_INFO.toml"), "enable_gpu = true\ncuda_path = \"\"\n")
        @test cuda_of(gpu, out) == detect_cuda_path()      # record without a path
        write(
            joinpath(out, "BUILD_INFO.toml"),
            "enable_gpu = true\ncuda_path = \"/usr/local/cuda-13.1\"\n",
        )
        @test cuda_of(gpu, out) == "/usr/local/cuda-13.1"
        # The configured path still wins over the record
        @test cuda_of(BuildConfig(; enable_gpu = true, cuda_path = "/opt/cuda-x"), out) ==
              "/opt/cuda-x"
        script = Nbody6Dynamics._write_launch_script(
            out,
            joinpath(out, "nbody6++.avx.gpu"),
            joinpath(out, "case.inp"),
            joinpath(out, "out1000"),
            joinpath(out, "err1000"),
            in_memory(; build = gpu),
        )
        @test occursin("export CUDA_HOME='/usr/local/cuda-13.1'\n", read(script, String))
    end

    @testset "An engine that ignores the stop request is killed and collected" begin
        # The stand-in ignores SIGTERM: after the grace its process group is killed, and the
        # call returns when the process has been collected, so that its exit status can be read
        stubborn = run(detach(`bash -c "trap '' TERM; sleep 60"`); wait = false)
        t0 = time()
        @test_logs (:warn, r"SIGKILL sent") Nbody6Dynamics._terminate(stubborn; grace = 0.5)
        @test !process_running(stubborn)
        @test time() - t0 < 0.5 + Nbody6Dynamics._REAP_WAIT_SECONDS + 1
    end

    @testset "A recoil needs the engine tag with the corrected routine" begin
        check = Nbody6Dynamics._check_recoil_engine
        @test Nbody6Dynamics._fork_tag_number("v2026.07.28") == 28
        @test Nbody6Dynamics._fork_tag_number("v2026.07.9") == 9
        @test Nbody6Dynamics._fork_tag_number("da6cc04") === nothing
        @test Nbody6Dynamics._fork_tag_number("") === nothing
        # without a recoil every engine will do
        for ref in ("v2026.07.27", "v2026.07.28", "main", "")
            @test check(ref, "off") === nothing
        end
        for recoil in ("nr_fits", "fit_q", "test_1e4")
            @test_throws r"needs the engine fork at v2026\.07\.28 or later; install\.ref is \"v2026\.07\.27\"" check(
                "v2026.07.27",
                recoil,
            )
            @test_throws ArgumentError check("v2026.07.9", recoil)
            @test_logs check("v2026.07.28", recoil)
            @test_logs check("v2026.07.31", recoil)
            # a commit or a branch cannot be placed: said, not refused
            @test_logs (:warn, r"is no tag of the engine fork") check("da6cc04", recoil)
            @test_logs (:warn, r"is no tag of the engine fork") check("", recoil)
        end
        # the input as it is launched: kicktype of &INBSE, in any case of the letters, −2
        # when it is not set
        dir = mktempdir()
        input(group) = (
            p = joinpath(dir, "in.inp");
            write(
                p,
                "&INNBODY6 KSTART=1 /\n&ININPUT N=100,NNBOPT=10,TCRIT=1.0,Level='C' /\n" *
                "&INSSE /\n" *
                group *
                "\n&INCOLL /\n",
            );
            p
        )
        check_input = Nbody6Dynamics._check_recoil_input
        @test check_input(input("&INBSE /"), "v2026.07.27") === nothing
        @test check_input(input("&INBSE kicktype=-2 /"), "v2026.07.27") === nothing
        @test_throws r"kicktype = 1 in in\.inp needs the engine fork at v2026\.07\.28" check_input(
            input("&INBSE bhspinfl=5,kicktype=1 /"),
            "v2026.07.27",
        )
        @test_throws ArgumentError check_input(input("&INBSE KICKTYPE = 0 /"), "v2026.07.20")
        @test_logs check_input(input("&INBSE kicktype=1 /"), "v2026.07.28")
        @test_logs (:warn, r"is no tag of the engine fork") check_input(
            input("&INBSE kicktype=-1 /"),
            "main",
        )
        # of two entries the engine's reader keeps the last
        @test_throws r"kicktype = 1 in in\.inp" check_input(
            input("&INBSE kicktype=-2,kicktype=1 /"),
            "v2026.07.27",
        )
        @test check_input(input("&INBSE kicktype=1, kicktype = -2 /"), "v2026.07.27") === nothing
        # a repeat count before the value, as the reader takes it
        @test_throws r"kicktype = 1 in in\.inp" check_input(
            input("&INBSE kicktype=1*1 /"),
            "v2026.07.27",
        )
        @test Nbody6Dynamics._recoil_setting(input("&INBSE kicktype=1*-2 /")) === nothing
        @test Nbody6Dynamics._recoil_setting(input("&INBSE KickType = 0 /")) ==
              "kicktype = 0 in in.inp"
        # the engine reads &INSSE and then the first &INBSE below it: a group above is not read
        ordered = joinpath(dir, "ordered.inp")
        write(
            ordered,
            "&INNBODY6 KSTART=1 /\n&ININPUT N=100,NNBOPT=10,TCRIT=1.0,Level='C' /\n" *
            "&INBSE kicktype=-2 /\n&INSSE /\n&INBSE kicktype=1 /\n&INCOLL /\n",
        )
        @test Nbody6Dynamics._recoil_setting(ordered) == "kicktype = 1 in ordered.inp"
        @test_throws r"kicktype = 1 in ordered\.inp" check_input(ordered, "v2026.07.27")
        # Level '0' with stellar evolution: the engine sets and reads none of the options, and
        # kicktype is then 0, a recoil (seen on the engine: a pair of black holes merged with
        # the kick option 0). Refused on any reference
        level0(kz, level) = (
            p = joinpath(dir, "level0.inp");
            write(
                p,
                "&INNBODY6 KSTART=1 /\n&ININPUT N=100,NNBOPT=10,TCRIT=1.0,\n" *
                "KZ(1:10)=1 1 2 0 0 0 3 2 3 2\nKZ(11:20)=$kz\nLevel=$level /\n" *
                "&INSSE /\n&INBSE /\n&INCOLL /\n",
            );
            p
        )
        @test_throws r"level0\.inp sets Level = '0' with KZ\(19\) = 3" check_input(
            level0("0 1 0 0 2 0 0 1 3 0", "'0'"),
            "v2026.07.28",
        )
        @test_throws ArgumentError check_input(level0("0 1 0 0 2 0 0 1 3 0", "\"0\""), "main")
        @test check_input(level0("0 1 0 0 2 0 0 1 0 0", "'0'"), "v2026.07.28") === nothing
        @test check_input(level0("0 1 0 0 2 0 0 1 3 0", "'C'"), "v2026.07.28") === nothing
        # a group the engine reads and the package cannot take entry by entry (a comment inside
        # it): the rule cannot be applied, and a Level 0 in it is said
        commented = level0("0 1 0 0 2 0 0 1 3 0 ! stellar evolution", "'0'")
        @test (@test_logs (:warn, r"cannot be read entry by entry") check_input(
            commented,
            "v2026.07.28",
        )) === nothing
        # The reference says what a new clone checks out; an engine tree that is there is
        # built as it stands, so its recoil routine is looked at: one without the record
        # line of the corrected routine is refused under any reference
        old_tree, new_tree, bare = mktempdir(), mktempdir(), mktempdir()
        for (tree, text) in (
            (old_tree, "      WRITE (6,310)\n  310 FORMAT (' GW recoil:')\n"),
            (new_tree, "  310 FORMAT (' GW recoil:')\n  320 FORMAT (' GW remnant:')\n"),
        )
            mkpath(joinpath(tree, "src", "Main"))
            write(joinpath(tree, "src", "Main", "kickGW.f"), text)
        end
        recoil_on = input("&INBSE kicktype=1 /")
        @test_throws r"the engine tree .* is older: its recoil routine .* prints no `GW remnant:` line" check_input(
            recoil_on,
            "v2026.07.28";
            src_dir = old_tree,
        )
        @test_throws r"is older" check("v2026.07.28", "nr_fits"; src_dir = old_tree)
        @test check_input(recoil_on, "v2026.07.28"; src_dir = new_tree) === nothing
        @test check("v2026.07.28", "nr_fits"; src_dir = new_tree) === nothing
        # no source file (a binary alone), and no recoil: nothing to look at
        @test check_input(recoil_on, "v2026.07.28"; src_dir = bare) === nothing
        @test check_input(input("&INBSE kicktype=-2 /"), "v2026.07.28"; src_dir = old_tree) ===
              nothing
        @test check("v2026.07.28", "off"; src_dir = old_tree) === nothing
        # What decides is the binary a segment runs (a restart keeps the copy of the run's
        # first launch): the compiler stores the text of the record line in it
        old_binary, new_binary = joinpath(bare, "old.avx"), joinpath(bare, "new.avx")
        recoil_on = input("&INBSE kicktype=1 /")
        write(
            old_binary,
            UInt8[0x7f, 0x45, 0x4c, 0x46, 0x00, codeunits(" GW recoil:  TIME")..., 0x00],
        )
        write(
            new_binary,
            UInt8[
                0x7f,
                0x45,
                0x4c,
                0x46,
                0x00,
                0xff,
                codeunits("(' GW remnant:    TIME[NB]")...,
                0x00,
            ],
        )
        @test_throws r"the engine binary .*old\.avx is older: it does not hold the record line" check_input(
            recoil_on,
            "v2026.07.28";
            src_dir = new_tree,
            binary = old_binary,
        )
        @test check_input(recoil_on, "v2026.07.28"; src_dir = new_tree, binary = new_binary) ===
              nothing
        @test check_input(recoil_on, "v2026.07.28"; binary = joinpath(bare, "absent")) === nothing
        @test check_input(input("&INBSE kicktype=-2 /"), "v2026.07.28"; binary = old_binary) ===
              nothing
    end

    @testset "Engine amendments carried by the fork are not rewritten" begin
        tree = mktempdir()
        amendments = TOMLlib.parsefile(Nbody6Dynamics._ENGINE_AMENDMENTS_FILE)["amendment"]
        ids = sort([String(a["id"]) for a in amendments])
        # A fork checkout: every file already holds the replacement text
        for a in amendments
            path = joinpath(tree, a["file"])
            mkpath(dirname(path))
            isfile(path) || write(path, "      SUBROUTINE X\n")
            open(path, "a") do io
                write(io, a["replace"], "      END\n")
            end
        end
        before = Dict(a["file"] => read(joinpath(tree, a["file"]), String) for a in amendments)
        stamps = Dict(a["file"] => mtime(joinpath(tree, a["file"])) for a in amendments)
        result = Nbody6Dynamics._apply_engine_amendments(tree)
        @test sort(result.applied) == ids && isempty(result.skipped)
        for a in amendments
            path = joinpath(tree, a["file"])
            @test read(path, String) == before[a["file"]]
            @test mtime(path) == stamps[a["file"]]
            @test !isfile(path * ".tmp")
        end
        # An upstream checkout: the search text is replaced once
        upstream = mktempdir()
        a = first(amendments)
        path = joinpath(upstream, a["file"])
        mkpath(dirname(path))
        write(path, "      SUBROUTINE X\n" * a["search"] * "\n      END\n")
        # the other amendments' files are absent from this tree: skipped with a warning
        result =
            @test_logs (:warn, r"not in the source tree") match_mode = :any Nbody6Dynamics._apply_engine_amendments(
                upstream,
            )
        @test String(a["id"]) in result.applied
        @test occursin(a["replace"], read(path, String)) &&
              !occursin(a["search"], read(path, String))
    end
end
