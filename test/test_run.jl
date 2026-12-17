# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.

@testset "Engine interval digit counter" begin
    term = Nbody6Dynamics._engine_digit_counter_terminates
    # The intervals of the runs that hung (2026-09-08 sweep controls, 2026-09-10 reproduction)
    for bad in (0.6302, 0.1576, 0.6085, 2.434)
        @test !term(bad)
    end
    # The intervals of the runs that completed, and dyadic values
    for good in (0.5604, 0.2802, 2.241, 0.5, 0.25, 0.1, 1.0, 0.15625, 0.0009765625, 2.521)
        @test term(good)
    end
    @test engine_interval(0.6302) == 161 / 256
    @test engine_interval(0.1576) == 81 / 512     # max_digits = 9 binds: ten digits break the engine's format
    @test engine_interval(0.1576; max_digits = 10) == 161 / 1024
    @test engine_interval(2.521) == 161 / 64
    @test engine_interval(0.5) == 0.5 &&
          engine_interval(1.0) == 1.0 &&
          engine_interval(0.25) == 0.25
    @test engine_interval(0.0) == 0.0 && engine_interval(-1.0) == -1.0
    @test engine_interval(0.01) == 5 / 512        # nearest 2⁻⁹ multiple
    @test engine_interval(1e-9) == 1 / 512        # never rounds to zero
    for dt in (0.6302, 0.1576, 2.521, 0.0636, 0.3043, 12.7, 100.0, 0.05)
        v = engine_interval(dt)
        @test term(v)
        @test v * 512 == round(v * 512)            # dyadic with ≤ 9 binary digits
        s = Nbody6Dynamics._decimal_string(v)
        @test !occursin('.', s) || length(split(s, '.')[2]) ≤ 9
        dt ≥ 0.25 && @test abs(v - dt) / dt ≤ 1 / 256
    end
    @test Nbody6Dynamics._decimal_string(161 / 256) == "0.62890625"
    @test Nbody6Dynamics._decimal_string(0.5) == "0.5"
    @test Nbody6Dynamics._decimal_string(1.0) == "1"
    @test Nbody6Dynamics._decimal_string(1 / 1024) == "0.0009765625"
    @test Nbody6Dynamics._decimal_string(2.515625) == "2.515625"
    # A logged rounding, and silence when the value is already dyadic
    @test (@test_logs (:info, r"DTADJ = 0.62890625 NB") Nbody6Dynamics._engine_interval_logged(
        "DTADJ",
        0.6302,
    )) == 161 / 256
    @test (@test_logs Nbody6Dynamics._engine_interval_logged("DELTAT", 0.5)) == 0.5

    # End to end: Myr intervals through the generator come out dyadic and exact
    ic_dir = mktempdir()
    mt = joinpath(ic_dir, "merger.toml")
    write(
        mt,
        """
        [merger]
        seed = 5
        n_clusters = 2
        orbit_mode = "kepler"

        [merger.cluster1]
        model = "plummer"
        N = 150
        rbar = 1.0
        imf = "kroupa"

        [merger.cluster2]
        model = "plummer"
        N = 150
        rbar = 1.0
        imf = "kroupa"

        [merger.orbit]
        apocentre = 5.0
        eccentricity = 0.5

        [merger.output]
        format = "nbody"
        truncate_jacobi = true
        output_dir = "$(ic_dir)"
        tcrit_myr = 2.0
        dtadj_myr = 0.25
        deltat_myr = 1.0

        [merger.stellar]
        dtplot_myr = 4.0
        """,
    )
    generate_merger_ic(load_merger_config(mt))
    inp = read(joinpath(ic_dir, "merger.inp"), String)
    for key in ("DTADJ", "DELTAT", "DTPLOT")
        m = match(Regex(key * "=([0-9.Ee+-]+)"), inp)
        @test m !== nothing
        v = parse(Float64, m.captures[1])
        @test term(v) && v * 1024 == round(v * 1024)
    end
end

# =====================================================================

@testset "Run completion monitor and exit grace" begin
    dir = mktempdir()
    out = joinpath(dir, "out1000")
    @test !Nbody6Dynamics._run_completed(out)
    write(out, " ADJUST:  TIME 1.0\n")
    @test !Nbody6Dynamics._run_completed(out)
    write(
        out,
        " ADJUST:  TIME 1.0\n\n         END RUN    TIME[Myr] =   20.50  TOFF/TIME/TTOT=  0.0\n rank PE N Total\n",
    )
    @test Nbody6Dynamics._run_completed(out)
    # The scan covers only the tail of a long file
    long = joinpath(dir, "long")
    open(long, "w") do io
        println(io, "END RUN")
        for _ in 1:20000
            println(io, "ADJUST: TIME 1.0 filler line to push the marker out of the window")
        end
    end
    @test !Nbody6Dynamics._run_completed(long)

    # A process that keeps running after END RUN is terminated after the grace period
    p = run(`sleep 30`; wait = false)
    mon = Nbody6Dynamics._start_completion_monitor(out, p, 1.0)
    wait(p)
    @test mon.fired[] && !process_running(p) && Nbody6Dynamics._exit_status(p) == -15
    # A process that exits by itself leaves the monitor silent
    q = run(`sleep 1`; wait = false)
    mon_q = Nbody6Dynamics._start_completion_monitor(out, q, 30.0)
    wait(q)
    mon_q.stop[] = true
    @test !mon_q.fired[] && Nbody6Dynamics._exit_status(q) == 0
    # Without END RUN nothing fires within the grace period
    r = run(`sleep 3`; wait = false)
    mon_r = Nbody6Dynamics._start_completion_monitor(joinpath(dir, "absent"), r, 1.0)
    wait(r)
    mon_r.stop[] = true
    @test !mon_r.fired[]
    # A file still being written (the final COMMON dump) keeps the engine alive
    busy = mktempdir()
    busy_out = joinpath(busy, "out1000")
    write(busy_out, "END RUN\n")
    @test Nbody6Dynamics._latest_mtime(joinpath(busy, "none")) == 0.0
    @test time() - Nbody6Dynamics._latest_mtime(busy) < 5
    b = run(`sleep 7`; wait = false)
    mon_b = Nbody6Dynamics._start_completion_monitor(busy_out, b, 2.0)
    writer = @async for _ in 1:12
        open(joinpath(busy, "comm.1"), "a") do io
            write(io, "x")
        end
        sleep(0.5)
    end
    wait(writer)
    @test process_running(b) && !mon_b.fired[]      # 6 s of writes, never idle for 2 s
    wait(b)
    mon_b.stop[] = true
    @test !mon_b.fired[] && Nbody6Dynamics._exit_status(b) == 0

    # Config key
    @test SimulationConfig().exit_grace == 120.0
    cfg_path = joinpath(dir, "c.toml")
    write(cfg_path, "[simulation]\nexit_grace = 0\n")
    @test load_config(cfg_path).simulation.exit_grace == 0.0
    write(cfg_path, "[simulation]\nexit_grace = -1\n")
    @test_throws ArgumentError load_config(cfg_path)

    # Sweep outcome: a completed-then-terminated segment counts as completed
    run_dir = joinpath(dir, "run")
    mkpath(run_dir)
    write(
        joinpath(run_dir, "RUN_INFO.toml"),
        "[run]\nelapsed_seconds = 7.5\n[[segments]]\nexit_status = -15\ncompleted = true\n",
    )
    oc = Nbody6Dynamics._sweep_point_outcome(run_dir)
    @test oc["exit_status"] == -15 && oc["completed"] == true && oc["elapsed_seconds"] == 7.5
    write(
        joinpath(run_dir, "RUN_INFO.toml"),
        "[run]\nelapsed_seconds = 1.0\n[[segments]]\nexit_status = 0\n",
    )
    @test Nbody6Dynamics._sweep_point_outcome(run_dir)["completed"] == true
    write(
        joinpath(run_dir, "RUN_INFO.toml"),
        "[run]\nelapsed_seconds = 1.0\n[[segments]]\nexit_status = 1\n",
    )
    @test Nbody6Dynamics._sweep_point_outcome(run_dir)["completed"] == false

    # The sweep's pre-launch binary check follows the build variant
    sw = mktempdir()
    bk = joinpath(sw, "backend", "build")
    mkpath(bk)
    touch(joinpath(bk, "nbody6++.avx"))
    write(
        joinpath(sw, "pipeline.toml"),
        "[install]\ninstall_dir = \"backend\"\n[simulation]\ninput_file = \"x.inp\"\n",
    )
    cp(
        joinpath(@__DIR__, "..", "input_files", "mergers", "merger_demo_small.toml"),
        joinpath(sw, "m.toml"),
    )
    st = joinpath(sw, "sweep.toml")
    write(
        st,
        "[sweep]\nname = \"t\"\npipeline_config = \"pipeline.toml\"\nmerger_config = \"m.toml\"\nseeds = [1]\n",
    )
    @test Nbody6Dynamics._check_sweep_binary(load_sweep_config(st)) == joinpath(bk, "nbody6++.avx")
    write(
        joinpath(sw, "pipeline.toml"),
        "[install]\ninstall_dir = \"backend\"\n[build]\nenable_gpu = true\n[simulation]\ninput_file = \"x.inp\"\n",
    )
    @test_throws ErrorException Nbody6Dynamics._check_sweep_binary(load_sweep_config(st))
    # Arms are checked too: a build or binary an arm selects must exist, and the stop
    # margin is the largest over the base and the arms.
    write(
        joinpath(sw, "pipeline.toml"),
        "[install]\ninstall_dir = \"backend\"\n[simulation]\ninput_file = \"x.inp\"\nstop_margin = 300.0\n",
    )
    write(
        st,
        "[sweep]\nname = \"t\"\npipeline_config = \"pipeline.toml\"\nmerger_config = \"m.toml\"\nseeds = [1]\n" *
        "[sweep.arms.base]\n[sweep.arms.slow]\n\"pipeline.simulation.stop_margin\" = 900.0\n",
    )
    @test Nbody6Dynamics._check_sweep_binary(load_sweep_config(st)) == joinpath(bk, "nbody6++.avx")
    @test Nbody6Dynamics._sweep_stop_margin(load_sweep_config(st)) == 900.0
    write(
        st,
        "[sweep]\nname = \"t\"\npipeline_config = \"pipeline.toml\"\nmerger_config = \"m.toml\"\nseeds = [1]\n" *
        "[sweep.arms.base]\n[sweep.arms.gpu]\n\"pipeline.build.enable_gpu\" = true\n",
    )
    @test_throws ErrorException Nbody6Dynamics._check_sweep_binary(load_sweep_config(st))
end

# =====================================================================

@testset "Run ID generation" begin
    id1 = generate_run_id()
    @test startswith(id1, "run_")
    @test length(id1) > 15

    id2 = generate_run_id("bench")
    @test startswith(id2, "bench_")

    # Two successive IDs should differ (hex suffix)
    id3 = generate_run_id()
    @test id1 != id3
end

# =====================================================================

@testset "Machine identity" begin
    # Model strings are stripped of vendor and marketing boilerplate.
    @test Nbody6Dynamics._hardware_tag("13th Gen Intel(R) Core(TM) i9-13900KS") == "i9-13900KS"
    @test Nbody6Dynamics._hardware_tag("AMD Ryzen 9 9950X 16-Core Processor") == "Ryzen-9-9950X"
    @test Nbody6Dynamics._hardware_tag("NVIDIA GeForce RTX 5090, 32607 MiB, 610.57.04, 12.0") ==
          "RTX-5090"
    @test Nbody6Dynamics._hardware_tag("Tesla T4, 15360 MiB, 575.57.08, 7.5") == "Tesla-T4"
    @test Nbody6Dynamics._hardware_tag("") == ""
    @test Nbody6Dynamics._hardware_tag("unavailable") == ""
    @test length(Nbody6Dynamics._hardware_tag("A"^40)) ≤ 16

    # The whole point: one hostname, three machines, three identities.
    shared = "workstation-01"
    ids = map((
        ("AMD Ryzen 9 9950X 16-Core Processor", "NVIDIA GeForce RTX 5090, 32607 MiB"),
        ("13th Gen Intel(R) Core(TM) i9-13900KS", "NVIDIA GeForce RTX 5070 Ti, 16303 MiB"),
        ("13th Gen Intel(R) Core(TM) i9-13900KS", "AMD Radeon Pro W7900, 46068 MiB"),
    )) do (cpu, gpu)
        Nbody6Dynamics._machine_id(Dict("host" => shared, "cpu_model" => cpu, "gpu" => gpu))
    end
    @test length(unique(ids)) == 3
    @test all(startswith(id, shared) for id in ids)
    @test ids[1] == "workstation-01-Ryzen-9-9950X-RTX-5090"

    # Only the first device of a multi-GPU record contributes.
    @test Nbody6Dynamics._machine_id(
        Dict(
            "host" => "h",
            "cpu_model" => "unknown",
            "gpu" => "Tesla T4, 15360 MiB; Tesla T4, 15360 MiB",
        ),
    ) == "h-Tesla-T4"

    # Without usable hardware strings the identity degrades to the hostname.
    @test Nbody6Dynamics._machine_id(Dict("host" => "plain")) == "plain"
    @test Nbody6Dynamics._machine_id(
        Dict("host" => "plain", "cpu_model" => "unknown", "gpu" => "unavailable"),
    ) == "plain"

    # The fingerprint always carries one.
    fp = Nbody6Dynamics._hardware_fingerprint()
    @test haskey(fp, "machine")
    @test startswith(fp["machine"], fp["host"])

    # Identical machines of one batch are separated by the GPU UUID.
    with_uuid = Nbody6Dynamics._machine_id(
        Dict(
            "host" => "ws",
            "cpu_model" => "AMD Ryzen 9 9950X 16-Core Processor",
            "gpu" => "NVIDIA GeForce RTX 5090, 32607 MiB",
            "gpu_uuid" => "GPU-0123",
        ),
    )
    @test startswith(with_uuid, "ws-Ryzen-9-9950X-RTX-5090-") &&
          length(with_uuid) == length("ws-Ryzen-9-9950X-RTX-5090-") + 6
    @test with_uuid != Nbody6Dynamics._machine_id(
        Dict(
            "host" => "ws",
            "cpu_model" => "AMD Ryzen 9 9950X 16-Core Processor",
            "gpu" => "NVIDIA GeForce RTX 5090, 32607 MiB",
            "gpu_uuid" => "GPU-4567",
        ),
    )
    # Two CPU-only clones of one image differ by their machine-id file.
    @test Nbody6Dynamics._machine_id(Dict("host" => "h", "machine_id_file" => "aaaa")) !=
          Nbody6Dynamics._machine_id(Dict("host" => "h", "machine_id_file" => "bbbb"))
    @test haskey(fp, "gpu") && haskey(fp, "gpu_uuid")
end

# =====================================================================

@testset "Pipeline completion marker" begin
    mktempdir() do dir
        # No summary to amend.
        @test Nbody6Dynamics._stamp_pipeline_completion(dir, ["simulation"], 1.0) == false
        @test Nbody6Dynamics._pipeline_completed(dir) == false
        @test Nbody6Dynamics._stamp_pipeline_completion("", ["simulation"], 1.0) == false

        # A summary written by the engine phase alone is not "completed":
        # this is the state the three killed stages of 2026-09-11 left.
        info = joinpath(dir, "RUN_INFO.toml")
        open(info, "w") do io
            Nbody6Dynamics.TOML.print(
                io,
                Dict("run" => Dict("id" => "merger_cpu_x", "segments" => 1)),
            )
        end
        @test Nbody6Dynamics._pipeline_completed(dir) == false

        @test Nbody6Dynamics._stamp_pipeline_completion(
            dir,
            ["merger_ic", "simulation", "postprocess", "plots"],
            12.25,
        )
        @test Nbody6Dynamics._pipeline_completed(dir)

        # Amending preserves what the run summary already held.
        parsed = Nbody6Dynamics.TOML.parsefile(info)
        @test parsed["run"]["id"] == "merger_cpu_x"
        @test parsed["pipeline"]["phases"] == ["merger_ic", "simulation", "postprocess", "plots"]
        @test parsed["pipeline"]["elapsed_seconds"] ≈ 12.2 atol = 0.1
        @test !haskey(parsed["pipeline"], "postprocess_seconds")

        # Stage times of the post-processing, rounded to 0.01 s.
        @test Nbody6Dynamics._stamp_pipeline_completion(
            dir,
            ["postprocess"],
            3.0;
            postprocess_seconds = ["snapshots" => 1.234, "integrals" => 2.0],
        )
        @test Nbody6Dynamics.TOML.parsefile(info)["pipeline"]["postprocess_seconds"] ==
              Dict("snapshots" => 1.23, "integrals" => 2.0)

        # Unreadable summary: false, not an exception.
        write(info, "this is not TOML {{{")
        @test Nbody6Dynamics._pipeline_completed(dir) == false
    end
end

# =====================================================================

@testset "Commit stamp only at a repository root" begin
    quiet(cmd) = run(pipeline(cmd; stdout = devnull, stderr = devnull))
    mktempdir() do repo
        quiet(`git -C $repo init --quiet`)
        write(joinpath(repo, "f.txt"), "x")
        quiet(`git -C $repo add f.txt`)
        quiet(`git -C $repo -c user.email=t@t -c user.name=t commit --quiet -m init`)
        @test Nbody6Dynamics._git_commit(repo) != "unknown"
        # A plain subdirectory must not inherit the enclosing commit.
        sub = joinpath(repo, "backend")
        mkpath(sub)
        @test Nbody6Dynamics._git_commit(sub) == "unknown"
    end
end

# =====================================================================

@testset "Source provenance stamp" begin
    # A tree deployed by file copy has no .git: the version of its
    # Project.toml stands in for the commit rather than "unknown".
    mktempdir() do dir
        @test Nbody6Dynamics._source_stamp(dir) == "unknown"

        write(
            joinpath(dir, "Project.toml"),
            """
            name = "Deployed"
            uuid = "11111111-2222-3333-4444-555555555555"
            version = "0.3.1"
            """,
        )
        @test Nbody6Dynamics._source_stamp(dir) == "v0.3.1+nogit"

        # A Project.toml without a version stays unknown.
        write(joinpath(dir, "Project.toml"), "name = \"Deployed\"\n")
        @test Nbody6Dynamics._source_stamp(dir) == "unknown"
    end

    # This repository is a git checkout, so the commit wins.
    stamp = Nbody6Dynamics._source_stamp(Nbody6Dynamics._PACKAGE_ROOT)
    @test stamp == "unknown" || !occursin("+nogit", stamp)
end

# =====================================================================

@testset "Elapsed time formatting" begin
    fmt = Nbody6Dynamics._format_elapsed

    # Sub-minute
    @test fmt(0.0) == "0.0 s"
    @test fmt(1.5) == "1.5 s"
    @test fmt(59.4) == "59.4 s"

    # Minutes
    @test fmt(60.0) == "1m 00s"
    @test fmt(122.0) == "2m 02s"
    @test fmt(3599.0) == "59m 59s"

    # Hours
    @test fmt(3600.0) == "1h 00m 00s"
    @test fmt(3661.0) == "1h 01m 01s"
    @test fmt(7384.0) == "2h 03m 04s"
end

# =====================================================================

@testset "Run summary and hardware provenance" begin
    hw = Nbody6Dynamics._hardware_fingerprint()
    for key in (
        "host",
        "os",
        "cpu_model",
        "cpu_threads",
        "total_memory_gib",
        "julia_version",
        "julia_threads",
        "blas_threads",
        "versioninfo",
    )
        @test haskey(hw, key)
    end
    @test occursin("Julia Version", hw["versioninfo"])

    # The resolved manifest travels with the run; an identical snapshot
    # is kept, a different one backed up rather than overwritten.
    mktempdir() do run_dir
        name = Nbody6Dynamics._snapshot_manifest(run_dir)
        @test name == "environment_manifest.toml"
        snapshot = joinpath(run_dir, name)
        @test occursin("julia_version", read(snapshot, String))
        @test Nbody6Dynamics._snapshot_manifest(run_dir) == name
        @test !isfile(joinpath(run_dir, "environment_manifest#1.toml"))
        write(snapshot, "stale = true\n")
        @test Nbody6Dynamics._snapshot_manifest(run_dir) == name
        @test read(joinpath(run_dir, "environment_manifest#1.toml"), String) == "stale = true\n"
    end
    @test hw["cpu_threads"] ≥ 1
    @test hw["total_memory_gib"] > 0
    @test hw["blas_threads"] ≥ 1
    @test haskey(hw, "gpu") && !isempty(hw["gpu"])

    # RUN_INFO.toml writer: structure and round-trip
    run_dir = mktempdir()
    out_dir = joinpath(run_dir, "output")
    mkpath(out_dir)
    write(joinpath(out_dir, "out1000"), "line1\nline2\n")
    cfg_info = Nbody6Config(
        InstallConfig(),
        BuildConfig(),
        SimulationConfig(),
        PostprocessConfig(),
        VisualizationConfig(),
        MergerPipelineConfig(),
    )
    Nbody6Dynamics._write_run_summary(
        cfg_info,
        run_dir,
        "testrun_a1b2",
        joinpath(out_dir, "out1000"),
        out_dir,
        42.5,
    )
    info = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
    @test info["run"]["id"] == "testrun_a1b2"
    @test info["run"]["elapsed_seconds"] == 42.5
    @test info["run"]["stdout_lines"] == 2
    @test haskey(info["provenance"], "package_commit")
    @test haskey(info["provenance"], "backend_commit")
    # Stamps captured at launch are recorded as given, not re-read from the tree
    Nbody6Dynamics._write_run_summary(
        cfg_info,
        run_dir,
        "testrun_a1b2",
        joinpath(out_dir, "out1000"),
        out_dir,
        1.0;
        provenance = Dict{String,Any}(
            "package_commit" => "launch01",
            "backend_commit" => "b02-dirty",
        ),
    )
    stamped = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
    @test stamped["provenance"]["package_commit"] == "launch01"
    @test stamped["provenance"]["backend_commit"] == "b02-dirty"
    @test info["hardware"]["cpu_threads"] ≥ 1
    @test "out1000" in info["output"]["files"]
    @test info["output"]["total_bytes"] > 0
end

# =====================================================================

@testset "export_for_paper provenance" begin
    src_dir = mktempdir()
    dest = mktempdir()
    fig_path = joinpath(src_dir, "plots", "energy.pdf")
    mkpath(dirname(fig_path))
    write(fig_path, "pdfbytes")
    write(
        joinpath(src_dir, "RUN_INFO.toml"),
        """
        [provenance]
        package_commit = "abc1234"
        backend_commit = "def5678-dirty"
        """,
    )
    out = export_for_paper([fig_path], dest; run_dir = src_dir)
    @test length(out) == 1
    @test isfile(out[1])
    @test startswith(basename(out[1]), basename(src_dir) * "__")
    sidecar = out[1] * ".provenance.toml"
    @test isfile(sidecar)
    prov = Nbody6Dynamics.TOML.parsefile(sidecar)
    @test prov["package_commit"] == "abc1234"
    @test prov["backend_commit"] == "def5678-dirty"
    # Never-overwrite: second export backs up, both exist
    export_for_paper([fig_path], dest; run_dir = src_dir)
    @test length(filter(f -> endswith(f, ".pdf"), readdir(dest))) ≥ 2
end

# =====================================================================

@testset "Backend thread control" begin
    sim0 = SimulationConfig()
    @test sim0.omp_threads == 0
    @test sim0.telemetry_interval == 5.0
    @test Nbody6Dynamics._effective_omp_threads(SimulationConfig(; omp_threads = 3)) == 3
    withenv("OMP_NUM_THREADS" => nothing) do
        @test Nbody6Dynamics._effective_omp_threads(sim0) == Sys.CPU_THREADS
    end
    withenv("OMP_NUM_THREADS" => "4") do
        @test Nbody6Dynamics._effective_omp_threads(sim0) == 4
        @test Nbody6Dynamics._effective_omp_threads(SimulationConfig(; omp_threads = 2)) == 2
    end
    withenv("OMP_NUM_THREADS" => "junk") do
        @test Nbody6Dynamics._effective_omp_threads(sim0) == Sys.CPU_THREADS
    end

    # Launch script: OMP_NUM_THREADS exported only for an explicit cap
    launch_dir = mktempdir()
    make_cfg(n) = Nbody6Config(
        InstallConfig(),
        BuildConfig(),
        SimulationConfig(; omp_threads = n),
        PostprocessConfig(),
        VisualizationConfig(),
        MergerPipelineConfig(),
    )
    args = (joinpath(launch_dir, "nbody6++"), "in.inp", "out1000", "err1000")
    script0 = read(Nbody6Dynamics._write_launch_script(launch_dir, args..., make_cfg(0)), String)
    @test !occursin("OMP_NUM_THREADS", script0)
    @test occursin("OMP_STACKSIZE", script0)
    script4 = read(Nbody6Dynamics._write_launch_script(launch_dir, args..., make_cfg(4)), String)
    @test occursin("export OMP_NUM_THREADS=4\n", script4)
    # The script stays the engine's parent: SIGTERM becomes a stop request,
    # the engine ignores SIGTERM, its pid is published, the end is re-raised.
    @test occursin("trap 'touch '$(launch_dir)/STOP'; interrupted=1' TERM", script0)
    @test occursin("( trap '' TERM; exec \$STDBUF '$(launch_dir)/nbody6++' < 'in.inp'", script0)
    @test occursin("echo \"\$pid\" > '$(launch_dir)/engine.pid'", script0)
    @test occursin("kill -s \"\$sig\" \$\$", script0)
    @test !occursin(r"^exec "m, script0)
    @test success(`sh -n $(joinpath(launch_dir, "_launch.sh"))`)

    # Paths with a quote and a space survive: the script stays valid shell.
    odd_args = (joinpath(launch_dir, "it's here", "nbody6++"), "in.inp", "out1000", "err1000")
    odd_script = Nbody6Dynamics._write_launch_script(launch_dir, odd_args..., make_cfg(0))
    @test success(`sh -n $odd_script`)

    # Reported thread count from the backend's start-up banner
    out_path = joinpath(launch_dir, "out1000")
    write(out_path, "header\n RANK:  0  OpenMP Number of Threads:  12\n ADJUST: ...\n")
    @test Nbody6Dynamics._reported_omp_threads(out_path) == 12
    write(out_path, "no banner here\n")
    @test Nbody6Dynamics._reported_omp_threads(out_path) === nothing
    @test Nbody6Dynamics._reported_omp_threads(joinpath(launch_dir, "absent")) === nothing
end

# =====================================================================

# Loggers for the watchdog tests: one records whether the engine was still
# running when the kill was reported, one fails on every record (a console
# whose pipe has closed).
struct _OrderLogger <: Base.CoreLogging.AbstractLogger
    proc::Base.Process
    running_at_report::Vector{Bool}
end
Base.CoreLogging.min_enabled_level(::_OrderLogger) = Base.CoreLogging.Warn
Base.CoreLogging.shouldlog(::_OrderLogger, args...) = true
Base.CoreLogging.catch_exceptions(::_OrderLogger) = false
function Base.CoreLogging.handle_message(l::_OrderLogger, level, msg, args...; kwargs...)
    push!(l.running_at_report, process_running(l.proc))
    return nothing
end

struct _ClosedPipeLogger <: Base.CoreLogging.AbstractLogger end
Base.CoreLogging.min_enabled_level(::_ClosedPipeLogger) = Base.CoreLogging.Debug
Base.CoreLogging.shouldlog(::_ClosedPipeLogger, args...) = true
Base.CoreLogging.handle_message(::_ClosedPipeLogger, args...; kwargs...) =
    throw(Base.IOError("write: broken pipe (EPIPE)", -32))

@testset "Restart bookkeeping" begin
    # Dump selection by time suffix
    d = mktempdir()
    for f in ("comm.1_0.0", "comm.2_2.0", "comm.1_4.0", "comm.1", "conf.3_1", "comm.2_x")
        touch(joinpath(d, f))
    end
    @test Nbody6Dynamics._dump_time("comm.1_12.5") == 12.5
    @test isnan(Nbody6Dynamics._dump_time("comm.1")) && isnan(Nbody6Dynamics._dump_time("conf.3_1"))
    @test Nbody6Dynamics._latest_dump(d) == "comm.1_4.0"
    @test Nbody6Dynamics._latest_dump(mktempdir()) === nothing
    # two names of one time whose files hold no readable time: the first in name order
    touch(joinpath(d, "comm.2_4.0"))
    @test Nbody6Dynamics._latest_dump(d) == "comm.1_4.0"

    # Restart input from an original merger input: KSTART=2, TCRIT as increment,
    # the first two namelists and the SSE/BSE/collision blocks READSE reads again
    orig = joinpath(d, "merger.inp")
    write(
        orig,
        "&INNBODY6\nKSTART=1,TCOMP=1E+08,TCRTP0=3600,isernb=40,iserreg=40,iserks=0 /\n\n" *
        "&ININPUT\nN=1957,NFIX=1,NCRIT=10,NRAND=7,NNBOPT=44,NRUN=1,NCOMM=10,\n" *
        "ETAI=0.02,ETAR=0.02,RS0=0.1415,DTADJ=0.5000,DELTAT=1.0000,TCRIT=5.00,QE=2.000E-04,RBAR=6.3,ZMBAR=0.6,\n" *
        "KZ(1:10)=1 -1 2 0 0 0 3 0 0 0\nKZ(11:20)=0 1 0 0 0 0 0 0 3 0\n" *
        "DTMIN=2.698E-05,RMIN=6.128E-04,ETAU=0.1,ECLOSE=1,GMIN=1.000E-06,GMAX=0.01,SMAX=1,\n" *
        "Level='C' /\n\n&INSSE /\n\n&INDATA\nALPHAS=2.35 /\n",
    )
    rin = joinpath(d, "restart.inp")
    Nbody6Dynamics._write_restart_inp(rin, orig, 3.0; tcrtp0 = 900.0)
    txt = read(rin, String)
    @test occursin("KSTART=2,TCOMP=1E+08,TCRTP0=900.0,isernb=40", txt)
    @test occursin("TCRIT=3.0,QE=2.000E-04", txt)
    @test occursin("KZ(11:20)=0 1 0 0 0 0 0 0 3 0", txt) && occursin("Level='C' /", txt)
    @test occursin("Level='C' /\n\n&INSSE /\n", txt) && !occursin("&INDATA", txt)
    @test !occursin("&INBSE", txt) && !occursin("&INCOLL", txt)
    @test_throws ArgumentError Nbody6Dynamics._write_restart_inp(rin, orig, 0.0)
    @test_throws ArgumentError Nbody6Dynamics._write_restart_inp(rin, orig, Inf)
    # Values the original input gives with a Fortran D exponent are replaced whole
    d_orig = joinpath(d, "d_exponent.inp")
    write(
        d_orig,
        replace(
            read(orig, String),
            "TCRTP0=3600" => "TCRTP0=3.6D+03",
            "TCRIT=5.00" => "TCRIT=1.5D+02",
        ),
    )
    d_txt = Nbody6Dynamics._restart_inp_text(d_orig, 3.0; tcrtp0 = 900.0)
    @test occursin("TCRTP0=900.0,isernb=40", d_txt) && occursin("TCRIT=3.0,QE=2.000E-04", d_txt)
    # with every digit of the value asked for
    @test occursin(
        "TCRTP0=1234.5678901,isernb=40",
        Nbody6Dynamics._restart_inp_text(d_orig, 3.0; tcrtp0 = 1234.5678901),
    )
    # The groups are read as the engine reads them (names in any case, entries over
    # several lines, comments and other text between the groups) and written as they
    # stood, with only the values asked for replaced
    forms = joinpath(d, "forms.inp")
    write(
        forms,
        "! a restart test: TCRIT=9, &ININPUT N=3 /\nRun note, N=3 KSTART=5\n" * replace(
            read(orig, String),
            "KSTART=1,TCOMP=1E+08,TCRTP0=3600," => "kstart=1,\nTCOMP=1E+08,tcrtp0\n=3600,",
            "&ININPUT\n" => "! the main input\n&ininput ",
            "TCRIT=5.00" => "tcrit=1.5d+02",
            "Level='C' /" => "Level = \"!\", /",
        ),
    )
    forms_txt = Nbody6Dynamics._restart_inp_text(forms, 3.0; tcrtp0 = 900.0)
    @test startswith(forms_txt, "&INNBODY6\nkstart=2,\nTCOMP=1E+08,tcrtp0\n=900.0,isernb=40")
    @test occursin("/\n\n&ininput N=1957,", forms_txt)
    @test occursin("tcrit=3.0,QE=2.000E-04", forms_txt)
    @test endswith(forms_txt, "Level = \"!\", /\n\n&INSSE /\n")
    @test Nbody6Dynamics._tcrit_of(forms) == 150.0
    @test Nbody6Dynamics._namelist_code("A='x!y'\nB=1 ! note") == "A='x\nB=1 "
    # One group as a READ finds it: behind a comment that names it, to its `/`; the
    # next READ starts on the line below
    scanned = "! &INCOLL fctorcl=9 /\nsee &INCOLL fctorcl=0.25 / tail &INCOLL fctorcl=7 /\nnext"
    block = Nbody6Dynamics._namelist_block(scanned, "INCOLL", 1, "test")
    @test block.text == "&INCOLL fctorcl=0.25 /"
    @test [(e.name, e.first, length(e.values)) for e in block.entries] == [("FCTORCL", 1, 1)]
    @test block.text[only(block.entries).values[1]] == "0.25"
    @test SubString(scanned, block.next) == "next"
    @test Nbody6Dynamics._namelist_block(scanned, "INCOLL", block.next, "test") === nothing
    # The search uses up the character at which a name fails to match: the `&` of a
    # second attempt, or a `!` that would start a comment otherwise
    find_group = Nbody6Dynamics._find_group
    @test find_group("x &incoll /", "INCOLL", 1) == (3, 10)
    @test find_group("&INCOLL", "INCOLL", 1) == (1, 8)
    @test find_group("&&INCOLL /", "INCOLL", 1) === nothing
    @test find_group("&IN&INCOLL /", "INCOLL", 1) === nothing
    @test find_group("&INCOLLX / &INCOLL= / \$INCOLL;", "INCOLL", 1) == (23, 30)
    @test find_group("&! &INCOLL /", "INCOLL", 1) == (4, 11)
    @test find_group("&INC! &INCOLL /", "INCOLL", 1) == (7, 14)
    @test find_group("! &INCOLL /\n&INCOLL /", "INCOLL", 1) == (13, 20)
    @test find_group("&INCOLL\f /", "INCOLL", 1) === nothing
    # letters are ASCII: the long s, the Kelvin sign and the dotless i are none of S, K, I
    @test find_group("&in\u017fse /", "INSSE", 1) === nothing
    @test find_group("&in\u212a /", "INK", 1) === nothing
    @test find_group("&\u0131ncoll /", "INCOLL", 1) === nothing
    # the character behind a name that matched is not used up when it is no separator
    @test find_group("&INCOLL&INCOLL /", "INCOLL", 1) == (8, 15)
    # An entry to be replaced that is not there once is refused
    changed(pairs...) = (write(forms, replace(read(orig, String), pairs...)); forms)
    restart_text = Nbody6Dynamics._restart_inp_text
    @test_throws r"no KSTART entry" restart_text(changed("KSTART=1," => ""), 3.0)
    @test_throws r"more than one TCRIT entry" restart_text(
        changed("QE=2.000E-04" => "QE=2.000E-04,TCRIT=9.0"),
        3.0,
    )
    @test_throws r"no TCRTP0 entry" restart_text(changed("TCRTP0=3600," => ""), 3.0; tcrtp0 = 900.0)
    @test occursin("KSTART=2,TCOMP=1E+08,isernb=40", restart_text(forms, 3.0))
    # A group that holds anything outside the grammar and the engine's variable lists
    # is refused, wherever that stands
    for (old, new, reason) in (
        ("TCRIT=5.00", "TCRIT=", r"an entry without a value"),
        ("TCRIT=5.00", "TCRIT=1*5.00", r"not read as a namelist entry"),
        ("TCRIT=5.00", "TCRIT=1.5q+02", r"not read as a namelist entry"),
        ("TCRIT=5.00", "TCRIT=1.5+02", r"not read as a namelist entry"),
        ("TCRIT=5.00", "TCRIT=5.00,TCRIT=Inf", r"not read as a namelist entry"),
        ("TCRIT=5.00", "TCRIT(1)=5.00", r"a subscript on a scalar"),
        ("TCRIT=5.00", "TCRIT=5.00 6.00", r"takes one value"),
        ("TCRIT=5.00,", "TCRIT=5.00,,", r"a value left out"),
        ("RBAR=6.3", "RBAR=6.3d0x", r"not read as a namelist entry"),
        ("NFIX=1", "NFIX=1.0", r"no integer of the variable"),
        ("NRAND=7", "NRAND=2147483648", r"outside the range of 32 bits"),
        ("NRAND=7", "NRAND=-2147483649", r"outside the range of 32 bits"),
        ("NFIX=1,", "NFIX=1\u00a0", r"not read as a namelist entry"),
        ("NFIX=1,", "NFIX=1\f", r"not read as a namelist entry"),
        ("NFIX=1", "NFIX\v=1", r"not read as a namelist entry"),
        ("NFIX=1,", "NFIX=1\r", r"a carriage return without a line feed"),
        ("NFIX=1", "NFIX\r=1", r"not read as a namelist entry"),
        ("Level='C'", "Level='C\r'", r"not read as a namelist entry"),
        ("KZ(1:10)=1 -1", "KZ(1:10)=1\n,-1", r"a value left out"),
        ("KZ(1:10)=1 -1", "KZ(1:10)=1\r\n ,-1", r"a value left out"),
        ("NFIX=1,", "NFIX=1, ! fixed\n", r"holds a comment"),
        ("NFIX=1,", "NFIX=1,TCRI=2.0,", r"no variable of the group"),
        ("isernb=40", "isernb='40'", r"no integer of the variable"),
        ("iserks=0 /", "iserks=0 &END", r"not read as a namelist entry"),
        ("KZ(1:10)=", "KZ(:10)=", r"not read as a namelist entry"),
        ("KZ(1:10)=", "KZ (1:10)=", r"not read as a namelist entry"),
        ("KZ(1:10)=1 -1", "KZ(1:10)=1,,-1", r"a value left out"),
        (
            "KZ(1:10)=1 -1 2 0 0 0 3 0 0 0",
            "KZ(1:10)=1 -1 2 0 0 0 3 0 0 0 4",
            r"more values than options",
        ),
        ("KZ(11:20)=", "KZ(41:60)=", r"a subscript outside the 50 options"),
        ("KZ(11:20)=", "KZ(99999999999999999999)=", r"a subscript outside the 50 options"),
        ("KZ(11:20)=", "KZ(11:99999999999999999999)=", r"a subscript outside the 50 options"),
        ("Level='C'", "Level=C", r"not read as a namelist entry"),
        ("Level='C'", "Level='C\n'", r"not read as a namelist entry"),
        ("Level='C'", "Level=1", r"no string of the variable"),
        ("&INNBODY6\n", "&INNBODY6, , ", r"a value left out"),
        ("&INNBODY6", "\$INNBODY6", r"opens with \$ in place of &"),
        ("&INNBODY6", "&&INNBODY6", r"no &INNBODY6 block"),
        ("iserks=0 /\n\n&ININPUT", "iserks=0 / &ININPUT", r"no &ININPUT block below"),
        ("&INSSE /", "&INSSE mxns0=2.5 &END", r"&INSSE block of .* not read as a namelist entry"),
        ("&INSSE /", "&INSSE fctorcl=0.5 /", r"&INSSE block of .* no variable of the group"),
    )
        @test_throws reason restart_text(changed(old => new), 3.0)
    end
    @test_throws r"&ININPUT block of .* is not ended by /" restart_text(
        changed(r"Level='C' /.*"s => "Level='C'"),
        3.0,
    )
    # The stellar groups are those the engine's READs reach, one behind the other; a
    # group behind one that is missing, before the one read ahead of it, or on the
    # line of the `/` before it is not read by the engine and is left out
    stellar = "&INSSE mxns0=2.5 /\n\n&INBSE\nkicktype=-2,bhspinfl=4 /\n\n&INCOLL fctorcl=0.25 /\n"
    with_stellar(text) = changed("&INSSE /\n" => text)
    @test endswith(restart_text(with_stellar(stellar), 3.0), "Level='C' /\n\n" * stellar)
    for (written, read_by_the_engine) in (
        "&INBSE alphac=3.0 /\n\n&INCOLL fctorcl=0.25 /\n" => "",
        "&INBSE alphac=3.0 /\n&INSSE mxns0=2.5 /\n&INCOLL fctorcl=0.25 /\n" => "\n\n&INSSE mxns0=2.5 /",
        "&INCOLL fctorcl=0.25 /\n&INSSE mxns0=2.5 /\n&INBSE alphac=3.0 /\n" => "\n\n&INSSE mxns0=2.5 /\n\n&INBSE alphac=3.0 /",
        "&INSSE mxns0=2.5 / &INBSE alphac=3.0 /\n&INCOLL fctorcl=0.25 /\n" => "\n\n&INSSE mxns0=2.5 /",
        "&INSSE mxns0=2.5 /\n&INSSE mxns0=9.5 /\n" => "\n\n&INSSE mxns0=2.5 /",
    )
        @test endswith(
            restart_text(with_stellar(written), 3.0),
            "Level='C' /" * read_by_the_engine * "\n",
        )
    end
    # A termination time or a span that is not a positive finite number
    for bad in (Inf, NaN, 0.0, -5)
        @test_throws ArgumentError restart_text(orig, 3.0; tcrtp0 = bad)
    end
    @test_throws ArgumentError restart_text(orig, big"1e400")
    @test_throws ArgumentError restart_text(orig, NaN)
    # Option overrides: the value alone is replaced, where it stands. The values of an
    # entry go to consecutive options from its first index on, whatever its form
    first_line = "KZ(1:10)=1 -1 2 0 0 0 3 0 0 0"
    second_line = "KZ(11:20)=0 1 0 0 0 0 0 0 3 0"
    @test occursin("KZ(1:10)=1 -1 2 0 0 0 3 5 0 0\n", restart_text(orig, 3.0; kz = Dict(8 => 5)))
    for (written, overrides, result) in (
        (
            first_line => "kz(01:10) = 1,-1,2,0,0,0,3,0,0,0,",
            Dict(3 => 7, 10 => 4),
            "kz(01:10) = 1,-1,7,0,0,0,3,0,0,4,\n",
        ),
        (
            second_line => "KZ(11)=0 1 0 0 0 0 0 0 3 0",
            Dict(15 => 6),
            "KZ(11)=0 1 0 0 6 0 0 0 3 0\n",
        ),
        (second_line => "KZ(11:20)=0 1 0 0 0", Dict(15 => 6), "KZ(11:20)=0 1 0 0 6\n"),
        (
            second_line => second_line * "\nKZ(15)=2",
            Dict(8 => 5, 20 => 1),
            "3 5 0 0\nKZ(11:20)=0 1 0 0 0 0 0 0 3 1\nKZ(15)=2\n",
        ),
        (
            first_line *
            "\n" *
            second_line => "KZ=1 -1 2 0 0 0 3 0 0 0\n 0 1 0 0 0 0 0 0 3 0\nKZ(25)=1",
            Dict(15 => 6, 25 => 4),
            "KZ=1 -1 2 0 0 0 3 0 0 0\n 0 1 0 0 6 0 0 0 3 0\nKZ(25)=4\n",
        ),
    )
        @test occursin(result, restart_text(changed(written), 3.0; kz = overrides))
    end
    # An option that one entry alone does not assign is refused
    for other in (
        "KZ(15)=2",
        "KZ(011:20)=0 1 0 0 0 0 0 0 3 0",
        "KZ(13)=1 1 1",
        "KZ=1 -1 2 0 0 0 3 0 0 0 0 1 0 0 0",
    )
        doubled = changed(second_line => second_line * "\n" * other)
        @test_throws r"more than one entry in .* assigns KZ\(15\)" restart_text(
            doubled,
            3.0;
            kz = Dict(15 => 6),
        )
    end
    @test_throws r"no entry in .* assigns KZ\(16\)" restart_text(
        changed(second_line => "KZ(11:20)=0 1 0 0 0"),
        3.0;
        kz = Dict(16 => 1),
    )
    @test_throws r"no entry in .* assigns KZ\(45\)" restart_text(orig, 3.0; kz = Dict(45 => 1))
    @test_throws r"restart: must not set KZ\(2\) ≥ 2" restart_text(orig, 3.0; kz = Dict(2 => 2))
    # ... and from the input itself, when no override replaces it; the first launch says so
    kz2_input = changed(first_line => "KZ(1:10)=1 2 2 0 0 0 3 0 0 0")
    @test Nbody6Dynamics._input_kz(kz2_input, 2) == 2 && Nbody6Dynamics._input_kz(orig, 2) == -1
    @test_throws r"sets KZ\(2\) = 2" Nbody6Dynamics._refuse_input_kz2(kz2_input, nothing)
    @test Nbody6Dynamics._refuse_input_kz2(kz2_input, Dict(2 => 1)) === nothing
    @test Nbody6Dynamics._refuse_input_kz2(orig, nothing) === nothing
    # its form is one the package writes from; the first launch warns about the value itself
    @test Nbody6Dynamics._restart_refusal(kz2_input) == ""
    # two entries assign KZ(2): the engine's READ keeps the last
    kz2_twice = changed(first_line => first_line * "\nKZ(2)=2")
    @test Nbody6Dynamics._input_kz(kz2_twice, 2) == 2
    @test_throws r"sets KZ\(2\) = 2" Nbody6Dynamics._refuse_input_kz2(kz2_twice, nothing)
    # An override is an INTEGER of the engine: negative values are options (KZ(27) = -1)
    negative = restart_text(orig, 3.0; kz = Dict(17 => -1, 8 => typemax(Int32)))
    @test occursin(
        "KZ(1:10)=1 -1 2 0 0 0 3 2147483647 0 0\nKZ(11:20)=0 1 0 0 0 0 -1 0 3 0\n",
        negative,
    )
    @test occursin(
        "KZ(1:10)=-2147483648 -1 2 0",
        restart_text(orig, 3.0; kz = Dict(1 => typemin(Int32))),
    )
    # a Bool is the integer it stands for
    @test occursin(
        "KZ(11:20)=0 0 0 0 0 0 1 0 3 0\n",
        restart_text(orig, 3.0; kz = Dict(17 => true, 12 => false)),
    )
    for beyond in (2_147_483_648, -2_147_483_649)
        @test_throws r"KZ\(8\) = .* value of 32 bits" restart_text(
            orig,
            3.0;
            kz = Dict(8 => beyond),
        )
    end
    # Between two values of an entry a comma stands on the line of the value before it;
    # line ends alone, and behind the comma, separate as blanks do
    @test occursin(
        "KZ(1:10)=1 -1\n 2,\n\n0\r\n0 0 3 5 0 0\n",
        restart_text(
            changed(first_line => "KZ(1:10)=1 -1\n 2,\n\n0\r\n0 0 3 0 0 0"),
            3.0;
            kz = Dict(8 => 5),
        ),
    )
    # Non-default values survive, in the engine's read order
    write(
        orig,
        replace(
            read(orig, String),
            "&INSSE /\n" => "&INSSE /\n\n&INBSE\nkicktype=-2,bhspinfl=4 /\n\n&INCOLL fctorcl=0.25 /\n",
        ),
    )
    Nbody6Dynamics._write_restart_inp(rin, orig, 3.0)
    txt = read(rin, String)
    i_in = findfirst("&ININPUT", txt)
    i_se = findfirst("&INSSE /", txt)
    i_bse = findfirst("&INBSE\nkicktype=-2,bhspinfl=4 /", txt)
    i_coll = findfirst("&INCOLL fctorcl=0.25 /", txt)
    @test all(!isnothing, (i_in, i_se, i_bse, i_coll))
    @test first(i_in) < first(i_se) < first(i_bse) < first(i_coll)
    @test !occursin("&INDATA", txt)

    # RUN_INFO segments accumulate across launches
    run_dir = mktempdir()
    out_dir = joinpath(run_dir, "output")
    mkpath(out_dir)
    write(joinpath(out_dir, "out1000"), "x\n")
    cfg_r = Nbody6Config(
        InstallConfig(),
        BuildConfig(),
        SimulationConfig(),
        PostprocessConfig(),
        VisualizationConfig(),
        MergerPipelineConfig(),
    )
    seg(i, kind, el) = Dict{String,Any}(
        "index" => i,
        "kind" => kind,
        "elapsed_seconds" => el,
        "dump" => kind == "restart" ? "comm.1_4.0" : "",
    )
    Nbody6Dynamics._write_run_summary(
        cfg_r,
        run_dir,
        "r1",
        joinpath(out_dir, "out1000"),
        out_dir,
        10.0;
        input_file = "merger.inp",
        segment = seg(1, "initial", 10.0),
    )
    @test Nbody6Dynamics._segment_count(joinpath(run_dir, "RUN_INFO.toml")) == 1
    Nbody6Dynamics._write_run_summary(
        cfg_r,
        run_dir,
        "r1",
        joinpath(out_dir, "out1000"),
        out_dir,
        5.0;
        input_file = "restart.inp",
        segment = seg(2, "restart", 5.0),
    )
    info = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
    @test info["run"]["segments"] == 2
    @test info["run"]["input_file"] == "merger.inp"   # original kept across restarts
    @test info["run"]["elapsed_seconds"] == 15.0
    @test length(info["segments"]) == 2 && info["segments"][2]["dump"] == "comm.1_4.0"

    # Launch script append mode for restarts
    args = (joinpath(run_dir, "nbody6++"), "in.inp", "out1000", "err1000")
    s_app =
        read(Nbody6Dynamics._write_launch_script(run_dir, args..., cfg_r; append = true), String)
    @test occursin(">> 'out1000' 2>> 'err1000'", s_app)
    s_new = read(Nbody6Dynamics._write_launch_script(run_dir, args..., cfg_r), String)
    @test occursin("> 'out1000' 2> 'err1000'", s_new) && !occursin(">>", s_new)

    # Signal terminations are recorded as negative signal numbers
    p_sig = run(`sleep 5`; wait = false)
    kill(p_sig)
    wait(p_sig)
    @test Nbody6Dynamics._exit_status(p_sig) == -15
    p_ok = run(`true`)
    @test Nbody6Dynamics._exit_status(p_ok) == 0

    # Start-up watchdog: stdout progress detection and termination of a stalled process
    wd_out = joinpath(run_dir, "wd_out1000")
    write(wd_out, " ADJUST:  TIME    0.00000E+00  T[Myr]   0.000E+00  Q   0.450E+00\n")
    @test !Nbody6Dynamics._adjust_advanced(wd_out)
    write(
        wd_out,
        read(wd_out, String) * " ADJUST:  TIME    5.00000E-01  T[Myr]   0.338E+01  Q   0.457E+00\n",
    )
    @test Nbody6Dynamics._adjust_advanced(wd_out)
    @test !Nbody6Dynamics._adjust_advanced(joinpath(run_dir, "absent"))
    stalled = run(`sleep 30`; wait = false)
    wd = Nbody6Dynamics._start_startup_watchdog(joinpath(run_dir, "absent"), stalled, 1.0)
    wait(stalled)
    wait(wd.task)
    @test wd.fired[] && !process_running(stalled)
    @test Nbody6Dynamics._exit_status(stalled) == -15
    fine = run(`sleep 2`; wait = false)
    wd2 = Nbody6Dynamics._start_startup_watchdog(wd_out, fine, 30.0)
    wait(wd2.task)
    @test !wd2.fired[]
    wd2.stop[] = true
    wait(fine)

    # The kill precedes its report: with the console gone, a report that
    # fails must not leave the engine running (an orphaned pipeline of
    # 2026-09-25 ran its engine for 13 h after the watchdog had fired).
    stalled_o = run(`sleep 30`; wait = false)
    order = _OrderLogger(stalled_o, Bool[])
    wd_o = Base.CoreLogging.with_logger(order) do
        Nbody6Dynamics._start_startup_watchdog(joinpath(run_dir, "absent"), stalled_o, 1.0)
    end
    wait(stalled_o)
    wait(wd_o.task)
    @test wd_o.fired[] && !process_running(stalled_o)
    @test order.running_at_report == [false]
    # A console whose pipe has closed is absorbed by the resilient sink.
    resilient = Nbody6Dynamics._ResilientLogger(_ClosedPipeLogger())
    @test Base.CoreLogging.with_logger(resilient) do
        @warn "nobody listens"
        true
    end
    @test_throws Base.IOError Base.CoreLogging.with_logger(_ClosedPipeLogger()) do
        @warn "nobody listens"
    end
    # An interrupt landing in a helper task is handed to the task waiting on
    # the engine, whose handler terminates it; the helper survives.
    stalled_i = run(`sleep 30`; wait = false)
    wd_i = Nbody6Dynamics._start_startup_watchdog(
        joinpath(run_dir, "absent"),
        stalled_i,
        60.0;
        interrupt_to = current_task(),
    )
    @async (sleep(0.5); schedule(wd_i.task, InterruptException(); error = true))
    @test_throws InterruptException wait(stalled_i)
    Nbody6Dynamics._terminate(stalled_i; grace = 5.0)
    wait(wd_i.task)
    @test !process_running(stalled_i) && !istaskfailed(wd_i.task)

    # restart_simulation refuses runs without the bookkeeping it needs
    @test_throws ErrorException restart_simulation(mktempdir(); tcrit_extra = 1.0)
end

# =====================================================================

@testset "Segment status and record" begin
    # Engine stdout as printed at a normal end, an energy halt and a stop request
    S_END =
        "         END RUN    TIME[Myr] =  261.31  TOFF/TIME/TTOT=      0.00000000" *
        "     40.00000000     40.00000000  CPUTOT =    1.0  ERRTOT =-4.70618D-03" *
        "  DETOT = 7.54813D-03\n"
    S_HALT = "\n         CALCULATIONS HALTED * * *\n"
    S_STOP =
        "         TERMINATION BY MANUAL INTERVENTION\n" *
        "  MYDUMP    13.390625000000000      13.4                         228 comm.1_13.4" *
        "                \n" *
        "  W MYDUMP J,II,NPARTMP=         228           1     1572864      524288" *
        "         600        2048          22         600         200          10" *
        "          10       100\n" *
        "  NA-NS=          85         168         530        1203          24         132" *
        "          99          60         216      320000       63488       90112\n" *
        "\n" *
        "\n" *
        "         COMMON SAVED AT TOFF/TIME/TTOT =  0.00000000E+00  TCOMP =  1.33906250E+01" *
        "  CPUTOT =  1.33906250E+01  ERRTOT =   169.68931  DETOT =     5.57674\n"
    S_ADJ(t) =
        " ADJUST:  TIME    $(t)  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00" *
        " DELTA   0.000E+00 DETOT   0.000E+00 E  -2.500E-01 EKIN   2.500E-01 POT   5.000E-01 ETIDE   0.000E+00 ETOT  -2.500E-01\n"
    P1 =
        "  MYDUMP    10.000000000000000      10.0                         221 comm.2_10.0" *
        "                \n"
    P2 =
        "  MYDUMP    10.500000000000000      10.5                         222 comm.2_10.5" *
        "                \n"
    dir = mktempdir()
    f = joinpath(dir, "out1000")
    absent = joinpath(dir, "absent")

    # Tail window and offset bound
    tail = Nbody6Dynamics._stdout_tail
    @test tail(absent) == ""
    big = joinpath(dir, "big")
    write(big, "x"^100_000 * "END")
    @test tail(big; offset = filesize(big)) == ""
    @test tail(big; offset = filesize(big) + 10) == ""
    t_big = tail(big)
    @test length(t_big) == 65536 && endswith(t_big, "END")
    @test tail(big; offset = filesize(big) - 2) == "ND"

    # Classification of a finished segment
    status_of(text; kw...) = (write(f, text); Nbody6Dynamics._segment_status(f; kw...))
    adj1 = S_ADJ("1.00000E+00")
    @test status_of(adj1 * S_END) == "completed"
    @test status_of(adj1 * S_HALT) == "halted"
    @test status_of(adj1 * S_STOP) == "stopped"
    @test status_of(adj1; exit_status = -9) == "killed"
    @test status_of(adj1; exit_status = 2) == "failed"
    @test status_of(adj1; exit_status = 0) == "failed"
    @test status_of(adj1; exit_status = nothing) == "killed"
    @test status_of(adj1 * S_END; watchdog = true) == "watchdog"
    common_saved = last(split(S_STOP, "\n"; keepempty = false)) * "\n"
    @test startswith(lstrip(common_saved), "COMMON SAVED AT")
    @test status_of(common_saved) == "stopped"
    # An END RUN of an earlier segment does not count
    write(f, adj1 * S_END * S_ADJ("2.00000E+00"))
    off = sizeof(adj1 * S_END)
    @test Nbody6Dynamics._segment_status(f; offset = off, exit_status = -15) == "killed"
    @test !Nbody6Dynamics._run_completed(f; offset = off)
    @test Nbody6Dynamics._run_completed(f)
    # A deferred end (a subsystem still active) is not the end of the run
    deferred = "\n         END RUN DEFERRED   TTOT =  1.00000000E+00  NSUB =  1\n"
    @test status_of(adj1 * deferred; exit_status = -9) == "killed"
    @test (write(f, adj1 * deferred); !Nbody6Dynamics._run_completed(f))
    @test status_of(adj1 * deferred * S_ADJ("1.10000E+00") * S_END) == "completed"

    # Start-up progress from the offset on
    write(f, S_ADJ("0.00000E+00"))
    @test !Nbody6Dynamics._adjust_advanced(f)
    write(f, adj1 * S_ADJ("0.00000E+00"))
    @test !Nbody6Dynamics._adjust_advanced(f; offset = sizeof(adj1))
    @test Nbody6Dynamics._adjust_advanced(f)

    # Dump lines: exact time, file name, end of line
    write(f, S_ADJ("1.30000E+01") * S_STOP)
    mk = Nbody6Dynamics._dump_markers(f)
    @test length(mk) == 1                     # the W MYDUMP line is not a dump
    @test mk[1].file == "comm.1_13.4" && mk[1].time_nb == 13.390625
    @test endswith(read(f, String)[1:mk[1].line_end], "comm.1_13.4                \n")
    write(f, P1 * P2)
    mk2 = Nbody6Dynamics._dump_markers(f)
    @test [m.file for m in mk2] == ["comm.2_10.0", "comm.2_10.5"]
    @test [m.time_nb for m in mk2] == [10.0, 10.5]
    mk3 = Nbody6Dynamics._dump_markers(f; offset = sizeof(P1))
    @test length(mk3) == 1 && mk3[1].line_end == filesize(f)
    @test isempty(Nbody6Dynamics._dump_markers(absent))

    # Dump written at a stop request
    write(f, S_STOP)
    @test Nbody6Dynamics._stop_dump(f) == "comm.1_13.4"
    write(f, P1 * P2)
    @test Nbody6Dynamics._stop_dump(f) == ""
    write(f, P1 * P2 * "\n         TERMINATION BY MANUAL INTERVENTION\n" * common_saved)
    @test Nbody6Dynamics._stop_dump(f) == ""
    # At its run-time limit the engine prints no stop line: the comm.1 dump that
    # COMMON SAVED AT follows, and no other (a restart's first dump, a checkpoint)
    S_LIMIT = S_STOP[(findfirst('\n', S_STOP) + 1):end]
    P0 = replace(P1, "comm.2_10.0" => "comm.1_10.0")
    write(f, P0 * S_ADJ("1.30000E+01") * S_LIMIT)
    @test status_of(read(f, String)) == "stopped"
    @test Nbody6Dynamics._stop_dump(f) == "comm.1_13.4"
    @test Nbody6Dynamics._stop_dump(f; offset = sizeof(P0)) == "comm.1_13.4"
    write(f, P0 * S_ADJ("1.05000E+01"))
    @test Nbody6Dynamics._stop_dump(f) == ""
    write(f, P0 * P2 * common_saved)
    @test Nbody6Dynamics._stop_dump(f) == ""
    write(f, S_LIMIT * P0 * S_ADJ("1.40000E+01"))
    @test Nbody6Dynamics._stop_dump(f; offset = sizeof(S_LIMIT)) == ""

    # Time of the last adjustment
    write(f, S_ADJ("1.30000E+01") * S_STOP)
    @test Nbody6Dynamics._last_adjust_time(f) == 13.0
    write(f, "")
    @test isnan(Nbody6Dynamics._last_adjust_time(f))

    # Record life cycle: opened at launch, completed or closed at exit
    run_dir = mktempdir()
    out_dir = joinpath(run_dir, "output")
    mkpath(out_dir)
    stdout_path = joinpath(out_dir, "out1000")
    write(stdout_path, "x\n")
    cfg_r = Nbody6Config(
        InstallConfig(),
        BuildConfig(),
        SimulationConfig(),
        PostprocessConfig(),
        VisualizationConfig(),
        MergerPipelineConfig(),
    )
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    parse_info() = Nbody6Dynamics.TOML.parsefile(info_path)
    Nbody6Dynamics._open_segment(
        run_dir,
        "r1",
        Dict{String,Any}("index" => 1, "kind" => "initial", "status" => "running", "pid" => 1);
        input_file = "merger.inp",
    )
    @test isfile(info_path)
    info = parse_info()
    @test info["run"]["status"] == "running" && info["run"]["segments"] == 1
    @test info["run"]["input_file"] == "merger.inp"
    @test info["segments"][1]["status"] == "running"
    Nbody6Dynamics._write_run_summary(
        cfg_r,
        run_dir,
        "r1",
        stdout_path,
        out_dir,
        10.0;
        input_file = "merger.inp",
        segment = Dict{String,Any}(
            "index" => 1,
            "kind" => "initial",
            "status" => "stopped",
            "elapsed_seconds" => 10.0,
        ),
    )
    info = parse_info()
    @test length(info["segments"]) == 1 && info["segments"][1]["status"] == "stopped"
    @test info["run"]["status"] == "stopped"
    Nbody6Dynamics._open_segment(
        run_dir,
        "r1",
        Dict{String,Any}("index" => 2, "kind" => "restart", "status" => "running");
        input_file = "restart.inp",
    )
    info = parse_info()
    @test length(info["segments"]) == 2
    @test info["run"]["input_file"] == "merger.inp" && info["run"]["status"] == "running"
    first_segment = info["segments"][1]
    @test Nbody6Dynamics._close_segment(
        run_dir,
        2;
        status = "killed",
        exit_status = -9,
        elapsed = 3.21,
        t_end = 7.5,
    )
    info = parse_info()
    s2 = info["segments"][2]
    @test s2["status"] == "killed" && s2["completed"] == false && s2["exit_status"] == -9
    @test s2["elapsed_seconds"] == 3.2 && s2["t_end"] == 7.5
    @test info["run"]["status"] == "killed"
    @test info["segments"][1] == first_segment
    @test !Nbody6Dynamics._close_segment(run_dir, 9; status = "killed")
    @test !Nbody6Dynamics._close_segment(mktempdir(), 1; status = "killed")

    # Watchdog and completion monitor read only the segment's own stdout
    mon_file = joinpath(mktempdir(), "out1000")
    write(mon_file, adj1 * S_END)
    p = run(`sleep 30`; wait = false)
    mon = Nbody6Dynamics._start_completion_monitor(mon_file, p, 1.0; offset = filesize(mon_file))
    sleep(3)
    @test process_running(p) && !mon.fired[]
    mon.stop[] = true
    kill(p)
    wait(p)
    w = run(`sleep 30`; wait = false)
    wd = Nbody6Dynamics._start_startup_watchdog(mon_file, w, 1.0; offset = filesize(mon_file))
    wait(w)
    wait(wd.task)
    @test wd.fired[] && !process_running(w)
end

# =====================================================================

@testset "Engine build limits" begin
    dir = mktempdir()
    inp(n, nnbopt, nbin0) = begin
        path = joinpath(dir, "merger.inp")
        write(
            path,
            "&INNBODY6\nKSTART=1,TCOMP=1E+08,TCRTP0=3600,isernb=40,iserreg=40,iserks=0 /\n\n" *
            "&ININPUT\nN=$(n),NFIX=1,NCRIT=10,NRAND=11,NNBOPT=$(nnbopt),NRUN=1,NCOMM=1,\n" *
            "ETAI=0.02,ETAR=0.02,RS0=0.2861,DTADJ=0.5,DELTAT=1,TCRIT=40.00,QE=2.000E-04 /\n\n" *
            "&INSSE /\n\n&INBSE /\n\n&INCOLL /\n\n" *
            "&INDATA\nALPHAS=2.35,BODY1=50,BODYN=0.1,NBIN0=$(nbin0),NHI0=0,ZMET=0.001 /\n",
        )
        path
    end
    @test Nbody6Dynamics._input_sizes(inp(1960, 44, 0)) == (n = 1960, nnbopt = 44, nbin0 = 0)
    @test Nbody6Dynamics._input_sizes(inp(50000, 224, 12500)) ==
          (n = 50000, nnbopt = 224, nbin0 = 12500)
    no_binaries = joinpath(dir, "single.inp")
    write(no_binaries, "&ININPUT\nN=1000,NFIX=1,NNBOPT=40,NRUN=1 /\n")
    @test Nbody6Dynamics._input_sizes(no_binaries) == (n = 1000, nnbopt = 40, nbin0 = 0)
    # A header comment that states the particle number in words is not read
    commented = joinpath(dir, "commented.inp")
    write(
        commented,
        "!   N = 100 000, King W0 = 6, NNBOPT = 7, NBIN0 = 3\n" *
        "&ININPUT\nN=100000,NFIX=1,NNBOPT=80,NRUN=1 /\n&INDATA\nNBIN0=2500,NHI0=0 /\n",
    )
    @test Nbody6Dynamics._input_sizes(commented) == (n = 100000, nnbopt = 80, nbin0 = 2500)
    unreadable = joinpath(dir, "other.inp")
    write(unreadable, "&ININPUT\nNFIX=1,NRUN=1 /\n")
    @test Nbody6Dynamics._input_sizes(unreadable) === nothing
    # The sizes are those the engine reads from &ININPUT: names in either case, of an
    # entry that stands twice the last, and nothing that stands outside the group
    as_read = joinpath(dir, "as_read.inp")
    sizes_of(text) = (write(as_read, text); Nbody6Dynamics._input_sizes(as_read))
    head = "&INNBODY6 KSTART=1,TCOMP=1E+08,TCRTP0=3600 /\n"
    @test sizes_of(head * "&ininput n=1000,nnbopt=40,Tcrit=5.0 /\n&indata nbin0=25 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 25)
    @test sizes_of(head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0,N=2000 /\n") ==
          (n = 2000, nnbopt = 40, nbin0 = 0)
    @test sizes_of(
        "Run note: N=10 NNBOPT=5\n" * head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0 /\n",
    ) == (n = 1000, nnbopt = 40, nbin0 = 0)
    @test sizes_of(head * "&ININPUT NNBOPT=40,TCRIT=5.0 /\n&INSSE /\nN=7\n") === nothing
    # The groups behind &ININPUT have no part in it: a comment in one of them, which a
    # restart refuses, leaves the sizes to the reading of the group
    noted = "Notes: n = 2 per binary, nnbopt = 1\n" * head
    @test sizes_of(
        noted * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0 /\n&INSSE mxns0=2.5 ! NS mass\n /\n",
    ) == (n = 1000, nnbopt = 40, nbin0 = 0)
    # An input the package does not read group by group is searched by name, in either
    # case, within the group: a note before the groups is not read, nor an entry behind
    # the `/`, which gfortran does not assign (NNBOPT stays unset there). A size that is
    # no integer is not taken by its leading digits
    @test sizes_of(noted * "&ININPUT N=1000, ! bodies\nNNBOPT=40,TCRIT=5.0 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 0)
    @test sizes_of(noted * "&ININPUT N=1000, ! bodies\nTCRIT=5.0 /\nnnbopt=3\n") === nothing
    for ending in ("&END", "\$END", "&end")
        @test sizes_of(noted * "&ININPUT N=1000, ! bodies\nTCRIT=5.0 $ending\nnnbopt=3\n") ===
              nothing
    end
    # an `&` inside a word of a note opens no group
    @test sizes_of(
        "R&D note: nbin0 = 9\n" *
        head *
        "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0 /\n&INDATA NBIN0=25 /\n",
    ) == (n = 1000, nnbopt = 40, nbin0 = 25)
    @test sizes_of(
        "nbin0 = 9 in the notes\n" *
        head *
        "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0 /\n&INDATA NBIN0=25 /\n",
    ) == (n = 1000, nnbopt = 40, nbin0 = 25)
    # NBIN0 is searched in its own group, as gfortran's reader takes the group: the header
    # an `&` or `\$` behind any character, the end a `/`, `&END` or `\$END` whatever follows
    # the END, of two entries the last. The expectations are those of gfortran 16.2.1 on
    # these inputs, read as the engine reads them (LEVEL = '0': &INDATA behind &ININPUT)
    level0 = head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0,LEVEL='0' /\n"
    glued =
        "nbin0 = 9 in the notes\nx&INNBODY6 KSTART=1 /\n" *
        "x&ININPUT N=1000,NNBOPT=40,TCRIT=5.0,LEVEL='0' /\nx&INDATA NBIN0=25 /\n"
    for (text, nbin0) in (
        (glued, 25),
        ("files in \$HOME, nbin0 = 9\n" * level0 * "&INDATA NBIN0=25 /\n", 25),
        (level0 * "&INDATA BODY1=20.0, ! NBIN0=9\nNBIN0=25 /\n", 25),
        (level0 * "&INDATA NBIN0=25,BODY1=20.0,NBIN0=30 /\n", 30),
        (level0 * "&INDATA NBIN0=1*25 /\n", 25),
        ("Binaries: NBIN0 in &INDATA (below)\n" * level0 * "&INDATA NBIN0=25 /\n", 25),
        (level0 * "&INDATA(old) NBIN0=9 /\n&INDATA NBIN0=25 /\n", 25),
        # a null value; a group on the line on which &ININPUT ends, where the next READ
        # does not start; a header the reader's search uses up
        (level0 * "&INDATA NBIN0=1* /\n", 0),
        (head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0,LEVEL='0' / &INDATA NBIN0=25 /\n", 0),
        (level0 * "&&INDATA NBIN0=25 /\n", 0),
        (level0 * "&IN&INDATA NBIN0=25 /\n", 0),
        (level0 * "&INDATA BODY1=20.0 /\nNBIN0=9\n", 0),
        (level0 * "&INDATA BODY1=20.0 /\n&INSCALE Q=0.5 /\nNBIN0=9\n", 0),
        (level0 * "&INDATA BODY1=20.0 &END\nNBIN0=9\n", 0),
        (level0 * "&INDATA BODY1=20.0 &ENDDATA\nNBIN0=9\n", 0),
        (level0 * "NBIN0=9\n", 0),
    )
        @test sizes_of(text) == (n = 1000, nnbopt = 40, nbin0 = nbin0)
    end
    # A name without a number behind it is no entry: a null value, with a count or without,
    # also before a name in E or D, which is no exponent. The `!` of `&! …` starts no comment
    # for the reader's search; a comment line still hides a group. A number with the `&END`
    # of the group glued to it is not assigned, one before `/`, `;`, a comment or the end of
    # the text is; a count and its value stand together. The expectations are those of
    # gfortran 16.2.1 on these inputs, as above
    for (text, nbin0) in (
        (level0 * "&INDATA NBIN0=25, NBIN0=1* EPOCH0=0.0 /\n", 25),
        (level0 * "&INDATA NBIN0=25, NBIN0= EPOCH0=0.0 /\n", 25),
        (level0 * "&INDATA NBIN0=25, NBIN0=EPOCH0=0.0 /\n", 25),
        (level0 * "&INDATA NBIN0=25, NBIN0=1* DTPLOT=1.0 /\n", 25),
        (level0 * "&INDATA NBIN0=1* EPOCH0=0.0 /\n", 0),
        (level0 * "&! &INDATA NBIN0=25 /\n", 25),
        (level0 * "&IN! &INDATA NBIN0=25 /\n", 25),
        (level0 * "\$! &INDATA NBIN0=25 /\n", 25),
        (head * "&! &ININPUT N=1000,NNBOPT=40,TCRIT=5.0,LEVEL='0' /\n&INDATA NBIN0=25 /\n", 25),
        (level0 * "! &INDATA NBIN0=9 /\n&INDATA NBIN0=25 /\n", 25),
        (level0 * "&INDATA NBIN0=25&END\n", 0),
        (level0 * "&INDATA NBIN0=25\$END\n", 0),
        (level0 * "&INDATA NBIN0=25/\n", 25),
        (level0 * "&INDATA NBIN0=25 ; BODY1=2.0 /\n", 25),
        (level0 * "&INDATA NBIN0=25!c\n/\n", 25),
        (level0 * "&INDATA NBIN0=25", 25),
        (level0 * "&INDATA NBIN0=1 *25 /\n", 1),
        (level0 * "&INDATA NBIN0=1* 25 /\n", 0),
        (level0 * "&INDATA NBIN0=25x /\n", 0),
    )
        @test sizes_of(text) == (n = 1000, nnbopt = 40, nbin0 = nbin0)
    end
    # the same for the numbers of an &ININPUT that is searched (a comment inside it)
    commented = head * "&ININPUT N=1000, ! bodies\nNNBOPT=40,TCRIT=5.0,LEVEL='0'"
    @test sizes_of(commented * ",N=1* ETAI=0.02 /\n&INDATA NBIN0=25 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 25)
    @test sizes_of(commented * ",N=2000&END\n&INDATA NBIN0=25 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 25)
    write(as_read, commented * ",DTADJ=0.5,DTADJ=1* DELTAT=1.0 /\n&INDATA NBIN0=25 /\n")
    @test Nbody6Dynamics._input_value(as_read, "DTADJ") == 0.5
    # the forms of a real: the reader's values, `nothing` where it assigns none
    for (form, dtadj) in (
        ("1.", 1.0),
        (".5", 0.5),
        ("1D0", 1.0),
        ("0.5d+00", 0.5),
        ("+.5E-1", 0.05),
        ("1.5+3", 1500.0),
        ("1.5-3", 0.0015),
        ("1.+3", 1000.0),
        ("1.-3", 0.001),
        (".5+1", 5.0),
        ("1*1.0", 1.0),
        ("1E", nothing),
        ("'1.0'", nothing),
        ("1.0_8", nothing),
    )
        write(as_read, commented * ",DTADJ=" * form * " /\n&INDATA NBIN0=25 /\n")
        @test Nbody6Dynamics._input_value(as_read, "DTADJ") == dtadj
    end
    # A repeat count is at least one, and a form feed or a vertical tab is no white space:
    # the reader refuses the entry and keeps what stood before it
    write(as_read, commented * ",DTADJ=2.0,DTADJ=0*1.5 /\n&INDATA NBIN0=25 /\n")
    @test Nbody6Dynamics._input_value(as_read, "DTADJ") == 2.0
    for (text, nbin0) in (
        (level0 * "&INDATA NBIN0=9,NBIN0=0*25 /\n", 9),
        (level0 * "&INDATA NBIN0=0*25 /\n", 0),
        (level0 * "&INDATA NBIN0=01*25 /\n", 25),
        (level0 * "&INDATA NBIN0=9,NBIN0=25\f /\n", 9),
        (level0 * "&INDATA NBIN0=9,NBIN0=25\v /\n", 9),
        (level0 * "&INDATA NBIN0=9,NBIN0=\f25 /\n", 9),
        (level0 * "&INDATA NBIN0=9,NBIN0\f=25 /\n", 9),
        (level0 * "&INDATA NBIN0=9,NBIN0=25\r\n/\n", 25),
        (level0 * "&INDATA NBIN0=9,NBIN0=25\t/\n", 25),
    )
        @test sizes_of(text) == (n = 1000, nnbopt = 40, nbin0 = nbin0)
    end
    # a group that is not closed ends with the text, also behind a comment in other letters
    @test sizes_of(commented * " ! Sterne: é") == (n = 1000, nnbopt = 40, nbin0 = 0)
    @test sizes_of(level0 * "&INDATA NBIN0=25 ! Doppelsterne: é") ==
          (n = 1000, nnbopt = 40, nbin0 = 25)
    @test sizes_of(noted * "&ININPUT N=1000, ! bodies\nTCRIT=5.0 &ENDINPUT\nnnbopt=3\n") === nothing
    @test sizes_of(noted * "&ININPUT N=1000, ! bodies\nN=2000,NNBOPT=40,TCRIT=5.0 /\n") ==
          (n = 2000, nnbopt = 40, nbin0 = 0)
    # a subscript no integer holds is a refusal like the others, not another error
    @test sizes_of(head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0,KZ(99999999999999999999)=1 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 0)
    @test occursin("a subscript outside the 50 options", Nbody6Dynamics._restart_refusal(as_read))
    @test sizes_of(head * "&ININPUT n=1000, ! bodies\nnnbopt=40,TCRIT=5.0 /\n") ==
          (n = 1000, nnbopt = 40, nbin0 = 0)
    @test sizes_of(head * "&ININPUT N=1.0E3, ! bodies\nNNBOPT=40,TCRIT=5.0 /\n") === nothing
    # Whether a restart input can be written from an input is known at the first launch
    write(as_read, head * "&ININPUT N=1000,NNBOPT=40,TCRIT=5.0 /\n")
    @test Nbody6Dynamics._restart_refusal(as_read) == ""
    write(as_read, head * "&ININPUT N=1000, ! bodies\nNNBOPT=40,TCRIT=5.0 /\n")
    @test occursin(
        r"&ININPUT block of .* holds a comment",
        Nbody6Dynamics._restart_refusal(as_read),
    )
    write(as_read, head * "&ININPUT N=1000,NNBOPT=40 /\n")
    @test occursin("no TCRIT entry", Nbody6Dynamics._restart_refusal(as_read))
    # the inputs the package ships can be continued
    for shipped in
        filter(endswith(".inp"), readdir(joinpath(@__DIR__, "..", "input_files", "engine")))
        @test Nbody6Dynamics._restart_refusal(example_input(shipped)) == ""
    end

    limits = (nmax = 65536, kmax = 8192, lmax = 600)
    check = Nbody6Dynamics._check_engine_limits
    @test check(inp(1960, 44, 0), limits) === nothing
    @test check(inp(65533, 200, 0), limits) === nothing          # N + NBIN0 = NMAX − 3
    @test_throws r"N \+ NBIN0 = 65534 .* NMAX = 65536" check(inp(65534, 200, 0), limits)
    @test_throws r"N \+ NBIN0 = 70000 .* NMAX = 65536" check(inp(60000, 200, 10000), limits)
    @test_throws r"NBIN0 = 8190 .* KMAX = 8192" check(inp(40000, 200, 8190), limits)
    @test check(inp(40000, 200, 8189), limits) === nothing
    @test check(inp(40000, 550, 0), limits) === nothing           # NNBOPT = LMAX − 50
    @test_throws r"NNBOPT = 551 .* = 550 " check(inp(40000, 551, 0), limits)
    @test_throws r"NNBOPT = 60 .* = 50 " check(inp(100, 60, 0), limits)
    @test_throws ArgumentError check(inp(100, 60, 0), limits)
    @test check(inp(10^7, 5000, 10^6), nothing) === nothing       # limits unknown
    @test check(unreadable, limits) === nothing                   # sizes unknown
end

# =====================================================================

@testset "Wall budget, stop request and exit hook" begin
    # Stand-in for the engine: one ADJUST line per step, STOP handled as the
    # engine does (termination line, dump line, dump file, exit 0), END RUN
    # at FAKE_TCRIT.
    fake_engine = raw"""
    #!/bin/bash
    tcrit=${FAKE_TCRIT:-1000}
    t=0
    while [ "$t" -le "$tcrit" ]; do
        printf ' ADJUST:  TIME    %d.00000E+00  T[Myr]   0.100E+01  Q   0.500E+00  DE   0.000E+00 DELTA   0.000E+00 DETOT   0.000E+00 E  -2.500E-01 EKIN   2.500E-01 POT   5.000E-01 ETIDE   0.000E+00 ETOT  -2.500E-01\n' "$t"
        if [ -z "$FAKE_IGNORE_STOP" ] && [ -f STOP ]; then
            printf '\n         TERMINATION BY MANUAL INTERVENTION\n'
            printf '  MYDUMP    %d.0000000000000000      %d.0                         201 comm.1_%d.0                \n' "$t" "$t" "$t"
            : > "comm.1_$t.0"
            printf '\n\n         COMMON SAVED AT TOFF/TIME/TTOT =  0.00000000E+00  TCOMP =  0.0\n'
            exit 0
        fi
        sleep 0.2
        t=$((t + 1))
    done
    printf '\n         END RUN    TIME[Myr] =    1.00  TOFF/TIME/TTOT=      0.00000000      %d.00000000      %d.00000000  CPUTOT =    0.0  ERRTOT = 0.00000D+00  DETOT = 0.00000D+00\n' "$tcrit" "$tcrit"
    """
    base = mktempdir()
    engine_path = joinpath(base, "engine", "build", "nbody6++")
    mkpath(dirname(engine_path))
    # `#!/bin/bash` at column 1, whether or not the literal was dedented.
    write(engine_path, replace(fake_engine, r"^ {4}"m => ""))
    chmod(engine_path, 0o755)
    # A readable input: the stand-in ignores it, the launch-time cost estimate reads it.
    plain_input =
        "&INNBODY6\nKSTART=1,TCOMP=1E+08,TCRTP0=3600 /\n\n" *
        "&ININPUT\nN=1000,NNBOPT=50,DTADJ=1.0,DELTAT=1.0,TCRIT=1000.0 /\n"
    write(joinpath(base, "in.inp"), plain_input)
    cfg_path = joinpath(base, "c.toml")
    function fake_cfg(; wall_budget = 0.0, stop_margin = 120.0)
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

            [postprocess]
            enabled = false

            [visualization]
            enabled = false
            """,
        )
        return load_config(cfg_path)
    end
    last_segment(run_dir) =
        Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))["segments"][end]
    has_adjust(path) = isfile(path) && occursin("ADJUST", read(path, String))

    # Config keys
    @test SimulationConfig().wall_budget == 0.0
    @test SimulationConfig().stop_margin == 120.0
    vpath = joinpath(base, "v.toml")
    write(vpath, "[simulation]\nwall_budget = -1\n")
    @test_throws ArgumentError load_config(vpath)
    write(vpath, "[simulation]\nstop_margin = -1\n")
    @test_throws ArgumentError load_config(vpath)
    write(vpath, "[simulation]\nwall_budget = 60\nstop_margin = 60\n")
    @test_throws ArgumentError load_config(vpath)
    write(vpath, "[simulation]\nwall_budget = 60\nstop_margin = 30\n")
    v = load_config(vpath)
    @test v.simulation.wall_budget == 60.0 && v.simulation.stop_margin == 30.0

    # Stop request
    sd = mktempdir()
    @test Nbody6Dynamics._request_stop(sd) == joinpath(sd, "STOP")
    @test isfile(joinpath(sd, "STOP"))

    # Budget stop: the engine stops as requested, writes its dump and exits
    budget_dir = withenv("FAKE_TCRIT" => "1000", "FAKE_IGNORE_STOP" => nothing) do
        run_simulation(
            fake_cfg(; wall_budget = 4.0, stop_margin = 3.0);
            base_dir = base,
            run_id = "budget",
        )
    end
    seg = last_segment(budget_dir)
    @test seg["status"] == "stopped"
    @test seg["stop_requested"] == "wall_budget"
    @test startswith(seg["stop_dump"], "comm.1_")
    @test seg["exit_status"] == 0
    @test seg["t_end"] ≥ 1
    @test seg["elapsed_seconds"] < 4.0
    @test isfile(joinpath(budget_dir, "output", seg["stop_dump"]))
    @test isfile(joinpath(budget_dir, "output", "STOP"))
    budget_info = Nbody6Dynamics.TOML.parsefile(joinpath(budget_dir, "RUN_INFO.toml"))
    @test budget_info["run"]["status"] == "stopped"

    # A fresh run into a directory that holds a run record is refused (resume_run continues it)
    @test_throws ArgumentError run_simulation(fake_cfg(); base_dir = base, run_id = "budget")
    # A stale stop request in the output directory is removed before launch
    stale_dir = joinpath(dirname(budget_dir), "stale_stop")
    mkpath(joinpath(stale_dir, "output"))
    touch(joinpath(stale_dir, "output", "STOP"))
    withenv("FAKE_TCRIT" => "3", "FAKE_IGNORE_STOP" => nothing) do
        run_simulation(fake_cfg(); base_dir = base, run_id = "stale_stop")
    end
    seg = last_segment(stale_dir)
    @test seg["status"] == "completed"
    @test seg["stop_requested"] == ""
    @test !isfile(joinpath(stale_dir, "output", "STOP"))

    # The first launch says so when the package could not continue the run from its
    # input (here a comment inside a group); an input it reads starts without that
    launch_warnings(run_id) = withenv("FAKE_TCRIT" => "3", "FAKE_IGNORE_STOP" => nothing) do
        logs, _ = Test.collect_test_logs(; min_level = Base.CoreLogging.Warn) do
            run_simulation(fake_cfg(); base_dir = base, run_id = run_id)
        end
        [String(l.message) for l in logs]
    end
    @test !any(m -> occursin("restart input", m), launch_warnings("plain_input"))
    write(joinpath(base, "in.inp"), replace(plain_input, "N=1000," => "N=1000, ! bodies\n"))
    noted = launch_warnings("noted_input")
    write(joinpath(base, "in.inp"), plain_input)
    @test count(
        m -> occursin(
            r"in\.inp is not of the forms .* will refuse to continue it \(.* holds a comment",
            m,
        ),
        noted,
    ) == 1
    @test last_segment(joinpath(dirname(budget_dir), "noted_input"))["status"] == "completed"

    # Budget kill: an engine that ignores the request is terminated at the budget
    kill_dir = withenv("FAKE_TCRIT" => "1000", "FAKE_IGNORE_STOP" => "1") do
        run_simulation(
            fake_cfg(; wall_budget = 2.0, stop_margin = 1.0);
            base_dir = base,
            run_id = "kill",
        )
    end
    seg = last_segment(kill_dir)
    @test seg["status"] == "killed"
    # The SIGTERM at the budget is one more stop request; the engine that
    # ignores it is killed with its process group after the grace.
    @test seg["exit_status"] == -9
    @test seg["stop_requested"] == "wall_budget"
    @test haskey(seg, "engine_pid") && seg["engine_pid"] != seg["pid"]
    @test ccall(:kill, Cint, (Cint, Cint), seg["engine_pid"], 0) == -1
    @test !isfile(joinpath(kill_dir, "output", "engine.pid"))

    # SIGKILL of the engine itself: the launch script re-raises it, the record
    # reads killed by SIGKILL, and nothing waits for a grace.
    ekill_task = @async withenv("FAKE_TCRIT" => "1000", "FAKE_IGNORE_STOP" => nothing) do
        run_simulation(fake_cfg(); base_dir = base, run_id = "ekill")
    end
    ekill_dir = joinpath(base, "runs", "ekill")
    ekill_running() =
        isfile(joinpath(ekill_dir, "RUN_INFO.toml")) &&
        haskey(last_segment(ekill_dir), "engine_pid") &&
        has_adjust(joinpath(ekill_dir, "output", "out1000"))
    t_wait = time()
    while !ekill_running() && time() - t_wait < 30
        sleep(0.1)
    end
    @test ekill_running()
    t_ekill = time()
    @test ccall(:kill, Cint, (Cint, Cint), last_segment(ekill_dir)["engine_pid"], 9) == 0
    @test fetch(ekill_task) == ekill_dir
    @test time() - t_ekill < 10
    eseg = last_segment(ekill_dir)
    @test eseg["status"] == "killed"
    @test eseg["exit_status"] == -9
    @test eseg["stop_requested"] == ""

    # Registry of running engines
    saved = Nbody6Dynamics._ACTIVE_ENGINES[]
    Nbody6Dynamics._ACTIVE_ENGINES[] = Nbody6Dynamics._ActiveEngine[]
    e1 = Nbody6Dynamics._ActiveEngine(Int32(101), "r", "o", "s", 0, 1, 0.0, 1.0)
    e2 = Nbody6Dynamics._ActiveEngine(Int32(102), "r", "o", "s", 0, 1, 0.0, 1.0)
    Nbody6Dynamics._register_engine(e1)
    @test length(Nbody6Dynamics._ACTIVE_ENGINES[]) == 1
    Nbody6Dynamics._register_engine(e2)
    @test length(Nbody6Dynamics._ACTIVE_ENGINES[]) == 2
    Nbody6Dynamics._deregister_engine(101)
    @test length(Nbody6Dynamics._ACTIVE_ENGINES[]) == 1
    Nbody6Dynamics._deregister_engine(102)
    @test length(Nbody6Dynamics._ACTIVE_ENGINES[]) == 0
    Nbody6Dynamics._ACTIVE_ENGINES[] = saved

    # Exit hook, called directly on an engine of this process
    hd = mktempdir()
    out = joinpath(hd, "output")
    mkpath(out)
    hook_out = joinpath(out, "out1000")
    p = withenv("FAKE_TCRIT" => "1000", "FAKE_IGNORE_STOP" => nothing) do
        run(pipeline(detach(Cmd(`bash $(engine_path)`; dir = out)); stdout = hook_out); wait = false)
    end
    Nbody6Dynamics._open_segment(
        hd,
        "hook",
        Dict{String,Any}("index" => 1, "kind" => "initial", "status" => "running"),
    )
    Nbody6Dynamics._register_engine(
        Nbody6Dynamics._ActiveEngine(Int32(getpid(p)), hd, out, hook_out, 0, 1, time(), 10.0),
    )
    t_wait = time()
    while !has_adjust(hook_out) && time() - t_wait < 10
        sleep(0.1)
    end
    t_hook = time()
    Nbody6Dynamics._stop_engines_at_exit()
    @test time() - t_hook < 10
    @test isempty(Nbody6Dynamics._ACTIVE_ENGINES[])
    hook_seg = last_segment(hd)
    @test hook_seg["status"] == "stopped"
    @test hook_seg["stop_requested"] == "signal"
    @test startswith(hook_seg["stop_dump"], "comm.1_")
    @test isfile(joinpath(out, "STOP"))
    # The hook reaps the engine itself, so the event loop never learns of the
    # exit and `process_running(p)` stays true: ask the kernel instead.
    hook_pid = getpid(p)
    @test ccall(:kill, Cint, (Cint, Cint), hook_pid, 0) == -1

    # SIGTERM to a driver process: the engine is stopped and its record closed
    fake_cfg(; stop_margin = 20.0)
    script = """
        using Nbody6Dynamics
        run_simulation(load_config($(repr(cfg_path))); base_dir = $(repr(base)), run_id = "term")
        """
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $script`
    child = withenv("FAKE_TCRIT" => "1000", "FAKE_IGNORE_STOP" => nothing) do
        run(pipeline(cmd; stdout = devnull, stderr = devnull); wait = false)
    end
    term_dir = joinpath(base, "runs", "term")
    term_out = joinpath(term_dir, "output", "out1000")
    # The signal is sent once the driver has opened the segment record and
    # settled into waiting on the engine. A SIGTERM that interrupts Julia
    # while it compiles (the first seconds of a fresh process) can block in
    # the exit hooks; a driver in that state is ended by SIGKILL, which is
    # the crash path and not what this test is about.
    term_running() =
        isfile(joinpath(term_dir, "RUN_INFO.toml")) &&
        has_adjust(term_out) &&
        last_segment(term_dir)["status"] == "running"
    t_wait = time()
    while !term_running() && time() - t_wait < 600
        sleep(0.5)
    end
    @test term_running()
    sleep(3.0)
    # The driver and the engine's process group are signalled at once, as a
    # scheduler does at the time limit: the engine ignores its SIGTERM, the
    # launch script turns its own into the stop request.
    term_seg0 = last_segment(term_dir)
    @test haskey(term_seg0, "engine_pid")
    kill(child, Base.SIGTERM)
    @test ccall(:kill, Cint, (Cint, Cint), -term_seg0["pid"], 15) == 0
    timedwait(() -> !process_running(child), 60.0)
    child_exited = !process_running(child)
    child_exited || kill(child, Base.SIGKILL)
    @test child_exited
    term_seg = last_segment(term_dir)
    @test term_seg["status"] == "stopped"
    @test term_seg["stop_requested"] == "signal"
    @test startswith(term_seg["stop_dump"], "comm.1_")
    term_engines = read(ignorestatus(`pgrep -f $(joinpath(term_dir, "output"))`), String)
    @test isempty(term_engines)
    # A failed run of this test must not leave its stand-in engine behind.
    isempty(term_engines) || run(ignorestatus(`pkill -KILL -f $(joinpath(term_dir, "output"))`))
end

# =====================================================================

@testset "Dump retention" begin
    # Config key
    @test SimulationConfig().checkpoint_keep == 0
    vdir = mktempdir()
    vpath = joinpath(vdir, "v.toml")
    write(vpath, "[simulation]\ncheckpoint_keep = 1\n")
    @test_throws ArgumentError load_config(vpath)
    write(vpath, "[simulation]\ncheckpoint_keep = -1\n")
    @test_throws ArgumentError load_config(vpath)
    write(vpath, "[simulation]\ncheckpoint_keep = 0\n")
    @test load_config(vpath).simulation.checkpoint_keep == 0
    write(vpath, "[simulation]\ncheckpoint_keep = 2\n")
    @test load_config(vpath).simulation.checkpoint_keep == 2

    # Pruning by the time in the name; nothing but periodic dumps is touched
    d = mktempdir()
    timed = ["comm.2_0.0", "comm.2_0.5", "comm.2_1.0", "comm.2_9.5", "comm.2_10.0"]
    oldest = timed[1:3]
    others = ["comm.1_10.0", "conf.3_1", "comm.2_notatime"]
    for f in timed
        write(joinpath(d, f), "0123456789")
    end
    for f in others
        write(joinpath(d, f), "")
    end
    mkdir(joinpath(d, "comm.2_3.0"))

    @test Nbody6Dynamics._prune_dumps(d, 0) == (removed = 0, bytes = 0)
    @test all(f -> isfile(joinpath(d, f)), vcat(timed, others))

    @test Nbody6Dynamics._prune_dumps(d, 2) == (removed = 3, bytes = 30)
    # 10.0 is newer than 9.5, although it sorts first as a string.
    @test isfile(joinpath(d, "comm.2_10.0")) && isfile(joinpath(d, "comm.2_9.5"))
    @test all(f -> isfile(joinpath(d, f)), others)
    @test isdir(joinpath(d, "comm.2_3.0"))
    @test !any(f -> ispath(joinpath(d, f)), oldest)

    for f in oldest
        write(joinpath(d, f), "0123456789")
    end
    r = Nbody6Dynamics._prune_dumps(d, 2; protect = ["comm.2_0.5"])
    @test r.removed == 2
    @test isfile(joinpath(d, "comm.2_0.5"))
    @test Nbody6Dynamics._prune_dumps(d, 2; protect = ["comm.2_0.5"]).removed == 0

    @test Nbody6Dynamics._prune_dumps(joinpath(d, "absent"), 2) == (removed = 0, bytes = 0)

    # Pruner next to a running process: dumps appear every 0.2 s
    pd = mktempdir()
    p = run(`sleep 3`; wait = false)
    pr = Nbody6Dynamics._start_dump_pruner(pd, p, 2; interval = 0.2)
    writer = @async for k in 0:9
        write(joinpath(pd, "comm.2_$(k).0"), "")
        sleep(0.2)
    end
    wait(p)
    wait(writer)
    pr.stop[] = true
    wait(pr.task)
    @test sort(filter(f -> startswith(f, "comm.2_"), readdir(pd))) == ["comm.2_8.0", "comm.2_9.0"]
    @test pr.removed[] == 8

    # The pruner ends when asked, with the process still running
    q = run(`sleep 30`; wait = false)
    pr = Nbody6Dynamics._start_dump_pruner(mktempdir(), q, 2; interval = 10.0)
    sleep(0.3)
    pr.stop[] = true
    @test timedwait(() -> istaskdone(pr.task), 3.0) === :ok
    kill(q)
end

# =====================================================================

@testset "Live diagnostics panel" begin
    fixture = joinpath(@__DIR__, "fixtures", "out1000")
    panel = Nbody6Dynamics._live_diagnostics_panel(fixture)
    @test panel isa String
    @test occursin("Q", panel) && occursin("t [", panel)
    @test count(==('\n'), panel) ≥ 8
    dir = mktempdir()
    one = joinpath(dir, "out1000")
    write(one, " ADJUST:  TIME    0.00000E+00  T[Myr]   0.000E+00  Q   0.450E+00  DE   0.000E+00\n")
    @test Nbody6Dynamics._live_diagnostics_panel(one) === nothing
    @test Nbody6Dynamics._live_diagnostics_panel(joinpath(dir, "absent")) === nothing
    # Config keys
    @test SimulationConfig().live_diagnostics == false && SimulationConfig().live_interval == 30.0
    cfg_path = joinpath(dir, "c.toml")
    write(cfg_path, "[simulation]\nlive_diagnostics = true\nlive_interval = 5\n")
    c = load_config(cfg_path)
    @test c.simulation.live_diagnostics && c.simulation.live_interval == 5.0
    write(cfg_path, "[simulation]\nlive_interval = 0.5\n")
    @test_throws ArgumentError load_config(cfg_path)
end

# =====================================================================
