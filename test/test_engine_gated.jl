# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.

using StableRNGs: StableRNG

@testset "Shipped GPU-host configurations" begin
    gdir = joinpath(@__DIR__, "..", "input_files", "gpu")
    gcfg = load_config(joinpath(gdir, "gpu_pipeline.toml"))
    @test gcfg.install.enabled && endswith(gcfg.install.install_dir, "Nbody6PPGPU-beijing-gpu")
    @test gcfg.build.enable_gpu && !gcfg.build.enable_hdf5 && isempty(gcfg.build.cuda_arch)
    @test gcfg.simulation.gpu_list == [0] && gcfg.simulation.omp_threads == 8
    @test gcfg.merger.enabled && gcfg.merger.config_file == "merger_50k.toml"
    ccfg = load_config(joinpath(gdir, "cpu_pipeline.toml"))
    @test ccfg.install.enabled && !ccfg.build.enable_gpu && isempty(ccfg.simulation.gpu_list)
    @test endswith(ccfg.install.install_dir, "Nbody6PPGPU-beijing")
    m = load_merger_config(joinpath(gdir, "merger_50k.toml"))
    @test length(m.clusters) == 2 && all(c -> c.N == 25000, m.clusters)
    @test m.nbody6.qe == 0.01 && m.output.tcrit_myr == 50.0
    @test m.orbit.apocentre == 10.0

    # The 6×10⁵-body probes: one merger and one single cluster, each run by
    # the CUDA and the AVX binary from the trees the recipe above builds.
    m6 = load_merger_config(joinpath(gdir, "merger_600k.toml"))
    @test length(m6.clusters) == 2 && all(c -> c.N == 300_000, m6.clusters)
    @test m6.virial_max_n == 1_000_000 && m6.output.truncate_jacobi
    @test m6.output.tcrit == 2.0 && m6.output.dtadj == 0.25 && m6.output.deltat == 0.5
    @test m6.orbit.apocentre == 10.0 && m6.nbody6.qe == 0.01
    s6 = load_merger_config(joinpath(gdir, "single_600k.toml"))
    @test length(s6.clusters) == 1 && s6.clusters[1].N == 600_000
    @test s6.orbit_mode == "single" && s6.virial_max_n == 1_000_000
    @test !s6.output.truncate_jacobi && s6.output.tcrit == m6.output.tcrit
    for (case, merger_file) in (("merger", "merger_600k.toml"), ("single", "single_600k.toml"))
        g6 = load_config(joinpath(gdir, "gpu_$(case)_600k.toml"))
        @test !g6.install.enabled && endswith(g6.install.install_dir, "Nbody6PPGPU-beijing-gpu")
        @test g6.build.enable_gpu && g6.simulation.gpu_list == [0] && g6.simulation.omp_threads == 8
        @test g6.merger.enabled && g6.merger.config_file == merger_file
        @test g6.postprocess.enabled && g6.visualization.enabled
        c6 = load_config(joinpath(gdir, "cpu_$(case)_600k.toml"))
        @test !c6.install.enabled && endswith(c6.install.install_dir, "Nbody6PPGPU-beijing")
        @test !c6.build.enable_gpu &&
              isempty(c6.simulation.gpu_list) &&
              c6.simulation.omp_threads == 8
        @test c6.merger.config_file == merger_file
        @test c6.simulation.startup_timeout == g6.simulation.startup_timeout == 14400.0
    end
end

# =====================================================================
# Engine-dependent tests: opt in with NBODY6_BINARY_TESTS=1. Without
# NBODY6_BACKEND_ROOT the backend is cloned and built in a temporary
# directory (what the Backend workflow does); with it, an existing
# build under <root>/backend/Nbody6PPGPU-beijing is used.
if get(ENV, "NBODY6_BINARY_TESTS", "0") == "1"
    @testset "Backend build and run (binary-gated)" begin
        work = mktempdir()
        root = get(ENV, "NBODY6_BACKEND_ROOT", "")
        artifacts = get(ENV, "NBODY6_BINARY_TEST_ARTIFACTS", "")
        isempty(artifacts) || mkpath(artifacts)
        function _keep(run_dir, tag)
            isempty(artifacts) && return
            for f in ("RUN_INFO.toml", "telemetry.csv", "telemetry_2.csv", "nbody6dynamics.log")
                src = joinpath(run_dir, f)
                isfile(src) && cp(src, joinpath(artifacts, "$(tag)_$(f)"); force = true)
            end
        end
        base_toml(runs_dir, extra_sim = "", merger = "enabled = false\nconfig_file = \"\"") = """
                                                                                  [install]
                                                                                  enabled = $(isempty(root))
                                                                                  install_dir = "backend/Nbody6PPGPU-beijing"
                                                                                  reinstall = false
                                                                                  clean_build = false

                                                                                  [build]
                                                                                  configure_flags = ["--enable-mcmodel=large", "--with-par=b1m"]
                                                                                  enable_mpi = false
                                                                                  enable_hdf5 = false
                                                                                  enable_gpu = false
                                                                                  nproc = 0

                                                                                  [simulation]
                                                                                  run_test = true
                                                                                  input_file = "$(example_input("N1k_quick.inp"))"
                                                                                  runs_dir = "$(runs_dir)"
                                                                                  binary_name = "nbody6++"
                                                                                  mpi_ranks = 1
                                                                                  omp_threads = 2
                                                                                  run_id_prefix = "bt"
                                                                                  monitor = false
                                                                                  telemetry_interval = 1.0
                                                                                  startup_timeout = 300.0
                                                                                  $(extra_sim)

                                                                                  [postprocess]
                                                                                  enabled = true

                                                                                  [visualization]
                                                                                  enabled = false

                                                                                  [merger]
                                                                                  $(merger)
                                                                                  """
        base = isempty(root) ? work : root
        if isempty(root)
            cp(joinpath(@__DIR__, "..", "input_files"), joinpath(work, "input_files"))
        end
        # the engine regression suite (test_engine_regression.jl) runs on this backend
        global ENGINE_BUILD_BASE = base
        runs_dir = joinpath(work, "runs")

        # 1. Build (temporary tree only) and a single-cluster run
        cfg_path = joinpath(work, "single.toml")
        write(cfg_path, base_toml(runs_dir))
        cfg = load_config(cfg_path)
        t0 = time()
        results = run_pipeline(cfg; base_dir = base)
        @info "binary test: single run + build in $(round(time() - t0; digits = 1)) s"
        run_dir = Nbody6Dynamics._find_latest_run(cfg, base)
        @test isdir(run_dir)
        info = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
        @test info["run"]["omp_threads"] == 2 && info["run"]["omp_threads_reported"] == 2
        @test info["run"]["segments"] == 1 && info["segments"][1]["exit_status"] == 0
        @test info["telemetry"]["cpu_user_s"] > 0 && info["telemetry"]["samples"] ≥ 1
        @test haskey(info["telemetry"], "backend_timing") &&
              info["telemetry"]["backend_timing"]["total"] > 0
        @test isfile(joinpath(run_dir, "telemetry.csv"))
        @test haskey(results, :snapshots) && length(results[:snapshots]) ≥ 2
        @test haskey(results, :diagnostics) && length(results[:diagnostics].adjust) ≥ 2
        _keep(run_dir, "single")

        # 2. Merger demo with a dump at every adjustment, then a restart
        # The shipped demo with a fixed seed and checkpoints; every case below derives from
        # the parsed table, so keys the shipped file acquires cannot collide with these
        demo = Nbody6Dynamics.TOML.parsefile(
            joinpath(@__DIR__, "..", "input_files", "mergers", "merger_demo_small.toml"),
        )
        demo["merger"]["seed"] = 11
        demo["merger"]["nbody6"] = Dict{String,Any}("checkpoint" => true)
        function write_demo(path, tcrit; edit! = identity)
            d = deepcopy(demo)
            d["merger"]["output"]["tcrit"] = tcrit
            edit!(d)
            open(io -> Nbody6Dynamics.TOML.print(io, d), path, "w")
            return path
        end
        mpath = write_demo(joinpath(work, "merger_demo.toml"), 2.0)
        cfg_m_path = joinpath(work, "merger.toml")
        write(cfg_m_path, base_toml(runs_dir, "", "enabled = true\nconfig_file = \"$(mpath)\""))
        cfg_m = load_config(cfg_m_path)
        # the backend is built now: never rebuild
        cfg_m = Nbody6Config(
            InstallConfig(; enabled = false, install_dir = cfg_m.install.install_dir),
            cfg_m.build,
            cfg_m.simulation,
            cfg_m.postprocess,
            cfg_m.visualization,
            cfg_m.merger,
        )
        run_pipeline(cfg_m; base_dir = base)
        mrun = Nbody6Dynamics._find_latest_run(cfg_m, base)
        out = joinpath(mrun, "output")
        adjust_times(p) = [
            parse(Float64, match(r"TIME\s+([0-9.E+-]+)", l).captures[1]) for
            l in eachline(p) if startswith(lstrip(l), "ADJUST:")
        ]
        t_first = adjust_times(joinpath(out, "out1000"))
        @test maximum(t_first) ≈ 2.0
        # Snapshot integrals against the engine's double-precision energies at
        # t = 0, which the ADJUST line prints to four digits.
        @test isfile(joinpath(mrun, "snapshot_integrals.csv"))
        adj0 =
            first(l for l in eachline(joinpath(out, "out1000")) if startswith(lstrip(l), "ADJUST:"))
        engine_energy(key) = parse(Float64, match(Regex("\\b$key\\s+(\\S+)"), adj0).captures[1])
        s0 = snapshot_integrals(first(read_all_conf3(out)))
        @test s0.time_nb == 0.0
        @test s0.kinetic ≈ engine_energy("EKIN") rtol = 1e-3
        @test -s0.potential ≈ engine_energy("POT") rtol = 1e-3
        @test s0.bound.status === :converged
        @test Nbody6Dynamics._latest_dump(out) !== nothing
        # tcrit = 2 with dtadj = 0.5: periodic dumps at t = 0, 0.5, …, 2 and the END RUN one
        @test count(startswith("comm.2_"), readdir(out)) == 5
        @test count(startswith("comm.1_"), readdir(out)) == 1
        restart_simulation(mrun; tcrit_extra = 1.0, base_dir = base)
        t_all = adjust_times(joinpath(out, "out1000"))
        @test maximum(t_all) ≈ 3.0 && length(t_all) > length(t_first)
        info_m = Nbody6Dynamics.TOML.parsefile(joinpath(mrun, "RUN_INFO.toml"))
        @test info_m["run"]["segments"] == 2 && info_m["segments"][2]["kind"] == "restart"
        @test info_m["run"]["input_file"] == "merger.inp"
        @test isfile(joinpath(mrun, "telemetry_2.csv"))
        @test any(startswith("conf.3_3"), readdir(out))
        _keep(mrun, "merger_restart")

        # 2b. A killed checkpointed run resumed to its end time
        kpath = write_demo(joinpath(work, "merger_kill.toml"), 6.0)
        cfg_k_path = joinpath(work, "merger_k.toml")
        write(cfg_k_path, base_toml(runs_dir, "", "enabled = true\nconfig_file = \"$(kpath)\""))
        cfg_k0 = load_config(cfg_k_path)
        cfg_k = Nbody6Config(
            InstallConfig(; enabled = false, install_dir = cfg_k0.install.install_dir),
            cfg_k0.build,
            cfg_k0.simulation,
            PostprocessConfig(; enabled = false),
            cfg_k0.visualization,
            cfg_k0.merger,
        )
        killer = @async begin
            # end the engine once it has passed t = 2
            krun_guess = ""
            t_k = time()
            while time() - t_k < 300
                dirs = filter(d -> startswith(d, "merger_"), readdir(runs_dir))
                for d in dirs
                    so = joinpath(runs_dir, d, "output", "out1000")
                    kinfo = joinpath(runs_dir, d, "RUN_INFO.toml")
                    isfile(so) && isfile(kinfo) || continue
                    seg = Nbody6Dynamics.TOML.parsefile(kinfo)["segments"][end]
                    get(seg, "status", "") == "running" || continue
                    any(t -> t ≥ 2.0, adjust_times(so)) || continue
                    # The engine, not the launch script above it: a SIGKILL of
                    # the script would orphan the engine.
                    run(ignorestatus(`kill -KILL $(seg["engine_pid"])`))
                    krun_guess = joinpath(runs_dir, d)
                end
                isempty(krun_guess) || break
                sleep(0.2)
            end
            krun_guess
        end
        run_pipeline(cfg_k; base_dir = base)
        krun = fetch(killer)
        @test !isempty(krun)
        kout = joinpath(krun, "output")
        kseg = Nbody6Dynamics.TOML.parsefile(joinpath(krun, "RUN_INFO.toml"))["segments"]
        @test kseg[end]["status"] == "killed"
        resume_run(krun; base_dir = base)
        kinfo_done = Nbody6Dynamics.TOML.parsefile(joinpath(krun, "RUN_INFO.toml"))
        @test kinfo_done["run"]["status"] == "completed"
        t_k_all = adjust_times(joinpath(kout, "out1000"))
        @test t_k_all == collect(0.0:0.5:6.0)           # every adjustment once, in order
        @test kinfo_done["segments"][end]["t_start"] ≥ 2.0
        @test !isfile(joinpath(kout, "comm.1"))
        # Every dump of the run holds the time of its last stdout line
        k_markers = Dict(
            m.file => m.time_nb for m in Nbody6Dynamics._dump_markers(joinpath(kout, "out1000"))
        )
        k_dumps = filter(f -> isfile(joinpath(kout, f)), collect(keys(k_markers)))
        @test !isempty(k_dumps)
        @test all(f -> Nbody6Dynamics._dump_ttot(joinpath(kout, f)) == k_markers[f], k_dumps)
        _keep(krun, "merger_resume")

        # 3. Point-mass tidal field
        tpath = write_demo(
            joinpath(work, "merger_tidal.toml"),
            1.0;
            edit! = d -> begin
                d["merger"]["nbody6"] = Dict{String,Any}("qe" => 0.05)
                d["merger"]["tidal"] =
                    Dict{String,Any}("kz14" => 2, "gmg" => 1.0e11, "rg0" => 8.5)
            end,
        )
        cfg_t_path = joinpath(work, "tidal.toml")
        write(cfg_t_path, base_toml(runs_dir, "", "enabled = true\nconfig_file = \"$(tpath)\""))
        cfg_t = load_config(cfg_t_path)
        cfg_t = Nbody6Config(
            InstallConfig(; enabled = false, install_dir = cfg_t.install.install_dir),
            cfg_t.build,
            cfg_t.simulation,
            cfg_t.postprocess,
            cfg_t.visualization,
            cfg_t.merger,
        )
        run_pipeline(cfg_t; base_dir = base)
        trun = Nbody6Dynamics._find_latest_run(cfg_t, base)
        tout = read(joinpath(trun, "output", "out1000"), String)
        @test occursin("POINT-MASS MODEL", tout)
        @test occursin(
            "KZ(11:20)=0 1 0 2 0 0 0 0 3 0",
            read(joinpath(trun, "output", "merger.inp"), String),
        )
        @test Nbody6Dynamics.TOML.parsefile(joinpath(trun, "RUN_INFO.toml"))["segments"][1]["exit_status"] ==
              0
        _keep(trun, "merger_tidal")

        # 3b. Galactic field (KZ(14) = 5): the tidal work booked per regular step
        # must leave the energy check at the isolated level. Before fork
        # v2026.07.24 the force of changed neighbours entered the tidal work and
        # the running error reached 2.6e-5 over 2.8 time units (record
        # kz5-2026-11-02); the corrected engine gives 5e-6 with intervals ≤ 3e-6.
        kpath = joinpath(work, "merger_kz5.toml")
        write(
            kpath,
            """
            [merger]
            seed = 9903
            n_clusters = 1
            orbit_mode = "single"

            [merger.cluster1]
            N = 2048
            rbar = 1.0
            profile = { type = "plummer" }
            imf = { type = "kroupa", bodyn = 0.08, body1 = 100.0 }

            [merger.output]
            format = "nbody"
            tcrit_myr = 1.25
            dtadj_myr = 0.215
            deltat_myr = 0.215

            [merger.tidal]
            kz14 = 5
            rg = [8.5, 0.0, 0.0]
            vg = [0.0, 220.0, 0.0]

            [merger.stellar]
            kz19 = 0

            [merger.nbody6]
            preset = "baseline"
            """,
        )
        cfg_k_path = joinpath(work, "kz5.toml")
        write(cfg_k_path, base_toml(runs_dir, "", "enabled = true\nconfig_file = \"$(kpath)\""))
        cfg_k = load_config(cfg_k_path)
        cfg_k = Nbody6Config(
            InstallConfig(; enabled = false, install_dir = cfg_k.install.install_dir),
            cfg_k.build,
            cfg_k.simulation,
            cfg_k.postprocess,
            cfg_k.visualization,
            cfg_k.merger,
        )
        kres = run_pipeline(cfg_k; base_dir = base)
        krun5 = Nbody6Dynamics._find_latest_run(cfg_k, base)
        @test Nbody6Dynamics.TOML.parsefile(joinpath(krun5, "RUN_INFO.toml"))["segments"][1]["exit_status"] ==
              0
        adj = kres[:diagnostics].adjust
        @test adj[end].time_nb ≥ 2.5
        @test all(a -> isfinite(a.etide), adj) && any(a -> a.etide != 0, adj)
        @test maximum(abs(a.de_abs) for a in adj) ≤ 1.0e-5
        @test abs(adj[end].detot) ≤ 1.2e-5
        _keep(krun5, "merger_kz5")

        # 4. Two-point sweep through the worker processes
        swork = joinpath(work, "sweep")
        mkpath(swork)
        write_demo(
            joinpath(swork, "merger.toml"),
            0.5;
            edit! = d -> foreach(c -> d["merger"][c]["N"] = 300, ("cluster1", "cluster2")),
        )
        write(
            joinpath(swork, "config.toml"),
            replace(
                base_toml(runs_dir),
                "install_dir = \"backend/Nbody6PPGPU-beijing\"" => "install_dir = \"$(joinpath(base, "backend", "Nbody6PPGPU-beijing"))\"",
            ),
        )
        write(
            joinpath(swork, "sweep.toml"),
            """
[sweep]
name = "gated"
pipeline_config = "config.toml"
merger_config = "merger.toml"
seeds = [11]
concurrency = 2
omp_threads = 2
runs_dir = "runs"
poll_interval = 1.0

[sweep.grid]
"merger.orbit.eccentricity" = [0.0, 0.6]
""",
        )
        scfg = load_sweep_config(joinpath(swork, "sweep.toml"))
        t0 = time()
        sdir = run_sweep(scfg)
        @info "binary test: two-point sweep in $(round(time() - t0; digits = 1)) s"
        sidx = read_sweep_index(sdir)
        @test length(sidx["points"]) == 2
        @test all(p -> p["status"] == "done" && p["exit_status"] == 0, sidx["points"])
        for p in sidx["points"]
            @test isfile(joinpath(p["dir"], "run", "RUN_INFO.toml"))
            @test isfile(joinpath(p["dir"], "run", "output", "lagr.7"))
            @test isfile(joinpath(p["dir"], "sweep_point.log"))
        end
        scols, srows = sweep_summary(sdir)
        @test all(r -> r["n_final"] > 0 && r["t_final_myr"] > 0, srows)
        @test isfile(joinpath(sdir, "sweep_summary.csv"))
        sfigs = sweep_figures(sdir, sweep_visualization(scfg, sdir))
        @test all(isfile, sfigs)

        # 5. Escaper flood. A bound Plummer core of 300 stars carries 95 % of
        # the mass; 1100 light stars on a shell of radius 2 move outwards at
        # 2.5 times the local escape speed and cross the escape radius
        # (20 RSCALE ≈ 7.4) at t ≈ 2.3 to 2.8, depending on the realised core:
        # inside one adjustment interval of unit length. More than 1000
        # escapers in one step ended the unamended engine with a format error.
        build_record = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "output", "BUILD_INFO.toml"))
        @test "escape-summary-format" in get(build_record, "source_amendments", String[])
        n_core, n_shell, m_core = 300, 1100, 0.95
        n_flood = n_core + n_shell
        fmass = vcat(fill(m_core / n_core, n_core), fill((1 - m_core) / n_shell, n_shell))
        fpos = zeros(3, n_flood)
        fvel = zeros(3, n_flood)
        core_pos, core_vel = sample_plummer(n_core, 0.2; rng = StableRNG(7))
        fpos[:, 1:n_core] .= core_pos
        fvel[:, 1:n_core] .= core_vel .* sqrt(m_core)
        for k in 0:(n_shell - 1)   # Fibonacci lattice: a uniform shell without random numbers
            z = 1 - (2k + 1) / n_shell
            ϱ = sqrt(1 - z^2)
            φ = k * π * (3 - sqrt(5))
            n̂ = [ϱ * cos(φ), ϱ * sin(φ), z]
            fpos[:, n_core + k + 1] .= 2.0 .* n̂
            fvel[:, n_core + k + 1] .= 2.5 .* n̂
        end
        for q in (fpos, fvel)      # centre of mass at rest at the origin
            q .-= (q * fmass) ./ sum(fmass)
        end
        frun = joinpath(runs_dir, "escaper_flood")
        fout = joinpath(frun, "output")
        mkpath(fout)
        write_dat10(joinpath(fout, "dat.10"), fmass, fpos, fvel)
        generate_merger_inp(
            joinpath(fout, "merger.inp"),
            n_flood,
            1.0,
            0.5;
            nbody6 = Nbody6ParameterSpec(;
                etai = 0.02,
                etar = 0.02,
                etau = 0.1,
                nnbopt = 30,
                rs0 = 0.1,
                rmin = 1.0e-3,
                dtmin = 1.0e-5,
                qe = 1.0,
            ),
            stellar = StellarSpec(; kz19 = 0),
            tcrit = 4.0,
            dtadj = 1.0,
            deltat = 1.0,
        )
        Nbody6Dynamics._execute_simulation(
            cfg_m,
            frun,
            fout,
            joinpath(fout, "merger.inp");
            base_dir = base,
        )
        flood_info = Nbody6Dynamics.TOML.parsefile(joinpath(frun, "RUN_INFO.toml"))
        @test flood_info["segments"][1]["exit_status"] == 0
        @test flood_info["segments"][1]["completed"]
        escapers_per_step = [
            parse(Int, m.captures[1]) for m in (
                match(r"ESCAPE T,NESC =\s*\S+\s+(\d+)", l) for
                l in eachline(joinpath(fout, "out1000"))
            ) if m !== nothing
        ]
        @test maximum(escapers_per_step) > 1000
        # every shell body escapes; a core star ejected on the way may join them
        esc_names = [r.name for r in read_escapers(joinpath(fout, "esc.11"))]
        @test issubset((n_core + 1):n_flood, esc_names)
        @test length(esc_names) == sum(escapers_per_step)
        _keep(frun, "escaper_flood")
    end
end

# GPU-dependent tests: opt in with NBODY6_GPU_TESTS=1 on a host with an
# NVIDIA device, nvidia-smi and nvcc. The backend is cloned and built
# with CUDA in a temporary tree (a GPU build in the working tree would
# replace the CPU binary's objects), then the 1k input runs on the first
# device and, with two or more devices, on the first two.
if get(ENV, "NBODY6_GPU_TESTS", "0") == "1"
    @testset "Backend GPU build and run (GPU-gated)" begin
        caps = detect_compute_capabilities()
        @test !isempty(caps)
        archs = cuda_arch_from_compute_cap.(caps)
        supported = nvcc_supported_archs(detect_cuda_path())
        @test !isempty(supported) && all(a -> a in supported, archs)
        n_dev = count(
            !isempty,
            strip.(split(read(`nvidia-smi --query-gpu=index --format=csv,noheader`, String), '\n')),
        )
        work = mktempdir()
        cp(joinpath(@__DIR__, "..", "input_files"), joinpath(work, "input_files"))
        runs_dir = joinpath(work, "runs")
        gpu_toml(gpu_list, install_enabled) = """
[install]
enabled = $(install_enabled)
install_dir = "backend/Nbody6PPGPU-beijing"
reinstall = false
clean_build = false

[build]
configure_flags = ["--enable-mcmodel=large", "--with-par=b1m"]
enable_mpi = false
enable_hdf5 = false
enable_gpu = true
nproc = 0

[simulation]
run_test = true
input_file = "$(example_input("N1k_quick.inp"))"
runs_dir = "$(runs_dir)"
binary_name = "nbody6++"
mpi_ranks = 1
omp_threads = 4
gpu_list = $(gpu_list)
run_id_prefix = "gt"
monitor = false
telemetry_interval = 1.0
startup_timeout = 600.0

[postprocess]
enabled = true

[visualization]
enabled = false

[merger]
enabled = false
config_file = ""
"""
        # 1. Build with CUDA for the detected capabilities and run on device 0
        cfg_path = joinpath(work, "gpu1.toml")
        write(cfg_path, gpu_toml("[0]", true))
        cfg = load_config(cfg_path)
        t0 = time()
        results = run_pipeline(cfg; base_dir = work)
        @info "GPU test: build + single-device run in $(round(time() - t0; digits = 1)) s"
        run_dir = Nbody6Dynamics._find_latest_run(cfg, work)
        info = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir, "RUN_INFO.toml"))
        @test info["segments"][1]["exit_status"] == 0
        @test endswith(info["build"]["binary"], ".gpu")
        @test info["build"]["cuda_arch"] == archs
        @test !isempty(info["build"]["nvcc_release"])
        @test info["run"]["gpu_list"] == [0]
        @test length(info["run"]["gpu_devices"]) == 1
        @test occursin("GPU Reg.F", info["telemetry"]["force_kernel_gflops"]["kernel"])
        @test info["telemetry"]["force_kernel_gflops"]["mean"] > 0
        @test info["hardware"]["gpu"] != "unavailable"
        @test haskey(info["telemetry"], "mean_gpu_util_pct")
        diag = results[:diagnostics]
        @test length(diag.adjust) ≥ 2
        @test maximum(abs(a.de_rel) for a in diag.adjust) < 1e-2
        @test isfile(joinpath(run_dir, "output", "BUILD_INFO.toml"))

        # 2. Two devices in one process, same binary
        if n_dev ≥ 2
            cfg2_path = joinpath(work, "gpu2.toml")
            write(cfg2_path, gpu_toml("[0, 1]", false))
            cfg2 = load_config(cfg2_path)
            run_pipeline(cfg2; base_dir = work)
            run_dir2 = Nbody6Dynamics._find_latest_run(cfg2, work)
            info2 = Nbody6Dynamics.TOML.parsefile(joinpath(run_dir2, "RUN_INFO.toml"))
            @test info2["segments"][1]["exit_status"] == 0
            @test info2["run"]["gpu_list"] == [0, 1]
            @test length(info2["run"]["gpu_devices"]) == 2
        else
            @info "GPU test: one device visible; the two-device case is skipped"
        end
    end
end

# =====================================================================
