# The launch claim of a run directory (src/pipeline/claim.jl): one process at a time
# starts, continues or settles a run.

@testset "Launch claim" begin
    nd = Nbody6Dynamics
    claim_of(run) = nd.TOML.parsefile(nd._claim_path(run))
    # a claim as another process would have written it
    function write_claim(run; host = gethostname(), pid, started = nd._process_start(pid), job = "")
        text = "host = \"$host\"\npid = $pid\nstarted = \"$started\"\n"
        text *= "time = \"2026-12-06 09:00:00\"\nentry = \"resume_run\"\n"
        isempty(job) || (text *= "slurm_job_id = \"$job\"\n")
        write(nd._claim_path(run), text)
        return text
    end
    # a process of this host that lives until it is killed
    sleeper() = run(`sleep 300`; wait = false)
    function ended!(process)
        kill(process)
        wait(process)
        return process
    end

    base = mktempdir()
    @test nd._claim_path("/a/b/run/") == "/a/b/run.claim"
    @test nd._claim_path("/a/b/run") == "/a/b/run.claim"
    @test nd._process_start(getpid()) != ""
    @test nd._process_exists(getpid()) && !nd._process_exists(0)

    @testset "taken and released" begin
        run_dir = joinpath(base, "plain")
        seen = withenv("SLURM_JOB_ID" => nothing) do
            nd._with_launch_claim(() -> claim_of(run_dir), run_dir; entry = "resume_run")
        end
        @test seen["host"] == gethostname()
        @test seen["pid"] == getpid()
        @test seen["started"] == nd._process_start(getpid())
        @test seen["entry"] == "resume_run"
        @test !haskey(seen, "slurm_job_id")
        @test !isfile(nd._claim_path(run_dir))
        @test withenv("SLURM_JOB_ID" => "4242") do
            nd._with_launch_claim(() -> claim_of(run_dir)["slurm_job_id"], run_dir; entry = "x")
        end == "4242"
        # released behind an error as well
        @test_throws ErrorException nd._with_launch_claim(run_dir; entry = "resume_run") do
            error("inside")
        end
        @test !isfile(nd._claim_path(run_dir))
        # an entry point called from another one of this process takes no second claim
        depth = nd._with_launch_claim(run_dir; entry = "restart_pipeline") do
            inner = nd._with_launch_claim(run_dir; entry = "restart_simulation") do
                claim_of(run_dir)["entry"]
            end
            (inner, isfile(nd._claim_path(run_dir)))
        end
        @test depth == ("restart_pipeline", true)
        @test !isfile(nd._claim_path(run_dir))
        @test isempty(nd._HELD_CLAIMS)
        # a run reached through a symbolic link has the same claim, before the directory
        # exists and after
        linked = joinpath(base, "linked_runs")
        symlink(base, linked)
        @test nd._claim_path(joinpath(linked, "plain")) == nd._claim_path(run_dir)
        mkpath(run_dir)
        alias = joinpath(base, "alias_of_plain")
        symlink(run_dir, alias)
        @test nd._claim_path(alias) == nd._claim_path(run_dir)
        @test nd._claim_path(joinpath(linked, "plain")) == nd._claim_path(run_dir)
        through_link = nd._with_launch_claim(alias; entry = "resume_run") do
            (
                isfile(nd._claim_path(run_dir)),
                nd._try_launch_claim(joinpath(linked, "plain"); entry = "x"),
            )
        end
        @test through_link[1] &&
              occursin("is being started, continued or post-processed", through_link[2])
        @test !isfile(nd._claim_path(run_dir))
        # no claim beside a directory whose parent does not exist
        orphan = joinpath(base, "absent", "run")
        @test nd._with_launch_claim(() -> 7, orphan; entry = "resume_run") == 7
        @test !ispath(dirname(orphan))
    end

    @testset "held by a process of this host" begin
        run_dir = joinpath(base, "held")
        holder = sleeper()
        text = write_claim(run_dir; pid = getpid(holder))
        called = Ref(false)
        @test_throws r"resume_run: the run held is being started, continued or post-processed by process \d+ on " nd._with_launch_claim(
            () -> (called[] = true),
            run_dir;
            entry = "resume_run",
        )
        @test !called[]
        @test read(nd._claim_path(run_dir), String) == text
        @test_throws r"confirm_segment_ended: the run held is being started" nd._clear_launch_claim(
            run_dir,
        )
        @test read(nd._claim_path(run_dir), String) == text
        # its process ended: the claim is replaced
        ended!(holder)
        @test nd._with_launch_claim(() -> claim_of(run_dir)["pid"], run_dir; entry = "x") ==
              getpid()
        @test !isfile(nd._claim_path(run_dir))
        @test !isfile(nd._claim_path(run_dir) * ".break")
    end

    @testset "a pid used again" begin
        run_dir = joinpath(base, "recycled")
        other = sleeper()
        # the pid lives, the process that wrote the claim started at another time
        write_claim(run_dir; pid = getpid(other), started = "1")
        @test nd._claim_state(claim_of(run_dir)) === :ended
        @test nd._with_launch_claim(() -> claim_of(run_dir)["pid"], run_dir; entry = "x") ==
              getpid()
        # a claim without a start time is judged by the pid alone
        write_claim(run_dir; pid = getpid(other), started = "")
        @test nd._claim_state(claim_of(run_dir)) === :alive
        ended!(other)
        @test nd._claim_state(claim_of(run_dir)) === :ended
        rm(nd._claim_path(run_dir))
    end

    @testset "another host, an unreadable claim, a replacement left open" begin
        run_dir = joinpath(base, "remote")
        text = write_claim(run_dir; host = "another-node", pid = 1, started = "1", job = "4242")
        @test nd._claim_state(claim_of(run_dir)) === :unknown
        @test_throws r"resume_run: the run remote is claimed by process 1 on another-node \(Slurm job 4242\) since .*, which cannot be checked from .* confirm_segment_ended\(" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "resume_run",
        )
        @test read(nd._claim_path(run_dir), String) == text
        # removed on the caller's statement
        @test occursin(
            "process 1 on another-node (Slurm job 4242)",
            nd._clear_launch_claim(run_dir),
        )
        @test !isfile(nd._claim_path(run_dir))
        @test nd._clear_launch_claim(run_dir) == ""

        write(nd._claim_path(run_dir), "not a claim\n")
        @test_throws r"claimed by an unknown process" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "resume_run",
        )
        @test occursin("unknown process", nd._clear_launch_claim(run_dir))

        # a dead claim with the file of a replacement beside it: nobody replaces it
        gone = sleeper()
        gone_pid = getpid(gone)
        ended!(gone)
        text = write_claim(run_dir; pid = gone_pid, started = "1")
        write(nd._claim_path(run_dir) * ".break", text)
        @test_throws r"is being replaced by another process" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "resume_run",
        )
        @test read(nd._claim_path(run_dir), String) == text
        # the statement removes the file of the replacement; the dead claim of this host
        # is left to the next entry point, which replaces it
        @test !isempty(nd._clear_launch_claim(run_dir))
        @test isfile(nd._claim_path(run_dir)) && !isfile(nd._claim_path(run_dir) * ".break")
        @test nd._clear_launch_claim(run_dir) == ""
        @test nd._with_launch_claim(() -> claim_of(run_dir)["pid"], run_dir; entry = "x") ==
              getpid()
        @test !isfile(nd._claim_path(run_dir))
        # the file of a replacement that a live process holds is not removed
        live = sleeper()
        write_claim(run_dir; host = "another-node", pid = 1, started = "1")
        write(
            nd._claim_path(run_dir) * ".break",
            "host = \"$(gethostname())\"\npid = $(getpid(live))\n" *
            "started = \"$(nd._process_start(getpid(live)))\"\ntime = \"t\"\nentry = \"x\"\n",
        )
        @test_throws r"is being replaced by process \d+" nd._clear_launch_claim(run_dir)
        @test isfile(nd._claim_path(run_dir)) && isfile(nd._claim_path(run_dir) * ".break")
        ended!(live)
        @test occursin("another-node", nd._clear_launch_claim(run_dir))
        @test !isfile(nd._claim_path(run_dir)) && !isfile(nd._claim_path(run_dir) * ".break")
        # nothing is touched while this process itself holds the claim
        @test nd._with_launch_claim(run_dir; entry = "x") do
            (nd._clear_launch_claim(run_dir), isfile(nd._claim_path(run_dir)))
        end == ("", true)
    end

    @testset "two tasks of one process" begin
        # The claim is one of the process. Whichever task leaves last releases it
        for first_out in (:outer, :inner)
            run_dir = joinpath(base, "tasks_$(first_out)")
            release_outer, release_inner = Channel{Nothing}(1), Channel{Nothing}(1)
            inside = Channel{Symbol}(2)
            outer = @async nd._with_launch_claim(run_dir; entry = "outer") do
                put!(inside, :outer)
                take!(release_outer)
            end
            @test take!(inside) === :outer
            inner = @async nd._with_launch_claim(run_dir; entry = "inner") do
                put!(inside, :inner)
                take!(release_inner)
            end
            @test take!(inside) === :inner
            @test claim_of(run_dir)["entry"] == "outer"
            put!(first_out === :outer ? release_outer : release_inner, nothing)
            wait(first_out === :outer ? outer : inner)
            @test isfile(nd._claim_path(run_dir))        # the other task is still inside
            put!(first_out === :outer ? release_inner : release_outer, nothing)
            wait(outer)
            wait(inner)
            @test !isfile(nd._claim_path(run_dir)) && isempty(nd._HELD_CLAIMS)
        end
    end

    @testset "released when the process is terminated" begin
        # The exit hooks of the package run on SIGTERM; the claim goes with the process.
        # (The child writes to a file: with its standard output on a pipe a Julia process
        # that is terminated inside a wait can hang in its exit, hooks included.)
        run_dir = joinpath(base, "terminated")
        code = """
            using Nbody6Dynamics
            Nbody6Dynamics._with_launch_claim(ARGS[1]; entry = "resume_run") do
                println("held")
                flush(stdout)
                sleep(120)
            end
            """
        project = dirname(something(Base.active_project()))
        out = joinpath(base, "terminated.out")
        child = run(
            pipeline(
                `$(Base.julia_cmd()) --startup-file=no --project=$project -e $code $run_dir`;
                stdout = out,
                stderr = devnull,
            );
            wait = false,
        )
        waited(condition, seconds) = (t0 = time(); while !condition() && time() - t0 < seconds
            sleep(0.2)
        end; condition())
        @test waited(() -> isfile(out) && occursin("held", read(out, String)), 120)
        @test claim_of(run_dir)["pid"] == getpid(child)
        kill(child, Base.SIGTERM)
        exited = waited(() -> !process_running(child), 60)
        exited || kill(child, Base.SIGKILL)
        @test exited
        @test !isfile(nd._claim_path(run_dir))
    end

    @testset "a run that cannot be continued at present" begin
        run_dir = joinpath(base, "unsettled")
        @test nd._unsettled_segment(run_dir) == ""
        holder = sleeper()
        write_claim(run_dir; pid = getpid(holder))
        @test occursin(
            r"being started, continued or post-processed by process \d+",
            nd._unsettled_segment(run_dir),
        )
        ended!(holder)
        @test nd._unsettled_segment(run_dir) == ""       # a dead claim is replaced by the next entry
        write_claim(run_dir; host = "another-node", pid = 1, started = "1", job = "4242")
        @test occursin(
            r"claimed by process 1 on another-node \(Slurm job 4242\).* cannot be checked",
            nd._unsettled_segment(run_dir),
        )
        rm(nd._claim_path(run_dir))
        # a claim this process holds itself does not count
        @test nd._with_launch_claim(() -> nd._unsettled_segment(run_dir), run_dir; entry = "x") ==
              ""
    end

    @testset "the worker of a sweep point" begin
        point = mktempdir()
        write_claim(joinpath(point, "run"); host = "another-node", pid = 1, started = "1")
        # refused before the point is read: it has no configuration
        @test_throws r"continue_sweep_point: the run run is claimed by process 1 on another-node" nd.continue_sweep_point(
            point,
        )
    end

    # Several processes that reach a run at the same moment: one takes it. The file of
    # the claim loads no package, so the contenders are bare Julia processes that
    # include it; each tries once at the common start time and holds what it took
    # until the others have tried.
    @testset "contenders" begin
        source = joinpath(pkgdir(nd), "src", "pipeline", "claim.jl")
        script = """
            using TOML, Dates
            include(ARGS[1])
            while time() < parse(Float64, ARGS[3])
            end
            refusal = _try_launch_claim(ARGS[2]; entry = "contender")
            println(isempty(refusal) ? "took" : "refused")
            isempty(refusal) && sleep(4)
            """
        function contend(run_dir; n = 6)
            start = string(time() + 4.0)
            julia = `$(Base.julia_cmd()) --startup-file=no -e $script $source $run_dir $start`
            outputs = [IOBuffer() for _ in 1:n]
            processes =
                [run(pipeline(julia; stdout = o, stderr = devnull); wait = false) for o in outputs]
            foreach(wait, processes)
            return [strip(String(take!(o))) for o in outputs]
        end
        free = joinpath(base, "contended")
        answers = contend(free)
        @test count(==("took"), answers) == 1
        @test count(==("refused"), answers) == length(answers) - 1
        # the winner ended without releasing: its claim is dead, and again one takes it
        @test isfile(nd._claim_path(free))
        @test nd._claim_state(claim_of(free)) === :ended
        answers = contend(free)
        @test count(==("took"), answers) == 1
        @test count(==("refused"), answers) == length(answers) - 1
        @test !isfile(nd._claim_path(free) * ".break")
    end
end
