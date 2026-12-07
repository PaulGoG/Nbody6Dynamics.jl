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
        # a claim without a start time whose pid lives cannot be told from a later process
        # with that pid: refused like a claim of another host, removed on the caller's statement
        text = write_claim(run_dir; pid = getpid(other), started = "")
        @test nd._claim_state(claim_of(run_dir)) === :unknown
        @test_throws r"which cannot be checked from" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "x",
        )
        @test read(nd._claim_path(run_dir), String) == text
        @test occursin("process $(getpid(other))", nd._clear_launch_claim(run_dir))
        @test !isfile(nd._claim_path(run_dir))
        write_claim(run_dir; pid = getpid(other), started = "")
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

        # a dead claim with the file of a replacement beside it: nobody replaces the claim,
        # and nobody but its creator removes that file
        gone = sleeper()
        gone_pid = getpid(gone)
        ended!(gone)
        text = write_claim(run_dir; pid = gone_pid, started = "1")
        breaker = nd._claim_path(run_dir) * ".break"
        write(breaker, text)
        @test_throws r"is being replaced by process \d+ on .* remove it by hand" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "resume_run",
        )
        @test_throws r"confirm_segment_ended: the claim of the run remote is being replaced by .* remove it by hand" nd._clear_launch_claim(
            run_dir,
        )
        @test read(nd._claim_path(run_dir), String) == text && read(breaker, String) == text
        # removed by hand: the dead claim of this host is replaced by the next entry point
        rm(breaker)
        @test nd._clear_launch_claim(run_dir) == ""
        @test nd._with_launch_claim(() -> claim_of(run_dir)["pid"], run_dir; entry = "x") ==
              getpid()
        @test !isfile(nd._claim_path(run_dir)) && !isfile(breaker)
        # The file of a replacement of another host stays as well, whatever became of its
        # process: removed from here while that process is between its second reading of the
        # claim and its removal, it would let two processes take the run
        text = write_claim(run_dir; host = "another-node", pid = 1, started = "1")
        write(
            breaker,
            "host = \"another-node\"\npid = 77\nstarted = \"5\"\ntime = \"t\"\nentry = \"x\"\n",
        )
        @test_throws r"is being replaced by process 77 on another-node" nd._clear_launch_claim(
            run_dir,
        )
        @test read(nd._claim_path(run_dir), String) == text && isfile(breaker)
        rm(breaker)
        @test occursin("another-node", nd._clear_launch_claim(run_dir))
        @test !isfile(nd._claim_path(run_dir)) && !isfile(breaker)
        @test isempty(nd._HELD_BREAKERS)
        # nothing is touched while this process itself holds the claim
        @test nd._with_launch_claim(run_dir; entry = "x") do
            (nd._clear_launch_claim(run_dir), isfile(nd._claim_path(run_dir)))
        end == ("", true)
    end

    @testset "the claim appears with its content" begin
        # written beside the name and linked to it: no reader finds a claim half written, and
        # of two creations one succeeds
        path = joinpath(base, "atomic.claim")
        @test nd._create_exclusive(path, "a = 1\n") && read(path, String) == "a = 1\n"
        @test !nd._create_exclusive(path, "a = 2\n") && read(path, String) == "a = 1\n"
        @test filter(startswith("atomic"), readdir(base)) == ["atomic.claim"]
        # the form for a file system without hard links
        other = joinpath(base, "atomic_open.claim")
        @test nd._create_exclusive_open(other, "b = 1\n") && read(other, String) == "b = 1\n"
        @test !nd._create_exclusive_open(other, "b = 2\n") && read(other, String) == "b = 1\n"
    end

    @testset "waiting for a claim" begin
        run_dir = joinpath(base, "waited")
        holder = run(`sleep 4`; wait = false)
        write_claim(run_dir; pid = getpid(holder))
        t0 = time()
        @test_throws r"is being started, continued or post-processed by process" nd._with_launch_claim(
            () -> 1,
            run_dir;
            entry = "x",
            wait_seconds = 0.5,
        )
        @test 0.5 ≤ time() - t0 < 3.5
        # a task that waits holds up no other run of the process
        waiter = @async nd._with_launch_claim(() -> time(), run_dir; entry = "x", wait_seconds = 60)
        sleep(0.3)
        t1 = time()
        @test nd._with_launch_claim(() -> :free, joinpath(base, "waited_other"); entry = "y") ===
              :free
        @test time() - t1 < 0.9
        # the holder ends: the waiting task takes the claim of the dead process
        taken = fetch(waiter)
        @test 3.0 < taken - t0 < 30
        @test !process_running(holder)
        @test !isfile(nd._claim_path(run_dir)) && isempty(nd._HELD_CLAIMS)
    end

    @testset "a claim removed under a live process" begin
        # confirm_segment_ended on a run in use removes the claim of a process it cannot check;
        # an entry of that process nested in the first one finds the claim another's and stops
        run_dir = joinpath(base, "usurped")
        other = sleeper()
        outcome = nd._with_launch_claim(run_dir; entry = "outer") do
            rm(nd._claim_path(run_dir))
            write_claim(run_dir; pid = getpid(other))
            try
                nd._with_launch_claim(() -> :entered, run_dir; entry = "inner")
            catch e
                e isa ArgumentError ? e.msg : rethrow()
            end
        end
        @test occursin(
            "the claim this process holds on the run usurped is gone or another's",
            outcome,
        )
        # the outer entry leaves the other process's claim where it is
        @test claim_of(run_dir)["pid"] == getpid(other) && isempty(nd._HELD_CLAIMS)
        ended!(other)
        rm(nd._claim_path(run_dir))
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

    @testset "a replacement file of this process left without a note" begin
        # A creation that raised behind its link can leave the file of a replacement that names
        # this process and that the exit hook does not know: the next attempt removes it, and
        # the one after it takes the replacement
        run_dir = joinpath(mktempdir(), "left")
        breaker = nd._claim_path(run_dir) * ".break"
        write(breaker, nd._claim_text("resume_run"))
        @test !nd._take_breaker(breaker, nd._claim_text("resume_run"))
        @test !isfile(breaker) && isempty(nd._HELD_BREAKERS)
        @test nd._take_breaker(breaker, nd._claim_text("resume_run"))
        nd._drop_breaker(breaker)
        @test !isfile(breaker) && isempty(nd._HELD_BREAKERS)
        # the file of another process is left where it is
        write(breaker, "host = \"$(gethostname())\"\npid = 1\nstarted = \"1\"\nentry = \"x\"\n")
        @test !nd._take_breaker(breaker, nd._claim_text("resume_run"))
        @test isfile(breaker) && isempty(nd._HELD_BREAKERS)
    end

    @testset "a holder that cannot be inspected is not taken as ended" begin
        me = Dict{String,Any}(
            "host" => gethostname(),
            "pid" => Int(getpid()),
            "started" => nd._process_start(getpid()),
        )
        @test nd._claim_state(me) === :alive
        @test nd._claim_state(merge(me, Dict("started" => "1"))) === :ended
        # the claim records the PID namespace of its holder: in another one the pid names
        # another process or none, and the claim cannot be checked
        @test occursin("pid_namespace = \"$(nd._pid_namespace())\"", nd._claim_text("x"))
        @test nd._claim_state(merge(me, Dict("pid_namespace" => nd._pid_namespace()))) === :alive
        @test nd._claim_state(merge(me, Dict("pid_namespace" => "pid:[1]"))) === :unknown
        @test nd._claim_state(merge(me, Dict("pid_namespace" => ""))) === :alive
        # the null signal reaches a process of another user (pid 1 here), whose entry under
        # /proc a host may hide; no process has a pid that is not positive
        @test nd._process_exists(1)
        @test !nd._process_exists(0) && !nd._process_exists(-5)
        # a process that has ended and is not yet collected by its parent still answers the
        # signal: its state in /proc says that it has ended
        child = run(pipeline(`sleep 30`; stdout = devnull); wait = false)
        child_pid = Int(getpid(child))
        claim = Dict{String,Any}(
            "host" => gethostname(),
            "pid" => child_pid,
            "started" => nd._process_start(child_pid),
        )
        @test nd._claim_state(claim) === :alive
        # stopped without a wait of this process on it: libuv collects it at its own time, so
        # the state seen is that of an ended process, collected or not
        ccall(:kill, Cint, (Cint, Cint), child_pid, 9)
        ended = false
        for _ in 1:100
            (ended = nd._claim_state(claim) === :ended) && break
            sleep(0.05)
        end
        @test ended
    end
end
