# Launch claim of a run directory: one process at a time starts, continues or settles a
# run. The record of a running segment protects a run only from the moment it is written;
# the claim covers what lies before and behind it (the reading of the record, the initial
# conditions, the launch, the post-processing). The file uses TOML and Dates only.

"""Claim files this process holds ([`_claim_path`](@ref)), each with the depth of its nested entries."""
const _HELD_CLAIMS = Dict{String,Int}()

"""Guards [`_HELD_CLAIMS`](@ref): entry points may run in several tasks of one process."""
const _HELD_CLAIMS_LOCK = ReentrantLock()

"""
    _claim_path(run_dir) -> String

File of the launch claim of `run_dir`: `<run_dir>.claim`, beside the directory, so
that the claim can be taken before the directory exists and is not copied with it.
Symbolic links are resolved, in the path of the directory when it exists and in the
path of its parent otherwise: a run reached through a link has the same claim.
"""
function _claim_path(run_dir::AbstractString)::String
    path = rstrip(abspath(run_dir), '/')
    resolved = if ispath(path)
        realpath(path)
    elseif isdir(dirname(path))
        joinpath(realpath(dirname(path)), basename(path))
    else
        path
    end
    return resolved * ".claim"
end

"""
    _process_start(pid) -> String

Start time of the process `pid` on this host in clock ticks since boot, as text (field
22 of `/proc/<pid>/stat`): with the pid it names one process, where a pid alone is used
again. `""` when the process does not exist or the file cannot be read (no `/proc`).
"""
function _process_start(pid::Integer)::String
    path = "/proc/$(pid)/stat"
    isfile(path) || return ""
    return try
        # the command name, in parentheses, may hold blanks: the fields are counted behind it
        fields = split(last(rsplit(read(path, String), ')'; limit = 2)))
        length(fields) ≥ 20 ? String(fields[20]) : ""
    catch e
        e isa Union{SystemError,Base.IOError} || rethrow()
        ""
    end
end

"""
    _process_exists(pid) -> Bool

Whether a process `pid` runs on this host: its entry under `/proc`, unless that is
the entry of a process that has ended and waits for its parent to collect it (state
`Z` or `X` in `/proc/<pid>/stat`); without `/proc`, the answer of the null signal (a
process of another user counts).
"""
function _process_exists(pid::Integer)::Bool
    pid > 0 || return false
    if isdir("/proc")
        isdir("/proc/$(pid)") || return false
        state = try
            strip(last(rsplit(read("/proc/$(pid)/stat", String), ')'; limit = 2)))
        catch e
            e isa Union{SystemError,Base.IOError} || rethrow()
            return false
        end
        return !(startswith(state, 'Z') || startswith(state, 'X'))
    end
    return ccall(:kill, Cint, (Cint, Cint), pid, 0) == 0 || Libc.errno() == Libc.EPERM
end

"""
    _claim_text(entry) -> String

The claim of this process as TOML: `host`, `pid`, `started` (the process start time,
[`_process_start`](@ref)), `time`, the entry point `entry`, and the Slurm job when the
process runs in one.
"""
function _claim_text(entry::AbstractString)::String
    claim = Dict{String,Any}(
        "host" => gethostname(),
        "pid" => Int(getpid()),
        "started" => _process_start(getpid()),
        "time" => Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"),
        "entry" => String(entry),
    )
    job = get(ENV, "SLURM_JOB_ID", "")
    isempty(job) || (claim["slurm_job_id"] = job)
    return sprint(io -> TOML.print(io, claim))
end

"""
    _create_exclusive(path, text) -> Bool

Create the file `path` with the content `text` unless it exists: `true` when this call
created it, `false` when it was there. The creation is one system call (`O_CREAT` with
`O_EXCL`), so of several processes one succeeds.
"""
function _create_exclusive(path::AbstractString, text::AbstractString)::Bool
    flags = Base.Filesystem.JL_O_CREAT | Base.Filesystem.JL_O_EXCL | Base.Filesystem.JL_O_WRONLY
    file = try
        Base.Filesystem.open(path, flags, 0o644)
    catch e
        (e isa Base.IOError && e.code == Base.UV_EEXIST) || rethrow()
        return false
    end
    try
        write(file, text)
    finally
        close(file)
    end
    return true
end

"""
    _read_claim(path) -> Union{Nothing,Dict{String,Any}}

The claim in `path`: `nothing` when there is none, the parsed file otherwise. A file
that does not parse yet is read again for a second (its writer creates it before it
writes it); one that still does not is returned as an empty table, a claim of an
unknown holder.
"""
function _read_claim(path::AbstractString)::Union{Nothing,Dict{String,Any}}
    for attempt in 1:6
        isfile(path) || return nothing
        text = try
            read(path, String)
        catch e
            e isa Union{SystemError,Base.IOError} || rethrow()
            return nothing
        end
        parsed = TOML.tryparse(text)
        (parsed isa AbstractDict && haskey(parsed, "pid")) && return Dict{String,Any}(parsed)
        attempt < 6 && Libc.systemsleep(0.2)
    end
    return Dict{String,Any}()
end

"""
    _claim_state(claim) -> Symbol

Whether the holder of `claim` ([`_read_claim`](@ref)) still exists: `:alive` or
`:ended` for a claim of this host, by its pid and process start time
([`_process_start`](@ref); a claim without a start time is judged by the pid alone),
`:unknown` for a claim of another host or without a holder, which cannot be checked
from here.
"""
function _claim_state(claim::AbstractDict)::Symbol
    pid = get(claim, "pid", nothing)
    (get(claim, "host", "") == gethostname() && pid isa Integer) || return :unknown
    _process_exists(pid) || return :ended
    started = string(get(claim, "started", ""))
    return isempty(started) || started == _process_start(pid) ? :alive : :ended
end

"""
    _claim_holder(claim) -> String

The holder of `claim` in words, for a refusal.
"""
function _claim_holder(claim::AbstractDict)::String
    isempty(claim) && return "an unknown process (the claim file is not readable)"
    job = string(get(claim, "slurm_job_id", ""))
    return "process $(get(claim, "pid", "?")) on $(get(claim, "host", "an unknown host"))" *
           (isempty(job) ? "" : " (Slurm job $job)") *
           " since $(get(claim, "time", "an unknown time"))" *
           " ($(get(claim, "entry", "unknown entry")))"
end

"""
    _try_launch_claim(run_dir; entry) -> String

Take the launch claim of `run_dir` for this process: `""` when it was taken, otherwise
why not, with the holder named. A claim of this host whose process has ended is
replaced; the replacement is made under a second exclusive file (`<claim>.break`),
inside which the claim is read again, so that of several processes that find the same
dead claim one takes it and the others are refused. A claim of another host cannot be
checked and is refused until [`confirm_segment_ended`](@ref) has removed it on the
caller's statement, and so is a `.break` file left by a process that died inside the
replacement.
"""
function _try_launch_claim(run_dir::AbstractString; entry::AbstractString)::String
    path = _claim_path(run_dir)
    text = _claim_text(entry)
    _create_exclusive(path, text) && return ""
    claim = _read_claim(path)
    # released between the two calls
    claim === nothing && _create_exclusive(path, text) && return ""
    claim === nothing && (claim = something(_read_claim(path), Dict{String,Any}()))
    name = basename(rstrip(abspath(run_dir), '/'))
    held(by) =
        "$entry: the run $name is being started, continued or post-processed by " *
        "$(_claim_holder(by)); nothing is done ($path)"
    state = _claim_state(claim)
    state === :alive && return held(claim)
    state === :unknown &&
        return "$entry: the run $name is claimed by $(_claim_holder(claim)), which cannot be " *
               "checked from $(gethostname()). When that process has ended, " *
               "confirm_segment_ended(\"$run_dir\") removes the claim ($path)"
    breaker = path * ".break"
    _create_exclusive(breaker, text) ||
        return "$entry: the claim of the run $name, left by a process that has ended, is being " *
               "replaced by another process ($breaker); call again. When no process is doing " *
               "so, confirm_segment_ended(\"$run_dir\") removes both files"
    try
        current = _read_claim(path)
        if current !== nothing
            (current == claim && _claim_state(current) === :ended) || return held(current)
            rm(path; force = true)
        end
        _create_exclusive(path, text) ||
            return held(something(_read_claim(path), Dict{String,Any}()))
    finally
        rm(breaker; force = true)
    end
    return ""
end

"""
    _acquire_launch_claim(run_dir; entry, wait_seconds = 0)

Take the launch claim of `run_dir` for this process ([`_try_launch_claim`](@ref)) or
raise an `ArgumentError` with the reason. With `wait_seconds > 0` a refused attempt is
repeated every second until that time has passed: a job that starts while the call
that submitted it is still returning finds the claim free a moment later.
"""
function _acquire_launch_claim(
    run_dir::AbstractString;
    entry::AbstractString,
    wait_seconds::Real = 0,
)
    deadline = time() + wait_seconds
    while true
        refusal = _try_launch_claim(run_dir; entry = entry)
        isempty(refusal) && return nothing
        time() < deadline || throw(ArgumentError(refusal))
        Libc.systemsleep(1.0)
    end
end

"""
    _release_launch_claim(run_dir) -> Bool

Remove the launch claim of `run_dir` when it is this process's own; `false` when the
file is absent or holds another claim.
"""
_release_launch_claim(run_dir::AbstractString)::Bool = _release_claim_file(_claim_path(run_dir))

"""[`_release_launch_claim`](@ref) for the claim file `path`."""
function _release_claim_file(path::AbstractString)::Bool
    claim = _read_claim(path)
    claim === nothing && return false
    own =
        get(claim, "host", "") == gethostname() &&
        get(claim, "pid", nothing) == Int(getpid()) &&
        string(get(claim, "started", "")) == _process_start(getpid())
    own || return false
    rm(path; force = true)
    return true
end

"""
    _with_launch_claim(f, run_dir; entry, wait_seconds = 0)

Call `f()` while this process holds the launch claim of `run_dir`
([`_acquire_launch_claim`](@ref), which raises when another process holds it, after
`wait_seconds` of repeated attempts), and release the claim behind it. An entry point called from another one of the same
process (the pipeline form calls the plain one) finds the claim held and takes none.
`entry` names the entry point in the claim and in a refusal. A run directory whose
parent does not exist is given no claim: `f` reports that directory itself. The claim
is one of the process: two tasks of one process on the same run do not exclude each
other.
"""
function _with_launch_claim(
    f,
    run_dir::AbstractString;
    entry::AbstractString,
    wait_seconds::Real = 0,
)
    isdir(dirname(rstrip(abspath(run_dir), '/'))) || return f()
    # the file is named once: the directory may come into being while the claim is held
    key = _claim_path(run_dir)
    lock(_HELD_CLAIMS_LOCK) do
        held = get(_HELD_CLAIMS, key, 0) > 0
        held && (_HELD_CLAIMS[key] += 1)
        # taken under the lock: a second task of this process then finds it held
        held || (
            _acquire_launch_claim(run_dir; entry = entry, wait_seconds = wait_seconds);
            _HELD_CLAIMS[key] = 1
        )
    end
    try
        return f()
    finally
        # the entry that leaves last releases, whichever took the claim
        lock(_HELD_CLAIMS_LOCK) do
            depth = get(_HELD_CLAIMS, key, 1) - 1
            if depth > 0
                _HELD_CLAIMS[key] = depth
            else
                delete!(_HELD_CLAIMS, key)
                _release_claim_file(key)
            end
        end
    end
end

"""
    _release_claims_at_exit()

Process-exit hook: remove the launch claims this process still holds (an exit inside
an entry point, as after a termination signal).
"""
function _release_claims_at_exit()
    # no lock: the hook may run at a safepoint inside a task that holds it
    for key in collect(keys(_HELD_CLAIMS))
        try
            _release_claim_file(key)
        catch e
            e isa Union{SystemError,Base.IOError} || rethrow()
        end
    end
    return nothing
end

"""
    _clear_launch_claim(run_dir) -> String

Remove the launch claim of `run_dir` on the caller's statement that its holder has
ended ([`confirm_segment_ended`](@ref)), and return the holder in words; `""` when
there is nothing to remove. A claim of this host is left to the next entry point: a
live one refuses it with an `ArgumentError` here, a dead one is replaced by whoever
takes the claim next ([`_try_launch_claim`](@ref)). A claim that cannot be checked
from here (another host, an unreadable file) is removed under the same exclusive
`.break` file a replacement uses, after it has been read again inside it, so that
neither a second call nor a process that replaces the claim meanwhile loses a live
claim. A `.break` file left by a process that died inside a replacement is removed
first, unless it is of this host and alive. Nothing is touched while this process
itself holds the claim.
"""
function _clear_launch_claim(run_dir::AbstractString)::String
    path = _claim_path(run_dir)
    lock(() -> get(_HELD_CLAIMS, path, 0) > 0, _HELD_CLAIMS_LOCK) && return ""
    name = basename(rstrip(abspath(run_dir), '/'))
    breaker = path * ".break"
    cleared = String[]
    left = _read_claim(breaker)
    if left !== nothing
        _claim_state(left) === :alive && throw(
            ArgumentError(
                "confirm_segment_ended: the claim of the run $name is being replaced by " *
                "$(_claim_holder(left)) ($breaker)",
            ),
        )
        rm(breaker; force = true)
        push!(cleared, _claim_holder(left))
    end
    claim = _read_claim(path)
    claim === nothing && return join(cleared, "; ")
    state = _claim_state(claim)
    state === :alive && throw(
        ArgumentError(
            "confirm_segment_ended: the run $name is being started, continued or " *
            "post-processed by $(_claim_holder(claim)) ($path)",
        ),
    )
    state === :ended && return join(cleared, "; ")
    _create_exclusive(breaker, _claim_text("confirm_segment_ended")) || throw(
        ArgumentError(
            "confirm_segment_ended: the claim of the run $name is being replaced by another " *
            "process ($breaker); call again",
        ),
    )
    try
        current = _read_claim(path)
        if current !== nothing && current == claim
            rm(path; force = true)
            push!(cleared, _claim_holder(claim))
        end
    finally
        rm(breaker; force = true)
    end
    return join(unique(cleared), "; ")
end
