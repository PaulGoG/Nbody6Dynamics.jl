# Launch claim of a run directory: one process at a time starts, continues or settles a
# run. The record of a running segment protects a run only from the moment it is written;
# the claim covers what lies before and behind it (the reading of the record, the initial
# conditions, the launch, the post-processing). The file uses TOML and Dates only.

"""Claim files this process holds ([`_claim_path`](@ref)), each with the depth of its nested entries."""
const _HELD_CLAIMS = Dict{String,Int}()

"""Guards [`_HELD_CLAIMS`](@ref): entry points may run in several tasks of one process."""
const _HELD_CLAIMS_LOCK = ReentrantLock()

"""Files of a replacement (`<claim>.break`) this process has created and not yet removed."""
const _HELD_BREAKERS = Set{String}()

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
again. `""` when the file cannot be read for any reason: the process does not exist,
its entry is hidden or closed to this user (`/proc` mounted with `hidepid`), or there
is no `/proc`.
"""
function _process_start(pid::Integer)::String
    return try
        # the command name, in parentheses, may hold blanks: the fields are counted behind it
        fields = split(last(rsplit(read("/proc/$(pid)/stat", String), ')'; limit = 2)))
        length(fields) ≥ 20 ? String(fields[20]) : ""
    catch e
        e isa Union{SystemError,Base.IOError,ArgumentError,EOFError} || rethrow()
        ""
    end
end

"""
    _process_exists(pid) -> Bool

Whether a process `pid` runs on this host, by the null signal (`kill(pid, 0)`): `true`
when it is delivered or refused for want of permission (a process of another user),
`false` when no such process exists (`ESRCH`) and for a pid that is not positive. The
system call reaches a process whose `/proc` entry this user cannot see. A process that
has ended and waits for its parent to collect it (state `Z` or `X` in
`/proc/<pid>/stat`) still answers the signal: it counts as ended where that file can be
read.
"""
function _process_exists(pid::Integer)::Bool
    0 < pid ≤ typemax(Cint) || return false
    if ccall(:kill, Cint, (Cint, Cint), pid, 0) != 0
        Libc.errno() == Libc.ESRCH && return false
    end
    state = try
        # the state letter is the first field behind the command name in parentheses
        lstrip(last(rsplit(read("/proc/$(pid)/stat", String), ')'; limit = 2)))
    catch e
        e isa Union{SystemError,Base.IOError,ArgumentError,EOFError} || rethrow()
        ""
    end
    return !(startswith(state, 'Z') || startswith(state, 'X'))
end

"""
    _pid_namespace() -> String

PID namespace of this process, the target of the link `/proc/self/ns/pid` (for example
`pid:[4026531836]`); `""` when it cannot be read. Pids name processes only within one
namespace: a container that shares the host name sees other processes under them.
"""
function _pid_namespace()::String
    return try
        readlink("/proc/self/ns/pid")
    catch e
        e isa Union{SystemError,Base.IOError} || rethrow()
        ""
    end
end

"""
    _claim_text(entry) -> String

The claim of this process as TOML: `host`, `pid`, `started` (the process start time,
[`_process_start`](@ref)), `pid_namespace` ([`_pid_namespace`](@ref)), `time`, the entry
point `entry`, and the Slurm job when the process runs in one.
"""
function _claim_text(entry::AbstractString)::String
    claim = Dict{String,Any}(
        "host" => gethostname(),
        "pid" => Int(getpid()),
        "started" => _process_start(getpid()),
        "pid_namespace" => _pid_namespace(),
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
created it, `false` when it was there. The text is written to a file of its own beside
`path`, which is then linked to the name: a hard link is one system call that fails when
the name exists, so of several processes one succeeds, and the name never exists without
its content (a reader cannot find a claim that is still being written). A link that is
reported as failed for an existing name counts as made when the file written here has
two names. On a file system without hard links the name is created with `O_CREAT` and
`O_EXCL` and written behind it.
"""
function _create_exclusive(path::AbstractString, text::AbstractString)::Bool
    scratch = string(path, ".", getpid(), ".", objectid(current_task()), ".", time_ns(), ".tmp")
    write(scratch, text)
    try
        hardlink(scratch, path)
        return true
    catch e
        e isa Base.IOError || rethrow()
        # the name exists. A network file system can report that for a link it has made (a
        # repeated request whose first answer was lost): the link count of the scratch file
        # tells whether the name is this call's
        e.code == Base.UV_EEXIST && return stat(scratch).nlink == 2
        return _create_exclusive_open(path, text)
    finally
        try
            rm(scratch; force = true)
        catch e
            e isa Union{SystemError,Base.IOError} || rethrow()
        end
    end
end

"""[`_create_exclusive`](@ref) by `O_CREAT` with `O_EXCL`, for a file system without hard links."""
function _create_exclusive_open(path::AbstractString, text::AbstractString)::Bool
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
`:ended` for a claim of this host, by its pid ([`_process_exists`](@ref)) and process
start time ([`_process_start`](@ref)); `:unknown` for a claim that cannot be checked from
here: one of another host, one without a holder, one of another PID namespace
([`_pid_namespace`](@ref); a claim without the key is taken to be of this one), one
whose pid is in use by a process whose start time cannot be read (hidden by `hidepid`),
and one without a start time whose pid is in use (the pid alone does not tell its
process from a later one). A holder that cannot be inspected is never taken as ended.
"""
function _claim_state(claim::AbstractDict)::Symbol
    pid = get(claim, "pid", nothing)
    (get(claim, "host", "") == gethostname() && pid isa Integer) || return :unknown
    namespace = string(get(claim, "pid_namespace", ""))
    (isempty(namespace) || namespace == _pid_namespace()) || return :unknown
    _process_exists(pid) || return :ended
    started = string(get(claim, "started", ""))
    isempty(started) && return :unknown
    current = _process_start(pid)
    isempty(current) && return :unknown
    return started == current ? :alive : :ended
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
caller's statement. A `.break` file is removed by the process that created it and by no
other: every removal of a claim happens inside one, so two processes that hold different
views of the claim cannot both act on it. One left behind by a process that died inside
its replacement refuses the run until it is removed by hand.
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
    _take_breaker(breaker, text) ||
        return "$entry: the claim of the run $name, left by a process that has ended, is being " *
               "replaced by $(_breaker_holder(breaker)) ($breaker); call again. A process " *
               "that died inside a replacement leaves that file: when no process is " *
               "replacing the claim, remove it by hand"
    try
        current = _read_claim(path)
        if current !== nothing
            (current == claim && _claim_state(current) === :ended) || return held(current)
            rm(path; force = true)
        end
        _create_exclusive(path, text) ||
            return held(something(_read_claim(path), Dict{String,Any}()))
    finally
        _drop_breaker(breaker)
    end
    return ""
end

"""
    _take_breaker(breaker, text) -> Bool

Create the file of a replacement for this process ([`_create_exclusive`](@ref)), noted
for the exit hook before it is created, so that an exit between the two finds it; the
note is withdrawn when the creation fails or finds the file there. `false` when another
process holds it, or another task of this process holds or is taking it (its note is
left alone).
"""
function _take_breaker(breaker::AbstractString, text::AbstractString)::Bool
    name = String(breaker)
    noted = lock(_HELD_CLAIMS_LOCK) do
        name in _HELD_BREAKERS && return false
        push!(_HELD_BREAKERS, name)
        return true
    end
    noted || return false
    taken = false
    try
        taken = _create_exclusive(name, text)
    finally
        if !taken
            # a creation that raised behind its link does not leave the file behind: only a
            # file that holds this process's own claim is removed
            try
                _release_claim_file(name)
            catch e
                e isa Union{SystemError,Base.IOError} || rethrow()
            finally
                lock(() -> delete!(_HELD_BREAKERS, name), _HELD_CLAIMS_LOCK)
            end
        end
    end
    return taken
end

"""Remove the file of a replacement that this process created ([`_take_breaker`](@ref))."""
function _drop_breaker(breaker::AbstractString)
    rm(breaker; force = true)
    lock(() -> delete!(_HELD_BREAKERS, String(breaker)), _HELD_CLAIMS_LOCK)
    return nothing
end

"""The holder of the file of a replacement `breaker` in words."""
function _breaker_holder(breaker::AbstractString)::String
    left = _read_claim(breaker)
    return left === nothing ? "a process that has just finished" : _claim_holder(left)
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
        sleep(1.0)
    end
end

"""
    _release_launch_claim(run_dir) -> Bool

Remove the launch claim of `run_dir` when it is this process's own; `false` when the
file is absent or holds another claim.
"""
_release_launch_claim(run_dir::AbstractString)::Bool = _release_claim_file(_claim_path(run_dir))

"""Whether the claim file `path` holds the claim of this process (host, pid and start time)."""
function _own_claim(path::AbstractString)::Bool
    claim = _read_claim(path)
    claim === nothing && return false
    return get(claim, "host", "") == gethostname() &&
           get(claim, "pid", nothing) == Int(getpid()) &&
           string(get(claim, "started", "")) == _process_start(getpid())
end

"""[`_release_launch_claim`](@ref) for the claim file `path`."""
function _release_claim_file(path::AbstractString)::Bool
    _own_claim(path) || return false
    rm(path; force = true)
    return true
end

"""
    _with_launch_claim(f, run_dir; entry, wait_seconds = 0)

Call `f()` while this process holds the launch claim of `run_dir`, and release the claim
behind it. When another process holds the claim an `ArgumentError` with the holder is
raised, after `wait_seconds` of attempts repeated every second ([`_try_launch_claim`](@ref)).
An entry point called from another one of the same process (the pipeline form calls the
plain one) finds the claim held and takes none, after checking that the file is still
this process's own: a claim that was removed under a live process
([`confirm_segment_ended`](@ref) on a run in use) is refused there. `entry` names the
entry point in the claim and in a refusal. A run directory whose parent does not exist is
given no claim: `f` reports that directory itself. The claim is one of the process: two
tasks of one process on the same run do not exclude each other, and a task that waits
for the claim of one run does not hold up the tasks of the process on other runs.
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
    deadline = time() + wait_seconds
    while true
        # one attempt under the lock, so that a second task of this process finds the claim
        # held; the wait between attempts is outside it
        refusal = lock(_HELD_CLAIMS_LOCK) do
            depth = get(_HELD_CLAIMS, key, 0)
            if depth > 0
                _own_claim(key) || throw(
                    ArgumentError(
                        "$entry: the claim this process holds on the run " *
                        "$(basename(rstrip(abspath(run_dir), '/'))) is gone or another's ($key): " *
                        "it was removed while the run was in use; nothing is done",
                    ),
                )
                _HELD_CLAIMS[key] = depth + 1
                return ""
            end
            # noted before the file can exist, so that an exit inside the attempt finds the
            # claim it has created; the hook removes only a file that holds this process's
            # own claim, so a note without a file is harmless
            _HELD_CLAIMS[key] = 1
            attempt = ""
            returned = false
            try
                attempt = _try_launch_claim(run_dir; entry = entry)
                returned = true
            finally
                if !returned
                    # an attempt that raised does not leave a claim it created behind it
                    try
                        _release_claim_file(key)
                    catch e
                        e isa Union{SystemError,Base.IOError} || rethrow()
                    finally
                        delete!(_HELD_CLAIMS, key)
                    end
                elseif !isempty(attempt)
                    delete!(_HELD_CLAIMS, key)
                end
            end
            return attempt
        end
        isempty(refusal) && break
        time() < deadline || throw(ArgumentError(refusal))
        sleep(1.0)
    end
    try
        return f()
    finally
        # the entry that leaves last releases, whichever took the claim; the file goes before
        # the count, so that the exit hook still knows a claim whose removal was cut short
        lock(_HELD_CLAIMS_LOCK) do
            depth = get(_HELD_CLAIMS, key, 1) - 1
            if depth > 0
                _HELD_CLAIMS[key] = depth
            else
                _release_claim_file(key)
                delete!(_HELD_CLAIMS, key)
            end
        end
    end
end

"""
    _release_claims_at_exit()

Process-exit hook: remove the launch claims this process still holds and the files of a
replacement it has open (an exit inside an entry point, as after a termination signal).
Only files that hold this process's own claim are removed, so a path noted for a file
that was never created, or that another process holds, is left as it is.
"""
function _release_claims_at_exit()
    # the lock is taken when it is free and not waited for: the hook may run at a safepoint
    # inside a task that holds it
    locked = trylock(_HELD_CLAIMS_LOCK)
    try
        # each table is read on its own: one caught in the middle of an update costs its
        # own entries (their files stay, as after a kill) and not those of the other
        paths = String[]
        try
            append!(paths, keys(_HELD_CLAIMS))
        catch e
            e isa InterruptException && rethrow()
        end
        try
            append!(paths, _HELD_BREAKERS)
        catch e
            e isa InterruptException && rethrow()
        end
        for path in paths
            try
                _release_claim_file(path)
            catch e
                e isa Union{SystemError,Base.IOError} || rethrow()
            end
        end
    finally
        locked && unlock(_HELD_CLAIMS_LOCK)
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
from here (another host, an unreadable file, no start time) is removed under the same
exclusive `.break` file a replacement uses, after it has been read again inside it, so
that neither a second call nor a process that replaces the claim meanwhile loses a live
claim. A `.break` file that is there is another process's and is not touched: the call
is refused, with the instruction to remove the file by hand when no process is
replacing the claim (a process that died inside its replacement leaves one). Nothing is
touched while this process itself holds the claim.
"""
function _clear_launch_claim(run_dir::AbstractString)::String
    path = _claim_path(run_dir)
    lock(() -> get(_HELD_CLAIMS, path, 0) > 0, _HELD_CLAIMS_LOCK) && return ""
    name = basename(rstrip(abspath(run_dir), '/'))
    breaker = path * ".break"
    replacing() = ArgumentError(
        "confirm_segment_ended: the claim of the run $name is being replaced by " *
        "$(_breaker_holder(breaker)) ($breaker); call again. A process that died inside a " *
        "replacement leaves that file: when no process is replacing the claim, remove it " *
        "by hand",
    )
    ispath(breaker) && throw(replacing())
    claim = _read_claim(path)
    claim === nothing && return ""
    state = _claim_state(claim)
    state === :alive && throw(
        ArgumentError(
            "confirm_segment_ended: the run $name is being started, continued or " *
            "post-processed by $(_claim_holder(claim)) ($path)",
        ),
    )
    state === :ended && return ""
    _take_breaker(breaker, _claim_text("confirm_segment_ended")) || throw(replacing())
    cleared = ""
    try
        current = _read_claim(path)
        if current !== nothing && current == claim
            rm(path; force = true)
            cleared = _claim_holder(claim)
        end
    finally
        _drop_breaker(breaker)
    end
    return cleared
end
