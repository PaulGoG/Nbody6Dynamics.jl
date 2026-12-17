# =============================================================================
# Restart dump selection and the join of segments
# =============================================================================

"""
    _dump_complete(path) -> Bool

Whether `path` holds a complete Fortran unformatted sequential file: a chain
of records `[n::Int32][n bytes][n::Int32]` with matching length markers,
ending exactly at a record boundary, with at least two records. A dump cut
short by a kill ends inside a record and fails the test. `false` when the
file is absent.
"""
function _dump_complete(path::AbstractString)::Bool
    isfile(path) || return false
    nbytes = filesize(path)
    return open(path) do io
        nrec = 0
        while !eof(io)
            nbytes - position(io) < 4 && return false
            n = read(io, Int32)
            (n < 0 || nbytes - position(io) < Int(n) + 4) && return false
            skip(io, n)
            read(io, Int32) == n || return false
            nrec += 1
        end
        return position(io) == nbytes && nrec ≥ 2
    end
end

"""
    _dump_counts(path) -> Union{Nothing,@NamedTuple{ntot, npairs, n, nmerge, nsub}}

Particle and subsystem counters of a COMMON dump, read from its first two
records (`mydump.F`: the ten array sizes of `params.h`, then `NTOT`,
`NPAIRS`, `NTTOT` and the integer block `/NAMES/`, whose first entries are
`N`, `NNBMAX`, `NCRIT`, `NFIX`, `NMERGE`, `NSUB`): total bodies, KS pairs,
single bodies and centres of mass, stable hierarchies, and active triple,
quad or chain subsystems. `nothing` when the file is absent or its first
records do not have that shape.
"""
function _dump_counts(path::AbstractString)
    isfile(path) || return nothing
    return open(path) do io
        filesize(path) ≥ 4 + 40 + 4 + 4 + 36 || return nothing
        read(io, Int32) == 40 || return nothing
        skip(io, 44)
        read(io, Int32) ≥ 36 || return nothing
        v = [read(io, Int32) for _ in 1:9]
        return (
            ntot = Int(v[1]),
            npairs = Int(v[2]),
            n = Int(v[4]),
            nmerge = Int(v[8]),
            nsub = Int(v[9]),
        )
    end
end

"""
    _dump_ttot(path) -> Float64

Time `TTOT` [NB] the COMMON dump at `path` was written at, read from the file: the
`REAL*8` word 158 of `/PARAMS/` in its second record (`mydump.F`: `NTOT`, `NPAIRS`,
`NTTOT`, the 85 integers of `/NAMES/` and the 168 four-byte words of `/COUNTS/`
precede that block). It is the value of the dump's stdout line, where the file name
holds it rounded to the decimals of `DTADJ` (`string_left.f`). `NaN` when the file
is absent or too short, when its second record does not have the length that
follows from the array sizes of its first ([`_dump_record2_bytes`](@ref); a dump with
another COMMON layout), and when the value does not round to the time of the name.
"""
function _dump_ttot(path::AbstractString)::Float64
    isfile(path) || return NaN
    m = match(r"^comm\.[12]_[0-9]*\.?([0-9]*)$", basename(path))
    t_name = _dump_time(basename(path))
    (m === nothing || isnan(t_name)) && return NaN
    words = 3 + 85 + 168                          # 4-byte words before /PARAMS/
    payload = 4 * words + 8 * 158                 # record 2 up to and including TTOT
    t = open(path) do io
        filesize(path) ≥ 4 + 40 + 4 + 4 + payload || return NaN
        read(io, Int32) == 40 || return NaN
        sizes = [Int(read(io, Int32)) for _ in 1:10]
        skip(io, 4)
        record2 = read(io, Int32)
        (record2 == _dump_record2_bytes(sizes) && record2 ≥ payload) || return NaN
        skip(io, payload - 8)
        return read(io, Float64)
    end
    # The time of the name is itself rounded to a Float64, hence the last term
    half_unit = 0.5 * exp10(-length(something(m.captures[1])))
    return (isfinite(t) && abs(t - t_name) ≤ half_unit * (1 + 1.0e-9) + eps(t_name)) ? t : NaN
end

"""
    _dump_record2_bytes(sizes) -> Int

Length in bytes of the second record of a COMMON dump whose first record holds the
array sizes `sizes` (`mydump.F`: `NMAX`, `KMAX`, `LMAX`, `MMAX`, `MLD`, `MLR`, `MLV`,
`MCL`, `NCMAX`, `NTMAX`): `NTOT`, `NPAIRS`, `NTTOT` and the blocks of `NA` to `NS`
four-byte words (`NA = 85`, `NB = 168`, `NC = 530`, `ND = 381 + MLR + MLD + MLV`,
`NE = 24`, `NG = 132`, `NL = 99`, `NM = 60`, `NO = 20 MCL + 16`, `NP = 32 NTMAX`,
`NQ = 31 MMAX`, `NS = 44 MMAX`).
"""
function _dump_record2_bytes(sizes::AbstractVector{<:Integer})::Int
    length(sizes) == 10 || throw(ArgumentError("ten array sizes expected; got $(length(sizes))"))
    mmax, mld, mlr, mlv, mcl, ntmax = sizes[4], sizes[5], sizes[6], sizes[7], sizes[8], sizes[10]
    words =
        3 +
        85 +
        168 +
        530 +
        (381 + mlr + mld + mlv) +
        24 +
        132 +
        99 +
        60 +
        (20 * mcl + 16) +
        32 * ntmax +
        31 * mmax +
        44 * mmax
    return 4 * words
end

"""
    _dump_time_exact(out_dir, name) -> Float64

Time [NB] of the dump `name` in `out_dir` when it has no stdout line: the one the
file holds ([`_dump_ttot`](@ref)), else the rounded one of its name
([`_dump_time`](@ref)).
"""
function _dump_time_exact(out_dir::AbstractString, name::AbstractString)::Float64
    t = _dump_ttot(joinpath(out_dir, name))
    return isnan(t) ? _dump_time(name) : t
end

"""
    _restartable(path) -> Bool

Whether the dump at `path` can start a restart: complete
([`_dump_complete`](@ref)) and not written during triple, quad or chain
regularization (`NSUB > 0`, [`_dump_counts`](@ref); a file whose counters
cannot be read is judged by completeness alone). The engine skips its
periodic dumps while a subsystem is active ("no restart with NSUB > 0",
`chterm.f`), but before `v2026.07.6` it wrote the END RUN dump and
the dump of an energy-check halt regardless; the subsystem's state is not
part of the dump.
"""
function _restartable(path::AbstractString)::Bool
    _dump_complete(path) || return false
    counts = _dump_counts(path)
    return counts === nothing || counts.nsub == 0
end

"""
    _resume_dump(out_dir, stdout_path) -> Union{Nothing,_DumpMarker}

Dump an interrupted run is restarted from: the last dump reported in the
stdout capture ([`_dump_markers`](@ref)) whose file in `out_dir` is
restartable ([`_restartable`](@ref): complete, no active subsystem). The
markers are searched from the last to the first; a file name is examined
once, at its last marker, because a dump rewritten later holds what that
last marker wrote. A complete dump passed over for an active subsystem is
named in a warning. When no reported dump qualifies, the latest dump file by
name ([`_latest_dump`](@ref)) is taken if restartable, with `line_end = -1`:
such a dump has no stdout line, its time is read from the file
([`_dump_time_exact`](@ref)), and the stdout capture cannot be cut at it. A dump
reported after a
`CALCULATIONS HALTED` line ([`_halt_position`](@ref)) is never taken: it
holds the state that failed the energy check. `nothing` when no restartable
dump exists.
"""
function _resume_dump(
    out_dir::AbstractString,
    stdout_path::AbstractString,
)::Union{Nothing,_DumpMarker}
    markers = _dump_markers(stdout_path)
    halt_pos = _halt_position(stdout_path)
    halted = Set{String}(mk.file for mk in markers if halt_pos ≥ 0 && mk.line_end > halt_pos)
    seen = Set{String}()
    for mk in Iterators.reverse(markers)
        mk.file in seen && continue
        push!(seen, mk.file)
        if mk.file in halted
            @warn "Dump $(mk.file) (t = $(mk.time_nb)) was written by the energy halt and holds " *
                  "the state that failed the check; taking an earlier one"
            continue
        end
        path = joinpath(out_dir, mk.file)
        _restartable(path) && return mk
        _dump_complete(path) &&
            @warn "Dump $(mk.file) (t = $(mk.time_nb)) was written inside a subsystem " *
                  "(NSUB > 0) and cannot start a restart; taking an earlier one"
    end
    name = _latest_dump(out_dir)
    if name !== nothing && !(name in halted) && _restartable(joinpath(out_dir, name))
        return (file = name, time_nb = _dump_time_exact(out_dir, name), line_end = -1)
    end
    return nothing
end

"""
    _halt_position(stdout_path) -> Int

Byte position after the last `CALCULATIONS HALTED` line of the stdout
capture, `-1` when there is none. The dump the engine writes after that
line holds the state that failed the energy check: a restart from it dies
at once (SIGFPE on the I3 runs of 2026-10-31), so [`_resume_dump`](@ref)
passes over every dump reported after it.
"""
function _halt_position(stdout_path::AbstractString)::Int
    isfile(stdout_path) || return -1
    pos = -1
    open(stdout_path) do io
        while !eof(io)
            line = readline(io)
            occursin("CALCULATIONS HALTED", line) && (pos = Int(position(io)))
        end
    end
    return pos
end

"""
    _marker_block_end(stdout_path, marker) -> Int

Byte position after the lines the engine prints with a dump: from
`marker.line_end` on, the ` W MYDUMP` and ` NA-NS=` lines that follow the
` MYDUMP` line are skipped. Returns `marker.line_end` when none follows.
Raises an `ArgumentError` for a marker without a stdout line
(`line_end < 0`).
"""
function _marker_block_end(stdout_path::AbstractString, marker::_DumpMarker)::Int
    marker.line_end ≥ 0 || throw(
        ArgumentError("dump $(marker.file) has no stdout line (line_end = $(marker.line_end))"),
    )
    return open(stdout_path) do io
        seek(io, marker.line_end)
        while !eof(io)
            pos = position(io)
            s = lstrip(readline(io; keep = true))
            (startswith(s, "W MYDUMP") || startswith(s, "NA-NS=")) || return pos
        end
        return position(io)
    end
end

"""
    _series_cut_offset(path, t_max; sigdigits = nothing) -> Union{Nothing,Int}

Byte offset of the first record line of a series file whose time (first
column) exceeds `t_max` by more than 10⁻⁹ max(1, |`t_max`|); lines
that are empty or whose first token is not a number are headers and are
skipped. `nothing` when no record lies beyond `t_max` or the file is absent.

`sigdigits` is the number of significant digits the file prints its times
with, when that is fewer than the tolerance resolves (`esc.11`: six). The cut
is then taken at `t_max` as the engine prints it with that many digits (to
nearest, an exact tie to the even digit, as the `E` edit descriptor of
gfortran rounds): a record written at `t_max` stays whichever way its stamp
was rounded, and so does every record written before it. Records of later
times that print the same stamp cannot be told from it and stay as well. The
stamp is compared to four units of its last place, not to the tolerance above.
"""
function _series_cut_offset(
    path::AbstractString,
    t_max::Real;
    sigdigits::Union{Nothing,Integer} = nothing,
)::Union{Nothing,Int}
    isfile(path) || return nothing
    t = Float64(t_max)
    t_cut = if sigdigits !== nothing && isfinite(t)
        stamp = parse(Float64, @sprintf("%.*E", sigdigits - 1, t))
        stamp + 4 * eps(stamp)
    else
        t + 1.0e-9 * max(1.0, abs(t))
    end
    return open(path) do io
        while !eof(io)
            pos = position(io)
            tokens = split(readline(io; keep = true))
            isempty(tokens) && continue
            t = tryparse(Float64, first(tokens))
            t === nothing && continue
            t > t_cut && return pos
        end
        return nothing
    end
end

"""
    _move_tail(path, offset, dest) -> Int

Move the bytes of `path` from `offset` to the end into the new file `dest`
and truncate `path` to `offset`; returns the number of bytes moved. An
existing `dest` is kept as a `#k` sibling ([`_backup_existing`](@ref)), and
the tail is written before `path` is truncated. Nothing is written when
`offset` is at or beyond the end of `path`.
"""
function _move_tail(path::AbstractString, offset::Integer, dest::AbstractString)::Int
    offset ≥ 0 || throw(ArgumentError("offset must be ≥ 0; got $offset"))
    offset ≥ filesize(path) && return 0
    mkpath(dirname(dest))
    _backup_existing(dest)
    tail = open(path) do io
        seek(io, offset)
        read(io)
    end
    write(dest, tail)
    open(path, "r+") do io
        truncate(io, offset)
    end
    return length(tail)
end

"""
    _time_unit_myr(out_dir) -> Float64

Time unit T* in Myr per N-body time unit, from the first record of
`global.30` in `out_dir` with a positive N-body time (column 1 in N-body
units, column 2 in Myr). `NaN` when the file is absent or holds no such
record.
"""
function _time_unit_myr(out_dir::AbstractString)::Float64
    path = joinpath(out_dir, "global.30")
    isfile(path) || return NaN
    return open(path) do io
        for line in eachline(io)
            tokens = split(line)
            length(tokens) ≥ 2 || continue
            t_nb = tryparse(Float64, tokens[1])
            t_myr = tryparse(Float64, tokens[2])
            (t_nb === nothing || t_myr === nothing) && continue
            t_nb > 0 && return t_myr / t_nb
        end
        return NaN
    end
end

"""
    _timestamped_time(name) -> Float64

Time in the name of a time-stamped output file `<letters>.<digits>_<time>`
(`conf.3_12.5` → 12.5, `sev.83_3` → 3.0); `NaN` for any other name.
"""
function _timestamped_time(name::AbstractString)::Float64
    m = match(r"^[A-Za-z]+\.\d+_([0-9][0-9.]*(?:[eE][+-]?\d+)?)$", name)
    m === nothing && return NaN
    return something(tryparse(Float64, something(m.captures[1])), NaN)
end

"""
    _discard_after(out_dir, stdout_path, marker; segment, last_status) -> Dict{String,Any}

Prepare `out_dir` for a restart from the dump `marker` by moving aside what
the interrupted segment `segment` wrote after that dump, which the next
segment writes again. Moved to `discarded/segment_<segment>/` in `out_dir`:

  - the stdout capture after the dump's block of lines, as `<name>.tail`
    (only when the marker has a stdout line, `line_end ≥ 0`);
  - the records of `lagr.7`, `global.30`, `esc.11` (N-body units) and
    `event.35` (Myr, converted with [`_time_unit_myr`](@ref)) beyond the
    dump time, as `<name>.tail`;
  - the time-stamped files ([`_timestamped_time`](@ref)) with a time beyond
    the dump time, whole, except the dump itself.

A segment with `last_status` `"stopped"`, `"completed"` or `"span_end"` restarted from
the dump it wrote as it ended is left as it is ([`_ended_on_dump`](@ref)): the lines
that close it stay. A checkpoint before the end of a segment that stopped or ended
without a dump of its own (`KZ(1) = 0`) leaves an interval the restart repeats. Nothing is deleted:
tails are written before a file is truncated, and an earlier file of the
same name in the destination is kept as a `#k` sibling.

The returned record holds `dir` (the destination relative to `out_dir`, or
`""` when nothing was moved), `moved` (sorted names under it), `t_from` (dump
time) and `t_to` (time of the last `ADJUST:` line, the dump time when none),
`clean` (`true` for the segment left as it is: the restart repeats nothing),
and `uncut`: the non-empty appended files the package cannot cut by time
(`<letters>.<digits>` outside the four series and `dat.10`, and `err1000`),
which hold the interval `(t_from, t_to]` twice after the restart.
"""
function _discard_after(
    out_dir::AbstractString,
    stdout_path::AbstractString,
    marker::_DumpMarker;
    segment::Integer,
    last_status::AbstractString,
)::Dict{String,Any}
    t_d = marker.time_nb
    t_to = _last_adjust_time(stdout_path)
    result = Dict{String,Any}(
        "dir" => "",
        "moved" => String[],
        "uncut" => String[],
        "t_from" => t_d,
        "t_to" => isnan(t_to) ? t_d : t_to,
        "clean" => false,
    )
    if last_status in ("stopped", "completed", "span_end") &&
       _ended_on_dump(stdout_path, marker, last_status)
        result["clean"] = true
        return result
    end

    dest_dir = joinpath(out_dir, "discarded", "segment_$(segment)")
    tol(t) = 1.0e-9 * max(1.0, abs(t))
    moved = String[]

    # Stdout capture after the dump's block of lines
    if marker.line_end ≥ 0
        cut = _marker_block_end(stdout_path, marker)
        if cut < filesize(stdout_path)
            tail_name = basename(stdout_path) * ".tail"
            _move_tail(stdout_path, cut, joinpath(dest_dir, tail_name))
            push!(moved, tail_name)
        end
    end

    # Series files, cut by time; T* is read before global.30 is cut. The escapers of
    # the dump's own adjustment are removed before the dump and not written again;
    # esc.11 stamps them with six digits (escape.F, 1P,E13.5), the others with 17.
    # Escapers of a later adjustment that print the stamp of the dump time stay.
    t_unit = _time_unit_myr(out_dir)
    for (name, factor, sigdigits) in (
        ("lagr.7", 1.0, nothing),
        ("global.30", 1.0, nothing),
        ("esc.11", 1.0, 6),
        ("event.35", t_unit, nothing),
    )
        path = joinpath(out_dir, name)
        (isfile(path) && !isnan(factor)) || continue
        off = _series_cut_offset(path, t_d * factor; sigdigits = sigdigits)
        off === nothing && continue
        _move_tail(path, off, joinpath(dest_dir, name * ".tail"))
        push!(moved, name * ".tail")
    end

    # Time-stamped files written after the dump
    for f in readdir(out_dir)
        f == marker.file && continue
        src = joinpath(out_dir, f)
        isfile(src) || continue
        t = _timestamped_time(f)
        (!isnan(t) && t > t_d + tol(t_d)) || continue
        mkpath(dest_dir)
        dest = joinpath(dest_dir, f)
        _backup_existing(dest)
        mv(src, dest)
        push!(moved, f)
    end

    # Appended files without a time column
    series = ("lagr.7", "global.30", "esc.11", "event.35", "dat.10")
    uncut = sort!(
        filter(readdir(out_dir)) do f
            p = joinpath(out_dir, f)
            isfile(p) && filesize(p) > 0 && occursin(r"^[A-Za-z]+\.\d+$", f) && !(f in series)
        end,
    )
    err_path = joinpath(out_dir, "err1000")
    isfile(err_path) && filesize(err_path) > 0 && push!(uncut, "err1000")

    result["moved"] = sort(moved)
    result["uncut"] = uncut
    result["dir"] = isempty(moved) ? "" : joinpath("discarded", "segment_$(segment)")
    return result
end

"""
    _ended_on_dump(stdout_path, marker, last_status) -> Bool

Whether the dump `marker` is the one the engine wrote as the run ended, so that a
restart from it repeats nothing. It must be the last dump the stdout capture
reports. For `last_status` `"stopped"`, a `COMMON SAVED AT` line follows it: the
engine prints that line only after the dump that terminates the run, at a stop
request and at its run-time limit alike, and prints neither with `KZ(1) = 0`
(`intgrt.F`). For `"completed"` and `"span_end"`, the dump follows the last `END RUN` line
([`_END_RUN`](@ref); the END RUN dump with `KZ(1) > 0`), or it precedes that line at
the `TTOT` the line reports, to the 10⁻⁸ time units of its `F16.8` field (the
checkpoint of the final adjustment with `KZ(1) = 0`, `adjust.F`). An `END RUN` line
whose time cannot be read gives no clean join in the second case. A checkpoint
before the end of a run that stopped or ended without a dump of its own, or a dump
of an earlier segment, is not.
"""
function _ended_on_dump(
    stdout_path::AbstractString,
    marker::_DumpMarker,
    last_status::AbstractString,
)::Bool
    markers = _dump_markers(stdout_path)
    (
        isempty(markers) ||
        last(markers).file != marker.file ||
        last(markers).line_end != marker.line_end
    ) && return false
    terminal = -1                  # end of the last END RUN line
    ttot = NaN                     # the TTOT it reports
    saved_after = false            # a COMMON SAVED AT line after the dump
    open(stdout_path) do io
        while !eof(io)
            line = readline(io)
            if occursin(_END_RUN, line)
                terminal = Int(position(io))
                ttot = _end_run_ttot(line)
            elseif position(io) > marker.line_end && occursin("COMMON SAVED AT", line)
                saved_after = true
            end
        end
    end
    last_status == "stopped" && return saved_after
    terminal ≥ 0 || return false
    terminal < marker.line_end && return true
    # F16.8 against the full precision of the dump line: 5×10⁻⁹ at most, at any time
    return isfinite(ttot) && abs(marker.time_nb - ttot) ≤ 1.0e-8
end

"""
    _tcrit_of(inp_path) -> Float64

End time `TCRIT` of an engine input file, read as the restart input reads it: the
`TCRIT` entry of the `&ININPUT` group the engine finds below `&INNBODY6`, there once
([`_restart_blocks`](@ref), [`_scalar_token`](@ref)); an error otherwise, as for a
group the package does not read to its end.
"""
function _tcrit_of(inp_path::AbstractString)::Float64
    input = _restart_blocks(read(inp_path, String), inp_path)[2]
    token = _scalar_token(input, "TCRIT", "the &ININPUT block of $inp_path")
    return _parse_fortran_float(SubString(input.text, first(token), last(token)))
end

"""
    _run_end_time(info, original_inp) -> Float64

End time of a run in N-body units: `TCRIT` of its original input, or the later end
`t_start + tcrit_extra` of any restart segment in the record `info` (the parsed
`RUN_INFO.toml`). A resume continues to this time, so an extension given to a restart
persists through the later segments of its chain, and a restart for a shorter span does
not shorten the run.
"""
function _run_end_time(info::AbstractDict, original_inp::AbstractString)::Float64
    t_end = _tcrit_of(original_inp)
    for s in get(info, "segments", Any[])
        s isa AbstractDict && get(s, "kind", "") == "restart" || continue
        t0 = get(s, "t_start", nothing)
        dt = get(s, "tcrit_extra", nothing)
        (t0 isa Real && dt isa Real && dt > 0) && (t_end = max(t_end, Float64(t0) + Float64(dt)))
    end
    return t_end
end

"""
    _capture_dtmin(stdout_path; offset = 0) -> Float64

`DTMIN` of the engine at the last adjustment of the stdout capture from byte `offset` on
(the line `RMIN = … DTMIN = …` that `adjust.F` prints with each `ADJUST:` line, two
digits); `NaN` when the capture has none.
"""
function _capture_dtmin(stdout_path::AbstractString; offset::Integer = 0)::Float64
    (isfile(stdout_path) && filesize(stdout_path) ≥ offset) || return NaN
    dtmin = NaN
    open(stdout_path) do io
        seek(io, offset)
        for line in eachline(io)
            m = match(r"\bDTMIN =\s*([0-9.]+[EeDd][+-]?[0-9]+)", line)
            m === nothing && continue
            value = tryparse(Float64, replace(something(m.captures[1]), r"[Dd]" => "E"))
            value === nothing || (dtmin = value)
        end
    end
    return dtmin
end

"""
    _end_slack(original_inp, stdout_path = ""; offset = 0) -> Float64

How far below its end time the engine ends a run: it tests `TTOT > TCRIT − 20 DTMIN` at an
adjustment (`adjust.F`), so the adjustment at which a run ends can lie up to `20 DTMIN`
before `TCRIT`. `DTMIN` is the engine's own at the last adjustment of the capture
`stdout_path` behind `offset` ([`_capture_dtmin`](@ref)): the engine changes it during a
run when `KZ(16)` or `KZ(17)` is set, at `check.f` under `KZ(2) > 1` and in
`chmod_chain.f` under `KZ(16) > 2`, and the printed value covers all of these. The line
prints two digits: where the printed value equals the `DTMIN` of the original input at
those digits (the input's value printed with two digits is the printed value), the
input's value is taken, since the print is that value rounded. Without that line it is
the `DTMIN` of the original input; 0 when neither gives one. Under `KZ(17) > 0` the
engine rescales `DTMIN` between that line and its test (`check.f`, by a factor between
0.67 and 1.1): the slack is then known to that much, and a run whose end falls into that
band of the slack can be recorded on the wrong side of it, which costs one adjustment
interval more or fewer than an uninterrupted run and nothing else.
"""
function _end_slack(
    original_inp::AbstractString,
    stdout_path::AbstractString = "";
    offset::Integer = 0,
)::Float64
    printed = isempty(stdout_path) ? NaN : _capture_dtmin(stdout_path; offset = offset)
    given = _input_value(original_inp, "DTMIN")
    input_dtmin = given === nothing ? NaN : given
    dtmin = if !(isfinite(printed) && printed > 0)
        input_dtmin
    elseif isfinite(input_dtmin) &&
           input_dtmin > 0 &&
           @sprintf("%.1E", input_dtmin) == @sprintf("%.1E", printed)
        # the print is the input's value at two digits
        input_dtmin
    else
        printed
    end
    return (isfinite(dtmin) && dtmin > 0) ? 20.0 * dtmin : 0.0
end

"""
    _span_status(status, segment, t_end, t_run_end; t_end_tol = 1e-8, end_slack = 0) -> String

The status to record for a segment that the stdout capture shows as `status`:
`"span_end"` instead of `"completed"` when the segment record `segment` is a restart
whose span `t_start + tcrit_extra` ends before the run's end time `t_run_end`
([`_run_end_time`](@ref)) and the engine did not reach that time either. `t_end` is
the time the engine reached ([`_segment_reached`](@ref); `NaN` or `nothing` when the
capture does not show it): the engine tests its end time at an adjustment, so a span
that ends between two of them runs to the later one, which may be the run's end.
`t_end_tol` is the precision of `t_end` as printed (absolute, plus 10⁻⁹ of the end
time); the span itself compares to 10⁻⁹ of the end time. Every other status is
returned as it is, and so is `"completed"` for a first segment, for a record without
the two entries and for an end time that is not finite.

An engine that ends for another reason than its end time prints `END RUN` too: the
body count at or below `NCRIT`, or the physical time limit `TCRTP0`. In a restart for
a shorter span that is recorded as `"span_end"`; the resume that follows meets the
same condition at its first adjustment, ends there and is recorded as `"completed"`,
one adjustment interval later than a run that was not restarted.
"""
function _span_status(
    status::AbstractString,
    segment::AbstractDict,
    t_end::Union{Nothing,Real},
    t_run_end::Real;
    t_end_tol::Real = 1.0e-8,
    end_slack::Real = 0.0,
)::String
    (status == "completed" && get(segment, "kind", "") == "restart") || return String(status)
    t0 = get(segment, "t_start", nothing)
    Δt = get(segment, "tcrit_extra", nothing)
    (t0 isa Real && Δt isa Real && isfinite(t_run_end)) || return "completed"
    scale = 1.0e-9 * max(1.0, abs(Float64(t_run_end)))
    Float64(t0) + Float64(Δt) < Float64(t_run_end) - scale || return "completed"
    # the engine ends the run at the first adjustment beyond its end time less `end_slack`
    reached = Float64(t_run_end) - Float64(end_slack) - scale - t_end_tol
    (t_end isa Real && isfinite(t_end) && t_end ≥ reached) && return "completed"
    return "span_end"
end

"""
    _recorded_end_time(stdout_path; offset = 0, stopped = false) -> Float64

The end time a segment record carries, from the part of the stdout capture from byte
`offset` on: with `stopped` (a stop with a stop dump) the time of the last dump marker,
else the time the engine reached ([`_segment_reached`](@ref): its `END RUN` line, which
after a deferred end lies past the last `ADJUST:` line, else that line); `NaN` when the
capture shows neither. Every place that closes a segment takes it from here.
"""
function _recorded_end_time(
    stdout_path::AbstractString;
    offset::Integer = 0,
    stopped::Bool = false,
)::Float64
    stopped && return last(_dump_markers(stdout_path; offset = offset)).time_nb
    return _segment_reached(stdout_path; offset = offset).time
end

"""
Half a unit of the last of the six digits in which an `ADJUST:` line prints the time `t`
(`1P,E15.5`): what the printed time can differ from the engine's by.
"""
_adjust_time_resolution(t::Real)::Float64 =
    (t == 0 || !isfinite(t)) ? 0.0 : 0.5 * exp10(floor(log10(abs(Float64(t)))) - 5) * (1 + 1.0e-9)

"""
    _segment_reached(stdout_path; offset = 0) -> @NamedTuple{time::Float64, tol::Float64}

The time the engine reached in the part of the stdout capture from byte `offset` on,
with the precision it is printed to: `TTOT` of the last `END RUN` line (`F16.8`:
10⁻⁸), else the time of the last `ADJUST:` line (`1P,E15.5`, six digits: 10⁻⁵ of the
time). `NaN` when the capture shows neither.
"""
function _segment_reached(
    stdout_path::AbstractString;
    offset::Integer = 0,
)::@NamedTuple{time::Float64, tol::Float64}
    none = (time = NaN, tol = 0.0)
    (isfile(stdout_path) && filesize(stdout_path) ≥ offset) || return none
    ttot = NaN
    open(stdout_path) do io
        seek(io, offset)
        for line in eachline(io)
            occursin(_END_RUN, line) && (ttot = _end_run_ttot(line))
        end
    end
    isfinite(ttot) && return (time = ttot, tol = 1.0e-8)
    t_adjust = _last_adjust_time(stdout_path; offset = offset)
    isnan(t_adjust) && return none
    return (time = t_adjust, tol = _adjust_time_resolution(t_adjust))
end

"""
    _span_status(status, run_dir, index, stdout_path; offset = 0,
                 out_dir = joinpath(run_dir, "output")) -> String

[`_span_status`](@ref) for segment `index` of `run_dir`: the record and the run's end
time are read from `RUN_INFO.toml` and the original input in `out_dir`, the time the
engine reached from the capture `stdout_path` behind `offset`
([`_segment_reached`](@ref)). `status` is returned as it is when the record or the
input cannot be read: a run whose input the package does not read cannot be
restarted by it. Uses only TOML parsing and file reads, since it also runs from a
process-exit hook.
"""
function _span_status(
    status::AbstractString,
    run_dir::AbstractString,
    index::Integer,
    stdout_path::AbstractString;
    offset::Integer = 0,
    out_dir::AbstractString = joinpath(run_dir, "output"),
)::String
    status == "completed" || return String(status)
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return "completed"
    return try
        info = TOML.parsefile(info_path)
        segments = get(info, "segments", Any[])
        k = findfirst(s -> s isa AbstractDict && get(s, "index", nothing) == index, segments)
        input_file = get(get(info, "run", Dict{String,Any}()), "input_file", "")
        original = joinpath(out_dir, input_file isa AbstractString ? input_file : "")
        if k === nothing || !isfile(original)
            "completed"
        else
            reached = _segment_reached(stdout_path; offset = offset)
            _span_status(
                status,
                segments[k],
                reached.time,
                _run_end_time(info, original);
                t_end_tol = reached.tol,
                end_slack = _end_slack(original, stdout_path; offset = offset),
            )
        end
    catch e
        # an input the package does not read is refused with an ErrorException (`_namelist_block`)
        e isa Union{TOML.ParserError,ArgumentError,ErrorException,SystemError,Base.IOError} ||
            rethrow()
        "completed"
    end
end

"""
    _reopen_pipeline(run_dir) -> Bool

Clear the `[pipeline] completed` marker of `run_dir/RUN_INFO.toml` before a further engine
segment: the products it certifies belong to the engine output that segment changes.
The table keeps its other entries and records `reopened`. Returns whether a marker was
cleared.
"""
function _reopen_pipeline(run_dir::AbstractString)::Bool
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return false
    d = TOML.parsefile(info_path)
    p = get(d, "pipeline", nothing)
    (p isa AbstractDict && get(p, "completed", false) === true) || return false
    p["completed"] = false
    p["reopened"] = Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
    _atomic_write_toml(info_path, d)
    return true
end

"""
    _segment_liveness(segment, out_dir) -> Symbol

Whether the engine of the segment record `segment` is still running: `:alive`,
`:ended`, or `:unknown` when that cannot be checked from here. The launch script
(`pid`) and the engine (`engine_pid`, which outlives a script that was killed
alone) are looked up on this host: when one of them exists and belongs to `out_dir`
([`_process_names`](@ref)) the segment is alive, whatever host the record names (a
host is recorded by its name, which can change; a process that names the output
directory is the run's). Without such a process the segment has ended when the
record is of this host. A record of another host is `:unknown`: its processes
cannot be seen from here, and no scheduler is asked. The callers refuse such a
record ([`_refuse_running_segment`](@ref)) until [`confirm_segment_ended`](@ref)
has closed it.
"""
function _segment_liveness(segment::AbstractDict, out_dir::AbstractString)::Symbol
    any(k -> _process_names(get(segment, k, 0), out_dir), ("pid", "engine_pid")) && return :alive
    return get(segment, "host", "") == gethostname() ? :ended : :unknown
end

"""
    _recorded_place(segment) -> String

Where the segment record `segment` says its engine runs: the host, and its Slurm
job when the record holds one.
"""
function _recorded_place(segment::AbstractDict)::String
    job = string(get(segment, "slurm_job_id", ""))
    host = string(get(segment, "host", ""))
    return (isempty(host) ? "an unknown host" : host) * (isempty(job) ? "" : " (Slurm job $job)")
end

"""
    _process_names(pid, dir) -> Bool

Whether a process `pid` exists on this host whose command line names the directory
`dir`: an argument that is `dir` or a path below it as it stands
([`_names_literally`](@ref)), or one that is a path into it once symbolic links are
resolved on both sides ([`_names_resolved`](@ref)). The launch script and the engine
are started by their absolute paths in the output directory, so a run directory
reached through a link, at the launch or here, is the same directory. `false` for a
`pid` that is not a positive integer and for a process that ends while its command
line is read.
"""
function _process_names(pid, dir::AbstractString)::Bool
    (pid isa Integer && pid > 0) || return false
    cmdline_path = "/proc/$(pid)/cmdline"
    isfile(cmdline_path) || return false
    return try
        cmdline = read(cmdline_path, String)
        _names_literally(cmdline, dir) || _names_resolved(cmdline, dir)
    catch e
        e isa Union{SystemError,Base.IOError} || rethrow()
        false
    end
end

"""
    _names_literally(cmdline, dir) -> Bool

Whether an argument of the command line `cmdline` (arguments separated by NUL) is
the absolute path of `dir` or a path below it, compared as text. A directory beside
`dir` whose name begins with the name of `dir` (`output_old` beside `output`) is
another directory.
"""
function _names_literally(cmdline::AbstractString, dir::AbstractString)::Bool
    target = rstrip(abspath(dir), '/')
    isempty(target) && return false
    return any(split(cmdline, '\0'; keepempty = false)) do argument
        argument == target || startswith(argument, target * "/")
    end
end

"""
    _names_resolved(cmdline, dir) -> Bool

Whether an argument of the command line `cmdline` (arguments separated by NUL, as
`/proc/<pid>/cmdline` holds them) is an absolute path that exists and lies in the
directory `dir`, with symbolic links resolved in both. The argument counts by the
directory that holds it as well, so an engine copy in `dir` that is itself a link
to a file elsewhere is still a file of `dir`.
"""
function _names_resolved(cmdline::AbstractString, dir::AbstractString)::Bool
    ispath(dir) || return false
    target = realpath(dir)
    within(path) = path == target || startswith(path, target * "/")
    for argument in split(cmdline, '\0'; keepempty = false)
        (isabspath(argument) && ispath(argument)) || continue
        within(realpath(argument)) && return true
        parent, name = dirname(argument), basename(argument)
        # a name in that directory, not the way out of it (`dir/.` is `dir` and counted above)
        (isempty(name) || name == "..") && continue
        (ispath(parent) && within(joinpath(realpath(parent), name))) && return true
    end
    return false
end

"""
    _last_status(segment, stdout_path) -> String

Status of the segment record `segment`: its `status` entry when present and
not empty. A record written before that entry existed gives `completed` when
its `completed` flag is set, and otherwise the status
[`_segment_status`](@ref) reads from the stdout capture `stdout_path`, from
the record's `stdout_offset` on and with its `exit_status`. Such a record
holds no offset, so the capture is read from its start: with the flag unset an
`END RUN` found there belongs to an earlier segment, and the status is read
from what follows the last such line (`killed` when nothing tells otherwise).
"""
function _last_status(segment::AbstractDict, stdout_path::AbstractString)::String
    status = get(segment, "status", "")
    isempty(status) || return String(status)
    completed = get(segment, "completed", nothing)
    completed === true && return "completed"
    offset = Int(get(segment, "stdout_offset", 0))
    exit_status = get(segment, "exit_status", nothing)
    status = _segment_status(stdout_path; offset = offset, exit_status = exit_status)
    (status == "completed" && completed === false) || return status
    return _segment_status(
        stdout_path;
        offset = _after_last_end_run(stdout_path; offset = offset),
        exit_status = exit_status,
    )
end

"""
    _after_last_end_run(stdout_path; offset = 0) -> Int

Byte position behind the last `END RUN` ([`_END_RUN`](@ref)) in the part of the
stdout capture that [`_stdout_tail`](@ref) reads from `offset` on, the last `window`
bytes at most; `offset` when that part holds none or the file is absent.
"""
function _after_last_end_run(
    stdout_path::AbstractString;
    offset::Integer = 0,
    window::Integer = 65536,
)::Int
    isfile(stdout_path) || return Int(offset)
    return open(stdout_path) do io
        start = max(Int(offset), filesize(io) - window, 0)
        seek(io, start)
        tail = read(io, String)
        found = nothing
        for m in eachmatch(_END_RUN, tail)
            found = m
        end
        found === nothing ? Int(offset) : start + found.offset - 1 + ncodeunits(found.match)
    end
end

"""
    _segment_end(stdout_path, segment, run_dir) -> NamedTuple

What the stdout capture shows of the end of the segment record `segment` of
`run_dir`, as a driver that witnessed it records it: the `status`
[`_segment_status`](@ref) reads from the segment's part of the capture
(`"span_end"` for a restart that reached the end of a span short of the run's end
time, [`_span_status`](@ref)), its stop dump (`stop_dump`, empty without one) and
its end time `t_end` (of that dump for a stop, else the time the engine reached,
[`_segment_reached`](@ref): its `END RUN` line, which after a deferred end lies past the
last `ADJUST:` line, or that line; `NaN` when the capture shows neither). Nothing is written.
"""
function _segment_end(
    stdout_path::AbstractString,
    segment::AbstractDict,
    run_dir::AbstractString,
)::@NamedTuple{status::String, t_end::Float64, stop_dump::String}
    offset = Int(get(segment, "stdout_offset", 0))
    status = _segment_status(stdout_path; offset = offset)
    stop_dump = _stop_dump(stdout_path; offset = offset)
    t_end = _recorded_end_time(
        stdout_path;
        offset = offset,
        stopped = status == "stopped" && !isempty(stop_dump),
    )
    index = get(segment, "index", nothing)
    index isa Integer && (
        status = _span_status(
            status,
            run_dir,
            index,
            stdout_path;
            offset = offset,
            out_dir = dirname(abspath(stdout_path)),
        )
    )
    return (status = status, t_end = t_end, stop_dump = stop_dump)
end

"""
    _close_open_segment(run_dir, segment, segment_end; end_confirmed = "") -> String

Close the segment record `segment`, left `running`, with the end `segment_end`
([`_segment_end`](@ref)) and `reconciled = true`; returns the status. A record that
is closed on the caller's statement ([`confirm_segment_ended`](@ref)) keeps that
statement as `end_confirmed`.
"""
function _close_open_segment(
    run_dir::AbstractString,
    segment::AbstractDict,
    segment_end::NamedTuple;
    end_confirmed::AbstractString = "",
)::String
    index = Int(segment["index"])
    fields = Dict{String,Any}("reconciled" => true, "stop_dump" => segment_end.stop_dump)
    isempty(end_confirmed) || (fields["end_confirmed"] = String(end_confirmed))
    _close_segment(
        run_dir,
        index;
        status = segment_end.status,
        t_end = isnan(segment_end.t_end) ? nothing : segment_end.t_end,
        fields = fields,
    )
    @info "Segment $index was left open; closed as $(segment_end.status) from the stdout capture"
    return segment_end.status
end

"""
    _settle_last_segment(run_dir, out_dir, stdout_path, segment; caller) -> String

Status of the last segment record `segment` of the run in `run_dir`
([`_last_status`](@ref)), with a record left `running` settled first: an
`ArgumentError` named after `caller` unless its engine is known to have ended
([`_refuse_running_segment`](@ref)), and otherwise the record is closed with what
the stdout capture shows of its end ([`_segment_end`](@ref),
[`_close_open_segment`](@ref)). A continuation must not start beside a running
engine, nor judge the join on a status nobody recorded.
"""
function _settle_last_segment(
    run_dir::AbstractString,
    out_dir::AbstractString,
    stdout_path::AbstractString,
    segment::AbstractDict;
    caller::AbstractString,
)::String
    status = _last_status(segment, stdout_path)
    status == "running" || return status
    _refuse_running_segment(run_dir, out_dir, segment; caller = caller)
    return _close_open_segment(run_dir, segment, _segment_end(stdout_path, segment, run_dir))
end

"""
    _refuse_running_segment(run_dir, out_dir, segment; caller)

An `ArgumentError` named after `caller` unless the engine of the segment record
`segment`, left `running`, is known to have ended ([`_segment_liveness`](@ref)):
while it is alive on this host, and for a record of another host, whose engine
cannot be looked up from here. The second error names the host, its Slurm job and
[`confirm_segment_ended`](@ref), which closes such a record on the caller's
statement. Nothing is written.
"""
function _refuse_running_segment(
    run_dir::AbstractString,
    out_dir::AbstractString,
    segment::AbstractDict;
    caller::AbstractString,
)
    liveness = _segment_liveness(segment, out_dir)
    index = get(segment, "index", "?")
    liveness === :alive && throw(
        ArgumentError(
            "$caller: segment $index of $(basename(run_dir)) is still running (pid " *
            "$(get(segment, "pid", "unknown")) on $(get(segment, "host", "")))",
        ),
    )
    liveness === :unknown && throw(
        ArgumentError(
            "$caller: segment $index of $(basename(run_dir)) is recorded as running on " *
            "$(_recorded_place(segment)), which cannot be checked from $(gethostname()); a " *
            "continuation beside a running engine would corrupt the run. Once that engine " *
            "has ended, confirm_segment_ended(\"$run_dir\") closes the record",
        ),
    )
    return nothing
end

"""
    _unsettled_segment(run_dir) -> String

Why the run in `run_dir` cannot be continued at present, as far as its launch claim
and its last segment record tell: empty unless another process holds the claim (alive
on this host, or of a host that cannot be checked from here; a claim this process
holds itself and one whose process has ended do not count), or the record is left
`running` with an engine that is alive on this host or cannot be looked up from here
([`_segment_liveness`](@ref)). For a caller that continues several runs and has to
know before it starts any ([`resume_sweep`](@ref)); nothing is written.
"""
function _unsettled_segment(run_dir::AbstractString)::String
    claim_file = _claim_path(run_dir)
    if !lock(() -> get(_HELD_CLAIMS, claim_file, 0) > 0, _HELD_CLAIMS_LOCK)
        claim = _read_claim(claim_file)
        state = claim === nothing ? :ended : _claim_state(claim)
        state === :alive && return "the run is being started, continued or post-processed by " *
               _claim_holder(something(claim))
        state === :unknown &&
            return "the run is claimed by $(_claim_holder(something(claim))), which cannot " *
                   "be checked from $(gethostname())"
    end
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return ""
    segments = get(TOML.parsefile(info_path), "segments", Any[])
    isempty(segments) && return ""
    last = segments[end]
    get(last, "status", "") == "running" || return ""
    liveness = _segment_liveness(last, joinpath(run_dir, "output"))
    index = get(last, "index", "?")
    liveness === :alive &&
        return "segment $index is still running (pid $(get(last, "pid", "unknown")) on " *
               "$(get(last, "host", "")))"
    liveness === :unknown &&
        return "segment $index is recorded as running on $(_recorded_place(last))"
    return ""
end

"""
    confirm_segment_ended(run_dir) -> String

State that the engine of the last segment of the run in `run_dir` has ended, and
close its record with what the stdout capture shows of its end; returns the status
the record has then (`completed`, `stopped`, `killed`, …).

A segment whose driver was killed with its record still `running` is settled by
[`resume_run`](@ref), [`restart_simulation`](@ref) and [`submit_restart`](@ref)
themselves on the host that ran it, where the processes of the record can be looked
up. From any other host (a login node, for a segment that ran on a compute node)
they refuse the record, since an engine that is still running there cannot be told
from one that was killed. Calling this function is the statement that it has ended.
A continuation started while that engine still runs puts two engines into one
output directory, so check first: on the host of the record, that the processes
`pid` and `engine_pid` of the record are gone; or with the scheduler, that the job
the record names (`slurm_job_id`) has ended, where the scheduler ends the processes
of a job with it. Slurm does with `ProctrackType = proctrack/cgroup`
(`scontrol show config`); under `proctrack/pgid` and `proctrack/linuxproc` it can
miss a process that left its process group, as the engine does, which runs in a
session of its own.

A record closed on that statement keeps it as `end_confirmed` (date and the host of
the call), with `reconciled = true`. Where the processes of the record can be
looked up, they are: an engine that is alive on this host is refused with an
`ArgumentError`, and a record of this host whose engine has ended is closed
without a statement. A last segment that is not recorded as `running` is left as
it is. For the points of a
sweep ([`resume_sweep`](@ref) refuses a re-entry over such records) the call is
made for each point's run directory, `<sweep_dir>/<point id>/run`.

# Example
```julia
# job 4711 was ended at its time limit; its node holds no process of the record
confirm_segment_ended("runs/merger_demo_20261104_120000_ab12")
submit_restart("runs/merger_demo_20261104_120000_ab12")
```

The statement covers the launch claim of the run as well (the file
`<run_dir>.claim`, taken by every call that starts, continues or settles the run). A
claim of another host cannot be checked from here and is removed by this call, with
its holder named in the log: the process, its host and its Slurm job are the ones the
refusal named that sent the caller here, and the caller states that this process has
ended too. It may be another process than the engine of the record: a job that was
killed while it generated initial conditions or post-processed holds a claim and no
running record. A claim of this host whose process is alive refuses the call.
"""
function confirm_segment_ended(run_dir::AbstractString)::String
    run_dir = abspath(run_dir)
    # the statement covers the launch claim as well: one left by a process that was
    # killed, on a host that cannot be checked from here, would refuse every later call
    cleared = _clear_launch_claim(run_dir)
    isempty(cleared) ||
        @info "Launch claim of $(basename(run_dir)) removed on the caller's statement: $cleared"
    return _with_launch_claim(run_dir; entry = "confirm_segment_ended") do
        _confirm_segment_ended(run_dir)
    end
end

"""[`confirm_segment_ended`](@ref) under the launch claim of the run."""
function _confirm_segment_ended(run_dir::AbstractString)::String
    out_dir = joinpath(run_dir, "output")
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || throw(
        ArgumentError("confirm_segment_ended: $info_path not found; the run has no segment record"),
    )
    segments = get(TOML.parsefile(info_path), "segments", Any[])
    isempty(segments) && throw(ArgumentError("confirm_segment_ended: $info_path lists no segment"))
    cfg = load_config(joinpath(run_dir, "config.toml"))
    stdout_path = joinpath(out_dir, cfg.postprocess.stdout_file)
    last = segments[end]
    index = get(last, "index", "?")
    status = _last_status(last, stdout_path)
    if status != "running"
        @info "Segment $index of $(basename(run_dir)) is recorded as $status; nothing to confirm"
        return status
    end
    liveness = _segment_liveness(last, out_dir)
    liveness === :alive && throw(
        ArgumentError(
            "confirm_segment_ended: segment $index of $(basename(run_dir)) is still running " *
            "(pid $(get(last, "pid", "unknown")) on $(get(last, "host", "")))",
        ),
    )
    statement =
        liveness === :unknown ?
        Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS") * " on $(gethostname())" : ""
    return _close_open_segment(
        run_dir,
        last,
        _segment_end(stdout_path, last, run_dir);
        end_confirmed = statement,
    )
end

"""
    _restart_preflight(cfg, base_dir, original_inp, tcrit_extra; tcrtp0 = nothing, kz = nothing,
                       engine = :run, out_dir = dirname(original_inp))

The checks of a restart launch that need no write, made before the run directory is
changed: the restart input ([`_restart_inp_text`](@ref): `tcrit_extra`, `kz`, the
blocks of the original input), the engine binary ([`_find_binary`](@ref)), the recoil
and the stellar Level of the restart input against the reference, the engine tree and
the binary the segment will run ([`_check_recoil_input`](@ref)), and a cost budget that
refuses ([`_launch_cost_estimate`](@ref)). Each raises as at the launch, whose log lines
are left to it. The input checks read the text of the restart input, in a temporary
`restart.inp`, since that is what the launch reads: its `&INBSE` group and its Level are
those of the original input, whose groups it copies ([`_restart_blocks`](@ref)). The
binary is the run's copy in `out_dir`, or the backend build that replaces it with
`engine = :backend` or where the run holds no copy, tested before it is copied.
"""
function _restart_preflight(
    cfg::Nbody6Config,
    base_dir::AbstractString,
    original_inp::AbstractString,
    tcrit_extra::Real;
    tcrtp0::Union{Nothing,Real} = nothing,
    kz = nothing,
    engine::Symbol = :run,
    out_dir::AbstractString = dirname(original_inp),
)
    _refuse_input_kz2(original_inp, kz)
    restart_text = _restart_inp_text(original_inp, tcrit_extra; tcrtp0 = tcrtp0, kz = kz)
    src_dir = _resolve_path(base_dir, cfg.install.install_dir)
    binary = _find_binary(src_dir, cfg.simulation.binary_name, cfg.build)
    # the binary `_execute_simulation` launches: the run's copy unless it is replaced
    run_binary = joinpath(out_dir, basename(binary))
    launched = (engine == :backend || !isfile(run_binary)) ? binary : run_binary
    mktempdir() do dir
        path = joinpath(dir, "restart.inp")
        write(path, restart_text)
        with_logger(NullLogger()) do
            _check_recoil_input(path, cfg.install.ref; src_dir = src_dir, binary = launched)
            _launch_cost_estimate(cfg, path, tcrit_extra; record_dir = dirname(original_inp))
        end
    end
    return nothing
end

"""
    _launch_restart(cfg, run_dir, out_dir, original_inp, dump, tcrit_extra;
                    t_start, base_dir, tcrtp0 = nothing, discarded = nothing, rerun = true,
                    kz = nothing, engine = :run) -> String

Launch a restart segment of the run in `run_dir` from the dump `dump` (file
name in `out_dir`) for `tcrit_extra` N-body time units. The dump is copied to
`comm.1`, the file `KSTART = 2` reads; the engine rewrites the dump it
started from under that dump's own name, so the copy is a working copy and
not a link, and it is removed when the engine exits, whatever the outcome.
The restart input `restart.inp` is written from `original_inp`
([`_restart_inp_text`](@ref), built before anything is written, so that invalid
arguments leave the run directory as it was), an earlier one kept as a `#k` sibling. The
segment record carries `t_start`, `rerun` (whether the segment repeats an
interval its predecessors wrote: `false` for a restart from the dump a stopped or
completed segment ended on, the `clean` of [`_discard_after`](@ref)) and, when given,
the record `discarded` of [`_discard_after`](@ref); `kz` and `engine` are those of
[`restart_simulation`](@ref). The pipeline's completion stamp is cleared
first ([`_reopen_pipeline`](@ref)). Returns `run_dir`.
"""
function _launch_restart(
    cfg::Nbody6Config,
    run_dir::AbstractString,
    out_dir::AbstractString,
    original_inp::AbstractString,
    dump::AbstractString,
    tcrit_extra::Real;
    t_start::Real,
    base_dir::AbstractString,
    tcrtp0::Union{Nothing,Real} = nothing,
    discarded::Union{Nothing,AbstractDict} = nothing,
    rerun::Bool = true,
    kz = nothing,
    engine::Symbol = :run,
)::String
    # Built before anything is written: invalid arguments leave the run as it was.
    _refuse_input_kz2(original_inp, kz)
    restart_text = _restart_inp_text(original_inp, tcrit_extra; tcrtp0 = tcrtp0, kz = kz)
    # A further segment changes the engine output the completion stamp certified.
    _reopen_pipeline(run_dir)
    restart_inp = joinpath(out_dir, "restart.inp")
    _backup_existing(restart_inp)
    write(restart_inp, restart_text)
    target = joinpath(out_dir, "comm.1")
    kz_record = kz === nothing ? nothing : Dict{Int,Int}(Int(k) => Int(v) for (k, v) in kz)
    restart =
        discarded === nothing ?
        (
            dump = String(dump),
            tcrit_extra = Float64(tcrit_extra),
            t_start = Float64(t_start),
            rerun = rerun,
            kz = kz_record,
            engine = engine,
        ) :
        (
            dump = String(dump),
            tcrit_extra = Float64(tcrit_extra),
            t_start = Float64(t_start),
            rerun = rerun,
            discarded = discarded,
            kz = kz_record,
            engine = engine,
        )
    try
        # No backup: the dump stays under its own name.
        cp(joinpath(out_dir, dump), target; force = true)
        _execute_simulation(
            cfg,
            run_dir,
            out_dir,
            restart_inp;
            base_dir = base_dir,
            label = "restart",
            restart = restart,
        )
    finally
        rm(target; force = true)
    end
    return run_dir
end

"""
    resume_run(run_dir; base_dir = nothing) -> String

Continue an interrupted run to its end time: `TCRIT` of its original input,
or the later end a restart segment was given ([`restart_simulation`](@ref),
[`restart_pipeline`](@ref)), so an extension persists through the resumes of
its chain. The call is idempotent: a completed run is left as it is, and a run that was
stopped at its wall budget, killed, ended by an engine error, or left by a restart at
the end of a span short of the run's end time (`span_end`) gets one more segment,
started from the last complete restart dump.

The dump is the last one the engine reported in its stdout whose file is
complete, at the exact time of that report. If the last segment wrote
anything after that dump (it was killed, or it stopped without a dump of its
own), that part is moved to `output/discarded/segment_<k>/` before the launch:
the tail of the stdout capture, the later records of `lagr.7`, `global.30`,
`esc.11` and `event.35`, and the later snapshots and dumps. Appended files the
package cannot cut by time are listed in the new segment's record
(`discarded.uncut`).
Nothing is deleted.

A run halted by the engine's energy check, terminated by the start-up
watchdog or stopped by the stall watchdog is refused: the first needs a
decision on the accuracy parameters, the other two would hang again. So is a run whose
engine input sets `KZ(2) ≥ 2` (a hand-written input): `restart_simulation` continues it
with `kz = Dict(2 => 1)`. A run whose record says `running` is refused
while its engine is alive on this host (its launch script or the engine itself,
also when a symbolic link names the run directory), and when the record is that of
another host, whose engine cannot be looked up from here
([`confirm_segment_ended`](@ref) closes such a record once the engine has ended).
Otherwise the record is closed from what the stdout shows, once the resume goes
ahead or finds the run complete: a call that is refused writes nothing.

# Arguments
- `run_dir`: run directory of a pipeline run (`RUN_INFO.toml`, `config.toml`, `output/`)
- `base_dir`: directory the engine tree is resolved against; default: that of the
  run's frozen `config.toml`, which carries absolute paths

# Returns
`run_dir` as an absolute path. Raises an `ArgumentError` for a run that
cannot be resumed, with the reason.
"""
function resume_run(
    run_dir::AbstractString;
    base_dir::Union{Nothing,AbstractString} = nothing,
)::String
    return _with_launch_claim(run_dir; entry = "resume_run") do
        _resume_run(run_dir; base_dir = base_dir)
    end
end

"""[`resume_run`](@ref) under the launch claim of the run."""
function _resume_run(
    run_dir::AbstractString;
    base_dir::Union{Nothing,AbstractString} = nothing,
)::String
    run_dir = abspath(run_dir)
    out_dir = joinpath(run_dir, "output")
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) ||
        throw(ArgumentError("resume: $info_path not found; the run has no segment record"))
    info = TOML.parsefile(info_path)
    segments = get(info, "segments", Any[])
    isempty(segments) && throw(ArgumentError("resume: $info_path lists no segment"))

    cfg = load_config(joinpath(run_dir, "config.toml"))
    base_dir === nothing && (base_dir = cfg.config_dir)
    stdout_path = joinpath(out_dir, cfg.postprocess.stdout_file)
    last = segments[end]
    index = Int(last["index"])
    # A record left open is refused unless its engine is known to have ended. What
    # the stdout shows of its end is read once, here, and judged below; it is recorded
    # when the resume goes ahead or finds the run complete, so a refusal writes nothing.
    status = _last_status(last, stdout_path)
    open_end = nothing
    if status == "running"
        _refuse_running_segment(run_dir, out_dir, last; caller = "resume")
        open_end = _segment_end(stdout_path, last, run_dir)
        status = open_end.status
    end

    if status == "completed"
        open_end === nothing || _close_open_segment(run_dir, last, open_end)
        @info "Run $(basename(run_dir)) is complete; nothing to resume"
        return run_dir
    end
    if status == "halted"
        throw(
            ArgumentError(
                "resume: $(basename(run_dir)) was halted by the engine's energy check; a " *
                "restart would need changed accuracy parameters, which is a decision and not " *
                "a resume (restart_simulation continues it explicitly)",
            ),
        )
    end
    if status == "watchdog"
        throw(
            ArgumentError(
                "resume: $(basename(run_dir)) was terminated by the start-up watchdog; it " *
                "would hang again (check the input intervals, or raise " *
                "simulation.startup_timeout)",
            ),
        )
    end
    if status == "stalled"
        throw(
            ArgumentError(
                "resume: $(basename(run_dir)) was stopped by the stall watchdog (no progress for " *
                "simulation.stall_timeout); resumed as it is it would stall again: inspect the end " *
                "of the stdout capture, then continue it explicitly with restart_simulation",
            ),
        )
    end

    original_inp = joinpath(out_dir, get(get(info, "run", Dict{String,Any}()), "input_file", ""))
    isfile(original_inp) || throw(
        ArgumentError(
            "resume: the original input recorded in RUN_INFO.toml (run.input_file) is " *
            "missing in $out_dir",
        ),
    )
    tcrit = _run_end_time(info, original_inp)

    marker = _resume_dump(out_dir, stdout_path)
    marker === nothing && throw(
        ArgumentError(
            "resume: no complete restart dump in $out_dir; without checkpoint = true a run " *
            "can be resumed only after a stop request",
        ),
    )
    t_d = marker.time_nb
    remaining = tcrit - t_d
    slack = _end_slack(original_inp, stdout_path)
    if status == "span_end" && remaining ≤ slack + 1.0e-9 * max(1.0, abs(tcrit))
        # The engine reached the adjustment at which it ends the run (within its slack below
        # the end time) although the record says otherwise: nothing is left to integrate
        open_end === nothing || _close_open_segment(run_dir, last, open_end)
        _close_segment(
            run_dir,
            index;
            status = "completed",
            fields = Dict{String,Any}("completed_at_resume" => true),
        )
        @info "Run $(basename(run_dir)) is at its end time (dump $(marker.file) at t = $t_d); " *
              "recorded as completed, nothing to resume"
        return run_dir
    end
    remaining > 0 || throw(
        ArgumentError(
            "resume: the dump $(marker.file) is at t = $t_d, not before the run's end time $tcrit",
        ),
    )

    # Input, engine binary, recoil and Level, and a refusing cost budget, before anything
    # is written
    _restart_preflight(cfg, base_dir, original_inp, remaining; out_dir = out_dir)
    open_end === nothing || _close_open_segment(run_dir, last, open_end)
    discarded = _discard_after(out_dir, stdout_path, marker; segment = index, last_status = status)
    if !isempty(discarded["moved"])
        @info "Resume from $(marker.file) (t = $t_d): $(length(discarded["moved"])) item(s) " *
              "written after that dump moved to $(discarded["dir"])"
        if !isempty(discarded["uncut"])
            @warn "Appended files not cut at the join; they keep what the interrupted segment " *
                  "wrote after t = $(discarded["t_from"]): $(join(discarded["uncut"], ", "))"
        end
    else
        @info "Resume from $(marker.file) (t = $t_d) for $(remaining) N-body time units"
    end

    return _launch_restart(
        cfg,
        run_dir,
        out_dir,
        original_inp,
        marker.file,
        remaining;
        t_start = t_d,
        base_dir = base_dir,
        discarded = isempty(discarded["moved"]) ? nothing : discarded,
        rerun = !discarded["clean"],
    )
end

"""
    _run_stdout_path(run_dir) -> String

Path of the stdout capture of the run in `run_dir`: `output/<stdout_file>`,
with `postprocess.stdout_file` of the run's frozen `config.toml` when it is
readable and sets one, else the default of [`PostprocessConfig`](@ref).
"""
function _run_stdout_path(run_dir::AbstractString)::String
    name = PostprocessConfig().stdout_file
    cfg_path = joinpath(run_dir, "config.toml")
    if isfile(cfg_path)
        d = try
            TOML.parsefile(cfg_path)
        catch e
            e isa TOML.ParserError || rethrow()
            Dict{String,Any}()
        end
        pp = get(d, "postprocess", nothing)
        if pp isa AbstractDict
            v = get(pp, "stdout_file", "")
            v isa AbstractString && !isempty(v) && (name = String(v))
        end
    end
    return joinpath(run_dir, "output", name)
end

"""
    _run_status(run_dir) -> String

`run.status` of `run_dir/RUN_INFO.toml`, the status of the last engine
segment; `""` for an empty path, a missing or unreadable record, or one
written before segments carried a status.
"""
function _run_status(run_dir::AbstractString)::String
    isempty(run_dir) && return ""
    path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(path) || return ""
    d = try
        TOML.parsefile(path)
    catch e
        e isa TOML.ParserError || rethrow()
        return ""
    end
    return String(get(get(d, "run", Dict{String,Any}()), "status", ""))
end
