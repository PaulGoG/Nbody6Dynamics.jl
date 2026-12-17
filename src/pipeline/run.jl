# =============================================================================
# Simulation execution with run ID tracking and real-time monitoring
# =============================================================================

"""
    generate_run_id(prefix::String = "run") -> String

Generate a unique run identifier: `{prefix}_YYYYMMDD_HHMMSS_{4hex}`.
"""
function generate_run_id(prefix::String = "run")::String
    ts = Dates.format(Dates.now(), "yyyymmdd_HHMMSS")
    hex = bytes2hex(rand(UInt8, 2))
    return "$(prefix)_$(ts)_$(hex)"
end

# ---------------------------------------------------------------------------
# Elapsed-time formatting
# ---------------------------------------------------------------------------

"""
    _format_elapsed(seconds::Float64) -> String

Human-readable elapsed time: `"1.2 s"`, `"3m 42s"`, `"1h 05m 12s"`.
"""
function _format_elapsed(seconds::Float64)::String
    s = round(Int, seconds)
    if s < 60
        return @sprintf("%.1f s", seconds)
    elseif s < 3600
        m, sec = divrem(s, 60)
        return @sprintf("%dm %02ds", m, sec)
    else
        h, rem = divrem(s, 3600)
        m, sec = divrem(rem, 60)
        return @sprintf("%dh %02dm %02ds", h, m, sec)
    end
end

# ---------------------------------------------------------------------------
# Spinner characters for heartbeat
# ---------------------------------------------------------------------------

const _SPINNER = ['⠋', '⠙', '⠹', '⠸', '⠼', '⠴', '⠦', '⠧', '⠇', '⠏']

"""
    run_simulation(cfg::Nbody6Config; base_dir = cfg.config_dir, run_id = "") -> String

Run the engine on `simulation.input_file` in a new directory `runs/<run_id>/`,
through a generated launch script that sets the stack limit and the CUDA
environment, with the configuration frozen beside the output. The stdout
capture is followed live (ticker, watchdogs, wall budget) and the segment is
recorded in `RUN_INFO.toml`.

`simulation.input_file`, `install.install_dir` and `simulation.runs_dir`
resolve against `base_dir` when relative. A run directory that already holds
a `RUN_INFO.toml` is refused with an `ArgumentError`: an existing run is
continued by [`resume_run`](@ref) or [`restart_simulation`](@ref), never
started again over its output. Returns the path to the run directory.
"""
function run_simulation(
    cfg::Nbody6Config;
    base_dir::AbstractString = cfg.config_dir,
    run_id::AbstractString = "",
)::String
    sim = cfg.simulation

    # --- Resolve the input file against the project directory ---
    input_path = _resolve_path(base_dir, sim.input_file)
    isfile(input_path) || error("Input file not found: $input_path")

    # --- Generate run ID and create directory structure ---
    #   runs/<run_id>/
    #       output/      — simulation output files
    #       plots/       — post-processing plots (created later)
    #       config.toml  — frozen config
    isempty(run_id) && (run_id = generate_run_id(sim.run_id_prefix))
    runs_dir = _resolve_path(base_dir, sim.runs_dir)
    run_dir = joinpath(runs_dir, run_id)
    # the directory of a given run id is tested and filled under the launch claim of the
    # run: a job or a sweep worker that is starting the same run has no record yet. The
    # claim lies beside the run directory, so the directory of the runs is made first
    mkpath(runs_dir)
    return _with_launch_claim(run_dir; entry = "run_simulation") do
        isfile(joinpath(run_dir, "RUN_INFO.toml")) && throw(
            ArgumentError(
                "run_simulation: $run_dir already holds a run (RUN_INFO.toml); continue it " *
                "with resume_run or restart_simulation, or choose another run_id",
            ),
        )
        out_dir = joinpath(run_dir, "output")
        mkpath(out_dir)

        @info "Run ID:  $run_id"
        @info "Run dir: $run_dir"

        _execute_simulation(cfg, run_dir, out_dir, input_path; base_dir = base_dir)
    end
end

# ---------------------------------------------------------------------------
# Restarts from the engine's COMMON dumps
# ---------------------------------------------------------------------------

"""
    _dump_time(name) -> Float64

Time suffix of a COMMON dump file name (`comm.1_12.5` → 12.5); `NaN` for
names that are not dumps.
"""
function _dump_time(name::AbstractString)::Float64
    m = match(r"^comm\.[12]_([0-9.eE+-]+)$", name)
    m === nothing && return NaN
    return something(tryparse(Float64, something(m.captures[1])), NaN)
end

"""
    _latest_dump(out_dir) -> Union{Nothing,String}

File name of the COMMON dump with the largest time suffix in `out_dir`
(`comm.1_<t>` at the end of a run or at a stop request, `comm.2_<t>` at
every adjustment in checkpoint mode), or `nothing` when none exists. The
time in a name is rounded to the digits of `DTADJ`; between two names of the
same time the times the files hold decide ([`_dump_time_exact`](@ref)).
"""
function _latest_dump(out_dir::AbstractString)::Union{Nothing,String}
    isdir(out_dir) || return nothing
    best = nothing
    best_t = -Inf
    for f in readdir(out_dir)
        t = _dump_time(f)
        isnan(t) && continue
        later =
            t > best_t || (
                t == best_t &&
                best !== nothing &&
                _dump_time_exact(out_dir, f) > _dump_time_exact(out_dir, best)
            )
        if later
            best_t = t
            best = f
        end
    end
    return best
end

"""
    _namelist_code(text) -> String

`text` of an engine input without its comments: each `!` and what follows it on its
line, whatever quotes stand around it. For the search of a value by its name
([`_input_entry`](@ref)); the restart input is not written from this text
([`_namelist_block`](@ref)).
"""
_namelist_code(text::AbstractString)::String = replace(text, r"![^\n]*" => "")

"""
The namelist groups the engine reads at a restart, in the order of its READs
(`nbody6.F`: `INNBODY6`; `modify.F`: `ININPUT`; `READSE` in `input.F`: `INSSE`,
`INBSE`, `INCOLL`).
"""
const _RESTART_GROUPS = ("INNBODY6", "ININPUT", "INSSE", "INBSE", "INCOLL")

"""Number of options `KZ`, the one array among the variables of [`_RESTART_GROUPS`](@ref)."""
const _KZ_SIZE = 50

"""Kinds of the variables of the `INNBODY6` namelist (`nbody6.F`), names in capitals."""
const _INNBODY6_KINDS = Dict{String,Symbol}(
    "KSTART" => :integer,
    "TCOMP" => :real,
    "TCRTP0" => :real,
    "ISERNB" => :integer,
    "ISERREG" => :integer,
    "ISERKS" => :integer,
    "ADTIME" => :real,
    "DUMPTIME" => :real,
    "DPRINTT" => :real,
    "DTPRINT" => :real,
    "NAMEP" => :integer,
)

"""Kinds of the variables of the `ININPUT` namelist (`input.F`, `modify.F`), names in capitals."""
const _ININPUT_KINDS = Dict{String,Symbol}(
    (
        name => :integer for
        name in ("N", "NFIX", "NCRIT", "NRAND", "NNBOPT", "NRUN", "NCOMM", "KZ")
    )...,
    (
        name => :real for name in (
            "ETAI",
            "ETAR",
            "RS0",
            "DTADJ",
            "DELTAT",
            "TCRIT",
            "QE",
            "RBAR",
            "ZMBAR",
            "DTMIN",
            "RMIN",
            "ETAU",
            "ECLOSE",
            "GMIN",
            "GMAX",
            "SMAX",
        )
    )...,
    "LEVEL" => :string,
)

"""The integer members of the `INSSE` and `INBSE` namelists (`input.F`); the others are reals."""
const _SE_INTEGER_MEMBERS =
    ("ecflag", "wdflag", "nsflag", "psflag", "mdflag", "bhflag", "kmech", "bhspinfl", "kicktype")

"""
    _namelist_kinds(group) -> Dict{String,Symbol}

Kind (`:integer`, `:real`, `:string`) of each variable of the namelist `group`, one
of [`_RESTART_GROUPS`](@ref), by its name in capitals: the NAMELIST statements of
the engine, and for the stellar groups the members of [`_SE_GROUPS`](@ref).
"""
function _namelist_kinds(group::AbstractString)::Dict{String,Symbol}
    group == "INNBODY6" && return _INNBODY6_KINDS
    group == "ININPUT" && return _ININPUT_KINDS
    members = getproperty(_SE_GROUPS, Symbol(group))
    return Dict{String,Symbol}(
        uppercase(m) => (m in _SE_INTEGER_MEMBERS ? :integer : :real) for m in members
    )
end

"""
    _NamelistEntry

One entry of a namelist group as [`_namelist_block`](@ref) reads it: its `name` in
capitals, the index `first` of the element its first value is assigned to (1 without
a subscript), and the ranges of its value tokens in the text of the block (`values`),
which are assigned to consecutive elements from `first` on.
"""
struct _NamelistEntry
    name::String
    first::Int
    values::Vector{UnitRange{Int}}
end

const _NAMELIST_NAME = r"^([A-Za-z_][A-Za-z0-9_]*)(?:\(([0-9]+)(?::([0-9]+))?\))?(?:[ \t\n]|\r\n)*="
const _NAMELIST_NUMBER = r"^[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?"
const _NAMELIST_STRING = r"^(?:'(?:[^'\r\n]|'')*'|\"(?:[^\"\r\n]|\"\")*\")"

"""
The white space of a namelist for gfortran: blank, tab, line feed, carriage return.
A carriage return is read here only before a line feed: alone behind a value,
gfortran stops at it or takes it for a value left out.
"""
const _NAMELIST_BLANKS = (' ', '\t', '\n', '\r')

"""
    _find_group(text, group, from) -> Union{Nothing,Tuple{Int,Int}}

Where a namelist READ of gfortran that starts at index `from` of `text` finds the
group `group` (in capitals): the index of its `&` or `\$` and the index behind its
name; `nothing` when the READ runs to the end of `text`. The steps are those of the
reader's own search (libgfortran, `find_nml_name`): a `!` skips the rest of its
line; a `&` or `\$` is followed by an attempt to match the name letter by letter,
in either case of the ASCII letters, in which the first character that does not
match is used up with the others (so `&&INSSE` and `&IN&INSSE` hide the group,
and the `!` of `&! …` starts no comment); a name that matches counts when a blank,
tab, line end, comma, `/`, `;` or `!` follows, or the end of the text, and the
search goes on from the character behind it otherwise.
"""
function _find_group(
    text::AbstractString,
    group::AbstractString,
    from::Integer,
)::Union{Nothing,Tuple{Int,Int}}
    pos = Int(from)
    stop = ncodeunits(text)
    while pos <= stop
        c = text[pos]
        if c == '!'
            line_end = findnext('\n', text, pos)
            line_end === nothing && return nothing
            pos = line_end + 1
        elseif c == '&' || c == '\$'
            start = pos
            pos = nextind(text, pos)
            matched = true
            for letter in group
                pos > stop && return nothing
                d = text[pos]
                pos = nextind(text, pos)
                if !(isascii(d) && uppercase(d) == letter)
                    matched = false
                    break
                end
            end
            matched || continue
            (pos > stop || text[pos] in (_NAMELIST_BLANKS..., ',', '/', ';', '!')) &&
                return (start, pos)
        else
            pos = nextind(text, pos)
        end
    end
    return nothing
end

"""
    _namelist_block(text, group, from, source) -> Union{Nothing,NamedTuple}

The namelist group `group` of the engine input `text` as a namelist READ of
gfortran that starts at index `from` finds it, or `nothing` when it finds none:
`(text, entries, next)` with the text of the group from its `&` to its `/`, its
entries with the positions of their values in that text, and the index `next` at
which the following READ starts. `source` names the input in error messages.

The search is gfortran's ([`_find_group`](@ref)), wherever the group stands; the
READ that follows starts on the line below the closing `/`. A group is then read from its name
to that `/` against a grammar and the variable list of the engine
([`_namelist_kinds`](@ref)): entries `NAME=value` for the variables of the group,
one value each, a number of the variable's kind (`1`, `-2.5`, `8.E-5`, `1.5D+02`;
no real for an integer, integers within 32 bits) or a quoted string on one line; for
`KZ` also `KZ(i)=` and `KZ(a:b)=` with one or more integers, assigned to the options
from the first index on, within the $(_KZ_SIZE) options and the section; blanks,
tabs, line ends (a line feed, with or without a carriage return before it) and
single commas between them and behind the group name, a comma
between two values of `KZ` on the line of the value before it (behind a line end
gfortran takes it for a value left out). Anything else raises an error that
names `source` and quotes the text: a comment inside the group, a name the group
does not have, a repeat count, a value left out, another exponent letter or none, an
unquoted word, an open or strided subscript, `&END` for `/`, a `\$` for the `&`.
gfortran reads some of these, some not as they look (a comment behind a comma among
the values of `KZ` leaves an option out when a blank line follows), and stops at
others with an error the engine ignores, going on with what was read up to there; all are refused, because a
value replaced in such a group may not be the one the engine reads.
"""
function _namelist_block(
    text::AbstractString,
    group::AbstractString,
    from::Integer,
    source::AbstractString,
)::Union{Nothing,@NamedTuple{text::String,entries::Vector{_NamelistEntry},next::Int}}
    header = _find_group(text, group, from)
    header === nothing && return nothing
    start, name_end = header
    place = "the &$group block of $source"
    text[start] == '\$' && error("restart: $place opens with \$ in place of &")
    kinds = _namelist_kinds(group)
    rest = SubString(text, start)
    refuse(pos, why) = error(
        "restart: $place holds $why: \"" *
        replace(first(SubString(rest, pos), 40), r"\s+" => " ") *
        "\"",
    )
    function check(name, first_index, last_index, tokens, at)
        haskey(kinds, name) || refuse(at, "an entry that is no variable of the group")
        isempty(tokens) && refuse(at, "an entry without a value")
        if name == "KZ"
            extent = something(last_index, _KZ_SIZE) - first_index + 1
            (1 <= first_index && something(last_index, first_index) <= _KZ_SIZE && extent >= 1) ||
                refuse(at, "a subscript outside the $(_KZ_SIZE) options")
            length(tokens) <= extent || refuse(at, "more values than options")
        else
            (first_index == 1 && last_index === nothing && length(tokens) == 1) ||
                refuse(at, "a variable that takes one value, without a subscript")
        end
        pattern =
            kinds[name] === :integer ? r"^[+-]?[0-9]+$" :
            kinds[name] === :real ? _NAMELIST_NUMBER : _NAMELIST_STRING
        for token in tokens
            word = SubString(rest, first(token), last(token))
            m = match(pattern, word)
            (m !== nothing && ncodeunits(m.match) == length(token)) ||
                refuse(first(token), "a value that is no $(kinds[name]) of the variable")
            if kinds[name] === :integer
                number = tryparse(Int64, word)
                (number !== nothing && typemin(Int32) <= number <= typemax(Int32)) ||
                    refuse(first(token), "an integer outside the range of 32 bits")
            end
        end
        return nothing
    end
    entries = _NamelistEntry[]
    name = ""
    name_at = 0
    first_index = 1
    last_index::Union{Nothing,Int} = nothing
    tokens = UnitRange{Int}[]
    commas = 0
    # a line end since the last value, and a comma that came behind it
    line_end_seen = false
    late_comma = false
    pos = name_end - start + 1
    while true
        pos > ncodeunits(rest) && error("restart: $place is not ended by /")
        tail = SubString(rest, pos)
        c = first(tail)
        m = c == '/' ? nothing : match(_NAMELIST_NAME, tail)
        if c == '/' || m !== nothing
            # A single comma separates; more of them leave values out, also behind the
            # group name, where gfortran takes no comment after the second one.
            commas <= 1 || refuse(pos, "a value left out before")
            if !isempty(name)
                check(name, first_index, last_index, tokens, name_at)
                push!(entries, _NamelistEntry(name, first_index, tokens))
            end
            m === nothing && break
            name = uppercase(something(m.captures[1]))
            name_at = pos
            lower = m.captures[2] === nothing ? nothing : tryparse(Int, something(m.captures[2]))
            upper = m.captures[3] === nothing ? nothing : tryparse(Int, something(m.captures[3]))
            # digits that are no integer of the machine are no subscript either
            ((m.captures[2] === nothing) == (lower === nothing)) &&
            ((m.captures[3] === nothing) == (upper === nothing)) ||
                refuse(pos, "a subscript outside the $(_KZ_SIZE) options")
            first_index = something(lower, 1)
            # NAME(i)= goes on to the elements behind i; NAME(a:b)= ends at b
            last_index = upper
            lower === nothing || name == "KZ" || refuse(pos, "a subscript on a scalar")
            tokens = UnitRange{Int}[]
            commas = 0
            line_end_seen = late_comma = false
            pos += ncodeunits(m.match)
        elseif c in _NAMELIST_BLANKS
            (c != '\r' || (pos < ncodeunits(rest) && rest[pos + 1] == '\n')) ||
                refuse(pos, "a carriage return without a line feed")
            (c == '\n' || c == '\r') && (line_end_seen = true)
            pos += 1
        elseif c == ','
            commas += 1
            line_end_seen && (late_comma = true)
            pos += 1
        else
            c == '!' && refuse(pos, "a comment")
            isempty(name) && refuse(pos, "text that is not read as a namelist entry")
            value = match(_NAMELIST_NUMBER, tail)
            value === nothing && (value = match(_NAMELIST_STRING, tail))
            value === nothing && refuse(pos, "text that is not read as a namelist entry")
            stop = pos + ncodeunits(value.match)
            # a value ends at a separator; `1.5Q2`, `3*1` or `2.0DTADJ=` is not two tokens
            (stop > ncodeunits(rest) || rest[stop] in (_NAMELIST_BLANKS..., ',', '/')) ||
                refuse(pos, "text that is not read as a namelist entry")
            # between two values gfortran takes a comma behind a line end for a value
            # left out, as it takes a second comma or one before the first value
            (isempty(tokens) ? commas >= 1 : (commas >= 2 || late_comma)) &&
                refuse(pos, "a value left out before")
            push!(tokens, pos:(stop - 1))
            commas = 0
            line_end_seen = late_comma = false
            pos = stop
        end
    end
    line_end = findnext('\n', text, start + pos - 1)
    return (
        text = String(SubString(rest, 1, pos)),
        entries = entries,
        next = line_end === nothing ? ncodeunits(text) + 1 : line_end + 1,
    )
end

"""
    _restart_blocks(text, source) -> Vector{NamedTuple}

The groups of the engine input `text` that the engine reads at a restart, as its
READs find them one behind the other ([`_namelist_block`](@ref)): `&INNBODY6` and
`&ININPUT`, which must be there, and of `&INSSE`, `&INBSE`, `&INCOLL` those it
reaches. A READ that finds no group runs to the end of the
input, and the READs behind it find nothing either: a group that stands before
the one read ahead of it, on the line of the `/` before it, or behind one that is
missing is not read by the engine and is left out here.
"""
function _restart_blocks(
    text::AbstractString,
    source::AbstractString,
)::Vector{@NamedTuple{text::String,entries::Vector{_NamelistEntry},next::Int}}
    blocks = @NamedTuple{text::String, entries::Vector{_NamelistEntry}, next::Int}[]
    from = 1
    for (k, group) in enumerate(_RESTART_GROUPS)
        block = _namelist_block(text, group, from, source)
        if block === nothing
            k == 1 && error("restart: no &INNBODY6 block in $source")
            k == 2 && error("restart: no &ININPUT block below the &INNBODY6 block of $source")
            break
        end
        push!(blocks, block)
        from = block.next
    end
    return blocks
end

"""
    _ininput_values(text, source) -> Union{Nothing,Dict{String,String}}

The scalar entries of the `&ININPUT` group of the engine input `text` as the engine
reads them, behind its `&INNBODY6` group ([`_namelist_block`](@ref)): the text of
each value by the name of its variable in capitals, of the last entry where a name
stands more than once (a namelist READ assigns in the order of the entries).
`nothing` when one of the two groups is absent or outside the forms that reader
takes; the groups behind them have no part in it. `source` names the input.
"""
function _ininput_values(
    text::AbstractString,
    source::AbstractString,
)::Union{Nothing,Dict{String,String}}
    block = try
        opening = _namelist_block(text, "INNBODY6", 1, source)
        opening === nothing ? nothing : _namelist_block(text, "ININPUT", opening.next, source)
    catch e
        e isa ErrorException || rethrow()
        nothing
    end
    block === nothing && return nothing
    values = Dict{String,String}()
    for entry in block.entries
        entry.name == "KZ" || (values[entry.name] = block.text[only(entry.values)])
    end
    return values
end

"""
    _group_region(text, group, from) -> Union{Nothing,@NamedTuple{stop::Int,body::String}}

The namelist group `group` in the engine input `text`, searched from index `from` as
the compiler's reader searches it ([`_find_group`](@ref), which reads the text with
its comments: the `!` of `&! …` starts none): the header is an `&` or `\$` with the
group name behind it, in either case of the letters, at any position and followed by
a separator. `body` is the text behind the header name without its comments, to the
end of the group, the first `/`, `&END` or `\$END` whatever follows the `END`, with
that character; `stop` is the index of that character in `text`, the last index of
`text` for a group that is not closed. `nothing` without such a header.
"""
function _group_region(
    text::AbstractString,
    group::AbstractString,
    from::Integer,
)::Union{Nothing,@NamedTuple{stop::Int,body::String}}
    found = _find_group(text, uppercase(group), from)
    found === nothing && return nothing
    behind = found[2]
    behind > lastindex(text) && return (stop = lastindex(text), body = "")
    # behind the header a `!` starts a comment; blanks of the same length keep the indices
    rest = replace(SubString(text, behind), r"![^\n]*" => comment -> " "^ncodeunits(comment))
    closing = findfirst(r"/|[&$]END"i, rest)
    closing === nothing && return (stop = lastindex(text), body = rest)
    stop = first(closing)
    return (stop = behind - 1 + stop, body = String(SubString(rest, 1, stop)))
end

"""
    _input_entry(text, source, name) -> Union{Nothing,String}

Text of the value of the variable `name` (in capitals) in the engine input `text`,
`nothing` when the input does not set it. A number of the `&ININPUT` group is the
one the engine's READ assigns, when the input is of the forms the package reads
([`_ininput_values`](@ref)). Otherwise, and for `NBIN0` of `&INDATA`, which is read
at the first start only, it is the last `name=` followed by a number in the group
of the variable ([`_group_region`](@ref); a namelist READ assigns in the order of
the entries), in either case of the letters. A number is a decimal constant with a
digit in it (an exponent with the letter `E` or `D`, or without a letter as in
`1.5+3` and `1.+3`), with a repeat count `r*` of at least one directly before it or
none, and with a separator behind it: a blank, a tab, a line end, a comma, a
semicolon, the `/` of the group or the end of the text. Blank, tab and line end are
the white space around the `=` as well; a form feed or a vertical tab is none, for
the reader and here. The exponent letter `Q` and the reader's `INF` and `NAN` are not
read. A name without such a number is no entry, as for the reader:
a null value (`NBIN0=,`, `NBIN0=1*` before the next name) leaves the variable as it
was, and so does a number with the `&END` of the group directly behind it.
`&ININPUT` is the first group of that name the reader finds, `&INDATA` the first one
below the line on which `&ININPUT` ends, as the engine's READs follow one another.
Nothing outside the group is read: no note before the groups, no other group,
nothing behind the end of the group. A variable of another group is the first such
entry from the first group header of the file on, an `&` or `\$` at the start of a
line or behind a blank that a letter follows, in the text without its comments
([`_namelist_code`](@ref)).

Three things the search does not follow. It knows no quotes: a `/` or a `!` inside
a string ends the group or starts a comment for it, and the number is then not
found. It does not read the group: an entry behind an error of the group (a name the
group does not hold, a value the reader refuses) is returned, though the reader
stops before it. And it follows the order of the engine's READs no further than
above: a note that names `&ININPUT` before the groups is taken for the group, and
the engine reaches `&INDATA` only when the three stellar groups stand before it or
`LEVEL` is `'0'`, leaving `NBIN0` unassigned otherwise, where this search still
returns the number of the group.
"""
function _input_entry(
    text::AbstractString,
    source::AbstractString,
    name::AbstractString,
)::Union{Nothing,String}
    of_input = get(_ININPUT_KINDS, name, :string) !== :string && name != "KZ"
    if of_input
        values = _ininput_values(text, source)
        values === nothing || return get(values, name, nothing)
    end
    # a number with a digit, its repeat count passed over, a separator behind it
    entry = Regex(
        "\\b" *
        name *
        raw"[ \t\r\n]*=[ \t\r\n]*(?:0*[1-9][0-9]*\*)?" *
        raw"([+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eEdD][+-]?[0-9]+|[+-][0-9]+)?)" *
        raw"(?=[ \t\r\n,;/]|$)",
        "i",
    )
    if !(of_input || name == "NBIN0")
        code = _namelist_code(text)
        opening = findfirst(r"(?<![^\s])[&$][A-Za-z]", code)
        m = match(entry, code, opening === nothing ? 1 : first(opening))
        return m === nothing ? nothing : String(something(m.captures[1]))
    end
    own = _group_region(text, "ININPUT", 1)
    if own !== nothing && !of_input
        # the READ of the next group starts on the line below the end of this one
        below = findnext('\n', text, own.stop)
        own = below === nothing ? nothing : _group_region(text, "INDATA", below)
    end
    own === nothing && return nothing
    entries = collect(eachmatch(entry, own.body))
    return isempty(entries) ? nothing : String(something(last(entries).captures[1]))
end

"""
    _restart_refusal(inp_path) -> String

Why a restart input cannot be written from the engine input `inp_path`
([`_restart_inp_text`](@ref)); empty when it can. The first launch reports it, since
the engine itself may read an input the package refuses to rewrite.
"""
function _restart_refusal(inp_path::AbstractString)::String
    return try
        _restart_inp_text(inp_path, 1.0)
        ""
    catch e
        e isa ErrorException || rethrow()
        e.msg
    end
end

"""
    _input_kz(inp_path, index) -> Union{Nothing,Int}

`KZ(index)` of the `&ININPUT` group of the engine input `inp_path` as the engine's READ
assigns it, the value of the last entry that covers the index; `nothing` when none does or
the package does not read the groups ([`_restart_blocks`](@ref)).
"""
function _input_kz(inp_path::AbstractString, index::Integer)::Union{Nothing,Int}
    blocks = try
        _restart_blocks(read(inp_path, String), inp_path)
    catch e
        e isa ErrorException || rethrow()
        return nothing
    end
    length(blocks) >= 2 || return nothing
    covering = filter(
        e -> e.name == "KZ" && e.first <= index <= e.first + length(e.values) - 1,
        blocks[2].entries,
    )
    isempty(covering) && return nothing
    entry = last(covering)
    return tryparse(Int, strip(blocks[2].text[entry.values[index - entry.first + 1]]))
end

"""
    _refuse_input_kz2(original_inp, kz)

Throw an `ArgumentError` when a restart from the engine input `original_inp` would run with
`KZ(2) ≥ 2`: from the override `kz[2]`, else from the input itself (a hand-written input
that the loader did not see). See `_KZ2_RESTART_REASON`. `restart_simulation` and
`submit_restart` continue such a run with `kz = Dict(2 => 1)`; `resume_run` takes no
overrides and refuses it.
"""
function _refuse_input_kz2(original_inp::AbstractString, kz)
    kz !== nothing && haskey(kz, 2) && return nothing     # the override is checked with the others
    v = _input_kz(original_inp, 2)
    (v !== nothing && v >= 2) && throw(
        ArgumentError(
            "restart: $(basename(original_inp)) sets KZ(2) = $v; " *
            _KZ2_RESTART_REASON *
            "; restart_simulation and submit_restart continue the run with kz = Dict(2 => 1) " *
            "(resume_run takes no overrides)",
        ),
    )
    return nothing
end

"""
    _scalar_token(block, name, place) -> UnitRange{Int}

Position of the value of the scalar `name` in the text of `block`
([`_namelist_block`](@ref)). An error that names `place` is raised unless the group
holds the entry once: where it is absent or repeated, the engine would not run with
the value written in its place.
"""
function _scalar_token(
    block::NamedTuple,
    name::AbstractString,
    place::AbstractString,
)::UnitRange{Int}
    found = filter(e -> e.name == name, block.entries)
    length(found) == 1 ||
        error("restart: $(isempty(found) ? "no" : "more than one") $name entry in $place")
    return only(only(found).values)
end

"""
    _kz_token(block, index, place) -> UnitRange{Int}

Position of the value of option `KZ(index)` in the text of the `&ININPUT` `block`
([`_namelist_block`](@ref)). The values of an entry go to consecutive options from
its first index on, whatever its form (`KZ=`, `KZ(i)=`, `KZ(a:b)=`). An error that
names `place` is raised unless one entry alone assigns the option: a second one
would undo or precede the override.
"""
function _kz_token(block::NamedTuple, index::Integer, place::AbstractString)::UnitRange{Int}
    covering = filter(block.entries) do e
        e.name == "KZ" && e.first <= index <= e.first + length(e.values) - 1
    end
    length(covering) == 1 || error(
        "restart: $(isempty(covering) ? "no" : "more than one") entry in $place assigns " *
        "KZ($index)",
    )
    entry = only(covering)
    return entry.values[index - entry.first + 1]
end

"""
    _replace_tokens(text, edits) -> String

`text` with the text at each position of `edits` (`range => text`, ranges that do
not overlap) replaced.
"""
function _replace_tokens(text::AbstractString, edits::Vector{Pair{UnitRange{Int},String}})::String
    out = String(text)
    for (range, new) in sort(edits; by = e -> first(first(e)), rev = true)
        out = string(
            SubString(out, 1, prevind(out, first(range))),
            new,
            SubString(out, last(range) + 1),
        )
    end
    return out
end

"""
    _restart_inp_text(original_inp, tcrit_extra; tcrtp0 = nothing, kz = nothing) -> String

Text of the restart input for `KSTART = 2`, from the original input file: its
`&INNBODY6` group with `KSTART` set to 2 (and `TCRTP0` replaced when given) and
its `&ININPUT` group with `TCRIT` set to `tcrit_extra`, which the
engine adds to the saved time (`modify.F`: `TCRIT = TTOT + TCRIT`), then its
`&INSSE`, `&INBSE` and `&INCOLL` groups: `MODIFY` reads them again
through `READSE`, which without them keeps the Level defaults (and logs an
invalid namelist for each), so non-default stellar, binary-evolution or
collision parameters would revert at the restart. `&INDATA` and the later
namelists are not read on restart and are omitted. With `kz`, a
`Dict(index => value)`, the listed options are replaced in the `KZ` entries
of the `&ININPUT` group; the engine re-reads that group at `KSTART = 2`
through `modify.F`, so the options take effect from the dump.

The groups are those the engine's READs find in the original, one behind the
other ([`_restart_blocks`](@ref)); each is read completely
([`_namelist_block`](@ref)) and written as it stood, from its `&` to its `/`,
with only the values asked for replaced
([`_scalar_token`](@ref), [`_kz_token`](@ref)). A group the package does not read
to its end, an entry to be replaced that is not there once and an option that one
entry alone does not assign raise an error, so the restart input is never written
with a value other than the one asked for. The forms the package writes and ships
are read; of the wider syntax of Fortran namelists, much is refused.
`tcrit_extra` and `tcrtp0` must be finite and positive as `Float64` (the engine
reads `Inf` as an end time, and ignores a `TCRTP0` that is not positive).

The increment and the termination time are written with round-trip precision: the
engine ends a run at the first adjustment beyond `TCRIT − 20 DTMIN`, and four
decimals moved the end time by more than that at large N.
"""
function _restart_inp_text(
    original_inp::AbstractString,
    tcrit_extra::Real;
    tcrtp0::Union{Nothing,Real} = nothing,
    kz::Union{Nothing,AbstractDict{<:Integer,<:Integer}} = nothing,
)::String
    span = Float64(tcrit_extra)
    (isfinite(span) && span > 0) ||
        throw(ArgumentError("tcrit_extra must be finite and > 0; got $tcrit_extra"))
    limit = tcrtp0 === nothing ? nothing : Float64(tcrtp0)
    (limit === nothing || (isfinite(limit) && limit > 0)) ||
        throw(ArgumentError("tcrtp0 must be finite and > 0; got $tcrtp0"))
    if kz !== nothing
        for (i, v) in kz
            (1 <= i <= _KZ_SIZE && typemin(Int32) <= v <= typemax(Int32)) || throw(
                ArgumentError(
                    "restart: KZ($i) = $v is not an option index in 1:$(_KZ_SIZE) with a " *
                    "value of 32 bits",
                ),
            )
            (i == 2 && v >= 2) && throw(ArgumentError("restart: " * _KZ2_RESTART_REASON))
        end
    end
    blocks = _restart_blocks(read(original_inp, String), original_inp)
    in_nbody6 = "the &INNBODY6 block of $original_inp"
    in_input = "the &ININPUT block of $original_inp"
    edits = [Pair{UnitRange{Int},String}[] for _ in blocks]
    push!(edits[1], _scalar_token(blocks[1], "KSTART", in_nbody6) => "2")
    limit === nothing ||
        push!(edits[1], _scalar_token(blocks[1], "TCRTP0", in_nbody6) => repr(limit))
    push!(edits[2], _scalar_token(blocks[2], "TCRIT", in_input) => repr(span))
    if kz !== nothing
        for (i, v) in kz
            push!(edits[2], _kz_token(blocks[2], i, in_input) => string(Int(v)))
        end
    end
    # Each group starts a line of its own, so the READs of the engine find them as
    # they found them in the original.
    return join((_replace_tokens(b.text, e) for (b, e) in zip(blocks, edits)), "\n\n") * "\n"
end

"""
    _write_restart_inp(path, original_inp, tcrit_extra; tcrtp0 = nothing, kz = nothing)

Write the restart input of [`_restart_inp_text`](@ref) to `path`; returns `path`.
"""
function _write_restart_inp(
    path::AbstractString,
    original_inp::AbstractString,
    tcrit_extra::Real;
    tcrtp0::Union{Nothing,Real} = nothing,
    kz::Union{Nothing,AbstractDict{<:Integer,<:Integer}} = nothing,
)
    write(path, _restart_inp_text(original_inp, tcrit_extra; tcrtp0 = tcrtp0, kz = kz))
    return path
end

"""
    restart_simulation(run_dir; tcrit_extra, dump = nothing, tcrtp0 = nothing,
                       base_dir = nothing, kz = nothing, engine = :run) -> String

Continue a finished or interrupted run from one of the engine's COMMON
dumps for `tcrit_extra` further N-body time units (the engine then ends at the first
adjustment past the new end time, which from a dump off the adjustment grid, a stop or a
deferred end, can be up to one adjustment interval later; `resume_run` and
`submit_restart(t_end = …)` take the span from the dump time instead). The chosen dump
(default: the last restartable `comm.[12]_<t>` in `output/`, chosen as by
[`resume_run`](@ref); a `dump` written during triple, quad or chain
regularization, `NSUB > 0`, is refused with an `ArgumentError`) is copied to
`output/comm.1`, which is what `KSTART = 2` reads, as a working copy that is
removed when the engine exits. A restart from a dump older than the last
moves what was written after it to `output/discarded/segment_<k>/`, as
[`resume_run`](@ref) does; that is the call for continuing a run to its
original end time. A restart whose span ends before the run's end time does not
shorten the run: its segment is recorded as `span_end`, not `completed`, and
`resume_run` continues it (with the input of the run: `tcrtp0` and `kz` given
here hold for this segment's input only, the options through the dump). A last
segment still recorded as `running` is refused with
an `ArgumentError` while its engine is alive on this host, and when the record is
that of another host, which cannot be checked from here
([`confirm_segment_ended`](@ref)); otherwise its record is closed from the stdout
capture, as [`resume_run`](@ref) does. `tcrit_extra`, `tcrtp0`, `kz`, the
engine binary, a cost budget that refuses and the dump are checked before
anything is written, so a call that cannot start the engine leaves the run
directory as it was. `tcrtp0` replaces the termination time `TCRTP0` [Myr] of the
engine input, which is kept otherwise.
A restart input is written from the run's original input
file; the engine runs in the same output directory with stdout and stderr
appended, so `out1000`, `lagr.7`, `esc.11`, and the time-stamped snapshot
and stellar-evolution files continue. `RUN_INFO.toml` gains one entry in its
`segments` list per launch and the telemetry of each segment goes to its own
CSV. The frozen `config.toml` of the run carries absolute paths, so the
engine tree is found without a `base_dir`; one may still be given to
override it. Returns `run_dir`.

`kz` holds engine option overrides, `Dict(index => value)`, applied to the
`&ININPUT` block of the restart input only (the original input file is
untouched) and recorded in the segment record as `kz_overrides`. `engine`
selects the binary: `:run` (the default) reuses the copy placed in `output/`
at the first launch; `:backend` replaces that copy with the build of the
configured backend (`install.install_dir`), keeps the previous copy as
`<binary>.<commit>`, named by the `backend_commit` of the previous
`output/BUILD_INFO.toml` (`previous` when absent), and refreshes
`output/BUILD_INFO.toml`; it is recorded as `engine` in the segment record.
Together they continue a run after an engine fix, or with few-body
regularisation switched on.
"""
function restart_simulation(
    run_dir::AbstractString;
    tcrit_extra::Real,
    dump::Union{Nothing,AbstractString} = nothing,
    tcrtp0::Union{Nothing,Real} = nothing,
    base_dir::Union{Nothing,AbstractString} = nothing,
    kz::Union{Nothing,AbstractDict{<:Integer,<:Integer}} = nothing,
    engine::Symbol = :run,
)::String
    return _with_launch_claim(run_dir; entry = "restart_simulation") do
        _restart_simulation(run_dir; tcrit_extra, dump, tcrtp0, base_dir, kz, engine)
    end
end

"""[`restart_simulation`](@ref) under the launch claim of the run."""
function _restart_simulation(
    run_dir::AbstractString;
    tcrit_extra::Real,
    dump::Union{Nothing,AbstractString} = nothing,
    tcrtp0::Union{Nothing,Real} = nothing,
    base_dir::Union{Nothing,AbstractString} = nothing,
    kz::Union{Nothing,AbstractDict{<:Integer,<:Integer}} = nothing,
    engine::Symbol = :run,
)::String
    engine in (:run, :backend) ||
        throw(ArgumentError("restart: engine must be :run or :backend; got :$engine"))
    run_dir = abspath(run_dir)
    out_dir = joinpath(run_dir, "output")
    isdir(out_dir) || error("restart: $out_dir does not exist")
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || error("restart: $info_path not found; only pipeline runs can be restarted")
    info = TOML.parsefile(info_path)
    original_inp = joinpath(out_dir, get(info["run"], "input_file", ""))
    isfile(original_inp) || error(
        "restart: original input file not recorded or missing (run.input_file in RUN_INFO.toml)",
    )
    cfg = load_config(joinpath(run_dir, "config.toml"))
    base_dir === nothing && (base_dir = cfg.config_dir)
    # Everything that can refuse the launch comes before the first write: the
    # arguments, the engine binary, the recoil and the Level of the restart input
    # against the binary that will run, a refusing cost budget, a segment still
    # running (before a dump is looked for beside it), then the dump
    _restart_preflight(
        cfg,
        base_dir,
        original_inp,
        tcrit_extra;
        tcrtp0 = tcrtp0,
        kz = kz,
        engine = engine,
        out_dir = out_dir,
    )
    stdout_path = joinpath(out_dir, cfg.postprocess.stdout_file)
    segments = get(info, "segments", Any[])
    if !isempty(segments) && _last_status(segments[end], stdout_path) == "running"
        _refuse_running_segment(run_dir, out_dir, segments[end]; caller = "restart")
    end
    if dump === nothing
        resumable = _resume_dump(out_dir, stdout_path)
        resumable === nothing &&
            error("restart: no restartable COMMON dump (comm.[12]_<t>) in $out_dir")
        chosen = resumable.file
    else
        chosen = String(dump)
        dump_path = joinpath(out_dir, chosen)
        isfile(dump_path) || error("restart: dump not found: $dump_path")
        _dump_complete(dump_path) ||
            throw(ArgumentError("restart: $chosen is incomplete (truncated write)"))
        counts = _dump_counts(dump_path)
        (counts !== nothing && counts.nsub > 0) && throw(
            ArgumentError(
                "restart: $chosen was written during triple, quad or chain regularization " *
                "(NSUB = $(counts.nsub)); the subsystem is not part of the dump, so it cannot " *
                "start a restart — choose an earlier dump",
            ),
        )
    end

    # Exact time of the dump from its stdout line, else from the file itself
    markers = _dump_markers(stdout_path)
    k = findlast(m -> m.file == chosen, markers)
    marker =
        k === nothing ?
        (file = String(chosen), time_nb = _dump_time_exact(out_dir, chosen), line_end = -1) :
        markers[k]

    # A record left open is closed from the stdout before the join is judged
    last_status =
        isempty(segments) ? "" :
        _settle_last_segment(run_dir, out_dir, stdout_path, segments[end]; caller = "restart")
    index = isempty(segments) ? 0 : Int(get(segments[end], "index", length(segments)))
    discarded =
        _discard_after(out_dir, stdout_path, marker; segment = index, last_status = last_status)
    if !isempty(discarded["moved"])
        @info "Resume from $(marker.file) (t = $(marker.time_nb)): " *
              "$(length(discarded["moved"])) item(s) written after that dump moved to " *
              "$(discarded["dir"])"
        if !isempty(discarded["uncut"])
            @warn "Appended files not cut at the join; they keep what the interrupted segment " *
                  "wrote after t = $(discarded["t_from"]): $(join(discarded["uncut"], ", "))"
        end
    end
    @info "Restart from $chosen (t = $(marker.time_nb)) for $tcrit_extra more N-body time units"

    return _launch_restart(
        cfg,
        run_dir,
        out_dir,
        original_inp,
        chosen,
        tcrit_extra;
        t_start = marker.time_nb,
        base_dir = base_dir,
        tcrtp0 = tcrtp0,
        discarded = isempty(discarded["moved"]) ? nothing : discarded,
        rerun = !discarded["clean"],
        kz = kz,
        engine = engine,
    )
end

"""
    _execute_simulation(cfg, run_dir, out_dir, input_path;
                        base_dir = cfg.config_dir, label = "simulation",
                        restart = nothing) -> String

Shared execution core for [`run_simulation`](@ref), the merger pipeline,
and [`restart_simulation`](@ref): locates the binary, freezes the config
into `run_dir` (with its paths made absolute against `base_dir`, see
[`_with_absolute_paths`](@ref)), copies the binary and the input file into
`out_dir` for reproducibility, writes the launch script, and runs it under
the teed run log with the opt-in live monitor. `input_path` must be
absolute (the launch script executes from `out_dir`). With `restart = (;
dump, tcrit_extra)` the binary copy is reused, stdout and stderr are
appended, and the run summary records a further segment; the optional
fields `discarded` (the record of [`_discard_after`](@ref)) and `rerun` (whether
the segment repeats an interval) are stored in the segment record. Every segment
record holds `record_offsets`, the sizes of `coll.13` and `coal.24` before the
engine starts, from which post-processing assigns their records to segments
([`_restart_dedup`](@ref)). Returns `run_dir`.
"""
function _execute_simulation(
    cfg::Nbody6Config,
    run_dir::AbstractString,
    out_dir::AbstractString,
    input_path::AbstractString;
    base_dir::AbstractString = cfg.config_dir,
    label::AbstractString = "simulation",
    restart::Union{Nothing,NamedTuple} = nothing,
)::String
    sim = cfg.simulation
    run_id = basename(run_dir)
    is_restart = restart !== nothing

    # --- Locate binary ---
    src_dir = _resolve_path(base_dir, cfg.install.install_dir)
    binary = _find_binary(src_dir, sim.binary_name, cfg.build)
    # A restart takes its sizes from the dump, which the same build wrote.
    is_restart || _check_engine_limits(input_path, _engine_limits(src_dir))
    # A recoil needs the engine tag with the corrected routine, whoever wrote the input and
    # whichever segment this is (a restart input carries the &INBSE group of the original);
    # Level '0' with stellar evolution leaves kicktype at 0, a recoil, on any tag
    _check_recoil_input(input_path, cfg.install.ref; src_dir = src_dir)
    # A hand-written input with KZ(2) >= 2: this segment runs with it
    kz2 = is_restart ? nothing : _input_kz(input_path, 2)
    (kz2 !== nothing && kz2 >= 2) &&
        @warn "The engine input $(basename(input_path)) sets KZ(2) = $kz2, which the package " *
              "refuses in its own inputs: at an energy error above 5 QE the engine's restart " *
              "within the run stops at the read of comm.1 with an end-of-file error. " *
              "restart_simulation and submit_restart continue the run with kz = Dict(2 => 1); " *
              "resume_run refuses it"
    # Known at the first launch, not when the run is to be continued
    refusal = is_restart ? "" : _restart_refusal(input_path)
    isempty(refusal) ||
        @warn "The engine input $(basename(input_path)) is not of the forms from which the " *
              "package writes a restart input: the run can start, but resume_run, " *
              "restart_simulation and submit_restart will refuse to continue it ($refusal)"
    # --- Cost estimate of the launch against the configured wall-time budget ---
    estimate = _launch_cost_estimate(cfg, input_path, is_restart ? restart.tcrit_extra : nothing)

    # --- Provenance at launch: the record names the code that ran, not the
    # tree found when the record is written hours later (a `git pull` during
    # a long run used to change the recorded commit).
    provenance = Dict{String,Any}(
        "package_commit" => _source_stamp(_PACKAGE_ROOT),
        "backend_commit" => isempty(src_dir) ? "unknown" : _git_commit(src_dir),
    )

    # --- Save frozen config (absolute paths: loadable from anywhere) ---
    is_restart || save_config(_with_absolute_paths(cfg, base_dir), joinpath(run_dir, "config.toml"))

    # --- Copy binary, build record and input for reproducibility (kept on restart) ---
    local_binary = joinpath(out_dir, basename(binary))
    # `engine = :backend` on restart: the backend build replaces the run's copy.
    refresh = restart !== nothing && haskey(restart, :engine) && restart.engine == :backend
    if refresh && isfile(local_binary)
        out_build_info = joinpath(out_dir, "BUILD_INFO.toml")
        prev =
            isfile(out_build_info) ?
            string(get(TOML.parsefile(out_build_info), "backend_commit", "previous")) : "previous"
        isempty(prev) && (prev = "previous")
        mv(local_binary, local_binary * "." * prev; force = true)
        @info "Engine binary of the run replaced by the backend build; the previous copy is " *
              "$(basename(local_binary)).$prev"
    end
    if !(is_restart && isfile(local_binary)) || refresh
        cp(binary, local_binary; force = true)
        chmod(local_binary, 0o755)
        build_info = joinpath(dirname(binary), "BUILD_INFO.toml")
        isfile(build_info) && cp(build_info, joinpath(out_dir, "BUILD_INFO.toml"); force = true)
    end
    # the binary this segment runs is the copy of the run, which a restart keeps: with a
    # recoil it has to hold the corrected routine, whatever the reference and the tree say
    recoil = _recoil_setting(input_path)
    recoil === nothing || _check_recoil_binary(local_binary, recoil)
    input_copy = joinpath(out_dir, basename(input_path))
    abspath(input_path) == abspath(input_copy) || cp(input_path, input_copy; force = true)

    # --- A stop request of an earlier segment would end this one at once ---
    stale_stop = joinpath(out_dir, _STOP_FILE)
    if isfile(stale_stop)
        rm(stale_stop)
        @info "Removed a stop request left in $(out_dir) by an earlier segment"
    end
    # A pid file survives a segment whose script was killed with its group.
    rm(joinpath(out_dir, _ENGINE_PID_FILE); force = true)

    # --- Build launch script ---
    stdout_path = joinpath(out_dir, cfg.postprocess.stdout_file)
    stderr_path = joinpath(out_dir, "err1000")
    # A restart appends to the capture: this segment's stdout starts here.
    stdout_offset = is_restart && isfile(stdout_path) ? filesize(stdout_path) : 0
    launch_script = _write_launch_script(
        out_dir,
        local_binary,
        input_path,
        stdout_path,
        stderr_path,
        cfg;
        append = is_restart,
    )

    # --- Execute, teeing pipeline logs to the run directory ---
    _with_run_log(run_dir) do
        omp_threads = _effective_omp_threads(sim)
        threads_total = omp_threads * sim.mpi_ranks
        if threads_total > Sys.CPU_THREADS
            @warn "CPU oversubscription: $(sim.mpi_ranks) rank(s) × $omp_threads OpenMP threads " *
                  "exceed the $(Sys.CPU_THREADS) logical CPUs of this host"
        end
        @info "Backend threads: $omp_threads OpenMP × $(sim.mpi_ranks) MPI rank(s)"

        # Segment index: 1 for the initial launch, one more per restart.
        segment = 1 + _segment_count(joinpath(run_dir, "RUN_INFO.toml"))
        # N-body time the segment starts from: the dump's exact time when
        # the caller knows it, else the one the dump file holds.
        t_start_nb = if restart === nothing
            0.0
        elseif haskey(restart, :t_start)
            Float64(restart.t_start)
        else
            _dump_time_exact(out_dir, restart.dump)
        end

        # Sizes of the appended event files before the engine starts: the records
        # after them are this segment's (restart duplicates, `_collision_logs!`).
        # A fresh start deletes the files (`file_init.F`), whatever the directory held.
        record_offsets = Dict{String,Any}(
            f => (
                (is_restart && isfile(joinpath(out_dir, f))) ?
                Int(filesize(joinpath(out_dir, f))) : 0
            ) for f in _APPENDED_RECORD_FILES
        )
        cpu_before = _children_cpu_times()
        t_start = time()
        launch_date = Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
        @info "Starting $label..."
        # Own session (detach): the hangup of a terminal closing above the
        # pipeline never reaches the engine. An operator interrupt is turned
        # into `_terminate` below, since the terminal's Ctrl-C no longer is.
        process = cd(out_dir) do
            run(detach(`bash $launch_script`); wait = false)
        end
        # Taken once: `getpid` throws for a process that has already exited.
        script_pid = Int(getpid(process))
        # Known to the exit hook until reaped, so a terminated driver stops it.
        engine_pid = Int32(script_pid)

        # An exception while the engine runs (an operator interrupt, a failing
        # monitor, a record that cannot be written) leaves it without a waiting
        # driver. Stop first, record after: the console may be gone with whoever
        # sent the interrupt, and a report that fails must not leave the engine
        # running. The SIGTERM is a stop request; the engine may stop with a dump
        # within the grace, and the record, when it was opened, holds the outcome.
        # Returns the status recorded and the dump of the stop.
        function stop_and_record(interrupted::Bool)
            _terminate(process)
            int_status = _segment_status(
                stdout_path;
                offset = stdout_offset,
                exit_status = _exit_status(process),
            )
            # END RUN of a restart for a span that ends before the run's end time
            int_status = _span_status(
                int_status,
                run_dir,
                segment,
                stdout_path;
                offset = stdout_offset,
                out_dir = out_dir,
            )
            int_dump = _stop_dump(stdout_path; offset = stdout_offset)
            t_int_recorded = _recorded_end_time(
                stdout_path;
                offset = stdout_offset,
                stopped = int_status == "stopped" && !isempty(int_dump),
            )
            int_t_end = isnan(t_int_recorded) ? nothing : t_int_recorded
            _close_segment(
                run_dir,
                segment;
                status = int_status,
                exit_status = _exit_status(process),
                elapsed = time() - t_start,
                t_end = int_t_end,
                fields = Dict{String,Any}(
                    "stop_requested" => interrupted ? "interrupt" : "exception",
                    "stop_dump" => int_dump,
                ),
            )
            return (int_status, int_dump)
        end

        # From the start of the engine to the wait below, an exception stops the
        # engine as well: the wait for its pid, the record and the helper tasks
        # come before the handler of the wait. The sampler stops only on request.
        sampler = Ref{Union{Nothing,TelemetryMonitor}}(nothing)
        launched = try
            # Registered first: a driver that is terminated while it waits for the pid
            # of the engine or writes the record stops the engine through the exit hook,
            # which closes no record where none was opened yet.
            _register_engine(
                _ActiveEngine(
                    engine_pid,
                    String(run_dir),
                    String(out_dir),
                    String(stdout_path),
                    stdout_offset,
                    segment,
                    t_start,
                    sim.stop_margin,
                ),
            )
            # The record of the segment exists while the engine runs, so a
            # pipeline killed before the engine exits leaves it on file.
            opening = Dict{String,Any}(
                "index" => segment,
                "kind" => is_restart ? "restart" : "initial",
                "status" => "running",
                "date" => launch_date,
                "input" => basename(input_copy),
                "dump" => is_restart ? restart.dump : "",
                "tcrit_extra" => is_restart ? restart.tcrit_extra : 0.0,
                "engine" =>
                    (restart !== nothing && haskey(restart, :engine)) ?
                    String(restart.engine) : "run",
                "t_start" => t_start_nb,
                "host" => gethostname(),
                "pid" => script_pid,
                "package_commit" => provenance["package_commit"],
                "stdout_offset" => stdout_offset,
                "record_offsets" => record_offsets,
                "stop_requested" => "",
            )
            (restart !== nothing && haskey(restart, :rerun)) &&
                (opening["rerun"] = restart.rerun)
            isempty(sim.gpu_list) || (opening["gpu_list"] = copy(sim.gpu_list))
            estimate === nothing || merge!(opening, _cost_fields(estimate))
            # `pid` is the launch script, the engine's parent and the process a
            # stop request (SIGTERM) is addressed to; `engine_pid` is the engine.
            launched_engine = _engine_pid(out_dir; process = process)
            launched_engine === nothing || (opening["engine_pid"] = launched_engine)
            slurm_job_id = get(ENV, "SLURM_JOB_ID", "")
            isempty(slurm_job_id) || (opening["slurm_job_id"] = slurm_job_id)
            restart !== nothing &&
                haskey(restart, :discarded) &&
                (opening["discarded"] = restart.discarded)
            if restart !== nothing && haskey(restart, :kz) && restart.kz !== nothing
                opening["kz_overrides"] = Dict{String,Int}(string(k) => v for (k, v) in restart.kz)
            end
            _open_segment(run_dir, run_id, opening; input_file = basename(input_copy))

            # The helper tasks below hand an operator interrupt to this task, the
            # one waiting on the engine: SIGINT lands in whichever task is current.
            waiting = current_task()

            # The launch script is the engine's parent: the sampler follows the
            # process tree below it (the engine, or an mpirun launcher and its ranks).
            monitor = if sim.telemetry_interval > 0
                _start_telemetry(
                    run_dir,
                    script_pid,
                    t_start;
                    interval = sim.telemetry_interval,
                    gpu_probe = cfg.build.enable_gpu,
                    gpu_list = sim.gpu_list,
                    csv_name = segment == 1 ? "telemetry.csv" : "telemetry_$(segment).csv",
                    interrupt_to = waiting,
                )
            else
                nothing
            end
            sampler[] = monitor

            # Start-up watchdog: terminate a run that never advances past t = 0.
            watchdog =
                sim.startup_timeout > 0 ?
                _start_startup_watchdog(
                    stdout_path,
                    process,
                    sim.startup_timeout;
                    interrupt_to = waiting,
                    offset = stdout_offset,
                ) : nothing
            # Stall watchdog: stop an engine whose output stops advancing after start-up.
            staller =
                sim.stall_timeout > 0 ?
                _start_stall_watchdog(
                    out_dir,
                    stdout_path,
                    process,
                    sim.stall_timeout;
                    interrupt_to = waiting,
                    offset = stdout_offset,
                ) : nothing
            # Stellar-evolution options: the engine's echo against the input's
            # groups; READSE falls back to the Level values on a malformed group
            # and reports it only by a stdout line.
            echo_check = _start_echo_check(
                input_copy,
                stdout_path,
                process;
                offset = stdout_offset,
                interrupt_to = waiting,
                on_result = r -> _annotate_segment(
                    run_dir,
                    segment,
                    Dict{String,Any}(
                        "stellar_echo" => r.status,
                        "stellar_echo_mismatches" => collect(String, r.mismatches),
                    ),
                ),
            )
            # Completion monitor: an engine that printed END RUN but never exits
            # is terminated after the grace period and recorded as completed.
            completion =
                sim.exit_grace > 0 ?
                _start_completion_monitor(
                    stdout_path,
                    process,
                    sim.exit_grace;
                    interrupt_to = waiting,
                    offset = stdout_offset,
                ) : nothing
            # Wall budget: a stop request `stop_margin` seconds before it expires,
            # termination at the budget.
            stopper =
                sim.wall_budget > 0 ?
                _start_stop_timer(
                    out_dir,
                    process,
                    sim.wall_budget,
                    sim.stop_margin;
                    interrupt_to = waiting,
                ) : nothing
            # Checkpoint retention: only the newest periodic dumps are kept.
            pruner =
                sim.checkpoint_keep > 0 ?
                _start_dump_pruner(
                    out_dir,
                    process,
                    sim.checkpoint_keep;
                    protect = is_restart ? String[restart.dump] : String[],
                    interrupt_to = waiting,
                ) : nothing
            (; opening, monitor, watchdog, staller, echo_check, completion, stopper, pruner)
        catch e
            interrupted = e isa InterruptException
            try
                stop_and_record(interrupted)
            finally
                started = sampler[]
                started === nothing || (started.stop_requested = true)
                if !process_running(process)
                    _deregister_engine(engine_pid)
                    # The script removes the file itself unless it was killed with its group.
                    rm(joinpath(out_dir, _ENGINE_PID_FILE); force = true)
                end
            end
            cause = interrupted ? "Interrupted" : "Exception at the launch ($(typeof(e)))"
            @warn "$(cause); the engine was terminated before the driver waited on it"
            rethrow()
        end
        (; opening, monitor, watchdog, staller, echo_check, completion, stopper, pruner) = launched

        # Live ticker is opt-in and interactive-only; the Fortran stdout is
        # captured to out1000 regardless.
        try
            if sim.monitor && stderr isa Base.TTY
                _monitor_stdout_file(
                    stdout_path,
                    process,
                    t_start;
                    live = sim.live_diagnostics,
                    live_interval = sim.live_interval,
                )
            end
            wait(process)
        catch e
            # Stop first, report after (`stop_and_record`)
            interrupted = e isa InterruptException
            int_status, int_dump = stop_and_record(interrupted)
            watchdog === nothing || (watchdog.stop[] = true)
            staller === nothing || (staller.stop[] = true)
            completion === nothing || (completion.stop[] = true)
            stopper === nothing || (stopper.stop[] = true)
            pruner === nothing || (pruner.stop[] = true)
            monitor === nothing || (monitor.stop_requested = true)
            cause = interrupted ? "Interrupted" : "Exception while the engine ran ($(typeof(e)))"
            if int_status == "stopped"
                @warn "$(cause); the engine stopped on the request" *
                      (isempty(int_dump) ? "" : " with the dump $(int_dump)") *
                      " and the run can be resumed"
            else
                @warn "$(cause); the engine was terminated (stop request by SIGTERM, SIGKILL " *
                      "of its process group after $(_KILL_GRACE_SECONDS) s)"
            end
            rethrow()
        finally
            # Reaped by `wait` or `_terminate` by now; an engine still running
            # (a termination that itself failed) stays known to the exit hook.
            if !process_running(process)
                _deregister_engine(engine_pid)
                # The script removes the file itself unless it was killed with its group.
                rm(joinpath(out_dir, _ENGINE_PID_FILE); force = true)
            end
        end
        watchdog === nothing || (watchdog.stop[] = true)
        staller === nothing || (staller.stop[] = true)
        completion === nothing || (completion.stop[] = true)
        stopper === nothing || (stopper.stop[] = true)
        pruner === nothing || (pruner.stop[] = true)
        pruner === nothing || wait(pruner.task)
        # The echo is written before the first adjustment; a check still pending
        # here (an engine that exited at once) is settled from the final capture.
        echo = try
            wait(echo_check.task)
            echo_check.result[]
        catch err
            # A defect of the check must not cost the record of the run.
            @warn "Stellar-option echo check failed: $(sprint(showerror, err))"
            (; status = "error", mismatches = String[])
        end
        if echo.status == "pending"
            final = check_stellar_echo(input_copy, stdout_path; offset = stdout_offset)
            echo = final.status == "pending" ? (; status = "absent", mismatches = String[]) : final
        end
        echo_fired = echo_check.fired[]

        elapsed = time() - t_start
        telemetry =
            _finish_telemetry(monitor, cpu_before, _children_cpu_times(), elapsed, threads_total)
        merge!(telemetry, _backend_performance(stdout_path, stderr_path))

        hung = watchdog !== nothing && watchdog.fired[]
        stalled = staller !== nothing && staller.requested[]
        completed = _run_completed(stdout_path; offset = stdout_offset)
        killed_after_completion = completion !== nothing && completion.fired[]
        status =
            killed_after_completion ? "completed" :
            _segment_status(
                stdout_path;
                offset = stdout_offset,
                exit_status = _exit_status(process),
                watchdog = hung,
                stalled = stalled,
            )
        stop_dump = _stop_dump(stdout_path; offset = stdout_offset)
        t_recorded = _recorded_end_time(
            stdout_path;
            offset = stdout_offset,
            stopped = status in ("stopped", "stalled") && !isempty(stop_dump),
        )
        t_end = isnan(t_recorded) ? t_start_nb : t_recorded
        # END RUN of a restart for a span that ends before the run's end time
        status = _span_status(
            status,
            run_dir,
            Int(opening["index"]),
            stdout_path;
            offset = stdout_offset,
            out_dir = out_dir,
        )
        if killed_after_completion
            @warn "The engine printed END RUN but had not exited $(sim.exit_grace) s later; " *
                  "terminated and recorded as $(status) (exit status $(_exit_status(process)))"
        elseif stalled
            @warn "Stall watchdog: the run made no progress for $(sim.stall_timeout) s after " *
                  "start-up and was stopped (recorded as stalled; a resume is refused because the " *
                  "engine would stall again: inspect the end of the stdout capture, then continue " *
                  "with restart_simulation)"
        elseif !success(process) && !hung
            @warn "Simulation exited with non-zero status ($(_exit_status(process))) after $(_format_elapsed(elapsed))"
        end

        # --- Write run summary (before raising, so a watchdog kill is on record) ---
        _write_run_summary(
            cfg,
            run_dir,
            run_id,
            stdout_path,
            out_dir,
            elapsed;
            telemetry = telemetry,
            input_file = basename(input_copy),
            src_dir = src_dir,
            provenance = provenance,
            segment = merge(
                opening,
                Dict{String,Any}(
                    "status" => status,
                    "elapsed_seconds" => round(elapsed; digits = 1),
                    "exit_status" => _exit_status(process),
                    "completed" => status == "completed",
                    "watchdog" => hung,
                    "terminated_after_completion" => killed_after_completion,
                    "stop_dump" => stop_dump,
                    "t_end" => t_end,
                    "stalled" => stalled,
                    "stop_requested" =>
                        stalled ? "stall" :
                        (stopper !== nothing && stopper.requested[]) ? "wall_budget" : "",
                    "dumps_pruned" => pruner === nothing ? 0 : pruner.removed[],
                    "stellar_echo" => echo.status,
                    "stellar_echo_mismatches" => collect(String, echo.mismatches),
                ),
            ),
        )
        if pruner !== nothing && pruner.removed[] > 0
            @info "Checkpoint retention: $(pruner.removed[]) periodic dump(s) removed " *
                  "($(Base.format_bytes(pruner.bytes[]))); the newest $(sim.checkpoint_keep) kept"
        end
        if echo_fired
            error(
                "Simulation terminated at start-up: the engine's echo of the SSE/BSE/collision " *
                "parameters does not match the input ($(echo.status)): " *
                join(echo.mismatches, "; ") *
                ". READSE falls back to the Level values on a " *
                "group it cannot read; correct the &INSSE/&INBSE/&INCOLL groups of " *
                "$(basename(input_copy)) (recorded in RUN_INFO.toml)",
            )
        end
        if hung
            error(
                "Simulation terminated by the start-up watchdog: no adjustment beyond t = 0 within " *
                "$(sim.startup_timeout) s. The engine hung after initialisation (recorded in " *
                "RUN_INFO.toml); check the interval values of the input file (DTADJ, DELTAT, DTPLOT " *
                "must have a short exact decimal expansion) or raise simulation.startup_timeout for large N",
            )
        end
        if haskey(telemetry, "cpu_efficiency")
            @info @sprintf(
                "CPU: %.1f s user + %.1f s system on %d thread(s); efficiency %.2f",
                telemetry["cpu_user_s"],
                telemetry["cpu_system_s"],
                threads_total,
                telemetry["cpu_efficiency"]
            )
        end

        if status == "span_end"
            @info "Simulation at the end of the restart's span, t = $(t_end) N-body units, " *
                  "before the run's end time; the run can be resumed. Run: $run_id  " *
                  "($(_format_elapsed(elapsed)))"
        elseif completed
            @info "Simulation complete. Run: $run_id  ($(_format_elapsed(elapsed)))"
        elseif status == "stopped"
            if isempty(stop_dump)
                @warn "Simulation stopped on a stop request without writing a dump; a resume " *
                      "starts from the last periodic dump. Run: $run_id  " *
                      "($(_format_elapsed(elapsed)))"
            else
                @info "Simulation stopped at t = $(t_end) N-body units on a stop request " *
                      "(dump $(stop_dump)); the run can be resumed. Run: $run_id  " *
                      "($(_format_elapsed(elapsed)))"
            end
        elseif status == "halted"
            @warn "Simulation halted by the engine's energy check at t = $(t_end) N-body units " *
                  "(exit status $(_exit_status(process))). Run: $run_id  " *
                  "($(_format_elapsed(elapsed))); the output is partial"
        elseif status == "killed" || status == "failed"
            @warn "Simulation ended without END RUN (status $(status), exit status " *
                  "$(_exit_status(process))). Run: $run_id  ($(_format_elapsed(elapsed))); " *
                  "the output is partial"
        end
    end
    return run_dir
end

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

"""`s` as one POSIX-shell word: single-quoted, embedded single quotes escaped."""
_sh_quote(s::AbstractString) = "'" * replace(String(s), "'" => "'\\''") * "'"

"""
    _launch_cuda_path(build, out_dir) -> String

CUDA toolkit the launch script exports: `build.cuda_path` when set, else the
`cuda_path` of the build record copied into `out_dir` (`BUILD_INFO.toml`),
so the engine runs against the toolkit it was compiled with, else
[`detect_cuda_path`](@ref). An unreadable record is passed over.
"""
function _launch_cuda_path(build::BuildConfig, out_dir::AbstractString)::String
    isempty(build.cuda_path) || return build.cuda_path
    record = joinpath(out_dir, "BUILD_INFO.toml")
    if isfile(record)
        recorded = try
            get(TOML.parsefile(record), "cuda_path", "")
        catch e
            e isa TOML.ParserError || rethrow()
            ""
        end
        recorded isa AbstractString && !isempty(recorded) && return String(recorded)
    end
    return detect_cuda_path()
end

"""Name of the file in the output directory that holds the engine's process id while it runs."""
const _ENGINE_PID_FILE = "engine.pid"

"""
Write a self-contained bash launch script that sets `ulimit`, environment
variables, and runs the simulation with proper I/O redirection.

A runtime-generated shell script is the one sanctioned bash use in this
package: `ulimit -s unlimited` (mandatory for the stack-heavy Fortran) can
only be applied to the child process from a wrapping shell; Julia's `run`
cannot set resource limits on the spawned binary.

The script stays the parent of the engine and owns the stop request. It
starts the engine (or `mpirun`) in a subshell that ignores SIGTERM (the
disposition survives `exec`), writes the engine's process id to
[`_ENGINE_PID_FILE`](@ref), and waits. A SIGTERM that reaches the script,
from the driver's [`_terminate`](@ref), from a batch scheduler at the time
limit or on cancellation, becomes the `STOP` file, on which the engine
stops with a dump at its next poll; the engine itself is never ended by SIGTERM.
The script exits with the engine's exit status, and re-raises on itself
the signal that ended the engine, so the driver sees the engine's end as
if it had spawned the engine directly. SIGKILL cannot be trapped: a SIGKILL
of the script alone orphans the engine, which is why the driver kills the
process group ([`_kill_group`](@ref)) and the record carries both ids.
"""
function _write_launch_script(
    run_dir::AbstractString,
    binary::AbstractString,
    input::AbstractString,
    stdout_file::AbstractString,
    stderr_file::AbstractString,
    cfg::Nbody6Config;
    append::Bool = false,
)::String
    redir_out = append ? ">>" : ">"
    redir_err = append ? "2>>" : "2>"
    path = joinpath(run_dir, "_launch.sh")
    sim = cfg.simulation
    build = cfg.build

    open(path, "w") do io
        println(io, "#!/bin/bash")
        println(io, "# Generated by Nbody6Dynamics.jl — DO NOT EDIT")
        println(io, "set -o pipefail")
        println(io, "ulimit -s unlimited")
        println(io, "export OMP_STACKSIZE=4096M")
        # OpenMP thread cap; 0 leaves the runtime default (inherited
        # OMP_NUM_THREADS or every logical CPU).
        sim.omp_threads > 0 && println(io, "export OMP_NUM_THREADS=$(sim.omp_threads)")
        # CUDA devices the engine may use (its own GPU_LIST variable; unset = all).
        if !isempty(sim.gpu_list)
            println(io, "export GPU_LIST=$(_sh_quote(join(sim.gpu_list, ' ')))")
            # The CUDA runtime orders devices fastest first; with PCI-bus order an
            # index names the same device for the engine and for nvidia-smi.
            println(io, "export CUDA_DEVICE_ORDER=PCI_BUS_ID")
        end

        # CUDA environment
        if build.enable_gpu
            cuda = _launch_cuda_path(build, run_dir)
            if !isempty(cuda)
                println(io, "export CUDA_HOME=$(_sh_quote(cuda))")
                println(io, "export PATH=$(_sh_quote(joinpath(cuda, "bin"))):\"\$PATH\"")
                println(
                    io,
                    "export LD_LIBRARY_PATH=$(_sh_quote(joinpath(cuda, "lib64"))):\"\$LD_LIBRARY_PATH\"",
                )
            end
        end

        # The simulation command (use stdbuf for line-buffered output if available)
        stdbuf_prefix = "command -v stdbuf >/dev/null 2>&1 && STDBUF='stdbuf -oL' || STDBUF=''"
        println(io, stdbuf_prefix)

        engine_call =
            "$(_sh_quote(binary)) < $(_sh_quote(input)) " *
            "$redir_out $(_sh_quote(stdout_file)) $redir_err $(_sh_quote(stderr_file))"
        launcher =
            build.enable_mpi && sim.mpi_ranks > 1 ?
            "mpirun --bind-to none -np $(sim.mpi_ranks) \$STDBUF " : "\$STDBUF "
        stop_file = _sh_quote(joinpath(abspath(run_dir), _STOP_FILE))
        pid_file = _sh_quote(joinpath(abspath(run_dir), _ENGINE_PID_FILE))
        # The script stays the engine's parent: SIGTERM to the script is a
        # stop request, the engine ignores SIGTERM (the disposition survives
        # exec), and the script ends the way the engine did.
        println(io, "trap 'touch $stop_file; interrupted=1' TERM")
        println(io, "( trap '' TERM; exec " * launcher * engine_call * " ) &")
        println(io, "pid=\$!")
        println(io, "echo \"\$pid\" > $pid_file")
        println(io, "rc=0")
        println(io, "while :; do")
        println(io, "    interrupted=0")
        # A trapped signal returns from `wait` at once (status > 128); the
        # engine's own end is told from it by the flag the trap sets.
        println(io, "    wait \"\$pid\"; w=\$?")
        println(io, "    if [ \"\$interrupted\" -eq 0 ]; then rc=\$w; break; fi")
        println(io, "    kill -0 \"\$pid\" 2>/dev/null && continue")
        # Cut short in the moment the engine ended: one more wait reports the
        # saved status (127 when the status was already reported).
        println(io, "    wait \"\$pid\"; w2=\$?")
        println(io, "    rc=\$w; [ \"\$w2\" -ne 127 ] && rc=\$w2")
        println(io, "    break")
        println(io, "done")
        println(io, "rm -f $pid_file")
        # Ended by a signal: the script re-raises it on itself.
        println(io, "if [ \"\$rc\" -gt 128 ] && [ \"\$rc\" -le 192 ]; then")
        println(io, "    sig=\$((rc - 128)); trap - \"\$sig\" 2>/dev/null; kill -s \"\$sig\" \$\$")
        println(io, "fi")
        println(io, "exit \"\$rc\"")
    end
    chmod(path, 0o755)
    return path
end

"""
    _engine_pid(out_dir; timeout = 2.0, process = nothing) -> Union{Nothing,Int}

Process id of the engine the launch script started in `out_dir`, from
[`_ENGINE_PID_FILE`](@ref), waited for up to `timeout` seconds (the script
writes it within milliseconds of the launch); `nothing` when the file has
not appeared or holds no integer. With `process`, the launch script's
process, the wait ends as soon as that process has exited (an engine that
ended at once, or a script that failed before the launch), after one last
read of the file.
"""
function _engine_pid(
    out_dir::AbstractString;
    timeout::Real = 2.0,
    process::Union{Nothing,Base.Process} = nothing,
)::Union{Nothing,Int}
    path = joinpath(out_dir, _ENGINE_PID_FILE)
    deadline = time() + timeout
    while true
        exited = process !== nothing && !process_running(process)
        if isfile(path)
            pid = tryparse(Int, strip(read(path, String)))
            pid === nothing || return pid
        end
        (exited || time() ≥ deadline) && return nothing
        sleep(0.05)
    end
end

"""
    _kill_group(pid, signal) -> Cint

Send `signal` to the process group of `pid` when `pid` leads a group of its
own (the launch script does, under `detach`), else to `pid` alone. The
group is never this process's own. Returns the `kill` status (0 on success).
"""
function _kill_group(pid::Integer, signal::Integer)::Cint
    pgid = ccall(:getpgid, Cint, (Cint,), pid)
    own = ccall(:getpgrp, Cint, ())
    target = (pgid > 0 && pgid == pid && pgid != own) ? -pgid : pid
    return ccall(:kill, Cint, (Cint, Cint), target, signal)
end

"""First tag of the engine fork whose recoil routine (`kickGW.f`) takes the spins by mass, draws its angles from the generator a dump holds, keeps a spin of zero and removes the radiated mass from the remnant."""
const _RECOIL_ENGINE_TAG = "v2026.07.28"

"""
    _fork_tag_number(ref) -> Union{Nothing,Int}

`N` of a tag `v2026.07.N` of the engine fork; `nothing` for any other reference (a
commit, a branch, the empty default).
"""
function _fork_tag_number(ref::AbstractString)::Union{Nothing,Int}
    m = match(r"^v2026\.07\.([0-9]+)$", ref)
    return m === nothing ? nothing : parse(Int, something(m.captures[1]))
end

"""
    _check_recoil_engine(ref, gw_recoil; src_dir = "")

Refuse a gravitational-wave recoil (`merger.nbody6.gw_recoil` other than `"off"`) on
an engine tag before [`_RECOIL_ENGINE_TAG`](@ref) with an `ArgumentError`: the recoil
routine of those tags exchanged the spins of two unequal masses, reset a spin of zero
to 0.5, drew three of its angles from a generator that a restart does not restore,
and left the remnant with the summed mass. A reference that is no tag of the fork
(`install.ref` a commit or a branch) cannot be placed and gives a warning. With the
engine tree `src_dir` the routine that is there is looked at as well
([`_check_recoil_source`](@ref)).
"""
function _check_recoil_engine(
    ref::AbstractString,
    gw_recoil::AbstractString;
    src_dir::AbstractString = "",
)
    gw_recoil == "off" && return nothing
    what = "merger.nbody6.gw_recoil = \"$gw_recoil\""
    _check_recoil_tag(ref, what)
    return _check_recoil_source(src_dir, what)
end

"""
    _recoil_setting(inp_path) -> Union{Nothing,String}

The recoil an engine input asks for, in words (`kicktype = 1 in run.inp`); `nothing`
without one. It is the `kicktype` of the `&INBSE` group, the last entry of the group as
the engine's reader keeps it, with a repeat count before the value or none
([`_group_region`](@ref)); −2, the engine's default, is no recoil, and so is an input
that does not set it. The group is the one the engine's READs reach, each from the line
below the end of the group read before it: the first `&ININPUT` of the input, the first
`&INSSE` below it, the first `&INBSE` below that, as [`_input_entry`](@ref) finds
`&INDATA`. An input in which that chain breaks before `&INBSE` (no `&INSSE` below
`&ININPUT`, a group that ends on the last line) is judged by the first `&INBSE` of the
file.
"""
function _recoil_setting(inp_path::AbstractString)::Union{Nothing,String}
    text = read(inp_path, String)
    from = 1
    for group in ("ININPUT", "INSSE")
        found = _group_region(text, group, from)
        below = found === nothing ? nothing : findnext('\n', text, found.stop)
        if below === nothing
            from = 1
            break
        end
        from = below
    end
    region = _group_region(text, "INBSE", from)
    region === nothing && return nothing
    entry = Regex(
        raw"\bkicktype[ \t\r\n]*=[ \t\r\n]*(?:0*[1-9][0-9]*\*)?([+-]?[0-9]+)(?=[ \t\r\n,;/]|$)",
        "i",
    )
    entries = collect(eachmatch(entry, region.body))
    isempty(entries) && return nothing
    kicktype = tryparse(Int, something(last(entries).captures[1]))
    (kicktype === nothing || kicktype == -2) && return nothing
    return "kicktype = $kicktype in $(basename(inp_path))"
end

"""
    _check_recoil_input(inp_path, ref; src_dir = "", binary = "")

[`_check_recoil_engine`](@ref) for the engine input `inp_path` as it is launched
([`_recoil_setting`](@ref)), whoever wrote the input: the reference, the engine tree
`src_dir` and the engine binary `binary` when they are given
([`_check_recoil_source`](@ref), [`_check_recoil_binary`](@ref)). An input with
`Level = '0'` and stellar evolution is refused first, on any reference
([`_check_stellar_level`](@ref)).
"""
function _check_recoil_input(
    inp_path::AbstractString,
    ref::AbstractString;
    src_dir::AbstractString = "",
    binary::AbstractString = "",
)
    _check_stellar_level(inp_path)
    what = _recoil_setting(inp_path)
    what === nothing && return nothing
    _check_recoil_tag(ref, what)
    _check_recoil_source(src_dir, what)
    return _check_recoil_binary(binary, what)
end

"""
    _check_stellar_level(inp_path)

Refuse the engine input `inp_path` with an `ArgumentError` when its `&ININPUT` group
sets `Level = '0'` together with `KZ(19) ≥ 3`. Under Level `'0'` the engine's `READSE`
(`input.F`) sets and reads none of the options of `&INSSE`, `&INBSE` and `&INCOLL`: they
keep the zeros of static storage, and `kicktype = 0` is a recoil, which the coalescence
and collision routines of stellar evolution apply to a merger of two compact remnants.

The group is the one the engine reads behind `&INNBODY6`, the first of the input when
there is no `&INNBODY6` ([`_namelist_block`](@ref), as for [`_ininput_values`](@ref)):
`Level` with either quote character, of which the engine's `CHARACTER*1` keeps the first
character, and `KZ(19)` from the entry that assigns it (`KZ=`, `KZ(19)=`, `KZ(a:b)=`),
the last one where several do. Nothing is refused when the group, `Level` or `KZ(19)`
cannot be read from the input; a group that the engine reads and this reading does not
(a comment inside it, a repeat count) gives a warning when it names Level 0.
"""
function _check_stellar_level(inp_path::AbstractString)
    text = read(inp_path, String)
    block = try
        opening = _namelist_block(text, "INNBODY6", 1, inp_path)
        _namelist_block(text, "ININPUT", opening === nothing ? 1 : opening.next, inp_path)
    catch e
        e isa ErrorException || rethrow()
        nothing
    end
    if block === nothing
        # A group the engine reads but the package cannot take entry by entry (a comment
        # inside it, a repeat count): the rule cannot be applied, which is said when the
        # group names Level 0
        region = _group_region(text, "ININPUT", 1)
        if region !== nothing && occursin(r"\blevel[ \t\r\n]*=[ \t\r\n]*['\"]?0"i, region.body)
            @warn "$(basename(inp_path)) sets Level = '0' in an &ININPUT group that cannot be " *
                  "read entry by entry: not checked whether KZ(19) ≥ 3, with which the engine " *
                  "runs stellar evolution on unset options and applies a recoil to a merger " *
                  "of two compact bodies"
        end
        return nothing
    end
    level = ""
    kz19 = nothing
    for entry in block.entries
        if entry.name == "LEVEL"
            isempty(entry.values) || (level = block.text[first(entry.values)])
        elseif entry.name == "KZ" && entry.first <= 19 < entry.first + length(entry.values)
            kz19 = tryparse(Int, block.text[entry.values[19 - entry.first + 1]])
        end
    end
    # the first character behind an opening quote is the one the engine keeps
    kept = lstrip(level, ('\'', '"'))
    startswith(kept, '0') || return nothing
    (kz19 === nothing || kz19 < 3) && return nothing
    throw(
        ArgumentError(
            "$(basename(inp_path)) sets Level = '0' with KZ(19) = $kz19: Level '0' leaves " *
            "every option of &INSSE, &INBSE and &INCOLL unset in the engine, the recoil option " *
            "among them (kicktype = 0, a recoil, in place of −2); stellar evolution " *
            "(KZ(19) ≥ 3) needs Level 'A', 'B' or 'C'",
        ),
    )
end

"""
    _check_recoil_binary(binary, what)

Refuse the recoil setting `what` (in words) when the engine binary `binary`, the file a
segment is about to run, is older than the tag with the corrected routine: the compiler
stores the text of a FORMAT in the binary, and one built before the tag does not hold
the record line `GW remnant:`. This is the test that decides: the reference and the
source tree say what would be built, and a restart runs the copy of the binary that the
run made at its first launch. Nothing is done without the file.
"""
function _check_recoil_binary(binary::AbstractString, what::AbstractString)
    (isempty(binary) || !isfile(binary)) && return nothing
    findfirst(codeunits("GW remnant:"), read(binary)) === nothing || return nothing
    throw(
        ArgumentError(
            "$what needs the engine fork at $(_RECOIL_ENGINE_TAG) or later, and the engine binary " *
            "$binary is older: it does not hold the record line `GW remnant:` of the corrected " *
            "recoil routine. A run keeps the binary of its first launch: rebuild the engine at " *
            "the tag and start anew, or continue with restart_simulation(...; engine = :backend), " *
            "or run without a recoil (gw_recoil = \"off\", kicktype = -2)",
        ),
    )
end

"""
    _check_recoil_source(src_dir, what)

Refuse the recoil setting `what` (in words) when the engine tree `src_dir` is older than
the tag with the corrected routine: its `src/Main/kickGW.f` prints no `GW remnant:`
line. `install.ref` names what a new clone checks out; an existing tree at another commit
is built as it stands, so the reference alone does not say which routine runs. Nothing is
done without the source file (an engine given as a binary alone).
"""
function _check_recoil_source(src_dir::AbstractString, what::AbstractString)
    isempty(src_dir) && return nothing
    routine = joinpath(src_dir, "src", "Main", "kickGW.f")
    isfile(routine) || return nothing
    occursin("GW remnant:", read(routine, String)) && return nothing
    throw(
        ArgumentError(
            "$what needs the engine fork at $(_RECOIL_ENGINE_TAG) or later, and the engine tree " *
            "$src_dir is older: its recoil routine ($routine) prints no `GW remnant:` line. " *
            "install.ref names what a new clone checks out; an existing tree is built as it " *
            "stands. Check out $(_RECOIL_ENGINE_TAG) there and rebuild (install.reinstall = " *
            "true does both), or run without a recoil (gw_recoil = \"off\", kicktype = -2)",
        ),
    )
end

"""The refusal or the warning of [`_check_recoil_engine`](@ref) for the setting `what` (in words) on the engine reference `ref`."""
function _check_recoil_tag(ref::AbstractString, what::AbstractString)
    n = _fork_tag_number(ref)
    if n === nothing
        @warn "$what: install.ref = \"$ref\" is no tag of the engine fork (v2026.07.N), so it " *
              "cannot be told whether its recoil routine is the one of $(_RECOIL_ENGINE_TAG); " *
              "the routine of the earlier tags is not to be used"
    elseif n < something(_fork_tag_number(_RECOIL_ENGINE_TAG))
        throw(
            ArgumentError(
                "$what needs the engine fork at $(_RECOIL_ENGINE_TAG) or later; install.ref is " *
                "\"$ref\". The recoil routine of the earlier tags exchanged the spins of unequal " *
                "masses, reset a spin of zero to 0.5, drew angles from a generator that a restart " *
                "does not restore, and left the remnant with the summed mass. Set install.ref and " *
                "rebuild the engine, or run without a recoil (gw_recoil = \"off\", kicktype = -2)",
            ),
        )
    end
    return nothing
end

"""
    _input_sizes(inp_path) -> Union{Nothing,@NamedTuple{n::Int,nnbopt::Int,nbin0::Int}}

Particle number `N`, neighbour number `NNBOPT` and primordial-binary number
`NBIN0` of an engine input file ([`_input_entry`](@ref)); `NBIN0` is 0 when the
file does not set it. `nothing` when `N` or `NNBOPT` is not found or is no integer.
Comments are not read: the headers of the shipped inputs describe the run in words
such as `N = 100 000`.
"""
function _input_sizes(
    inp_path::AbstractString,
)::Union{Nothing,@NamedTuple{n::Int,nnbopt::Int,nbin0::Int}}
    text = read(inp_path, String)
    size_of(name) = tryparse(Int, something(_input_entry(text, inp_path, name), ""))
    n, nnbopt = size_of("N"), size_of("NNBOPT")
    (n === nothing || nnbopt === nothing) && return nothing
    return (n = n, nnbopt = nnbopt, nbin0 = something(size_of("NBIN0"), 0))
end

"""
    _check_engine_limits(inp_path, limits)

Refuse an input the engine build cannot hold, with the three conditions the
engine tests at start-up (`data.F`, `input.F`, `verify.f`): `N + NBIN0 <
NMAX − 2`, `NBIN0 < KMAX − 2` and `NNBOPT ≤ min(N/2, LMAX − 50)`. Throws an
`ArgumentError` naming the quantity, the limit and the remedy; returns
`nothing` when the input fits, or when `limits` is `nothing` or the sizes
cannot be read from the input.
"""
function _check_engine_limits(inp_path::AbstractString, limits::Union{Nothing,NamedTuple})
    limits === nothing && return nothing
    sizes = _input_sizes(inp_path)
    sizes === nothing && return nothing
    name = basename(inp_path)
    rebuild = "configure a larger --with-par preset in build.configure_flags and rebuild the engine"
    if sizes.n + sizes.nbin0 ≥ limits.nmax - 2
        throw(
            ArgumentError(
                "N + NBIN0 = $(sizes.n + sizes.nbin0) of $name does not fit the engine build: " *
                "NMAX = $(limits.nmax), and the engine requires N + NBIN0 < NMAX − 2; $rebuild",
            ),
        )
    end
    if sizes.nbin0 ≥ limits.kmax - 2
        throw(
            ArgumentError(
                "NBIN0 = $(sizes.nbin0) of $name does not fit the engine build: " *
                "KMAX = $(limits.kmax), and the engine requires NBIN0 < KMAX − 2; $rebuild",
            ),
        )
    end
    nnbmax = min(sizes.n ÷ 2, limits.lmax - 50)
    if sizes.nnbopt > nnbmax
        throw(
            ArgumentError(
                "NNBOPT = $(sizes.nnbopt) of $name exceeds the engine's limit min(N/2, LMAX − 50) = " *
                "$nnbmax (N = $(sizes.n), LMAX = $(limits.lmax)); lower NNBOPT (merger.nbody6.nnbopt for a generated input)",
            ),
        )
    end
    return nothing
end

"""
    _adjust_advanced(stdout_path; offset = 0) -> Bool

Whether the captured stdout carries an `ADJUST:` line with `TIME > 0`, the
sign that the integration has advanced past initialisation. Only the lines
from byte `offset` on are read; `false` when the file is shorter.
"""
function _adjust_advanced(stdout_path::AbstractString; offset::Integer = 0)::Bool
    isfile(stdout_path) || return false
    filesize(stdout_path) < offset && return false
    return open(stdout_path) do io
        seek(io, offset)
        for line in eachline(io)
            m = match(r"^\s*ADJUST:\s+TIME\s+([0-9.E+-]+)", line)
            m === nothing && continue
            t = tryparse(Float64, something(m.captures[1]))
            t !== nothing && t > 0 && return true
        end
        return false
    end
end

"""Seconds a terminated engine gets to exit after SIGTERM before SIGKILL."""
const _KILL_GRACE_SECONDS = 15.0

"""Seconds [`_terminate`](@ref) waits, after the SIGKILL, for the process to be collected."""
const _REAP_WAIT_SECONDS = 5.0

"""
    _terminate(process; grace = _KILL_GRACE_SECONDS)

Send SIGTERM to `process`, wait up to `grace` seconds for it to exit, and
send SIGKILL to its process group if it is still running. `process` is the
launch script, which turns the SIGTERM into a stop request for the engine
([`_write_launch_script`](@ref)); an engine that stops within the
grace leaves a dump, one that does not is killed with the script, and
its collection is waited for ([`_REAP_WAIT_SECONDS`](@ref)) so that the
caller reads its exit status and finds it gone.
"""
function _terminate(process::Base.Process; grace::Real = _KILL_GRACE_SECONDS)
    kill(process)
    deadline = time() + grace
    while process_running(process) && time() < deadline
        sleep(0.2)
    end
    if process_running(process)
        # The signal goes before the report: a report may fail (closed console
        # pipe) and the kill must not depend on it.
        _kill_group(getpid(process), Base.SIGKILL)
        # The kill is certain; the callers read the exit status and test for a running
        # process next, so the collection of the process is waited for, with a bound.
        collected = time() + _REAP_WAIT_SECONDS
        while process_running(process) && time() < collected
            sleep(0.05)
        end
        @warn "Engine still running $(grace) s after the stop request (SIGTERM); SIGKILL sent " *
              "to its process group"
    end
    return nothing
end

"""
    _forwarding_interrupts(body, target) -> Task

`@async body()`, except that an `InterruptException` raised inside the task
is re-thrown in `target` (the task waiting on the engine) instead of ending
the helper. SIGINT is delivered to whichever task the main thread is running
at that moment (under a long `wait`, usually one of the helper tasks
polling the engine), while the engine's termination lives in the
waiting task's handler; without the hand-over the helper died and the
engine ran on. `target === nothing` keeps the plain behaviour.
"""
function _forwarding_interrupts(body::Function, target::Union{Nothing,Task})
    return @async begin
        try
            body()
        catch e
            (e isa InterruptException && target !== nothing && !istaskdone(target)) || rethrow()
            schedule(target, e; error = true)
        end
        nothing
    end
end

"""
    _start_startup_watchdog(stdout_path, process, timeout; interrupt_to = nothing,
                            offset = 0) -> (; stop, fired, task)

Asynchronous watchdog: unless the stdout from byte `offset` on (the
segment's own part of an appended capture) shows an adjustment beyond t = 0
within `timeout` seconds, the process is terminated (SIGTERM, then SIGKILL
after `_KILL_GRACE_SECONDS`) and `fired` is set. The kill precedes the log
record of it: on 2026-09-25 an orphaned pipeline's watchdog fired, its
warning failed on the closed console pipe, and the engine it had not yet
signalled ran for thirteen hours. Setting `stop` ends the watchdog quietly;
an `InterruptException` landing in the task goes to `interrupt_to`
([`_forwarding_interrupts`](@ref)).
"""
function _start_startup_watchdog(
    stdout_path::AbstractString,
    process::Base.Process,
    timeout::Real;
    interrupt_to::Union{Nothing,Task} = nothing,
    offset::Integer = 0,
)
    stop = Ref(false)
    fired = Ref(false)
    task = errormonitor(
        _forwarding_interrupts(interrupt_to) do
            deadline = time() + timeout
            while !stop[] && process_running(process)
                _adjust_advanced(stdout_path; offset = offset) && return nothing
                if time() > deadline
                    fired[] = true
                    _terminate(process)
                    @warn "Start-up watchdog: no adjustment beyond t = 0 after $(timeout) s; the engine was terminated"
                    return nothing
                end
                sleep(min(2.0, timeout))
            end
        end,
    )
    return (stop = stop, fired = fired, task = task)
end

"""
    _start_stall_watchdog(out_dir, stdout_path, process, timeout; interrupt_to = nothing,
                          offset = 0) -> (; stop, requested, fired, task)

Asynchronous stall watchdog. Armed once the stdout from byte `offset` on
shows an adjustment beyond t = 0; from then on progress is a growth of the
stdout capture or a new latest restart dump in `out_dir`. After `timeout`
seconds without progress the engine is asked to stop
([`_request_stop`](@ref)) and `requested` is set; an engine still running
`timeout` seconds after the request is terminated (SIGTERM, then SIGKILL
after `_KILL_GRACE_SECONDS`) and `fired` is set. Each signal precedes its
log record, as in [`_start_startup_watchdog`](@ref). The case it guards: an
engine whose block time stalls on a collapsed step keeps running without
output until its wall budget is spent. Setting `stop` ends the watchdog
quietly; an `InterruptException` landing in the task goes to `interrupt_to`
([`_forwarding_interrupts`](@ref)).
"""
function _start_stall_watchdog(
    out_dir::AbstractString,
    stdout_path::AbstractString,
    process::Base.Process,
    timeout::Real;
    interrupt_to::Union{Nothing,Task} = nothing,
    offset::Integer = 0,
)
    stop = Ref(false)
    requested = Ref(false)
    fired = Ref(false)
    task = errormonitor(
        _forwarding_interrupts(interrupt_to) do
            armed = false
            marker = (-1, "")
            last_progress = time()
            requested_at = 0.0
            while !stop[] && process_running(process)
                if requested[]
                    if time() - requested_at > timeout
                        fired[] = true
                        _terminate(process)
                        @warn "Stall watchdog: the engine had not stopped $(timeout) s after the " *
                              "request; terminated"
                        return nothing
                    end
                elseif !armed
                    armed = _adjust_advanced(stdout_path; offset = offset)
                    last_progress = time()
                else
                    now_marker = (
                        isfile(stdout_path) ? Int(filesize(stdout_path)) : 0,
                        something(_latest_dump(out_dir), ""),
                    )
                    if now_marker != marker
                        marker = now_marker
                        last_progress = time()
                    elseif time() - last_progress > timeout
                        _request_stop(out_dir)
                        requested[] = true
                        requested_at = time()
                        @warn "Stall watchdog: neither the stdout capture nor the restart dumps " *
                              "advanced for $(timeout) s; stop requested"
                    end
                end
                sleep(min(2.0, timeout))
            end
        end,
    )
    return (stop = stop, requested = requested, fired = fired, task = task)
end

"""Name of the file whose presence in the engine's working directory makes it save its state and exit (`intgrt.F`)."""
const _STOP_FILE = "STOP"

"""
    _request_stop(out_dir) -> String

Ask the engine running in `out_dir` to stop: create the `STOP` file it polls
for. Synchronous, so it can be called from a process-exit hook. Returns the
path.
"""
_request_stop(out_dir::AbstractString)::String = touch(joinpath(out_dir, _STOP_FILE))

"""
    _start_stop_timer(out_dir, process, budget, margin; interrupt_to = nothing)
        -> (; stop, requested, fired, task)

Asynchronous wall-budget timer, counted from the call: `budget − margin`
seconds on, the engine running in `out_dir` is asked to stop
([`_request_stop`](@ref)) and `requested` is set; an engine still running
`budget` seconds on is terminated (SIGTERM, then SIGKILL after
`_KILL_GRACE_SECONDS`) and `fired` is set. Each signal precedes its log
record, as in [`_start_startup_watchdog`](@ref). Setting `stop` ends the
timer quietly; an `InterruptException` landing in the task goes to
`interrupt_to` ([`_forwarding_interrupts`](@ref)).
"""
function _start_stop_timer(
    out_dir::AbstractString,
    process::Base.Process,
    budget::Real,
    margin::Real;
    interrupt_to::Union{Nothing,Task} = nothing,
)
    t0 = time()
    stop = Ref(false)
    requested = Ref(false)
    fired = Ref(false)
    task = errormonitor(
        _forwarding_interrupts(interrupt_to) do
            while !stop[] && process_running(process)
                if !requested[] && time() - t0 ≥ budget - margin
                    _request_stop(out_dir)
                    requested[] = true
                    @info "Wall budget: stop requested after $(round(time() - t0; digits = 1)) s " *
                          "(budget $(budget) s, margin $(margin) s)"
                end
                if time() - t0 ≥ budget
                    fired[] = true
                    _terminate(process)
                    @warn "Wall budget of $(budget) s reached with the engine still running; " *
                          "its termination was requested (SIGTERM, a stop request; SIGKILL of " *
                          "its process group after $(_KILL_GRACE_SECONDS) s)"
                    return nothing
                end
                sleep(0.2)
            end
        end,
    )
    return (stop = stop, requested = requested, fired = fired, task = task)
end

"""
    _prune_dumps(out_dir, keep; protect = String[]) -> @NamedTuple{removed::Int,bytes::Int}

Delete all but the newest `keep` periodic restart dumps (`comm.2_<t>`, regular
files) in `out_dir`, ordered by the time in the name ([`_dump_time`](@ref)),
not lexicographically. Names in `protect` are never deleted, nor are the
`comm.1_<t>` dumps or any other file. Returns the number of files removed
and their total size in bytes; `(removed = 0, bytes = 0)` without touching
anything for `keep ≤ 0` or a missing directory.
"""
function _prune_dumps(
    out_dir::AbstractString,
    keep::Integer;
    protect::AbstractVector{<:AbstractString} = String[],
)::@NamedTuple{removed::Int, bytes::Int}
    (keep ≤ 0 || !isdir(out_dir)) && return (removed = 0, bytes = 0)
    candidates = Tuple{Float64,String}[]
    for f in readdir(out_dir)
        startswith(f, "comm.2_") || continue
        t = _dump_time(f)
        isnan(t) && continue
        isfile(joinpath(out_dir, f)) && push!(candidates, (t, f))
    end
    # Newest first; equal times by name.
    sort!(candidates; rev = true)
    removed = 0
    bytes = 0
    for (_, f) in Iterators.drop(candidates, keep)
        f in protect && continue
        path = joinpath(out_dir, f)
        isfile(path) || continue
        nbytes = filesize(path)
        rm(path)
        removed += 1
        bytes += nbytes
    end
    return (removed = removed, bytes = bytes)
end

"""
    _start_dump_pruner(out_dir, process, keep; protect = String[], interval = 10.0,
                       interrupt_to = nothing) -> (; stop, removed, bytes, task)

Asynchronous retention of the periodic restart dumps in `out_dir`: every
`interval` seconds while `process` runs, all but the newest `keep` are
deleted ([`_prune_dumps`](@ref), names in `protect` excepted); one more
pass follows the end of the loop, for the dumps written since the last.
`removed` and `bytes` count the files deleted and their size. Setting
`stop` ends the pruner within half a second; an `InterruptException`
landing in the task goes to `interrupt_to` ([`_forwarding_interrupts`](@ref)).
"""
function _start_dump_pruner(
    out_dir::AbstractString,
    process::Base.Process,
    keep::Integer;
    protect::AbstractVector{<:AbstractString} = String[],
    interval::Real = 10.0,
    interrupt_to::Union{Nothing,Task} = nothing,
)
    stop = Ref(false)
    removed = Ref(0)
    bytes = Ref(0)
    task = errormonitor(_forwarding_interrupts(interrupt_to) do
        while !stop[] && process_running(process)
            r = _prune_dumps(out_dir, keep; protect = protect)
            removed[] += r.removed
            bytes[] += r.bytes
            t_next = time() + interval
            while !stop[] && process_running(process) && time() < t_next
                sleep(min(0.5, interval))
            end
        end
        r = _prune_dumps(out_dir, keep; protect = protect)
        removed[] += r.removed
        bytes[] += r.bytes
        return nothing
    end)
    return (stop = stop, removed = removed, bytes = bytes, task = task)
end

"""
    _run_completed(stdout_path; offset = 0) -> Bool

Whether the captured stdout carries the engine's `END RUN` line
(`adjust.F`, printed when the termination criterion is met; [`_END_RUN`](@ref)).
Only the last 64 KiB are scanned, so the check stays cheap on long runs. Nothing
before byte `offset` is read, so a restart does not see the `END RUN` of an
earlier segment.
"""
function _run_completed(stdout_path::AbstractString; offset::Integer = 0)::Bool
    return occursin(_END_RUN, _stdout_tail(stdout_path; offset = offset))
end

"""
The engine's `END RUN` line (`adjust.F`, FORMAT 65), not `END RUN DEFERRED`
(FORMAT 64): with a triple, quad or chain subsystem active the engine defers the end
and integrates on until the subsystems have terminated.
"""
const _END_RUN = r"END RUN(?! DEFERRED)"

"""
    _stdout_tail(stdout_path; offset = 0, window = 65536) -> String

Text of the stdout capture from byte `max(offset, filesize - window)` to the
end; `""` when the file is absent or `offset` is not below its size. The
lower bound keeps every check of a segment off what earlier segments of an
appended capture wrote.
"""
function _stdout_tail(
    stdout_path::AbstractString;
    offset::Integer = 0,
    window::Integer = 65536,
)::String
    isfile(stdout_path) || return ""
    size = filesize(stdout_path)
    offset ≥ size && return ""
    return open(stdout_path) do io
        seek(io, max(offset, size - window, 0))
        read(io, String)
    end
end

"""Element type of [`_dump_markers`](@ref)."""
const _DumpMarker = @NamedTuple{file::String, time_nb::Float64, line_end::Int}

"""
    _dump_markers(stdout_path; offset = 0) -> Vector{@NamedTuple{file, time_nb, line_end}}

One entry per restart dump the engine reports from byte `offset` on, in file
order: the dump's file name (`comm.1_<t>` / `comm.2_<t>`), its exact time
`TTOT` from the ` MYDUMP` line (the file name carries a rounded one), and the
byte position just after that line. The ` W MYDUMP` and ` R MYDUMP` lines do
not match. The whole file from `offset` on is read, not a tail window. Empty
when the file is absent.
"""
function _dump_markers(stdout_path::AbstractString; offset::Integer = 0)::Vector{_DumpMarker}
    markers = _DumpMarker[]
    isfile(stdout_path) || return markers
    filesize(stdout_path) ≤ offset && return markers
    open(stdout_path) do io
        seek(io, offset)
        while !eof(io)
            line = readline(io)
            m = match(r"^\s*MYDUMP\s+(\S+)\s+\S+\s+\d+\s+(comm\.[12]_\S+)\s*$", line)
            m === nothing && continue
            t = tryparse(Float64, something(m.captures[1]))
            t === nothing && continue
            push!(
                markers,
                (
                    file = String(something(m.captures[2])),
                    time_nb = t,
                    line_end = Int(position(io)),
                ),
            )
        end
    end
    return markers
end

"""
    _last_adjust_time(stdout_path; offset = 0) -> Float64

`TIME` of the last `ADJUST:` line from byte `offset` on, in N-body units;
`NaN` when there is none.
"""
function _last_adjust_time(stdout_path::AbstractString; offset::Integer = 0)::Float64
    isfile(stdout_path) || return NaN
    filesize(stdout_path) < offset && return NaN
    return open(stdout_path) do io
        seek(io, offset)
        t_last = NaN
        for line in eachline(io)
            m = match(r"^\s*ADJUST:\s+TIME\s+([0-9.E+-]+)", line)
            m === nothing && continue
            t = tryparse(Float64, something(m.captures[1]))
            t === nothing || (t_last = t)
        end
        return t_last
    end
end

"""
    _segment_status(stdout_path; offset = 0, exit_status = nothing, watchdog = false,
                    stalled = false) -> String

Status of a finished segment from the stdout it wrote (from byte `offset`
on), its exit status ([`_exit_status`](@ref)), whether the start-up
watchdog fired and whether the stall watchdog stopped it. A segment record
carries one of nine values:

  - `running`: the engine has been launched and has not exited;
  - `completed`: `END RUN` printed, at the run's end time;
  - `span_end`: `END RUN` printed by a restart for a span that ends before the
    run's end time; the run can be resumed ([`_span_status`](@ref));
  - `halted`: the engine's energy check stopped the run;
  - `stopped`: the engine ended at a stop request and can be resumed;
  - `watchdog`: terminated by the start-up watchdog;
  - `stalled`: stopped by the stall watchdog (no progress after start-up);
  - `killed`: ended by a signal, or its end was not witnessed;
  - `failed`: exited by itself without any of the above (runtime error).

This function returns one of `watchdog`, `completed`, `stalled`, `halted`,
`stopped`, `killed`, `failed`, the first that matches; whoever records the
status passes a `completed` through [`_span_status`](@ref).
"""
function _segment_status(
    stdout_path::AbstractString;
    offset::Integer = 0,
    exit_status::Union{Nothing,Integer} = nothing,
    watchdog::Bool = false,
    stalled::Bool = false,
)::String
    watchdog && return "watchdog"
    tail = _stdout_tail(stdout_path; offset = offset)
    occursin(_END_RUN, tail) && return "completed"
    stalled && return "stalled"
    occursin("CALCULATIONS HALTED", tail) && return "halted"
    if occursin("TERMINATION BY MANUAL INTERVENTION", tail) || occursin("COMMON SAVED AT", tail)
        return "stopped"
    end
    (exit_status === nothing || exit_status < 0) && return "killed"
    return "failed"
end

"""
    _stop_dump(stdout_path; offset = 0) -> String

File name of the `comm.1_<t>` dump the engine wrote as it stopped, from byte
`offset` on: the last such dump line after the last
`TERMINATION BY MANUAL INTERVENTION` line (a stop request), or the one a
`COMMON SAVED AT` line follows (the engine's run-time limit, where it prints no
stop line; `intgrt.F`). `""` when there is neither (some inputs stop without
writing a dump).
"""
function _stop_dump(stdout_path::AbstractString; offset::Integer = 0)::String
    isfile(stdout_path) || return ""
    filesize(stdout_path) ≤ offset && return ""
    return open(stdout_path) do io
        seek(io, offset)
        stopped = false
        name = ""
        latest = ""                # the last dump line, when it names a comm.1
        for line in eachline(io)
            if occursin("TERMINATION BY MANUAL INTERVENTION", line)
                stopped = true
                name = ""
                latest = ""
            elseif occursin("COMMON SAVED AT", line)
                isempty(latest) || (name = latest)
            else
                m = match(r"^\s*MYDUMP\s+(\S+)\s+\S+\s+\d+\s+(comm\.[12]_\S+)\s*$", line)
                m === nothing && continue
                tryparse(Float64, something(m.captures[1])) === nothing && continue
                c = something(m.captures[2])
                latest = startswith(c, "comm.1_") ? String(c) : ""
                (stopped && !isempty(latest)) && (name = latest)
            end
        end
        return name
    end
end

"""
    _annotate_segment(run_dir, index, fields) -> Bool

Merge `fields` into the record of segment `index` of `run_dir/RUN_INFO.toml`
while the segment runs, leaving its status alone, so a fact established at
start-up (the echo check of the stellar-evolution options) is on record
whichever path closes the segment. Returns whether the record was found.
"""
function _annotate_segment(run_dir::AbstractString, index::Integer, fields::AbstractDict)::Bool
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return false
    d = TOML.parsefile(info_path)
    segments = get(d, "segments", Any[])
    k = findfirst(s -> s isa AbstractDict && get(s, "index", nothing) == index, segments)
    k === nothing && return false
    for (key, value) in fields
        segments[k][String(key)] = value
    end
    _atomic_write_toml(info_path, d)
    return true
end

"""
    _open_segment(run_dir, run_id, segment; input_file = "")

Append the record of a segment that is starting to the `segments` list of
`run_dir/RUN_INFO.toml` (created when absent) and set `run.id`,
`run.segments` and `run.status = "running"`; `run.input_file` is set only
when not yet recorded, so a restart keeps the original input. Every other
key of the file is kept. Written before the engine's exit so that a run
whose pipeline dies leaves a record of the segment.
"""
function _open_segment(
    run_dir::AbstractString,
    run_id::AbstractString,
    segment::AbstractDict;
    input_file::AbstractString = "",
)
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    d = isfile(info_path) ? TOML.parsefile(info_path) : Dict{String,Any}()
    segments = Vector{Any}(get(d, "segments", Any[]))
    push!(segments, Dict{String,Any}(segment))
    d["segments"] = segments
    run_table = get!(d, "run", Dict{String,Any}())
    run_table["id"] = String(run_id)
    run_table["segments"] = length(segments)
    run_table["status"] = "running"
    if isempty(get(run_table, "input_file", "")) && !isempty(input_file)
        run_table["input_file"] = String(input_file)
    end
    _atomic_write_toml(info_path, d)
    return nothing
end

"""
    _close_segment(run_dir, index; status, exit_status = nothing, elapsed = nothing,
                   t_end = nothing, fields = Dict{String,Any}()) -> Bool

Close the open record of segment `index` in `run_dir/RUN_INFO.toml`: set its
`status` and `completed`, and `exit_status`, `elapsed_seconds` and `t_end`
when given, then the entries of `fields`; set `run.status`. No other key is
touched. Returns `false` without writing when the file or the entry is
missing. Uses only TOML parsing and file writes, since it also runs from a
process-exit hook.
"""
function _close_segment(
    run_dir::AbstractString,
    index::Integer;
    status::AbstractString,
    exit_status::Union{Nothing,Integer} = nothing,
    elapsed::Union{Nothing,Real} = nothing,
    t_end::Union{Nothing,Real} = nothing,
    fields::AbstractDict = Dict{String,Any}(),
)::Bool
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return false
    d = TOML.parsefile(info_path)
    segments = get(d, "segments", Any[])
    k = findfirst(s -> s isa AbstractDict && get(s, "index", nothing) == index, segments)
    k === nothing && return false
    entry = segments[k]
    entry["status"] = String(status)
    entry["completed"] = status == "completed"
    exit_status === nothing || (entry["exit_status"] = Int(exit_status))
    elapsed === nothing || (entry["elapsed_seconds"] = round(Float64(elapsed); digits = 1))
    t_end === nothing || (entry["t_end"] = Float64(t_end))
    for (key, value) in fields
        entry[String(key)] = value
    end
    run_table = get!(d, "run", Dict{String,Any}())
    run_table["status"] = String(status)
    _atomic_write_toml(info_path, d)
    return true
end

"""
An engine process of this session, as the exit hook needs it: where it runs,
which segment record is open for it, and how long it may take to stop.
"""
struct _ActiveEngine
    pid::Int32
    run_dir::String
    out_dir::String
    stdout_path::String
    stdout_offset::Int
    segment::Int
    t_launch::Float64
    stop_margin::Float64
end

"""
Engines launched by this process and not yet reaped. The vector is replaced,
never mutated: the exit hook may interrupt any task, and must not find a
half-updated container.
"""
const _ACTIVE_ENGINES = Ref{Vector{_ActiveEngine}}(_ActiveEngine[])

"""Add an engine to [`_ACTIVE_ENGINES`](@ref) (by replacing the vector)."""
_register_engine(e::_ActiveEngine) = (_ACTIVE_ENGINES[] = vcat(_ACTIVE_ENGINES[], [e]); nothing)

"""Remove the engine `pid` from [`_ACTIVE_ENGINES`](@ref) (by replacing the vector)."""
_deregister_engine(pid::Integer) =
    (_ACTIVE_ENGINES[] = filter(e -> e.pid != pid, _ACTIVE_ENGINES[]); nothing)

"""
    _child_state(pid) -> Tuple{Bool,Union{Nothing,Int}}

State of the child process `pid` by a non-blocking `waitpid`: `(true,
nothing)` while it runs; `(false, code)` once it has exited, with `code` its
exit code or the negated number of the signal that ended it; `(false,
nothing)` when `pid` is not (or no longer) a child of this process. A call
that finds the child exited reaps it. For the exit hook only
([`_stop_engines_at_exit`](@ref)); elsewhere the event loop reaps children.
"""
function _child_state(pid::Integer)::Tuple{Bool,Union{Nothing,Int}}
    status = Ref{Cint}(0)
    r = ccall(:waitpid, Cint, (Cint, Ptr{Cint}, Cint), pid, status, 1)   # 1 = WNOHANG
    r == 0 && return (true, nothing)
    if r == pid
        sig = status[] & 0x7f
        code = sig == 0 ? Int((status[] >> 8) & 0xff) : -Int(sig)
        return (false, code)
    end
    return (false, nothing)
end

"""
    _stop_engines_at_exit()

Process-exit hook: ask every engine of [`_ACTIVE_ENGINES`](@ref) still
running to stop ([`_request_stop`](@ref)), wait up to the largest
`stop_margin` for them to exit, terminate the rest (SIGTERM to the launch
script, SIGKILL to its process group after `_KILL_GRACE_SECONDS`), and
close their segment records with the status the stdout shows and
`stop_requested = "signal"`. A batch scheduler ends a job with SIGTERM; the
engine runs in its own session, so without the hook it would outlive the
driver. Julia runs the hook outside the event loop: only synchronous
operations are used (file writes, `waitpid` and `kill` by `ccall`,
`Libc.systemsleep`), no `sleep`, `wait`, `run`, tasks or logging macros.
"""
function _stop_engines_at_exit()
    engines = _ACTIVE_ENGINES[]
    isempty(engines) && return nothing
    t0 = time()
    alive = Dict{Int32,Bool}()
    codes = Dict{Int32,Union{Nothing,Int}}()
    for e in engines
        running, code = _child_state(e.pid)
        alive[e.pid] = running
        codes[e.pid] = code
        running && _request_stop(e.out_dir)
    end
    # Poll the engines still marked alive until none is or `deadline` passes.
    function poll(deadline::Float64)
        while any(e -> alive[e.pid], engines) && time() ≤ deadline
            Libc.systemsleep(0.2)
            for e in engines
                alive[e.pid] || continue
                running, code = _child_state(e.pid)
                running && continue
                alive[e.pid] = false
                codes[e.pid] = code
            end
        end
        return nothing
    end
    poll(t0 + maximum(e.stop_margin for e in engines))
    if any(e -> alive[e.pid], engines)
        for e in engines
            alive[e.pid] && ccall(:kill, Cint, (Cint, Cint), e.pid, 15)
        end
        poll(time() + _KILL_GRACE_SECONDS)
        for e in engines
            alive[e.pid] && _kill_group(e.pid, 9)
        end
        Libc.systemsleep(0.2)
        for e in engines
            alive[e.pid] || continue
            running, code = _child_state(e.pid)
            running && continue
            alive[e.pid] = false
            codes[e.pid] = code
        end
    end
    for e in engines
        # One record that cannot be closed must not keep the others open.
        try
            status =
                _segment_status(e.stdout_path; offset = e.stdout_offset, exit_status = codes[e.pid])
            stop_dump = _stop_dump(e.stdout_path; offset = e.stdout_offset)
            t_recorded = _recorded_end_time(
                e.stdout_path;
                offset = e.stdout_offset,
                stopped = status == "stopped" && !isempty(stop_dump),
            )
            t_end = isnan(t_recorded) ? nothing : t_recorded
            status = _span_status(
                status,
                e.run_dir,
                e.segment,
                e.stdout_path;
                offset = e.stdout_offset,
                out_dir = e.out_dir,
            )
            _close_segment(
                e.run_dir,
                e.segment;
                status = status,
                exit_status = codes[e.pid],
                elapsed = time() - e.t_launch,
                t_end = t_end,
                fields = Dict{String,Any}("stop_requested" => "signal", "stop_dump" => stop_dump),
            )
        catch err
            err isa Union{SystemError,Base.IOError,TOML.ParserError,ArgumentError} || rethrow()
        end
    end
    _ACTIVE_ENGINES[] = _ActiveEngine[]
    return nothing
end

"""
    _latest_mtime(dir) -> Float64

Most recent modification time (Unix seconds) of the files directly in
`dir`; `0.0` for an absent or empty directory.
"""
function _latest_mtime(dir::AbstractString)::Float64
    isdir(dir) || return 0.0
    latest = 0.0
    for f in readdir(dir; join = true)
        isfile(f) && (latest = max(latest, mtime(f)))
    end
    return latest
end

"""
    _start_completion_monitor(stdout_path, process, grace; interrupt_to = nothing,
                              offset = 0) -> (; stop, fired, task)

Asynchronous monitor: once the stdout from byte `offset` on (the segment's
own part of an appended capture) shows `END RUN`, the process is
terminated (SIGTERM, then SIGKILL after `_KILL_GRACE_SECONDS`) and `fired`
is set as soon as no file in the output
directory (the one holding `stdout_path`) has been modified for `grace`
seconds while the process is still alive. The engine writes its final
COMMON dump after `END RUN` when `KZ(1) > 0`; that write keeps a file
changing and therefore keeps the engine alive, whatever its duration. What
the monitor ends is an engine that has finished writing and does not exit,
as observed in tidal-field runs, which otherwise blocks the pipeline until
an external timeout. Setting `stop` ends the monitor quietly; an
`InterruptException` landing in the task goes to `interrupt_to`
([`_forwarding_interrupts`](@ref)). The kill precedes its log record, as in
[`_start_startup_watchdog`](@ref).
"""
function _start_completion_monitor(
    stdout_path::AbstractString,
    process::Base.Process,
    grace::Real;
    interrupt_to::Union{Nothing,Task} = nothing,
    offset::Integer = 0,
)
    out_dir = dirname(abspath(stdout_path))
    stop = Ref(false)
    fired = Ref(false)
    task = errormonitor(
        _forwarding_interrupts(interrupt_to) do
            completed = false
            while !stop[] && process_running(process)
                completed || (completed = _run_completed(stdout_path; offset = offset))
                if completed && time() - _latest_mtime(out_dir) ≥ grace
                    fired[] = true
                    _terminate(process)
                    @warn "Completion monitor: END RUN printed and the output directory idle for $(grace) s, " *
                          "but the engine had not exited; it was terminated"
                    return nothing
                end
                sleep(min(5.0, max(grace, 1.0)))
            end
        end,
    )
    return (stop = stop, fired = fired, task = task)
end

"""
Poll the stdout file while the simulation runs and print ADJUST summaries
with wall-clock elapsed time and a heartbeat spinner.

The spinner updates every 2 seconds on the same line, showing the user that
the process is alive even during quiet periods. When a diagnostics line
(ADJUST or TIME[NB]) is detected, it prints as a full log line and resets
the spinner.
"""
function _monitor_stdout_file(
    path::String,
    process::Base.Process,
    t_start::Float64 = time();
    live::Bool = false,
    live_interval::Real = 30.0,
)
    last_pos = 0
    spin_idx = 1
    last_event_t = t_start   # wall-clock of last printed diagnostics line
    last_live = t_start      # wall-clock of the last sparkline panel

    while process_running(process)
        new_output = false

        if isfile(path)
            sz = filesize(path)
            if sz > last_pos
                open(path, "r") do io
                    seek(io, last_pos)
                    while !eof(io)
                        line = readline(io; keep = false)
                        if _print_monitor_line(line, t_start)
                            new_output = true
                            last_event_t = time()
                        end
                    end
                    last_pos = position(io)
                end
            end
        end

        # Opt-in in-terminal sparklines of the diagnostics so far: printed
        # as a block below the log lines; the spinner resumes underneath.
        if live && time() - last_live ≥ live_interval
            panel = _live_diagnostics_panel(path)
            if panel !== nothing
                print(stderr, "\r\e[K")
                println(stderr, panel)
            end
            last_live = time()
        end

        # Heartbeat spinner (overwritten in-place) when no new diagnostics
        if !new_output
            elapsed = time() - t_start
            idle = time() - last_event_t
            spin_ch = _SPINNER[mod1(spin_idx, length(_SPINNER))]
            spin_idx += 1
            # \r overwrites the line; \e[K clears to end of line
            print(stderr, "\r\e[K  $spin_ch  Running... $(_format_elapsed(elapsed))")
        end

        sleep(2.0)
    end

    # Clear spinner line
    print(stderr, "\r\e[K")

    # Final flush — read any remaining output
    if isfile(path)
        open(path, "r") do io
            seek(io, last_pos)
            while !eof(io)
                line = readline(io; keep = false)
                _print_monitor_line(line, t_start)
            end
        end
    end
end

"""
    _live_diagnostics_panel(stdout_path; width = 60, height = 6) -> Union{Nothing,String}

In-terminal sparklines of the run so far, from the ADJUST records of the
stdout capture: the virial ratio `Q = T/|W|` and `log10 |ΔE/E|` against
time (Myr when the scaling is known, N-body units otherwise), drawn with
UnicodePlots at `width × height` characters each and returned as one
string. `nothing` with fewer than two adjustments, or when the file cannot
be parsed yet (a line may be half written).
"""
function _live_diagnostics_panel(
    stdout_path::AbstractString;
    width::Int = 60,
    height::Int = 6,
)::Union{Nothing,String}
    isfile(stdout_path) || return nothing
    diag = try
        read_diagnostics(stdout_path)
    catch e
        e isa Union{ArgumentError,ErrorException,Base.IOError,BoundsError} || rethrow()
        return nothing
    end
    adj = diag.adjust
    length(adj) ≥ 2 || return nothing
    physical = any(r -> r.time_myr > 0, adj)
    t = physical ? [r.time_myr for r in adj] : [r.time_nb for r in adj]
    xlabel = physical ? "t [Myr]" : "t [NB]"
    q = [r.qvir for r in adj]
    plots = String[]
    push!(
        plots,
        sprint(
            show,
            UnicodePlots.lineplot(
                t,
                q;
                xlabel = xlabel,
                ylabel = "Q",
                width = width,
                height = height,
                name = "Q = T/|W|",
            ),
        ),
    )
    nz = [i for i in eachindex(adj) if adj[i].de_rel != 0]
    if length(nz) ≥ 2
        push!(
            plots,
            sprint(
                show,
                UnicodePlots.lineplot(
                    t[nz],
                    log10.(abs.([adj[i].de_rel for i in nz]));
                    xlabel = xlabel,
                    ylabel = "log10|dE/E|",
                    width = width,
                    height = height,
                    name = "energy error",
                ),
            ),
        )
    end
    return join(plots, "\n")
end

"""
Parse and print an ADJUST or TIME[NB] line for real-time monitoring.

ADJUST lines carry energy/virial info; TIME[NB] lines carry particle counts.
Both are printed with the wall-clock elapsed time prefix.

Returns `true` if a diagnostics line was printed, `false` otherwise.
"""
function _print_monitor_line(line::AbstractString, t_start::Float64 = time())::Bool
    stripped = lstrip(line)
    elapsed_str = _format_elapsed(time() - t_start)

    # ── ADJUST line (key-value or positional) ──
    if startswith(stripped, "ADJUST:")
        # Clear any spinner residue
        print(stderr, "\r\e[K")
        tokens = split(replace(stripped, r"^ADJUST:\s*" => ""))
        length(tokens) >= 4 || return false
        try
            if uppercase(tokens[1]) == "TIME"
                kv = Dict{String,String}()
                i = 1
                while i < length(tokens)
                    kv[uppercase(tokens[i])] = tokens[i + 1]
                    i += 2
                end
                t_nb = parse(Float64, get(kv, "TIME", "0"))
                t_myr = parse(Float64, get(kv, "T[MYR]", "0"))
                qvir = parse(Float64, get(kv, "Q", "0"))
                de = parse(Float64, get(kv, "DE", "0"))
                @info @sprintf(
                    "[%s]  t_NB=%.4f  t_Myr=%.1f  |ΔE/E|=%.2e  Q_vir=%.3f",
                    elapsed_str,
                    t_nb,
                    t_myr,
                    abs(de),
                    qvir
                )
            else
                length(tokens) >= 8 || return false
                t_nb = parse(Float64, tokens[1])
                t_myr = parse(Float64, tokens[2])
                qvir = parse(Float64, tokens[3])
                de = parse(Float64, tokens[4])
                n = parse(Int, tokens[6])
                @info @sprintf(
                    "[%s]  t_NB=%.4f  t_Myr=%.1f  N=%d  |ΔE/E|=%.2e  Q_vir=%.3f",
                    elapsed_str,
                    t_nb,
                    t_myr,
                    n,
                    abs(de),
                    qvir
                )
            end
        catch e
            # A malformed ADJUST line only costs one ticker update.
            e isa ArgumentError || e isa BoundsError || rethrow()
            @debug "Skipping unparseable ADJUST line in the live monitor" line = stripped exception =
                e
        end
        return true
    end

    # ── TIME[NB] line: particle counts ──
    if startswith(stripped, "TIME[NB]")
        print(stderr, "\r\e[K")
        m_n = match(r"\bN\s+(\d+)", stripped)
        m_np = match(r"NPAIRS\s+(\d+)", stripped)
        if !isnothing(m_n)
            n = parse(Int, something(m_n.captures[1]))
            np = isnothing(m_np) ? 0 : parse(Int, something(m_np.captures[1]))
            @info @sprintf("[%s]  N=%d  N_pairs=%d", elapsed_str, n, np)
            return true
        end
    end

    return false
end

"""
    _effective_omp_threads(sim::SimulationConfig) -> Int

OpenMP thread count the backend will run with: `sim.omp_threads` when set,
otherwise an inherited positive `OMP_NUM_THREADS`, otherwise every logical
CPU (`Sys.CPU_THREADS`, the OpenMP runtime default).
"""
function _effective_omp_threads(sim::SimulationConfig)::Int
    sim.omp_threads > 0 && return sim.omp_threads
    inherited = tryparse(Int, get(ENV, "OMP_NUM_THREADS", ""))
    return (inherited === nothing || inherited < 1) ? Sys.CPU_THREADS : inherited
end

"""
    _reported_omp_threads(stdout_path) -> Union{Nothing,Int}

OpenMP thread count the backend itself reports at start-up (`nbody6.F`
prints `RANK: <r> OpenMP Number of Threads: <n>` from the OpenMP runtime).
`nothing` when the stdout capture is absent or carries no such line.
"""
function _reported_omp_threads(stdout_path::AbstractString)::Union{Nothing,Int}
    isfile(stdout_path) || return nothing
    for line in eachline(stdout_path)
        m = match(r"OpenMP Number of Threads:\s*(\d+)", line)
        m === nothing || return parse(Int, something(m.captures[1]))
    end
    return nothing
end

"""
    _reported_gpu_devices(stderr_path) -> Vector{String}

Devices the engine's GPU library reports at initialisation
(`gpunb.velocity.cu` prints `# GPU initialization - rank: r; HOST h;
NGPU n; device: i <name>` to stderr, one line per device and rank), as
`"rank r: device i <name>"`, distinct. Empty without the file or the lines
(CPU builds print none).
"""
function _reported_gpu_devices(stderr_path::AbstractString)::Vector{String}
    isfile(stderr_path) || return String[]
    devices = String[]
    for line in eachline(stderr_path)
        m = match(r"# GPU initialization - rank:\s*(\d+);.*device:\s*(\d+)\s+(.*)$", line)
        m === nothing && continue
        entry = "rank $(m.captures[1]): device $(m.captures[2]) $(strip(something(m.captures[3])))"
        entry in devices || push!(devices, entry)
    end
    return devices
end

"""Exit status of a finished process: its exit code, or the negated signal number when it was terminated by a signal (Julia reports exit code 0 in that case)."""
_exit_status(p::Base.Process)::Int = p.termsignal != 0 ? -Int(p.termsignal) : Int(p.exitcode)

"""Number of entries in the `segments` list of an existing `RUN_INFO.toml` (0 without the file)."""
function _segment_count(info_path::AbstractString)::Int
    isfile(info_path) || return 0
    return length(get(TOML.parsefile(info_path), "segments", Any[]))
end

"""
    _write_run_summary(cfg, run_dir, run_id, stdout_path, out_dir, elapsed;
                       telemetry = nothing, input_file = "", segment = nothing)

Write the machine-readable run summary `RUN_INFO.toml` into `run_dir`:
run identity, wall-clock time, and the backend thread layout (effective
OpenMP threads, MPI ranks, the configured `gpu_list` and the devices the
engine reported); provenance (package and backend commits); the
`[build]` table copied from the binary's `BUILD_INFO.toml` when present;
the hardware fingerprint ([`_hardware_fingerprint`](@ref)); the
`[telemetry]` table from [`_finish_telemetry`](@ref) when given; the
output file inventory; and the `segments` list, one entry per launch
(initial run and restarts). On a restart the previous segments are kept,
`run.elapsed_seconds` accumulates, and the latest telemetry replaces the
table (per-segment CSVs remain). A last entry still `running` with the index
of `segment` (the record opened at launch) is replaced by `segment`, and
`run.status` takes the status of `segment`, or keeps the recorded one. The
record of `segment` carries its own `backend_commit` and the host, CPU model,
logical core count, memory and GPU (when present) of the fingerprint, so the
segments of a chain across nodes keep their provenance; the top-level tables
describe the latest segment.
"""
function _write_run_summary(
    cfg::Nbody6Config,
    run_dir::String,
    run_id::String,
    stdout_path::String,
    out_dir::String = run_dir,
    elapsed::Float64 = 0.0;
    telemetry::Union{Nothing,Dict{String,Any}} = nothing,
    input_file::AbstractString = "",
    segment::Union{Nothing,Dict{String,Any}} = nothing,
    src_dir::AbstractString = "",
    provenance::Union{Nothing,Dict{String,Any}} = nothing,
)
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    previous = isfile(info_path) ? TOML.parsefile(info_path) : Dict{String,Any}()
    segments = Vector{Any}(get(previous, "segments", Any[]))
    if segment !== nothing
        # The record opened at launch (`_open_segment`) is completed in place.
        open_entry = isempty(segments) ? nothing : last(segments)
        if open_entry isa AbstractDict &&
           get(open_entry, "status", "") == "running" &&
           haskey(segment, "index") &&
           get(open_entry, "index", nothing) == segment["index"]
            segments[end] = segment
        else
            push!(segments, segment)
        end
    end
    elapsed_total =
        elapsed + sum(
            Float64(get(s, "elapsed_seconds", 0.0)) for
            s in segments[1:(end - (segment === nothing ? 0 : 1))];
            init = 0.0,
        )
    run_table = Dict{String,Any}(
        "id" => run_id,
        "date" => Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"),
        "elapsed_seconds" => round(elapsed_total; digits = 1),
        "elapsed" => _format_elapsed(elapsed_total),
        "omp_threads" => _effective_omp_threads(cfg.simulation),
        "mpi_ranks" => cfg.simulation.mpi_ranks,
        "segments" => length(segments),
    )
    previous_run = get(previous, "run", Dict{String,Any}())
    if segment !== nothing && haskey(segment, "status")
        run_table["status"] = segment["status"]
    elseif haskey(previous_run, "status")
        run_table["status"] = previous_run["status"]
    end
    # The original input is recorded once; restarts must not replace it.
    previous_input = get(previous_run, "input_file", "")
    recorded_input = isempty(previous_input) ? String(input_file) : String(previous_input)
    isempty(recorded_input) || (run_table["input_file"] = recorded_input)
    isfile(stdout_path) && (run_table["stdout_lines"] = countlines(stdout_path))
    reported = _reported_omp_threads(stdout_path)
    reported === nothing || (run_table["omp_threads_reported"] = reported)
    isempty(cfg.simulation.gpu_list) || (run_table["gpu_list"] = copy(cfg.simulation.gpu_list))
    devices = _reported_gpu_devices(joinpath(dirname(stdout_path), "err1000"))
    isempty(devices) || (run_table["gpu_devices"] = devices)

    # Commits captured at launch when given (`_execute_simulation`); the
    # fallback reads the trees now, which is right only for a record written
    # in the same session as the launch.
    stamps =
        provenance === nothing ?
        Dict{String,Any}(
            "package_commit" => _source_stamp(_PACKAGE_ROOT),
            "backend_commit" => isempty(src_dir) ? "unknown" : _git_commit(src_dir),
        ) : Dict{String,Any}(provenance)
    hardware = _hardware_fingerprint()
    # The top level describes the latest segment; each segment keeps its own
    # commit and machine, so a chain across nodes stays attributable.
    if segment !== nothing
        entry = segments[end]
        entry["backend_commit"] = get(stamps, "backend_commit", "unknown")
        for key in ("host", "cpu_model", "cpu_threads", "total_memory_gib")
            entry[key] = hardware[key]
        end
        hardware["gpu"] == "unavailable" || (entry["gpu"] = hardware["gpu"])
    end
    d = Dict{String,Any}("run" => run_table, "provenance" => stamps, "hardware" => hardware)
    manifest = _snapshot_manifest(run_dir)
    manifest === nothing || (d["provenance"]["environment_manifest"] = manifest)
    telemetry === nothing || (d["telemetry"] = telemetry)
    isempty(segments) || (d["segments"] = segments)
    build_info = joinpath(out_dir, "BUILD_INFO.toml")
    isfile(build_info) && (d["build"] = TOML.parsefile(build_info))
    if isdir(out_dir)
        files = sort(readdir(out_dir))
        d["output"] = Dict{String,Any}(
            "files" => files,
            "total_bytes" => sum(f -> filesize(joinpath(out_dir, f)), files; init = 0),
        )
    end

    _atomic_write_toml(info_path, d)
    return nothing
end

"""
    _stamp_pipeline_completion(run_dir, phases, elapsed; postprocess_seconds = nothing) -> Bool

Record in `run_dir/RUN_INFO.toml` that the pipeline ran to its end, as
`[pipeline]` with `completed = true`, the phases performed and the total
wall time, and with `postprocess_seconds` (the stage times of
[`postprocess`](@ref), `label => seconds`) the table `[pipeline.postprocess_seconds]`.
Returns `false`, without raising, when there is no run directory
or no summary to amend.

A run summary is written as soon as the engine exits, so its presence shows
only that the simulation finished; post-processing and plotting come
afterwards, and a run killed in between leaves a summary that looks
complete. This marker is what distinguishes a finished pipeline from an
interrupted one, and [`_pipeline_completed`](@ref) is what reads it back.
`engine_completed` states separately whether the last engine segment reached
the run's end (`completed` of its record: `END RUN` at the end time, not at the end
of a restart for a shorter span), since the pipeline also completes on partial
output.
"""
function _stamp_pipeline_completion(
    run_dir::AbstractString,
    phases::AbstractVector{<:AbstractString},
    elapsed::Real;
    postprocess_seconds::Union{Nothing,AbstractVector{<:Pair{String,Float64}}} = nothing,
)::Bool
    isempty(run_dir) && return false
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return false
    d = TOML.parsefile(info_path)
    d["pipeline"] = Dict{String,Any}(
        "completed" => true,
        "finished" => Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS"),
        "phases" => String.(phases),
        "elapsed_seconds" => round(Float64(elapsed); digits = 1),
    )
    if postprocess_seconds !== nothing && !isempty(postprocess_seconds)
        d["pipeline"]["postprocess_seconds"] =
            Dict{String,Any}(k => round(v; digits = 2) for (k, v) in postprocess_seconds)
    end
    # The pipeline post-processes whatever the engine left, so its own
    # completion implies nothing about the integration; state that separately.
    segments = get(d, "segments", Any[])
    isempty(segments) ||
        (d["pipeline"]["engine_completed"] = get(last(segments), "completed", false) === true)
    _atomic_write_toml(info_path, d)
    return true
end

"""
    _pipeline_completed(run_dir) -> Bool

Whether `run_dir/RUN_INFO.toml` carries the `[pipeline] completed` marker of
[`_stamp_pipeline_completion`](@ref). `false` for a missing directory,
a missing summary, an unreadable one, or a run that predates the marker.
"""
function _pipeline_completed(run_dir::AbstractString)::Bool
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return false
    return try
        pipeline_table = get(TOML.parsefile(info_path), "pipeline", Dict{String,Any}())
        get(pipeline_table, "completed", false) === true
    catch e
        e isa TOML.ParserError || rethrow()
        false
    end
end

"""
    _engine_completed(run_dir) -> Union{Nothing,Bool}

Whether the last engine segment recorded in `run_dir/RUN_INFO.toml` reached the
run's end: `END RUN` at the end time (a restart for a shorter span that printed
`END RUN` is `span_end`, not completed). `nothing` when the summary is missing or
unreadable, or lists no segment (a post-processing-only pipeline).
"""
function _engine_completed(run_dir::AbstractString)::Union{Nothing,Bool}
    info_path = joinpath(run_dir, "RUN_INFO.toml")
    isfile(info_path) || return nothing
    segments = try
        get(TOML.parsefile(info_path), "segments", Any[])
    catch e
        e isa TOML.ParserError || rethrow()
        return nothing
    end
    isempty(segments) && return nothing
    return get(last(segments), "completed", false) === true
end
