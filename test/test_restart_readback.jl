# Included by runtests.jl with NBODY6_BINARY_TESTS=1, behind test_engine_gated.jl, whose
# backend it uses (ENGINE_BUILD_BASE).
#
# The restart input is written for the namelist reader of the compiler that built the engine,
# and the package edits it without that reader at hand (`_restart_inp_text`). Here the reader
# judges. The names and kinds of the variables are taken from the engine source (its NAMELIST
# statements, type declarations and implicit typing) and compared with the lists of the
# package; from the source's lists a Fortran program is written that makes the five READs of
# a restart, one behind the other as the engine does, and prints every variable; it is built
# with the compiler of the engine build. An input the package accepts must be one that this
# program reads without an error in INNBODY6 and ININPUT (a stellar group may be absent, which
# fails its READ; the restart input must then fail alike), the numbers the package takes from
# its &ININPUT group for the engine limits and the cost estimate must be those the program
# assigns, and the restart input written from it must read back as the request (KSTART = 2,
# the span, the termination time, the option overrides) with everything else as in the
# original. The inputs: the shipped ones, every short separator sequence at ten places of a
# group, and inputs composed at random from what a namelist allows and from what it does not.
# An input the package refuses is not judged: it may refuse more than the reader would.

using StableRNGs: StableRNG
using Random: shuffle!
using Printf: @sprintf

@testset "Restart input against the namelist reader (binary-gated)" begin
    nd = Nbody6Dynamics
    groups = nd._RESTART_GROUPS
    engine_base =
        isdefined(Main, :ENGINE_BUILD_BASE) ? Main.ENGINE_BUILD_BASE :
        get(ENV, "NBODY6_BACKEND_ROOT", "")
    engine_tree = joinpath(engine_base, "backend", "Nbody6PPGPU-beijing")
    source(parts...) = read(joinpath(engine_tree, parts...), String)

    # 1. The variable lists of the package are those of the engine source, names and kinds.
    # The statements of fixed-form `text`, each as one line: no comment lines (`*`, `C` or
    # `!` in column 1), no preprocessor lines, no blank ones, nothing behind a `!`, and a
    # continuation line (a character in column 6) joined to what it continues
    function joined(text)
        found = String[]
        for line in split(text, '\n')
            occursin(r"^[*cC#]", line) && continue
            line = replace(line, r"!.*" => "")
            isempty(strip(line)) && continue
            if occursin(r"^     \S", line) && !isempty(found)
                found[end] *= line[7:end]
            else
                push!(found, String(line))
            end
        end
        return found
    end
    # the names a statement lists, in capitals, without array bounds
    listed_names(listed) =
        uppercase.(filter(!isempty, strip.(split(replace(listed, r"\([^)]*\)" => ""), ','))))
    function namelist_names(file, group)
        opening = Regex("^\\s*namelist\\s*/\\s*" * group * "\\s*/", "i")
        statement = only(filter(st -> occursin(opening, st), joined(source("src", "Main", file))))
        return listed_names(replace(statement, opening => ""))
    end
    # The declarations that are read here, and the forms that are not: `::`, a kind in
    # parentheses, DOUBLE PRECISION, LOGICAL, COMPLEX
    read_forms = (
        (r"^\s+integer(?:\s*\*\s*\d+)?\s+(?![:(*])"i, :integer),
        (r"^\s+real(?:\s*\*\s*\d+)?\s+(?![:(*])"i, :real),
        (r"^\s+character(?:\s*\*\s*\d+)?\s+(?![:(*])"i, :string),
    )
    unread_form =
        r"^\s+(?:integer|real|character|logical|complex|double\s*precision)\b.*::|^\s+(?:double\s*precision|logical|complex)\b|^\s+(?:integer|real|character)\s*(?:\*\s*)?\("i
    headers = ("common6.h", "mpi_base.h", "params.h", "timing.h")
    # What the routines of `file` and the headers they include declare with a type, and
    # their declarations of a form that is not read
    function typing(file)
        declared = Dict{String,Symbol}()
        unread = String[]
        for text in (source("src", "Main", file), (source("include", h) for h in headers)...),
            statement in joined(text)

            occursin(unread_form, statement) && push!(unread, statement)
            for (form, kind) in read_forms
                m = match(form, statement)
                m === nothing && continue
                for name in listed_names(statement[(m.offset + ncodeunits(m.match)):end])
                    declared[name] = kind
                end
            end
        end
        return declared, unread
    end
    # The kinds of `names` in `file`: as declared, else by the implicit typing, REAL*8
    # (A-H,O-Z) and integers from I to N; `:unread` for a name in a declaration that is not
    # read, which no list of the package can equal
    function kinds_in(file, names)
        declared, unread = typing(file)
        return Dict(
            name =>
                any(st -> occursin(Regex("\\b" * name * "\\b", "i"), st), unread) ? :unread :
                get(declared, name, first(name) in 'I':'N' ? :integer : :real) for name in names
        )
    end
    @test occursin(r"IMPLICIT\s+REAL\*8\s*\(A-H,O-Z\)"i, source("include", "common6.h"))
    file_of(group) = group == "INNBODY6" ? "nbody6.F" : "input.F"
    engine_kinds = Dict(g => kinds_in(file_of(g), namelist_names(file_of(g), g)) for g in groups)
    for group in groups
        @test engine_kinds[group] == nd._namelist_kinds(group)
    end
    # The READ of &ININPUT at a restart is that of MODIFY: the same variables, typed alike
    @test kinds_in("modify.F", namelist_names("modify.F", "ININPUT")) == engine_kinds["ININPUT"]
    # READSE declares every variable of its three groups: none of them is typed by a guess
    for group in ("INSSE", "INBSE", "INCOLL")
        @test all(name -> haskey(first(typing("input.F")), name), keys(engine_kinds[group]))
    end
    @test occursin("KZ($(nd._KZ_SIZE))", source("include", "common6.h"))
    @test allunique(vcat((collect(keys(engine_kinds[g])) for g in groups)...))

    # 2. The reader, built with the compiler of the engine build (`FC` of its Makefile)
    makefile = joinpath(engine_tree, "build", "Makefile")
    @test isfile(makefile)
    # the bound of 32 bits on the integers of an input holds for the default integer kind
    @test !occursin(
        r"-fdefault-integer-8|-finteger-4-integer-8|-i8\b|-integer-size[ =]64",
        read(makefile, String),
    )
    fc = match(r"^FC\s*=\s*(\S+)"m, read(makefile, String))
    compiler = Sys.which(fc === nothing ? "gfortran" : String(something(fc.captures[1])))
    if compiler === nothing
        @info "The Fortran compiler of the engine build is not on the PATH: the restart " *
              "input is not read back"
        @test_skip compiler !== nothing
    else
        work = mktempdir()
        # every variable starts at -7 ('?'), so an entry that is not read shows
        declarations, start, reads, prints = String[], String[], String[], String[]
        for (k, group) in enumerate(groups)
            names = sort!(collect(keys(engine_kinds[group])))
            for name in names
                if engine_kinds[group][name] === :string
                    push!(declarations, "character(len=1) :: $name")
                    push!(start, "$name = '?'")
                    push!(prints, "print '(a,1x,3a)', '$name', '[', $name, ']'")
                elseif name == "KZ"
                    push!(declarations, "integer :: KZ($(nd._KZ_SIZE))")
                    push!(start, "KZ = -7")
                    push!(prints, "print '(a,$(nd._KZ_SIZE)(1x,i0))', 'KZ', KZ")
                else
                    integer = engine_kinds[group][name] === :integer
                    push!(declarations, (integer ? "integer" : "real(8)") * " :: $name")
                    push!(start, "$name = -7")
                    push!(prints, "print '(a,1x,$(integer ? "i0" : "es24.16e3"))', '$name', $name")
                end
            end
            push!(declarations, "namelist /$group/ &\n    " * join(names, ", &\n    "))
            push!(reads, "read (unit=5, nml=$group, iostat=ios($k))")
        end
        program = vcat(
            "program restart_reads",
            "implicit none",
            "integer :: ios($(length(groups)))",
            declarations,
            start,
            reads,
            "where (ios /= 0) ios = 1",
            "print '(a,$(length(groups))(1x,i0))', 'READS', ios",
            prints,
            "end program restart_reads",
        )
        write(joinpath(work, "restart_reads.f90"), join(program, "\n") * "\n")
        binary = joinpath(work, "restart_reads")
        run(`$compiler -o $binary $(joinpath(work, "restart_reads.f90"))`)
        # what the reader makes of the input file `path`, which it reads as the engine
        # reads its input: a file on standard input
        function reads_of(path)
            out = IOBuffer()
            run(pipeline(ignorestatus(`$binary`); stdin = path, stdout = out, stderr = devnull))
            return Dict{String,String}(
                String(first(split(line; limit = 2))) =>
                    String(strip(last(split(line; limit = 2)))) for line in eachline(seekstart(out))
            )
        end
        n_variables = sum(length(engine_kinds[g]) for g in groups)
        reads_both(fields) = startswith(get(fields, "READS", ""), "0 0")
        # What differs between the restart input `now` and the request, both as read
        function misread(was, now, span; tcrtp0 = nothing, kz = Dict{Int,Int}())
            length(now) == n_variables + 1 || return ["the reader printed $(length(now)) fields"]
            wrong = String[]
            for (name, old) in was
                new = now[name]
                as_asked = if name == "KSTART"
                    parse(Int, new) == 2
                elseif name == "TCRIT"
                    parse(Float64, new) == span
                elseif name == "TCRTP0" && tcrtp0 !== nothing
                    parse(Float64, new) == tcrtp0
                elseif name == "KZ"
                    options = parse.(Int, split(old))
                    foreach(((i, v),) -> options[i] = v, collect(kz))
                    parse.(Int, split(new)) == options
                else
                    new == old
                end
                as_asked || push!(wrong, "$name = $new (was $old)")
            end
            return wrong
        end
        original_path = joinpath(work, "original.inp")
        restart_path = joinpath(work, "restart.inp")
        # `:refused`, `:right`, or what the reader makes of the input otherwise
        function judge(original; span = 3.0, tcrtp0 = nothing, kz = Dict{Int,Int}())
            write(original_path, original)
            written = try
                nd._restart_inp_text(original_path, span; tcrtp0 = tcrtp0, kz = kz)
            catch e
                e isa ErrorException || rethrow()
                return :refused
            end
            was = reads_of(original_path)
            reads_both(was) || return "accepted, although the reader stops at an error in it"
            # the numbers of &ININPUT as the launch takes them (engine limits, cost estimate)
            taken = nd._ininput_values(original, original_path)
            taken === nothing && return "accepted, but the numbers of &ININPUT are not taken"
            for (name, declared) in engine_kinds["ININPUT"]
                (declared === :string || name == "KZ") && continue
                number = haskey(taken, name) ? nd._parse_fortran_float(taken[name]) : -7.0
                number == parse(Float64, was[name]) ||
                    return "$name is taken as $(get(taken, name, "unset")), the reader " *
                           "assigns $(was[name])"
            end
            write(restart_path, written)
            wrong = misread(was, reads_of(restart_path), span; tcrtp0 = tcrtp0, kz = kz)
            return isempty(wrong) ? :right : join(wrong, "; ")
        end

        # 3. The inputs the package ships
        for name in
            filter(endswith(".inp"), readdir(joinpath(@__DIR__, "..", "input_files", "engine")))
            text = read(example_input(name), String)
            @test length(reads_of(example_input(name))) == n_variables + 1
            @test judge(text; tcrtp0 = 1234.5678901, kz = Dict(2 => 1, 27 => -1, 47 => 0)) ===
                  :right
        end

        # 4. Every sequence of up to three separator characters at ten places of a group
        alphabet = (' ', '\t', ',', '\n', '\r')
        sequences(n) = n == 0 ? [""] : [s * c for s in sequences(n - 1) for c in alphabet]
        all_sequences = vcat((sequences(n) for n in 1:3)...)
        head = "&INNBODY6\nKSTART=1,TCOMP=1.0E8,TCRTP0=3600.0 /\n"
        tail = "\n&INSSE mxns0=2.5 /\n&INBSE alphac=3.0 /\n&INCOLL fctorcl=0.25 /\n"
        places = [
            (head * "&ININPUT\nN=1000,KZ(1:4)=1<S>2<S>3 4,TCRIT=5.0 /" * tail, true),
            (head * "&ININPUT\nN=1000,KZ(1:4)=1 2 3 4<S>TCRIT=5.0 /" * tail, true),
            (head * "&ININPUT\nN=1000<S>KZ(1:4)=1 2 3 4,TCRIT=5.0 /" * tail, true),
            (head * "&ININPUT<S>N=1000,KZ(1:4)=1 2 3 4,TCRIT=5.0 /" * tail, true),
            (head * "&ININPUT\nN=1000,KZ(1:4)=1 2 3 4,TCRIT=5.0<S>/" * tail, true),
            (head * "&ININPUT\nN=1000,TCRIT=5.0,KZ(1:4)=1 2 3 4<S>/" * tail, true),
            (head * "&ININPUT\nN=1000,KZ(1:4)=1 2 3 4,TCRIT<S>=5.0 /" * tail, false),
            (head * "&ININPUT\nN=1000,KZ(1:4)=1 2 3 4,TCRIT=<S>5.0 /" * tail, false),
            (head * "&ININPUT\nN=1000,KZ(1:4)=<S>1 2 3 4,TCRIT=5.0 /" * tail, false),
            (
                head *
                "&ININPUT\nN=1000,KZ(1:4)=1 2 3 4,TCRIT=5.0 /<S>&INSSE mxns0=2.5 /\n&INBSE alphac=3.0 /\n",
                true,
            ),
        ]
        verdicts = [
            judge(replace(template, "<S>" => s); kz = Dict(2 => 9, 4 => -8)) for
            (template, commas) in places for s in all_sequences if commas || !occursin(',', s)
        ]
        @test all(v -> v isa Symbol, verdicts)
        @test count(==(:right), verdicts) > length(verdicts) ÷ 4

        # 5. Inputs composed at random
        rng = StableRNG(20261128)
        pick(xs) = xs[rand(rng, 1:length(xs))]
        chance(p) = rand(rng) < p
        casing(name) =
            pick((uppercase, lowercase, s -> uppercasefirst(lowercase(s)), identity))(name)
        separator() =
            chance(0.01) ? pick((",,", ", ,", ",\n,")) :
            pick((",", " ", ", ", ",\n", "\n", " ,", "\t", ",  ", "\n  "))
        comment() =
            chance(0.004) ?
            pick((
                "\n! TCRIT=9.9, KSTART=1, KZ(1:10)=9 9 9 9 9 9 9 9 9 9 /\n",
                "\n! the run's input: &ININPUT N=7 /\n",
                " ! 'quoted' note, KZ(5)=8\n",
            )) : ""
        # text outside the groups: the reader passes over it, but a group it names is a group
        prose() =
            chance(0.05) ?
            pick((
                "Run note: N=5, KSTART=3, TCRIT=9, NNBOPT=7\n",
                "the stellar input, see &INSSE mxns0=9.5 / for the value\n",
                "it's 'a ! &INBSE alphac=9.0 /' in quotes\n",
                "&INDATA X='&INCOLL fctorcl=9.0 /' /\n",
                "&&INSSE mxns0=9.5 /\n",
                "&INSSE=1, \$INBSE\n",
                "&! &INSSE mxns0=9.5 /\n",
                "&IN! &ININPUT N=1000,TCRIT=99.0 /\n",
                "&INSSE\f mxns0=9.5 /\n&IN\u017fSE mxns0=8.5 /\n",
                "\$! &INCOLL fctorcl=9.0 /\n",
            )) : ""
        integer_forms(v) =
            chance(0.01) ?
            pick(("1*$v", "$v.0", "$v.", "2147483648", "-2147483649", "99999999999999999999")) :
            pick(("$v", "$v", "$v", "+$v", "0$v"))
        function real_forms(v)
            e = floor(Int, log10(abs(v)))
            m = round(v / 10.0^e; digits = 6)
            sign = e >= 0 ? "+" : "-"
            chance(0.01) &&
                return pick(("1*" * string(m, "E", e), string(m, "Q", e), string(m, sign, abs(e))))
            forms = [
                string(m, "E", e),
                string(m, "D", e),
                string(m, "e", sign, lpad(abs(e), 2, '0')),
                string(m / 10, "d", e + 1),
                "+" * string(m, "E", e),
            ]
            if e in -3:5
                plain = isinteger(v) ? string(Int(v), ".0") : rstrip(@sprintf("%.8f", v), '0')
                append!(forms, [plain, plain, plain, "+" * plain, plain * "D0"])
                isinteger(v) && append!(forms, [string(Int(v)), string(Int(v), ".")])
            end
            return pick(forms)
        end
        entry(name, value) =
            casing(name) *
            (
                chance(0.003) ? pick((" ! note\n= ", "= ! note\n")) :
                pick(("=", "=", "=", " = ", "= ", "\n="))
            ) *
            value
        function kz_entries(kz)
            layout =
                pick((:tens, :tens, :tens, :whole, :mixed, :array, :tens_and_singles, :elements))
            ranges = if layout == :tens || layout == :tens_and_singles
                [(a, a + 9) for a in 1:10:41]
            elseif layout == :whole
                [(1, 50)]
            elseif layout == :mixed
                pick((
                    [(1, 20), (21, 30), (31, 50)],
                    [(1, 5), (6, 10), (11, 50)],
                    [(1, 10), (11, 40), (41, 50)],
                ))
            elseif layout == :elements
                pick(([(1, 10), (11, 50)], [(1, 25), (26, 50)], [(1, 50)]))
            else
                Tuple{Int,Int}[]
            end
            out = String[]
            for (a, b) in ranges
                values = string.(kz[a:b])
                if chance(0.03)                              # a repeat count
                    k = rand(rng, 1:(length(values) - 1))
                    values[k] == values[k + 1] &&
                        (values = vcat(values[1:(k - 1)], "2*" * values[k], values[(k + 2):end]))
                end
                chance(0.08) && (values = values[1:(end - rand(rng, 1:2))])   # fewer values
                chance(0.01) && push!(values, "1", "2")                      # more than options
                chance(0.01) && (values[1] = values[1] * ".0")               # a real
                sep = pick((" ", " ", ",", ", ", "\t"))
                text = join(values, sep)
                # a comma behind a line end, white space that is none for the reader, line
                # ends of several kinds
                chance(0.03) && (
                    text = replace(
                        text,
                        sep => pick((
                            "\n,",
                            "\n ,",
                            "\r\n,",
                            " \n, ",
                            "\u00a0",
                            "\f",
                            "\v",
                            "\u2003",
                            " \r\n ",
                            "\n\n",
                            ",\n\n",
                            " ,\r\n\t",
                        ));
                        count = 1,
                    )
                )
                chance(0.02) &&
                    (text = replace(text, sep => sep == " " ? " , , " : ",,"; count = 1))
                length(values) > 12 &&
                    chance(0.7) &&
                    (text = replace(text, sep => sep * "\n "; count = 2))
                chance(0.01) &&
                    (text = replace(text, sep => sep * " ! a note, KZ(7)=9 /\n "; count = 1))
                bounds =
                    layout == :elements ? "($a)" :
                    pick(("($a:$b)", "($a:$b)", "($a:$b)", "(0$a:$b)", "($a:0$b)"))
                chance(0.01) && (bounds = " " * bounds)
                push!(
                    out,
                    casing("KZ") * bounds * pick(("=", "= ")) * text * (chance(0.03) ? " ," : ""),
                )
            end
            if layout == :array
                n = chance(0.3) ? rand(rng, 20:49) : 50
                push!(out, casing("KZ") * "=" * join(string.(kz[1:n]), pick((" ", ","))))
            end
            if layout == :tens_and_singles || chance(0.08)
                for _ in 1:rand(rng, 1:2)
                    i = rand(rng, 1:50)
                    n = chance(0.3) ? rand(rng, 2:3) : 1
                    single = casing("KZ") * "($i)=" * join(string.(rand(rng, -2:4, n)), " ")
                    chance(0.5) ? push!(out, single) : pushfirst!(out, single)
                end
            end
            chance(0.03) && push!(out, out[rand(rng, 1:length(out))])       # an entry twice
            return out
        end
        terminator() = chance(0.02) ? pick(("&END", "\$END")) : pick(("/", "/", "/", " /", "\n/"))
        opening(name) =
            (chance(0.01) ? pick(("\$", "&&", "&IN&")) : "&") *
            casing(name) *
            (chance(0.02) ? ", , " : pick(("\n", "\n", "\n", " ", "\n\n", ", ", "\t")))
        body(entries) = join((comment() * e for e in entries), separator())
        # rarely the next group starts on the line of the `/`, where the engine does not read it
        gap() = chance(0.04) ? " " : pick(("\n\n", "\n", "\n\n"))
        optional(p, e) = chance(p) ? e : ""
        function stellar_groups()
            found = Pair{String,String}[]
            chance(0.85) && push!(
                found,
                "INSSE" => body(
                    filter(
                        !isempty,
                        [
                            optional(0.7, entry("mxns0", real_forms(2.5))),
                            optional(0.5, entry("ecflag", integer_forms(1))),
                            optional(0.3, entry("vvfac", real_forms(0.5))),
                            optional(0.01, entry("alphac", "3.0")),
                        ],
                    ),
                ),
            )
            chance(0.85) && push!(
                found,
                "INBSE" => body(
                    filter(
                        !isempty,
                        [
                            optional(0.7, entry("alphac", real_forms(3.0))),
                            optional(0.5, entry("kicktype", pick(("-2", "1", "3")))),
                            optional(0.3, entry("bhspinfl", integer_forms(4))),
                            optional(0.01, entry("lambd1", "0.5x")),
                        ],
                    ),
                ),
            )
            chance(0.85) &&
                push!(found, "INCOLL" => optional(0.7, entry("fctorcl", real_forms(0.25))))
            chance(0.08) && shuffle!(rng, found)
            chance(0.03) && !isempty(found) && push!(found, found[1])
            return join((
                prose() * opening(g) * text * " " * terminator() * gap() for (g, text) in found
            ))
        end
        function compose()
            level = pick((
                "Level='C'",
                "Level='C'",
                "Level='C'",
                "LEVEL=\"C\"",
                "level = 'C'",
                "Level='C',",
                "",
            ))
            chance(0.03) && (level = pick(("Level='!'", "Level='C\n'", "Level='!\nC'")))
            nbody6 = [entry("KSTART", integer_forms(1)), entry("TCOMP", real_forms(1.0e8))]
            chance(0.9) && push!(nbody6, entry("TCRTP0", real_forms(3600.0)))
            chance(0.8) && append!(
                nbody6,
                [entry("isernb", "40"), entry("iserreg", "40"), entry("iserks", "0")],
            )
            chance(0.02) && push!(nbody6, entry("KSTART", "1"))
            chance(0.02) && (nbody6[1] = casing("KSTART") * "=")
            chance(0.01) && push!(nbody6, entry("TCRIT", "5.0"))     # no variable of the group
            shuffle!(rng, nbody6)
            integers = (
                ("N", 1000),
                ("NFIX", 1),
                ("NCRIT", 10),
                ("NRAND", 4353),
                ("NNBOPT", 40),
                ("NRUN", 1),
                ("NCOMM", 1),
            )
            reals = (
                ("ETAI", 0.02),
                ("ETAR", 0.02),
                ("RS0", 0.5),
                ("DTADJ", 0.5),
                ("DELTAT", 1.0),
                ("QE", 0.01),
                ("RBAR", 1.0),
                ("ZMBAR", 0.7),
                ("DTMIN", 2.5e-6),
                ("RMIN", 8.0e-5),
                ("ETAU", 0.1),
                ("ECLOSE", 1.0),
                ("GMIN", 1.0e-6),
                ("GMAX", 0.01),
                ("SMAX", 1.0),
            )
            input = vcat(
                [entry(n, integer_forms(v)) for (n, v) in integers],
                [entry(n, real_forms(v)) for (n, v) in reals],
            )
            tcrit = chance(0.03) ? casing("TCRIT") * "=" : entry("TCRIT", real_forms(5.0))
            chance(0.02) && (tcrit = entry("TCRIT", pick(("Inf", "+Inf", "5.0 5.0", "5.0;"))))
            insert!(input, rand(rng, 1:(length(input) + 1)), tcrit)
            chance(0.02) && insert!(input, rand(rng, 1:(length(input) + 1)), entry("TCRIT", "7.0"))
            chance(0.01) && insert!(input, rand(rng, 1:(length(input) + 1)), entry("TCRI", "7.0"))
            position = rand(rng, 1:(length(input) + 1))
            for e in reverse(kz_entries(rand(rng, -2:4, 50)))
                insert!(input, position, e)
            end
            isempty(level) || (
                chance(0.85) ? push!(input, level) :
                insert!(input, rand(rng, 1:length(input)), level)
            )
            chance(0.01) && (input[1] = replace(input[1], "=" => pick(("\v=", "\u00a0=", "\f="))))
            text =
                prose() *
                opening("INNBODY6") *
                body(nbody6) *
                " " *
                terminator() *
                gap() *
                prose() *
                opening("ININPUT") *
                body(input) *
                " " *
                terminator() *
                gap() *
                stellar_groups() *
                "\n&INDATA\nALPHAS=2.35,BODY1=150.0,BODYN=0.08,NBIN0=0 /\n"
            return chance(0.03) ? replace(text, "\n" => "\r\n") : text
        end
        cases = 3000
        right = 0
        misreads = String[]
        for case in 1:cases
            original = compose()
            kz = Dict(rand(rng, 1:50) => rand(rng, -3:9) for _ in 1:rand(rng, 1:3))
            tcrtp0 =
                chance(0.5) ? pick((900.0, 1234.5678901, 3.6e3, 0.1 + 0.2, 1.0e-3, 123456789.125)) :
                nothing
            verdict = judge(original; tcrtp0 = tcrtp0, kz = kz)
            verdict === :right && (right += 1)
            verdict isa Symbol || push!(misreads, "case $case: $verdict\n$original")
        end
        isempty(misreads) || @info "Restart inputs the reader takes otherwise" first(misreads, 3)
        @test isempty(misreads)
        # the generator writes inputs that are taken, not refusals alone
        @test right > cases ÷ 10
        @info "Restart input read back: $(count(==(:right), verdicts)) of $(length(verdicts)) " *
              "separator sequences and $right of $cases composed inputs are taken, each read " *
              "as asked by $(first(split(readchomp(`$compiler --version`), '\n')))"
    end
end
