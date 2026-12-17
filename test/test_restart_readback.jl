# Included by runtests.jl with NBODY6_BINARY_TESTS=1, behind test_engine_gated.jl, whose
# backend it uses (ENGINE_BUILD_BASE).
#
# The restart input is written for the namelist reader of the compiler that built the engine,
# and the package edits it without that reader at hand (`_restart_inp_text`). Here the reader
# judges. The names and kinds of the namelist variables are asked of that compiler, in the
# units of the engine source that read them, and compared with the lists of the package;
# from these lists a Fortran program is written that makes the five READs of a restart, one
# behind the other as the engine does, and prints every variable; it is built with the
# compiler of the engine build. An input the package accepts must be one that this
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

    # 1. The variable lists of the package are those of the engine source, names and kinds,
    # as the compiler of the engine build takes them. The unit that reads a group is cut
    # behind its NAMELIST statement, where the types of the group's variables are settled
    # (a member has its type from the statements before it or from the implicit rule, and
    # the compiler refuses a declaration behind it), made a main program, and continued by
    # one call per name of the package to a generic procedure that prints type, kind and
    # extent, and by a namelist WRITE, in which the compiler names the members of the group.
    # The probe is compiled with the words of the command `make` gives for the unit's own
    # file, the directory of that file first on the include path as for the file itself:
    # preprocessor, include path, source form and default kinds are those of the build. A
    # source this cut does not fit (an automatic array before the NAMELIST statement, a
    # group named by two NAMELIST statements) fails the test.
    build_dir = joinpath(engine_tree, "build")
    makefile = joinpath(build_dir, "Makefile")
    probe_dir = mktempdir()
    module_path = joinpath(probe_dir, "kindprobe.f90")
    # the generic procedure: one specific per type, kind and rank; it also gives the
    # variable a value, for the namelist WRITE
    let specifics = String[], bodies = String[]
        types = [
            [("integer(kind=$k)", "integer", "x = 0") for k in (1, 2, 4, 8)]
            [("real(kind=$k)", "real", "x = 0") for k in (4, 8)]
            [("logical(kind=$k)", "logical", "x = .false.") for k in (1, 2, 4, 8)]
            [("complex(kind=$k)", "complex", "x = 0") for k in (4, 8)]
            ("character(len=*)", "character", "x = 'X'")
        ]
        for (t, (declaration, class, reset)) in enumerate(types),
            (r, shape) in enumerate(("", "(:)", "(:,:)"))

            push!(specifics, "p$(t)r$(r)")
            width = class == "character" ? "len(x)" : "kind(x)"
            extent = isempty(shape) ? "0" : "size(x)"
            push!(
                bodies,
                """
                    subroutine p$(t)r$(r)(label, x)
                        character(len=*), intent(in) :: label
                        $declaration, intent(inout) :: x$shape
                        print '(a,1x,a,1x,i0,1x,i0)', label, '$class', $width, $extent
                        $reset
                    end subroutine p$(t)r$(r)
                """,
            )
        end
        write(
            module_path,
            "module kindprobe\n    implicit none\n    interface probe\n        module procedure " *
            join(specifics, ", &\n            ") *
            "\n    end interface probe\ncontains\n" *
            join(bodies) *
            "end module kindprobe\n",
        )
    end
    # a line that holds no statement text: blank, a comment (`*`, `C`, `D` or `!` in column
    # 1, or `!` as its first character) or a preprocessor line
    no_statement(line) = isempty(strip(line)) || occursin(r"^[*cCdD!#]|^\s*!", line)
    # the last line of the fixed-form statement that starts at line `k`: its continuation
    # lines (a character other than a blank or `0` in column 6), the lines without statement
    # text between them passed over
    function statement_end(lines, k)
        last_line = k
        for j in (k + 1):length(lines)
            if occursin(r"^     [^ 0]", lines[j])
                last_line = j
            elseif !no_statement(lines[j])
                break
            end
        end
        return last_line
    end
    # What the compiler makes of `group` in the unit of `file` that reads it: whether the
    # probe was built, the members of the group, and of every name of the package its kind
    # (`:integer` the default integer, on which the bound of 32 bits rests, `:real` REAL*8,
    # `:string` a single character; anything else a kind no list of the package holds) and
    # its extent (0 for a scalar)
    function probe(file, group)
        failed = (;
            built = false,
            members = Set{String}(),
            kinds = Dict{String,Symbol}(),
            extents = Dict{String,Int}(),
        )
        lines = split(source("src", "Main", file), '\n')
        opening = Regex("^\\s+namelist\\s*/\\s*" * group * "\\s*/", "i")
        k_namelist = findall(l -> occursin(opening, l), lines)
        # one NAMELIST statement for the group: a second one would add members behind the cut
        named = Regex("/\\s*" * group * "\\s*/", "i")
        count(l -> !no_statement(l) && occursin(named, l), lines) == 1 || return failed
        length(k_namelist) == 1 || return failed
        k_unit =
            findlast(l -> occursin(r"^\s+(?:program|subroutine)\b"i, l), lines[1:only(k_namelist)])
        k_unit === nothing && return failed
        names = sort!(collect(keys(nd._namelist_kinds(group))))
        tag = lowercase(group) * "_" * replace(file, '.' => '_')
        source_path = joinpath(probe_dir, "probe_$tag.F")
        write(
            source_path,
            join(
                [
                    # the preprocessor lines of the file above the unit, whose definitions
                    # and conditions the unit is compiled under
                    filter(startswith("#"), lines[1:(k_unit - 1)])
                    "      PROGRAM KPMAIN"
                    "      USE KINDPROBE"
                    lines[(statement_end(lines, k_unit) + 1):statement_end(
                        lines,
                        only(k_namelist),
                    )]
                    ["      CALL PROBE('$name', $name)" for name in names]
                    "      PRINT '(A)', '#NML'"
                    "      WRITE (6, NML=$group)"
                    "      END"
                ],
                '\n',
            ) * "\n",
        )
        object = replace(file, r"\.F$" => ".o")
        listing = read(Cmd(`make -n -B $object`; dir = build_dir), String)
        commands = filter(l -> occursin(" -c ", l) && occursin(file, l), split(listing, '\n'))
        length(commands) == 1 || return failed
        words =
            filter(w -> !(w in ("-c", "-o", object)) && !endswith(w, file), split(only(commands)))
        # compiled in the probe directory, where the module file is then written: the include
        # paths of the command, relative to the build directory, are made absolute, behind
        # the directory of the unit's file, which the compiler searches first for that file
        words = map(words) do w
            relative = startswith(w, "-I") && length(w) > 2 && !isabspath(w[3:end])
            return relative ? "-I" * normpath(joinpath(build_dir, w[3:end])) : String(w)
        end
        own_directory = "-I" * joinpath(engine_tree, "src", "Main")
        exe = joinpath(probe_dir, "probe_$tag")
        build = Cmd(
            `$(first(words)) $own_directory $(words[2:end]) -o $exe $module_path $source_path`;
            dir = probe_dir,
        )
        success(
            pipeline(build; stdout = devnull, stderr = joinpath(probe_dir, "probe_$tag.log")),
        ) || return failed
        parts = split(read(`$exe`, String), "#NML\n")
        length(parts) == 2 || return failed
        kinds = Dict{String,Symbol}()
        extents = Dict{String,Int}()
        for line in split(parts[1], '\n'; keepempty = false)
            label, class, width, extent = split(line)
            kinds[label] =
                (class, width) == ("integer", "4") ? :integer :
                (class, width) == ("real", "8") ? :real :
                (class, width) == ("character", "1") ? :string : Symbol(class, width)
            extents[label] = parse(Int, extent)
        end
        members = Set(
            uppercase(String(something(m.captures[1]))) for
            m in eachmatch(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*(?:\([^)]*\))?\s*="m, parts[2])
        )
        return (; built = true, members, kinds, extents)
    end
    file_of(group) = group == "INNBODY6" ? "nbody6.F" : "input.F"
    # Part 2 writes its reader from the lists of the package, which the probes show to be
    # the compiler's; without `make` or the compiler neither part judges
    engine_kinds = Dict(g => nd._namelist_kinds(g) for g in groups)
    compiler_name = isfile(makefile) ? match(r"^FC\s*=\s*(\S+)"m, read(makefile, String)) : nothing
    if Sys.which("make") === nothing ||
       compiler_name === nothing ||
       Sys.which(String(something(compiler_name.captures[1]))) === nothing
        @info "No `make`, no Makefile of the engine build or its compiler not on the PATH: " *
              "the variable lists of the package are not compared with the engine source"
        @test_skip compiler_name !== nothing
    else
        engine = Dict(g => probe(file_of(g), g) for g in groups)
        for group in groups
            @test engine[group].built
            @test engine[group].members == Set(keys(nd._namelist_kinds(group)))
            @test engine[group].kinds == nd._namelist_kinds(group)
            # the options KZ are the one array, of the extent the package bounds a subscript by
            @test engine[group].extents ==
                  Dict(name => (name == "KZ" ? nd._KZ_SIZE : 0) for name in engine[group].members)
        end
        # The READ of &ININPUT at a restart is that of MODIFY: the same variables, typed alike
        modify = probe("modify.F", "ININPUT")
        @test modify.built
        @test modify.members == engine["ININPUT"].members
        @test modify.kinds == engine["ININPUT"].kinds
        @test modify.extents == engine["ININPUT"].extents
    end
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
            judge(replace(template, "<S>" => s); kz = Dict(3 => 9, 4 => -8)) for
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
            # the same draws as before; KZ(2) ≥ 2 is refused as an override and becomes 1
            kz = Dict(begin
                i, v = rand(rng, 1:50), rand(rng, -3:9)
                i == 2 && v >= 2 ? (2 => 1) : (i => v)
            end for _ in 1:rand(rng, 1:3))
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
