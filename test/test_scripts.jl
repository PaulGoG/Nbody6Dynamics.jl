# The option parsing shared by the entry scripts (scripts/cli.jl), which loads no package.

@testset "Entry-script options" begin
    cli = Module()
    Base.include(cli, joinpath(@__DIR__, "..", "scripts", "cli.jl"))
    value(arg, name) = Base.invokelatest(cli.option_value, arg, name)
    # every `--name=value` option the scripts take, with a value of its documented form
    for (name, text) in (
        ("run-id", "p0_setup"),
        ("dump", "comm.2_812.5"),
        ("t-end", "80"),
        ("t-end-myr", "680"),
        ("tcrit-extra", "12.5"),
        ("kz", "15:2,26:2"),
        ("sweep-dir", "runs/sweep_a"),
        ("stages", "cpu,gpu_merger_600k"),
        ("gpus", "0;0,1"),
        ("tcrit", "0.25"),
    )
        @test value("--$name=$text", name) == text
    end
    @test value("--sweep-dir=runs/arm=a", "sweep-dir") == "runs/arm=a"
    @test value("--run-id=", "run-id") == ""
    # another argument: the bare name, a longer name, a shorter one, a positional
    @test value("--run-id", "run-id") === nothing
    @test value("--t-end-myr=680", "t-end") === nothing
    @test value("--t-end=80", "t-end-myr") === nothing
    @test value("run-id=x", "run-id") === nothing
    # no entry script slices an option by hand
    scripts = filter(endswith(".jl"), readdir(joinpath(@__DIR__, "..", "scripts"); join = true))
    for script in scripts
        text = read(script, String)
        @test !occursin(r"startswith\([a-z]+, \"--[a-z-]+=\"\)|length\(\s*\"--", text)
        occursin("option_value(", text) &&
            basename(script) != "cli.jl" &&
            @test occursin("include(joinpath(@__DIR__, \"cli.jl\"))", text)
    end
end
