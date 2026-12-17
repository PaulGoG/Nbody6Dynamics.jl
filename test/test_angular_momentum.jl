# Angular-momentum budget and resolved rotation on a static rotating model: the budget closes
# when stars are removed and masses are reduced, the rotation measures sit above their floors.

using StableRNGs: StableRNG
using LinearAlgebra: ×, norm

function _am_snapshot(mass, pos, vel; t = 0.0, names = 1:length(mass), tidal4 = 0.0)
    params = zeros(Float32, 20)
    params[1] = t
    params[3] = 1.0f0
    params[4] = 1.0f0
    params[6] = tidal4
    params[11] = 1.0f0
    params[12] = 1.0f0
    n = length(mass)
    hdr = SnapshotHeader(Int32(n), Int32(1), Int32(1), Int32(20), params)
    return Snapshot(
        hdr,
        Int32.(collect(names)),
        Float32.(mass),
        Float32.(pos),
        Float32.(vel),
        Float32[],
        Float32[],
        0,
        Int32[],
    )
end

@testset "angular_momentum_budget closes on a static series" begin
    rng = StableRNG(2201)
    N = 6000
    pos, vel = Nbody6Dynamics.sample_plummer(N, 1.0; rng)
    lynden_bell_flip!(vel, pos, [0.0, 0.0, 1.0], 1.0; rng)
    m_solar = Nbody6Dynamics.sample_kroupa(N; m_low = 0.08, m_up = 50.0, rng)
    M_solar = sum(m_solar)
    mass = m_solar ./ M_solar
    units = UnitScaling(1.0, M_solar, 1.0, 1.0)

    r = vec(sqrt.(sum(abs2, pos; dims = 1)))
    keep = sortperm(r)[1:(N - 200)]
    gone = sortperm(r)[(N - 199):N]
    m3 = copy(mass[keep])
    shed = 1:300
    m3[shed] .*= 0.9
    snaps = [
        _am_snapshot(mass, pos, vel; t = 0.0),
        _am_snapshot(mass[keep], pos[:, keep], vel[:, keep]; t = 1.0, names = keep),
        _am_snapshot(m3, pos[:, keep], vel[:, keep]; t = 2.0, names = keep),
    ]
    bsets = [bound_set(s) for s in snaps]
    @test all(b -> length(b.stars) > 0.9 * nparticles(snaps[1]), bsets)

    settings = PostprocessConfig(; rotation_n_min = 500, rotation_n_null = 10)
    b = angular_momentum_budget(snaps, bsets, units; settings, n_min_class = 100)
    @test b isa AngularMomentumBudget
    @test b.time_nb == [0.0, 1.0, 2.0]
    L0 = sqrt(sum(abs2, b.l_total[:, 1]))
    @test L0 > 0
    @test maximum(abs, b.residual) < 1e-8 * L0

    # Removed stars: the internal angular momentum of the first snapshot with and without them;
    # shed mass: the internal angular momentum of the kept stars with the two mass vectors
    p32 = Float64.(Float32.(pos))
    v32 = Float64.(Float32.(vel))
    m32 = Float64.(Float32.(mass))
    L_int = Nbody6Dynamics._internal_angular_momentum
    L_all = L_int(p32, v32, 1:N, m32)
    L_kept = L_int(p32, v32, keep, m32[keep])
    @test b.l_total[:, 1] ≈ L_all rtol = 1e-9
    @test b.l_removed[:, 2] ≈ L_all .- L_kept rtol = 1e-9
    @test b.l_removed[:, 3] ≈ L_all .- L_kept rtol = 1e-9
    @test maximum(abs, b.l_added) < 1e-12 * L0
    @test maximum(abs, b.l_stellar[:, 1:2]) < 1e-12 * L0
    @test all(iszero, b.l_remnant)
    @test all(b.l_scale .> norm.(eachcol(b.l_total)))

    # A star turned into a kicked remnant: named by an engine event, its change is its own term
    kicked = keep[length(keep) ÷ 2]   # a star at the median radius, so the kick carries angular momentum
    m4 = copy(m3)
    v4 = copy(vel[:, keep])
    q = findfirst(==(kicked), keep)
    m4[q] *= 0.1
    v4[3, q] += 50.0
    snap4 = _am_snapshot(m4, pos[:, keep], v4; t = 3.0, names = keep)
    events =
        [EngineEvent(; time_nb = 2.5, kind = :kick_full, interval = 3, line = 1, name1 = kicked)]
    bk = angular_momentum_budget(
        [snaps; snap4],
        [bsets; bound_set(snap4)],
        units;
        events,
        settings,
        n_min_class = 100,
    )
    @test maximum(abs, bk.residual) < 1e-8 * L0
    @test norm(bk.l_remnant[:, 4]) > 1e-4 * L0 && maximum(abs, bk.l_remnant[:, 1:3]) < 1e-12 * L0
    @test bk.l_stellar[:, 4] ≈ bk.l_stellar[:, 3] rtol = 1e-12
    # a formation without a kick event and a zero kick name the stars of the term as well
    for kind in (:remnant_formation, :kick_zero)
        bf = angular_momentum_budget(
            [snaps; snap4],
            [bsets; bound_set(snap4)],
            units;
            events = [EngineEvent(; time_nb = 2.5, kind, interval = 3, line = 1, name1 = kicked)],
            settings,
            n_min_class = 100,
        )
        @test bf.l_remnant == bk.l_remnant && bf.residual == bk.residual
    end
    # Without the event the same change lands in the residual
    bn = angular_momentum_budget([snaps; snap4], [bsets; bound_set(snap4)], units; settings)
    @test norm(bn.residual[:, 4]) > 1e-4 * L0 && maximum(abs, bn.l_remnant) < 1e-12 * L0
    m3f = Float64.(Float32.(m3))
    @test b.l_stellar[:, 3] ≈ L_kept .- L_int(p32, v32, keep, m3f) rtol = 1e-9

    # Elapsed relaxation times accumulate; the spin axis is the flip axis
    @test b.n_rh[:, 1] == [0.0, 0.0]
    @test all(b.n_rh[:, 2] .> 0) && all(b.n_rh[:, 3] .> b.n_rh[:, 2])
    @test b.n_rh[1, 3] < b.n_rh[2, 3]   # γ = 0.02 gives the longer t_rh
    @test all(b.axis[3, :] .> 0.99)
    @test all(isfinite, b.r_lagr) && all(b.r_lagr[1, :] .< b.r_lagr[2, :] .< b.r_lagr[3, :])
    # Maximal rotation inside every Lagrangian radius and in every populated class
    @test all(b.lambda_r_radius .> 0.5) && all(b.lambda_r_radius .> 3 .* b.lambda_r_radius_floor)
    @test sum(b.n_class[:, 1]) == length(bsets[1].stars)
    @test sum(b.l_z_class_fraction[:, 1]) ≈ 1 atol = 1e-9
    for c in 1:size(b.n_class, 1), k in 1:3
        if b.n_class[c, k] >= 100
            @test b.lambda_r_class[c, k] > 5 * b.lambda_r_class_floor[c, k]
        else
            @test isnan(b.lambda_r_class[c, k])
        end
    end
    @test b.class_edges == [0.5, 5.0]

    # Errors
    @test_throws ArgumentError angular_momentum_budget(Snapshot[], BoundSet[], units)
    @test_throws ArgumentError angular_momentum_budget(snaps, bsets[1:2], units)
    @test_throws ArgumentError angular_momentum_budget(snaps, bsets, units; fractions = (0.5, 0.1))
    @test_throws ArgumentError angular_momentum_budget(
        snaps,
        bsets,
        units;
        class_edges_solar = (5.0, 0.5),
    )
    @test_throws ArgumentError angular_momentum_budget(snaps, bsets, units; n_min_class = 1)

    # Writer
    mktempdir() do dir
        path = joinpath(dir, "angular_momentum.csv")
        @test write_angular_momentum(path, b) == path
        lines = readlines(path)
        @test length(lines) == 5
        @test startswith(lines[1], "# fractions=0.1;0.5;0.9 class_edges_solar=0.5;5")
        header = split(lines[2], ",")
        @test length(header) == 29 + 3 * 3 + 5 * 3 + 16   # then the sixteen channel columns
        @test header[1] == "time_nb" &&
              header[30] == "r_lagr_1" &&
              header[53] == "lambda_r_class_floor_3" &&
              header[54] == "l_removed_kick_x" &&
              header[end] == "n_removed_other"
        @test header[17:20] == ["l_remnant_x", "l_remnant_y", "l_remnant_z", "residual_x"]
        @test header[23] == "l_scale"
        @test all(l -> length(split(l, ",")) == length(header), lines[3:5])
    end
end

# Under a linearised tide the engine stores positions and velocities of the frame that rotates with the
# Galactic orbit about z: at time t a body at r with velocity v in the frame at rest is stored at
# r' = R_z(−Ω t) r with v' = R_z(−Ω t) v − Ω ẑ × r', and the header holds TIDAL(4) = 2Ω. The budget of such a
# series, told the class of the field, is the budget of the same model in the frame at rest.
@testset "angular_momentum_budget in the frame of a linearised tide" begin
    rng = StableRNG(2208)
    N = 3000
    Ω = 0.05
    mass = fill(1 / N, N)
    units = UnitScaling(1.0, 1000.0, 1.0, 1.0)
    settings = PostprocessConfig(; rotation_n_min = 500, rotation_n_null = 10)
    turn(a, φ) = vcat(
        (cos(φ) .* a[1, :] .- sin(φ) .* a[2, :])',
        (sin(φ) .* a[1, :] .+ cos(φ) .* a[2, :])',
        a[3, :]',
    )
    function stored(x, v, t)
        xs = turn(x, -Ω * t)
        vs = turn(v, -Ω * t)
        return xs, vcat((vs[1, :] .+ Ω .* xs[2, :])', (vs[2, :] .- Ω .* xs[1, :])', vs[3, :]')
    end
    # A model that rotates about an axis tilted against z, static in the frame at rest, with a
    # hundred stars removed in the second and third snapshot. Times up to half a turn of the frame
    pos, vel = Nbody6Dynamics.sample_plummer(N, 1.0; rng)
    lynden_bell_flip!(vel, pos, [1.0, 0.0, 1.0] ./ sqrt(2), 1.0; rng)
    r = vec(sqrt.(sum(abs2, pos; dims = 1)))
    keep = sortperm(r)[1:(N - 100)]
    times = (0.0, π / (2Ω), π / Ω)
    cols = (collect(1:N), keep, keep)
    at_rest = [
        _am_snapshot(
            mass[cols[k]],
            pos[:, cols[k]],
            vel[:, cols[k]];
            t = times[k],
            names = cols[k],
        ) for k in 1:3
    ]
    rotating = map(1:3) do k
        xs, vs = stored(pos[:, cols[k]], vel[:, cols[k]], times[k])
        _am_snapshot(mass[cols[k]], xs, vs; t = times[k], names = cols[k], tidal4 = 2Ω)
    end
    bsets = [bound_set(s) for s in at_rest]
    reference = angular_momentum_budget(at_rest, bsets, units; settings)
    b = angular_momentum_budget(rotating, bsets, units; settings, external_field = :linearised)
    @test b.external_field === :linearised && b.omega_frame ≈ Ω
    @test reference.external_field === :none && reference.omega_frame == 0.0
    # single-precision storage of the turned positions and velocities differs in the last digits
    for field in (:l_total, :l_removed, :l_bound, :axis, :residual)
        @test isapprox(getfield(b, field), getfield(reference, field); atol = 5e-6)
    end
    @test isapprox(b.l_scale, reference.l_scale; rtol = 1e-5)
    @test isapprox(b.lambda_r_radius, reference.lambda_r_radius; atol = 2e-3, nans = true)
    # the axis is tilted and fixed, and the budget closes: nothing is a torque here
    @test isapprox(reference.axis[:, 1], [1.0, 0.0, 1.0] ./ sqrt(2); atol = 0.05)
    @test isapprox(b.axis[:, 3], b.axis[:, 2]; atol = 1e-5)    # the same stars a quarter turn of the frame apart
    @test maximum(abs, b.residual) < 5e-6

    # The same series taken on its stored axes (a field without a frame of its own, the class :orbit):
    # at t = 0 the z angular momentum is lower by Ω Σ m ((x − c_x)² + (y − c_y)²), and the components
    # across z have turned by half a turn in the third snapshot
    as_stored = angular_momentum_budget(rotating, bsets, units; settings, external_field = :orbit)
    c = vec(sum(Float64.(Float32.(pos)) .* mass'; dims = 2))
    izz =
        sum(mass[i] * ((Float32(pos[1, i]) - c[1])^2 + (Float32(pos[2, i]) - c[2])^2) for i in 1:N)
    @test isapprox(as_stored.l_total[3, 1], reference.l_total[3, 1] - Ω * izz; atol = 5e-6)
    @test abs(as_stored.l_total[3, 1] - reference.l_total[3, 1]) > 100 * 5e-6
    @test as_stored.l_bound[1, 3] * reference.l_bound[1, 3] < 0
    @test as_stored.omega_frame == 0.0

    # A class that the headers contradict is refused: a run in a field passed without its class or
    # with a misspelt one, a linearised tide without the rotation of its frame
    @test_throws ArgumentError angular_momentum_budget(rotating, bsets, units; settings)
    @test_throws ArgumentError angular_momentum_budget(
        rotating,
        bsets,
        units;
        settings,
        external_field = :external,
    )
    @test_throws ArgumentError angular_momentum_budget(
        rotating,
        bsets,
        units;
        settings,
        external_field = :linearized,
    )
    @test_throws ArgumentError angular_momentum_budget(
        at_rest,
        bsets,
        units;
        settings,
        external_field = :linearised,
    )
    @test Nbody6Dynamics._frame_rotation(rotating[1], :linearised) ≈ Ω
    @test Nbody6Dynamics._frame_rotation(rotating[1], :orbit) == 0.0
    @test Nbody6Dynamics._frame_rotation(at_rest[1], :none) == 0.0
    @test_throws ArgumentError Nbody6Dynamics._frame_rotation(
        _am_snapshot(mass, pos, vel; tidal4 = NaN),
        :linearised,
    )

    # A model without rotation seen from the rotating frame: with the class of the field it has no
    # angular momentum beyond the noise of N stars; on the stored axes it "rotates" against the frame
    pos0, vel0 = Nbody6Dynamics.sample_plummer(N, 1.0; rng)
    xs0, vs0 = stored(pos0, vel0, 0.0)
    still = [_am_snapshot(mass, xs0, vs0; t = 0.0, tidal4 = 2Ω)]
    set0 = [bound_set(_am_snapshot(mass, pos0, vel0; t = 0.0))]
    with_field = angular_momentum_budget(still, set0, units; settings, external_field = :linearised)
    on_stored = angular_momentum_budget(still, set0, units; settings, external_field = :orbit)
    @test sqrt(sum(abs2, with_field.l_bound[:, 1])) / with_field.l_scale[1] < 0.05
    @test on_stored.axis[3, 1] < -0.9
    @test abs(on_stored.l_bound[3, 1]) > 3 * sqrt(sum(abs2, with_field.l_bound[:, 1]))

    # the file says which frame its vectors are in
    mktempdir() do dir
        first_line(budget) = readline(
            write_angular_momentum(joinpath(dir, "am_$(budget.external_field).csv"), budget),
        )
        @test occursin("external_field=linearised", first_line(b)) &&
              occursin("axes=nonrotating", first_line(b))
        @test occursin("external_field=none", first_line(reference)) &&
              occursin("axes=stored", first_line(reference))
    end
end

# The pipeline passes the class of the field it reads from the options echo of the log, and writes no
# budget for a series in a field when the log gives none.
@testset "angular-momentum stage of the pipeline for a run in a tide" begin
    rng = StableRNG(2212)
    N = 600
    Ω = 0.05
    pos, vel = Nbody6Dynamics.sample_plummer(N, 1.0; rng)
    lynden_bell_flip!(vel, pos, [0.0, 0.0, 1.0], 1.0; rng)
    mass = fill(1 / N, N)
    function write_run(dir; kz14)
        sim = joinpath(dir, "output")
        mkpath(sim)
        for (k, t) in enumerate((0.0, 1.0))
            c, s = cos(-Ω * t), sin(-Ω * t)
            x = vcat(
                (c .* pos[1, :] .- s .* pos[2, :])',
                (s .* pos[1, :] .+ c .* pos[2, :])',
                pos[3, :]',
            )
            w = vcat(
                (c .* vel[1, :] .- s .* vel[2, :])',
                (s .* vel[1, :] .+ c .* vel[2, :])',
                vel[3, :]',
            )
            w = vcat((w[1, :] .+ Ω .* x[2, :])', (w[2, :] .- Ω .* x[1, :])', w[3, :]')
            open(joinpath(sim, "conf.3_$(k - 1).00000"), "w") do io
                _write_fortran_record(io, Int32[N, 1, 1, 20])
                params = zeros(Float32, 20)
                params[1] = t
                params[3] = 1.0f0
                params[4] = 1000.0f0
                params[6] = Float32(2Ω)
                params[11] = 2.0f0
                params[12] = 1.0f0
                _write_fortran_record(io, params)
                for i in 1:N
                    buf = IOBuffer()
                    write(
                        buf,
                        Float32(mass[i]),
                        Float32.(x[:, i])...,
                        Float32.(w[:, i])...,
                        Int32(i),
                    )
                    _write_fortran_record(io, take!(buf))
                end
            end
        end
        options =
            kz14 === nothing ? "" :
            " OPTIONS\n " *
            join(1:50, " ") *
            "\n " *
            join((q == 14 ? kz14 : 0 for q in 1:50), " ") *
            "\n"
        write(
            joinpath(sim, "out1000"),
            options * " PHYSICAL SCALING:  R* = 1.000  M* = 1000.0  V* = 1.000  T* = 2.000\n",
        )
        return dir
    end
    stage(dir; keys...) = postprocess(
        Nbody6Config(
            InstallConfig(; enabled = false),
            BuildConfig(),
            SimulationConfig(; run_test = false),
            PostprocessConfig(;
                enabled = true,
                read_lagr = false,
                read_escapers = false,
                rotation_n_min = 100,
                rotation_n_null = 5,
                keys...,
            ),
            VisualizationConfig(; enabled = false),
            MergerPipelineConfig(),
        );
        run_dir = dir,
    )
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    # the options echo names the linearised tide: the budget is that of the model at rest
    tide = quiet(() -> stage(write_run(mktempdir(); kz14 = 1)))
    b = tide[:angular_momentum]
    @test b.external_field === :linearised && b.omega_frame ≈ Ω
    @test b.axis[3, 1] > 0.99 && isapprox(b.axis[:, 2], b.axis[:, 1]; atol = 1e-5)
    @test maximum(abs, b.residual) < 5e-6
    # The stage of the orientations on the same run, with two escapers: star 5, gone from no snapshot, along
    # +z, and the centre of mass of a pair of black holes named N₀ + 7, along −z. Columns of esc.11: TTOT …,
    # T[Myr], M, E, V, K*, NAME, PHI (written a quarter turn off), THETA
    dir = write_run(mktempdir(); kz14 = 1)
    esc(name, kstar, θ) =
        " 1.0 0.001 3.0 0.5 0.01 2.0 1.0 0.1 5.0 $kstar $name 135.0 $θ " * "0.0 "^14
    write(joinpath(dir, "output", "esc.11"), esc(5, 1, 90.0) * "\n" * esc(N + 7, 14, -90.0) * "\n")
    oriented = quiet() do
        return stage(dir; read_escapers = true, orientations = true, bound_spans = true)
    end
    directions = oriented[:escape_directions]
    @test [(r.name, r.pair) for r in directions] == [(5, false), (N + 7, true)]
    @test [r.k_axis for r in directions] == [2, 2] && [r.k_body for r in directions] == [2, 0]
    @test directions[1].cos_orbit ≈ 1 && directions[2].cos_orbit ≈ -1
    @test isapprox(directions[1].cos_spin, oriented[:angular_momentum].axis[3, 2]; rtol = 1e-6)
    @test length(oriented[:escape_direction_summary]) == 7
    # the spin of the model is along +z: the sense against the two axes is one
    @test directions[1].prograde == directions[1].prograde_orbit != 0
    # no stellar types, so that every bound pair is taken; the summary has both epochs
    @test [s.epoch for s in oriented[:binary_orientation_summary]] == [:first, :last]
    @test !isempty(oriented[:binary_orientations]) &&
          all(s -> s.n_pairs > 0, oriented[:binary_orientation_summary])
    # a log without the options echo: no budget, and a warning that says why
    silent = write_run(mktempdir(); kz14 = nothing)
    unknown = @test_logs (:warn, r"Angular-momentum budget skipped") match_mode = :any stage(silent)
    @test !haskey(unknown, :angular_momentum)
    # the same when the echo shows no field
    @test !haskey(quiet(() -> stage(write_run(mktempdir(); kz14 = 0))), :angular_momentum)
end
