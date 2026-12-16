# Engine regression suite on the CPU build (roadmap §4.2, item B6): the integrator's convergence
# order and momentum drift, an isolated binary on both KS paths, a Kozai–Lidov triple on the KS
# and merger paths, the start-up step of a cold system and the Pythagorean problem through the
# chain, each against its closed form or reference trajectory. The reference values and their
# tolerances come from the full measurements (longer spans, three seeds) behind this suite.
#
# Included by runtests.jl when NBODY6_BINARY_TESTS = 1. The engine is the AVX build under
# <NBODY6_BACKEND_ROOT>/backend/Nbody6PPGPU-beijing, or the one test_engine_gated.jl built
# (ENGINE_BUILD_BASE). About 30 s of engine time on two threads.

using StableRNGs: StableRNG
using LinearAlgebra: norm

include(joinpath(@__DIR__, "engine_regression_setup.jl"))

# Reference values from the full measurements. η ladder, Hermite scheme
# alone, N = 1024 to t = 2, ETAI/ETAR = (0.01, 0.02) f for f = 1/4, 1/2, 1. The order of the
# median interval error is 2 in theory; the full ladder (t = 4, three seeds) gives 2.03 ± 0.40
# over these rungs and 1.96–2.32 seed by seed, this configuration 2.15 ± 0.64: the band is the
# measured range widened by the fit's standard error. The bounds at f = 1 are twice to three times
# the largest value of the three seeds (energy 1.4×10⁻⁷, momentum 1.7×10⁻⁷, angular momentum
# 1.7×10⁻⁷).
const B6_ORDER_BAND = (1.4, 2.8)
const B6_EPS_BASELINE_MAX = 3.0e-7
const B6_DP_BASELINE_MAX = 5.0e-7
const B6_DL_BASELINE_MAX = 5.0e-7
# Kozai–Lidov triple, direct three-body integration (dimensionless units G = m = a_in = 1).
const B6_KOZAI = (e_max = 0.9107, t_max = 9052.0, period = 18110.0, e_min = 0.0990)
# Pythagorean problem at t = 100: the binary of masses 4 and 5 (BigFloat Vern9, 10⁻¹⁸ and 10⁻²²).
const B6_PYTHAGOREAN = (a = 0.5524949, e = 0.9887100)

"""The CPU engine binary of the backend the gated tests use, or `nothing`."""
function _b6_engine()
    base =
        isdefined(Main, :ENGINE_BUILD_BASE) ? Main.ENGINE_BUILD_BASE :
        get(ENV, "NBODY6_BACKEND_ROOT", "")
    isempty(base) && return nothing
    src = joinpath(base, "backend", "Nbody6PPGPU-beijing")
    isdir(joinpath(src, "build")) || return nothing
    try
        return Nbody6Dynamics._find_binary(
            src,
            "nbody6++",
            BuildConfig(; enable_gpu = false, enable_mpi = false),
        )
    catch err
        err isa ErrorException || rethrow()
        @info "engine regression suite skipped: no CPU build of nbody6++ under $src"
        return nothing
    end
end

@testset "Engine regression suite (binary-gated)" begin
    engine = _b6_engine()
    if engine === nothing
        @info "engine regression suite skipped: no backend (set NBODY6_BACKEND_ROOT)"
        @test_skip false
    else
        ER = EngineRegression
        work = mktempdir()
        t_suite = time()

        # 1 + 5. η ladder, Hermite scheme alone (no KS regularisation): the median interval error
        # follows η² (fourth-order Hermite with Aarseth's step, Δt ∝ η^{1/2}); momentum and angular
        # momentum drift with it (Ahmad–Cohen forces are not pairwise symmetric).
        @testset "η ladder: convergence order and momentum drift" begin
            mass, pos, vel = ER.plummer_model(1024, StableRNG(20261104))
            fs = [0.25, 0.5, 1.0]
            m = map(fs) do f
                dir = joinpath(work, "eta_f$(f)")
                ER.eta_ladder_input(dir, mass, pos, vel, f; span = 2.0, mode = :hermite)
                r = ER.run_engine(engine, dir; wall = 300)
                @test r.exit_code == 0 && r.ended && !r.halted
                ER.ladder_metrics(dir)
            end
            ε = [x.median_de for x in m]
            fit = ER.fit_order(fs, ε)
            @info "B6 η ladder: median |ΔE_k|/|E₀| $(ε), p = $(round(fit.p; digits = 2)) ± $(round(fit.σp; digits = 2)); ΔP/(Mσ) $([x.dP for x in m]); ΔL/(M r_h σ) $([x.dL for x in m])"
            @test all(x -> x.nksreg == 0, m)
            @test issorted(ε)
            @test B6_ORDER_BAND[1] ≤ fit.p ≤ B6_ORDER_BAND[2]
            @test ε[end] < B6_EPS_BASELINE_MAX
            @test m[end].dP < B6_DP_BASELINE_MAX && m[end].dL < B6_DL_BASELINE_MAX
            @test m[1].dP < m[end].dP && m[1].dL < m[end].dL
        end

        # 2. Isolated binary, e = 0.9, 10³ orbits: a and e (double-precision listings) are conserved
        # to round-off on both paths, the Runge–Lenz direction to the single-precision snapshots, and
        # the perturbed KS integration keeps the Kepler phase (the Stumpff KS step is exact for an
        # unperturbed Kepler orbit).
        @testset "Kepler binary, $(leg) KS path" for leg in (:perturbed, :unperturbed)
            mass, pos, vel, sys = ER.planted_binary(StableRNG(23))
            dir = joinpath(work, "binary_$(leg)")
            ER.binary_input(dir, mass, pos, vel, sys; leg)
            r = ER.run_engine(engine, dir; wall = 300)
            @test r.exit_code == 0 && r.ended && !r.halted
            ps = ER.pair_series(dir, 1, 2)
            keep = ps.t .≤ sys.span + 1e-12
            @test ps.missing_listings == 0 && count(keep) ≥ 64
            a = -sys.m^2 ./ (2 .* ps.eb[keep])
            @test maximum(abs, a ./ sys.a .- 1) < 1e-12
            @test maximum(abs, ps.e[keep] .- sys.e) < 1e-12
            snaps = filter(
                s -> Nbody6Dynamics.time_nb(s.header) ≤ sys.span + 1e-9,
                ER.snapshot_series(dir),
            )
            ω = map(snaps) do s
                Δx, Δv = ER.relative_state(s, 1, 2)
                el = ER.orbital_elements(sys.m, sys.m, Δx, Δv)
                atan(el.evec[2], el.evec[1])
            end
            @test maximum(abs, ω) < 1e-5
            ks = ER.step_counts(dir).ks
            if leg === :perturbed
                @test 40 < ks / sys.orbits < 100
                # Phase: mean anomaly from the position angle against n t, t on the output grid. A
                # snapshot taken while a background KS pair exists holds this pair's components at
                # an earlier time (7 of 65 in the full measurement), hence the median.
                dt = sys.span / 64
                δM = map(snaps) do s
                    t = floor(Nbody6Dynamics.time_nb(s.header) / dt) * dt
                    Δx, Δv = ER.relative_state(s, 1, 2)
                    el = ER.orbital_elements(sys.m, sys.m, Δx, Δv)
                    ν = atan(Δx[2], Δx[1]) - atan(el.evec[2], el.evec[1])
                    E = 2atan(sqrt((1 - sys.e) / (1 + sys.e)) * tan(ν / 2))
                    abs(rem2pi(E - sys.e * sin(E) - 2π * t / sys.P, RoundNearest)) / 2π
                end
                @test ER.median(δM) < 1e-5
                @test count(<(1e-4), δM) ≥ 0.8 * length(δM)
            else
                @test ks < sys.orbits / 10
            end
        end

        # 4. Kozai–Lidov triple (a_out/a_in = 15, i₀ = 75°, e₀ = 0.1). KS path: the reference
        # trajectory (direct three-body integration) reaches e_max = 0.9107 at t = 9052 and 27162,
        # e_min = 0.099 between. Merger path: the inner binary of a merger is a ghost whose
        # eccentricity does not evolve (no ECCMOD without KZ(27) = 2 and stellar radii).
        @testset "Kozai–Lidov triple" begin
            mass, pos, vel, sys = ER.kozai_triple(StableRNG(31))
            dir = joinpath(work, "kozai_ks")
            interval = 2.0^-8
            ER.kozai_input(dir, mass, pos, vel, sys; path = :ks, interval)
            r = ER.run_engine(engine, dir; wall = 300)
            @test r.exit_code == 0 && r.ended && !r.halted
            ps = ER.pair_series(dir, 1, 2)
            t = ps.t ./ sys.τ
            keep = t .≤ sys.t_units + 1
            t, e = t[keep], ps.e[keep]
            h = searchsortedfirst(t, sys.t_units / 2)
            k1, k2 = argmax(e[1:(h - 1)]), h - 1 + argmax(e[h:end])
            Δt = interval / sys.τ
            @test abs(e[k1] - B6_KOZAI.e_max) < 0.01 && abs(e[k2] - B6_KOZAI.e_max) < 0.01
            @test abs((t[k2] - t[k1]) / B6_KOZAI.period - 1) < 0.03
            @test abs(minimum(e[k1:k2]) - B6_KOZAI.e_min) < 0.01
            @test abs(t[k1] - B6_KOZAI.t_max) < 2Δt
            # The pair keeps its perturber from the start, so the first interval holds as many KS
            # steps as the later ones (before engine v2026.07.26 the largest body mass was reset at
            # the first adjustment, every perturber search of that interval found nothing, the
            # first interval held ~34 KS steps against ~2300 thereafter and e(t) lagged the
            # reference by one interval).
            sc = Int[]
            for l in eachline(joinpath(dir, "out.log"))
                k = findfirst("NSTEP(I,B,R,U)", l)
                k === nothing || push!(sc, parse(Int, split(l[(last(k) + 1):end])[4]))
            end
            @test sc[2] ≥ sc[3] / 2

            mdir = joinpath(work, "kozai_merger")
            msys = merge(sys, (; span = 2.0^-5))
            ER.kozai_input(mdir, mass, pos, vel, msys; path = :merger, interval)
            r = ER.run_engine(engine, mdir; wall = 300)
            @test r.exit_code == 0 && r.ended && !r.halted
            log = read(joinpath(mdir, "out.log"), String)
            @test count("NEW MERGER", log) == 1 && count("NEW CHAIN", log) == 0
            ein = Float64[]
            for f in filter(startswith("bdat.9_"), readdir(mdir))
                parse(Float64, f[8:end]) ≤ msys.span + 1e-12 || continue
                L = redirect_stderr(devnull) do
                    read_ks_pair_listing(joinpath(mdir, f))
                end
                k = findfirst(r -> r.name_cm < 0, L.records)
                k === nothing || push!(ein, L.records[k].eccentricity)
            end
            @test length(ein) ≥ 6 && maximum(ein) - minimum(ein) < 1e-8
            # over the same span the KS path has raised e by more than 0.01
            @test maximum(e[t .≤ msys.span / sys.τ]) - minimum(ein) > 0.01
        end

        # Start-up step of a cold system (the Pythagorean triple at rest, Hermite scheme only):
        # with the full start-up derivatives (KZ(40) = 1) and with the force-only start (KZ(40) = 0,
        # bounded by the free-fall scale of the neighbour sphere since engine v2026.07.26) the
        # triple's energy holds to 10⁻⁴ until the first close approach (before, a body at rest
        # under a constant force got the largest block step and the energy was off by 6 % at
        # t = 1.3).
        @testset "Start-up step of a cold triple, KZ(40) = $kz40" for kz40 in (1, 0)
            mass, pos, vel, sys = ER.pythagorean_triple(StableRNG(17))
            dir = joinpath(work, "cold_kz40_$(kz40)")
            ER.planted_input(
                dir,
                mass,
                pos,
                vel;
                span = 2.0^-6,
                interval = 2.0^-6,
                deltat = 2.0^-9,
                n_background = length(mass) - 3,
                rmin = 1.0e-8,
                kz = Dict(15 => 0, 40 => kz40),
            )
            r = ER.run_engine(engine, dir; wall = 120)
            @test r.exit_code == 0 && r.ended && !r.halted
            E0 = -769 / 60
            dE = [
                abs(ER.triple_energy(s, sys) / E0 - 1) for
                s in ER.snapshot_series(dir) if Nbody6Dynamics.time_nb(s.header) / sys.τ ≤ 1.3
            ]
            @test length(dE) ≥ 4
            @test maximum(dE) < 1e-4
        end

        # 3. Pythagorean problem (Szebehely & Peters 1967): mass 3 escapes, masses 4 and 5 form a
        # binary with a = 0.5525, e = 0.9887 (BigFloat reference, converged to 10⁻⁸; an initial
        # displacement of 10⁻⁶ already changes the escaper). The chain forms at t ≈ 0.16 (units of
        # the problem), returns eleven times and the engine then spins in its block loop with the
        # time frozen (engine v2026.07.26; before it, the chain was terminated at its small-step limit at t ≈ 0.37 and
        # restarted, after which the triple's centre of mass moved at ~10³ N-body velocity units
        # without an energy halt, and the internal motion ended in the published class with other
        # elements, a = 0.68, e = 0.67). Engine defect, roadmap 9.41: the completion and the
        # outcome are marked broken.
        @testset "Pythagorean problem through the chain" begin
            mass, pos, vel, sys = ER.pythagorean_triple(StableRNG(17))
            dir = joinpath(work, "pythagorean")
            ER.pythagorean_input(dir, mass, pos, vel, sys)
            r = ER.run_engine(engine, dir; wall = 60)
            snaps = ER.snapshot_series(dir)
            done =
                !r.timed_out &&
                !isempty(snaps) &&
                Nbody6Dynamics.time_nb(snaps[end].header) ≥ sys.span
            @test_broken done
            if done
                o = ER.triple_outcome(snaps[end], sys)
                @test o.escaper == 3 && o.pair == (4.0, 5.0) && o.E3 > 0
                @test_broken ER.triple_cm_speed(snaps[end], sys) < 1e-2
                @test_broken ER.energy_record(dir).abs_detot < 1e-4
                @test_broken abs(o.a / B6_PYTHAGOREAN.a - 1) < 0.05 &&
                             abs(o.e - B6_PYTHAGOREAN.e) < 0.005
            end
        end
        # Angular momentum of a run in the linearised tide (KZ(14) = 1). The engine integrates in the
        # frame that rotates with the Galactic orbit and prints its angular-momentum integral about z
        # with the term of that frame; the budget of the snapshots, told the class of the field, has
        # to give the same number at every output. A Plummer model of 512 stars with a virial radius
        # of 1 pc that rotates about an axis tilted against z, its velocities read by the engine as
        # those of the rotating frame, for one time unit.
        # The engine leaves the bodies beyond twice the tidal radius (22.6 here) out of its integral;
        # the stars beyond 8 are taken out of the model, so that it sums over every body as the
        # budget does.
        @testset "Angular momentum in the frame of a linearised tide" begin
            m_all, x_all, v_all = ER.plummer_model(512, StableRNG(1814))
            inner = findall(i -> sqrt(sum(abs2, view(x_all, :, i))) ≤ 8.0, 1:512)
            @test 500 ≤ length(inner) < 512
            mass = fill(1.0 / length(inner), length(inner))
            pos, vel = x_all[:, inner], v_all[:, inner]
            lynden_bell_flip!(vel, pos, [1.0, 0.0, 1.0] ./ sqrt(2), 1.0; rng = StableRNG(7))
            ER._to_centre_of_mass!(mass, pos, vel)
            dir = joinpath(work, "tide_frame")
            rmin = 12 * ER.PLUMMER_RH / 512
            ER.write_engine_input(
                dir,
                mass,
                pos,
                vel;
                tcrit = 1.0,
                dtadj = 0.25,
                deltat = 0.25,
                etai = 0.01,
                etar = 0.02,
                rmin = rmin,
                dtmin = 0.016 * sqrt(rmin^3 * 512),
                nnbopt = 50,
                rs0 = 0.4,
                kz = copy(ER.STARTUP_KZ),
                zmbar = 512.0 / length(inner),
                tidal = TidalSpec(; kz14 = 1),
            )
            r = ER.run_engine(engine, dir; wall = 300)
            @test !r.timed_out && r.ended && !r.halted
            az = ER.conserved_az(dir)
            snaps = ER.snapshot_series(dir)
            @test length(az) == length(snaps) == 5
            diag = read_diagnostics(joinpath(dir, "out.log"))
            @test tidal_mode(diag) === :linearised
            units = extract_scaling(diag)
            sets = [bound_set(s) for s in snaps]
            budget = angular_momentum_budget(snaps, sets, units; external_field = tidal_mode(diag))
            # the engine prints six decimals; the centre of mass stays at the origin over this span
            @test all(k -> abs(budget.l_total[3, k] - az[k]) < 2e-6, 1:5)
            # on the stored axes the number is another one: the term of the frame is not small here
            stored = angular_momentum_budget(snaps, sets, units; external_field = :orbit)
            @test all(k -> abs(stored.l_total[3, k] - az[k]) > 1e-3, 1:5)
            # the rotation of the frame as the engine's log gives it (TIDAL(4) = 2Ω)
            @test isapprox(budget.omega_frame, diag.tidal[4] / 2; rtol = 1e-6) &&
                  budget.omega_frame > 0
            # The angular momentum across z, about 0.16 here, keeps its direction in space over one
            # time unit but for the torque of the tide (a few 10⁻⁴). On axes that turn with the frame
            # it appears to turn back by Ω t, a residual of Ω t L⊥ ≈ 3×10⁻³; with the turn applied in
            # the wrong sense the residual would be twice that
            across(b, k) = hypot(b.residual[1, k], b.residual[2, k])
            l_perp = hypot(budget.l_total[1, 1], budget.l_total[2, 1])
            @test l_perp > 0.1
            @test across(budget, 5) < 1e-3
            @test isapprox(across(stored, 5), budget.omega_frame * 1.0 * l_perp; rtol = 0.25)
        end
        # Hand-off record of a compact pair (gwhand.47, engine tags from v2026.07.29): a pair of
        # black holes of 30 + 20 M☉ on a circular orbit with a Peters time of 1.6 time units, at
        # the centre of 256 stars of 1 M☉, flagged as black holes at the start. The engine writes
        # the rungs of its frequency ladder as the pair decays and one record at its coalescence
        # test, 25 Schwarzschild radii, a block step before the merger record of coll.13.
        # Every member of a merged hierarchy in the snapshots, under its own name. The systems are planted
        # in the centre of a cluster of bodies with different masses; escapers are kept and stellar
        # evolution is off, so that the names and the mass of every name are constants of the run
        @testset "Members of a planted hierarchy: $kind" for (kind, system, level, pairs) in (
            ("[B,S]", ((1.1, 0.9), 1.0), 1, [(1, 2)]),
            ("[B,B]", ((1.1, 0.9), (0.8, 1.2)), 1, [(1, 2), (3, 4)]),
            ("[[B,S],S]", (((1.1, 0.9), 1.0), 0.95), 2, [(1, 2)]),
            ("[[B,S],[B,S]]", (((1.1, 0.9), 1.0), ((0.8, 1.2), 1.05)), 2, [(1, 2), (3, 4)]),
        )
            if findfirst(codeunits("hiunfd_"), read(engine)) === nothing
                @info "hierarchy test skipped: the engine build (before v2026.07.32) has no HIUNFD"
                @test_skip false
            else
                rng = StableRNG(951)
                m, x, v, in_pair = ER.nested_system(system, 1.2e-5, 22.0)
                order = vcat(findall(in_pair), findall(!, in_pair))   # the engine's primordial pairs first
                mb, xb, vb = ER.plummer_model(240, rng)
                mb .*= 0.5 .+ rand(rng, 240)
                m .*= 5.0e-3
                mass = vcat(m[order], mb .* ((1 - sum(m)) / sum(mb)))
                pos, vel = hcat(x[:, order], xb), hcat(v[:, order] .* sqrt(5.0e-3), vb)
                ER._to_centre_of_mass!(mass, pos, vel)
                dir = joinpath(work, "hierarchy_$(length(m))_$(level)")
                ER.write_engine_input(
                    dir,
                    mass,
                    pos,
                    vel;
                    tcrit = 0.25,
                    dtadj = 0.125,
                    deltat = 2.0^-5,
                    etai = 0.02,
                    etar = 0.03,
                    rmin = 0.038,
                    dtmin = 1.0e-4,
                    nbin0 = count(in_pair) ÷ 2,
                    nnbopt = 40,
                    qe = 0.5,
                    kz = Dict(15 => 2, 18 => 1, 26 => 2, 30 => 1),
                )
                r = ER.run_engine(engine, dir; wall = 300, threads = 1)
                @test r.ended && !r.halted
                snaps = @test_logs min_level = Base.CoreLogging.Warn read_all_conf3(dir)
                @test length(snaps) == 9
                n0 = length(mass)
                # depth of a slot: the name of the centre of mass is lowered by 2 N₀ per level
                depth(s) = maximum(q -> q < 0 ? 1 + cld(-q - n0, 2n0) : 0, s.pair_name; init = 0)
                @test count(s -> depth(s) == level, snaps) ≥ 7
                @test all(s -> sort(Int.(s.name)) == 1:n0, snaps)
                @test all(s -> all(i -> s.mass[i] == Float32(mass[s.name[i]]), 1:n0), snaps)
                for s in snaps
                    place = Dict(Int(s.name[i]) => Float64.(s.pos[:, i]) for i in 1:n0)
                    inner, _ = Nbody6Dynamics._bpop_components(s, :ks, 6, 1, 0.1)
                    names = Set(minmax(Int(s.name[a]), Int(s.name[b])) for (a, b) in inner)
                    @test issubset(pairs, names)
                    # a pair of the axis 1.2e-5 and the eccentricity 0.4, in single precision near the origin
                    @test all(((a, b),) -> 6.0e-6 < norm(place[a] - place[b]) < 1.8e-5, pairs)
                    @test norm(sum(k -> mass[k] .* place[k], 1:n0)) < 1.0e-5
                end
            end
        end

        @testset "Hand-off record of a planted pair of black holes" begin
            # the routine's symbol is in the binary of a build that has it (the name of the file is
            # no contiguous text there: the compiler stores so short a constant in the code)
            if findfirst(codeunits("gwhand_"), read(engine)) === nothing
                @info "hand-off record test skipped: the engine build has no hand-off routine"
                @test_skip false
            else
                n_stars = 256
                m_total = n_stars + 50.0
                f = n_stars / m_total
                mb, xb, vb =
                    ER.background_cluster(n_stars, StableRNG(915); offset = [0.0, 0.0, 0.0])
                m1, m2 = 30.0 / m_total, 20.0 / m_total
                c_nb = 2.99792458e5 / (6.557e-2 * sqrt(m_total))
                a = (256 / 5 * m1 * m2 * (m1 + m2) / c_nb^5 * 1.6)^(1 / 4)
                dx, dv = ER.kepler_pair(m1, m2, a, 0.0)
                mass = vcat([m1, m2], f .* mb)
                pos = hcat(-(m2 / (m1 + m2)) .* dx, (m1 / (m1 + m2)) .* dx, xb)
                vel = hcat(-(m2 / (m1 + m2)) .* dv, (m1 / (m1 + m2)) .* dv, sqrt(f) .* vb)
                dir = joinpath(work, "handoff")
                mkpath(dir)
                rmin = 12 * ER.PLUMMER_RH / n_stars
                # input of a model with the pair of black holes as its first two bodies
                function write_planted(dir, mass, pos, vel, m_total, tcrit)
                    spec = Nbody6ParameterSpec(;
                        qe = 0.02,
                        etai = 0.01,
                        etar = 0.02,
                        etau = 0.1,
                        nnbopt = 30,
                        rs0 = 0.4,
                        rmin = rmin,
                        dtmin = 0.016 * sqrt(rmin^3 * length(mass)),
                        eclose = 1.0,
                        gmin = 1.0e-6,
                        gmax = 0.01,
                        preset = "baseline",
                        escapers = "keep",
                        checkpoint = true,
                        binary_physics = "full",
                        gw_recoil = "off",
                        bh_spin = "zero",
                        kz = Dict(40 => 1),
                    )
                    Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                        Nbody6Dynamics.write_dat10(joinpath(dir, "dat.10"), mass, pos, vel)
                        Nbody6Dynamics.generate_merger_inp(
                            joinpath(dir, "merger.inp"),
                            length(mass),
                            1.0,
                            m_total / length(mass);
                            nbody6 = spec,
                            stellar = StellarSpec(; kz19 = 3, dtplot = 0.25),
                            tcrit = tcrit,
                            dtadj = 0.25,
                            deltat = 0.25,
                            nbin0 = 1,
                            mass_bounds = (1.0, 30.0),
                            imbh = (route = :flag, names = [1, 2], dtbh_nb = 0.25),
                        )
                    end
                end
                write_planted(dir, mass, pos, vel, m_total, 2.0)
                # one thread: the test asserts an exact sequence of hand-offs, and two OpenMP threads do not
                # reproduce a run bit by bit
                r = ER.run_engine(engine, dir; wall = 600, threads = 1)
                # One assertion per way the run can fail, so that a log says which it was
                @test !r.timed_out
                @test r.ended
                @test !r.halted
                recs = read_gw_handoff(joinpath(dir, "gwhand.47"))
                @test [rec.rung for rec in recs] == [1, 2, 3, 4, 5, 0]
                @test handoff_kind.(recs) == [fill(:ladder, 5); :coalescence]
                @test all(
                    rec -> (rec.name1, rec.name2, rec.kstar1, rec.kstar2) == (1, 2, 14, 14),
                    recs,
                )
                scaling = extract_scaling(read_diagnostics(joinpath(dir, "out.log")))
                rows = gw_handoff_table(
                    recs;
                    tstar_myr = scaling.tscale,
                    rbar_pc = scaling.rbar,
                    zmbar_msun = scaling.zmbar,
                    vstar_kms = scaling.vstar,
                )
                @test isapprox(rows[end].m1_msun, 30.0; rtol = 1e-5) &&
                      isapprox(rows[end].m2_msun, 20.0; rtol = 1e-5)
                # the engine's coalescence test
                @test 24.9 < rows[end].q_peri_rs < 25.1 && rows[end].e < 1e-6
                # a rung is written at the first check above its frequency (the first rung is the
                # state at the start); the planted pair is checked once per unperturbed interval
                @test all(row -> row.f_rung_hz ≤ row.f22_hz, rows[1:5])
                @test all(row -> row.f22_hz < 1.02 * row.f_rung_hz, rows[2:5])
                @test !any(row -> row.repeated, rows)
                # the merger record follows within the block step
                merger = only(
                    c for c in read_collision_log(joinpath(dir, "coll.13")) if
                    (c.name1, c.name2) == (1, 2) || (c.name1, c.name2) == (2, 1)
                )
                @test 0 ≤ merger.time_nb - recs[end].time_nb < 1.0e-4

                # One merger, one record of the coalescence test. The same pair with e = 0.9 at its
                # apocentre and a pericentre of 10 Schwarzschild radii, with a star on a circle of
                # 20 apocentre distances about it, inside its perturber sphere: the test is met at
                # the first step, and the merger routine then takes the pair to its pericentre by KS
                # steps backwards in time, at each of which the test is met again (the engine prints
                # its line there each time). None of those steps may write a record
                m_total_p = n_stars + 50.0 + 1.0
                f_p = n_stars / m_total_p
                p1, p2 = 30.0 / m_total_p, 20.0 / m_total_p
                rs = 2 * (p1 + p2) / (2.99792458e5 / (6.557e-2 * sqrt(m_total_p)))^2
                a_p = 10 * rs / (1 - 0.9)
                apo = a_p * (1 + 0.9)
                dx_p = [apo, 0.0, 0.0]
                dv_p = [0.0, sqrt((p1 + p2) * (1 - 0.9) / apo), 0.0]
                d_star = 20 * apo
                mass_p = vcat([p1, p2, 1.0 / m_total_p], f_p .* mb)
                pos_p = hcat(
                    -(p2 / (p1 + p2)) .* dx_p,
                    (p1 / (p1 + p2)) .* dx_p,
                    [0.0, d_star, 0.0],
                    xb,
                )
                vel_p = hcat(
                    -(p2 / (p1 + p2)) .* dv_p,
                    (p1 / (p1 + p2)) .* dv_p,
                    [-sqrt((p1 + p2 + 1.0 / m_total_p) / d_star), 0.0, 0.0],
                    sqrt(f_p) .* vb,
                )
                dir_p = joinpath(work, "handoff_perturbed")
                mkpath(dir_p)
                write_planted(dir_p, mass_p, pos_p, vel_p, m_total_p, 0.5)
                r_p = ER.run_engine(engine, dir_p; wall = 600, threads = 1)
                @test !r_p.timed_out && r_p.ended && !r_p.halted
                recs_p = read_gw_handoff(joinpath(dir_p, "gwhand.47"))
                tests_p = [rec for rec in recs_p if handoff_kind(rec) === :coalescence]
                @test length(tests_p) == 1
                @test handoff_route(only(tests_p)) === :perturbed && only(tests_p).n_perturbers ≥ 1
                @test (only(tests_p).name1, only(tests_p).name2) == (1, 2)
                @test count(rec -> handoff_kind(rec) === :ladder, recs_p) ≤ 1
                # the backward steps were taken: the engine's line of the test, more than once
                @test count(
                    l -> occursin("GR KSINT COLL", l),
                    eachline(joinpath(dir_p, "out.log")),
                ) > 1
                @test count(
                    c -> Set((c.name1, c.name2)) == Set((1, 2)),
                    read_collision_log(joinpath(dir_p, "coll.13")),
                ) == 1
            end
        end
        @info "B6 engine regression suite: $(round(time() - t_suite; digits = 1)) s"
    end
end
