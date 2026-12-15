# Included by runtests.jl inside its top-level test set; the helpers and
# constants of that file are in scope.
#
# Departure of an IMBH from its cluster, stage 1 (`imbh_departure`): the rows
# beyond the radius and the summary. The scenarios are built from closed-form
# radial Kepler orbits about a frozen Plummer sample, so that the state of
# every row is known from the construction; the numbers of every row are
# compared with a second evaluation of the stated rule written here
# (`reference_rows`), which shares with the package the reference stars and the
# second inner component of a hierarchy slot and nothing else.

using StableRNGs: StableRNG

@testset "IMBH departure" begin
    nd = Nbody6Dynamics
    G = nd._G_PC_KMS2_MSUN
    # Units of the snapshots: the cluster has the mass 1 in N-body units
    M_unit = 4.0e3                               # [M☉]
    L_unit = 1.0                                 # [pc]
    V_unit = sqrt(G * M_unit / L_unit)           # [km/s]
    # 1 km/s in pc/Myr from the definitions: Julian year, IAU 2012 au, IAU 2015 parsec
    pc_myr_per_kms = (365.25 * 86400 * 1.0e6) / (149597870.7 * 648000 / π)
    T_unit = L_unit / (V_unit * pc_myr_per_kms)  # [Myr]
    Lh, Vh, Mh, Th = Float64.(Float32.((L_unit, V_unit, M_unit, T_unit)))
    function header(n, t)
        params = zeros(Float32, 20)
        params[1] = t
        params[3] = L_unit
        params[4] = M_unit
        params[11] = T_unit
        params[12] = V_unit
        return nd.SnapshotHeader(Int32(n), Int32(1), Int32(1), Int32(20), params)
    end

    # Frozen cluster: a Plummer sample of N equal stars, total mass 1, at rest as a whole
    N = 1200
    a_pl = 3π / 16
    rng = StableRNG(1014)
    pos_c, vel_c = nd.sample_plummer(N, a_pl; rng)
    m_c = fill(1.0 / N, N)
    pos_c .-= sum(pos_c .* m_c'; dims = 2)
    vel_c .-= sum(vel_c .* m_c'; dims = 2)
    r_h_model = 1.3048 * a_pl
    bh = N + 1                                   # name of the IMBH

    # A body of a snapshot: (name, mass, position, velocity)
    body(name, m, x, v) = (Int(name), Float64(m), collect(Float64, x), collect(Float64, v))
    cluster_bodies = [body(k, m_c[k], pos_c[:, k], vel_c[:, k]) for k in 1:N]
    # Snapshot at time t: `slots` are (first, second, pair name) of the pair listing, `singles` follow, then
    # the cluster stars
    function snap(t, singles; slots = Tuple[], cluster = cluster_bodies)
        bodies = vcat([[s[1], s[2]] for s in slots]..., singles, cluster)
        n = length(bodies)
        return nd.Snapshot(
            header(n, t),
            Int32[b[1] for b in bodies],
            Float32[b[2] for b in bodies],
            Float32.(reduce(hcat, [b[3] for b in bodies])),
            Float32.(reduce(hcat, [b[4] for b in bodies])),
            Float32[],
            Float32[],
            length(slots),
            Int32[s[3] for s in slots],
        )
    end

    # Radial Kepler motion about a point mass μ (G = 1): radius and outward speed against time
    # hyperbolic: r = a (cosh η − 1), t = √(a³/μ) (sinh η − η), a = μ / v_∞²
    function hyperbolic(μ, v_inf, r)
        a = μ / v_inf^2
        η = acosh(1 + r / a)
        return (; t = sqrt(a^3 / μ) * (sinh(η) - η), v = sqrt(v_inf^2 + 2μ / r))
    end
    # bound, outward leg: r = a (1 − cos η), t = √(a³/μ) (η − sin η), apocentre 2a
    function elliptic(μ, r_apo, r)
        a = r_apo / 2
        η = acos(1 - r / a)
        return (; t = sqrt(a^3 / μ) * (η - sin(η)), v = sqrt(2μ * (1 / r - 1 / r_apo)))
    end

    norm3(x) = sqrt(x[1]^2 + x[2]^2 + x[3]^2)

    # ------------------------------------------------------------------
    # Second evaluation of the rule (note of 2026-12-11, S2): per snapshot the quantities of a
    # row, then the intervals and the states. N-body units; converted where compared.
    # ------------------------------------------------------------------
    function reference_rows(snaps, name; field = :none, factor = 10.0, min_members = 10, kw...)
        pre = Any[]
        for (k, s) in enumerate(snaps)
            i = nd._imbh_index(s, name)
            if i == 0
                push!(pre, (; state = :absent))
                continue
            end
            ref = nd._imbh_reference_at(k, snaps, name; min_members, kw...)
            if !ref.usable
                push!(pre, (; state = :no_cluster))
                continue
            end
            n = length(s.mass)
            n_ks = 2 * s.npairs
            claimed = falses(n)
            units = Vector{Int}[]
            for p in 1:(s.npairs)
                cols = [c for c in (2p - 1, 2p) if s.mass[c] > 0]
                if !isempty(s.pair_name) && s.pair_name[p] < 0 && s.mass[2p - 1] > 0
                    j = nd._bpop_second_inner(s, p, n_ks, claimed)
                    j > 0 && (claimed[j] = true; push!(cols, j))
                end
                isempty(cols) || push!(units, cols)
            end
            for j in (n_ks + 1):n
                (s.mass[j] > 0 && !claimed[j]) && push!(units, [j])
            end
            m_of(cols) = sum(Float64(s.mass[c]) for c in cols)
            x_of(cols) =
                sum(Float64(s.mass[c]) .* Float64.(s.pos[:, c]) for c in cols) ./ m_of(cols)
            v_of(cols) =
                sum(Float64(s.mass[c]) .* Float64.(s.vel[:, c]) for c in cols) ./ m_of(cols)
            k0 = findfirst(u -> i in u, units)
            bcols = units[k0]
            mb, xb, vb = m_of(bcols), x_of(bcols), v_of(bcols)
            near(j) = norm3(Float64.(s.pos[:, j]) .- ref.centre) < 10 * ref.r_half
            B = ref.members
            F0 = [j for j in B if !(j in bcols) && s.mass[j] > 0 && near(j)]
            if length(F0) < min_members
                push!(pre, (; state = :no_cluster))
                continue
            end
            r_body = norm3(xb .- x_of(F0))
            v_body = norm3(vb .- v_of(F0))
            flags = (; in_pair = i ≤ n_ks, n_body = length(bcols))
            if r_body ≤ factor * ref.r_half
                push!(pre, (; state = :inside, r_body, v_body, r_half = ref.r_half, flags...))
                continue
            end
            M_b = sum(Float64(s.mass[j]) for j in B if !(j in bcols))
            r_lim = r_body * cbrt(mb / (2 * M_b))
            gunits = [k0]
            for (q, u) in enumerate(units)
                q == k0 && continue
                xu, vu, mu = x_of(u), v_of(u), m_of(u)
                d = norm3(xu .- xb)
                d < r_lim || continue
                spacing = eps(Float32) * max(maximum(abs, xu), maximum(abs, xb))
                (d < 8 * spacing || 0.5 * norm3(vu .- vb)^2 - (mb + mu) / d < 0) && push!(gunits, q)
            end
            gcols = reduce(vcat, units[gunits])
            mG, xG, vG = m_of(gcols), x_of(gcols), v_of(gcols)
            FG = [j for j in B if !(j in gcols) && s.mass[j] > 0 && near(j)]
            if length(FG) < min_members
                push!(pre, (; state = :no_cluster))
                continue
            end
            xF, vF = x_of(FG), v_of(FG)
            M_bG = sum(Float64(s.mass[j]) for j in B if !(j in gcols))
            r = norm3(xG .- xF)
            v = norm3(vG .- vF)
            r_H = r * cbrt(mG / (2 * M_bG))
            H = [q for q in eachindex(units) if !(q in gunits) && norm3(x_of(units[q]) .- xG) < r_H]
            key(q) = minimum(Int(s.name[c]) for c in units[q])
            f_of(q) = m_of(units[q]) / (mG + m_of(units[q]))
            # a unit whose smallest name is 0 cannot be matched between rows: its fraction counts in each
            frac = Dict(key(q) => f_of(q) for q in H if key(q) != 0)
            frac0 = sum((f_of(q) for q in H if key(q) == 0); init = 0.0)
            w = sum(
                m_of(units[q]) / (mG + m_of(units[q])) * norm3(v_of(units[q]) .- vG) for q in H;
                init = 0.0,
            )
            pot(cols) = sum(
                (d = norm3(Float64.(s.pos[:, j]) .- xG); d > 0 ? Float64(s.mass[j]) / d : 0.0)
                for j in cols;
                init = 0.0,
            )
            others = [j for j in 1:n if s.mass[j] > 0 && !(j in gcols)]
            bound_o = [j for j in B if !(j in gcols)]
            M_o = sum(Float64(s.mass[j]) for j in others)
            M_bin = sum(
                (Float64(s.mass[j]) for j in bound_o if norm3(Float64.(s.pos[:, j]) .- xF) < r);
                init = 0.0,
            )
            D = max((M_o + mG) / r, (1 + mG / M_o) * pot(others))
            S = min((M_bin + mG) / r, (1 + mG / M_bG) * pot(bound_o))
            push!(
                pre,
                (;
                    state = :beyond,
                    r_body,
                    v_body,
                    r_half = ref.r_half,
                    flags...,
                    kind = ref.kind,
                    r,
                    v,
                    w,
                    r_H,
                    frac,
                    frac0,
                    D,
                    S,
                    M_all = M_o + mG,
                    mG,
                    n_group = length(gcols),
                    n_units = length(gunits),
                    n_others = length(H),
                    names = sort!([Int(s.name[c]) for c in gcols]),
                    xG,
                    r_lim,
                    t = nd.time_nb(s.header),
                    frame = Dict(Int(s.name[j]) => j for j in FG if s.name[j] != 0),
                    snap = s,
                    Ei_p = 0.5 * max(0.0, v - w)^2 - D,
                    Ei_m = 0.5 * (v + w)^2 - S,
                    E_p = 0.5 * v^2 - D,
                ),
            )
        end
        beyond(k) = 1 ≤ k ≤ length(pre) && pre[k].state === :beyond
        same_kind(k) =
            beyond(k - 1) &&
            beyond(k) &&
            pre[k].kind === pre[k - 1].kind &&
            pre[k].kind in (:cluster, :remnant)
        function interval(k)
            (
                same_kind(k) &&
                pre[k].names == pre[k - 1].names &&
                !(0 in pre[k].names) &&
                pre[k].t > pre[k - 1].t
            ) || return nothing
            a, p = pre[k], pre[k - 1]
            common = [nm for nm in keys(a.frame) if haskey(p.frame, nm)]
            length(common) ≥ min_members || return nothing
            cm(q) = begin
                cols = [q.frame[nm] for nm in common]
                M = sum(Float64(q.snap.mass[c]) for c in cols)
                sum(Float64(q.snap.mass[c]) .* Float64.(q.snap.pos[:, c]) for c in cols) ./ M
            end
            dt = a.t - p.t
            u = norm3((a.xG .- cm(a)) .- (p.xG .- cm(p))) / dt
            f = merge(max, p.frac, a.frac)
            return (;
                u,
                w_u = (p.r_H + a.r_H) / dt * (sum(values(f); init = 0.0) + p.frac0 + a.frac0),
            )
        end
        rows = Any[]
        for k in eachindex(pre)
            a = pre[k]
            if a.state !== :beyond
                push!(rows, a)
                continue
            end
            iv = interval(k)
            E_u = iv === nothing ? NaN : 0.5 * (iv.u + iv.w_u)^2 - a.S
            E_d = NaN
            if iv !== nothing &&
               interval(k - 1) !== nothing &&
               pre[k - 2].r < pre[k - 1].r < a.r &&
               a.t - pre[k - 2].t < π * sqrt(pre[k - 1].r^3 / (8 * pre[k - 1].M_all))
                E_d = 0.5 * max(0.0, iv.u - iv.w_u)^2 - pre[k - 1].D
            end
            changed(j) = same_kind(j) && pre[j].names != pre[j - 1].names
            state, reason = if field !== :none
                (:undetermined, :external_field)
            elseif a.kind in (:host, :system)
                (:undetermined, :before_coalescence)
            elseif a.Ei_p > 0
                !isnan(E_d) ?
                (E_d > 0 ? (:departed, :none) : (:undetermined, :tests_disagree)) :
                (changed(k) || changed(k - 1)) ? (:undetermined, :group_changed) :
                (:undetermined, :no_displacement)
            elseif a.Ei_m < 0
                !isnan(E_u) ? (E_u < 0 ? (:bound, :none) : (:undetermined, :tests_disagree)) :
                changed(k) ? (:undetermined, :group_changed) : (:undetermined, :no_displacement)
            else
                (:undetermined, :marginal)
            end
            push!(
                rows,
                merge(
                    a,
                    (;
                        state,
                        reason,
                        E_u,
                        E_d,
                        u = iv === nothing ? NaN : iv.u,
                        w_u = iv === nothing ? NaN : iv.w_u,
                    ),
                ),
            )
        end
        return rows
    end

    # A row of the function against the second evaluation: state, reason and every number
    same(x, y; rtol = 1e-9) = (isnan(x) && isnan(y)) || isapprox(x, y; rtol, atol = 1e-12)
    function agrees(row, r)
        row.state === r.state || return false
        r.state in (:absent, :no_cluster) && return true
        ok =
            same(row.r_body_pc, r.r_body * Lh) &&
            same(row.v_body_kms, r.v_body * Vh) &&
            same(row.r_body_over_rh, r.r_body / r.r_half) &&
            same(row.r_half_pc, r.r_half * Lh) &&
            row.in_pair == r.in_pair &&
            row.n_body == r.n_body
        r.state === :inside &&
            return ok && isnan(row.r_group_pc) && isnan(row.e_inst_departed) && row.n_group == 0
        return ok &&
               row.state === r.state &&
               row.reason === r.reason &&
               same(row.r_group_pc, r.r * Lh) &&
               same(row.r_over_rh, r.r / r.r_half) &&
               same(row.v_group_kms, r.v * Vh) &&
               same(row.w_kms, r.w * Vh) &&
               same(row.r_lim_pc, r.r_lim * Lh) &&
               same(row.r_others_pc, r.r_H * Lh) &&
               row.n_group == r.n_group &&
               row.n_group_units == r.n_units &&
               row.n_others == r.n_others &&
               same(row.group_mass_msun, r.mG * Mh) &&
               same(row.v_esc_lo_kms, sqrt(2 * r.S) * Vh) &&
               same(row.v_esc_hi_kms, sqrt(2 * r.D) * Vh) &&
               same(row.e_inst_departed, r.Ei_p * Vh^2) &&
               same(row.e_inst_bound, r.Ei_m * Vh^2) &&
               same(row.e_plain_departed, r.E_p * Vh^2) &&
               same(row.u_kms, r.u * Vh) &&
               same(row.w_u_kms, r.w_u * Vh) &&
               same(row.e_disp_bound, r.E_u * Vh^2) &&
               same(row.e_disp_departed, r.E_d * Vh^2)
    end
    function check(snaps, name = bh; field = :none, beyond_factor = 10.0, kw...)
        out = nd.imbh_departure(snaps, name; external_field = field, beyond_factor, kw...)
        refs = reference_rows(snaps, name; field, factor = beyond_factor, kw...)
        @test length(out.rows) == length(snaps) == length(refs)
        @test all(agrees(out.rows[k], refs[k]) for k in eachindex(refs))
        @test [r.index for r in out.rows] == collect(eachindex(snaps))
        @test all(r.name == name && r.external_field === field for r in out.rows)
        return out
    end
    states(out) = [r.state for r in out.rows]
    reasons(out) = [r.reason for r in out.rows]

    # Radial series of a body of mass m along the direction e: one snapshot per radius, with the
    # times of the Kepler motion about the point mass 1 + m
    e_x = [1.0, 0.0, 0.0]
    function radial_series(
        m,
        radii,
        motion;
        direction = e_x,
        extra = (k, x, v, t) -> (Tuple[], Any[]),
    )
        μ = 1 + m
        snaps = nd.Snapshot[]
        for (k, r) in enumerate(radii)
            q = motion(μ, r)
            x, v = r .* direction, q.v .* direction
            slots, singles = extra(k, x, v, q.t)
            push!(snaps, snap(q.t, vcat([body(bh, m, x, v)], singles); slots))
        end
        return snaps
    end
    m_bh = 0.05
    μ_bh = 1 + m_bh
    r0 = 12 * r_h_model
    v_esc0 = sqrt(2μ_bh / r0)

    @testset "1. Departed, bound, disagreeing: radial orbits beyond the radius" begin
        # Hyperbolic with v_∞ = 0.5 v_esc(12 r_h), radii spaced by 10 %: the first two beyond rows have no
        # displacement test, the others are departed; v_∞ of the summary is that of the orbit up to the
        # difference between the direct sum and the point mass
        radii = [r0 * 1.1^k for k in 0:7]
        hyp = radial_series(m_bh, radii, (μ, r) -> hyperbolic(μ, 0.5 * v_esc0, r))
        out = check(hyp)
        @test states(out) == vcat(fill(:undetermined, 2), fill(:departed, 6))
        @test reasons(out)[1:2] == [:no_displacement, :no_displacement]
        @test all(r.n_group == 1 && r.n_others == 0 && r.w_kms == 0 for r in out.rows)
        s = out.summary
        @test s.departure_state === :departed && s.departed === true && s.departure_reason === :none
        @test s.t_beyond_myr ≈ out.rows[1].time_myr && s.t_concluded_myr ≈ out.rows[3].time_myr
        @test s.t_state_myr ≈ out.rows[end].time_myr &&
              s.n_rows_after_state == 0 &&
              s.n_reversals == 0
        @test s.v_infinity_kms ≈ 0.5 * v_esc0 * Vh rtol = 0.02
        @test s.t_left_lower_myr ≈
              out.rows[2].time_myr - out.rows[2].r_group_pc / (out.rows[2].u_kms * pc_myr_per_kms)
        @test s.t_left_lower_myr ≤ 0    # the orbit leaves the centre at t = 0
        @test (s.n_departed, s.n_undetermined, s.n_no_displacement, s.n_inside) == (6, 2, 2, 0)
        @test s.present_at_end && s.n_rows_after_end == 0 && s.external_field === :none
        # The displacement speed is the mean radial speed of the interval
        @test out.rows[4].u_kms ≈
              (radii[4] - radii[3]) / (hyp[4].header.params[1] - hyp[3].header.params[1]) * Vh rtol =
            1e-4

        # Bound: outward leg of a radial orbit with its apocentre at 20 r_h, from 12 r_h on
        r_apo = 20 * r_h_model
        radii_b = collect(range(12 * r_h_model, 18.5 * r_h_model; length = 8))
        bnd = radial_series(m_bh, radii_b, (μ, r) -> elliptic(μ, r_apo, r))
        out_b = check(bnd)
        @test states(out_b) == vcat(:undetermined, fill(:bound, 7))
        @test reasons(out_b)[1] === :no_displacement
        @test out_b.summary.departure_state === :bound && out_b.summary.departed === false
        @test out_b.summary.t_concluded_myr ≈ out_b.rows[2].time_myr
        @test isnan(out_b.summary.v_infinity_kms)

        # Two snapshots that open a series on either side of a passage through the centre (a = 10 r_h, at
        # ±14 r_h): the body is bound and the instantaneous test says so, but the chord over the interval
        # gives ½u² = 0.86 μ/a against a well of 0.71 μ/a
        a_orb = 10 * r_h_model
        r_x = 1.4 * a_orb
        q = elliptic(μ_bh, 2 * a_orb, r_x)
        period = 2π * sqrt(a_orb^3 / μ_bh)
        through = [
            snap(0.0, [body(bh, m_bh, -r_x .* e_x, q.v .* e_x)]),
            snap(2 * q.t, [body(bh, m_bh, r_x .* e_x, q.v .* e_x)]),
        ]
        @test 2 * q.t < period
        out_t = check(through)
        @test states(out_t) == [:undetermined, :undetermined]
        @test reasons(out_t) == [:no_displacement, :tests_disagree]
        @test out_t.rows[2].e_inst_bound < 0 < out_t.rows[2].e_disp_bound
        @test out_t.summary.departure_state === :undetermined && ismissing(out_t.summary.departed)
        @test out_t.summary.departure_reason === :tests_disagree

        # A snapshot that repeats the time of the one before it (the body moved on): no displacement is
        # formed over an interval of no duration
        repeated = vcat(
            hyp[1:3],
            [snap(nd.time_nb(hyp[3].header), [body(bh, m_bh, radii[4] .* e_x, zeros(3))])],
        )
        out_r = check(repeated)
        @test out_r.rows[4].state === :undetermined &&
              isnan(out_r.rows[4].u_kms) &&
              isnan(out_r.rows[4].e_disp_departed)
        # the body at rest in the last row (½v² − D < 0) overturns the departure of the row before
        @test out_r.rows[3].state === :departed && out_r.rows[4].e_plain_departed < 0
        @test out_r.summary.departure_state === :undetermined &&
              out_r.summary.departure_reason === :superseded &&
              ismissing(out_r.summary.departed)

        # An unbound body on its way in (the distance shrinks): the speed says unbound, the displacement
        # test of a departure needs a growing distance
        inward = [
            snap(t, [body(bh, m_bh, r .* e_x, -1.5 * sqrt(2 * μ_bh / r) .* e_x)]) for
            (t, r) in zip((0.0, 1.0, 2.0), (1.3 * r0, 1.2 * r0, 1.1 * r0))
        ]
        out_in = check(inward)
        @test states(out_in) == fill(:undetermined, 3)
        @test reasons(out_in) == fill(:no_displacement, 3)
        @test out_in.rows[3].e_inst_departed > 0 &&
              !isnan(out_in.rows[3].u_kms) &&
              isnan(out_in.rows[3].e_disp_departed)

        # An unbound body at three snapshots that span more than the free-fall time at the middle one
        # (8.1 against 5.8 √(r0³/μ)): the departure is not tested by displacement
        far = radial_series(m_bh, [r0, 3 * r0, 9 * r0], (μ, r) -> hyperbolic(μ, 0.5 * v_esc0, r))
        t_far = [nd.time_nb(s.header) for s in far]
        @test t_far[3] - t_far[1] > π * sqrt((3 * r0)^3 / (8 * μ_bh))
        out_far = check(far)
        @test states(out_far) == fill(:undetermined, 3)
        @test reasons(out_far) == fill(:no_displacement, 3)
        @test out_far.rows[3].e_inst_departed > 0 &&
              !isnan(out_far.rows[3].u_kms) &&
              isnan(out_far.rows[3].e_disp_departed)
        @test ismissing(out_far.summary.departed) &&
              out_far.summary.departure_reason === :no_displacement

        # A heavy body (m = 0.05 M) with the energy −0.5 m/r at 20 r_h, radii spaced by 2.5 %: bound
        r_ref = 20 * r_h_model
        r_apo_m = μ_bh * r_ref / (0.5 * m_bh)
        radii_m = [r_ref * 1.025^k for k in 0:5]
        out_m = check(radial_series(m_bh, radii_m, (μ, r) -> elliptic(μ, r_apo_m, r)))
        @test states(out_m) == vcat(:undetermined, fill(:bound, 5))
        @test all(r -> r.e_inst_bound < 0 && r.e_inst_departed < 0, out_m.rows)

        # A halo beyond the body. With the excess energy ½v_∞² = 0.04 μ/r the body departs from the cluster
        # alone; a shell of 0.2 M at 60 r_h holds it (M_shell/R = 1.4 × ½v_∞²), and no row says departed
        r_s = 18 * r_h_model
        v_s = sqrt(2 * μ_bh / r_s)
        radii_s = [r_s * 1.02^k for k in 0:6]
        slow_motion(μ, r) = hyperbolic(μ, 0.2 * v_s, r)
        alone = check(radial_series(m_bh, radii_s, slow_motion))
        @test states(alone) == vcat(fill(:undetermined, 2), fill(:departed, 5))
        # the same orbit sampled at radii spaced by 15 %: the mean speed over an interval falls short of
        # the escape speed at its start (μ/r × 0.07 against ½v_∞² = 0.04 μ/r), the two tests disagree
        coarse = check(radial_series(m_bh, [r_s * 1.15^k for k in 0:4], slow_motion))
        @test states(coarse) == fill(:undetermined, 5)
        @test reasons(coarse) == vcat(fill(:no_displacement, 2), fill(:tests_disagree, 3))
        @test all(r -> r.e_inst_departed > 0 && r.e_disp_departed < 0, coarse.rows[3:5])
        n_shell = 40
        R_shell = 60 * r_h_model
        golden = π * (3 - sqrt(5))
        heights = range(-1 + 1 / n_shell, 1 - 1 / n_shell; length = n_shell)
        shell = Any[
            body(
                N + 100 + j,
                0.2 / n_shell,
                R_shell .* [sqrt(1 - z^2) * cos(golden * j), sqrt(1 - z^2) * sin(golden * j), z],
                zeros(3),
            ) for (j, z) in enumerate(heights)
        ]
        @test 0.2 / R_shell > 0.5 * (0.2 * v_s)^2
        held = check(
            radial_series(m_bh, radii_s, slow_motion; extra = (k, x, v, t) -> (Tuple[], shell)),
        )
        @test all(==(:undetermined), states(held)) && all(==(:marginal), reasons(held))
        @test all(r -> r.e_inst_departed < 0 < r.e_inst_bound, held.rows)
        @test ismissing(held.summary.departed) && held.summary.departure_reason === :marginal
    end

    @testset "2. Inside rows, absent rows, a cluster that is none" begin
        # Inside: no verdict whatever the speed (ten times the escape speed at 3 r_h)
        fast = snap(
            0.0,
            [body(bh, m_bh, 3 * r_h_model .* e_x, 10 * sqrt(2μ_bh / (3 * r_h_model)) .* e_x)],
        )
        out = check([fast])
        r = only(out.rows)
        @test r.state === :inside &&
              r.reason === :none &&
              isnan(r.v_esc_lo_kms) &&
              isnan(r.e_inst_departed)
        @test r.r_body_over_rh < 10 && r.v_body_kms > 0
        s = out.summary
        @test s.departure_state === :inside &&
              ismissing(s.departed) &&
              s.departure_reason === :inside
        @test s.r_pc ≈ r.r_body_pc && s.v_kms ≈ r.v_body_kms && isnan(s.u_kms) && s.n_inside == 1
        # Absent: not in the snapshot; a massless entry
        none = snap(1.0, [])
        ghost = snap(2.0, [body(bh, 0.0, [1.0e6, 0, 0], zeros(3))])
        out_a = check([none, ghost])
        @test states(out_a) == [:absent, :absent]
        @test [r.absent_reason for r in out_a.rows] == [:not_in_snapshot, :no_position]
        @test out_a.summary.departure_state === :absent && !out_a.summary.present_at_end
        @test ismissing(out_a.summary.departed) && out_a.summary.n_absent == 2
        # No cluster: no bound sets given and none computed
        out_n = nd.imbh_departure([fast], bh; compute_bound_sets = false, external_field = :none)
        @test only(out_n.rows).state === :no_cluster &&
              out_n.summary.departure_state === :no_cluster
        @test out_n.summary.present_at_end
    end

    @testset "3. Field classes and arguments" begin
        radii = [r0 * 1.1^k for k in 0:4]
        hyp = radial_series(m_bh, radii, (μ, r) -> hyperbolic(μ, 0.5 * v_esc0, r))
        for field in (:linearised, :orbit, :external, :unknown)
            out = check(hyp; field)
            @test all(==(:undetermined), states(out)) && all(==(:external_field), reasons(out))
            @test ismissing(out.summary.departed) &&
                  out.summary.departure_reason === :external_field
            @test out.summary.n_external_field == 5 && out.summary.external_field === field
        end
        # the default class is :unknown
        @test all(r -> r.reason === :external_field, nd.imbh_departure(hyp, bh).rows)
        @test_throws ArgumentError nd.imbh_departure(hyp, bh; external_field = :tide)
        @test_throws ArgumentError nd.imbh_departure(hyp, bh; beyond_factor = 4.9)
        @test_throws ArgumentError nd.imbh_departure(hyp, bh; beyond_factor = NaN)
        @test_throws ArgumentError nd.imbh_departure(hyp, bh; min_members = 1)
        @test_throws ArgumentError nd.imbh_departure(
            hyp,
            bh;
            compute_bound_sets = false,
            min_members = 1,
        )
        @test_throws ArgumentError nd.imbh_departure(
            hyp,
            bh;
            bound_sets = [nd.bound_set(s) for s in hyp],
            min_members = 0,
        )
        @test_throws ArgumentError nd.imbh_departure(nd.Snapshot[], bh)
        @test_throws ArgumentError nd.imbh_departure(hyp, bh; imbh_names = [bh + 1])
        # a larger radius moves rows inside
        wide = check(hyp; beyond_factor = 14.0)
        @test states(wide)[1:2] == [:inside, :inside] && all(!=(:inside), states(wide)[3:5])
    end

    # Orthonormal directions across the orbit, for companions
    e_y = [0.0, 1.0, 0.0]
    e_z = [0.0, 0.0, 1.0]
    turn(φ) = cos(φ) .* e_y .+ sin(φ) .* e_z          # unit vector in the y-z plane
    turn_v(φ) = -sin(φ) .* e_y .+ cos(φ) .* e_z       # the direction of circular motion at that phase
    hyp_radii = [r0 * 1.1^k for k in 0:6]
    bound_radii = collect(range(12 * r_h_model, 17.5 * r_h_model; length = 7))
    hyp_motion(μ, r) = hyperbolic(μ, 0.5 * v_esc0, r)
    bound_motion(μ, r) = elliptic(μ, 20 * r_h_model, r)
    orbits = (("hyperbolic", hyp_radii, hyp_motion), ("bound", bound_radii, bound_motion))
    # states of a point mass on each orbit: two rows without a displacement test, then departed; one, then bound
    point_states = Dict(
        "hyperbolic" => vcat(fill(:undetermined, 2), fill(:departed, 5)),
        "bound" => vcat(:undetermined, fill(:bound, 6)),
    )

    @testset "4. Companions: units, members, margins" begin
        m_i, m_k = 0.05, 0.005                       # IMBH and companion; the pair has the mass μ − 1
        m_pair = m_i + m_k
        d = 1.0e-3                                   # separation of the pair
        v_rel = sqrt(m_pair / d)                     # circular relative speed
        for (label, radii, motion) in orbits
            point = radial_series(m_pair, radii, motion)
            ref_states = states(check(point))
            @test ref_states == point_states[label]
            # the two bodies of a circular pair about the centre of mass (x, v), at the phase of snapshot k
            function pair_bodies(k, x, v; n_i = bh, n_k = N + 2, stretch = 1.0)
                φ = 2π * (k - 1) / 8
                xi, vi =
                    x .- (m_k / m_pair) * d .* turn(φ), v .- (m_k / m_pair) * v_rel .* turn_v(φ)
                xk, vk = x .+ stretch * (m_i / m_pair) * d .* turn(φ),
                v .+ (m_i / m_pair) * v_rel .* turn_v(φ)
                return body(n_i, m_i, xi, vi), body(n_k, m_k, xk, vk)
            end
            # (a) the companion in the IMBH's KS slot: one body of two stars
            ks = nd.Snapshot[]
            single = nd.Snapshot[]
            for (k, r) in enumerate(radii)
                q = motion(1 + m_pair, r)
                b1, b2 = pair_bodies(k, r .* e_x, q.v .* e_x)
                push!(ks, snap(q.t, []; slots = [(b1, b2, N + 50)]))
                push!(single, snap(q.t, [b1, b2]))
            end
            out_ks = check(ks)
            @test states(out_ks) == ref_states
            @test all(
                r -> r.in_pair && !r.in_hierarchy && r.n_body == 2 && r.n_group == 2,
                out_ks.rows,
            )
            @test all(r -> r.n_group_units == 1 && r.n_others == 0, out_ks.rows)
            # (b) the same companion as a single: a member by its energy, the same states
            out_s = check(single)
            @test states(out_s) == ref_states
            @test all(
                r -> !r.in_pair && r.n_body == 1 && r.n_group == 2 && r.n_group_units == 2,
                out_s.rows,
            )
            @test [r.v_group_kms for r in out_s.rows] ≈ [r.v_group_kms for r in out_ks.rows] rtol = 1e-6
            # the IMBH alone carries the reflex of the pair, the group does not
            @test maximum(abs(r.v_body_kms - r.v_group_kms) for r in out_s.rows) >
                  0.05 * (m_k / m_pair) * v_rel * Vh
            # the result does not depend on the order of the stars
            flipped = [
                snap(
                    nd.time_nb(s.header),
                    reverse([
                        body(Int(s.name[j]), s.mass[j], s.pos[:, j], s.vel[:, j]) for j in 1:2
                    ]),
                ) for s in single
            ]
            out_f = check(flipped)
            @test states(out_f) == states(out_s)
            @test [r.r_group_pc for r in out_f.rows] ≈ [r.r_group_pc for r in out_s.rows]

            # (c) a hierarchy slot (the engine's name: minus the name of its first star): the IMBH as first
            #     inner component, the companion as second inner component among the singles, a third body
            #     as the slot's second star at ten times the inner separation
            m_o = 0.002
            m_tri = m_pair + m_o
            tri_point = radial_series(m_tri, radii, motion)
            tri_states = states(check(tri_point))
            @test tri_states == point_states[label]
            function triple(k, r, q, slot_name; n_i = bh, n_k = N + 2, n_o = N + 3, stretch = 1.0)
                φ = 2π * (k - 1) / 8
                x, v = r .* e_x, q.v .* e_x
                d_o = 10d
                v_o = sqrt(m_tri / d_o)
                x_in, v_in = x .- (m_o / m_tri) * d_o .* turn(φ / 3),
                v .- (m_o / m_tri) * v_o .* turn_v(φ / 3)
                b1, b2 = pair_bodies(k, x_in, v_in; n_i, n_k, stretch)
                b3 = body(
                    n_o,
                    m_o,
                    x .+ (m_pair / m_tri) * d_o .* turn(φ / 3),
                    v .+ (m_pair / m_tri) * v_o .* turn_v(φ / 3),
                )
                return snap(q.t, [b2]; slots = [(b1, b3, slot_name)])
            end
            hier = [triple(k, r, motion(1 + m_tri, r), -bh) for (k, r) in enumerate(radii)]
            out_h = check(hier)
            @test states(out_h) == tri_states
            @test all(
                r -> r.in_hierarchy && r.hierarchy_complete && r.in_pair && r.n_body == 3,
                out_h.rows,
            )
            # the slot of a hierarchy of a hierarchy claims no single: a body of two, the companion a
            # member by its energy, the same group and states
            deep = [
                triple(k, r, motion(1 + m_tri, r), -bh - 2 * (N + 10)) for
                (k, r) in enumerate(radii)
            ]
            out_d = check(deep)
            @test states(out_d) == tri_states
            @test all(
                r -> r.in_hierarchy && !r.hierarchy_complete && r.n_body == 2 && r.n_group == 3,
                out_d.rows,
            )
            # the IMBH as second inner component (a single that the slot claims) and as the outer body (the
            # slot's second star): the same body of three
            for (n_i, n_k, n_o) in ((N + 2, bh, N + 3), (N + 2, N + 3, bh))
                role = [
                    triple(k, r, motion(1 + m_tri, r), -n_i; n_i, n_k, n_o) for
                    (k, r) in enumerate(radii)
                ]
                out_r = check(role)
                @test states(out_r) == tri_states
                @test all(
                    r ->
                        r.in_hierarchy &&
                        r.hierarchy_complete &&
                        r.in_pair == (n_o == bh) &&
                        r.n_body == 3 &&
                        r.n_group == 3,
                    out_r.rows,
                )
            end
            # a first-level slot whose nearest single lies farther from its first star than the second star
            # does: no second inner component, a body of two
            apart = [
                triple(k, r, motion(1 + m_tri, r), -bh; stretch = 30.0) for
                (k, r) in enumerate(radii)
            ]
            out_w = check(apart)
            @test all(r -> r.in_hierarchy && !r.hierarchy_complete && r.n_body == 2, out_w.rows)

            # two singles each bound to the IMBH: both members, whatever the order of the stars
            two = nd.Snapshot[]
            two_permuted = nd.Snapshot[]
            for (k, r) in enumerate(radii)
                q = motion(1 + m_i, r)
                x, v = r .* e_x, q.v .* e_x
                i0 = body(bh, m_i, x, v)
                c1 = body(
                    N + 11,
                    0.002,
                    x .+ d .* turn(0.3 * k),
                    v .+ sqrt(m_i / d) .* turn_v(0.3 * k),
                )
                c2 = body(
                    N + 12,
                    0.002,
                    x .- 3 * d .* turn(0.7 * k),
                    v .- sqrt(m_i / (3 * d)) .* turn_v(0.7 * k),
                )
                push!(two, snap(q.t, [i0, c1, c2]))
                push!(two_permuted, snap(q.t, [c2, i0, c1]))
            end
            out_2 = check(two)
            out_p = check(two_permuted)
            @test all(
                r -> r.n_group == 3 && r.n_group_units == 3 && r.n_body == 1 && r.n_others == 0,
                out_2.rows,
            )
            @test states(out_p) == states(out_2) && reasons(out_p) == reasons(out_2)
            for f in (:r_group_pc, :v_group_kms, :group_mass_msun, :v_esc_lo_kms, :v_esc_hi_kms)
                @test [getfield(r, f) for r in out_p.rows] ≈ [getfield(r, f) for r in out_2.rows] rtol = 1e-6
            end
        end
    end

    @testset "5. Bodies near the group that are no members" begin
        m_p = 0.005
        # A passer: unbound against the body, half-way to r_H, across the orbit
        function with_passer(radii, motion, speed)
            radial_series(
                m_bh,
                radii,
                motion;
                extra = (k, x, v, t) -> begin
                    r = norm3(x)
                    r_H = r * cbrt(m_bh / 2)
                    (Tuple[], Any[body(N + 9, m_p, x .+ 0.5 * r_H .* e_y, v .+ speed .* e_z)])
                end,
            )
        end
        # A fast body (three times the escape speed at 12 r_h): the margins leave it departed
        fast_motion(μ, r) = hyperbolic(μ, sqrt(8) * v_esc0, r)
        base = check(radial_series(m_bh, hyp_radii, fast_motion))
        out = check(with_passer(hyp_radii, fast_motion, 0.6))
        @test states(out) == states(base) && count(==(:departed), states(out)) == 5
        @test all(r -> r.n_others == 1 && r.n_group == 1 && r.w_kms > 0, out.rows)
        @test all(r -> isnan(r.w_u_kms) || r.w_u_kms > 0, out.rows)
        @test out.summary.departed === true
        # the speed at infinity is that of the plain energy, without the margin
        @test out.summary.v_infinity_kms ≈ sqrt(2 * out.rows[end].e_plain_departed)
        @test out.rows[end].e_plain_departed > out.rows[end].e_inst_departed
        # The marginal orbit of test set 1 with the same passer: the displacement test fails by its margin
        slow = check(with_passer(hyp_radii, hyp_motion, 0.6))
        @test all(==(:undetermined), states(slow))
        @test all(r -> r.reason in (:no_displacement, :tests_disagree, :marginal), slow.rows)
        @test ismissing(slow.summary.departed)
        # A companion binary written as two singles (each fails the two-body test at the phase where its
        # inner velocity is across the outer one): no members, both in H, and no row with the conclusion
        # opposite to that of the point mass
        m_s = 0.0025
        d_b, d_o = 1.0e-4, 0.05
        m_all = m_bh + 2m_s
        v_int = sqrt(2m_s / d_b)
        v_out = sqrt(m_all / d_o)
        for (label, radii, motion) in orbits
            ref_states = states(check(radial_series(m_all, radii, motion)))
            @test ref_states == point_states[label]
            series = nd.Snapshot[]
            series_ks = nd.Snapshot[]
            for (k, r) in enumerate(radii)
                q = motion(1 + m_all, r)
                x, v = r .* e_x, q.v .* e_x
                xi, vi = x .- (2m_s / m_all) * d_o .* e_y, v .- (2m_s / m_all) * v_out .* e_z
                xc, vc = x .+ (m_bh / m_all) * d_o .* e_y, v .+ (m_bh / m_all) * v_out .* e_z
                s1 = body(N + 5, m_s, xc .+ 0.5 * d_b .* e_z, vc .+ 0.5 * v_int .* e_x)
                s2 = body(N + 6, m_s, xc .- 0.5 * d_b .* e_z, vc .- 0.5 * v_int .* e_x)
                push!(series, snap(q.t, [body(bh, m_bh, xi, vi), s1, s2]))
                push!(series_ks, snap(q.t, [body(bh, m_bh, xi, vi)]; slots = [(s1, s2, N + 60)]))
            end
            # the binary as a KS slot is one unit, bound to the IMBH: a member, the states of the point mass
            out_k = check(series_ks)
            @test states(out_k) == ref_states
            @test all(
                r -> r.n_group == 3 && r.n_group_units == 2 && r.n_others == 0 && !r.in_pair,
                out_k.rows,
            )
            out_b = check(series)
            @test all(r -> r.n_group == 1 && r.n_others == 2, out_b.rows)
            opposite = label == "hyperbolic" ? :bound : :departed
            @test all(
                k -> states(out_b)[k] in (ref_states[k], :undetermined),
                eachindex(ref_states),
            )
            @test !(opposite in states(out_b))
            # the margin covers the reflex of the IMBH about the barycentre of the three
            @test all(r -> r.w_kms ≥ (2m_s / m_all) * v_out * Vh, out_b.rows)
        end

        # A light body bound to a group of two, between the search radius of the members (about the IMBH)
        # and the Hill radius of the group: no member, counted near the group
        m_a = 0.03
        d_a = 1.0e-3
        v_a = sqrt(2 * m_a / d_a)
        for (label, radii, motion) in orbits
            function pair_at(k, r)
                q = motion(1 + 2 * m_a, r)
                φ = 2π * (k - 1) / 8
                x, v = r .* e_x, q.v .* e_x
                return (;
                    t = q.t,
                    x,
                    v,
                    first = body(bh, m_a, x .- 0.5 * d_a .* turn(φ), v .- 0.5 * v_a .* turn_v(φ)),
                    second = body(
                        N + 13,
                        m_a,
                        x .+ 0.5 * d_a .* turn(φ),
                        v .+ 0.5 * v_a .* turn_v(φ),
                    ),
                )
            end
            pairs = [pair_at(k, r) for (k, r) in enumerate(radii)]
            plain = check([snap(p.t, [p.first, p.second]) for p in pairs])
            @test all(r -> r.n_group == 2 && r.n_others == 0, plain.rows)
            @test all(r -> r.r_others_pc > 1.2 * r.r_lim_pc, plain.rows)
            third = nd.Snapshot[]
            for (k, p) in enumerate(pairs)
                d3 = 0.5 * (plain.rows[k].r_lim_pc + plain.rows[k].r_others_pc) / Lh
                dv = 0.5 * sqrt(2 * (2 * m_a + 0.001) / d3)
                light = body(N + 14, 0.001, p.x .+ d3 .* e_y, p.v .+ dv .* e_z)
                push!(third, snap(p.t, [p.first, p.second, light]))
            end
            out_3 = check(third)
            @test all(r -> r.n_group == 2 && r.n_others == 1 && r.w_kms > 0, out_3.rows)
            @test all(k -> states(out_3)[k] in (states(plain)[k], :undetermined), eachindex(pairs))
        end

        # A light companion that is bound to the IMBH at the first three snapshots and unbound afterwards:
        # the interval across the change and, for a departure, the one after it give no displacement test
        m_l = 1.0e-4
        d_l = 0.05
        v_l(k) = (k ≤ 3 ? 0.5 : 1.5) * sqrt(2 * (m_bh + m_l) / d_l)
        leaving(k, x, v, t) = (Tuple[], Any[body(N + 15, m_l, x .+ d_l .* e_y, v .+ v_l(k) .* e_z)])
        out_lh = check(radial_series(m_bh, hyp_radii, hyp_motion; extra = leaving))
        @test [r.n_group for r in out_lh.rows] == [2, 2, 2, 1, 1, 1, 1]
        @test states(out_lh) == [
            :undetermined,
            :undetermined,
            :departed,
            :undetermined,
            :undetermined,
            :departed,
            :departed,
        ]
        @test reasons(out_lh)[4:5] == [:group_changed, :group_changed]
        @test out_lh.summary.n_group_changed == 2 && out_lh.summary.departed === true
        @test out_lh.summary.t_concluded_myr ≈ out_lh.rows[3].time_myr
        out_lb = check(radial_series(m_bh, bound_radii, bound_motion; extra = leaving))
        @test states(out_lb) ==
              [:undetermined, :bound, :bound, :undetermined, :bound, :bound, :bound]
        @test reasons(out_lb)[4] === :group_changed

        # Coordinates at 1200 length units have the spacing 1.4e-4: a unit nearer than eight spacings is a
        # member whatever its velocity; at twenty spacings the two-body energy decides
        x_far = [1200.0, 0.0, 0.0]
        v_far = [0.1, 0.0, 0.0]
        spacing = eps(Float32) * 1200
        m_u = 0.001
        v_two(dy) = sqrt(2 * (m_bh + m_u) / dy)
        beside(dy, dv) = only(
            check([
                snap(
                    0.0,
                    [
                        body(bh, m_bh, x_far, v_far),
                        body(N + 7, m_u, x_far .+ dy .* e_y, v_far .+ dv .* e_z),
                    ],
                ),
            ]).rows,
        )
        @test beside(0.5 * spacing, 3 * v_two(0.5 * spacing)).n_group == 2
        @test beside(20 * spacing, 0.5 * v_two(20 * spacing)).n_group == 2
        unbound_beside = beside(20 * spacing, 2 * v_two(20 * spacing))
        @test unbound_beside.n_group == 1 && unbound_beside.n_others == 1
    end

    @testset "6. Summary: carrying a conclusion, gaps, reversals" begin
        hyp = radial_series(m_bh, [r0 * 1.1^k for k in 0:7], hyp_motion)
        bnd = radial_series(m_bh, bound_radii, bound_motion)
        t_of(s) = nd.time_nb(s.header)
        # A kick in the last interval of a bound excursion, at the fraction x of the interval: the last
        # snapshot is where the body gets with the bound speed for x Δt and 1.5 v_esc for the rest
        function kicked(x)
            s_prev = bnd[end]
            r_prev = bound_radii[end]
            v_prev = bound_motion(μ_bh, r_prev).v
            v_kick = 1.5 * sqrt(2μ_bh / r_prev)
            Δt = t_of(bnd[end]) - t_of(bnd[end - 1])
            r_new = r_prev + v_prev * x * Δt + v_kick * (1 - x) * Δt
            return vcat(
                bnd,
                [snap(t_of(s_prev) + Δt, [body(bh, m_bh, r_new .* e_x, v_kick .* e_x)])],
            )
        end
        late = check(kicked(0.75))
        @test states(late)[end] === :undetermined && reasons(late)[end] === :tests_disagree
        @test late.summary.departure_state === :undetermined &&
              late.summary.departure_reason === :superseded
        @test ismissing(late.summary.departed) && late.summary.n_rows_after_state == 1
        @test late.summary.t_state_myr ≈ late.rows[end - 1].time_myr &&
              isnan(late.summary.t_concluded_myr)
        early = check(kicked(0.25))
        @test states(early)[end] === :departed
        @test early.summary.departure_state === :departed && early.summary.departed === true
        @test early.summary.n_reversals == 1 &&
              early.summary.t_concluded_myr ≈ early.rows[end].time_myr

        # Departed rows followed by three rows with a passer near the group: those rows are undetermined by
        # their margins, the plain energy stays positive, and the conclusion is carried
        passer_from_6(k, x, v, t) =
            k < 6 ? (Tuple[], Any[]) :
            (
                Tuple[],
                Any[body(
                    N + 9,
                    0.005,
                    x .+ 0.5 * norm3(x) * cbrt(m_bh / 2) .* e_y,
                    v .+ 0.6 .* e_z,
                )],
            )
        carried =
            check(radial_series(m_bh, [r0 * 1.1^k for k in 0:7], hyp_motion; extra = passer_from_6))
        @test states(carried)[3:5] == fill(:departed, 3) &&
              all(==(:undetermined), states(carried)[6:8])
        @test all(r -> r.e_plain_departed > 0 && r.n_others == 1, carried.rows[6:8])
        sc = carried.summary
        @test sc.departure_state === :departed &&
              sc.departed === true &&
              sc.departure_reason === :none
        @test sc.t_state_myr ≈ carried.rows[5].time_myr && sc.n_rows_after_state == 3
        @test sc.t_concluded_myr ≈ carried.rows[3].time_myr && sc.n_reversals == 0
        @test sc.v_infinity_kms ≈ sqrt(2 * carried.rows[5].e_plain_departed)

        # The summary of constructed rows: two reversals, the conclusion dated from the last of them; a
        # later row beyond the radius that is not bound by its instantaneous energy supersedes it
        made(k, state; e_plain = NaN, e_bound = NaN) = nd.IMBHDepartureRow(;
            name = bh,
            time_myr = Float64(k),
            index = k,
            state,
            external_field = :none,
            e_plain_departed = e_plain,
            e_inst_bound = e_bound,
            r_group_pc = 100.0 + k,
            u_kms = 5.0,
        )
        seq = [
            made(1, :inside),
            made(2, :bound; e_bound = -1.0),
            made(3, :departed; e_plain = 1.0),
            made(4, :departed; e_plain = 1.0),
            made(5, :undetermined; e_plain = 1.0, e_bound = -1.0),
            made(6, :bound; e_bound = -1.0),
            made(7, :bound; e_bound = -1.0),
            made(8, :undetermined; e_plain = -1.0, e_bound = -0.5),
            made(9, :absent),
        ]
        sm = nd._departure_summary(seq, bh, :none)
        @test sm.departure_state === :bound && sm.departed === false
        @test sm.n_reversals == 2 && sm.t_concluded_myr == 6.0
        @test sm.t_state_myr == 7.0 && sm.t_beyond_myr == 2.0
        @test sm.n_rows_after_state == 2 && sm.n_rows_after_end == 1 && !sm.present_at_end
        @test sm.t_left_lower_myr ≈ 2.0 - 102.0 / (5.0 * pc_myr_per_kms)
        # a displacement speed of zero gives no time: the first positive one does
        seq0 = copy(seq)
        seq0[2] = nd.IMBHDepartureRow(;
            (f => getfield(seq[2], f) for f in fieldnames(nd.IMBHDepartureRow) if f != :u_kms)...,
            u_kms = 0.0,
        )
        @test nd._departure_summary(seq0, bh, :none).t_left_lower_myr ≈
              3.0 - 103.0 / (5.0 * pc_myr_per_kms)
        seq[8] = made(8, :undetermined; e_plain = -1.0, e_bound = 0.5)
        sm2 = nd._departure_summary(seq, bh, :none)
        @test sm2.departure_state === :undetermined &&
              sm2.departure_reason === :superseded &&
              isnan(sm2.t_concluded_myr)
        @test ismissing(sm2.departed) && sm2.t_state_myr == 7.0

        # One snapshot without the IMBH inside a departed stretch: the stretch goes on, no displacement
        # is formed across the gap; two such snapshots in succession end it
        gap1 = vcat(hyp[1:4], [snap(0.5 * (t_of(hyp[4]) + t_of(hyp[5])), [])], hyp[5:8])
        out1 = check(gap1)
        @test states(out1) == [
            :undetermined,
            :undetermined,
            :departed,
            :departed,
            :absent,
            :undetermined,
            :undetermined,
            :departed,
            :departed,
        ]
        @test reasons(out1)[6:7] == [:no_displacement, :no_displacement]
        @test out1.summary.departed === true && out1.summary.t_beyond_myr ≈ out1.rows[1].time_myr
        @test out1.summary.t_concluded_myr ≈ out1.rows[3].time_myr && out1.summary.n_absent == 1
        t_mid = t_of(hyp[4]) .+ (t_of(hyp[5]) - t_of(hyp[4])) .* [0.3, 0.6]
        gap2 = vcat(hyp[1:4], [snap(t_mid[1], []), snap(t_mid[2], [])], hyp[5:8])
        out2 = check(gap2)
        @test out2.summary.departed === true && out2.summary.t_beyond_myr ≈ out2.rows[7].time_myr
        @test out2.summary.t_concluded_myr ≈ out2.rows[9].time_myr

        # The last two snapshots without a usable reference: the summary rests on the row before them
        sets = nd.BoundSet[nd.bound_set(s) for s in hyp]
        gone = nd.BoundSet(Int[], Int[], 0, :dissolved, (NaN, NaN, NaN), 0.0, 0.0, Int[])
        sets[7] = gone
        sets[8] = gone
        out3 = check(hyp; bound_sets = sets)
        @test states(out3)[7:8] == [:no_cluster, :no_cluster]
        @test out3.summary.departed === true && out3.summary.n_rows_after_end == 2
        @test out3.summary.t_state_myr ≈ out3.rows[6].time_myr && out3.summary.present_at_end
        @test out3.summary.n_no_cluster == 2

        # Bound rows after departed ones (a series put together from two orbits, farther out and later):
        # one reversal, the summary is the later conclusion
        shift_r = hyp_radii[end] * 1.3
        late_bound = [
            snap(
                t_of(hyp[7]) +
                5.0 +
                2 * (bound_motion(μ_bh, r).t - bound_motion(μ_bh, bound_radii[1]).t),
                [
                    body(
                        bh,
                        m_bh,
                        (shift_r + (r - bound_radii[1])) .* e_x,
                        0.2 * bound_motion(μ_bh, r).v .* e_x,
                    ),
                ],
            ) for r in bound_radii[1:4]
        ]
        rev = check(vcat(hyp[1:7], late_bound))
        @test count(==(:departed), states(rev)) ≥ 3 && states(rev)[end] === :bound
        @test rev.summary.departure_state === :bound && rev.summary.departed === false
        @test rev.summary.n_reversals == 1
        k_first = findfirst(
            k -> all(s -> s !== :departed, states(rev)[k:end]) && states(rev)[k] === :bound,
            eachindex(rev.rows),
        )
        @test rev.summary.t_concluded_myr ≈ rev.rows[k_first].time_myr
    end

    @testset "8. A second IMBH, a frame star that crosses, reference kinds" begin
        radii = [r0 * 1.1^k for k in 0:6]
        t_of(s) = nd.time_nb(s.header)
        # A second IMBH bound inside the cluster, unbound inside r, and outside r: the states of the first
        # are those of the model in which the second is a star
        bh2 = N + 20
        placements = (
            (0.5 * r_h_model .* e_y, zeros(3)),
            (5 * r_h_model .* e_y, 3 * sqrt(2 / (5 * r_h_model)) .* e_y),
            (-2 * radii[end] .* e_x, zeros(3)),
        )
        for (x2, v2) in placements
            series = radial_series(
                m_bh,
                radii,
                hyp_motion;
                extra = (k, x, v, t) -> (Tuple[], Any[body(bh2, 0.02, x2, v2)]),
            )
            both = check(series; imbh_names = [bh, bh2])
            # the members of the reference hold the second IMBH where it is bound to the cluster
            x2 == placements[1][1] && @test any(
                j -> series[1].name[j] == bh2,
                nd._imbh_reference_at(1, series, bh; imbh_names = [bh, bh2]).members,
            )
            star = check(series)
            @test states(both) == states(star) && reasons(both) == reasons(star)
            @test states(star)[end] === :departed
        end

        # A member of 0.01 M that crosses ten half-mass radii between the third and the fourth snapshot:
        # the displacement is taken against the stars common to both frames and equals the constructed one
        base = check(radial_series(m_bh, radii, hyp_motion))
        r_h_ref = base.rows[1].r_half_pc / Lh
        crossing = radial_series(
            m_bh,
            radii,
            hyp_motion;
            extra = (k, x, v, t) -> (
                Tuple[],
                Any[body(N + 30, 0.01, (k ≤ 3 ? 9.6 : 10.4) * r_h_ref .* e_y, zeros(3))],
            ),
        )
        out_c = check(crossing)
        frames = [r.frame for r in reference_rows(crossing, bh)]
        @test haskey(frames[3], N + 30) && !haskey(frames[4], N + 30)
        @test out_c.rows[4].u_kms ≈
              (radii[4] - radii[3]) / (t_of(crossing[4]) - t_of(crossing[3])) * Vh rtol = 1e-4
        @test states(out_c) == states(base)

        # A uniform motion of the whole system leaves the rows as they are: the displacement is taken
        # relative to the frame stars
        v_sys = [0.3, -0.2, 0.1]
        moved(s) = nd.Snapshot(
            s.header,
            s.name,
            s.mass,
            Float32.(s.pos .+ v_sys .* t_of(s)),
            Float32.(s.vel .+ v_sys),
            s.rho,
            s.phi,
            s.npairs,
            s.pair_name,
        )
        series_7 = radial_series(m_bh, radii, hyp_motion)
        out_v = check(moved.(series_7))
        @test states(out_v) == states(base)
        @test [r.u_kms for r in out_v.rows[2:end]] ≈ [r.u_kms for r in base.rows[2:end]] rtol = 1e-4
        @test [r.v_group_kms for r in out_v.rows] ≈ [r.v_group_kms for r in base.rows] rtol = 1e-4

        # Reference kinds: before the coalescence of two clusters no verdict; an interval across the
        # change of kind gives no displacement
        ranges = [1:(N ÷ 2), (N ÷ 2 + 1):N]
        hyp8 = radial_series(m_bh, [r0 * 1.1^k for k in 0:7], hyp_motion)
        host_only = check(hyp8; cluster_ranges = ranges, host = 1)
        @test all(==(:before_coalescence), reasons(host_only)) &&
              all(r -> r.reference === :host, host_only.rows)
        @test ismissing(host_only.summary.departed) &&
              host_only.summary.departure_reason === :before_coalescence
        whole = check(hyp8; cluster_ranges = ranges)
        @test all(==(:before_coalescence), reasons(whole)) &&
              all(r -> r.reference === :system, whole.rows)
        merged = check(hyp8; cluster_ranges = ranges, host = 1, coalescence_index = 4)
        @test [r.reference for r in merged.rows] == vcat(fill(:host, 3), fill(:remnant, 5))
        @test reasons(merged)[1:5] == vcat(fill(:before_coalescence, 3), fill(:no_displacement, 2))
        @test states(merged)[6:8] == fill(:departed, 3)
        @test merged.summary.departed === true &&
              merged.summary.t_concluded_myr ≈ merged.rows[6].time_myr
        @test merged.summary.n_before_coalescence == 3
    end

    @testset "10. A departure that stands, distances, frames, unnamed stars, field class" begin
        radii = [r0 * 1.1^k for k in 0:6]
        plain = states(check(radial_series(m_bh, radii, hyp_motion)))
        @test plain == vcat(fill(:undetermined, 2), fill(:departed, 5))

        # A light passer within the tidal radius in the last row only, unbound to the body and fast: the
        # margin w = 0.091 × 5.5 v = 0.5 v puts ½(v − w)² below D, the row is marginal; the plain energy
        # ½v² − D stays positive (0.44/r), so the departure of the row before stands
        passer(k, x, v, t) =
            k == 7 ?
            (
                Tuple[],
                Any[body(N + 30, 0.005, x .+ 0.2 * norm3(x) .* e_y, v .+ 5.5 * norm3(v) .* e_y)],
            ) : (Tuple[], Any[])
        held = check(radial_series(m_bh, radii, hyp_motion; extra = passer))
        @test states(held)[1:6] == plain[1:6]
        @test states(held)[7] === :undetermined && reasons(held)[7] === :marginal
        r7 = held.rows[7]
        @test r7.n_others == 1 && r7.n_group == 1
        @test r7.e_inst_departed < 0 < r7.e_plain_departed
        @test held.summary.departure_state === :departed && held.summary.departed === true

        # A distance that falls and then rises (1.2, 1.1, 1.3 r0) at 1.5 times the escape speed: the
        # displacement test of a departure needs a distance that grows over the three rows
        fall_rise = [
            snap(t, [body(bh, m_bh, r .* e_x, 1.5 * sqrt(2μ_bh / r) .* e_x)]) for
            (t, r) in zip((0.0, 1.0, 2.0), (1.2 * r0, 1.1 * r0, 1.3 * r0))
        ]
        out_fr = check(fall_rise)
        @test reasons(out_fr) == fill(:no_displacement, 3)
        @test out_fr.rows[3].e_inst_departed > 0 &&
              !isnan(out_fr.rows[3].u_kms) &&
              isnan(out_fr.rows[3].e_disp_departed)

        # A companion bound to the body that lies inside 10 r_h of the centre while the body lies beyond:
        # it counts in the frame without the body and leaves the frame of the group
        near_pair = snap(
            0.0,
            [
                body(bh, m_bh, 11 * r_h_model .* e_x, zeros(3)),
                body(N + 40, 0.001, 9.5 * r_h_model .* e_x, zeros(3)),
            ],
        )
        ref_np = nd._imbh_reference_at(1, [near_pair], bh)
        i_c = findfirst(==(N + 40), near_pair.name)
        F0_np = [
            j for j in ref_np.members if near_pair.mass[j] > 0 &&
                near_pair.name[j] != bh &&
                norm3(Float64.(near_pair.pos[:, j]) .- ref_np.centre) < 10 * ref_np.r_half
        ]
        @test i_c in F0_np
        n_F0 = length(F0_np)
        enough = check([near_pair]; min_members = n_F0 - 1)
        @test only(states(enough)) === :undetermined && only(enough.rows).n_group == 2
        @test only(states(check([near_pair]; min_members = n_F0))) === :no_cluster

        # Massless partners in pair slots near the centre: members of the bound set, never frame stars
        slots_m = [
            (
                body(N + 60 + j, 1.0 / N, 0.3 .* [cos(j), sin(j), 0.0], zeros(3)),
                body(N + 80 + j, 0.0, 0.3 .* [cos(j), sin(j), 0.0] .+ 1.0e-4, zeros(3)),
                N + 60 + j,
            ) for j in 1:10
        ]
        massless = snap(0.0, [body(bh, m_bh, r0 .* e_x, zeros(3))]; slots = slots_m)
        ref_m = nd._imbh_reference_at(1, [massless], bh)
        @test count(j -> massless.mass[j] == 0, ref_m.members) == 10
        n_massive = count(
            j ->
                massless.mass[j] > 0 &&
                massless.name[j] != bh &&
                norm3(Float64.(massless.pos[:, j]) .- ref_m.centre) < 10 * ref_m.r_half,
            ref_m.members,
        )
        @test only(states(check([massless]; min_members = n_massive))) === :undetermined
        @test only(states(check([massless]; min_members = n_massive + 1))) === :no_cluster
        # inside the radius only the frame without the body decides between inside and no cluster
        massless_in = snap(0.0, [body(bh, m_bh, 3 * r_h_model .* e_x, zeros(3))]; slots = slots_m)
        ref_in = nd._imbh_reference_at(1, [massless_in], bh)
        n_in = count(
            j ->
                massless_in.mass[j] > 0 &&
                massless_in.name[j] != bh &&
                norm3(Float64.(massless_in.pos[:, j]) .- ref_in.centre) < 10 * ref_in.r_half,
            ref_in.members,
        )
        @test only(states(check([massless_in]; min_members = n_in))) === :inside
        @test only(states(check([massless_in]; min_members = n_in + 1))) === :no_cluster

        # Two light, fast units without a name (0) within the tidal radius in every row: each enters the
        # margin of the displacement in each row (four fractions over an interval), none is matched
        f0 = 0.001 / (m_bh + 0.001)
        twins(k, x, v, t) = (
            Tuple[],
            Any[
                body(0, 0.001, x .+ 0.1 * norm3(x) .* e_y, v .+ 3 * norm3(v) .* e_y),
                body(0, 0.001, x .- 0.1 * norm3(x) .* e_y, v .- 3 * norm3(v) .* e_y),
            ],
        )
        tw = radial_series(m_bh, radii, hyp_motion; extra = twins)
        out_tw = check(tw)
        @test all(r -> r.n_others == 2 && r.n_group == 1, out_tw.rows)
        for k in 2:length(tw)
            Δt = nd.time_nb(tw[k].header) - nd.time_nb(tw[k - 1].header)
            f_sum =
                out_tw.rows[k].w_u_kms / Vh * Δt /
                ((out_tw.rows[k - 1].r_others_pc + out_tw.rows[k].r_others_pc) / Lh)
            @test f_sum ≈ 4 * f0 rtol = 1e-6
        end

        # A member of the group without a name: no interval qualifies, every beyond row lacks the
        # displacement test
        unnamed_member(k, x, v, t) =
            (Tuple[], Any[body(0, 0.005, x .+ 1.0e-3 .* e_y, v .+ sqrt(0.055 / 1.0e-3) .* e_z)])
        out_um = check(radial_series(m_bh, radii, hyp_motion; extra = unnamed_member))
        @test all(r -> r.n_group == 2, out_um.rows)
        @test all(r -> isnan(r.u_kms), out_um.rows) && reasons(out_um) == fill(:no_displacement, 7)

        # Class of the field from the options echo: the static black hole of [merger.mbh] (KZ(44)) is
        # outside the snapshots
        diag(kz) =
            nd.DiagnosticsData(nd.AdjustRecord[], Dict{String,Float64}(), kz, (0.0, 0.0, 0.0, 0.0))
        with(n, pairs...) = (kz = zeros(Int, n); foreach(p -> kz[p[1]] = p[2], pairs); kz)
        @test nd._departure_field(nothing) === :unknown
        @test nd._departure_field(diag(Int[])) === :unknown
        @test nd._departure_field(diag(with(10))) === :unknown
        @test nd._departure_field(diag(with(50))) === :none
        @test nd._departure_field(diag(with(50, 44 => 1))) === :external
        @test nd._departure_field(diag(with(50, 14 => 1))) === :linearised
        @test nd._departure_field(diag(with(40, 14 => 3))) === :orbit
    end

    @testset "11. Rules that single mutations probe" begin
        t_of(s) = nd.time_nb(s.header)
        hyp = radial_series(m_bh, [r0 * 1.1^k for k in 0:7], hyp_motion)

        # A gap row after the last departed row carries no energy: the departure stands
        late_gap = vcat(hyp[1:6], [snap(0.5 * (t_of(hyp[6]) + t_of(hyp[7])), [])], hyp[7:8])
        out_lg = check(late_gap)
        @test states(out_lg)[6:7] == [:departed, :absent]
        @test reasons(out_lg)[8:9] == [:no_displacement, :no_displacement]
        @test out_lg.summary.departure_state === :departed && out_lg.summary.departed === true

        # A row without a usable reference inside the stretch is bridged as an absent row is
        lone = snap(
            0.5 * (t_of(hyp[4]) + t_of(hyp[5])),
            [body(bh, m_bh, 1.15 * r0 .* e_x, zeros(3))];
            cluster = Any[],
        )
        out_nc = check(vcat(hyp[1:4], [lone], hyp[5:8]))
        @test states(out_nc)[5] === :no_cluster
        @test out_nc.summary.t_beyond_myr ≈ out_nc.rows[1].time_myr

        # A distance that rises and then falls (1.1, 1.3, 1.2 r0): no displacement test of a departure
        rise_fall = [
            snap(t, [body(bh, m_bh, r .* e_x, 1.5 * sqrt(2μ_bh / r) .* e_x)]) for
            (t, r) in zip((0.0, 1.0, 2.0), (1.1 * r0, 1.3 * r0, 1.2 * r0))
        ]
        out_rf = check(rise_fall)
        @test reasons(out_rf) == fill(:no_displacement, 3) && isnan(out_rf.rows[3].e_disp_departed)

        # A span of three rows between half the free-fall time and the free-fall time: tested
        wide_span = radial_series(m_bh, [r0, 2 * r0, 4 * r0], hyp_motion)
        span = t_of(wide_span[3]) - t_of(wide_span[1])
        t_ff = π * sqrt((2 * r0)^3 / (8 * μ_bh))
        @test 0.5 * t_ff < span < t_ff
        @test states(check(wide_span))[3] === :departed

        # A field and a reference before the coalescence: the field is the first reason
        ranges = [1:(N ÷ 2), (N ÷ 2 + 1):N]
        @test all(
            ==(:external_field),
            reasons(check(hyp; cluster_ranges = ranges, host = 1, field = :linearised)),
        )

        # Binding branch: the group changed one interval earlier, the last interval has no duration;
        # the reason is the missing displacement, not the change
        m_k = 0.005
        v_rel = sqrt((m_bh + m_k) / 1.0e-3)
        pair_at(x, v) = (
            body(
                bh,
                m_bh,
                x .- (m_k / (m_bh + m_k)) * 1.0e-3 .* e_y,
                v .- (m_k / (m_bh + m_k)) * v_rel .* e_z,
            ),
            body(
                N + 7,
                m_k,
                x .+ (m_bh / (m_bh + m_k)) * 1.0e-3 .* e_y,
                v .+ (m_bh / (m_bh + m_k)) * v_rel .* e_z,
            ),
        )
        r_b = [12, 13, 14] .* r_h_model
        q_b = [bound_motion(1 + m_bh + m_k, r) for r in r_b]
        joined = [
            snap(q_b[1].t, [body(bh, m_bh, r_b[1] .* e_x, q_b[1].v .* e_x)]),
            snap(q_b[2].t, collect(pair_at(r_b[2] .* e_x, q_b[2].v .* e_x))),
            snap(q_b[2].t, collect(pair_at(r_b[3] .* e_x, q_b[3].v .* e_x))),
        ]
        out_j = check(joined)
        @test all(r -> r.e_inst_bound < 0, out_j.rows)
        @test reasons(out_j) == [:no_displacement, :group_changed, :no_displacement]

        # Frame stars renamed between two snapshots: five in common, no interval
        s2 = hyp[2]
        renamed = nd.Snapshot(
            s2.header,
            Int32[n == bh || n ≤ 5 ? n : n + 5000 for n in s2.name],
            s2.mass,
            s2.pos,
            s2.vel,
            s2.rho,
            s2.phi,
            s2.npairs,
            s2.pair_name,
        )
        @test !isnan(check(hyp[1:2]).rows[2].u_kms)
        out_rn = check([hyp[1], renamed])
        @test out_rn.rows[2].state === :undetermined && isnan(out_rn.rows[2].u_kms)

        # A passer whose mass rises, falls, and which leaves: the larger fraction of the two rows enters
        # w_u, also when it is that of the earlier row, and a unit of the earlier row alone counts
        m_pass = [0.002, 0.006, 0.004]
        grow(k, x, v, t) =
            k ≤ 3 ?
            (
                Tuple[],
                Any[body(N + 30, m_pass[k], x .+ 0.2 * norm3(x) .* e_y, v .+ 5 * norm3(v) .* e_y)],
            ) : (Tuple[], Any[])
        gs = radial_series(m_bh, [r0 * 1.1^k for k in 0:3], hyp_motion; extra = grow)
        out_g = check(gs)
        f_p(m) = m / (m_bh + m)
        for (k, f_expected) in zip(2:4, (f_p(0.006), f_p(0.006), f_p(0.004)))
            Δt = t_of(gs[k]) - t_of(gs[k - 1])
            f_sum =
                out_g.rows[k].w_u_kms / Vh * Δt /
                ((out_g.rows[k - 1].r_others_pc + out_g.rows[k].r_others_pc) / Lh)
            @test f_sum ≈ f_expected rtol = 1e-6
        end

        # A star without a name in the frame, elsewhere in the next snapshot: never a common star
        zero_star(k, x, v, t) =
            (Tuple[], Any[body(0, 1.0 / N, [0.0, k == 1 ? 0.2 : -0.2, 0.0], zeros(3))])
        zs = radial_series(m_bh, [r0, 1.1 * r0], hyp_motion; extra = zero_star)
        ref_z = nd._imbh_reference_at(1, zs, bh)
        n_named = count(
            j ->
                zs[1].mass[j] > 0 &&
                !(zs[1].name[j] in (bh, 0)) &&
                norm3(Float64.(zs[1].pos[:, j]) .- ref_z.centre) < 10 * ref_z.r_half,
            ref_z.members,
        )
        @test !isnan(check(zs; min_members = n_named).rows[2].u_kms)
        out_z = check(zs; min_members = n_named + 1)
        @test out_z.rows[2].state === :undetermined && isnan(out_z.rows[2].u_kms)

        # A companion inside 10 r_h and massless partners: the frame of the group counts massive stars
        slots_m = [
            (
                body(N + 60 + j, 1.0 / N, 0.3 .* [cos(j), sin(j), 0.0], zeros(3)),
                body(N + 80 + j, 0.0, 0.3 .* [cos(j), sin(j), 0.0] .+ 1.0e-4, zeros(3)),
                N + 60 + j,
            ) for j in 1:10
        ]
        np_m = snap(
            0.0,
            [
                body(bh, m_bh, 11 * r_h_model .* e_x, zeros(3)),
                body(N + 40, 0.001, 9.5 * r_h_model .* e_x, zeros(3)),
            ];
            slots = slots_m,
        )
        ref_np = nd._imbh_reference_at(1, [np_m], bh)
        n_F0 = count(
            j ->
                np_m.mass[j] > 0 &&
                np_m.name[j] != bh &&
                norm3(Float64.(np_m.pos[:, j]) .- ref_np.centre) < 10 * ref_np.r_half,
            ref_np.members,
        )
        @test only(states(check([np_m]; min_members = n_F0 - 1))) === :undetermined
        @test only(states(check([np_m]; min_members = n_F0))) === :no_cluster

        # The reference stars are massive: nine bound pairs of a star and a massless partner around an
        # IMBH make nine reference stars, not eighteen
        pairs9 = [
            (
                body(N + 100 + j, 0.1, 0.3 .* [cos(2π * j / 9), sin(2π * j / 9), 0.0], zeros(3)),
                body(
                    N + 120 + j,
                    0.0,
                    0.3 .* [cos(2π * j / 9), sin(2π * j / 9), 0.0] .+ 1.0e-4,
                    zeros(3),
                ),
                N + 100 + j,
            ) for j in 1:9
        ]
        small = snap(0.0, [body(bh, m_bh, zeros(3), zeros(3))]; slots = pairs9, cluster = Any[])
        ref9 = nd._imbh_reference_at(1, [small], bh; min_members = 9)
        @test ref9.usable &&
              length(ref9.stars) == 9 &&
              count(j -> small.mass[j] == 0, ref9.members) == 9
        @test !nd._imbh_reference_at(1, [small], bh; min_members = 10).usable
        @test only(nd.imbh_trajectory([small], bh; min_members = 9)).n_reference == 9

        # The spacing rule: an unbound unit at six spacings is a member, at ten it is not
        x_far = [1200.0, 0.0, 0.0]
        spacing = eps(Float32) * 1200
        v_two(dy) = sqrt(2 * (m_bh + 0.001) / dy)
        beside(dy) = only(
            check([
                snap(
                    0.0,
                    [
                        body(bh, m_bh, x_far, [0.1, 0.0, 0.0]),
                        body(
                            N + 7,
                            0.001,
                            x_far .+ dy .* e_y,
                            [0.1, 0.0, 0.0] .+ 3 * v_two(dy) .* e_z,
                        ),
                    ],
                ),
            ]).rows,
        )
        @test beside(6 * spacing).n_group == 2 && beside(10 * spacing).n_group == 1

        # The edge of the radius: at 9.95 r_h the row is inside
        probe = snap(0.0, [body(bh, m_bh, 50 * r_h_model .* e_x, zeros(3))])
        ref_p = nd._imbh_reference_at(1, [probe], bh)
        F0_p = [
            j for j in ref_p.members if probe.mass[j] > 0 &&
                probe.name[j] != bh &&
                norm3(Float64.(probe.pos[:, j]) .- ref_p.centre) < 10 * ref_p.r_half
        ]
        x_F0 =
            sum(Float64(probe.mass[j]) .* Float64.(probe.pos[:, j]) for j in F0_p) ./
            sum(Float64(probe.mass[j]) for j in F0_p)
        edge = only(
            check([snap(0.0, [body(bh, m_bh, x_F0 .+ 9.95 * ref_p.r_half .* e_x, zeros(3))])]).rows,
        )
        @test edge.state === :inside && 9.9 < edge.r_body_over_rh ≤ 10
    end

    @testset "9. Files" begin
        hyp = radial_series(m_bh, [r0 * 1.1^k for k in 0:4], hyp_motion)
        inside = snap(0.0, [body(bh, m_bh, 3 * r_h_model .* e_x, zeros(3))])
        out = nd.imbh_departure(vcat([inside], hyp), bh; external_field = :none)
        other = nd.imbh_departure(
            [snap(0.0, [])],
            bh + 1;
            imbh_names = [bh + 1],
            external_field = :none,
        )
        mktempdir() do dir
            path = nd.write_imbh_departure(
                joinpath(dir, "imbh_departure.csv"),
                [(bh, out.rows), (bh + 1, other.rows)],
            )
            lines = readlines(path)
            @test startswith(lines[1], "# imbh_name=$(bh);$(bh + 1) n_rows=7")
            header = split(lines[2], ',')
            @test header[1] == "imbh_name" && header[2:4] == ["time_myr", "index", "state"]
            @test header[(end - 4):end] == [
                "e_inst_departed",
                "e_inst_bound",
                "e_plain_departed",
                "e_disp_departed",
                "e_disp_bound",
            ]
            @test length(header) == fieldcount(nd.IMBHDepartureRow) && length(lines) == 9
            cell(line, name) = split(line, ',')[findfirst(==(name), header)]
            @test cell(lines[3], "state") == "inside" &&
                  cell(lines[3], "reason") == "" &&
                  cell(lines[3], "r_group_pc") == ""
            @test cell(lines[3], "in_pair") == "false" && cell(lines[3], "n_body") == "1"
            # the field class is written out also when there is no field
            @test cell(lines[3], "external_field") == "none"
            @test cell(lines[end - 1], "state") == "departed" &&
                  parse(Float64, cell(lines[end - 1], "e_disp_departed")) > 0
            @test cell(lines[end], "state") == "absent" &&
                  cell(lines[end], "absent_reason") == "not_in_snapshot"
            @test cell(lines[end], "imbh_name") == string(bh + 1)
            # an existing file is backed up, not overwritten
            nd.write_imbh_departure(path, [(bh, out.rows)])
            @test count(f -> startswith(f, "imbh_departure"), readdir(dir)) == 2
            spath = nd.write_imbh_departure_summary(
                joinpath(dir, "imbh_departure_summary.csv"),
                [out.summary, other.summary],
            )
            sl = readlines(spath)
            sh = split(sl[2], ',')
            @test startswith(sl[1], "# imbh_name=$(bh);$(bh + 1) n_imbh=2") && length(sl) == 4
            @test sh[1:4] == ["imbh_name", "departure_state", "departed", "departure_reason"] &&
                  sh[end] == "external_field"
            @test length(sh) == fieldcount(nd.IMBHDepartureSummary)
            scell(line, name) = split(line, ',')[findfirst(==(name), sh)]
            @test scell(sl[3], "departed") == "true" &&
                  scell(sl[3], "departure_state") == "departed"
            @test scell(sl[3], "external_field") == "none" && scell(sl[3], "departure_reason") == ""
            @test scell(sl[4], "departed") == "" &&
                  scell(sl[4], "departure_state") == "absent" &&
                  scell(sl[4], "r_pc") == ""
        end
        # the configuration key
        @test nd.PostprocessConfig().imbh_beyond_factor == 10.0
        for bad in ("4.0", "nan", "-1.0")
            mktempdir() do dir
                path = joinpath(dir, "bad.toml")
                write(
                    path,
                    "[install]\nenabled = false\n\n[postprocess]\nimbh_beyond_factor = $bad\n",
                )
                err = try
                    nd.load_config(path)
                    nothing
                catch e
                    e
                end
                @test err !== nothing && occursin("imbh_beyond_factor", sprint(showerror, err))
            end
        end
        mktempdir() do dir
            path = joinpath(dir, "ok.toml")
            write(path, "[install]\nenabled = false\n\n[postprocess]\nimbh_beyond_factor = 12.5\n")
            @test nd.load_config(path).postprocess.imbh_beyond_factor == 12.5
        end
    end
end
