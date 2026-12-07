# =============================================================================
# Gravitational-wave catalogues: compact binaries, escaped binaries, mergers
# =============================================================================
#
# Rows of the compact-binary, escaped-binary and GW-merger catalogues, built
# from the event log of the engine, the binary spans, bev.82 and coal.24. Each
# recorded orbit is carried forward along the Peters (1964, DOI
# 10.1103/PhysRev.136.B1224) track of orbit-averaged quadrupole radiation; the
# band residence is the interval between the crossings of the two band edges,
# which does not depend on the output cadence of the run.

# au per pc, and the engine's R☉ per au (bev.82 and sev.83 lengths; IAU 2012 au)
const _GWCAT_AU_PER_PC = 206264.806
const _GWCAT_RSUN_PER_AU = 1.495978707e13 / _ENGINE_RSUN_CM
# Hubble time [Myr]
const _GWCAT_T_HUBBLE_MYR = 13_800.0
# Default GW band and reference frequencies of f₂₂ [Hz]
const _GWCAT_BAND_HZ = (1.0e-4, 1.0e-1)
const _GWCAT_FREF_HZ = (1.0e-2, 10.0)
# K* of white dwarfs, neutron stars and black holes
const _GWCAT_COMPACT = 10:14
# GWEvent kinds of an applied Peters step (GR KSTIDE, GR KSINT2, GR TIDES)
const _GWCAT_PETERS_KINDS = (:gw_decay_step, :gw_ksint, :gw_tides)
# yr per Myr, s per day
const _GWCAT_YR_PER_MYR = 1.0e6
const _GWCAT_S_PER_DAY = 86_400.0
# Relative perturbation from which the engine applies no GW decay to a perturbed KS pair
const _GWCAT_GAMMA_NO_BRAKE = 0.1
# Lower edge of x = c²p/(GM) in the calibration of Tucker & Will (2021)
const _GWCAT_X_PN = 100.0
# Engine merger trigger: pericentre within 25 Schwarzschild radii
const _GWCAT_TRIGGER_RS = 25.0
# Interval [NB] before an escape searched for a GW recoil or a natal kick
const _GWCAT_KICK_WINDOW_NB = 1.0
# Relative tolerance of the esc.11 time against the escape time
const _GWCAT_ESC_RTOL = 2.0e-5
# Pair classes by the ranks (1 star, 2 WD, 3 NS, 4 BH) of the two components, higher rank first
const _GWCAT_PAIR_CLASSES =
    ((:star_star,), (:wd_star, :wdwd), (:ns_star, :nswd, :nsns), (:bh_star, :bhwd, :bhns, :bhbh))

# ---------------------------------------------------------------------------
# Pair classes
# ---------------------------------------------------------------------------

"""Rank of a component type: 4 BH, 3 NS, 2 WD, 1 non-compact star, 0 absent or out of range."""
function _gwcat_kstar_rank(k::Integer)::Int
    (k == KSTAR_ABSENT || k < 0 || k ≥ 15) && return 0
    k == 14 && return 4
    k == 13 && return 3
    k ≥ 10 && return 2
    return 1
end

"""Both component types are white dwarfs, neutron stars or black holes."""
_gwcat_compact(k1::Integer, k2::Integer)::Bool = k1 in _GWCAT_COMPACT && k2 in _GWCAT_COMPACT

"""
    pair_class(kstar1::Integer, kstar2::Integer) -> Symbol

Class of a pair from the stellar types K* of its components, independent of
their order: `:bhbh`, `:bhns`, `:nsns`, `:bhwd`, `:nswd`, `:wdwd` for two
compact components (BH: K* = 14, NS: 13, WD: 10–12), `:bh_star`, `:ns_star`,
`:wd_star` for a compact component with a star of K* ≤ 9, `:star_star` for
two stars, and `:unknown` when either type is [`KSTAR_ABSENT`](@ref),
negative or ≥ 15.

# Example
```julia
pair_class(13, 14)   # :bhns
pair_class(1, 11)    # :wd_star
```
"""
function pair_class(kstar1::Integer, kstar2::Integer)::Symbol
    r1 = _gwcat_kstar_rank(kstar1)
    r2 = _gwcat_kstar_rank(kstar2)
    (r1 == 0 || r2 == 0) && return :unknown
    return _GWCAT_PAIR_CLASSES[max(r1, r2)][min(r1, r2)]
end

# ---------------------------------------------------------------------------
# Peters track, band residence, state after GW decay
# ---------------------------------------------------------------------------

"""g(e) = e^{12/19}(1 + 121e²/304)^{870/2299}/(1 − e²), the shape of the Peters track a(e) = c₀ g(e)."""
_gwcat_peters_g(e::Float64)::Float64 =
    e^(12 / 19) * (1 + _GW_K * e^2)^(870 / 2299) / ((1 - e) * (1 + e))

"""
    peters_semi_major_axis(a0::Real, e0::Real, e::Real) -> Float64

Semi-major axis [au] at eccentricity `e` on the Peters (1964,
DOI 10.1103/PhysRev.136.B1224) track through the state (`a0` [au], `e0`),

    a(e) = a₀ g(e)/g(e₀),   g(e) = e^{12/19}(1 + 121e²/304)^{870/2299}/(1 − e²).

GW decay lowers e, so the track is defined for 0 ≤ e ≤ e₀; a circular state
(`e0 = 0`) admits only `e = 0` and returns `a0`, and `e = 0` from an eccentric
state returns 0 (coalescence). Throws an `ArgumentError` for `a0 ≤ 0`, `e0`
outside [0, 1), `e < 0` or `e > e0`.

# Example
```julia
peters_semi_major_axis(1.0, 0.9, 0.5)   # ≈ 0.163 au
```
"""
function peters_semi_major_axis(a0::Real, e0::Real, e::Real)::Float64
    a0 > 0 || throw(ArgumentError("semi-major axis must be positive, got a0 = $a0"))
    0 ≤ e0 < 1 || throw(ArgumentError("eccentricity must lie in [0, 1), got e0 = $e0"))
    0 ≤ e ≤ e0 || throw(ArgumentError("eccentricity must lie in [0, e0] = [0, $e0], got e = $e"))
    ε₀ = Float64(e0)
    ε₀ == 0.0 && return Float64(a0)
    return Float64(a0) * (_gwcat_peters_g(Float64(e)) / _gwcat_peters_g(ε₀))
end

"""
    _gwcat_time_to_frequency(m1, m2, a, e, f, definition)
        -> NamedTuple{(:e, :t_yr, :above, :reached)}

Eccentricity and time [yr] at which the GW frequency of `definition` reaches
`f` along the Peters track of a valid state, from
[`eccentricity_at_frequency`](@ref). `above`: the state is already at or above
`f`; `reached = false` when the root lies below the lower limit of that search.
`e` and `t_yr` are `NaN` in both cases.
"""
function _gwcat_time_to_frequency(
    m1::Real,
    m2::Real,
    a::Real,
    e::Real,
    f::Real,
    definition::Symbol,
)::@NamedTuple{e::Float64, t_yr::Float64, above::Bool, reached::Bool}
    r = try
        eccentricity_at_frequency(m1, m2, a, e, f; definition = definition)
    catch err
        # The orbit, f and the definition are validated by the callers: the only
        # remaining ArgumentError is a frequency not reached within the bisection limit.
        err isa ArgumentError || rethrow()
        return (e = NaN, t_yr = NaN, above = false, reached = false)
    end
    r.above_at_record && return (e = NaN, t_yr = NaN, above = true, reached = true)
    return (e = r.e, t_yr = r.time_to_ref_yr, above = false, reached = true)
end

"""
    band_residence(m1, m2, a0, e0, f_lo, f_hi; definition = :f22)
        -> NamedTuple{(:t_in_yr, :t_out_yr, :above_lo, :above_hi)}

Times [yr] from the state (`a0` [au], `e0`) of a binary of masses `m1`, `m2`
[M☉] at which its GW frequency of the given `definition` (see
[`gw_frequency`](@ref)) enters the band [`f_lo`, `f_hi`] [Hz] and leaves it,
under the Peters (1964) evolution.

The frequency rises monotonically along the track. The crossing of a
frequency f is found with [`eccentricity_at_frequency`](@ref), which returns
the eccentricity `e_f` there; with `a_f = a(e_f)` from
[`peters_semi_major_axis`](@ref), the crossing time is
`T(a₀, e₀) − T(a_f, e_f)` of [`gw_inspiral_time`](@ref). A circular state stays
circular, all definitions reduce to f₂₂ and `a_f = (GM/(πf)²)^{1/3}`.

Returns
- `t_in_yr`: time to `f_lo`, 0 when the state is already at or above it;
- `t_out_yr`: time to `f_hi`, 0 when the state is already above it, the
  coalescence time T(a₀, e₀) when `f_hi` is not reached before coalescence;
- `above_lo`, `above_hi`: the state is already at or above `f_lo`, `f_hi`.

The residence time in band is `t_out_yr − t_in_yr`. Throws an
`ArgumentError` for an invalid orbit, an unknown definition, `f_lo ≤ 0`,
`f_hi ≤ 0` or `f_lo ≥ f_hi`.

# Example
```julia
b = band_residence(30.0, 30.0, 0.1, 0.0, 1e-4, 1e-1)
b.t_out_yr - b.t_in_yr   # ≈ 4.14×10⁶ yr
```
"""
function band_residence(
    m1::Real,
    m2::Real,
    a0::Real,
    e0::Real,
    f_lo::Real,
    f_hi::Real;
    definition::Symbol = :f22,
)::NamedTuple{(:t_in_yr, :t_out_yr, :above_lo, :above_hi),Tuple{Float64,Float64,Bool,Bool}}
    _gw_check_binary(m1, m2, a0, e0)
    (f_lo > 0 && f_hi > 0) ||
        throw(ArgumentError("band edges must be positive, got f_lo = $f_lo, f_hi = $f_hi"))
    f_lo < f_hi || throw(ArgumentError("band requires f_lo < f_hi, got f_lo = $f_lo, f_hi = $f_hi"))
    # Validates the definition
    gw_frequency(m1, m2, a0, e0; definition = definition)
    t_coal = gw_inspiral_time(m1, m2, a0, e0)
    lo = _gwcat_time_to_frequency(m1, m2, a0, e0, f_lo, definition)
    hi = _gwcat_time_to_frequency(m1, m2, a0, e0, f_hi, definition)
    t_in = lo.above ? 0.0 : lo.reached ? lo.t_yr : t_coal
    t_out = hi.above ? 0.0 : hi.reached ? hi.t_yr : t_coal
    return (t_in_yr = t_in, t_out_yr = t_out, above_lo = lo.above, above_hi = hi.above)
end

"""
    eccentricity_after(m1, m2, a0, e0, Δt_yr) -> Tuple{Float64,Float64}

State `(a, e)` (a in au) of a binary of masses `m1`, `m2` [M☉], recorded at
(`a0` [au], `e0`), after `Δt_yr` [yr] of pure GW decay along the Peters
(1964) track; `(NaN, NaN)` when `Δt_yr` reaches the coalescence time
T(a₀, e₀) of [`gw_inspiral_time`](@ref).

The remaining time τ = T(a₀, e₀) − Δt equals T(a(e), e) for one e on the track,
an increasing function of e: it is found by bisection on [0, e₀] to a
relative tolerance of 10⁻¹⁰ in τ (at most 200 iterations), and
a = [`peters_semi_major_axis`](@ref)(a₀, e₀, e). A circular state decays as
a = a₀(τ/T(a₀, 0))^{1/4} with e = 0. Throws an `ArgumentError` for an invalid
orbit or `Δt_yr < 0`.

# Example
```julia
T = gw_inspiral_time(30.0, 30.0, 0.1, 0.9)
a, e = eccentricity_after(30.0, 30.0, 0.1, 0.9, 0.3T)   # gw_inspiral_time(30.0, 30.0, a, e) ≈ 0.7T
```
"""
function eccentricity_after(
    m1::Real,
    m2::Real,
    a0::Real,
    e0::Real,
    Δt_yr::Real,
)::Tuple{Float64,Float64}
    _gw_check_binary(m1, m2, a0, e0)
    Δt_yr ≥ 0 || throw(ArgumentError("elapsed time must be non-negative, got Δt_yr = $Δt_yr"))
    t_coal = gw_inspiral_time(m1, m2, a0, e0)
    Δt_yr ≥ t_coal && return (NaN, NaN)
    α₀ = Float64(a0)
    ε₀ = Float64(e0)
    Δt_yr == 0 && return (α₀, ε₀)
    τ = t_coal - Float64(Δt_yr)
    ε₀ == 0.0 && return (α₀ * (τ / t_coal)^0.25, 0.0)

    remaining(ε) = ε == 0.0 ? 0.0 : gw_inspiral_time(m1, m2, peters_semi_major_axis(α₀, ε₀, ε), ε)
    lo = 0.0
    hi = ε₀
    ε = ε₀
    for _ in 1:200
        ε = (lo + hi) / 2
        t = remaining(ε)
        abs(t - τ) ≤ 1.0e-10 * τ && break
        if t < τ
            lo = ε
        else
            hi = ε
        end
    end
    return (peters_semi_major_axis(α₀, ε₀, ε), ε)
end

# ---------------------------------------------------------------------------
# Derived quantities of one record
# ---------------------------------------------------------------------------

"""
    _gwcat_fdot_circular(mchirp_msun, f_hz) -> Float64

Orbit-averaged GW frequency derivative ḟ = (96/5)π^{8/3}(G𝓜/c³)^{5/3}f^{11/3}
[Hz s⁻¹] of a circular binary of chirp mass `mchirp_msun` [M☉] at GW
frequency `f_hz` (Robson et al. 2019, DOI 10.1088/1361-6382/ab1101).
"""
function _gwcat_fdot_circular(mchirp_msun::Real, f_hz::Real)::Float64
    t_m = _GW_G * Float64(mchirp_msun) * _GW_MSUN / _GW_C^3
    return 96 / 5 * π^(8 / 3) * t_m^(5 / 3) * Float64(f_hz)^(11 / 3)
end

"""Schwarzschild radius 2GM/c² [au] of a total mass `mtot_msun` [M☉]."""
_gwcat_schwarzschild_au(mtot_msun::Float64)::Float64 =
    2 * _GW_G * mtot_msun * _GW_MSUN / _GW_C^2 / _GW_AU

"""Positive finite masses, a positive finite semi-major axis and 0 ≤ e < 1."""
_gwcat_valid_orbit(m1::Float64, m2::Float64, a::Float64, e::Float64)::Bool =
    isfinite(m1) && isfinite(m2) && m1 > 0 && m2 > 0 && isfinite(a) && a > 0 && 0 ≤ e < 1

"""Mass ratio m₂/m₁, symmetric mass ratio, total and chirp mass; `NaN` for invalid masses."""
function _gwcat_mass_state(
    m1::Float64,
    m2::Float64,
)::@NamedTuple{q::Float64, eta::Float64, mtot_msun::Float64, mchirp_msun::Float64}
    (isfinite(m1) && isfinite(m2) && m1 > 0 && m2 > 0) ||
        return (q = NaN, eta = NaN, mtot_msun = NaN, mchirp_msun = NaN)
    mtot = m1 + m2
    return (q = m2 / m1, eta = m1 * m2 / mtot^2, mtot_msun = mtot, mchirp_msun = chirp_mass(m1, m2))
end

const _GWCAT_NO_ORBIT = (
    q_peri_au = NaN,
    period_d = NaN,
    f_orb_hz = NaN,
    f_gw22_hz = NaN,
    f_gw_peak_wen_hz = NaN,
    f_gw_peri_hz = NaN,
    fdot_gw22_hz_s = NaN,
    t_gw_circ_myr = NaN,
    t_gw_peters_myr = NaN,
    t_gw_mandel_myr = NaN,
    q_f_zwick = NaN,
    flag_pn_regime = false,
    amp_ldc22_kpc = NaN,
    h2_avg_kpc = NaN,
    hc2_kpc = NaN,
    snr_lisa_kpc = NaN,
)

"""Largest eccentricity and the f₂₂ range [Hz] for which the catalogues give a LISA SNR (the harmonic sum of more eccentric orbits is too long for every record; outside the range S_n is not modelled)."""
const _GWCAT_SNR_E_MAX = 0.99
const _GWCAT_SNR_F_RANGE = (1.0e-5, 1.0)

"""Orbit, frequencies, coalescence times and strains at 1 kpc of a record (masses M☉, a in au); `NaN` for an invalid orbit."""
function _gwcat_orbit_state(m1::Float64, m2::Float64, a::Float64, e::Float64)
    _gwcat_valid_orbit(m1, m2, a, e) || return _GWCAT_NO_ORBIT
    f_orb = orbital_frequency(m1, m2, a)
    f22 = gw_frequency(m1, m2, a, e; definition = :f22)
    gm = _GW_G * (m1 + m2) * _GW_MSUN
    p_m = a * _GW_AU * (1 - e) * (1 + e)
    # An orbit frequency that under- or overflows leaves the strains NaN
    strains = isfinite(f22) && f22 > 0
    return (
        q_peri_au = a * (1 - e),
        period_d = 1 / (f_orb * _GWCAT_S_PER_DAY),
        f_orb_hz = f_orb,
        f_gw22_hz = f22,
        f_gw_peak_wen_hz = gw_frequency(m1, m2, a, e; definition = :wen),
        f_gw_peri_hz = gw_frequency(m1, m2, a, e; definition = :peri),
        fdot_gw22_hz_s = _gwcat_fdot_circular(chirp_mass(m1, m2), f22) * gw_enhancement(e),
        t_gw_circ_myr = _gw_circular_time(m1, m2, a) / _GW_YR / _GWCAT_YR_PER_MYR,
        t_gw_peters_myr = gw_inspiral_time(m1, m2, a, e) / _GWCAT_YR_PER_MYR,
        t_gw_mandel_myr = gw_inspiral_time_mandel(m1, m2, a, e) / _GWCAT_YR_PER_MYR,
        q_f_zwick = gw_zwick_factor(m1, m2, a, e),
        flag_pn_regime = _GW_C^2 * p_m / gm < _GWCAT_X_PN,
        amp_ldc22_kpc = strains ? gw_amplitude_ldc(chirp_mass(m1, m2), f22) : NaN,
        h2_avg_kpc = strains ? gw_harmonic_strain(m1, m2, a, e, 2) : NaN,
        hc2_kpc = strains ? gw_characteristic_strain(m1, m2, a, e, 2) : NaN,
        snr_lisa_kpc = (
            strains && e ≤ _GWCAT_SNR_E_MAX && _GWCAT_SNR_F_RANGE[1] ≤ f22 ≤ _GWCAT_SNR_F_RANGE[2]
        ) ? gw_snr(m1, m2, a, e) : NaN,
    )
end

"""Eccentricities and times [Myr] at which f₂₂ reaches the two reference frequencies; `NaN` when unavailable."""
function _gwcat_reference(
    m1::Float64,
    m2::Float64,
    a::Float64,
    e::Float64,
    f_ref::NTuple{2,Float64},
)::@NamedTuple{e_lo::Float64, e_hi::Float64, t_lo_myr::Float64, t_hi_myr::Float64}
    _gwcat_valid_orbit(m1, m2, a, e) ||
        return (e_lo = NaN, e_hi = NaN, t_lo_myr = NaN, t_hi_myr = NaN)
    lo = _gwcat_time_to_frequency(m1, m2, a, e, f_ref[1], :f22)
    hi = _gwcat_time_to_frequency(m1, m2, a, e, f_ref[2], :f22)
    return (
        e_lo = lo.e,
        e_hi = hi.e,
        t_lo_myr = lo.t_yr / _GWCAT_YR_PER_MYR,
        t_hi_myr = hi.t_yr / _GWCAT_YR_PER_MYR,
    )
end

"""[`band_residence`](@ref) of f₂₂ in Myr; `NaN` and `false` for an invalid orbit."""
function _gwcat_band(
    m1::Float64,
    m2::Float64,
    a::Float64,
    e::Float64,
    band::NTuple{2,Float64},
)::@NamedTuple{t_in_myr::Float64, t_out_myr::Float64, above_lo::Bool, above_hi::Bool}
    _gwcat_valid_orbit(m1, m2, a, e) ||
        return (t_in_myr = NaN, t_out_myr = NaN, above_lo = false, above_hi = false)
    b = band_residence(m1, m2, a, e, band[1], band[2])
    return (
        t_in_myr = b.t_in_yr / _GWCAT_YR_PER_MYR,
        t_out_myr = b.t_out_yr / _GWCAT_YR_PER_MYR,
        above_lo = b.above_lo,
        above_hi = b.above_hi,
    )
end

# ---------------------------------------------------------------------------
# Lookups and argument checks
# ---------------------------------------------------------------------------

"""Unordered pair of names as `(min, max)`."""
_gwcat_key(n1::Integer, n2::Integer)::Tuple{Int,Int} =
    n1 < n2 ? (Int(n1), Int(n2)) : (Int(n2), Int(n1))

"""Spans by unordered pair of names."""
function _gwcat_span_index(
    spans::AbstractVector{BinarySpan},
)::Dict{Tuple{Int,Int},Vector{BinarySpan}}
    index = Dict{Tuple{Int,Int},Vector{BinarySpan}}()
    for s in spans
        push!(get!(() -> BinarySpan[], index, _gwcat_key(s.name1, s.name2)), s)
    end
    return index
end

"""First span of the pair with `t_form_nb ≤ t ≤ t_end_nb + tol`, `nothing` without one."""
function _gwcat_covering_span(
    index::Dict{Tuple{Int,Int},Vector{BinarySpan}},
    n1::Integer,
    n2::Integer,
    t::Float64,
    tol::Float64,
)::Union{Nothing,BinarySpan}
    key = _gwcat_key(n1, n2)
    haskey(index, key) || return nothing
    for s in index[key]
        s.t_form_nb ≤ t ≤ s.t_end_nb + tol && return s
    end
    return nothing
end

"""Times [NB] of the escape lines by unordered pair of names (pairs with a name 0 excluded)."""
function _gwcat_escape_times(log::BinaryEventLog)::Dict{Tuple{Int,Int},Vector{Float64}}
    times = Dict{Tuple{Int,Int},Vector{Float64}}()
    for ev in log.escape
        (ev.name1 != 0 && ev.name2 != 0) || continue
        push!(get!(() -> Float64[], times, _gwcat_key(ev.name1, ev.name2)), ev.time_nb)
    end
    return times
end

"""GW events of the given kinds by unordered pair of names (pairs with a name 0 excluded)."""
function _gwcat_gw_index(log::BinaryEventLog, kinds::Tuple)::Dict{Tuple{Int,Int},Vector{GWEvent}}
    index = Dict{Tuple{Int,Int},Vector{GWEvent}}()
    for ev in log.gw
        (ev.kind in kinds && ev.name1 != 0 && ev.name2 != 0) || continue
        push!(get!(() -> GWEvent[], index, _gwcat_key(ev.name1, ev.name2)), ev)
    end
    return index
end

function _gwcat_check_positive(x::Real, name::String, caller::String)
    (isfinite(x) && x > 0) || throw(ArgumentError("$caller: $name must be finite and > 0; got $x"))
    return nothing
end

function _gwcat_check_band(band, name::String, caller::String)::NTuple{2,Float64}
    length(band) == 2 || throw(ArgumentError("$caller: $name must hold two frequencies; got $band"))
    lo, hi = band
    (isfinite(lo) && isfinite(hi) && 0 < lo < hi) ||
        throw(ArgumentError("$caller: $name must satisfy 0 < lo < hi [Hz]; got $band"))
    return (Float64(lo), Float64(hi))
end

# ---------------------------------------------------------------------------
# Compact-binary catalogue
# ---------------------------------------------------------------------------

"""
    CompactBinaryRow

One record of a pair with two compact components (K* 10–14) in the
compact-binary catalogue, from [`compact_binary_catalogue`](@ref). Times in
Myr unless the suffix names another unit; `NaN`, `0` and `:none` mark unavailable
values. The GW quantities require a bound orbit with positive masses; all
times to frequency crossings are counted from the record.

| field | meaning | unit |
|---|---|---|
| `record_source` | `:gw_decay` (GR KSTIDE, GR KSINT2, GR TIDES lines), `:ns_bh_binary` (NS/BH BINARY line), `:bev82` (bev.82 record) | — |
| `time_nb`, `time_myr` | time of the record | NB, Myr |
| `name1`, `name2` | component names, `name1` the heavier | — |
| `kstar1`, `kstar2` | component types | — |
| `pair_class` | [`pair_class`](@ref) of the two types | — |
| `m1_msun`, `m2_msun` | component masses, m₁ ≥ m₂ | M☉ |
| `q`, `eta` | m₂/m₁ ≤ 1, m₁m₂/M² | — |
| `mtot_msun`, `mchirp_msun` | M = m₁ + m₂, chirp mass 𝓜 | M☉ |
| `a_au`, `e` | semi-major axis and eccentricity of the record | au, — |
| `q_peri_au` | pericentre a(1 − e) | au |
| `period_d` | Keplerian period 1/f_orb | d |
| `f_orb_hz` | orbital frequency | Hz |
| `f_gw22_hz`, `f_gw_peak_wen_hz`, `f_gw_peri_hz` | GW frequency, definitions `:f22`, `:wen`, `:peri` of [`gw_frequency`](@ref) | Hz |
| `fdot_gw22_hz_s` | (96/5)π^{8/3}(G𝓜/c³)^{5/3}f₂₂^{11/3} times [`gw_enhancement`](@ref)(e) | Hz s⁻¹ |
| `t_gw_circ_myr` | circular coalescence time at the same a | Myr |
| `t_gw_peters_myr`, `t_gw_mandel_myr` | coalescence time: Peters (1964) quadrature, Mandel (2021) fit | Myr |
| `q_f_zwick` | 1PN factor of [`gw_zwick_factor`](@ref) | — |
| `t_merge_abs_myr` | `time_myr + t_gw_peters_myr` | Myr |
| `merges_before_t_hubble` | `t_merge_abs_myr ≤ t_hubble_myr` | — |
| `tgr_engine_nb` | engine TGR = a/abs(ȧ) of a GW decay record | NB |
| `gamma_pert` | relative perturbation γ of the record | — |
| `e_at_fref_lo`, `e_at_fref_hi` | e when f₂₂ reaches the reference frequencies; `NaN` when already above or not reached | — |
| `t_to_fref_lo_myr`, `t_to_fref_hi_myr` | times to these crossings | Myr |
| `t_band_in_myr`, `t_band_out_myr` | times to the entry of f₂₂ into the band and to its exit ([`band_residence`](@ref)) | Myr |
| `above_band_lo`, `above_band_hi` | f₂₂ of the record already above the lower, the upper band edge | — |
| `channel` | `:ejected` (an escape line of the pair precedes the record), else `:primordial` or `:dynamical` by the covering span, `:none` without one | — |
| `span_origin` | `origin` of the covering [`BinarySpan`](@ref), `:none` without one | — |
| `flag_pn_regime` | x = c²a(1 − e²)/(GM) < 100, below the calibration of Tucker & Will (2021) | — |
| `flag_perturbed_no_brake` | γ ≥ 0.1: the engine applies no GW decay to the pair while perturbed | — |
| `record_kind` | the event kind of the record (`:gw_decay_step` for a GR KSTIDE line, `:gw_ksint`/`:gw_tides` for the decision lines, `:ks_new_compact`, `:bev82`) | — |
| `amp_ldc22_kpc` | LDC 22-mode amplitude [`gw_amplitude_ldc`](@ref)(𝓜, f₂₂) at 1 kpc | kpc |
| `h2_avg_kpc` | orientation-averaged strain of the n = 2 harmonic, [`gw_harmonic_strain`](@ref) at 1 kpc | kpc |
| `hc2_kpc` | characteristic strain of the n = 2 harmonic, [`gw_characteristic_strain`](@ref) at 1 kpc | kpc |
| `snr_lisa_kpc` | sky- and orientation-averaged LISA SNR over 4 yr with the Galactic confusion noise, [`gw_snr`](@ref) at 1 kpc | kpc |

The three strain columns and the SNR are distance-free products h × D (ρ × D)
with D in kpc: the value at a distance D is the stored one divided by D in kpc.
They are `NaN` where the orbit or the masses are not finite and positive; the
SNR also for e > 0.99 and for f₂₂ outside 10⁻⁵–1 Hz.

An application of the decay writes a decision line (GR KSINT2 or GR TIDES) and
the KSTIDE line at the same time with the same state: the decision line is
dropped when the KSTIDE line of the pair at that time is present, so that one
application gives one row (`decision_lines = true` keeps both).
"""
Base.@kwdef struct CompactBinaryRow
    record_source::Symbol
    record_kind::Symbol = :none
    time_nb::Float64
    time_myr::Float64
    name1::Int
    name2::Int
    kstar1::Int
    kstar2::Int
    pair_class::Symbol
    m1_msun::Float64
    m2_msun::Float64
    q::Float64
    eta::Float64
    mtot_msun::Float64
    mchirp_msun::Float64
    a_au::Float64
    e::Float64
    q_peri_au::Float64
    period_d::Float64
    f_orb_hz::Float64
    f_gw22_hz::Float64
    f_gw_peak_wen_hz::Float64
    f_gw_peri_hz::Float64
    fdot_gw22_hz_s::Float64
    t_gw_circ_myr::Float64
    t_gw_peters_myr::Float64
    t_gw_mandel_myr::Float64
    q_f_zwick::Float64
    t_merge_abs_myr::Float64
    merges_before_t_hubble::Bool
    tgr_engine_nb::Float64
    gamma_pert::Float64
    e_at_fref_lo::Float64
    e_at_fref_hi::Float64
    t_to_fref_lo_myr::Float64
    t_to_fref_hi_myr::Float64
    t_band_in_myr::Float64
    t_band_out_myr::Float64
    above_band_lo::Bool
    above_band_hi::Bool
    channel::Symbol
    span_origin::Symbol
    flag_pn_regime::Bool
    flag_perturbed_no_brake::Bool
    amp_ldc22_kpc::Float64 = NaN
    h2_avg_kpc::Float64 = NaN
    hc2_kpc::Float64 = NaN
    snr_lisa_kpc::Float64 = NaN
end

"""Count a record for source `i`: `false` (and counted) for an absent type, `false` for a non-compact pair."""
function _gwcat_admit!(
    kept::Vector{Int},
    absent::Vector{Int},
    i::Int,
    k1::Integer,
    k2::Integer,
)::Bool
    if k1 == KSTAR_ABSENT || k2 == KSTAR_ABSENT
        absent[i] += 1
        return false
    end
    _gwcat_compact(k1, k2) || return false
    kept[i] += 1
    return true
end

"""One [`CompactBinaryRow`](@ref) from the fields of a record, masses in M☉, `a` in au."""
function _gwcat_compact_row(
    ctx,
    source::Symbol,
    kind::Symbol,
    time_nb::Float64,
    n1::Int,
    n2::Int,
    k1::Int,
    k2::Int,
    m1::Float64,
    m2::Float64,
    a::Float64,
    e::Float64,
    gamma::Float64,
    tgr_nb::Float64,
)::CompactBinaryRow
    if m2 > m1
        n1, n2 = n2, n1
        k1, k2 = k2, k1
        m1, m2 = m2, m1
    end
    span = _gwcat_covering_span(ctx.spans, n1, n2, time_nb, 0.0)
    escapes = get(ctx.escapes, _gwcat_key(n1, n2), Float64[])
    ejected = any(t -> t < time_nb, escapes)
    channel =
        ejected ? :ejected : span === nothing ? :none : span.primordial ? :primordial : :dynamical
    ms = _gwcat_mass_state(m1, m2)
    orb = _gwcat_orbit_state(m1, m2, a, e)
    ref = _gwcat_reference(m1, m2, a, e, ctx.f_ref)
    band = _gwcat_band(m1, m2, a, e, ctx.band)
    time_myr = time_nb * ctx.tstar
    t_merge = time_myr + orb.t_gw_peters_myr
    return CompactBinaryRow(;
        record_source = source,
        record_kind = kind,
        time_nb = time_nb,
        time_myr = time_myr,
        name1 = n1,
        name2 = n2,
        kstar1 = k1,
        kstar2 = k2,
        pair_class = pair_class(k1, k2),
        m1_msun = m1,
        m2_msun = m2,
        q = ms.q,
        eta = ms.eta,
        mtot_msun = ms.mtot_msun,
        mchirp_msun = ms.mchirp_msun,
        a_au = a,
        e = e,
        q_peri_au = orb.q_peri_au,
        period_d = orb.period_d,
        f_orb_hz = orb.f_orb_hz,
        f_gw22_hz = orb.f_gw22_hz,
        f_gw_peak_wen_hz = orb.f_gw_peak_wen_hz,
        f_gw_peri_hz = orb.f_gw_peri_hz,
        fdot_gw22_hz_s = orb.fdot_gw22_hz_s,
        t_gw_circ_myr = orb.t_gw_circ_myr,
        t_gw_peters_myr = orb.t_gw_peters_myr,
        t_gw_mandel_myr = orb.t_gw_mandel_myr,
        q_f_zwick = orb.q_f_zwick,
        t_merge_abs_myr = t_merge,
        merges_before_t_hubble = t_merge ≤ ctx.t_hubble,
        tgr_engine_nb = tgr_nb,
        gamma_pert = gamma,
        e_at_fref_lo = ref.e_lo,
        e_at_fref_hi = ref.e_hi,
        t_to_fref_lo_myr = ref.t_lo_myr,
        t_to_fref_hi_myr = ref.t_hi_myr,
        t_band_in_myr = band.t_in_myr,
        t_band_out_myr = band.t_out_myr,
        above_band_lo = band.above_lo,
        above_band_hi = band.above_hi,
        channel = channel,
        span_origin = span === nothing ? :none : span.origin,
        flag_pn_regime = orb.flag_pn_regime,
        flag_perturbed_no_brake = gamma ≥ _GWCAT_GAMMA_NO_BRAKE,
        amp_ldc22_kpc = orb.amp_ldc22_kpc,
        h2_avg_kpc = orb.h2_avg_kpc,
        hc2_kpc = orb.hc2_kpc,
        snr_lisa_kpc = orb.snr_lisa_kpc,
    )
end

"""
    compact_binary_catalogue(log::BinaryEventLog, spans::AbstractVector{BinarySpan};
                             tstar_myr, rbar_pc, binary_evo = BinaryEvolutionSnapshot[],
                             band_hz = (1e-4, 1e-1), f_ref_hz = (1e-2, 10.0),
                             t_hubble_myr = 13_800.0, decision_lines = false) -> Vector{CompactBinaryRow}

Compact-binary catalogue of a run: one [`CompactBinaryRow`](@ref) per record
of a pair whose two components are white dwarfs, neutron stars or black
holes (K* 10–14).

# Arguments
- `log`: event records of the engine log, from [`read_binary_events`](@ref)
- `spans`: binary spans of the run, from [`binary_spans`](@ref)
- `tstar_myr`, `rbar_pc`: time unit T* [Myr] and length unit R̄ [pc]
- `binary_evo`: bev.82 snapshots ([`BinaryEvolutionSnapshot`](@ref)), optional
- `band_hz`: GW band (lo, hi) of the residence times [Hz]
- `f_ref_hz`: the two reference frequencies of f₂₂ [Hz]
- `t_hubble_myr`: Hubble time [Myr] of `merges_before_t_hubble`

# Sources
- every [`GWEvent`](@ref) of an applied Peters step (`:gw_decay_step`,
  `:gw_ksint`, `:gw_tides`): the orbit before the step, its γ and TGR;
- every [`KSEvent`](@ref) of kind `:ks_new_compact` (NS/BH BINARY);
- every bev.82 record, with a = 10^{log₁₀(a/R☉)}/215.094 au (the engine's R☉ of 6.955×10¹⁰ cm).

Lengths convert as a [au] = a [NB]·R̄·206264.806 and times as t [Myr] =
t [NB]·T*. Records with an absent type are dropped and counted, non-compact
pairs skipped; one `@info` reports rows and dropped records per source. The
covering span is the first [`BinarySpan`](@ref) of the same unordered pair
with `t_form_nb ≤ time_nb ≤ t_end_nb`. Rows are sorted by
`(time_nb, name1, name2)`. Throws an `ArgumentError` for a non-positive
`tstar_myr` or `rbar_pc`, or a band or reference pair without 0 < lo < hi.

# Example
```julia
log = read_binary_events(joinpath(dir, "out1000"))
spans = binary_spans(log; nzero = 20_000, nbin0 = 2_000, tstar_myr = 0.87)
rows = compact_binary_catalogue(log, spans; tstar_myr = 0.87, rbar_pc = 2.5,
                                binary_evo = read_all_binary_evolution(dir))
write_compact_binary_catalogue(joinpath(dir, "compact_binary_catalogue.csv"), rows)
```
"""
function compact_binary_catalogue(
    log::BinaryEventLog,
    spans::AbstractVector{BinarySpan};
    tstar_myr::Real,
    rbar_pc::Real,
    binary_evo::AbstractVector = BinaryEvolutionSnapshot[],
    band_hz = _GWCAT_BAND_HZ,
    f_ref_hz = _GWCAT_FREF_HZ,
    t_hubble_myr::Real = _GWCAT_T_HUBBLE_MYR,
    decision_lines::Bool = false,
)::Vector{CompactBinaryRow}
    caller = "compact_binary_catalogue"
    _gwcat_check_positive(tstar_myr, "tstar_myr", caller)
    _gwcat_check_positive(rbar_pc, "rbar_pc", caller)
    band = _gwcat_check_band(band_hz, "band_hz", caller)
    f_ref = _gwcat_check_band(f_ref_hz, "f_ref_hz", caller)
    ctx = (
        tstar = Float64(tstar_myr),
        band = band,
        f_ref = f_ref,
        t_hubble = Float64(t_hubble_myr),
        spans = _gwcat_span_index(spans),
        escapes = _gwcat_escape_times(log),
    )
    au_per_nb = Float64(rbar_pc) * _GWCAT_AU_PER_PC
    kept = zeros(Int, 3)
    absent = zeros(Int, 3)
    rows = CompactBinaryRow[]

    for ev in log.gw
        ev.kind in _GWCAT_PETERS_KINDS || continue
        _gwcat_admit!(kept, absent, 1, ev.kstar1, ev.kstar2) || continue
        push!(
            rows,
            _gwcat_compact_row(
                ctx,
                :gw_decay,
                ev.kind,
                ev.time_nb,
                ev.name1,
                ev.name2,
                ev.kstar1,
                ev.kstar2,
                ev.m1_msun,
                ev.m2_msun,
                ev.semi_nb * au_per_nb,
                ev.ecc,
                ev.gamma,
                ev.t_gr_nb,
            ),
        )
    end
    for ev in log.ks
        ev.kind === :ks_new_compact || continue
        _gwcat_admit!(kept, absent, 2, ev.kstar1, ev.kstar2) || continue
        push!(
            rows,
            _gwcat_compact_row(
                ctx,
                :ns_bh_binary,
                :ks_new_compact,
                ev.time_nb,
                ev.name1,
                ev.name2,
                ev.kstar1,
                ev.kstar2,
                ev.m1_msun,
                ev.m2_msun,
                ev.semi_nb * au_per_nb,
                ev.ecc,
                ev.gamma,
                NaN,
            ),
        )
    end
    for snap in binary_evo, r in snap.records
        _gwcat_admit!(kept, absent, 3, r.stellar_type1, r.stellar_type2) || continue
        push!(
            rows,
            _gwcat_compact_row(
                ctx,
                :bev82,
                :bev82,
                r.time_nb,
                Int(r.name1),
                Int(r.name2),
                Int(r.stellar_type1),
                Int(r.stellar_type2),
                r.mass1,
                r.mass2,
                exp10(r.log_semi_major_axis_rsun) / _GWCAT_RSUN_PER_AU,
                r.eccentricity,
                NaN,
                NaN,
            ),
        )
    end
    if !decision_lines
        applied =
            Set((r.name1, r.name2, r.time_nb) for r in rows if r.record_kind === :gw_decay_step)
        filter!(
            r -> !(
                r.record_kind in (:gw_ksint, :gw_tides) && (r.name1, r.name2, r.time_nb) in applied
            ),
            rows,
        )
    end
    sort!(rows; by = r -> (r.time_nb, r.name1, r.name2))
    @info(
        "Compact-binary catalogue: $(length(rows)) rows",
        gw_decay = (rows = kept[1], kstar_absent = absent[1]),
        ns_bh_binary = (rows = kept[2], kstar_absent = absent[2]),
        bev82 = (rows = kept[3], kstar_absent = absent[3]),
    )
    return rows
end

# ---------------------------------------------------------------------------
# Escaped-binary catalogue
# ---------------------------------------------------------------------------

"""
    EscapedBinaryRow

One escape of a pair with two compact components (K* 10–14) in the
escaped-binary catalogue, from [`escaped_binary_catalogue`](@ref). Times in
Myr unless the suffix names another unit; `NaN`, `0` and `:none` mark unavailable
values. The orbit is that of the escape line; the GW quantities require a
bound orbit with positive masses, and all times to frequency crossings are
counted from the escape.

| field | meaning | unit |
|---|---|---|
| `t_esc_nb`, `t_esc_myr` | escape time (TTOT of the closing `ESCAPE T,NESC` line) | NB, Myr |
| `name1`, `name2`, `name_cm` | component names (`name1` the heavier), c.m. name | — |
| `kstar1`, `kstar2` | component types | — |
| `pair_class` | [`pair_class`](@ref) of the two types | — |
| `m1_msun`, `m2_msun` | component masses, m₁ ≥ m₂ | M☉ |
| `q`, `mchirp_msun` | m₂/m₁ ≤ 1, chirp mass | —, M☉ |
| `a_au`, `e` | semi-major axis and eccentricity at escape | au, — |
| `period_d` | period as printed | d |
| `eb_nb` | binding energy as printed | NB |
| `r_esc_pc` | c.m. distance from the density centre, r·R̄ | pc |
| `v_esc_kms` | c.m. speed, v·V* | km s⁻¹ |
| `escape_mode` | `:gw_recoil` (a GW recoil of the c.m. or of the same pair within 1 NB before the escape), `:sn_kick` (a BINARY KICK line naming a component in that interval), `:dynamical` | — |
| `t_gw_peters_myr`, `t_gw_mandel_myr` | coalescence time at escape: Peters (1964), Mandel (2021) | Myr |
| `q_f_zwick` | 1PN factor of [`gw_zwick_factor`](@ref) | — |
| `t_merge_abs_myr` | `t_esc_myr + t_gw_peters_myr` | Myr |
| `merges_before_t_hubble` | `t_merge_abs_myr ≤ t_hubble_myr` | — |
| `e_at_fref_lo`, `e_at_fref_hi` | e when f₂₂ reaches the reference frequencies; `NaN` when already above or not reached | — |
| `t_band_in_myr`, `t_band_out_myr` | times to the entry of f₂₂ into the band and to its exit ([`band_residence`](@ref)) | Myr |
| `f_gw22_now_hz`, `e_now`, `a_now_au` | state at `t_now_myr` after GW decay since the escape ([`eccentricity_after`](@ref)) | Hz, —, au |
| `t_to_merge_from_now_myr` | coalescence time of that state | Myr |
| `flag_kept_in_sim` | `false` when esc.11 lists the pair at `t_esc_myr`, within the relative tolerance that the printed digits of the two times admit (the engine removed it), `true` otherwise. The engine writes a removed pair to esc.11 under the name of its centre of mass (`name_cm`); a record under the name of a component counts as well. The `HIARCH ESCAPE` line of a hierarchy prints no c.m. name, and esc.11 lists the hierarchy under the negative name of its centre of mass: for such a row a record with a negative name at the escape time counts | — |
| `amp_ldc22_kpc` | LDC 22-mode amplitude [`gw_amplitude_ldc`](@ref)(𝓜, f₂₂) of the escape orbit at 1 kpc | kpc |
| `h2_avg_kpc` | orientation-averaged strain of the n = 2 harmonic, [`gw_harmonic_strain`](@ref) at 1 kpc | kpc |
| `hc2_kpc` | characteristic strain of the n = 2 harmonic, [`gw_characteristic_strain`](@ref) at 1 kpc | kpc |
| `snr_lisa_kpc` | sky- and orientation-averaged LISA SNR of the escape orbit over 4 yr with the Galactic confusion noise, [`gw_snr`](@ref) at 1 kpc; `NaN` for e > 0.99 and f₂₂ outside 10⁻⁵–1 Hz | kpc |

The present-epoch columns are `NaN` when `t_now_myr` is `NaN` or earlier than
the escape, and when the pair merges before it. The three strain columns are
distance-free products h × D with D in kpc: the strain at a distance D is the
stored value divided by D in kpc; they are `NaN` where the orbit or the masses
are not finite and positive.
"""
Base.@kwdef struct EscapedBinaryRow
    t_esc_nb::Float64
    t_esc_myr::Float64
    name1::Int
    name2::Int
    name_cm::Int
    kstar1::Int
    kstar2::Int
    pair_class::Symbol
    m1_msun::Float64
    m2_msun::Float64
    q::Float64
    mchirp_msun::Float64
    a_au::Float64
    e::Float64
    period_d::Float64
    eb_nb::Float64
    r_esc_pc::Float64
    v_esc_kms::Float64
    escape_mode::Symbol
    t_gw_peters_myr::Float64
    t_gw_mandel_myr::Float64
    q_f_zwick::Float64
    t_merge_abs_myr::Float64
    merges_before_t_hubble::Bool
    e_at_fref_lo::Float64
    e_at_fref_hi::Float64
    t_band_in_myr::Float64
    t_band_out_myr::Float64
    f_gw22_now_hz::Float64
    e_now::Float64
    a_now_au::Float64
    t_to_merge_from_now_myr::Float64
    flag_kept_in_sim::Bool
    amp_ldc22_kpc::Float64 = NaN
    h2_avg_kpc::Float64 = NaN
    hc2_kpc::Float64 = NaN
    snr_lisa_kpc::Float64 = NaN
end

"""Escape mode of an escape line: a GW recoil, then a natal kick within the preceding interval, else dynamical."""
function _gwcat_escape_mode(
    rec::BinaryEscapeEvent,
    recoils::Vector{GWEvent},
    kicks::Vector{MassLossEvent},
    tstar::Float64,
)::Symbol
    t = rec.time_nb
    isfinite(t) || return :dynamical
    in_window(x) = t - _GWCAT_KICK_WINDOW_NB ≤ x ≤ t
    named = rec.name1 != 0 && rec.name2 != 0
    key = _gwcat_key(rec.name1, rec.name2)
    for ev in recoils
        same_cm = rec.name_cm != 0 && ev.name_cm == rec.name_cm
        same_pair = named && _gwcat_key(ev.name1, ev.name2) == key
        (same_cm || same_pair) && in_window(ev.time_nb) && return :gw_recoil
    end
    for k in kicks
        t_kick = isfinite(k.time_nb) ? k.time_nb : k.time_myr / tstar
        hit =
            (rec.name1 != 0 && (k.name1 == rec.name1 || k.name2 == rec.name1)) ||
            (rec.name2 != 0 && (k.name1 == rec.name2 || k.name2 == rec.name2))
        hit && in_window(t_kick) && return :sn_kick
    end
    return :dynamical
end

"""
    escaped_binary_catalogue(log::BinaryEventLog; tstar_myr, rbar_pc, vstar_kms,
                             escapers = EscaperRecord[], t_now_myr = NaN,
                             band_hz = (1e-4, 1e-1), f_ref_hz = (1e-2, 10.0),
                             t_hubble_myr = 13_800.0) -> Vector{EscapedBinaryRow}

Escaped-binary catalogue of a run: one [`EscapedBinaryRow`](@ref) per
[`BinaryEscapeEvent`](@ref) whose two component types are compact (K* 10–14),
with the GW evolution of the pair after it left the cluster.

# Arguments
- `log`: event records of the engine log, from [`read_binary_events`](@ref)
- `tstar_myr`, `rbar_pc`, `vstar_kms`: time, length and velocity units T* [Myr], R̄ [pc], V* [km s⁻¹]
- `escapers`: esc.11 records ([`EscaperRecord`](@ref)), for `flag_kept_in_sim`
- `t_now_myr`: epoch of the present-epoch columns [Myr]; `NaN` leaves them `NaN`
- `band_hz`, `f_ref_hz`, `t_hubble_myr`: as in [`compact_binary_catalogue`](@ref)

The escape mode looks for a `:gw_recoil` [`GWEvent`](@ref) of the same c.m.
name or the same pair, then for a `:binary_kick` [`MassLossEvent`](@ref)
naming a component, in `[t_esc − 1 NB, t_esc]`. Rows are sorted by time.
Throws an `ArgumentError` for a non-positive unit or a band or reference
pair without 0 < lo < hi.

# Example
```julia
rows = escaped_binary_catalogue(log; tstar_myr = 0.87, rbar_pc = 2.5, vstar_kms = 2.6,
                                escapers = read_escapers(joinpath(dir, "esc.11")),
                                t_now_myr = 12_000.0)
write_escaped_binary_catalogue(joinpath(dir, "escaped_binary_catalogue.csv"), rows)
```
"""
function escaped_binary_catalogue(
    log::BinaryEventLog;
    tstar_myr::Real,
    rbar_pc::Real,
    vstar_kms::Real,
    escapers::AbstractVector{EscaperRecord} = EscaperRecord[],
    t_now_myr::Real = NaN,
    band_hz = _GWCAT_BAND_HZ,
    f_ref_hz = _GWCAT_FREF_HZ,
    t_hubble_myr::Real = _GWCAT_T_HUBBLE_MYR,
)::Vector{EscapedBinaryRow}
    caller = "escaped_binary_catalogue"
    _gwcat_check_positive(tstar_myr, "tstar_myr", caller)
    _gwcat_check_positive(rbar_pc, "rbar_pc", caller)
    _gwcat_check_positive(vstar_kms, "vstar_kms", caller)
    band = _gwcat_check_band(band_hz, "band_hz", caller)
    f_ref = _gwcat_check_band(f_ref_hz, "f_ref_hz", caller)
    tstar = Float64(tstar_myr)
    rbar = Float64(rbar_pc)
    vstar = Float64(vstar_kms)
    t_now = Float64(t_now_myr)
    t_hubble = Float64(t_hubble_myr)
    recoils = filter(ev -> ev.kind === :gw_recoil, log.gw)
    kicks = filter(ev -> ev.kind === :binary_kick, log.mass_loss)

    rows = EscapedBinaryRow[]
    for rec in log.escape
        _gwcat_compact(rec.kstar1, rec.kstar2) || continue
        n1, n2, k1, k2, m1, m2 =
            rec.name1, rec.name2, rec.kstar1, rec.kstar2, rec.m1_msun, rec.m2_msun
        if m2 > m1
            n1, n2 = n2, n1
            k1, k2 = k2, k1
            m1, m2 = m2, m1
        end
        a = rec.semi_nb * rbar * _GWCAT_AU_PER_PC
        e = rec.ecc
        t_esc_myr = rec.time_nb * tstar
        ms = _gwcat_mass_state(m1, m2)
        orb = _gwcat_orbit_state(m1, m2, a, e)
        ref = _gwcat_reference(m1, m2, a, e, f_ref)
        bnd = _gwcat_band(m1, m2, a, e, band)
        t_merge = t_esc_myr + orb.t_gw_peters_myr

        f_now = e_now = a_now = t_left = NaN
        if _gwcat_valid_orbit(m1, m2, a, e) &&
           isfinite(t_now) &&
           isfinite(t_esc_myr) &&
           t_now ≥ t_esc_myr
            a_now, e_now = eccentricity_after(m1, m2, a, e, (t_now - t_esc_myr) * _GWCAT_YR_PER_MYR)
            if isfinite(a_now)
                f_now = gw_frequency(m1, m2, a_now, e_now; definition = :f22)
                t_left = gw_inspiral_time(m1, m2, a_now, e_now) / _GWCAT_YR_PER_MYR
            end
        end
        # esc.11 lists an escaping pair under the name of its centre of mass, and an escaping
        # hierarchy under the negative name of its centre of mass, which the HIARCH ESCAPE line
        # does not print
        hierarchy = rec.kind === :hierarchy_escape
        listed = any(
            r ->
                (
                    r.name == n1 ||
                    r.name == n2 ||
                    (rec.name_cm != 0 && r.name == rec.name_cm) ||
                    (hierarchy && r.name < 0)
                ) && abs(r.time_myr - t_esc_myr) ≤ _GWCAT_ESC_RTOL * abs(t_esc_myr),
            escapers,
        )
        push!(
            rows,
            EscapedBinaryRow(;
                t_esc_nb = rec.time_nb,
                t_esc_myr = t_esc_myr,
                name1 = n1,
                name2 = n2,
                name_cm = rec.name_cm,
                kstar1 = k1,
                kstar2 = k2,
                pair_class = pair_class(k1, k2),
                m1_msun = m1,
                m2_msun = m2,
                q = ms.q,
                mchirp_msun = ms.mchirp_msun,
                a_au = a,
                e = e,
                period_d = rec.period_d,
                eb_nb = rec.eb_nb,
                r_esc_pc = rec.r_nb * rbar,
                v_esc_kms = rec.v_nb * vstar,
                escape_mode = _gwcat_escape_mode(rec, recoils, kicks, tstar),
                t_gw_peters_myr = orb.t_gw_peters_myr,
                t_gw_mandel_myr = orb.t_gw_mandel_myr,
                q_f_zwick = orb.q_f_zwick,
                t_merge_abs_myr = t_merge,
                merges_before_t_hubble = t_merge ≤ t_hubble,
                e_at_fref_lo = ref.e_lo,
                e_at_fref_hi = ref.e_hi,
                t_band_in_myr = bnd.t_in_myr,
                t_band_out_myr = bnd.t_out_myr,
                f_gw22_now_hz = f_now,
                e_now = e_now,
                a_now_au = a_now,
                t_to_merge_from_now_myr = t_left,
                flag_kept_in_sim = !listed,
                amp_ldc22_kpc = orb.amp_ldc22_kpc,
                h2_avg_kpc = orb.h2_avg_kpc,
                hc2_kpc = orb.hc2_kpc,
                snr_lisa_kpc = orb.snr_lisa_kpc,
            ),
        )
    end
    sort!(rows; by = r -> (r.t_esc_nb, r.name1, r.name2))
    return rows
end

# ---------------------------------------------------------------------------
# GW-merger catalogue
# ---------------------------------------------------------------------------

"""
    GWMergerRow

One merger of two compact components (K* 10–14) in the GW-merger
catalogue, from [`gw_merger_catalogue`](@ref): a record of coal.24 or of
coll.13. Times in Myr unless the suffix
names another unit; `NaN`, `0` and `:none` mark unavailable values. Names,
types and masses are in the order of the record. The trigger
state is the orbit of the last GW decay record (GR KSTIDE, GR KSINT2,
GR TIDES) of the pair at or before the merger.

| field | meaning | unit |
|---|---|---|
| `t_merge_nb`, `t_merge_myr` | time of the record | NB, Myr |
| `name1`, `name2` | component names | — |
| `kstar1`, `kstar2` | component types before the merger | — |
| `pair_class` | [`pair_class`](@ref) of the two types | — |
| `m1_msun`, `m2_msun` | component masses before the merger | M☉ |
| `m_remnant_msun`, `mass_lost_msun` | product mass and mass lost, as recorded | M☉ |
| `channel` | `channel` of the [`CoalescenceRecord`](@ref) of coal.24; `:collision` for a record of coll.13, where the engine writes the mergers of KS pairs and chains under stellar evolution, the mergers by gravitational radiation among them | — |
| `a_trigger_au`, `e_trigger` | orbit of the trigger state | au, — |
| `q_peri_trigger_rs` | its pericentre a(1 − e) over 2GM/c² of the total mass | — |
| `trigger_kind` | the engine's coalescence test met by the trigger state: `:q25rs` (the pericentre the decay record prints behind its step, or a(1 − e) of the record, within 25 Schwarzschild radii), `:tgr_lt_torb` (TGR < T_orb); else `:chain` for a chain coalescence of coal.24; else `:inspiral` when the Peters time of the state ends at the merger record: it equals the time from the decay record to the merger record within 10⁻⁵ of the time (the six printed digits of a decay record); else `:unknown` | — |
| `v_kick_kms` | recoil speed of the matching `GW recoil:` line | km s⁻¹ |
| `spin1`, `spin2` | dimensionless spins of `name1` and `name2` before the merger, from the `GW remnant:` line (engine fork ≥ `v2026.07.28`), matched by name. Without that line they are the two spins of the `GW recoil:` line, by its names, which on the older tags are the remnant spin of an aligned-spin fit, written twice | — |
| `v_esc_kms` | VESC of the `GW recoil:` line, √(2M/R + 4)·V* of the pair itself: no escape speed of the cluster (on tags before `v2026.07.28` printed with a KS index that may be stale) | km s⁻¹ |
| `retained` | `v_kick_kms < v_esc_kms`; `false` when either is `NaN`. With `v_esc_kms` as above this says nothing about the cluster: whether the remnant stays is in `t_remnant_escape_myr`, and `v_esc_cluster_kms` is the escape speed of the cluster | — |
| `e_at_fref_hi` | e when f₂₂ of the trigger state reaches 10 Hz; `NaN` when already above | — |
| `generation` | the number of mergers in the merger tree that ends in this one, this one included: 1 + the earlier mergers in the histories of the two bodies, the remnant of a merger carrying the mergers of both under whichever of the two names it keeps, also through a later collision with a body that is not compact (a record of either file that makes no row). 1 is a merger of two bodies that have not merged before; the labels of the literature by the generations of the two components (1g+2g, 2g+2g) are not in the catalogue: a 2g+2g merger and a 3g+1g merger both have 3 | — |
| `span_primordial` | the covering [`BinarySpan`](@ref) is primordial | — |
| `chi_remnant` | dimensionless spin of the remnant, from the `GW remnant:` line (`NaN` without one) | — |
| `mass_radiated_msun` | mass removed from the remnant by the engine for the radiated energy, from that line (two black holes; `NaN` without the line) | M☉ |
| `kick_option`, `bh_spin_option` | `kicktype` and `bhspinfl` of the run, from that line (`KICK_OPTION_ABSENT` and −1 without it) | — |
| `v_esc_cluster_kms` | escape speed from the cluster at the place of the merger: [`cluster_escape_speed`](@ref) in the snapshot the `cluster_escape` argument chose, times `vstar_kms`, without the two bodies and every body of their histories (the bodies they absorbed). With [`snapshot_cluster_escape`](@ref) the place is the centre of mass of the two bodies in that snapshot when both are in it with a positive mass and the coordinates of a placed body, which follows a host cluster that moves between the snapshot and the merger (in a host at rest the place is then that of the pair up to one output interval before the merger), else the position of the `GW recoil:` line; `NaN` without that argument or without a recoil line | km s⁻¹ |
| `t_potential_myr` | time of the snapshot that potential is from | Myr |
| `t_remnant_escape_myr` | time at which the remnant leaves the run before it merges again: the first record, at or after the merger and before the next merger of the remnant, of an escaper with one of its names and a mass above zero (esc.11) or of an escaping pair or hierarchy with one of them among the components its escape line names. Its names are `name1`, `name2` and both names of every later collision with a body that is not compact, before the next merger, that names one of its names already (the product can take the name of the other body). `NaN` when there is none: the remnant stayed or merged again, left as the outer body of a hierarchy or in a quadruple (those lines do not name it), or the run keeps its escapers | Myr |

The remnant of a merger takes the name of the progenitor with the larger
initial mass (`coal.f` exchanges the names when BODY0(I1) < BODY0(I2)),
which the coal.24 record does not carry; the absorbed body becomes a ghost
and its name does not recur, so a later record that names either component
of an earlier merger concerns its remnant, and `generation` counts both. A
collision of the remnant with a body that is not compact (`cmbody.f` names
the product after the heavier body) passes the remnant on under the name of
that body, so the lineage of a remnant, its next merger and its escape are
followed through the records of every pair of types.
"""
Base.@kwdef struct GWMergerRow
    t_merge_nb::Float64
    t_merge_myr::Float64
    name1::Int
    name2::Int
    kstar1::Int
    kstar2::Int
    pair_class::Symbol
    m1_msun::Float64
    m2_msun::Float64
    m_remnant_msun::Float64
    mass_lost_msun::Float64
    channel::Symbol
    a_trigger_au::Float64
    e_trigger::Float64
    q_peri_trigger_rs::Float64
    trigger_kind::Symbol
    v_kick_kms::Float64
    spin1::Float64
    spin2::Float64
    v_esc_kms::Float64
    retained::Bool
    e_at_fref_hi::Float64
    generation::Int
    span_primordial::Bool
    chi_remnant::Float64
    mass_radiated_msun::Float64
    kick_option::Int
    bh_spin_option::Int
    v_esc_cluster_kms::Float64 = NaN
    t_potential_myr::Float64 = NaN
    t_remnant_escape_myr::Float64 = NaN
end

"""
Trigger class of a merger from the last GW decay record of the pair (`nothing` without one).
`inspiral_done` says that the Peters time of that record ends at the merger record.
"""
function _gwcat_trigger_kind(
    ev::Union{Nothing,GWEvent},
    a_au::Float64,
    e::Float64,
    rs_au::Float64,
    channel::Symbol,
    inspiral_done::Bool,
)::Symbol
    if ev !== nothing
        # the engine's test: the pericentre behind the step against the radius it prints
        ev.qperi_nb < _GWCAT_TRIGGER_RS * ev.rschw_nb && return :q25rs
        a_au * (1 - e) ≤ _GWCAT_TRIGGER_RS * rs_au && return :q25rs
        ev.t_gr_nb < ev.t_orb_nb && return :tgr_lt_torb
    end
    channel === :chain && return :chain
    (ev !== nothing && inspiral_done) && return :inspiral
    return :unknown
end

"""Relative resolution of the time of a decay record (six printed digits), as a bound."""
const _GWCAT_RECORD_TIME_RESOLUTION = 1.0e-5

"""Time, names, types, masses and channel of one merger record of coal.24 or coll.13."""
const _GWCatMerger = @NamedTuple{
    time_nb::Float64,
    name1::Int,
    name2::Int,
    kstar1::Int,
    kstar2::Int,
    mass1_msun::Float64,
    mass2_msun::Float64,
    mass_product_msun::Float64,
    mass_lost_msun::Float64,
    channel::Symbol,
}

"""The merger record of a coal.24 record, or of a coll.13 record with the channel `:collision`."""
_gwcat_merger(c::CoalescenceRecord)::_GWCatMerger = (
    time_nb = c.time_nb,
    name1 = c.name1,
    name2 = c.name2,
    kstar1 = c.kstar1,
    kstar2 = c.kstar2,
    mass1_msun = c.mass1_msun,
    mass2_msun = c.mass2_msun,
    mass_product_msun = c.mass_product_msun,
    mass_lost_msun = c.mass_lost_msun,
    channel = c.channel,
)
_gwcat_merger(c::CollisionRecord)::_GWCatMerger = (
    time_nb = c.time_nb,
    name1 = c.name1,
    name2 = c.name2,
    kstar1 = c.kstar1,
    kstar2 = c.kstar2,
    mass1_msun = c.mass1_msun,
    mass2_msun = c.mass2_msun,
    mass_product_msun = c.mass_product_msun,
    mass_lost_msun = c.mass_lost_msun,
    channel = :collision,
)

"""
    gw_merger_catalogue(log::BinaryEventLog, coalescences::AbstractVector{CoalescenceRecord},
                        spans::AbstractVector{BinarySpan}; tstar_myr, rbar_pc, vstar_kms,
                        collisions = CollisionRecord[], escapers = EscaperRecord[],
                        cluster_escape = nothing)
        -> Vector{GWMergerRow}

GW-merger catalogue of a run: one [`GWMergerRow`](@ref) per record of coal.24 and of
coll.13 whose two component types are compact (K* 10–14), sorted by time. The engine
writes no merger to both files: coal.24 holds the coalescences of the Roche and
common-envelope route that go through `coal.f`; with stellar evolution on (`KZ(19) ≥ 3`) a
merger of a KS pair or inside a chain goes through `mix.f` and is written to coll.13, the
mergers by gravitational radiation among them. A catalogue built without `collisions`
therefore lacks those mergers. Two kinds of merger are in neither file and in no row: a
Roche merger that `roche.f` hands to `cmbody.f` itself (an overfilling or contact pair with
a white-dwarf donor, `IQCOLL = 3`, for which `mix.f` writes no record), and every merger of
a run without stellar evolution (`KZ(19) < 3`, where `mix.f` is not called). Mergers of two
black holes or neutron stars under stellar evolution are not among them. A coll.13 record
does not say whether the two bodies merged as a KS pair or inside a chain (the engine's
`NEW STAR` line does), so the trigger class `:chain` is given to coal.24 records only.

# Arguments
- `log`: event records of the engine log, from [`read_binary_events`](@ref)
- `coalescences`: coal.24 records, from [`read_coalescence_log`](@ref)
- `collisions`: coll.13 records, from [`read_collision_log`](@ref); their rows have the
  `channel` `:collision` (the record does not say what brought the two bodies together:
  `trigger_kind` does, from the last decay record of the pair)
- `spans`: binary spans of the run, from [`binary_spans`](@ref)
- `tstar_myr`, `rbar_pc`, `vstar_kms`: time, length and velocity units T* [Myr], R̄ [pc], V* [km s⁻¹]
- `escapers`: escaper records of the run, from [`read_escapers`](@ref). With the escape lines
  of pairs and hierarchies in `log` (esc.11 lists those under the name of their centre of
  mass) they give `t_remnant_escape_myr`: the first escape, at or after a merger and before
  the next merger of the remnant, of a body with one of the names of the remnant
- `cluster_escape`: `nothing`, or a callable
  `cluster_escape(t_merge_nb::Float64, point_nb::NTuple{3,Float64}, names::Vector{Int})`
  returning `(v_esc_nb, t_snapshot_nb)`: the escape speed of the cluster [N-body velocity]
  without the bodies `names`, and the N-body time of the snapshot it used (`(NaN, NaN)` when
  it has none). It is called once per merger whose `GW recoil:` line carries a finite
  position, with that position over R̄ as `point_nb` [N-body length, the frame of the
  snapshots] and as `names` the two names of the record followed by the other names of the
  histories of the two bodies (the bodies they absorbed in earlier mergers and collisions)
  in ascending order; all of them are left out of the sources. It gives `v_esc_cluster_kms`
  (times `vstar_kms`) and `t_potential_myr` (times `tstar_myr`). The provider of
  [`snapshot_cluster_escape`](@ref) evaluates the potential at the centre of mass of the
  first two `names` in its snapshot when both are there with a positive mass and the
  coordinates of a placed body (finite, and not those of a ghost parked by the engine), else
  at `point_nb`

The trigger state is the latest GW decay [`GWEvent`](@ref) (`:gw_decay_step`,
`:gw_ksint`, `:gw_tides`) of the same unordered pair with
`time_nb ≤ t_merge_nb`, where `time_nb` may lie up to a relative 10⁻⁵ above
`t_merge_nb` (a decay line prints six digits of its time, a decay at the time of
the merger can be printed above it); the recoil columns come from the
`:gw_recoil` event of the pair nearest in time. The covering span is the first
span of the pair with `t_form_nb ≤ t_merge_nb ≤ t_end_nb + 0.01 NB`, the
tolerance of the F9.2 stamps. Generations count earlier rows in time order,
the remnant followed by name through the records of coal.24 and coll.13 of
every pair of types: a collision with a body that is not compact adds no
merger but can pass the remnant on under the name of that body. Throws an
`ArgumentError` for a non-positive unit.

# Example
```julia
coal = read_coalescence_log(joinpath(dir, "coal.24"))
coll = read_collision_log(joinpath(dir, "coll.13"))
rows = gw_merger_catalogue(
    log, coal, spans; tstar_myr = 0.87, rbar_pc = 2.5, vstar_kms = 2.6, collisions = coll,
)
write_gw_merger_catalogue(joinpath(dir, "gw_merger_catalogue.csv"), rows)
```
"""
function gw_merger_catalogue(
    log::BinaryEventLog,
    coalescences::AbstractVector{CoalescenceRecord},
    spans::AbstractVector{BinarySpan};
    tstar_myr::Real,
    rbar_pc::Real,
    vstar_kms::Real,
    collisions::AbstractVector{CollisionRecord} = CollisionRecord[],
    escapers::AbstractVector{EscaperRecord} = EscaperRecord[],
    cluster_escape = nothing,
)::Vector{GWMergerRow}
    caller = "gw_merger_catalogue"
    _gwcat_check_positive(tstar_myr, "tstar_myr", caller)
    _gwcat_check_positive(rbar_pc, "rbar_pc", caller)
    _gwcat_check_positive(vstar_kms, "vstar_kms", caller)
    tstar = Float64(tstar_myr)
    rbar = Float64(rbar_pc)
    vstar = Float64(vstar_kms)
    au_per_nb = rbar * _GWCAT_AU_PER_PC
    # Escape times [Myr] by name: single escapers (esc.11) and the components of escaping pairs
    # and hierarchies, which esc.11 lists under the name of their centre of mass
    escape_times = Dict{Int,Vector{Float64}}()
    for e in escapers
        (e.mass_solar > 0 && isfinite(e.time_myr)) || continue
        push!(get!(Vector{Float64}, escape_times, e.name), e.time_myr)
    end
    for ev in log.escape
        isfinite(ev.time_nb) || continue
        for name in (ev.name1, ev.name2)
            name > 0 && push!(get!(Vector{Float64}, escape_times, name), ev.time_nb * tstar)
        end
    end
    span_index = _gwcat_span_index(spans)
    decays = _gwcat_gw_index(log, _GWCAT_PETERS_KINDS)
    recoils = _gwcat_gw_index(log, (:gw_recoil,))
    remnant_lines = _gwcat_gw_index(log, (:gw_remnant,))
    # Every record of both files: a collision of a remnant with a body that is not compact can
    # give the product the name of that body, under which the remnant merges or escapes later.
    # Rows are made for the compact pairs only
    records = _GWCatMerger[]
    for c in coalescences
        push!(records, _gwcat_merger(c))
    end
    for c in collisions
        push!(records, _gwcat_merger(c))
    end
    # stable: at equal times the records keep the order coal.24, coll.13
    sort!(records; by = c -> c.time_nb, alg = MergeSort)
    is_compact = Bool[_gwcat_compact(c.kstar1, c.kstar2) for c in records]
    # Time [Myr] of the next compact merger of the product of each record: the product keeps one
    # of the two names (the other is a ghost's and does not recur), and a record that is not
    # compact passes the product on under one of its two names
    next_merger_myr = fill(Inf, length(records))
    later = Dict{Int,Float64}()
    for i in reverse(eachindex(records))
        c = records[i]
        t_later = min(get(later, c.name1, Inf), get(later, c.name2, Inf))
        if is_compact[i]
            next_merger_myr[i] = t_later
            t_later = c.time_nb * tstar
        end
        # a name that is not positive identifies no body and links no records
        c.name1 > 0 && (later[c.name1] = t_later)
        c.name2 > 0 && (later[c.name2] = t_later)
    end

    # Compact mergers and names of the bodies in the history of the body that carries each name
    remnants = Dict{Int,Int}()
    histories = Dict{Int,Set{Int}}()
    no_history = Set{Int}()
    rows = GWMergerRow[]
    for (i, c) in enumerate(records)
        # The counts of two bodies with separate histories are summed; a record that names one
        # history twice (the same name, or a record repeated in the file) brings one count. A
        # repeated record of two compact bodies is still a second row, with the next generation
        shared = c.name2 == c.name1 || c.name2 in get(histories, c.name1, no_history)
        inherited = get(remnants, c.name1, 0) + (shared ? 0 : get(remnants, c.name2, 0))
        # a new set, shared by the two names, never modified after this record
        history = union(get(histories, c.name1, no_history), get(histories, c.name2, no_history))
        c.name1 > 0 && push!(history, c.name1)
        c.name2 > 0 && push!(history, c.name2)
        c.name1 > 0 && (histories[c.name1] = history)
        c.name2 > 0 && (histories[c.name2] = history)
        if !is_compact[i]
            c.name1 > 0 && (remnants[c.name1] = inherited)
            c.name2 > 0 && (remnants[c.name2] = inherited)
            continue
        end

        key = _gwcat_key(c.name1, c.name2)
        t = c.time_nb

        trigger = nothing
        for ev in get(decays, key, GWEvent[])
            # a decay line prints six digits of its time, which can lie above the record's
            (isfinite(ev.time_nb) && ev.time_nb ≤ t + _GWCAT_RECORD_TIME_RESOLUTION * abs(t)) ||
                continue
            (trigger === nothing || ev.time_nb ≥ trigger.time_nb) && (trigger = ev)
        end
        a_trig = e_trig = q_rs = e_hi = NaN
        rs = NaN
        inspiral_done = false
        if trigger !== nothing
            a_trig = trigger.semi_nb * au_per_nb
            e_trig = trigger.ecc
            mt1, mt2 = trigger.m1_msun, trigger.m2_msun
            if !(isfinite(mt1) && isfinite(mt2))
                mt1, mt2 = c.mass1_msun, c.mass2_msun
            end
            rs = _gwcat_schwarzschild_au(mt1 + mt2)
            q_rs = a_trig * (1 - e_trig) / rs
            if _gwcat_valid_orbit(mt1, mt2, a_trig, e_trig)
                e_hi = _gwcat_time_to_frequency(mt1, mt2, a_trig, e_trig, _GWCAT_FREF_HZ[2], :f22).e
                # The engine tests for the coalescence behind the last decay it applied, so the last
                # record can lie above the test: the decay ran into it when the Peters time of the
                # record ends at the merger record, within the resolution of the record's time. A
                # record far before the merger whose Peters time ended long ago does not qualify
                t_gw_myr = gw_inspiral_time(mt1, mt2, a_trig, e_trig) / _GWCAT_YR_PER_MYR
                gap_myr = max(t - trigger.time_nb, 0.0) * tstar
                tol_myr = _GWCAT_RECORD_TIME_RESOLUTION * abs(t) * tstar
                inspiral_done = t_gw_myr ≤ gap_myr + tol_myr && gap_myr ≤ t_gw_myr + tol_myr
            end
        end

        recoil = nothing
        for ev in get(recoils, key, GWEvent[])
            isfinite(ev.time_nb) || continue
            (recoil === nothing || abs(ev.time_nb - t) < abs(recoil.time_nb - t)) && (recoil = ev)
        end
        v_kick = recoil === nothing ? NaN : recoil.v_kick_kms
        v_esc = recoil === nothing ? NaN : recoil.v_esc_kms
        # The remnant line names the heavier body first; the row keeps the order of the record
        fit = nothing
        for ev in get(remnant_lines, key, GWEvent[])
            isfinite(ev.time_nb) || continue
            (fit === nothing || abs(ev.time_nb - t) < abs(fit.time_nb - t)) && (fit = ev)
        end
        spin1, spin2 = if fit !== nothing
            fit.name1 == c.name1 ? (fit.spin1, fit.spin2) : (fit.spin2, fit.spin1)
        elseif recoil !== nothing
            # by the names of the recoil line; as printed when it does not carry them
            (recoil.name1 == c.name2 && recoil.name2 == c.name1) ?
            (recoil.spin2, recoil.spin1) : (recoil.spin1, recoil.spin2)
        else
            (NaN, NaN)
        end

        span = _gwcat_covering_span(span_index, c.name1, c.name2, t, _SPAN_JOIN_TOL)
        generation = 1 + inherited
        # Either name may be the remnant's (coal.f, cmbody.f: the larger mass); the other is
        # a ghost's. Both carry the mergers of the two bodies from here on
        c.name1 > 0 && (remnants[c.name1] = generation)
        c.name2 > 0 && (remnants[c.name2] = generation)

        v_esc_cluster = t_potential = NaN
        if cluster_escape !== nothing && recoil !== nothing && all(isfinite, recoil.x1_pc)
            # the two bodies, then those they absorbed before, which an earlier snapshot can
            # still hold as massive bodies
            exclude = Int[c.name1, c.name2]
            append!(exclude, sort!([n for n in history if n != c.name1 && n != c.name2]))
            result = cluster_escape(t, recoil.x1_pc ./ rbar, exclude)
            v_esc_nb::Float64 = Float64(result[1])
            t_snapshot_nb::Float64 = Float64(result[2])
            v_esc_cluster = v_esc_nb * vstar
            t_potential = t_snapshot_nb * tstar
        end
        t_merge_myr = t * tstar
        # escape times are printed to six digits: one at the time of this merger can lie
        # just below it, and one at the time of the next merger belongs to that one
        escape_from = t_merge_myr - _GWCAT_RECORD_TIME_RESOLUTION * abs(t_merge_myr)
        t_next = next_merger_myr[i]
        escape_until = isfinite(t_next) ? t_next - _GWCAT_RECORD_TIME_RESOLUTION * abs(t_next) : Inf
        # Names of the remnant until its next merger: the two of the record and both names of
        # every later record that is not compact and names one of them already
        lineage = Int[n for n in (c.name1, c.name2) if n > 0]
        for j in (i + 1):length(records)
            d = records[j]
            d.time_nb * tstar < t_next || break
            is_compact[j] && continue
            (d.name1 in lineage || d.name2 in lineage) || continue
            (d.name1 > 0 && !(d.name1 in lineage)) && push!(lineage, d.name1)
            (d.name2 > 0 && !(d.name2 in lineage)) && push!(lineage, d.name2)
        end
        t_remnant_escape = NaN
        for name in lineage, te in get(escape_times, name, Float64[])
            escape_from ≤ te < escape_until || continue
            (isnan(t_remnant_escape) || te < t_remnant_escape) && (t_remnant_escape = te)
        end

        push!(
            rows,
            GWMergerRow(;
                t_merge_nb = t,
                t_merge_myr = t * tstar,
                name1 = c.name1,
                name2 = c.name2,
                kstar1 = c.kstar1,
                kstar2 = c.kstar2,
                pair_class = pair_class(c.kstar1, c.kstar2),
                m1_msun = c.mass1_msun,
                m2_msun = c.mass2_msun,
                m_remnant_msun = c.mass_product_msun,
                mass_lost_msun = c.mass_lost_msun,
                channel = c.channel,
                a_trigger_au = a_trig,
                e_trigger = e_trig,
                q_peri_trigger_rs = q_rs,
                trigger_kind = _gwcat_trigger_kind(
                    trigger,
                    a_trig,
                    e_trig,
                    rs,
                    c.channel,
                    inspiral_done,
                ),
                v_kick_kms = v_kick,
                spin1 = spin1,
                spin2 = spin2,
                v_esc_kms = v_esc,
                retained = v_kick < v_esc,
                e_at_fref_hi = e_hi,
                generation = generation,
                span_primordial = span !== nothing && span.primordial,
                chi_remnant = fit === nothing ? NaN : fit.chi_remnant,
                mass_radiated_msun = fit === nothing ? NaN : fit.mass_radiated_msun,
                kick_option = fit === nothing ? KICK_OPTION_ABSENT : fit.kick_option,
                bh_spin_option = fit === nothing ? -1 : fit.bh_spin_option,
                v_esc_cluster_kms = v_esc_cluster,
                t_potential_myr = t_potential,
                t_remnant_escape_myr = t_remnant_escape,
            ),
        )
    end
    return rows
end

"""
    snapshot_cluster_escape(snapshots::AbstractVector{Snapshot}) -> Function

Provider of the `cluster_escape` argument of [`gw_merger_catalogue`](@ref) from the
snapshots of a run. The function it returns takes the time of a merger [N-body], a point
[N-body length] and `names`, the two bodies of the merger first, and returns
[`cluster_escape_speed`](@ref) without the bodies `names` in the last snapshot at or before
the merger, together with the time of that snapshot; `(NaN, NaN)` when no snapshot lies at
or before the merger. The potential is evaluated at the centre of mass of the first two
`names` in that snapshot (their positions there, weighted by their masses there) when both
are in it with a positive mass and the coordinates of a placed body (finite, and not those
of a ghost that the engine has parked far outside the system), which follows a host cluster
that moves between the snapshot and the merger; otherwise at the point. The snapshots may come
in any order.
"""
function snapshot_cluster_escape(snapshots::AbstractVector{Snapshot})
    times = Float64[time_nb(s.header) for s in snapshots]
    order = sortperm(times)
    return function (
        t_merge_nb::Float64,
        point_nb::NTuple{3,Float64},
        names::Union{Tuple{Vararg{Integer}},AbstractVector{<:Integer}},
    )
        chosen = 0
        # the header holds the time as a Float32, which can lie above the time it stands for
        latest = t_merge_nb + 1.0e-6 * max(1.0, abs(t_merge_nb))
        for i in order
            times[i] ≤ latest || break
            chosen = i
        end
        chosen == 0 && return (NaN, NaN)
        snap = snapshots[chosen]
        place = _gwcat_pair_centre(snap, names, point_nb)
        v_esc_nb = cluster_escape_speed(snap, place; exclude_names = names)
        return (v_esc_nb, times[chosen])
    end
end

"""
Coordinate [N-body length] from which a body of a snapshot is taken as parked, not placed: the
engine moves the ghost of a merged hierarchy to x = 10⁶ (`merge.f`) and, for a hierarchy above
a triple, writes its restored mass with that coordinate (`output.F`).
"""
const _GWCAT_PARKED_COORDINATE = 1.0e5

"""
Index of the body `name` in `snap` with a positive mass and coordinates that are finite and
below [`_GWCAT_PARKED_COORDINATE`](@ref) in magnitude; 0 without one.
"""
function _gwcat_snapshot_body(snap::Snapshot, name::Int)::Int
    for i in eachindex(snap.name)
        (Int(snap.name[i]) == name && snap.mass[i] > 0) || continue
        all(k -> abs(snap.pos[k, i]) < _GWCAT_PARKED_COORDINATE, 1:3) && return i
    end
    return 0
end

"""Centre of mass of the first two `names` in `snap` when both are found by `_gwcat_snapshot_body`, else `point`."""
function _gwcat_pair_centre(
    snap::Snapshot,
    names::Union{Tuple{Vararg{Integer}},AbstractVector{<:Integer}},
    point::NTuple{3,Float64},
)::NTuple{3,Float64}
    length(names) ≥ 2 || return point
    i1 = _gwcat_snapshot_body(snap, Int(names[1]))
    i2 = _gwcat_snapshot_body(snap, Int(names[2]))
    (i1 == 0 || i2 == 0) && return point
    m1 = Float64(snap.mass[i1])
    m2 = Float64(snap.mass[i2])
    M = m1 + m2
    return (
        (m1 * Float64(snap.pos[1, i1]) + m2 * Float64(snap.pos[1, i2])) / M,
        (m1 * Float64(snap.pos[2, i1]) + m2 * Float64(snap.pos[2, i2])) / M,
        (m1 * Float64(snap.pos[3, i1]) + m2 * Float64(snap.pos[3, i2])) / M,
    )
end

# ---------------------------------------------------------------------------
# CSV writers
# ---------------------------------------------------------------------------

"""CSV cell: floats with 12 significant digits and `NaN` as `NaN`, Bools as `true`/`false`, Symbols by name."""
_gwcat_cell(v::AbstractFloat)::String = isnan(v) ? "NaN" : @sprintf("%.12g", v)
_gwcat_cell(v)::String = string(v)

"""Write `rows` of type `T` as CSV, one column per field in declaration order; returns the path."""
function _gwcat_write(path::AbstractString, rows::AbstractVector, ::Type{T})::String where {T}
    _backup_existing(path)
    n_fields = fieldcount(T)
    open(path, "w") do io
        println(io, join(fieldnames(T), ","))
        for r in rows
            println(io, join(ntuple(f -> _gwcat_cell(getfield(r, f)), n_fields), ","))
        end
    end
    return String(path)
end

"""
    write_compact_binary_catalogue(path, rows::AbstractVector{CompactBinaryRow}) -> String

Write the compact-binary catalogue as CSV: a header of the field names of
[`CompactBinaryRow`](@ref) in declaration order, one line per row. Floats
carry 12 significant digits (`NaN` written as `NaN`), Bools `true`/`false`,
Symbols their names. An existing file is backed up, never overwritten.
Returns the path.

# Example
```julia
write_compact_binary_catalogue("compact_binary_catalogue.csv", rows)
```
"""
write_compact_binary_catalogue(
    path::AbstractString,
    rows::AbstractVector{CompactBinaryRow},
)::String = _gwcat_write(path, rows, CompactBinaryRow)

"""
    write_escaped_binary_catalogue(path, rows::AbstractVector{EscapedBinaryRow}) -> String

Write the escaped-binary catalogue as CSV, one column per field of
[`EscapedBinaryRow`](@ref) in declaration order, with the cell conventions of
[`write_compact_binary_catalogue`](@ref). An existing file is backed up.
Returns the path.

# Example
```julia
write_escaped_binary_catalogue("escaped_binary_catalogue.csv", rows)
```
"""
write_escaped_binary_catalogue(
    path::AbstractString,
    rows::AbstractVector{EscapedBinaryRow},
)::String = _gwcat_write(path, rows, EscapedBinaryRow)

"""
    write_gw_merger_catalogue(path, rows::AbstractVector{GWMergerRow}) -> String

Write the GW-merger catalogue as CSV, one column per field of
[`GWMergerRow`](@ref) in declaration order, with the cell conventions of
[`write_compact_binary_catalogue`](@ref). An existing file is backed up.
Returns the path.

# Example
```julia
write_gw_merger_catalogue("gw_merger_catalogue.csv", rows)
```
"""
write_gw_merger_catalogue(path::AbstractString, rows::AbstractVector{GWMergerRow})::String =
    _gwcat_write(path, rows, GWMergerRow)

# ---------------------------------------------------------------------------
# LDC galactic-binary export
# ---------------------------------------------------------------------------

# Columns of the galactic-binary table of the LDC Sangria data set (LDC manual, Tab. 3)
const _GWCAT_LDC_COLUMNS = (
    "EclipticLatitude",
    "EclipticLongitude",
    "Amplitude",
    "Frequency",
    "FrequencyDerivative",
    "Inclination",
    "Polarization",
    "InitialPhase",
    "ObservationDuration",
    "Cadence",
)
# Default observation span [s] (four Julian years) and cadence [s] of the LDC export
const _GWCAT_LDC_T_OBS_S = 4 * 365.25 * 86_400.0
const _GWCAT_LDC_CADENCE_S = 15.0

"""LDC cell: the shortest round-trip form of a finite float, an empty cell otherwise."""
_gwcat_ldc_cell(v::Float64)::String = isfinite(v) ? string(v) : ""

"""
    write_ldc_galactic_binaries(path, rows::AbstractVector{CompactBinaryRow};
                                distance_kpc, e_max = 0.01, t_obs_s = 4 × 365.25 × 86400,
                                cadence_s = 15.0, rng = nothing) -> String

Write the quasi-circular compact pairs of a compact-binary catalogue as a
galactic-binary table of the LISA Data Challenge: the columns, their order
and units follow the Sangria galactic-binary table (LDC manual, Tab. 3).

# Arguments
- `rows`: rows of [`compact_binary_catalogue`](@ref)
- `distance_kpc`: distance of every source [kpc]; > 0
- `e_max`: largest eccentricity of an exported pair; 0 < e_max < 1
- `t_obs_s`, `cadence_s`: observation span and sampling interval [s] of the
  `ObservationDuration` and `Cadence` columns; > 0. The defaults are this
  package's choice, not the values of a particular LDC data set: set them to
  those of the data set the table is combined with
- `rng`: random number generator of the sky position and orientation angles,
  `nothing` for empty angle cells

Of every pair (unordered `name1`, `name2`) the last record in `time_nb` is
taken; it is exported when its f₂₂ and both masses are finite and its
eccentricity is `e ≤ e_max`. The LDC galactic-binary waveform is that of a
circular orbit and cannot represent an eccentric source, hence the cut. The
columns are `EclipticLatitude` [rad], `EclipticLongitude` [rad], `Amplitude`
(`amp_ldc22_kpc / distance_kpc`, [`gw_amplitude_ldc`](@ref)), `Frequency`
(f₂₂ [Hz]), `FrequencyDerivative` (the circular chirp
(96/5)π^{8/3}(G𝓜/c³)^{5/3}f₂₂^{11/3} [Hz s⁻¹]), `Inclination`, `Polarization`,
`InitialPhase` [rad], `ObservationDuration` and `Cadence` [s]. With an `rng`
the angles are drawn isotropically per row in that order: latitude
asin(2u − 1), longitude 2πu, inclination acos(2u − 1), polarisation πu and
initial phase 2πu, u uniform on [0, 1). The distance is a catalogue-level
assumption, not a position of the pair in the Galaxy.

A first `#` line records `distance_kpc`, `e_max`, the number of pairs and the
number of exported rows; the header follows, then one row per exported pair
ordered by (`name1`, `name2`). Floats are written in their shortest
round-trip form, non-finite values as empty cells. An existing file is
backed up, never overwritten. Returns the path. Throws an `ArgumentError` for
a non-positive `distance_kpc`, `t_obs_s` or `cadence_s`, or `e_max` outside
(0, 1).

# Example
```julia
write_ldc_galactic_binaries("ldc_galactic_binaries.csv", rows; distance_kpc = 8.0,
                            rng = MersenneTwister(1))
```
"""
function write_ldc_galactic_binaries(
    path::AbstractString,
    rows::AbstractVector{CompactBinaryRow};
    distance_kpc::Real,
    e_max::Real = 0.01,
    t_obs_s::Real = _GWCAT_LDC_T_OBS_S,
    cadence_s::Real = _GWCAT_LDC_CADENCE_S,
    rng::Union{Nothing,AbstractRNG} = nothing,
)::String
    caller = "write_ldc_galactic_binaries"
    _gwcat_check_positive(distance_kpc, "distance_kpc", caller)
    _gwcat_check_positive(t_obs_s, "t_obs_s", caller)
    _gwcat_check_positive(cadence_s, "cadence_s", caller)
    (isfinite(e_max) && 0 < e_max < 1) ||
        throw(ArgumentError("$caller: e_max must lie in (0, 1); got $e_max"))
    d = Float64(distance_kpc)

    last_record = Dict{Tuple{Int,Int},CompactBinaryRow}()
    for r in rows
        key = _gwcat_key(r.name1, r.name2)
        prev = get(last_record, key, nothing)
        (prev === nothing || r.time_nb ≥ prev.time_nb) && (last_record[key] = r)
    end
    quasi_circular(r) =
        isfinite(r.f_gw22_hz) && isfinite(r.m1_msun) && isfinite(r.m2_msun) && r.e ≤ e_max
    selected =
        sort!(filter(quasi_circular, collect(values(last_record))); by = r -> (r.name1, r.name2))

    _backup_existing(path)
    open(path, "w") do io
        println(
            io,
            "# distance_kpc=$(d) e_max=$(Float64(e_max)) n_pairs=$(length(last_record)) " *
            "n_exported=$(length(selected))",
        )
        println(io, join(_GWCAT_LDC_COLUMNS, ","))
        for r in selected
            β = λ = ι = ψ = φ₀ = NaN
            if rng !== nothing
                β = asin(2 * rand(rng) - 1)
                λ = 2π * rand(rng)
                ι = acos(2 * rand(rng) - 1)
                ψ = π * rand(rng)
                φ₀ = 2π * rand(rng)
            end
            cells = (
                β,
                λ,
                r.amp_ldc22_kpc / d,
                r.f_gw22_hz,
                _gwcat_fdot_circular(r.mchirp_msun, r.f_gw22_hz),
                ι,
                ψ,
                φ₀,
                Float64(t_obs_s),
                Float64(cadence_s),
            )
            println(io, join(map(_gwcat_ldc_cell, cells), ","))
        end
    end
    return String(path)
end

# ---------------------------------------------------------------------------
# Observer-dependent catalogue
# ---------------------------------------------------------------------------

"""Flat ΛCDM of Planck 2018 (Planck Collaboration 2020, DOI 10.1051/0004-6361/201833910, Tab. 2, TT,TE,EE+lowE+lensing+BAO): H₀ [km s⁻¹ Mpc⁻¹] and Ω_m."""
const _GWCAT_H0 = 67.66
const _GWCAT_OMEGA_M = 0.3111

"""Luminosity distance [Mpc] at redshift `z` in the flat ΛCDM of `_GWCAT_H0`, `_GWCAT_OMEGA_M`."""
function _gwcat_luminosity_distance_mpc(z::Float64)::Float64
    E(x) = sqrt(_GWCAT_OMEGA_M * (1 + x)^3 + 1 - _GWCAT_OMEGA_M)
    return (1 + z) * (_GW_C / 1000 / _GWCAT_H0) * first(quadgk(x -> 1 / E(x), 0.0, z; rtol = 1e-10))
end

"""Redshift of the luminosity distance `d_mpc` [Mpc] (bisection on 0–20, to 10⁻¹² in z)."""
function _gwcat_redshift(d_mpc::Float64)::Float64
    lo, hi = 0.0, 20.0
    while hi - lo > 1e-12
        mid = (lo + hi) / 2
        _gwcat_luminosity_distance_mpc(mid) < d_mpc ? (lo = mid) : (hi = mid)
    end
    return (lo + hi) / 2
end

"""Row type of [`gw_observer_catalogue`](@ref)."""
Base.@kwdef struct GWObserverRow
    name1::Int
    name2::Int
    time_nb::Float64
    time_myr::Float64
    kstar1::Int
    kstar2::Int
    m1_msun::Float64
    m2_msun::Float64
    a_au::Float64
    e::Float64
    d_l_mpc::Float64
    z::Float64
    ecl_lat_rad::Float64
    ecl_lon_rad::Float64
    incl_rad::Float64
    psi_rad::Float64
    phi0_rad::Float64
    f_gw22_obs_hz::Float64
    snr_lisa::Float64
    t_obs_yr::Float64
    noise_model::Symbol
end

"""
    gw_observer_catalogue(rows::AbstractVector{CompactBinaryRow}; distance_kpc::Real,
                          t_obs_yr::Real = 4.0, confusion::Bool = true,
                          rng::AbstractRNG) -> Vector{GWObserverRow}

The observer-dependent columns of the GW/LISA catalogue schema for the last
record (in `time_nb`) of every compact pair of `rows` with a finite orbit:
the pair is placed at the luminosity distance `distance_kpc` [kpc] (`d_l_mpc`)
with the redshift `z` of the flat ΛCDM of Planck 2018 (H₀ = 67.66 km s⁻¹ Mpc⁻¹,
`Ω_m` = 0.3111, DOI 10.1051/0004-6361/201833910), an ecliptic latitude
asin(2u − 1), longitude 2πu, inclination acos(2u − 1), polarisation πu and
initial phase 2πu drawn from `rng` in that order (u uniform on [0, 1)), and
observed for `t_obs_yr` years with the [`lisa_psd`](@ref) curve (`confusion`
switches the Galactic confusion noise; `noise_model` is `:robson2019` or
`:robson2019_noconf`).

`f_gw22_obs_hz` = f₂₂/(1 + z). `snr_lisa` is the sky- and polarisation-averaged
SNR at the drawn inclination, ρ̄ [((1 + cos²ι)/2)² + cos²ι]^{1/2}/(4/5)^{1/2},
with ρ̄ the [`gw_snr`](@ref) of the detector-frame binary
(masses and semi-major axis scaled by 1 + z, so that the frequencies are
divided by it and the strain carries the redshifted chirp mass) at
`distance_kpc`; the inclination factor is that of the quadrupole n = 2 mode,
exact for circular orbits. `snr_lisa` is `NaN` for e > 0.99 or an observed f₂₂
outside 10⁻⁵–1 Hz. Rows are ordered by (`name1`, `name2`). Throws an
`ArgumentError` for a non-positive `distance_kpc` or `t_obs_yr`, or an
observation time without a confusion fit when `confusion` is set.

# Example
```julia
obs = gw_observer_catalogue(cat.compact; distance_kpc = 8.0, rng = MersenneTwister(1))
```
"""
function gw_observer_catalogue(
    rows::AbstractVector{CompactBinaryRow};
    distance_kpc::Real,
    t_obs_yr::Real = 4.0,
    confusion::Bool = true,
    rng::AbstractRNG,
)::Vector{GWObserverRow}
    caller = "gw_observer_catalogue"
    _gwcat_check_positive(distance_kpc, "distance_kpc", caller)
    _gwcat_check_positive(t_obs_yr, "t_obs_yr", caller)
    lisa_psd(1.0e-3; t_obs_yr, confusion)   # refuses an observation time without a confusion fit
    d_kpc = Float64(distance_kpc)
    d_mpc = d_kpc / 1000
    z = _gwcat_redshift(d_mpc)
    last_record = Dict{Tuple{Int,Int},CompactBinaryRow}()
    for r in rows
        key = _gwcat_key(r.name1, r.name2)
        prev = get(last_record, key, nothing)
        (prev === nothing || r.time_nb ≥ prev.time_nb) && (last_record[key] = r)
    end
    selected = sort!(
        filter(
            r -> _gwcat_valid_orbit(r.m1_msun, r.m2_msun, r.a_au, r.e),
            collect(values(last_record)),
        );
        by = r -> (r.name1, r.name2),
    )
    out = GWObserverRow[]
    for r in selected
        β = asin(2 * rand(rng) - 1)
        λ = 2π * rand(rng)
        ι = acos(2 * rand(rng) - 1)
        ψ = π * rand(rng)
        φ₀ = 2π * rand(rng)
        f_obs = r.f_gw22_hz / (1 + z)
        ρ = NaN
        if r.e ≤ _GWCAT_SNR_E_MAX && _GWCAT_SNR_F_RANGE[1] ≤ f_obs ≤ _GWCAT_SNR_F_RANGE[2]
            ρ̄ = gw_snr(
                r.m1_msun * (1 + z),
                r.m2_msun * (1 + z),
                r.a_au * (1 + z),
                r.e;
                distance_kpc = d_kpc,
                t_obs_yr,
                confusion,
            )
            ci = cos(ι)
            ρ = ρ̄ * sqrt((((1 + ci^2) / 2)^2 + ci^2) / 0.8)
        end
        push!(
            out,
            GWObserverRow(;
                name1 = r.name1,
                name2 = r.name2,
                time_nb = r.time_nb,
                time_myr = r.time_myr,
                kstar1 = r.kstar1,
                kstar2 = r.kstar2,
                m1_msun = r.m1_msun,
                m2_msun = r.m2_msun,
                a_au = r.a_au,
                e = r.e,
                d_l_mpc = d_mpc,
                z = z,
                ecl_lat_rad = β,
                ecl_lon_rad = λ,
                incl_rad = ι,
                psi_rad = ψ,
                phi0_rad = φ₀,
                f_gw22_obs_hz = f_obs,
                snr_lisa = ρ,
                t_obs_yr = Float64(t_obs_yr),
                noise_model = confusion ? :robson2019 : :robson2019_noconf,
            ),
        )
    end
    return out
end

"""
    write_gw_observer_catalogue(path, rows::AbstractVector{GWObserverRow}) -> String

Write the observer-dependent catalogue of [`gw_observer_catalogue`](@ref) as
CSV, one column per field of [`GWObserverRow`](@ref) in declaration order,
with the cell conventions of [`write_compact_binary_catalogue`](@ref). An
existing file is backed up, never overwritten. Returns the path.
"""
write_gw_observer_catalogue(path::AbstractString, rows::AbstractVector{GWObserverRow})::String =
    _gwcat_write(path, rows, GWObserverRow)
