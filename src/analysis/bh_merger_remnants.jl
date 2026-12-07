# Remnant of a merger of two black holes: mass, spin and recoil from numerical-relativity fits, natal spins, and
# the probability that the remnant stays in a cluster of a given escape speed.
#
# Conventions: m₁ ≥ m₂, q = m₂/m₁ ≤ 1, index 1 is the heavier hole; spins are dimensionless magnitudes in [0, 1]
# with polar angles measured from the orbital angular momentum; speeds in km s⁻¹. The fits and their conventions
# are those of the engine's recoil routine from the fork tag v2026.07.28 on, so a `GW remnant:` record of a run
# is reproduced from the angles it prints.
#
#   Remnant mass   Jiménez-Forteza et al. 2017, DOI 10.1103/PhysRevD.95.064024 (aligned spin components)
#   Remnant spin   Hofmann, Barausse & Rezzolla 2016, DOI 10.3847/2041-8205/825/2/L19 (n_M = 3, n_J = 4)
#   Recoil         Lousto et al. 2012, DOI 10.1103/PhysRevD.85.084015, with the mass-asymmetry term of
#                  González et al. 2007, DOI 10.1103/PhysRevLett.98.091101
#   Natal spins    Belczynski et al. 2020, DOI 10.1051/0004-6361/201936528 (Geneva and MESA fits);
#                  Fuller & Ma 2019, DOI 10.3847/2041-8213/ab339b

# ---------------------------------------------------------------------------
# Coefficients of the fits
# ---------------------------------------------------------------------------

# Recoil: A, H [km s⁻¹], B, the angle ξ between the mass-asymmetry and the in-plane spin term [rad]
const _BHREM_KICK_A = 1.2e4
const _BHREM_KICK_B = -0.93
const _BHREM_KICK_H = 6.9e3
const _BHREM_KICK_ξ = deg2rad(145.0)
# Recoil: coefficients of the out-of-plane spin term (hang-up kick) [km s⁻¹]
const _BHREM_KICK_V11 = 3677.76
const _BHREM_KICK_VA = 2481.21
const _BHREM_KICK_VB = 1792.45
const _BHREM_KICK_VC = 1506.52

# Remnant spin: coefficients kᵢⱼ of the (n_M, n_J) = (3, 4) fit; element (i + 1, j + 1) multiplies η^(i+1) a^j
const _BHREM_HBR16_K34 = [
    NaN 3.39221 4.48865 -5.77101 -13.0459
    35.1278 -72.9336 -86.0036 93.7371 200.975
    -146.822 387.184 447.009 -467.383 -884.339
    223.911 -648.502 -697.177 753.738 1166.89
]
# Remnant spin: coefficient ξ of the effective spin of the (3, 4) fit
const _BHREM_HBR16_XI34 = 0.474046
const _BHREM_HBR16_K = let k = copy(_BHREM_HBR16_K34)
    # k₀₀ fixed by χ_f = 0.68646 for equal-mass non-spinning holes
    k[1, 1] = 16 * (0.68646 - sum(k[2:end, 1] ./ 4.0 .^ (3:(size(k, 1) + 1))) - sqrt(3) / 2)
    k
end

"""Natal spin models of [`bh_natal_spin`](@ref) and [`bh_retention_probability`](@ref)."""
const BH_NATAL_SPIN_MODELS = (:zero, :fuller, :mesa, :geneva)

# ---------------------------------------------------------------------------
# Argument checks
# ---------------------------------------------------------------------------

"""Throw an `ArgumentError` naming `caller` and `name` unless `x` is finite and positive."""
function _bhrem_check_positive(x::Real, name::String, caller::String)
    (isfinite(x) && x > 0) || throw(ArgumentError("$caller: $name = $x is not finite and positive"))
    return nothing
end

"""Throw an `ArgumentError` naming `caller` and `name` unless `x` is finite and non-negative."""
function _bhrem_check_nonnegative(x::Real, name::String, caller::String)
    (isfinite(x) && x ≥ 0) ||
        throw(ArgumentError("$caller: $name = $x is not finite and non-negative"))
    return nothing
end

"""Throw an `ArgumentError` naming `caller` and `name` unless `x` is finite."""
function _bhrem_check_finite(x::Real, name::String, caller::String)
    isfinite(x) || throw(ArgumentError("$caller: $name = $x is not finite"))
    return nothing
end

"""Throw an `ArgumentError` naming `caller` and `name` unless `lo ≤ x ≤ hi` (a non-finite `x` fails)."""
function _bhrem_check_interval(x::Real, lo::Int, hi::Int, name::String, caller::String)
    lo ≤ x ≤ hi || throw(ArgumentError("$caller: $name = $x is outside [$lo, $hi]"))
    return nothing
end

"""Mass ratio in (0, 1], spin magnitudes in [0, 1] and polar-angle cosines in [−1, 1], naming `caller`."""
function _bhrem_check_spins(
    q::Real,
    chi1::Real,
    chi2::Real,
    cos_theta1::Real,
    cos_theta2::Real,
    caller::String,
)
    0 < q ≤ 1 || throw(ArgumentError("$caller: q = $q is outside (0, 1]"))
    _bhrem_check_interval(chi1, 0, 1, "chi1", caller)
    _bhrem_check_interval(chi2, 0, 1, "chi2", caller)
    _bhrem_check_interval(cos_theta1, -1, 1, "cos_theta1", caller)
    _bhrem_check_interval(cos_theta2, -1, 1, "cos_theta2", caller)
    return nothing
end

"""Throw an `ArgumentError` naming `caller` unless `model` is one of [`BH_NATAL_SPIN_MODELS`](@ref)."""
function _bhrem_check_model(model::Symbol, caller::String)
    model in BH_NATAL_SPIN_MODELS || throw(
        ArgumentError(
            "$caller: unknown spin model :$model; one of " *
            join((repr(m) for m in BH_NATAL_SPIN_MODELS), ", "),
        ),
    )
    return nothing
end

# ---------------------------------------------------------------------------
# Remnant mass
# ---------------------------------------------------------------------------

"""Total mass, η (capped at 1/4), Ŝ, Δχ and √(1 − 4η) of the aligned-spin fit, the heavier hole first."""
function _bhrem_uib_setup(m1::Float64, m2::Float64, χ1::Float64, χ2::Float64)
    # The fit assumes m1 > m2; the spin difference changes sign on exchange
    if m2 > m1
        m1, m2 = m2, m1
        χ1, χ2 = χ2, χ1
    end
    m = m1 + m2
    η = min(m1 * m2 / m^2, 0.25)
    Ŝ = (χ1 * m1^2 + χ2 * m2^2) / (m1^2 + m2^2)
    Δχ = χ1 - χ2
    s14η = sqrt(max(1 - 4η, 0.0))
    return m, η, Ŝ, Δχ, s14η
end

"""Remnant mass of validated masses and aligned spin components, in the unit of the masses."""
function _bhrem_uib_final_mass(m1::Float64, m2::Float64, χ1::Float64, χ2::Float64)::Float64
    m, η, Ŝ, Δχ, s14η = _bhrem_uib_setup(m1, m2, χ1, χ2)
    b10, b20, b30, b50 = 0.346, 0.211, 0.128, -0.212
    a2, a3, a4 = 0.5609904135313374, -0.84667563764404, 3.145145224278187
    b1, b2, b3, b5 =
        -0.2091189048177395, -0.19709136361080587, -0.1588185739358418, 2.9852925538232014
    f20, f30, f50, f10, f21 =
        4.271313308472851, 31.08987570280556, 1.5673498395263061, 1.8083565298668276, 0.0
    d10, d11, d20 = -0.09803730445895877, -3.2283713377939134, 0.01118530335431078
    d30, d31 = -0.01978238971523653, -4.91667749015812
    f11, f31, f51 = 15.738082204419655, -243.6299258830685, -0.5808669012986468
    η2, η3, η4 = η^2, η^3, η^4
    Erad =
        (
            ((1 - 2 / 3 * sqrt(2)) * η + a2 * η2 + a3 * η3 + a4 * η4) * (
                1 +
                b10 * b1 * Ŝ * (f10 + f11 * η + (16 - 16 * f10 - 4 * f11) * η2) +
                b20 * b2 * Ŝ^2 * (f20 + f21 * η + (16 - 16 * f20 - 4 * f21) * η2) +
                b30 * b3 * Ŝ^3 * (f30 + f31 * η + (16 - 16 * f30 - 4 * f31) * η2)
            )
        ) / (1 + b50 * b5 * Ŝ * (f50 + f51 * η + (16 - 16 * f50 - 4 * f51) * η2)) +
        d10 * s14η * η2 * (1 + d11 * η) * Δχ +
        d30 * Ŝ * s14η * η * (1 + d31 * η) * Δχ +
        d20 * η3 * Δχ^2
    return m * (1 - Erad)
end

"""
    bh_remnant_mass(m1::Real, m2::Real, chi1_aligned::Real, chi2_aligned::Real) -> Float64

Mass of the remnant of a merger of two black holes, in the unit of `m1` and `m2`, from the
fit of the radiated energy for aligned spins of Jiménez-Forteza et al. (2017,
DOI 10.1103/PhysRevD.95.064024): M(1 − E), with M = m₁ + m₂ and E the radiated energy in
units of M, a function of η = m₁m₂/M² (capped at 1/4), Ŝ = (χ₁m₁² + χ₂m₂²)/(m₁² + m₂²)
and Δχ = χ₁ − χ₂. Spin components in the orbital plane do not enter.

| argument | meaning | unit |
|---|---|---|
| `m1`, `m2` | masses of the two holes, in either order | any one unit |
| `chi1_aligned` | spin component of the hole of mass `m1` along the orbital angular momentum, in [−1, 1] | — |
| `chi2_aligned` | the same for the hole of mass `m2` | — |

When `m2 > m1` the two holes are exchanged, the masses with their spins, so that index 1
is the heavier. Throws an `ArgumentError` naming the argument for a mass that is not
finite and positive, or a spin component that is not finite or lies outside [−1, 1].
"""
function bh_remnant_mass(m1::Real, m2::Real, chi1_aligned::Real, chi2_aligned::Real)::Float64
    caller = "bh_remnant_mass"
    _bhrem_check_positive(m1, "m1", caller)
    _bhrem_check_positive(m2, "m2", caller)
    _bhrem_check_interval(chi1_aligned, -1, 1, "chi1_aligned", caller)
    _bhrem_check_interval(chi2_aligned, -1, 1, "chi2_aligned", caller)
    return _bhrem_uib_final_mass(
        Float64(m1),
        Float64(m2),
        Float64(chi1_aligned),
        Float64(chi2_aligned),
    )
end

# ---------------------------------------------------------------------------
# Remnant spin
# ---------------------------------------------------------------------------

"""Radius, specific energy and specific angular momentum at the ISCO of a Kerr hole of spin `a` (G = c = M = 1)."""
function _bhrem_isco(a::Float64)::NTuple{3,Float64}
    Z1 = 1 + cbrt(1 - a^2) * (cbrt(1 + a) + cbrt(1 - a))
    Z2 = sqrt(3a^2 + Z1^2)
    r = 3 + Z2 - sign(a) * sqrt((3 - Z1) * (3 + Z1 + 2Z2))
    return r, sqrt(1 - 2 / (3r)), 2 / (3sqrt(3)) * (1 + 2sqrt(3r - 2))
end

"""Remnant spin magnitude of the (3, 4) fit for validated arguments, polar angles `θ1`, `θ2` in rad."""
function _bhrem_hbr16_spin(
    q::Float64,
    χ1::Float64,
    χ2::Float64,
    θ1::Float64,
    θ2::Float64,
    cosθ12::Float64,
)::Float64
    η = q / (1 + q)^2
    θ1c = θ1 + 0.024sin(θ1)
    θ2c = θ2 + 0.024sin(θ2)
    atot = (χ1 * cos(θ1c) + χ2 * cos(θ2c) * q^2) / (1 + q)^2
    aeff = atot + _BHREM_HBR16_XI34 * η * (χ1 * cos(θ1c) + χ2 * cos(θ2c))
    aeff = clamp(aeff, -1.0, 1.0)
    _, Eisco, Lisco = _bhrem_isco(aeff)
    s = 0.0
    for i in 1:size(_BHREM_HBR16_K, 1), j in 1:size(_BHREM_HBR16_K, 2)
        s += _BHREM_HBR16_K[i, j] * η^i * aeff^(j - 1)
    end
    ℓ = abs(Lisco - 2atot * (Eisco - 1) + s)
    # With the corrected polar angles the bracket is no squared norm: it is slightly
    # negative around the zero of the remnant spin, where the spin is taken as zero
    bracket =
        χ1^2 +
        χ2^2 * q^4 +
        2χ1 * χ2 * q^2 * cosθ12 +
        2(χ1 * cos(θ1c) + χ2 * q^2 * cos(θ2c)) * ℓ * q +
        (ℓ * q)^2
    χf = sqrt(max(bracket, 0.0)) / (1 + q)^2
    return min(χf, 1.0)
end

"""
    bh_remnant_spin(q::Real, chi1::Real, chi2::Real, cos_theta1::Real, cos_theta2::Real,
                    cos_theta12::Real) -> Float64

Dimensionless spin magnitude of the remnant of a merger of two black holes with generic
spins, from the fit of Hofmann, Barausse & Rezzolla (2016, DOI 10.3847/2041-8205/825/2/L19)
with `n_M = 3`, `n_J = 4`, capped at 1:

    χ = [χ₁² + χ₂²q⁴ + 2χ₁χ₂q² cos θ₁₂ + 2(χ₁ cos θ̃₁ + χ₂q² cos θ̃₂)ℓq + ℓ²q²]^(1/2) / (1 + q)²
    ℓ = |L(ã) − 2a(E(ã) − 1) + Σᵢⱼ kᵢⱼ η^(i+1) ã^j|,   η = q/(1 + q)²
    a = (χ₁ cos θ̃₁ + χ₂q² cos θ̃₂)/(1 + q)²,   ã = a + ξη(χ₁ cos θ̃₁ + χ₂ cos θ̃₂)

with θ̃ = θ + 0.024 sin θ for the two polar angles, ξ = 0.474046, ã clamped to [−1, 1], and
E, L the specific energy and orbital angular momentum at the ISCO of a Kerr hole of spin
ã. The coefficients kᵢⱼ are those of the paper's (3, 4) table; k₀₀ is fixed so that equal
masses without spins give χ = 0.68646. The paper fits the angle correction 0.024 with its
smaller coefficient set; its use with the (3, 4) table is a choice shared with the engine
routine, which moves the spin by at most the scatter of the fit, 0.006. With the
corrected angles the bracket of the first line is not a squared norm; where it is
negative (around the zero of the remnant spin: a heavier hole spinning against the
orbit at q ≲ 0.3) the spin is zero, as in the engine routine.

| argument | meaning | unit |
|---|---|---|
| `q` | mass ratio m₂/m₁, in (0, 1] | — |
| `chi1`, `chi2` | spin magnitudes of the heavier and the lighter hole, in [0, 1] | — |
| `cos_theta1`, `cos_theta2` | cosines of the polar angles θ₁, θ₂ of the two spins, in [−1, 1] | — |
| `cos_theta12` | cosine of the angle θ₁₂ between the two spins, in [−1, 1] | — |

Throws an `ArgumentError` naming the argument when it is not finite or lies outside its
range.
"""
function bh_remnant_spin(
    q::Real,
    chi1::Real,
    chi2::Real,
    cos_theta1::Real,
    cos_theta2::Real,
    cos_theta12::Real,
)::Float64
    caller = "bh_remnant_spin"
    _bhrem_check_spins(q, chi1, chi2, cos_theta1, cos_theta2, caller)
    _bhrem_check_interval(cos_theta12, -1, 1, "cos_theta12", caller)
    return _bhrem_hbr16_spin(
        Float64(q),
        Float64(chi1),
        Float64(chi2),
        acos(Float64(cos_theta1)),
        acos(Float64(cos_theta2)),
        Float64(cos_theta12),
    )
end

# ---------------------------------------------------------------------------
# Recoil
# ---------------------------------------------------------------------------

"""Recoil speeds (v, vₘ, v⊥, v∥) [km s⁻¹] of validated spin vectors (L̂ along z) at merger phase `Θ` [rad]."""
function _bhrem_kick_lousto(
    q::Float64,
    χ1v::NTuple{3,Float64},
    χ2v::NTuple{3,Float64},
    Θ::Float64,
)::NTuple{4,Float64}
    η = q / (1 + q)^2
    Δ = (χ1v .- q .* χ2v) ./ (1 + q)                 # heavier minus q × lighter
    χ̃ = (χ1v .+ q^2 .* χ2v) ./ (1 + q)^2
    Δ_par, Δ_perp = Δ[3], hypot(Δ[1], Δ[2])
    χ̃_par = χ̃[3]
    S_par = 2χ̃_par
    vm = _BHREM_KICK_A * η^2 * sqrt(max(1 - 4η, 0.0)) * (1 + _BHREM_KICK_B * η)
    vperp = _BHREM_KICK_H * η^2 * Δ_par
    vpar =
        16η^2 *
        Δ_perp *
        (
            _BHREM_KICK_V11 +
            _BHREM_KICK_VA * S_par +
            _BHREM_KICK_VB * S_par^2 +
            _BHREM_KICK_VC * S_par^3
        )
    vpar *= cos(Θ)
    v1 = vm + vperp * cos(_BHREM_KICK_ξ)
    v2 = vperp * sin(_BHREM_KICK_ξ)
    return (sqrt(v1^2 + v2^2 + vpar^2), vm, vperp, vpar)
end

"""
    bh_recoil(q::Real, chi1::Real, chi2::Real, cos_theta1::Real, cos_theta2::Real,
              delta_phi::Real, phase::Real)
        -> @NamedTuple{v_kms::Float64, v_m_kms::Float64, v_perp_kms::Float64, v_par_kms::Float64}

Recoil of the remnant of a merger of two black holes, from the fit of Lousto et al. (2012,
DOI 10.1103/PhysRevD.85.084015) with the mass-asymmetry term of González et al. (2007,
DOI 10.1103/PhysRevLett.98.091101):

    v  = [(vₘ + v⊥ cos ξ)² + (v⊥ sin ξ)² + v∥²]^(1/2)
    vₘ = A η² (1 − 4η)^(1/2) (1 + Bη),   η = q/(1 + q)²
    v⊥ = H η² Δz
    v∥ = 16η² (Δx² + Δy²)^(1/2) (V₁₁ + Va S + Vb S² + Vc S³) cos Θ
    Δ  = (χ₁ − qχ₂)/(1 + q),   S = 2(χ₁z + q²χ₂z)/(1 + q)²

with A = 1.2×10⁴ km s⁻¹, B = −0.93, H = 6.9×10³ km s⁻¹, ξ = 145°, V₁₁ = 3677.76, Va =
2481.21, Vb = 1792.45 and Vc = 1506.52 km s⁻¹. The orbital angular momentum lies along z
and the spin of the heavier hole in the x–z plane: χ₁ = χ₁(sin θ₁, 0, cos θ₁) and χ₂ =
χ₂(sin θ₂ cos Δφ, sin θ₂ sin Δφ, cos θ₂), with sin θ = (1 − cos²θ)^(1/2).

| argument | meaning | unit |
|---|---|---|
| `q` | mass ratio m₂/m₁, in (0, 1] | — |
| `chi1`, `chi2` | spin magnitudes of the heavier and the lighter hole, in [0, 1] | — |
| `cos_theta1`, `cos_theta2` | cosines of the polar angles θ₁, θ₂ of the two spins, in [−1, 1] | — |
| `delta_phi` | azimuth Δφ of spin 2 relative to spin 1 about the orbital angular momentum | rad |
| `phase` | merger phase Θ | rad |

| field | meaning | unit |
|---|---|---|
| `v_kms` | recoil speed v | km s⁻¹ |
| `v_m_kms` | mass-asymmetry term vₘ | km s⁻¹ |
| `v_perp_kms` | in-plane spin term v⊥, signed | km s⁻¹ |
| `v_par_kms` | out-of-plane spin term v∥ including cos Θ, signed | km s⁻¹ |

Throws an `ArgumentError` naming the argument for `q`, a magnitude or a cosine outside its
range, or a non-finite `delta_phi` or `phase`. Nothing is allocated.
"""
function bh_recoil(
    q::Real,
    chi1::Real,
    chi2::Real,
    cos_theta1::Real,
    cos_theta2::Real,
    delta_phi::Real,
    phase::Real,
)::@NamedTuple{v_kms::Float64, v_m_kms::Float64, v_perp_kms::Float64, v_par_kms::Float64}
    caller = "bh_recoil"
    _bhrem_check_spins(q, chi1, chi2, cos_theta1, cos_theta2, caller)
    _bhrem_check_finite(delta_phi, "delta_phi", caller)
    _bhrem_check_finite(phase, "phase", caller)
    c1, c2 = Float64(cos_theta1), Float64(cos_theta2)
    s1, s2 = sqrt(1 - c1^2), sqrt(1 - c2^2)
    Δφ = Float64(delta_phi)
    χ1v = Float64(chi1) .* (s1, 0.0, c1)
    χ2v = Float64(chi2) .* (s2 * cos(Δφ), s2 * sin(Δφ), c2)
    v, vm, vperp, vpar = _bhrem_kick_lousto(Float64(q), χ1v, χ2v, Float64(phase))
    return (v_kms = v, v_m_kms = vm, v_perp_kms = vperp, v_par_kms = vpar)
end

# ---------------------------------------------------------------------------
# Remnant of one merger
# ---------------------------------------------------------------------------

"""
    bh_merger_remnant(m1::Real, m2::Real, chi1::Real, chi2::Real; cos_theta1::Real = 1.0,
                      cos_theta2::Real = 1.0, delta_phi::Real = 0.0, phase::Real = 0.0)
        -> NamedTuple

Mass ratio, recoil, mass and spin of the remnant of a merger of two black holes with
generic spins: [`bh_recoil`](@ref), [`bh_remnant_mass`](@ref) of the spin components along
the orbital angular momentum and [`bh_remnant_spin`](@ref). Sources: Jiménez-Forteza et
al. 2017, DOI 10.1103/PhysRevD.95.064024 (mass); Hofmann, Barausse & Rezzolla 2016, DOI
10.3847/2041-8205/825/2/L19 (spin); Lousto et al. 2012, DOI 10.1103/PhysRevD.85.084015,
with González et al. 2007, DOI 10.1103/PhysRevLett.98.091101 (recoil).

| argument | meaning | unit |
|---|---|---|
| `m1`, `m2` | masses of the two holes, in either order | any one unit |
| `chi1`, `chi2` | spin magnitudes of the holes of mass `m1`, `m2`, in [0, 1] | — |
| `cos_theta1`, `cos_theta2` | cosines of the angles of these spins from the orbital angular momentum, in [−1, 1] | — |
| `delta_phi` | azimuth of spin 2 relative to spin 1 about the orbital angular momentum | rad |
| `phase` | merger phase Θ of [`bh_recoil`](@ref) | rad |

When `m2 > m1` the holes are exchanged, the masses with their spin magnitudes and polar
cosines, so that index 1 is the heavier; `delta_phi` keeps its value. The cosine of the
angle between the spins is sin θ₁ sin θ₂ cos Δφ + cos θ₁ cos θ₂, clamped to [−1, 1].

| field | meaning | unit |
|---|---|---|
| `q` | m₂/m₁ ≤ 1 | — |
| `eta` | m₁m₂/(m₁ + m₂)², capped at 1/4 | — |
| `v_kms`, `v_m_kms`, `v_perp_kms`, `v_par_kms` | recoil speed and its terms, as in [`bh_recoil`](@ref) | km s⁻¹ |
| `m_remnant` | remnant mass | unit of the masses |
| `chi_remnant` | remnant spin magnitude | — |
| `mass_radiated` | m₁ + m₂ minus the remnant mass | unit of the masses |

Throws an `ArgumentError` naming the argument for a mass that is not finite and positive,
a magnitude or a cosine outside its range, or a non-finite `delta_phi` or `phase`.
"""
function bh_merger_remnant(
    m1::Real,
    m2::Real,
    chi1::Real,
    chi2::Real;
    cos_theta1::Real = 1.0,
    cos_theta2::Real = 1.0,
    delta_phi::Real = 0.0,
    phase::Real = 0.0,
)::@NamedTuple{
    q::Float64,
    eta::Float64,
    v_kms::Float64,
    v_m_kms::Float64,
    v_perp_kms::Float64,
    v_par_kms::Float64,
    m_remnant::Float64,
    chi_remnant::Float64,
    mass_radiated::Float64,
}
    caller = "bh_merger_remnant"
    _bhrem_check_positive(m1, "m1", caller)
    _bhrem_check_positive(m2, "m2", caller)
    _bhrem_check_interval(chi1, 0, 1, "chi1", caller)
    _bhrem_check_interval(chi2, 0, 1, "chi2", caller)
    _bhrem_check_interval(cos_theta1, -1, 1, "cos_theta1", caller)
    _bhrem_check_interval(cos_theta2, -1, 1, "cos_theta2", caller)
    _bhrem_check_finite(delta_phi, "delta_phi", caller)
    _bhrem_check_finite(phase, "phase", caller)
    m₁, m₂ = Float64(m1), Float64(m2)
    χ₁, χ₂ = Float64(chi1), Float64(chi2)
    c₁, c₂ = Float64(cos_theta1), Float64(cos_theta2)
    if m₂ > m₁
        m₁, m₂ = m₂, m₁
        χ₁, χ₂ = χ₂, χ₁
        c₁, c₂ = c₂, c₁
    end
    Δφ = Float64(delta_phi)
    q = m₂ / m₁
    eta = min(m₁ * m₂ / (m₁ + m₂)^2, 0.25)
    kick = bh_recoil(q, χ₁, χ₂, c₁, c₂, Δφ, Float64(phase))
    s₁, s₂ = sqrt(1 - c₁^2), sqrt(1 - c₂^2)
    cosθ₁₂ = clamp(s₁ * s₂ * cos(Δφ) + c₁ * c₂, -1.0, 1.0)
    m_remnant = bh_remnant_mass(m₁, m₂, χ₁ * c₁, χ₂ * c₂)
    chi_remnant = bh_remnant_spin(q, χ₁, χ₂, c₁, c₂, cosθ₁₂)
    return (
        q = q,
        eta = eta,
        v_kms = kick.v_kms,
        v_m_kms = kick.v_m_kms,
        v_perp_kms = kick.v_perp_kms,
        v_par_kms = kick.v_par_kms,
        m_remnant = m_remnant,
        chi_remnant = chi_remnant,
        mass_radiated = m₁ + m₂ - m_remnant,
    )
end

# ---------------------------------------------------------------------------
# Natal spins
# ---------------------------------------------------------------------------

"""CO-core mass [M☉] of a direct-collapse black hole of mass `m` [M☉] (10 % neutrino loss), scaled by `f`."""
_bhrem_mco_of_mbh(m::Float64, f::Float64)::Float64 = f * (0.773 * m / 0.9 - 0.35)

"""Natal spin of the Geneva fit at CO-core mass `mco` [M☉] and metallicity `Z` (engine `bhspinfl = 4`)."""
function _bhrem_spin_geneva(mco::Float64, Z::Float64)::Float64
    alow, m2, m1, a, b =
        Z < 0.001 ? (0.25, 38.8, 32.0, -0.088, 3.666) :
        Z < 0.004 ? (0.0, 27.7, 18.0, -0.088, 2.434) :
        Z < 0.01 ? (0.25, 37.8, 31.0, -0.088, 3.578) : (0.13, 24.2, 16.0, -0.088, 2.258)
    s = mco <= m1 ? 0.85 : (mco < m2 ? a * mco + b : alow)
    return max(s, 0.0)
end

"""Natal spin of the MESA fit at CO-core mass `mco` [M☉] and metallicity `Z` (engine `bhspinfl = 5`)."""
function _bhrem_spin_mesa(mco::Float64, Z::Float64)::Float64
    a1, b1, a2, b2, m1 =
        Z < 0.001 ? (-0.0010, 0.125, 0.0, 0.0, 1e10) :
        Z < 0.004 ? (0.0076, 0.050, -0.0019, 0.165, 12.09) :
        Z < 0.01 ? (-0.0006, 0.105, 0.0, 0.0, 1e10) : (-0.0016, 0.115, 0.0, 0.0, 1e10)
    s = mco <= m1 ? a1 * mco + b1 : a2 * mco + b2
    return max(s, 0.0)
end

"""
    bh_natal_spin(model::Symbol, m_bh_msun::Real, metallicity::Real; mco_factor::Real = 1.0)
        -> Float64

Dimensionless natal spin magnitude of a black hole of mass `m_bh_msun` [M☉] formed at
metallicity `metallicity` (mass fraction Z), under one of the models of
[`BH_NATAL_SPIN_MODELS`](@ref):

| model | natal spin |
|---|---|
| `:zero` | 0 |
| `:fuller` | 0.01, efficient angular-momentum transport (Fuller & Ma 2019, DOI 10.3847/2041-8213/ab339b) |
| `:mesa` | MESA fit of Belczynski et al. (2020, DOI 10.1051/0004-6361/201936528) |
| `:geneva` | Geneva fit of the same paper |

The two fits are those of the engine (`bhspinfl = 4` Geneva, `5` MESA) and depend on the
CO-core mass M, estimated from the black-hole mass for a direct collapse with 10 %
neutrino loss: M = f (0.773 m/0.9 − 0.35) [M☉], with m = `m_bh_msun` and f = `mco_factor`.
Both are floored at 0. Geneva: χ = 0.85 for M ≤ m₁, aM + b for m₁ < M < m₂, and the last
column of the table for M ≥ m₂:

| metallicity | m₁ [M☉] | m₂ [M☉] | a [M☉⁻¹] | b | χ for M ≥ m₂ |
|---|---|---|---|---|---|
| Z < 0.001 | 32.0 | 38.8 | −0.088 | 3.666 | 0.25 |
| 0.001 ≤ Z < 0.004 | 18.0 | 27.7 | −0.088 | 2.434 | 0.0 |
| 0.004 ≤ Z < 0.01 | 31.0 | 37.8 | −0.088 | 3.578 | 0.25 |
| Z ≥ 0.01 | 16.0 | 24.2 | −0.088 | 2.258 | 0.13 |

MESA: χ = a₁M + b₁ for M ≤ m₁ and a₂M + b₂ above (one linear branch where no break is
listed):

| metallicity | a₁ [M☉⁻¹] | b₁ | m₁ [M☉] | a₂ [M☉⁻¹] | b₂ |
|---|---|---|---|---|---|
| Z < 0.001 | −0.0010 | 0.125 | — | — | — |
| 0.001 ≤ Z < 0.004 | 0.0076 | 0.050 | 12.09 | −0.0019 | 0.165 |
| 0.004 ≤ Z < 0.01 | −0.0006 | 0.105 | — | — | — |
| Z ≥ 0.01 | −0.0016 | 0.115 | — | — | — |

| argument | meaning | unit |
|---|---|---|
| `model` | one of [`BH_NATAL_SPIN_MODELS`](@ref) | — |
| `m_bh_msun` | black-hole mass, finite and positive | M☉ |
| `metallicity` | metallicity Z, finite and ≥ 0 | — |
| `mco_factor` | factor f on the CO-core mass, finite and positive | — |

Throws an `ArgumentError` for an unknown model, listing the models, and naming the
argument for a value outside its range.
"""
function bh_natal_spin(
    model::Symbol,
    m_bh_msun::Real,
    metallicity::Real;
    mco_factor::Real = 1.0,
)::Float64
    caller = "bh_natal_spin"
    _bhrem_check_model(model, caller)
    _bhrem_check_positive(m_bh_msun, "m_bh_msun", caller)
    _bhrem_check_nonnegative(metallicity, "metallicity", caller)
    _bhrem_check_positive(mco_factor, "mco_factor", caller)
    model === :zero && return 0.0
    model === :fuller && return 0.01
    Z = Float64(metallicity)
    mco = _bhrem_mco_of_mbh(Float64(m_bh_msun), Float64(mco_factor))
    model === :mesa && return _bhrem_spin_mesa(mco, Z)
    return _bhrem_spin_geneva(mco, Z)
end

# ---------------------------------------------------------------------------
# Retention in a cluster
# ---------------------------------------------------------------------------

"""Element of the sorted sample `sorted` at probability `p` by the nearest-rank rule."""
_bhrem_nearest_rank(sorted::Vector{Float64}, p::Float64)::Float64 =
    sorted[clamp(ceil(Int, p * length(sorted)), 1, length(sorted))]

"""
    bh_retention_probability(m1::Real, m2::Real, v_esc_kms::Real; rng::AbstractRNG,
                             n_draws::Integer = 20_000, spin_model::Symbol = :mesa,
                             orientation::Symbol = :isotropic, metallicity::Real = 0.001,
                             chi1 = nothing, chi2 = nothing, mco_factor::Real = 1.0)
        -> NamedTuple

Probability that the remnant of a merger of two black holes of masses `m1`, `m2` [M☉]
stays in a cluster of escape speed `v_esc_kms` [km s⁻¹], by Monte Carlo over the spin
directions and the merger phase with [`bh_merger_remnant`](@ref) (sources: Jiménez-Forteza
et al. 2017, DOI 10.1103/PhysRevD.95.064024; Hofmann, Barausse & Rezzolla 2016, DOI
10.3847/2041-8205/825/2/L19; Lousto et al. 2012, DOI 10.1103/PhysRevD.85.084015;
González et al. 2007, DOI 10.1103/PhysRevLett.98.091101).

The spin magnitudes are `chi1`, `chi2` when given, each of the hole of the mass passed in
the same position, otherwise [`bh_natal_spin`](@ref) of `spin_model` for the respective
mass at `metallicity` with `mco_factor`; they are fixed once, and the holes ordered
heavier first, before the draws. Each draw takes from `rng`, in this order:

- `orientation = :isotropic`: the two polar cosines 2u − 1, the azimuth Δφ = 2πu of spin
  2 relative to spin 1 and the phase Θ = 2πu, u uniform on [0, 1) (the order of the engine
  routine);
- `orientation = :aligned`: both spins along the orbital angular momentum, Δφ = 0, and
  the phase Θ = 2πu.

| argument | meaning | unit |
|---|---|---|
| `m1`, `m2` | masses of the two holes, in either order | M☉ |
| `v_esc_kms` | escape speed, finite and ≥ 0 | km s⁻¹ |
| `rng` | random-number generator of the draws | — |
| `n_draws` | number of draws, ≥ 1 | — |
| `spin_model` | one of [`BH_NATAL_SPIN_MODELS`](@ref) | — |
| `orientation` | `:isotropic` or `:aligned` | — |
| `metallicity` | metallicity Z of the natal spins, finite and ≥ 0 | — |
| `chi1`, `chi2` | spin magnitudes in [0, 1], or `nothing` for the natal spin | — |
| `mco_factor` | factor on the CO-core mass of [`bh_natal_spin`](@ref), finite and positive | — |

| field | meaning | unit |
|---|---|---|
| `p_retained` | fraction of draws with a recoil speed below `v_esc_kms` | — |
| `standard_error` | binomial standard error (p(1 − p)/n)^(1/2) of `p_retained` | — |
| `v_median_kms`, `v_q05_kms`, `v_q95_kms` | median, 5 % and 95 % quantiles of the recoil speed | km s⁻¹ |
| `m_remnant_mean` | mean remnant mass over the draws | M☉ |
| `chi_remnant_mean` | mean remnant spin magnitude over the draws | — |
| `chi1`, `chi2` | spin magnitudes used, heavier hole first | — |
| `n_draws` | number of draws | — |

The recoil alone is compared with the escape speed: the motion of the pair in the cluster
and the depth of the potential at the place of the merger enter through the `v_esc_kms` the
caller passes. The natal models describe holes formed from stars; a hole that is itself
the remnant of a merger carries the spin of that remnant (`chi_remnant` of
[`bh_merger_remnant`](@ref)), to be passed as `chi1` or `chi2`.

One vector of `n_draws` recoil speeds is allocated; the draws allocate nothing. Throws an
`ArgumentError` naming the argument for a value outside its range, an unknown spin model
or an orientation other than `:isotropic` and `:aligned`.
"""
function bh_retention_probability(
    m1::Real,
    m2::Real,
    v_esc_kms::Real;
    rng::AbstractRNG,
    n_draws::Integer = 20_000,
    spin_model::Symbol = :mesa,
    orientation::Symbol = :isotropic,
    metallicity::Real = 0.001,
    chi1::Union{Nothing,Real} = nothing,
    chi2::Union{Nothing,Real} = nothing,
    mco_factor::Real = 1.0,
)::@NamedTuple{
    p_retained::Float64,
    standard_error::Float64,
    v_median_kms::Float64,
    v_q05_kms::Float64,
    v_q95_kms::Float64,
    m_remnant_mean::Float64,
    chi_remnant_mean::Float64,
    chi1::Float64,
    chi2::Float64,
    n_draws::Int,
}
    caller = "bh_retention_probability"
    _bhrem_check_positive(m1, "m1", caller)
    _bhrem_check_positive(m2, "m2", caller)
    _bhrem_check_nonnegative(v_esc_kms, "v_esc_kms", caller)
    n_draws ≥ 1 || throw(ArgumentError("$caller: n_draws = $n_draws is not ≥ 1"))
    _bhrem_check_model(spin_model, caller)
    orientation in (:isotropic, :aligned) || throw(
        ArgumentError("$caller: orientation = :$orientation is not one of :isotropic, :aligned"),
    )
    _bhrem_check_nonnegative(metallicity, "metallicity", caller)
    _bhrem_check_positive(mco_factor, "mco_factor", caller)
    chi1 === nothing || _bhrem_check_interval(chi1, 0, 1, "chi1", caller)
    chi2 === nothing || _bhrem_check_interval(chi2, 0, 1, "chi2", caller)

    m₁, m₂ = Float64(m1), Float64(m2)
    χ₁ = chi1 === nothing ? bh_natal_spin(spin_model, m₁, metallicity; mco_factor) : Float64(chi1)
    χ₂ = chi2 === nothing ? bh_natal_spin(spin_model, m₂, metallicity; mco_factor) : Float64(chi2)
    if m₂ > m₁
        m₁, m₂ = m₂, m₁
        χ₁, χ₂ = χ₂, χ₁
    end
    n = Int(n_draws)
    v_esc = Float64(v_esc_kms)
    isotropic = orientation === :isotropic
    v = Vector{Float64}(undef, n)
    n_retained = 0
    m_sum = 0.0
    χ_sum = 0.0
    for k in 1:n
        if isotropic
            c₁ = 2rand(rng) - 1
            c₂ = 2rand(rng) - 1
            Δφ = 2π * rand(rng)
            Θ = 2π * rand(rng)
        else
            c₁ = 1.0
            c₂ = 1.0
            Δφ = 0.0
            Θ = 2π * rand(rng)
        end
        r = bh_merger_remnant(
            m₁,
            m₂,
            χ₁,
            χ₂;
            cos_theta1 = c₁,
            cos_theta2 = c₂,
            delta_phi = Δφ,
            phase = Θ,
        )
        v[k] = r.v_kms
        n_retained += r.v_kms < v_esc
        m_sum += r.m_remnant
        χ_sum += r.chi_remnant
    end
    sort!(v)
    p = n_retained / n
    return (
        p_retained = p,
        standard_error = sqrt(p * (1 - p) / n),
        v_median_kms = _bhrem_nearest_rank(v, 0.5),
        v_q05_kms = _bhrem_nearest_rank(v, 0.05),
        v_q95_kms = _bhrem_nearest_rank(v, 0.95),
        m_remnant_mean = m_sum / n,
        chi_remnant_mean = χ_sum / n,
        chi1 = χ₁,
        chi2 = χ₂,
        n_draws = n,
    )
end

# ---------------------------------------------------------------------------
# Retention of the recorded mergers
# ---------------------------------------------------------------------------

"""
    BHMergerRetentionRow

Retention of the remnant of one recorded merger of two black holes under one spin model and
one spin orientation, a row of [`bh_merger_retention`](@ref). Names and masses are in the
order of the [`GWMergerRow`](@ref) of the merger.

| field | meaning | unit |
|---|---|---|
| `t_merge_myr` | time of the merger | Myr |
| `name1`, `name2` | component names | — |
| `m1_msun`, `m2_msun` | component masses before the merger | M☉ |
| `generation` | generation of the merger, as in [`GWMergerRow`](@ref) | — |
| `v_esc_cluster_kms` | escape speed from the cluster at the place of the merger | km s⁻¹ |
| `spin_model` | one of [`BH_NATAL_SPIN_MODELS`](@ref), or `:recorded` | — |
| `orientation` | spin directions, `:isotropic` or `:aligned` | — |
| `chi1`, `chi2` | spin magnitudes of the heavier and the lighter hole | — |
| `p_retained` | probability that the remnant stays; `NaN` without an escape speed | — |
| `standard_error` | binomial standard error of `p_retained`; `NaN` without an escape speed | — |
| `v_median_kms`, `v_q05_kms`, `v_q95_kms` | median, 5 % and 95 % quantiles of the recoil speed | km s⁻¹ |
| `m_remnant_mean_msun` | mean remnant mass over the draws | M☉ |
| `chi_remnant_mean` | mean remnant spin magnitude over the draws | — |
| `v_kick_kms` | recoil speed of the merger in the engine's record | km s⁻¹ |
| `kick_option` | `kicktype` of the run in the engine's record of the merger | — |
| `upper_limit` | merger of a later generation in a run without recoil | — |

`spin_model = :recorded` takes the spins the engine stored for the two bodies, which for a
remnant of an earlier merger is the spin of that remnant on engine tags from `v2026.07.28`.
`v_kick_kms` and `kick_option` are the engine's record of the same merger. `upper_limit`
marks a merger of a later generation (`generation ≥ 2`) in a run without recoil
(`kick_option = -2`): its progenitor remnant was kept by construction, so the count of such
mergers is an upper limit.
"""
Base.@kwdef struct BHMergerRetentionRow
    t_merge_myr::Float64
    name1::Int
    name2::Int
    m1_msun::Float64
    m2_msun::Float64
    generation::Int
    v_esc_cluster_kms::Float64
    spin_model::Symbol
    orientation::Symbol
    chi1::Float64
    chi2::Float64
    p_retained::Float64
    standard_error::Float64
    v_median_kms::Float64
    v_q05_kms::Float64
    v_q95_kms::Float64
    m_remnant_mean_msun::Float64
    chi_remnant_mean::Float64
    v_kick_kms::Float64
    kick_option::Int
    upper_limit::Bool
end

"""
    bh_merger_retention(mergers::AbstractVector{GWMergerRow}; rng::AbstractRNG, metallicity::Real,
                        n_draws::Integer = 20_000, spin_models = BH_NATAL_SPIN_MODELS,
                        orientations = (:isotropic, :aligned), mco_factor::Real = 1.0)
        -> Vector{BHMergerRetentionRow}

Retention table of the recorded mergers of two black holes: for each merger, the probability of
[`bh_retention_probability`](@ref) that its remnant stays in the cluster at the escape speed
`v_esc_cluster_kms` of its [`GWMergerRow`](@ref), under several spin assumptions, one
[`BHMergerRetentionRow`](@ref) each.

A merger takes part when both components are black holes (`kstar1 = kstar2 = 14`) with
finite, positive masses; the others give no rows. The mergers are walked in the order given,
and the rows of one merger follow in this order:

1. for a first-generation merger (`generation = 1`), one row per model of `spin_models`
   (outer loop) and orientation of `orientations` (inner loop), with the natal spins of the
   model at `metallicity` and `mco_factor`;
2. when the merger carries the spins of its two bodies (finite `spin1` and `spin2` from a
   `GW remnant:` line, that is `kick_option` present: engine tags from `v2026.07.28`), one
   row with `spin_model = :recorded` and `orientation = :isotropic`, with these spins
   clamped to [0, 1]. On earlier tags the spins of the catalogue are the remnant's, written
   twice, and give no row.

Natal models are applied to first-generation mergers only, because a remnant of an earlier
merger does not carry a natal spin. When `v_esc_cluster_kms` is not finite the draws are made
with an escape speed of 0 and `p_retained`, `standard_error` are `NaN`; the quantiles and the
means stand. All draws take from the one `rng`, merger after merger and row after row in the
order above, so the stream does not depend on which escape speeds are known.

| argument | meaning | unit |
|---|---|---|
| `mergers` | rows of [`gw_merger_catalogue`](@ref) | — |
| `rng` | random-number generator of all the draws | — |
| `metallicity` | metallicity Z of the natal spins, finite and ≥ 0 | — |
| `n_draws` | draws per row, ≥ 1 | — |
| `spin_models` | natal spin models, each one of [`BH_NATAL_SPIN_MODELS`](@ref) | — |
| `orientations` | spin orientations, each `:isotropic` or `:aligned` | — |
| `mco_factor` | factor on the CO-core mass of [`bh_natal_spin`](@ref), finite and positive | — |

Throws an `ArgumentError` naming the function and the value for an unknown spin model or
orientation, and naming the argument for `n_draws`, `metallicity` or `mco_factor` out of
range; the arguments are checked before any draw.
"""
function bh_merger_retention(
    mergers::AbstractVector{GWMergerRow};
    rng::AbstractRNG,
    metallicity::Real,
    n_draws::Integer = 20_000,
    spin_models = BH_NATAL_SPIN_MODELS,
    orientations = (:isotropic, :aligned),
    mco_factor::Real = 1.0,
)::Vector{BHMergerRetentionRow}
    caller = "bh_merger_retention"
    for model in spin_models
        model in BH_NATAL_SPIN_MODELS || throw(
            ArgumentError(
                "$caller: unknown spin model $(repr(model)); one of " *
                join((repr(m) for m in BH_NATAL_SPIN_MODELS), ", "),
            ),
        )
    end
    for orientation in orientations
        orientation in (:isotropic, :aligned) || throw(
            ArgumentError(
                "$caller: orientation = $(repr(orientation)) is not one of :isotropic, :aligned",
            ),
        )
    end
    n_draws ≥ 1 || throw(ArgumentError("$caller: n_draws = $n_draws is not ≥ 1"))
    _bhrem_check_nonnegative(metallicity, "metallicity", caller)
    _bhrem_check_positive(mco_factor, "mco_factor", caller)

    models = Symbol[m for m in spin_models]
    orients = Symbol[o for o in orientations]
    cases = NTuple{2,Symbol}[]
    rows = BHMergerRetentionRow[]
    for g in mergers
        (g.kstar1 == 14 && g.kstar2 == 14) || continue
        (isfinite(g.m1_msun) && g.m1_msun > 0 && isfinite(g.m2_msun) && g.m2_msun > 0) || continue
        empty!(cases)
        if g.generation == 1
            for model in models, orientation in orients
                push!(cases, (model, orientation))
            end
        end
        # the spins of the two bodies are in the record from the engine tag with the remnant
        # line on; before it the recoil line held the spin of the remnant, written twice
        recorded = g.kick_option != KICK_OPTION_ABSENT && isfinite(g.spin1) && isfinite(g.spin2)
        recorded && push!(cases, (:recorded, :isotropic))
        known = isfinite(g.v_esc_cluster_kms)
        v = known ? g.v_esc_cluster_kms : 0.0
        for (model, orientation) in cases
            r = if model === :recorded
                bh_retention_probability(
                    g.m1_msun,
                    g.m2_msun,
                    v;
                    rng,
                    n_draws,
                    orientation = :isotropic,
                    chi1 = clamp(g.spin1, 0.0, 1.0),
                    chi2 = clamp(g.spin2, 0.0, 1.0),
                    metallicity,
                    mco_factor,
                )
            else
                bh_retention_probability(
                    g.m1_msun,
                    g.m2_msun,
                    v;
                    rng,
                    n_draws,
                    spin_model = model,
                    orientation,
                    metallicity,
                    mco_factor,
                )
            end
            push!(
                rows,
                BHMergerRetentionRow(;
                    t_merge_myr = g.t_merge_myr,
                    name1 = g.name1,
                    name2 = g.name2,
                    m1_msun = g.m1_msun,
                    m2_msun = g.m2_msun,
                    generation = g.generation,
                    v_esc_cluster_kms = g.v_esc_cluster_kms,
                    spin_model = model,
                    orientation = orientation,
                    chi1 = r.chi1,
                    chi2 = r.chi2,
                    p_retained = known ? r.p_retained : NaN,
                    standard_error = known ? r.standard_error : NaN,
                    v_median_kms = r.v_median_kms,
                    v_q05_kms = r.v_q05_kms,
                    v_q95_kms = r.v_q95_kms,
                    m_remnant_mean_msun = r.m_remnant_mean,
                    chi_remnant_mean = r.chi_remnant_mean,
                    v_kick_kms = g.v_kick_kms,
                    kick_option = g.kick_option,
                    upper_limit = g.generation ≥ 2 && g.kick_option == -2,
                ),
            )
        end
    end
    return rows
end

"""
    write_bh_merger_retention(path, rows::AbstractVector{BHMergerRetentionRow}) -> String

Write the retention table of [`bh_merger_retention`](@ref) to `path` as CSV and return the path.

The columns are the fields of [`BHMergerRetentionRow`](@ref) in declaration order, with the cell
conventions of [`write_compact_binary_catalogue`](@ref); an existing file is backed up.
"""
write_bh_merger_retention(
    path::AbstractString,
    rows::AbstractVector{BHMergerRetentionRow},
)::String = _gwcat_write(path, rows, BHMergerRetentionRow)
