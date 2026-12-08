# =============================================================================
# Hand-off records of compact KS pairs (gwhand.47)
# =============================================================================
#
#   file         writer   layout
#   gwhand.47    GWHAND   no header; one blank-separated line of 42 values per
#                         record (FORMAT 10 of gwhand.f), appended at a restart
#
# GWHAND writes the state of a KS pair of two compact bodies at the engine's
# coalescence test and on a fixed ladder of GW frequencies, for a waveform model
# that continues from the N-body integration. The file exists on the engine
# fork tags from v2026.07.29.

"""Values per record of `gwhand.47` (FORMAT 10 of `gwhand.f`)."""
const _GWHAND_RECORD_VALUES = 42

"""
    GWHandoffRecord

One hand-off record of `gwhand.47`, written by `gwhand.f` (FORMAT 10:
`2I3, E25.16E3, 3I10, 3I4, 25E25.16E3, I6, E25.16E3, 2I4, I10, 3E25.16E3`,
42 blank-separated values, no header line), from [`read_gw_handoff`](@ref).
Every quantity is in N-body units as written; the time is TIME + TOFF.

| # | Label | Field | Unit |
|---|---|---|---|
| 1 | KIND | `kind_code`: 1 coalescence test of KSINT, 2 coalescence test of UNPERT, 3 ladder rung reached in KSINT, 4 ladder rung reached in UNPERT | — |
| 2 | KLAD | `rung`: index 1–6 of the ladder frequency, 0 for a record of the coalescence test | — |
| 3 | TTOT | `time_nb` | NB |
| 4–6 | NAME(I1,I2,I) | `name1`, `name2`, `name_cm` (components and centre of mass) | — |
| 7–9 | K*(I1,I2,I) | `kstar1`, `kstar2`, `kstar_cm` | — |
| 10–11 | BODY(I1,I2) | `mass1_nb`, `mass2_nb` | NB |
| 12–14 | Q | `x_rel_nb`: position of body 1 with respect to body 2, from U0 as RESOLV forms it | NB |
| 15–17 | QDOT | `v_rel_nb`: velocity of body 1 with respect to body 2, from UDOT | NB |
| 18 | SEMI | `semi_nb`: −M/(2H), negative for a hyperbolic pair, 0 for H = 0 | NB |
| 19 | ECC | `ecc`, as KSINT forms it (1 for H = 0) | — |
| 20 | R | `r_nb`: separation from the regularized coordinates, U0·U0 | NB |
| 21 | R(IPAIR) | `r_pair_nb`: the separation the engine keeps for the pair | NB |
| 22 | T0(I) + TOFF | `t0_cm_nb`: time of the Taylor data of the centre of mass, on the time axis of field 3 (the engine's time offset included) | NB |
| 23–25 | X0(I) | `x_cm_nb`: position of the centre of mass at `t0_cm_nb` | NB |
| 26–28 | X0DOT(I) | `v_cm_nb`: its velocity | NB |
| 29–31 | 2F(I) | `a_cm_nb`: its acceleration | NB |
| 32–34 | 6FDOT(I) | `j_cm_nb`: its jerk | NB |
| 35 | LIST(1,I1) | `n_perturbers` | — |
| 36 | GAMMA | `gamma`: relative perturbation of the pair | — |
| 37 | KSLOW | `kslow`: slow-down index of the pair | — |
| 38 | LGHP | `perturber_list`: 1 perturber list of the pair, 2 neighbour list of the centre of mass (no perturber), 0 neither has a member | — |
| 39 | NAME(J) | `perturber_name`: nearest body of that list to the centre of mass (0 for none) | — |
| 40 | BODY(J) | `perturber_mass_nb` | NB |
| 41 | RP | `perturber_distance_nb`: its distance from the centre of mass | NB |
| 42 | FLAD | `f_rung_hz`: ladder frequency of the rung, 0 for a record of the coalescence test | Hz |

The two kinds ([`handoff_kind`](@ref)): a record of the coalescence test is
written when a pair meets the engine's merger condition (pericentre within 25
Schwarzschild radii, or TGR below the orbital period), before the merger is
carried out; a ladder record is written at the first check of a bound compact
pair at which its `f₂₂ = 2 f_orb` stands at or above more of the frequencies
10⁻⁴, 10⁻³, 10⁻², 10⁻¹, 1 and 10 Hz than the pair has recorded: one record, of
the highest rung reached, also when the pair is first checked above several.
The count of rungs is not part of the engine's dump, so the present rung of a
pair is written again after a restart and after a new regularization of the
pair. The nearest body and its distance are taken from the positions as the
engine holds them at the check, not predicted to the time of the record.
[`handoff_route`](@ref) tells which integrator wrote the record.
"""
Base.@kwdef struct GWHandoffRecord
    kind_code::Int
    rung::Int
    time_nb::Float64
    name1::Int
    name2::Int
    name_cm::Int
    kstar1::Int
    kstar2::Int
    kstar_cm::Int
    mass1_nb::Float64
    mass2_nb::Float64
    x_rel_nb::NTuple{3,Float64}
    v_rel_nb::NTuple{3,Float64}
    semi_nb::Float64
    ecc::Float64
    r_nb::Float64
    r_pair_nb::Float64
    t0_cm_nb::Float64
    x_cm_nb::NTuple{3,Float64}
    v_cm_nb::NTuple{3,Float64}
    a_cm_nb::NTuple{3,Float64}
    j_cm_nb::NTuple{3,Float64}
    n_perturbers::Int
    gamma::Float64
    kslow::Int
    perturber_list::Int
    perturber_name::Int
    perturber_mass_nb::Float64
    perturber_distance_nb::Float64
    f_rung_hz::Float64
end

"""
    handoff_kind(r::GWHandoffRecord) -> Symbol

`:coalescence` for a record of the engine's coalescence test (`kind_code` 1
or 2), `:ladder` for a record of a rung of the frequency ladder (`kind_code`
3 or 4).

# Example
```julia
records = read_gw_handoff(joinpath(dir, "gwhand.47"))
count(r -> handoff_kind(r) === :ladder, records)
```
"""
handoff_kind(r::GWHandoffRecord)::Symbol = r.kind_code ≤ 2 ? :coalescence : :ladder

"""
    handoff_route(r::GWHandoffRecord) -> Symbol

`:perturbed` for a record written by KSINT, the integrator of a perturbed KS
pair (`kind_code` 1 or 3), `:unperturbed` for one written by UNPERT, which
advances an unperturbed pair by whole orbits (`kind_code` 2 or 4).

# Example
```julia
handoff_route(first(read_gw_handoff(joinpath(dir, "gwhand.47"))))
```
"""
handoff_route(r::GWHandoffRecord)::Symbol = isodd(r.kind_code) ? :perturbed : :unperturbed

"""Three consecutive reals of the tokens `t`, from index `k`."""
_gwhand_vec(t::AbstractVector{<:AbstractString}, k::Int)::NTuple{3,Float64} =
    (_parse_fortran_real(t[k]), _parse_fortran_real(t[k + 1]), _parse_fortran_real(t[k + 2]))

"""Build a [`GWHandoffRecord`](@ref) from one line of `gwhand.47`."""
function _parse_gw_handoff_record(line::AbstractString)::GWHandoffRecord
    t = _binfile_tokens(line, _GWHAND_RECORD_VALUES, "gwhand.47")
    r(k) = _parse_fortran_real(t[k])
    i(k) = parse(Int, t[k])
    kind_code = i(1)
    1 ≤ kind_code ≤ 4 ||
        throw(ArgumentError("gwhand.47 record of KIND $kind_code, expected 1 to 4"))
    return GWHandoffRecord(;
        kind_code = kind_code,
        rung = i(2),
        time_nb = r(3),
        name1 = i(4),
        name2 = i(5),
        name_cm = i(6),
        kstar1 = i(7),
        kstar2 = i(8),
        kstar_cm = i(9),
        mass1_nb = r(10),
        mass2_nb = r(11),
        x_rel_nb = _gwhand_vec(t, 12),
        v_rel_nb = _gwhand_vec(t, 15),
        semi_nb = r(18),
        ecc = r(19),
        r_nb = r(20),
        r_pair_nb = r(21),
        t0_cm_nb = r(22),
        x_cm_nb = _gwhand_vec(t, 23),
        v_cm_nb = _gwhand_vec(t, 26),
        a_cm_nb = _gwhand_vec(t, 29),
        j_cm_nb = _gwhand_vec(t, 32),
        n_perturbers = i(35),
        gamma = r(36),
        kslow = i(37),
        perturber_list = i(38),
        perturber_name = i(39),
        perturber_mass_nb = r(40),
        perturber_distance_nb = r(41),
        f_rung_hz = r(42),
    )
end

"""`gwhand.47` has no header line."""
_gw_handoff_header_line(::AbstractString)::Bool = false

"""
    read_gw_handoff(path::AbstractString) -> Vector{GWHandoffRecord}

Read `gwhand.47`, the hand-off records of compact KS pairs written by
`gwhand.f` (engine fork tags from `v2026.07.29`), one
[`GWHandoffRecord`](@ref) per line, in file order. A line counts as a record
when it holds exactly 42 values that parse (reals with the three-digit
exponents of the engine, `1.5986314419680074E+000`) and a KIND of 1 to 4;
other lines are skipped and counted in one warning. A missing file raises an
error. The engine appends to the file, and the records of an interval that a
restart ran again are not removed here. [`gw_handoff_table`](@ref) marks
(`repeated`) those that the second pass wrote again, a rung or the
coalescence test of the same pair; a record of the discarded interval
without such a counterpart (a merger that the second pass did not repeat)
cannot be told from the file alone and stays, unmarked. The pipeline removes
the discarded records exactly, from the size of the file that it records at
each launch.

# Example
```julia
records = read_gw_handoff(joinpath(dir, "gwhand.47"))
rows = gw_handoff_table(records; tstar_myr = 0.85, rbar_pc = 1.0, zmbar_msun = 306.0,
                        vstar_kms = 1.15)
```
"""
function read_gw_handoff(path::AbstractString)::Vector{GWHandoffRecord}
    return _binfile_read(
        _parse_gw_handoff_record,
        GWHandoffRecord,
        path,
        "gwhand.47",
        _gw_handoff_header_line,
    )
end
