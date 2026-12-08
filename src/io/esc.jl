# =============================================================================
# Reader for Nbody6++ esc.11 (escaper data, formatted ASCII)
# =============================================================================
#
# esc.11 records particles that escape the cluster. The Fortran writer
# (escape.F, format `1X,1P,9E13.5,I4,I10,16E13.5`) emits per line:
#
#   token  column        unit
#   1      TTOT          NB time
#   2      BODY          NB mass
#   3      RI            NB distance at escape
#   4      VI            NB speed at escape
#   5      STEP          NB timestep
#   6      TESC = T[Myr] escape time [Myr]
#   7      BESC = M[M*]  mass at escape [M☉]
#   8      EESC          escape energy
#   9      VKM  = VI[km/s] escape velocity [km/s]
#   10     KSTARI = K*   stellar type
#   11     NAMEI         particle identifier (NAME)
#   12     ANGLE PHI     azimuth of the escaper's position, shifted by a quarter turn (below) [deg]
#   13     ANGLE THETA   elevation of that position from the xy-plane [deg], [-90, 90]
#   20     ZKIN          total kinetic energy of the cluster at the removal [NB]
#   22     ECRIT         critical energy per unit mass [NB]; set for KZ(14) = 1, 2 only
#   23     ZMASS         total mass of the cluster [NB]
#   others of 14–27      SSE quantities, energy budget, tidal terms
#
# The physical-unit quantities live in tokens 6–13, NOT 1–6 (the first five
# columns are NB-unit diagnostics). Binary escapers go to unit 31 (escbin.31),
# so every esc.11 data line has this single shape (27 tokens in full). Tokens 1,
# 20, 22 and 23 fill the N-body fields of the record.

"""
    _escape_azimuth(phi_deg) -> Float64

Azimuth [deg] in `[0, 360)` of an escaper's position from the engine's `ANGLE PHI`. With the
position `(X, Y, Z)` of the escaper from the density centre, `escape.F` writes
`90° + atan(Y/X)` for `Y > 0` and `270° + atan(Y/X)` otherwise: the azimuth `atan(Y, X)` moved
a quarter turn forwards in the first and third quadrants and backwards in the second and
fourth. The map is one to one away from the coordinate axes, so the azimuth is recovered by
quadrant of the written angle; a position within the print precision of an axis keeps an
ambiguity of half a turn.
"""
function _escape_azimuth(phi_deg::Real)::Float64
    φ = Float64(phi_deg)
    back = (90.0 < φ ≤ 180.0) || (270.0 < φ ≤ 360.0)
    return mod(φ + (back ? -90.0 : 90.0), 360.0)
end

"""
    _escape_optional_real(tokens, j) -> Float64

Token `j` of an esc.11 line as a real; `NaN` when the line is shorter or the token does
not parse.
"""
function _escape_optional_real(tokens::AbstractVector{<:AbstractString}, j::Int)::Float64
    j ≤ length(tokens) || return NaN
    try
        return _parse_fortran_real(tokens[j])
    catch e
        e isa ArgumentError || rethrow()
        return NaN
    end
end

"""
    read_escapers(path::AbstractString) -> Vector{EscaperRecord}

Parse the esc.11 file and return a vector of `EscaperRecord` (physical
units: Myr, M☉, km/s, degrees). Skips blank lines and the header (the line
starting with `TTOT`); a data line with fewer than 13 tokens (the direction
angles in tokens 12–13 are part of the record; real files carry 27 tokens per
line) or a field that does not parse is skipped and counted in one warning.
Real fields with a glued exponent (`1.08726-157`) are read. `phi_deg` of a record is the
azimuth of the escaper's position, formed from the engine's `ANGLE PHI`, which is not that
azimuth but a quadrant-wise shift of it. `time_nb` is token 1; `kinetic_energy_nb`,
`e_crit_nb` and `cluster_mass_nb` are tokens 20, 22 and 23 of a line with at least 23
tokens and `NaN` on a shorter line. A token of these four that does not parse gives `NaN`
for its field and keeps the record.
"""
function read_escapers(path::AbstractString)::Vector{EscaperRecord}
    isfile(path) || error("Escaper file not found: $path")

    records = EscaperRecord[]
    n_skipped = 0

    for line in eachline(path)
        stripped = strip(line)
        isempty(stripped) && continue
        startswith(stripped, '#') && continue
        # Column header of escape.F
        startswith(stripped, "TTOT") && continue

        tokens = split(stripped)
        if length(tokens) < 13
            n_skipped += 1
            continue
        end

        try
            tesc = _parse_fortran_real(tokens[6])
            besc = _parse_fortran_real(tokens[7])
            eesc = _parse_fortran_real(tokens[8])
            vkm = _parse_fortran_real(tokens[9])
            kstar = parse(Int, tokens[10])
            namei = parse(Int, tokens[11])
            phi = _escape_azimuth(_parse_fortran_real(tokens[12]))
            theta = _parse_fortran_real(tokens[13])
            t_nb = _escape_optional_real(tokens, 1)
            # The cluster quantities only from a line that holds all three
            complete = length(tokens) ≥ 23
            zkin = complete ? _escape_optional_real(tokens, 20) : NaN
            ecrit = complete ? _escape_optional_real(tokens, 22) : NaN
            zmass = complete ? _escape_optional_real(tokens, 23) : NaN
            push!(
                records,
                EscaperRecord(
                    tesc,
                    besc,
                    eesc,
                    vkm,
                    kstar,
                    namei,
                    phi,
                    theta,
                    t_nb,
                    zkin,
                    ecrit,
                    zmass,
                ),
            )
        catch e
            e isa Union{ArgumentError,BoundsError,InexactError} || rethrow()
            n_skipped += 1
            @debug "Skipping unparseable escaper line" line exception = e
        end
    end
    n_skipped > 0 && @warn "esc.11: $n_skipped escaper lines skipped (short or unparseable)" path

    return records
end
