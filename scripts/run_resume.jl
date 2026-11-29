#!/usr/bin/env julia
# =============================================================================
# Nbody6Dynamics — Continuation of an interrupted run
# =============================================================================
#
# Usage:
#   julia scripts/run_resume.jl <run_dir>
#   julia scripts/run_resume.jl <run_dir> --confirm-ended
#
# Continues an interrupted run from the configuration frozen in its directory
# and performs post-processing and figures once the run is complete. The
# script can be submitted once per queue segment.
#
# With --confirm-ended nothing is launched: the record of a last segment left
# `running` by another host (a compute node, seen from a login node) is closed
# on the statement that its engine has ended (`confirm_segment_ended`). Make
# sure of it first: the processes of the record are gone from its host, or its
# job has ended on a cluster that ends a job's processes with it. A resume or a
# restart job is refused until then.

include(joinpath(@__DIR__, "activate.jl"))

using CairoMakie   # loads the figure routines (package extension)
using Nbody6Dynamics

# SIGINT raises `InterruptException`, which the pipeline turns into the
# termination of the engine (a plain script would exit at once).
Base.exit_on_sigint(false)

function main()
    confirm = "--confirm-ended" in ARGS
    positional = filter(!startswith("--"), ARGS)
    if length(positional) != 1 || length(ARGS) != 1 + confirm
        println(stderr, "usage: julia scripts/run_resume.jl <run_dir> [--confirm-ended]")
        exit(2)
    end
    if confirm
        status = confirm_segment_ended(only(positional))
        println("last segment of $(only(positional)): $status")
    else
        resume_pipeline(only(positional))
    end
    return nothing
end

main()
