# Command-line helpers shared by the entry scripts. The file loads no package.

"""
    option_value(arg, name) -> Union{String,Nothing}

Value of a command-line argument of the form `--name=value`: everything behind the
first `=`, which may be empty and may itself hold an `=`. `nothing` when `arg` is
another argument, an option of a longer name included (`--t-end-myr=680` is not the
option `t-end`).
"""
function option_value(arg::AbstractString, name::AbstractString)::Union{String,Nothing}
    prefix = "--" * name * "="
    return startswith(arg, prefix) ? String(chopprefix(arg, prefix)) : nothing
end
