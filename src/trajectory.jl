# -------------------------
# Trajectory handling
# -------------------------

function validate_axes_perm(axes::String)
    a = collect(lowercase(axes))
    if length(a) != 3 || sort(a) != ['x','y','z']
        error("Invalid --traj-axes=$(axes). Must be a permutation of xyz, e.g. xyz, xzy, yxz, ...")
    end
    return axes
end

"""
Load trajectory either from a file path or a specification string.
This is a placeholder: return whatever structure your downsampler expects.
"""
function load_trajectory(trajfile::Union{Nothing,String}, trajspec::Union{Nothing,String})
    if (trajfile === nothing) == (trajspec === nothing)
        error("Specify exactly one of --traj-file or --traj-spec.")
    end
    if trajfile !== nothing
        isfile(trajfile) || error("Trajectory file not found: $(trajfile)")
        txt = read(trajfile, String)
        return txt
    else
        return trajspec
    end
end