"""
Pad/crop `data` along first 3 dims so that its *physical FOV* matches the target's FOV.

Assumptions:
- Input and target are already in the same orientation (checked earlier).
- We are NOT resampling; we only crop/pad the input voxel grid.

Steps:
- target_fov_mm = target_dims .* target_pixdim
- needed_dims_in = round(target_fov_mm ./ input_pixdim)
- center-crop or zero-pad to needed_dims_in

`rounding = :round | :floor | :ceil` controls how we discretize mm->vox.
`tolerance_mm` can be used to ignore tiny FOV differences (e.g. rounding noise).
"""
function match_xyz_fov(
    data::AbstractArray,
    input_pixdim::NTuple{3,Float64},
    target_dims::NTuple{3,Int},
    target_pixdim::NTuple{3,Float64};
    rounding::Symbol = :round,
    tolerance_mm::Float64 = 0.25,  # "ish"
)
    sx, sy, sz = size(data, 1), size(data, 2), size(data, 3)
    in_dims = (sx, sy, sz)

    # Physical FOVs in mm
    in_fov  = (in_dims[1]*input_pixdim[1],  in_dims[2]*input_pixdim[2],  in_dims[3]*input_pixdim[3])
    tgt_fov = (target_dims[1]*target_pixdim[1], target_dims[2]*target_pixdim[2], target_dims[3]*target_pixdim[3])

    # If FOV already close, keep current dims (or you can still match dims if you prefer)
    if all(abs.(collect(in_fov) .- collect(tgt_fov)) .<= tolerance_mm)
        return data
    end

    # Convert target FOV to required input voxel counts
    function discretize(x::Float64)
        rounding === :round && return Int(round(x))
        rounding === :floor && return Int(floor(x))
        rounding === :ceil  && return Int(ceil(x))
        error("Invalid rounding=$(rounding). Use :round, :floor, or :ceil.")
    end

    needed_dims = (
        max(1, discretize(tgt_fov[1] / input_pixdim[1])),
        max(1, discretize(tgt_fov[2] / input_pixdim[2])),
        max(1, discretize(tgt_fov[3] / input_pixdim[3])),
    )

    # Allocate output (keep trailing dims)
    tail = size(data)[4:end]
    out = zeros(eltype(data), (needed_dims..., tail...))

    # Center crop/pad mapping
    function copy_range(s::Int, t::Int)
        if s >= t
            src_start = Int(floor((s - t)/2)) + 1
            src_end   = src_start + t - 1
            dst_start = 1
            dst_end   = t
        else
            dst_start = Int(floor((t - s)/2)) + 1
            dst_end   = dst_start + s - 1
            src_start = 1
            src_end   = s
        end
        return src_start, src_end, dst_start, dst_end
    end

    x1,x2,X1,X2 = copy_range(sx, needed_dims[1])
    y1,y2,Y1,Y2 = copy_range(sy, needed_dims[2])
    z1,z2,Z1,Z2 = copy_range(sz, needed_dims[3])

    if isempty(tail)
        out[X1:X2, Y1:Y2, Z1:Z2] .= data[x1:x2, y1:y2, z1:z2]
    else
        out[X1:X2, Y1:Y2, Z1:Z2, :] .= data[x1:x2, y1:y2, z1:z2, :]
    end

    return out
end
