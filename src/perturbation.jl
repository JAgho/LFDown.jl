# -------------------------
# Encoding errors
# -------------------------

"""
A k-space vector field on a regular grid spanning [-0.5, 0.5] on each axis.
Values have shape (nx, ny, nz, 3) and specify displacements (default) or absolute
coordinates in cycles per output voxel. Trilinear interpolation permits coarse,
smooth fields as well as dense maps. The NIfTI spatial affine is not used.
"""
struct KSpaceAtlas
    values::Array{Float64,4}
    mode::Symbol
    lower::NTuple{3,Float64}
    upper::NTuple{3,Float64}

    function KSpaceAtlas(values::AbstractArray; mode::Symbol=:displacement,
                         lower=(-0.5, -0.5, -0.5), upper=(0.5, 0.5, 0.5))
        validate_atlas(values, mode, lower, upper)

        new(Array{Float64,4}(values), mode, Tuple(Float64.(lower)), Tuple(Float64.(upper)))
    end
end

function load_k_atlas(path::Union{Nothing,String}; mode=nothing)
    path === nothing && return nothing
    isfile(path) || throw(ArgumentError("K-space atlas not found: $(path)"))
    is_hdf5(path) && return load_hdf5_atlas(path; mode=mode)

    if mode === nothing
        mode = :displacement
    end

    return KSpaceAtlas(Array(niread(path)); mode=mode)
end

function atlas_value(atlas::KSpaceAtlas, node)
    dims = size(atlas.values)[1:3]
    all(atlas.lower .<= node) && all(node .<= atlas.upper) ||
        throw(ArgumentError("Trajectory coordinate lies outside the k-space atlas bounds."))
    position = ntuple(d -> (node[d] - atlas.lower[d]) / (atlas.upper[d] - atlas.lower[d]) * (dims[d] - 1) + 1, 3)
    lower = ntuple(d -> clamp(floor(Int, position[d]), 1, dims[d] - 1), 3)
    fraction = ntuple(d -> position[d] - lower[d], 3)
    value = zeros(3)
    for z in 0:1, y in 0:1, x in 0:1
        offsets = (x, y, z)
        weight = 1.0

        for d in 1:3
            if offsets[d] == 1
                weight *= fraction[d]
            else
                weight *= 1 - fraction[d]
            end
        end

        for d in 1:3
            value[d] += weight * atlas.values[lower[1]+x, lower[2]+y, lower[3]+z, d]
        end
    end
    return value
end

"""Draw a unit Gaussian offset in the phase-encoding plane, or explicit voxel axes."""
function jitter_offset(traj::Trajectory, sample::Int, jitter_axes::String, rng)
    offset = randn(rng, 3)
    if jitter_axes != "auto"
        for (d, axis) in enumerate("xyz")
            axis in jitter_axes || (offset[d] = 0)
        end
        return offset
    end
    direction = traj.readout_direction
    if direction === nothing
        last = min(sample + traj.readout_length - 1, size(traj.nodes, 2))
        direction = traj.nodes[:, last] - traj.nodes[:, sample]
        norm(direction) > 0 || throw(ArgumentError("Cannot infer the readout direction for jitter. Supply --jitter-axes, e.g. xy."))
        direction ./= norm(direction)
    end
    return offset - direction .* dot(direction, offset)
end

"""
Transform nominal coordinates by the atlas, then add a fixed shift and Gaussian
jitter. By default jitter is one phase-encoding offset per readout, held constant
along that line. Reconstruction retains nominal coordinates to model unknown errors.
"""
function perturb_trajectory(traj::Trajectory; k_shift=(0.0, 0.0, 0.0), jitter_std::Real=0.0,
                            jitter_axes::String="auto",
                            k_atlas::Union{Nothing,KSpaceAtlas}=nothing, rng=Random.default_rng())
    jitter_axes = lowercase(jitter_axes)
    validate_perturbation(k_shift, jitter_std, jitter_axes)

    nodes = copy(traj.nodes)
    jitter = zeros(3)

    for j in axes(nodes, 2)
        if k_atlas !== nothing
            value = atlas_value(k_atlas, view(traj.nodes, :, j))
            if k_atlas.mode == :absolute
                nodes[:, j] .= value
            else
                nodes[:, j] .+= value
            end
        end

        if jitter_std > 0 && mod(j - 1, traj.readout_length) == 0
            jitter = jitter_std .* jitter_offset(traj, j, jitter_axes, rng)
        end

        for d in 1:3
            nodes[d, j] += k_shift[d] + jitter[d]
        end
    end

    return nodes
end
