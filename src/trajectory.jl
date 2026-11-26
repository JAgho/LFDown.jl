# -------------------------
# Trajectory handling
# -------------------------

"""
Acquisition samples in cycles per output voxel (3 × N, in acquisition order).
Times are additional decay times in milliseconds. Weights are backprojection weights;
noise_scale multiplies the receiver noise standard deviation at each sample.
"""
struct Trajectory
    nodes::Matrix{Float64}
    times_ms::Union{Nothing,Vector{Float64}}
    weights::Vector{Float64}
    noise_scale::Vector{Float64}
    readout_length::Int
    has_weights::Bool
    readout_direction::Union{Nothing,Vector{Float64}}

    function Trajectory(nodes::AbstractMatrix; times_ms=nothing, weights=nothing,
                        noise_scale=ones(size(nodes, 2)), readout_length::Int=1, readout_direction=nothing)
        has_weights = weights !== nothing

        if weights === nothing
            weights = ones(size(nodes, 2))
        end

        validate_trajectory(nodes, times_ms, weights, noise_scale, readout_length, readout_direction)

        if readout_direction !== nothing
            readout_direction = Float64.(readout_direction) ./ norm(readout_direction)
        end

        if times_ms !== nothing
            times_ms = Float64.(times_ms)
        end

        new(Matrix{Float64}(nodes), times_ms, Float64.(weights), Float64.(noise_scale),
            readout_length, has_weights, readout_direction)
    end
end

function validate_axes_perm(axes::String)
    axes = lowercase(axes)
    sort(collect(axes)) == ['x', 'y', 'z'] ||
        throw(ArgumentError("Invalid --traj-axes=$(axes). Must be a permutation of xyz."))
    return axes
end

function cartesian_trajectory(dims::NTuple{3,Int})
    all(dims .> 0) || throw(ArgumentError("Trajectory dimensions must be positive."))
    nodes = Matrix{Float64}(undef, 3, prod(dims))
    for (j, index) in enumerate(CartesianIndices(dims)), d in 1:3
        nodes[d, j] = (index[d] - 1 - fld(dims[d], 2)) / dims[d]
    end
    return Trajectory(nodes; readout_length=dims[1], readout_direction=[1.0, 0.0, 0.0])
end

"""Generate full radial spokes with approximately uniform directions on a sphere."""
function radial_trajectory(spokes::Int, samples::Int)
    spokes > 0 && samples > 1 || throw(ArgumentError("Radial sampling needs spokes > 0 and samples > 1."))
    nodes = Matrix{Float64}(undef, 3, spokes * samples)
    weights = Vector{Float64}(undef, spokes * samples)
    golden_angle = pi * (3 - sqrt(5))
    for spoke in 1:spokes
        z = (spoke - 0.5) / spokes
        phi = (spoke - 1) * golden_angle
        direction = (sqrt(1 - z*z) * cos(phi), sqrt(1 - z*z) * sin(phi), z)
        for sample in 1:samples
            j = (spoke - 1) * samples + sample
            radius = (sample - 1 - fld(samples, 2)) / samples
            nodes[:, j] .= radius .* direction
            # Approximate radial density compensation, including the central cell.
            weights[j] = max(radius^2, (0.5 / samples)^2)
        end
    end
    return Trajectory(nodes; weights=weights, readout_length=samples)
end

"""Read numeric CSV/whitespace rows, allowing blank lines and # comments."""
function read_trajectory_table(path::String)
    isfile(path) || throw(ArgumentError("Trajectory file not found: $(path)"))
    rows = Vector{Vector{Float64}}()
    for (number, line) in enumerate(eachline(path))
        line = strip(first(split(line, '#'; limit=2)))
        isempty(line) && continue
        fields = split(replace(line, ',' => ' '))
        values = tryparse.(Float64, fields)
        any(isnothing, values) && throw(ArgumentError("Invalid numeric trajectory row $(number) in $(path)."))
        push!(rows, Float64[values...])
    end
    isempty(rows) && throw(ArgumentError("Trajectory file is empty: $(path)"))
    columns = length(first(rows))
    columns in 3:6 && all(length(row) == columns for row in rows) ||
        throw(ArgumentError("Trajectory rows must have 3–6 columns: kx ky kz [time_ms [weight [noise_scale]]]."))
    return reduce(hcat, rows)
end

"""
Load a trajectory file or generate `cartesian` / `radial:spokes[:samples]`.
The default is Cartesian. traj_axes labels the three coordinate rows; the result
always uses NIfTI voxel axes xyz. Built-in dimensions follow the same permutation.
"""
function load_trajectory(trajfile::Union{Nothing,String}, trajspec::Union{Nothing,String},
                         dims::NTuple{3,Int}; traj_axes::String="xyz", readout_length=nothing)
    trajfile !== nothing && trajspec !== nothing &&
        throw(ArgumentError("Specify only one of --traj-file or --traj-spec."))
    axes = validate_axes_perm(traj_axes)
    order = [findfirst(==(axis), collect(axes)) for axis in "xyz"]
    first_axis = findfirst(==(axes[1]), "xyz")

    if trajfile !== nothing
        if is_hdf5(trajfile)
            return load_hdf5_trajectory(trajfile;
                traj_axes=axes, readout_length=readout_length, target_dims=dims)
        end

        table = read_trajectory_table(trajfile)
        times_ms = nothing
        weights = nothing
        noise_scale = ones(size(table, 2))

        if size(table, 1) >= 4
            times_ms = vec(table[4, :])
        end

        if size(table, 1) >= 5
            weights = vec(table[5, :])
        end

        if size(table, 1) >= 6
            noise_scale = vec(table[6, :])
        end

        if readout_length === nothing
            readout_length = dims[first_axis]
        end

        return Trajectory(table[order, :]; times_ms=times_ms, weights=weights,
            noise_scale=noise_scale, readout_length=readout_length)
    end

    if trajspec === nothing
        spec = "cartesian"
    else
        spec = lowercase(trajspec)
    end

    local_dims = ntuple(d -> dims[findfirst(==(axes[d]), "xyz")], 3)

    if spec == "cartesian"
        traj = cartesian_trajectory(local_dims)

    elseif startswith(spec, "radial:")
        parts = split(spec, ':')

        if length(parts) ∉ (2, 3)
            throw(ArgumentError("Use radial:spokes[:samples]."))
        end

        if length(parts) == 3
            samples = parse(Int, parts[3])
        else
            samples = maximum(dims)
        end

        traj = radial_trajectory(parse(Int, parts[2]), samples)

    else
        throw(ArgumentError("Unknown trajectory specification: $(spec). Use cartesian or radial:spokes[:samples]."))
    end

    weights = nothing
    direction = nothing

    if traj.has_weights
        weights = traj.weights
    end

    if readout_length === nothing
        readout_length = traj.readout_length
    end

    if traj.readout_direction !== nothing
        direction = traj.readout_direction[order]
    end

    return Trajectory(traj.nodes[order, :]; weights=weights,
        readout_length=readout_length, readout_direction=direction)
end

function sample_times(traj::Trajectory; echo_spacing_ms::Real=5.0, echo_train_length::Int=32,
                      first_echo_ms::Real=0.0)
    validate_timing(echo_spacing_ms, echo_train_length, first_echo_ms)

    if traj.times_ms !== nothing
        return traj.times_ms
    end

    return [first_echo_ms + echo_spacing_ms * mod(div(j - 1, traj.readout_length), echo_train_length)
            for j in 1:size(traj.nodes, 2)]
end
