# -------------------------
# Structured acquisition files
# -------------------------

is_hdf5(path::String) = endswith(lowercase(path), ".h5") || endswith(lowercase(path), ".hdf5")

function check_acquisition_file(file)
    haskey(attributes(file), "lfdown_version") && read(attributes(file)["lfdown_version"]) == 1 ||
        throw(ArgumentError("Expected an LFDown HDF5 file with lfdown_version=1."))
end

function check_k_units(group)
    haskey(attributes(group), "units") && read(attributes(group)["units"]) == "cycles_per_voxel" ||
        throw(ArgumentError("HDF5 k-space units must be cycles_per_voxel."))
end

function read_sample_field(group, name, shape; default=nothing)
    haskey(group, name) || return default
    values = read(group[name])
    values isa Number && return fill(Float64(values), shape)
    if size(values) == shape
        return Float64.(values)
    elseif size(values) == shape[2:3]
        return repeat(reshape(Float64.(values), 1, shape[2:3]...); outer=(shape[1], 1, 1))
    end
    throw(DimensionMismatch("$(name) must be scalar, (phase, shot), or (readout, phase, shot) in Julia order."))
end

"""
Expand compact phase encodes and a readout vector to (coord, readout, phase, shot).
The three-vector readout_direction is in the same coordinate frame as phase_encode.
"""
function expand_readout(phase_encode::AbstractArray, readout::AbstractVector, readout_direction::AbstractVector)
    ndims(phase_encode) == 3 && size(phase_encode, 1) == 3 ||
        throw(DimensionMismatch("phase_encode must have Julia shape (3, phase, shot)."))
    validate_readout_direction(readout_direction)
    !isempty(readout) && all(isfinite, readout) || throw(ArgumentError("Readout coordinates must be finite and nonempty."))
    return reshape(phase_encode, 3, 1, size(phase_encode, 2), size(phase_encode, 3)) .+
        reshape(readout_direction, 3, 1, 1, 1) .* reshape(readout, 1, :, 1, 1)
end

function read_acquisition_trajectory(file; traj_axes::String="xyz", readout_length=nothing, target_dims=nothing)
    check_acquisition_file(file)
    haskey(file, "trajectory") || throw(ArgumentError("HDF5 file has no trajectory group."))

    group = file["trajectory"]
    check_k_units(group)

    if haskey(group, "kspace")
        haskey(group, "phase_encode") && throw(ArgumentError("Store either kspace or phase_encode, not both."))
        kspace = read(group["kspace"])
        ndims(kspace) == 4 && size(kspace, 1) == 3 ||
            throw(DimensionMismatch("kspace must have Julia shape (3, readout, phase, shot)."))
    elseif haskey(group, "phase_encode")
        phases = read(group["phase_encode"])
        if haskey(group, "readout")
            readout = vec(read(group["readout"]))
        else
            haskey(group, "readout_length") || throw(ArgumentError("Compact trajectories require readout or readout_length."))
            n = Int(read(group["readout_length"]))
            n > 0 || throw(ArgumentError("Readout length must be positive."))
            readout = (collect(0:n-1) .- fld(n, 2)) ./ n
        end
        haskey(group, "readout_direction") || throw(ArgumentError("Compact trajectories require readout_direction."))
        kspace = expand_readout(phases, readout, vec(read(group["readout_direction"])))
    else
        throw(ArgumentError("HDF5 trajectory requires kspace or phase_encode."))
    end

    shape = size(kspace)[2:4]
    all(shape .> 0) || throw(ArgumentError("Acquisition dimensions must be nonempty."))
    if haskey(group, "readout_length")
        Int(read(group["readout_length"])) == shape[1] || throw(DimensionMismatch("Stored readout length disagrees with coordinates."))
    end
    readout_length === nothing || readout_length == shape[1] ||
        throw(ArgumentError("--readout-length cannot override the dimensions of an HDF5 trajectory."))
    if haskey(group, "times_ms") && (haskey(group, "echo_times_ms") || haskey(group, "readout_times_ms"))
        throw(ArgumentError("Store times_ms or echo_times_ms/readout_times_ms, not both."))
    end

    times = read_sample_field(group, "times_ms", shape)
    if times === nothing && haskey(group, "echo_times_ms")
        times = read_sample_field(group, "echo_times_ms", shape)

        if haskey(group, "readout_times_ms")
            offsets = vec(read(group["readout_times_ms"]))
            length(offsets) == shape[1] || throw(DimensionMismatch("readout_times_ms must match readout length."))
            times .+= reshape(offsets, :, 1, 1)
        end
    elseif times === nothing && haskey(group, "readout_times_ms")
        throw(ArgumentError("readout_times_ms requires echo_times_ms."))
    end

    weights = read_sample_field(group, "weights", shape)
    noise_scale = read_sample_field(group, "noise_scale", shape; default=ones(shape))
    axes = validate_axes_perm(traj_axes)
    order = [findfirst(==(axis), collect(axes)) for axis in "xyz"]

    if target_dims !== nothing && haskey(file, "metadata/matrix_size")
        matrix_size = vec(read(file["metadata/matrix_size"]))
        length(matrix_size) == 3 && Tuple(matrix_size[order]) == target_dims ||
            throw(DimensionMismatch("HDF5 acquisition matrix_size must match the target dimensions after --traj-axes."))
    end

    if times !== nothing
        times = vec(times)
    end

    if weights !== nothing
        weights = vec(weights)
    end

    direction = nothing

    if haskey(group, "readout_direction")
        direction = vec(read(group["readout_direction"]))[order]
    end

    return Trajectory(reshape(kspace, 3, :)[order, :]; times_ms=times, weights=weights,
        noise_scale=vec(noise_scale), readout_length=shape[1], readout_direction=direction)
end

function load_hdf5_trajectory(path::String; kwargs...)
    return h5open(path, "r") do file
        read_acquisition_trajectory(file; kwargs...)
    end
end

function load_hdf5_atlas(path::String; mode=nothing)
    return h5open(path, "r") do file
        check_acquisition_file(file)
        haskey(file, "nonlinearity") || throw(ArgumentError("HDF5 file has no nonlinearity group."))

        group = file["nonlinearity"]
        check_k_units(group)
        haskey(group, "values") || throw(ArgumentError("Nonlinearity group requires values."))

        values = read(group["values"])
        ndims(values) == 4 && size(values, 1) == 3 ||
            throw(DimensionMismatch("HDF5 atlas values must have Julia shape (3, nx, ny, nz)."))

        if mode === nothing
            mode = :displacement

            if haskey(attributes(group), "mode")
                mode = Symbol(read(attributes(group)["mode"]))
            end
        end

        lower = (-0.5, -0.5, -0.5)
        upper = (0.5, 0.5, 0.5)

        if haskey(group, "lower")
            lower = Tuple(Float64.(read(group["lower"])))
        end

        if haskey(group, "upper")
            upper = Tuple(Float64.(read(group["upper"])))
        end

        return KSpaceAtlas(permutedims(values, (2, 3, 4, 1)); mode=mode, lower=lower, upper=upper)
    end
end

"""
Write an LFDown acquisition file. Arrays use Julia order: full kspace is
(3, readout, phase, shot), compact phase_encode is (3, phase, shot), and sample
fields are (readout, phase, shot) or (phase, shot). Either coordinate form is
accepted. A file can also contain only a nonlinearity atlas.
"""
function write_acquisition(path::String; kspace=nothing, phase_encode=nothing,
                           readout=nothing, readout_length=nothing, readout_direction=nothing,
                           times_ms=nothing, echo_times_ms=nothing, readout_times_ms=nothing,
                           weights=nothing, noise_scale=nothing, atlas=nothing, metadata=Dict())
    kspace !== nothing && phase_encode !== nothing && throw(ArgumentError("Specify kspace or phase_encode, not both."))
    has_trajectory = kspace !== nothing || phase_encode !== nothing
    has_trajectory || atlas !== nothing || throw(ArgumentError("Provide a trajectory or nonlinearity atlas."))
    ispath(path) && throw(ArgumentError("Output already exists: $(path)"))
    mkpath(dirname(abspath(path)))

    # Validate a temporary file before installing the completed acquisition file.
    temporary, io = mktemp(dirname(abspath(path)))
    close(io)

    try
        h5open(temporary, "w") do file
            attributes(file)["lfdown_version"] = 1

            if has_trajectory
                group = create_group(file, "trajectory")
                attributes(group)["units"] = "cycles_per_voxel"
                attributes(group)["layout"] = "shot,phase,readout,coord"
                for (name, values) in (("kspace", kspace), ("phase_encode", phase_encode),
                    ("readout", readout), ("readout_length", readout_length), ("readout_direction", readout_direction),
                    ("times_ms", times_ms), ("echo_times_ms", echo_times_ms), ("readout_times_ms", readout_times_ms),
                    ("weights", weights), ("noise_scale", noise_scale))
                    values === nothing || (group[name] = values)
                end
                read_acquisition_trajectory(file)
            end

            if atlas !== nothing
                group = create_group(file, "nonlinearity")
                attributes(group)["units"] = "cycles_per_voxel"
                attributes(group)["mode"] = string(atlas.mode)
                attributes(group)["layout"] = "kz,ky,kx,coord"
                group["values"] = permutedims(atlas.values, (4, 1, 2, 3))
                group["lower"] = collect(atlas.lower)
                group["upper"] = collect(atlas.upper)
            end

            if !isempty(metadata)
                group = create_group(file, "metadata")
                for (name, value) in metadata
                    group[name] = value
                end
            end
        end
        mv(temporary, path)
    finally
        isfile(temporary) && rm(temporary)
    end

    return path
end
