# -------------------------
# Argument validation
# -------------------------

function validate_nonnegative(value::Real, name::String)
    if !isfinite(value) || value < 0
        throw(ArgumentError("$(name) must be finite and nonnegative."))
    end
end

function validate_sample_values(values, count::Int, name::String)
    if values === nothing
        return
    end

    if length(values) != count || !all(isfinite, values) || any(values .< 0)
        throw(ArgumentError("$(name) must contain $(count) finite, nonnegative values."))
    end
end

function validate_readout_direction(direction)
    if direction === nothing
        return
    end

    if length(direction) != 3 || !all(isfinite, direction) || norm(direction) == 0
        throw(ArgumentError("Readout direction must be a finite, nonzero three-vector."))
    end
end

function validate_trajectory(nodes, times_ms, weights, noise_scale, readout_length, readout_direction)
    if size(nodes, 1) != 3 || size(nodes, 2) == 0
        throw(ArgumentError("Trajectory must have shape 3 × N, with N > 0."))
    end

    if !all(isfinite, nodes)
        throw(ArgumentError("Trajectory coordinates must be finite."))
    end

    count = size(nodes, 2)
    validate_sample_values(times_ms, count, "Sample times")
    validate_sample_values(weights, count, "Weights")
    validate_sample_values(noise_scale, count, "Noise scale")
    validate_readout_direction(readout_direction)

    if sum(weights) <= 0
        throw(ArgumentError("Trajectory weights must have a positive sum."))
    end

    if readout_length <= 0
        throw(ArgumentError("Readout length must be positive."))
    end
end

function validate_t2(t2_ms::Real)
    if isnan(t2_ms) || t2_ms <= 0
        throw(ArgumentError("T2 must be positive (Inf disables decay)."))
    end
end

function validate_timing(echo_spacing_ms::Real, echo_train_length::Int, first_echo_ms::Real)
    validate_nonnegative(echo_spacing_ms, "Echo spacing")
    validate_nonnegative(first_echo_ms, "First echo time")

    if echo_train_length <= 0
        throw(ArgumentError("Echo train length must be positive."))
    end
end

function validate_perturbation(k_shift, jitter_std::Real, jitter_axes::String)
    if length(k_shift) != 3 || !all(isfinite, k_shift)
        throw(ArgumentError("K-space shift must contain three finite coordinates."))
    end

    validate_nonnegative(jitter_std, "Jitter standard deviation")

    if jitter_axes != "auto"
        if isempty(jitter_axes) || !all(axis in "xyz" for axis in jitter_axes) || !allunique(jitter_axes)
            throw(ArgumentError("Jitter axes must be auto or a subset of xyz, e.g. xy."))
        end
    end
end

function validate_atlas(values, mode::Symbol, lower, upper)
    if ndims(values) != 4 || size(values, 4) != 3 || any(size(values)[1:3] .< 2)
        throw(ArgumentError("K-space atlas must have shape (nx, ny, nz, 3), with each grid dimension >= 2."))
    end

    if !all(isfinite, values)
        throw(ArgumentError("K-space atlas must contain finite values."))
    end

    if mode ∉ (:displacement, :absolute)
        throw(ArgumentError("Atlas mode must be displacement or absolute."))
    end

    if length(lower) != 3 || length(upper) != 3
        throw(ArgumentError("Atlas bounds must be three-vectors."))
    end

    if !all(isfinite, lower) || !all(isfinite, upper) || any(lower .>= upper)
        throw(ArgumentError("Atlas bounds must be finite with lower < upper."))
    end
end

function validate_downsampling(data, odims; t2_ms, noise_std, density_compensation, density_iterations)
    if ndims(data) ∉ (3, 4)
        throw(ArgumentError("Input must be 3D or 4D."))
    end

    idims = ntuple(d -> size(data, d), 3)

    if any(odims .<= 0) || any(idims .< odims)
        throw(ArgumentError("Output dimensions must be positive and no larger than the FOV-matched input."))
    end

    validate_t2(t2_ms)
    validate_nonnegative(noise_std, "Noise standard deviation")

    if density_compensation ∉ (:auto, :none, :estimate)
        throw(ArgumentError("Density compensation must be auto, none, or estimate."))
    end

    if density_iterations <= 0
        throw(ArgumentError("Density compensation iterations must be positive."))
    end
end

function validate_cli_args(args, inputs)
    strategy = Symbol(get(args, "strategy", "trajectory"))

    if strategy ∉ (:cartesian_nyquist, :trajectory, :dummy)
        throw(ArgumentError("Strategy must be cartesian_nyquist, trajectory, or dummy."))
    end

    trajfile = get(args, "traj_file", nothing)
    trajspec = get(args, "traj_spec", nothing)
    axes = validate_axes_perm(get(args, "traj_axes", "xyz"))

    if strategy != :trajectory && (trajfile !== nothing || trajspec !== nothing || axes != "xyz")
        throw(ArgumentError("Use --strategy trajectory to select a trajectory or permute its axes."))
    end

    if length(inputs) > 1 && get(args, "output", nothing) !== nothing
        throw(ArgumentError("When multiple inputs are provided, use --outdir and --suffix instead of --output."))
    end
end

function validate_output_path(outpath::String, protected_paths)
    if abspath(outpath) in abspath.(protected_paths)
        throw(ArgumentError("Output must not overwrite an input or supplementary file: $(outpath)"))
    end
end
