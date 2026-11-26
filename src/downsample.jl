# -------------------------
# Fourier sampling and backprojection
# -------------------------

"""Plan either exact Cartesian FFT sampling or a nonuniform FFT at given nodes."""
function plan_sampling(nodes::AbstractMatrix, dims::NTuple{3,Int})
    all(isfinite, nodes) && all(abs.(nodes) .<= 0.5 + 1e-12) ||
        throw(ArgumentError("Perturbed trajectory exceeds the input Nyquist range. Reduce the perturbation or use a finer input grid."))
    bins = nodes .* collect(dims)
    if all(abs.(bins .- round.(bins)) .< 1e-7)
        indices = Vector{Int}(undef, size(nodes, 2))
        linear = LinearIndices(dims)
        for j in axes(nodes, 2)
            index = ntuple(d -> mod(round(Int, bins[d, j]) + fld(dims[d], 2), dims[d]) + 1, 3)
            indices[j] = linear[index...]
        end
        return (dims=dims, indices=indices, plan=nothing)
    end
    plan = plan_nfft(Float32.(nodes), dims; m=4, σ=2.0, fftflags=FFTW.ESTIMATE)
    return (dims=dims, indices=nothing, plan=plan)
end

"""Sample the centered Fourier transform; scale sets the acquisition normalization."""
function sample_kspace(data::AbstractArray{<:Number,3}, sampling; scale::Real=1.0)
    size(data) == sampling.dims || throw(DimensionMismatch("Input does not match the sampling plan."))
    image = ComplexF32.(data)
    if sampling.indices !== nothing
        spectrum = fftshift(fft(ifftshift(image)))
        return vec(spectrum)[sampling.indices] .* Float32(scale)
    end
    return (sampling.plan * image) .* Float32(scale)
end

"""Weighted adjoint reconstruction at the NOMINAL coordinates (not an inverse NUFFT)."""
function backproject(samples::AbstractVector, sampling; weights=ones(length(samples)), scale::Real=1.0)
    length(weights) == length(samples) || throw(DimensionMismatch("Weights must match the sample count."))
    weighted = ComplexF32.(weights .* samples)
    if sampling.indices !== nothing
        length(samples) == length(sampling.indices) || throw(DimensionMismatch("Samples do not match the sampling plan."))
        spectrum = zeros(ComplexF32, sampling.dims)
        for j in eachindex(weighted)
            spectrum[sampling.indices[j]] += weighted[j]
        end
        return fftshift(bfft(ifftshift(spectrum))) .* Float32(scale)
    end
    return (adjoint(sampling.plan) * weighted) .* Float32(scale)
end

"""
Estimate density compensation using NFFTTools' Pipe–Menon iteration on the
NUFFT interpolation kernel. The final weights have mean one. On a Cartesian
grid the exact solution is inverse sample multiplicity, including repeated nodes.
"""
function density_weights(sampling, samples::Int; iterations::Int=10)
    iterations > 0 || throw(ArgumentError("Density compensation iterations must be positive."))
    if sampling.indices !== nothing
        counts = zeros(Int, prod(sampling.dims))
        for index in sampling.indices
            counts[index] += 1
        end
        weights = [1.0 / counts[index] for index in sampling.indices]
    else
        weights = Float64.(sdc(sampling.plan; iters=iterations))
    end
    return weights .* (samples / sum(weights))
end

"""Crop centered k-space while keeping DC aligned for odd and even dimensions."""
function center_crop(a, cropdims)
    all(size(a)[1:3] .>= cropdims) || throw(DimensionMismatch("Output dimensions exceed input dimensions."))
    ranges = ntuple(d -> begin
        first = fld(size(a, d), 2) - fld(cropdims[d], 2) + 1
        first:first+cropdims[d]-1
    end, 3)
    return a[ranges..., ntuple(_ -> Colon(), max(0, ndims(a) - 3))...]
end

"""
Sample the high-resolution image at perturbed coordinates, apply T2 decay, add
receiver noise, and backproject at nominal coordinates. Coordinates are expressed
in cycles per output voxel, then scaled to the input grid using the common FOV.
Each 4D volume is processed independently; plans are reused across volumes.
"""
function downsample_trajectory(data_matched, traj::Trajectory, odims::NTuple{3,Int};
                               t2_ms::Real=100.0, echo_spacing_ms::Real=5.0, echo_train_length::Int=32,
                               first_echo_ms::Real=0.0,
                               density_compensation::Symbol=:auto, density_iterations::Int=10,
                               k_shift=(0.0, 0.0, 0.0), jitter_std::Real=0.0, jitter_axes::String="auto",
                               k_atlas::Union{Nothing,KSpaceAtlas}=nothing, noise_std::Real=0.0,
                               rng=Random.default_rng(), magnitude::Bool=true)
    validate_downsampling(data_matched, odims; t2_ms=t2_ms, noise_std=noise_std,
        density_compensation=density_compensation, density_iterations=density_iterations)

    idims = ntuple(d -> size(data_matched, d), 3)
    times = sample_times(traj; echo_spacing_ms=echo_spacing_ms,
        echo_train_length=echo_train_length, first_echo_ms=first_echo_ms)

    actual_nodes = perturb_trajectory(traj; k_shift=k_shift, jitter_std=jitter_std,
        jitter_axes=jitter_axes, k_atlas=k_atlas, rng=rng)

    forward = plan_sampling(actual_nodes .* (collect(odims) ./ collect(idims)), idims)

    # Frequencies beyond the output Nyquist range alias on the output grid.
    # Only the forward sampling is constrained by the high-resolution input.
    backward = plan_sampling(mod.(traj.nodes .+ 0.5, 1.0) .- 0.5, odims)

    estimate_density = density_compensation == :estimate || (density_compensation == :auto && !traj.has_weights)

    if estimate_density
        weights = density_weights(backward, size(traj.nodes, 2); iterations=density_iterations)
    else
        weights = traj.weights
    end

    output_dims = (odims..., size(data_matched)[4:end]...)

    if magnitude
        output = Array{Float32}(undef, output_dims)
    else
        output = Array{ComplexF32}(undef, output_dims)
    end

    input_volumes = reshape(data_matched, idims..., :)
    output_volumes = reshape(output, odims..., :)

    # Target-unitary normalization preserves constant image intensity on a full
    # Cartesian grid, regardless of input resolution or number of volumes.
    forward_scale = sqrt(prod(odims)) / prod(idims)
    backward_scale = sqrt(prod(odims)) / sum(weights)

    for volume in axes(input_volumes, 4)
        samples = sample_kspace(view(input_volumes, :, :, :, volume), forward; scale=forward_scale)
        apply_relaxation!(samples, times; t2_ms=t2_ms)
        add_noise!(samples; noise_std=noise_std, noise_scale=traj.noise_scale, rng=rng)
        image = backproject(samples, backward; weights=weights, scale=backward_scale)

        if magnitude
            output_volumes[:, :, :, volume] .= abs.(image)
        else
            output_volumes[:, :, :, volume] .= image
        end
    end

    return output
end

function downsample_cartesian_nyquist(data_matched, odims::NTuple{3,Int}; kwargs...)
    return downsample_trajectory(data_matched, cartesian_trajectory(odims), odims; kwargs...)
end

function downsample_nufft(data_matched, traj::Trajectory, odims::NTuple{3,Int}; kwargs...)
    return downsample_trajectory(data_matched, traj, odims; kwargs...)
end

function downsample_fourier(data_matched, odims::NTuple{3,Int}; strategy::Symbol=:cartesian_nyquist,
                            traj=nothing, kwargs...)
    if strategy == :cartesian_nyquist
        traj === nothing || throw(ArgumentError("Use --strategy trajectory with a trajectory file or specification."))
        return downsample_cartesian_nyquist(data_matched, odims; kwargs...)
    elseif strategy == :trajectory
        traj === nothing && (traj = cartesian_trajectory(odims))
        return downsample_trajectory(data_matched, traj, odims; kwargs...)
    elseif strategy == :dummy
        println("Using dummy downsampling (no-op).")
        println("Input dims: ", size(data_matched), ", Output dims: ", odims)
        return data_matched
    end
    throw(ArgumentError("Unknown downsampling strategy: $(strategy)"))
end
