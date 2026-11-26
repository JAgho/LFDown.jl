module LFDown

using NIfTI
using Glob
using LinearAlgebra
using FFTW
using NFFT
using NFFTTools
using Random
using HDF5

export run_cli, downsample_fourier, downsample_trajectory, Trajectory, KSpaceAtlas
export write_acquisition

include("validation.jl")
include("io.jl")
include("orientation.jl")
include("crop.jl")
include("trajectory.jl")
include("perturbation.jl")
include("hdf5.jl")
include("acquisition.jl")
include("downsample.jl")
include("nifti_headers.jl")

# -------------------------
# Main processing
# -------------------------

function process_one(infile::String, target_nii, traj, traj_axes::String;
                     outpath::String, strategy::Symbol=:cartesian_nyquist, kwargs...)
    nii = niread(infile)

    if ndims(nii) ∉ (3, 4)
        throw(ArgumentError("Input NIfTI must be 3D or 4D."))
    end

    target_dims = ntuple(d -> size(target_nii, d), 3)
    in_pix = voxel_sizes(nii.header)
    tgt_pix = voxel_sizes(target_nii.header)

    data_matched = match_xyz_fov(Array(nii), in_pix, target_dims, tgt_pix;
        rounding=:round, tolerance_mm=1.5)
    println("Matched dims for $(infile): ", size(nii), " -> ", size(data_matched))

    data_down = downsample_fourier(data_matched, target_dims; strategy=strategy, traj=traj, kwargs...)

    if strategy == :dummy
        return nothing
    end

    new_hdr = with_dim4_and_type(target_nii.header; dim4=size(data_down, 4), outtype=eltype(data_down))

    # The data have already been scaled on input; do not apply the target's scaling.
    new_hdr.scl_slope = 1
    new_hdr.scl_inter = 0

    if ndims(data_down) == 4
        new_hdr.pixdim = set_ntuple_index(new_hdr.pixdim, 5, nii.header.pixdim[5])
    end

    mkpath(dirname(abspath(outpath)))
    niwrite(outpath, NIVolume(new_hdr, target_nii.extensions, data_down))
    return outpath
end

# -------------------------
# CLI
# -------------------------

function run_cli(parsed_args::Dict{String,Any})
    inputs = expand_inputs(get(parsed_args, "input", nothing), get(parsed_args, "glob", nothing))
    validate_cli_args(parsed_args, inputs)

    strategy = Symbol(get(parsed_args, "strategy", "trajectory"))
    target_nii = niread(parsed_args["target"])

    if ndims(target_nii) ∉ (3, 4)
        throw(ArgumentError("Target NIfTI must be 3D or 4D."))
    end

    target_dims = ntuple(d -> size(target_nii, d), 3)
    traj_axes = validate_axes_perm(get(parsed_args, "traj_axes", "xyz"))
    trajfile = get(parsed_args, "traj_file", nothing)
    trajspec = get(parsed_args, "traj_spec", nothing)
    traj = nothing

    if strategy == :trajectory
        traj = load_trajectory(trajfile, trajspec, target_dims;
            traj_axes=traj_axes, readout_length=get(parsed_args, "readout_length", nothing))
    end

    atlas_path = get(parsed_args, "k_atlas", nothing)
    atlas_mode = get(parsed_args, "k_atlas_mode", nothing)

    if atlas_mode !== nothing
        atlas_mode = Symbol(atlas_mode)
    end

    atlas = load_k_atlas(atlas_path; mode=atlas_mode)
    shift = get(parsed_args, "k_shift", [0.0, 0.0, 0.0])
    seed = get(parsed_args, "seed", nothing)

    if seed === nothing
        rng = Random.default_rng()
    else
        rng = MersenneTwister(seed)
    end

    suffix = get(parsed_args, "suffix", "_downsampled")
    outdir = get(parsed_args, "outdir", nothing)
    explicit_out = get(parsed_args, "output", nothing)

    protected_paths = vcat(inputs, [parsed_args["target"]])

    for path in (trajfile, atlas_path)
        if path !== nothing
            push!(protected_paths, path)
        end
    end

    outputs = String[]

    for f in inputs
        outpath = ensure_outpath(f; outdir=outdir, suffix=suffix, explicit_out=explicit_out)
        validate_output_path(outpath, protected_paths)

        output = process_one(f, target_nii, traj, traj_axes; outpath=outpath, strategy=strategy,
            t2_ms=get(parsed_args, "t2", 100.0),
            echo_spacing_ms=get(parsed_args, "echo_spacing", 5.0),
            echo_train_length=get(parsed_args, "echo_train_length", 32),
            first_echo_ms=get(parsed_args, "first_echo_time", 0.0),
            density_compensation=Symbol(get(parsed_args, "density_compensation", "auto")),
            density_iterations=get(parsed_args, "density_iterations", 10),
            k_shift=shift, jitter_std=get(parsed_args, "jitter_std", 0.0), k_atlas=atlas,
            jitter_axes=get(parsed_args, "jitter_axes", "auto"),
            noise_std=get(parsed_args, "noise_std", 0.0), rng=rng,
            magnitude=!get(parsed_args, "complex_output", false))

        if output !== nothing
            push!(outputs, output)
        end
    end

    println("Wrote $(length(outputs)) file(s):")
    for o in outputs
        println("  ", o)
    end

    return outputs
end

end # module LFDown
