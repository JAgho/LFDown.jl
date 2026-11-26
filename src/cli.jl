#!/usr/bin/env julia
# Run with: julia --project=. src/cli.jl --help
if abspath(PROGRAM_FILE) == @__FILE__
    using Pkg
    Pkg.activate(joinpath(@__DIR__, ".."))
end

using ArgParse
using LFDown

function build_parser()
    s = ArgParseSettings()
    s.prog = "cli.jl"
    s.description = "Degrade 3D/4D NIfTI data by Fourier sampling, encoding errors, T2 decay, receiver noise, and backprojection. Input and target must already be aligned."

    @add_arg_table! s begin

        "--input"
            help = "Input NIfTI file (mutually exclusive with --glob)"
            arg_type = String

        "--glob"
            help = "Glob pattern matching input NIfTI files"
            arg_type = String

        "--target"
            help = "Target NIfTI defining output voxel size, dimensions, and header geometry"
            arg_type = String
            required = true

        "--strategy"
            help = "Degradation pathway: trajectory, cartesian_nyquist, or dummy (no write)"
            arg_type = String
            default = "trajectory"

        "--traj-file", "--traj_file"
            dest_name = "traj_file"
            help = "LFDown .h5 acquisition, or text rows: kx ky kz [time_ms [weight [noise_scale]]]"
            arg_type = String

        "--traj-spec", "--traj_spec"
            dest_name = "traj_spec"
            help = "cartesian (default), or radial:spokes[:samples]; mutually exclusive with --traj-file"
            arg_type = String

        "--traj-axes", "--traj_axes"
            dest_name = "traj_axes"
            help = "Coordinate column labels / generated scan axes, as a permutation of xyz"
            arg_type = String
            default = "xyz"

        "--readout-length"
            dest_name = "readout_length"
            help = "Samples per echo when generating times; default is Cartesian readout size or radial spoke size"
            arg_type = Int

        "--t2"
            help = "T2 in ms; Inf disables relaxation"
            arg_type = Float64
            default = 100.0

        "--density-compensation"
            dest_name = "density_compensation"
            help = "Backprojection weights: auto (use file weights or estimate), none (use file weights or ones), estimate"
            arg_type = String
            default = "auto"

        "--density-iterations"
            dest_name = "density_iterations"
            help = "Fixed-point iterations for nonuniform density compensation"
            arg_type = Int
            default = 10

        "--echo-spacing"
            dest_name = "echo_spacing"
            help = "Echo spacing in ms when trajectory has no explicit times"
            arg_type = Float64
            default = 5.0

        "--echo-train-length"
            dest_name = "echo_train_length"
            help = "Echoes per train before generated times reset"
            arg_type = Int
            default = 32

        "--k-shift"
            help = "Fixed k-space shift: three values in cycles per output voxel"
            dest_name = "k_shift"
            arg_type = Float64
            nargs = 3
            default = [0.0, 0.0, 0.0]

        "--first-echo-time"
            dest_name = "first_echo_time"
            help = "Additional decay time at first echo, in ms; explicit trajectory times take precedence"
            arg_type = Float64
            default = 0.0

        "--jitter-std"
            dest_name = "jitter_std"
            help = "Phase-encode jitter standard deviation per readout, in cycles per output voxel"
            arg_type = Float64
            default = 0.0

        "--jitter-axes"
            dest_name = "jitter_axes"
            help = "auto: phase-encoding plane perpendicular to readout; or explicit target axes such as xy or xyz"
            arg_type = String
            default = "auto"

        "--k-atlas"
            dest_name = "k_atlas"
            help = "LFDown .h5 nonlinearity field or NIfTI vector field (nx, ny, nz, 3)"
            arg_type = String

        "--k-atlas-mode"
            dest_name = "k_atlas_mode"
            help = "Override atlas mode: displacement or absolute (default: file mode, or displacement for NIfTI)"
            arg_type = String

        "--noise-std"
            dest_name = "noise_std"
            help = "Post-relaxation complex noise standard deviation per quadrature, in target-unitary Fourier units"
            arg_type = Float64
            default = 0.0

        "--seed"
            help = "Random seed for repeatable jitter and noise"
            arg_type = Int

        "--complex-output"
            dest_name = "complex_output"
            help = "Save complex NIfTI instead of magnitude"
            action = :store_true

        "--output"
            help = "Explicit output path, for a single input"
            arg_type = String

        "--outdir"
            help = "Output directory; defaults to each input's directory"
            arg_type = String

        "--suffix"
            help = "Output suffix before .nii/.nii.gz"
            arg_type = String
            default = "_downsampled"
    end

    return s
end

function main(args=ARGS)
    LFDown.run_cli(parse_args(args, build_parser()))
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
