#!/usr/bin/env julia
using Pkg

# Allow running from the project root without global installs:
#   julia --project=. bin/downsample_nifti.jl --help
Pkg.activate(eval(@__DIR__) * "/..")
Pkg.instantiate()

using ArgParse
using LFDown

function build_parser()
    s = ArgParseSettings()
    s.prog = "downsample_nifti.jl"
    s.description = "Downsample NIfTI volume(s) along a k-space/trajectory definition, after matching target dims."

    @add_arg_table s begin
        "--input"
            help = "Input NIfTI file to downsample (mutually exclusive with --glob)"
            arg_type = String
            default = nothing

        "--glob"
            help = "Glob pattern matching input NIfTI files (mutually exclusive with --input)"
            arg_type = String
            default = nothing

        "--target"
            help = "Target NIfTI file whose orientation, voxel size, and dims define the output framing"
            arg_type = String
            required = true

        "--traj_file"
            help = "Trajectory file path (mutually exclusive with --traj-spec)"
            arg_type = String
            default = nothing

        "--traj_spec"
            help = "Trajectory specification string (mutually exclusive with --traj-file)"
            arg_type = String
            default = nothing

        "--traj_axes"
            help = "Permutation of xyz specifying which axes the trajectory is defined over (e.g. xyz, xzy, yxz)"
            arg_type = String
            default = "xyz"

        "--output"
            help = "Explicit output path (only valid for single --input; not allowed with --glob)"
            arg_type = String
            default = nothing

        "--outdir"
            help = "Output directory (recommended when using --glob). Defaults to each input's directory."
            arg_type = String
            default = nothing

        "--suffix"
            help = "Suffix to append to the output filename stem (before .nii/.nii.gz)."
            arg_type = String
            default = "_downsampled"

    end

    return s
end

function main()
    s = build_parser()
    args = parse_args(s)
    LFDown.run_cli(args)
end

main()
