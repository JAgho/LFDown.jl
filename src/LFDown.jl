module LFDown

using NIfTI
using Glob
using LinearAlgebra

export run_cli


include("io.jl")

include("orientation.jl")

include("crop.jl")

include("downsample.jl")

include("trajectory.jl")

include("nifti_headers.jl")
# -------------------------
# Main processing
# -------------------------

function process_one(infile::String, target_nii, traj, traj_axes::String;
                     outpath::String, enforce_voxel_size::Bool=true)

    nii = niread(infile)


    # crop/pad to match target dims
    target_dims = (size(target_nii.raw, 1), size(target_nii.raw, 2), size(target_nii.raw, 3))

    in_pix  = voxel_size(nii.header)
    tgt_pix = voxel_size(target_nii.header)
    
    data_matched = match_xyz_fov(
        nii.raw,
        (Float64(in_pix[1]),  Float64(in_pix[2]),  Float64(in_pix[3])),
        target_dims,
        (Float64(tgt_pix[1]), Float64(tgt_pix[2]), Float64(tgt_pix[3]));
        rounding = :round,
        tolerance_mm = 1.5,
    )
    
    println("Matched dims for $(infile): ", size(nii.raw), " -> ", size(data_matched))

    # 4) downsample (dummy hook)
    data_down = downsample_fourier(data_matched, target_dims)

    # 5) save
    new_hdr = with_dim4_and_type(target_nii.header; dim4=size(data_down, 4))
    #println("sum of first volume: ", sum(data_down[:,:,:,1]), "sum of second volume: ", sum(data_down[:,:,:,2]))
    outnii = NIVolume(new_hdr, target_nii.extensions, data_down)
    niwrite(outpath, outnii)
    return outpath
end

# -------------------------
# CLI
# -------------------------

function run_cli(parsed_args::Dict{String,Any})
    inputs = expand_inputs(get(parsed_args, "input", nothing), get(parsed_args, "glob", nothing))

    target_path = parsed_args["target"]
    target_nii = niread(target_path)

    traj_axes = validate_axes_perm(parsed_args["traj_axes"])
    traj = load_trajectory(get(parsed_args, "traj_file", nothing), get(parsed_args, "traj_spec", nothing))

    suffix = parsed_args["suffix"]
    outdir = get(parsed_args, "outdir", nothing)
    explicit_out = get(parsed_args, "output", nothing)

    # If multiple inputs, explicit --output doesn't make sense
    if length(inputs) > 1 && explicit_out !== nothing
        error("When multiple inputs are provided (via --glob), do not use --output. Use --outdir and --suffix instead.")
    end

    enforce_voxel = !get(parsed_args, "allow_voxel_mismatch", false)

    outputs = String[]
    for f in inputs
        outpath = ensure_outpath(f; outdir=outdir, suffix=suffix, explicit_out=explicit_out)
        push!(outputs, process_one(f, target_nii, traj, traj_axes; outpath=outpath, enforce_voxel_size=enforce_voxel))
    end

    println("Wrote $(length(outputs)) file(s):")
    for o in outputs
        println("  ", o)
    end
end




end # module LFDown
