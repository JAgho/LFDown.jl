
# -------------------------
# Utilities: paths / naming
# -------------------------

function expand_inputs(input_file::Union{Nothing,String}, input_glob::Union{Nothing,String})
    if (input_file === nothing) == (input_glob === nothing)
        error("Specify exactly one of --input or --glob.")
    end
    if input_file !== nothing
        return [input_file]
    else
        files = glob(input_glob)
        isempty(files) && error("Glob matched 0 files: $(input_glob)")
        return sort(files)
    end
end

function ensure_outpath(inpath::String; outdir::Union{Nothing,String}, suffix::String, explicit_out::Union{Nothing,String})
    if explicit_out !== nothing
        return explicit_out
    end
    if outdir === nothing
        od = dirname(inpath)
    else
        od = outdir
    end

    mkpath(od)

    base = basename(inpath)

    # handle .nii.gz vs .nii
    if endswith(lowercase(base), ".nii.gz")
        stem = base[1:end-7]
        ext = ".nii.gz"
    elseif endswith(lowercase(base), ".nii")
        stem = base[1:end-4]
        ext = ".nii"
    else
        stem = splitext(base)[1]
        ext = splitext(base)[2]
    end

    return joinpath(od, stem * suffix * ext)
end
