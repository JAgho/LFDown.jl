# -------------------------
# Downsampler hook
# -------------------------
using LinearOperators
using LinearOperatorCollection
using FFTW
"""
Replace this with your real downsampling implementation.

Inputs:
- data_matched: input volume already matched to target dims (and confirmed orientation/voxel sizes)
- traj: trajectory object (from load_trajectory)
- traj_axes: permutation string (e.g. "xzy") specifying which axes the trajectory is defined over

Return: downsampled volume data (typically same dims as target, but up to you)
"""
function downsample_fourier(data_matched, odims; strategy=:cartesian_nyquist, kwargs...)
    if strategy == :cartesian_nyquist
        return downsample_cartesian_nyquist(data_matched, odims)
    end
    # Dummy: identity (no-op)
    return data_matched
end

function center_crop(a, cropdims)
    @assert all(size(a)[1:3] .>= cropdims)
    sx, sy, sz = size(a, 1), size(a, 2), size(a, 3)
    csx = Int(floor((sx - cropdims[1]) / 2)) + 1
    csy = Int(floor((sy - cropdims[2]) / 2)) + 1
    csz = Int(floor((sz - cropdims[3]) / 2)) + 1
    return a[csx:csx+cropdims[1]-1, csy:csy+cropdims[2]-1, csz:csz+cropdims[3]-1, :]
end

function downsample_cartesian_nyquist(data_matched, odims)
    fop = DirFFTOp(ComplexF32, shape=size(data_matched), dims=(1,2,3))
    kdata = reshape(fop * vec(ComplexF32.(data_matched)), size(data_matched))
    # Crop k-space to desired output dims
    kdata_cropped = center_crop(kdata, odims)
    # Inverse FFT to image space
    fop_ds = DirFFTOp(ComplexF32, shape=size(kdata_cropped), dims=(1,2,3))
    data_down = abs.(adjoint(fop_ds) * vec(kdata_cropped))
    return reshape(data_down, (odims..., size(data_matched)[4:end]...))
end


    
