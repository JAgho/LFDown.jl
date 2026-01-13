
# -------------------------
# NIfTI orientation / affine
# -------------------------
# We compute a "best effort" voxel->world affine from header fields.
# This is enough for an orientation/equivalence check (with tolerance).
#
# NIfTI headers can define transforms using sform (srow_*) or qform (quaternions).
# Many tools prioritize one or the other depending on codes and conventions. :contentReference[oaicite:3]{index=3}

"""
Return 4x4 affine matrix from NIfTI header.

Best-effort rules:
- If sform_code > 0 and srow_x/y/z present: use srow_*
- Else if qform_code > 0: build from quaternion + pixdim + qoffset
- Else: diagonal from voxel sizes (pixdim) with origin at 0
"""
function affine_from_header(hdr)::Matrix{Float64}
    # Try sform
    sform_code = getproperty(hdr, :sform_code)
    if sform_code !== nothing && sform_code > 0
        # srow_x, srow_y, srow_z each length-4
        sx = getproperty(hdr, :srow_x)
        sy = getproperty(hdr, :srow_y)
        sz = getproperty(hdr, :srow_z)
        if sx !== nothing && sy !== nothing && sz !== nothing
            A = Matrix{Float64}(I, 4, 4)
            A[1, :] .= Float64.(sx)
            A[2, :] .= Float64.(sy)
            A[3, :] .= Float64.(sz)
            return A
        end
    end

    # Try qform
    qform_code = getproperty(hdr, :qform_code)
    if qform_code !== nothing && qform_code > 0
        b = Float64(getproperty(hdr, :quatern_b) === nothing ? 0.0 : hdr.quatern_b)
        c = Float64(getproperty(hdr, :quatern_c) === nothing ? 0.0 : hdr.quatern_c)
        d = Float64(getproperty(hdr, :quatern_d) === nothing ? 0.0 : hdr.quatern_d)
        a = sqrt(max(0.0, 1.0 - (b*b + c*c + d*d)))

        qoffset_x = Float64(getproperty(hdr, :qoffset_x) === nothing ? 0.0 : hdr.qoffset_x)
        qoffset_y = Float64(getproperty(hdr, :qoffset_y) === nothing ? 0.0 : hdr.qoffset_y)
        qoffset_z = Float64(getproperty(hdr, :qoffset_z) === nothing ? 0.0 : hdr.qoffset_z)

        pixdim = getproperty(hdr, :pixdim)
        dx = pixdim === nothing ? 1.0 : Float64(pixdim[2])
        dy = pixdim === nothing ? 1.0 : Float64(pixdim[3])
        dz = pixdim === nothing ? 1.0 : Float64(pixdim[4])

        qfac = 1.0
        if pixdim !== nothing && length(pixdim) >= 1
            qfac = Float64(pixdim[1])
            if qfac == 0.0
                qfac = 1.0
            end
        end
        dz *= qfac

        R = [
            a*a + b*b - c*c - d*d   2b*c - 2a*d           2b*d + 2a*c
            2b*c + 2a*d             a*a + c*c - b*b - d*d 2c*d - 2a*b
            2b*d - 2a*c             2c*d + 2a*b           a*a + d*d - b*b - c*c
        ]

        # scale columns by voxel sizes
        M = R * Diagonal([dx, dy, dz])

        A = Matrix{Float64}(I, 4, 4)
        A[1:3, 1:3] .= M
        A[1:3, 4] .= [qoffset_x, qoffset_y, qoffset_z]
        return A
    end

    # fallback
    pixdim = getproperty(hdr, :pixdim)
    dx = pixdim === nothing ? 1.0 : Float64(pixdim[2])
    dy = pixdim === nothing ? 1.0 : Float64(pixdim[3])
    dz = pixdim === nothing ? 1.0 : Float64(pixdim[4])
    A = Matrix{Float64}(I, 4, 4)
    A[1,1] = dx; A[2,2] = dy; A[3,3] = dz
    return A
end

function approx_same_orientation(h1, h2; atol=1e-4, rtol=1e-4)
    A1 = affine_from_header(h1)
    A2 = affine_from_header(h2)
    return isapprox(A1, A2; atol=atol, rtol=rtol)
end

function voxel_sizes(hdr)
    pixdim = getproperty(hdr, :pixdim)
    if pixdim === nothing
        return (1.0, 1.0, 1.0)
    end
    return (Float64(pixdim[2]), Float64(pixdim[3]), Float64(pixdim[4]))
end