import NIfTI: NIfTIHeader

"""
Map Julia element types to NIfTI datatype codes and bitpix.

This covers the common scalar types. Extend as needed.
NIfTI-1 datatype codes are also used by NIfTI-2 for the `datatype` field.
"""
function nifti_datatype_code(::Type{T}) where {T}
    if T === UInt8
        return (Int16(2),  Int16(8))    # DT_UINT8
    elseif T === Int16
        return (Int16(4),  Int16(16))   # DT_INT16
    elseif T === Int32
        return (Int16(8),  Int16(32))   # DT_INT32
    elseif T === Float32
        return (Int16(16), Int16(32))   # DT_FLOAT32
    elseif T === ComplexF32
        return (Int16(32), Int16(64))   # DT_COMPLEX64 (2xFloat32)
    elseif T === Float64
        return (Int16(64), Int16(64))   # DT_FLOAT64
    elseif T === Int8
        return (Int16(256), Int16(8))   # DT_INT8
    elseif T === UInt16
        return (Int16(512), Int16(16))  # DT_UINT16
    elseif T === UInt32
        return (Int16(768), Int16(32))  # DT_UINT32
    elseif T === Int64
        return (Int16(1024), Int16(64)) # DT_INT64
    elseif T === UInt64
        return (Int16(1280), Int16(64)) # DT_UINT64
    else
        error("Unsupported output element type $(T). Extend nifti_datatype_code for this type.")
    end
end

"""
Set dim[i] (1-based) in an NTuple, returning a new NTuple.
Works for both NTuple{8,Int16} (NIfTI1) and NTuple{8,Int64} (NIfTI2).
"""
@inline function set_ntuple_index(t::NTuple{N,Ti}, i::Int, v) where {N,Ti}
    return ntuple(N) do k
        if k == i
            return convert(Ti, v)
        end

        return t[k]
    end
end

"""
Adjust `dim[1]` (ndims) to be consistent with trailing dimensions.

Rule:
- nd = max(existing spatial dims, 3) at minimum if dim2/dim3 nonzero
- if dim4 > 1, ensure nd >= 4
- if dim4 <= 1, you can set nd back to 3 (common for 3D volumes)
"""
function normalize_ndims(dim::NTuple{8,T}) where {T<:Integer}
    nd = Int(dim[1])
    # ensure at least 3 if dims 2-4 imply spatial axes exist
    if dim[2] > 0 && dim[3] > 0 && dim[4] > 0
        nd = max(nd, 3)
    end
    if dim[5] > 1
        nd = max(nd, 4)
    elseif nd >= 4 && dim[5] <= 1
        # collapse back to 3D if 4th dim is singleton
        nd = 3
    end
    return set_ntuple_index(dim, 1, nd)
end

"""
    with_dim4_and_type(hdr::NIfTIHeader; dim4::Integer, outtype::Union{Nothing,DataType}=nothing, copy::Bool=true)

Return a header with updated 4th dimension size and (optionally) updated datatype/bitpix.

- `dim4` sets NIfTI dim[5] (Julia 1-based indexing; NIfTI uses dim[1]=ndims, dim[2]=X, dim[3]=Y, dim[4]=Z, dim[5]=T)
- `outtype` if provided updates `datatype` and `bitpix`
- `copy=true` returns a modified copy; set `copy=false` to mutate in place
"""
function with_dim4_and_type(
    hdr::NIfTIHeader;
    dim4::Integer,
    outtype::Union{Nothing,DataType}=nothing,
    copy::Bool=true,
)
    dim4 < 1 && error("dim4 must be >= 1, got $(dim4)")

    if copy
        h = deepcopy(hdr)
    else
        h = hdr
    end

    # Update dim[5] (4th data dimension)
    d = getfield(h, :dim)
    d = set_ntuple_index(d, 5, dim4)
    d = normalize_ndims(d)
    setfield!(h, :dim, d)

    # Optionally update datatype/bitpix
    if outtype !== nothing
        dt, bp = nifti_datatype_code(outtype)
        setfield!(h, :datatype, dt)
        setfield!(h, :bitpix, bp)
    end

    return h
end
