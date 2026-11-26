# -------------------------
# Relaxation and receiver noise
# -------------------------

"""Apply monoexponential signal decay; T2 and additional decay times are in milliseconds."""
function apply_relaxation!(samples::AbstractVector, times_ms::AbstractVector; t2_ms::Real=100.0)
    validate_t2(t2_ms)
    validate_sample_values(times_ms, length(samples), "Sample times")

    samples .*= exp.(-times_ms ./ t2_ms)

    return samples
end

"""
Add independent complex Gaussian receiver noise AFTER relaxation. noise_std is
the standard deviation of EACH quadrature, multiplied by per-sample noise_scale.
Relaxation attenuates signal, not receiver noise; it therefore changes local SNR.
"""
function add_noise!(samples::AbstractVector{<:Complex}; noise_std::Real=0.0,
                    noise_scale=ones(length(samples)), rng=Random.default_rng())
    validate_nonnegative(noise_std, "Noise standard deviation")
    validate_sample_values(noise_scale, length(samples), "Noise scale")

    if noise_std == 0
        return samples
    end

    for j in eachindex(samples)
        samples[j] += noise_std * noise_scale[j] * complex(randn(rng), randn(rng))
    end

    return samples
end
