using Test
using LFDown
using FFTW
using NFFT
using NIfTI
using Random
using LinearAlgebra
using HDF5

@testset "Cartesian sampling" begin
    rng = MersenneTwister(1)
    for dims in ((8, 6, 4), (7, 5, 3), (8, 5, 4))
        image = randn(rng, ComplexF32, dims)
        result = downsample_fourier(image, dims; t2_ms=Inf, magnitude=false)
        @test result ≈ image rtol=2e-6
    end
    for odims in ((4, 3, 2), (5, 4, 3))
        image = fill(3f0, 8, 6, 4)
        @test downsample_fourier(image, odims; t2_ms=Inf) ≈ fill(3f0, odims)
        reference = LFDown.center_crop(fftshift(fft(ifftshift(image))), odims)
        reference = fftshift(ifft(ifftshift(reference))) .* prod(odims) ./ length(image)
        @test downsample_fourier(image, odims; t2_ms=Inf, magnitude=false) ≈ reference
    end
    volumes = cat(fill(2f0, 8, 6, 4), fill(5f0, 8, 6, 4); dims=4)
    result = downsample_fourier(volumes, (4, 3, 2); t2_ms=Inf)
    @test size(result) == (4, 3, 2, 2)
    @test all(result[:, :, :, 1] .≈ 2)
    @test all(result[:, :, :, 2] .≈ 5)
    @test_throws ArgumentError downsample_fourier(volumes, (9, 3, 2))
end

@testset "Nonuniform Fourier operator" begin
    rng = MersenneTwister(2)
    for dims in ((6, 4, 4), (5, 3, 3))
        nodes = rand(rng, 3, 15) .* 0.7 .- 0.35
        image = randn(rng, ComplexF32, dims)
        sampling = LFDown.plan_sampling(nodes, dims)
        exact = NDFTPlan(nodes, dims)
        samples = LFDown.sample_kspace(image, sampling)
        @test samples ≈ exact * image rtol=3e-5
        data = randn(rng, ComplexF32, 15)
        @test LFDown.backproject(data, sampling) ≈ adjoint(exact) * data rtol=3e-5
        @test dot(samples, data) ≈ dot(vec(image), vec(LFDown.backproject(data, sampling))) rtol=3e-5
    end
    # Different input/output sizes must use the same physical k coordinates.
    idims, odims = (8, 6, 4), (4, 3, 2)
    traj = Trajectory(rand(rng, 3, 16) .* 0.6 .- 0.3; times_ms=collect(1.0:16.0))
    image = randn(rng, ComplexF32, idims)
    actual = traj.nodes .+ [0.01, 0.02, 0.0]
    samples = NDFTPlan(actual .* (collect(odims) ./ collect(idims)), idims) * image
    samples .*= sqrt(prod(odims)) / prod(idims) .* exp.(-traj.times_ms ./ 100)
    reference = adjoint(NDFTPlan(traj.nodes, odims)) * samples .* sqrt(prod(odims)) / length(samples)
    result = downsample_trajectory(image, traj, odims; k_shift=(0.01, 0.02, 0.0), magnitude=false, density_compensation=:none)
    @test result ≈ reference rtol=4e-5
end

@testset "Trajectory files and timing" begin
    traj = LFDown.cartesian_trajectory((4, 3, 2))
    @test size(traj.nodes) == (3, 24)
    @test LFDown.sample_times(traj; echo_spacing_ms=10, echo_train_length=2) == repeat([0, 10], inner=4, outer=3)
    @test LFDown.sample_times(traj; echo_spacing_ms=10, echo_train_length=2, first_echo_ms=5) == repeat([5, 15], inner=4, outer=3)
    @test LFDown.validate_axes_perm("XZY") == "xzy"
    @test_throws ArgumentError LFDown.validate_axes_perm("xxx")
    mktempdir() do dir
        path = joinpath(dir, "trajectory.csv")
        write(path, "# kx ky kz time weight noise\n0.1,0.2,0.3,10,1,2\n0,0,0,20,2,3\n")
        loaded = LFDown.load_trajectory(path, nothing, (4, 3, 2); traj_axes="zxy")
        @test loaded.nodes[:, 1] ≈ [0.2, 0.3, 0.1]
        @test loaded.times_ms == [10, 20]
        @test loaded.weights == [1, 2]
        @test loaded.noise_scale == [2, 3]
        @test LFDown.sample_times(loaded) == [10, 20]
        @test_throws ArgumentError LFDown.load_trajectory(path, "cartesian", (4, 3, 2))
        write(path, "0 0 NaN\n")
        @test_throws ArgumentError LFDown.load_trajectory(path, nothing, (4, 3, 2))
    end
    radial = LFDown.load_trajectory(nothing, "radial:30:8", (4, 4, 4))
    @test size(radial.nodes) == (3, 240)
    @test radial.readout_length == 8
    @test all(isfinite, downsample_trajectory(ones(Float32, 8, 8, 8), radial, (4, 4, 4)))
    @test_throws ArgumentError LFDown.sample_times(traj; echo_train_length=0)
end

@testset "Relaxation and receiver noise" begin
    times = [0.0, 100.0, 200.0]
    samples = ones(ComplexF64, 3)
    LFDown.apply_relaxation!(samples, times)
    @test samples ≈ exp.(-times ./ 100)
    @test_throws ArgumentError LFDown.apply_relaxation!(samples, times; t2_ms=0)
    @test_throws ArgumentError LFDown.add_noise!(samples; noise_std=-1)
    # Later noise must be independent of the decay applied to the signal.
    a, b = ones(ComplexF64, 3), zeros(ComplexF64, 3)
    LFDown.apply_relaxation!(a, times)
    LFDown.add_noise!(a; noise_std=0.1, rng=MersenneTwister(4))
    LFDown.add_noise!(b; noise_std=0.1, rng=MersenneTwister(4))
    @test a - exp.(-times ./ 100) ≈ b
    n = 30000
    noise = zeros(ComplexF64, 2n)
    LFDown.add_noise!(noise; noise_std=2.0, noise_scale=vcat(ones(n), fill(3.0, n)), rng=MersenneTwister(5))
    @test abs(sum(noise) / length(noise)) < 0.1
    @test sum(abs2, real.(noise[1:n])) / n ≈ 4 rtol=0.03
    @test sum(abs2, imag.(noise[n+1:end])) / n ≈ 36 rtol=0.03
    # With target-unitary scaling, Cartesian image noise has the same variance.
    image = downsample_fourier(zeros(Float32, 64, 32, 16), (32, 16, 8);
        noise_std=2.0, t2_ms=Inf, magnitude=false, rng=MersenneTwister(6))
    @test sum(abs2, image) / length(image) ≈ 8 rtol=0.05
end

@testset "Encoding perturbations" begin
    nodes = [0.1 -0.2; 0.2 0.1; -0.1 0.0]
    traj = Trajectory(nodes)
    @test LFDown.perturb_trajectory(traj; k_shift=(0.01, 0.02, 0.03)) ≈ nodes .+ [0.01, 0.02, 0.03]
    values = zeros(3, 4, 2, 3)
    for index in CartesianIndices(size(values)[1:3])
        k = [(index[d]-1) / (size(values, d)-1) - 0.5 for d in 1:3]
        values[Tuple(index)..., :] .= [0.1*k[1], 0.2*k[2], -0.1*k[3]]
    end
    atlas = KSpaceAtlas(values)
    transformed = LFDown.perturb_trajectory(traj; k_atlas=atlas)
    @test transformed ≈ nodes .* [1.1, 1.2, 0.9]
    for index in CartesianIndices(size(values)[1:3]), d in 1:3
        values[Tuple(index)..., d] += (index[d]-1) / (size(values, d)-1) - 0.5
    end
    @test LFDown.perturb_trajectory(traj; k_atlas=KSpaceAtlas(values; mode=:absolute)) ≈ transformed
    @test traj.nodes == nodes
    @test LFDown.perturb_trajectory(traj; jitter_std=0.01, jitter_axes="xy", rng=MersenneTwister(2)) ==
          LFDown.perturb_trajectory(traj; jitter_std=0.01, jitter_axes="xy", rng=MersenneTwister(2))
    @test_throws ArgumentError KSpaceAtlas(zeros(2, 2, 2, 2))
    @test_throws ArgumentError LFDown.perturb_trajectory(traj; jitter_std=-1)
    @test_throws ArgumentError LFDown.plan_sampling(fill(0.6, 3, 2), (4, 4, 4))
end

@testset "NIfTI processing and CLI" begin
    include(joinpath(@__DIR__, "..", "src", "cli.jl"))
    mktempdir() do dir
        input = joinpath(dir, "input.nii.gz")
        target = joinpath(dir, "target.nii")
        output = joinpath(dir, "output.nii.gz")
        nii = NIVolume(fill(Int16(2), 8, 6, 4, 2); voxel_size=(1.0, 1.0, 1.0), scl_slope=2, scl_inter=3)
        niwrite(input, nii)
        reference = NIVolume(zeros(Int16, 4, 3, 2); voxel_size=(2.0, 2.0, 2.0), scl_slope=3, scl_inter=5)
        niwrite(target, reference)
        main(["--input", input, "--target", target, "--output", output, "--t2", "Inf"])
        result = niread(output)
        @test size(result) == (4, 3, 2, 2)
        @test Array(result) ≈ fill(7f0, 4, 3, 2, 2)
        @test result.header.datatype == 16
        @test voxel_size(result.header) == voxel_size(reference.header)
        @test LFDown.affine_from_header(result.header) == LFDown.affine_from_header(reference.header)
        main(["--input", input, "--target", target, "--output", output, "--complex-output", "--noise-std", "0.1", "--seed", "10"])
        a = niread(output)
        main(["--input", input, "--target", target, "--output", output, "--complex-output", "--noise-std", "0.1", "--seed", "10"])
        @test a.header.datatype == 32
        @test a.raw == niread(output).raw
        @test_throws ArgumentError main(["--input", input, "--target", target, "--output", input])
        dummy = joinpath(dir, "dummy.nii")
        @test isempty(main(["--input", input, "--target", target, "--output", dummy, "--strategy", "dummy"]))
        @test !isfile(dummy)
    end
end

@testset "HDF5 acquisitions" begin
    mktempdir() do dir
        path = joinpath(dir, "acquisition.h5")
        phases = zeros(3, 2, 3)
        phases[1, :, :] .= [-0.1 0.0 0.1; 0.1 0.2 0.3]
        echoes = [0.0 0.0 0.0; 10.0 10.0 10.0]
        offsets = [0.0, 0.1, 0.2, 0.3]
        atlas = KSpaceAtlas(fill(0.01, 2, 3, 4, 3); mode=:absolute,
            lower=(-0.6, -0.6, -0.6), upper=(0.6, 0.6, 0.6))
        write_acquisition(path; phase_encode=phases, readout_length=4,
            readout_direction=[0.0, 0.0, 1.0], echo_times_ms=echoes,
            readout_times_ms=offsets, noise_scale=fill(2.0, 2, 3), atlas=atlas)
        traj = LFDown.load_trajectory(path, nothing, (4, 4, 4))
        @test size(traj.nodes) == (3, 24)
        @test traj.readout_length == 4
        @test traj.nodes[:, 1] ≈ [-0.1, 0.0, -0.5]
        @test traj.nodes[:, 5] ≈ [0.1, 0.0, -0.5]
        @test traj.nodes[:, 9] ≈ [0.0, 0.0, -0.5]
        @test traj.times_ms ≈ vec(reshape(offsets, 4, 1, 1) .+ reshape(echoes, 1, 2, 3))
        @test all(traj.noise_scale .== 2)
        loaded_atlas = LFDown.load_k_atlas(path)
        @test loaded_atlas.mode == :absolute
        @test loaded_atlas.values == atlas.values
        @test loaded_atlas.lower == atlas.lower
        @test LFDown.load_k_atlas(path; mode=:displacement).mode == :displacement
        swapped = LFDown.load_trajectory(path, nothing, (4, 4, 4); traj_axes="zxy")
        @test swapped.nodes == traj.nodes[[2, 3, 1], :]
        @test_throws ArgumentError write_acquisition(path; phase_encode=phases)
        @test_throws ArgumentError LFDown.load_hdf5_trajectory(path; readout_length=5)
        full = joinpath(dir, "full.h5")
        write_acquisition(full; kspace=reshape(traj.nodes, 3, 4, 2, 3), times_ms=reshape(traj.times_ms, 4, 2, 3))
        @test LFDown.load_hdf5_trajectory(full).nodes == traj.nodes
        image = randn(MersenneTwister(8), Float32, 8, 8, 8)
        @test downsample_trajectory(image, LFDown.load_hdf5_trajectory(full), (4, 4, 4)) ≈
              downsample_trajectory(image, Trajectory(traj.nodes; times_ms=traj.times_ms), (4, 4, 4))
        bad = joinpath(dir, "bad.h5")
        @test_throws DimensionMismatch write_acquisition(bad; kspace=zeros(2, 4, 3, 2))
        @test !isfile(bad)
        @test_throws ArgumentError LFDown.perturb_trajectory(Trajectory(fill(0.7, 3, 1)); k_atlas=atlas)
    end
end

@testset "Density compensation" begin
    dims = (4, 4, 4)
    grid = LFDown.cartesian_trajectory(dims)
    nodes = hcat(grid.nodes, repeat(grid.nodes[:, 1:8], 1, 3))
    traj = Trajectory(nodes; times_ms=zeros(size(nodes, 2)))
    image = randn(MersenneTwister(9), ComplexF32, dims)
    @test downsample_trajectory(image, traj, dims; magnitude=false) ≈ image rtol=2e-6
    unweighted = downsample_trajectory(image, traj, dims; density_compensation=:none, magnitude=false)
    @test norm(unweighted - image) > 0.1
    provided = Trajectory(nodes; times_ms=traj.times_ms, weights=ones(size(nodes, 2)))
    @test downsample_trajectory(image, provided, dims; magnitude=false) ≈ unweighted
    @test downsample_trajectory(image, provided, dims; density_compensation=:estimate, magnitude=false) ≈ image rtol=2e-6
    sampling = LFDown.plan_sampling(grid.nodes .* 0.95, dims)
    weights = LFDown.density_weights(sampling, size(grid.nodes, 2); iterations=10)
    @test all(isfinite, weights)
    @test all(weights .> 0)
    @test sum(weights) ≈ length(weights) rtol=2e-6
    @test_throws ArgumentError downsample_trajectory(image, traj, dims; density_compensation=:unknown)
    @test_throws ArgumentError LFDown.density_weights(sampling, 64; iterations=0)
end

@testset "Phase-encoding jitter" begin
    cartesian = LFDown.cartesian_trajectory((4, 3, 2))
    jittered = LFDown.perturb_trajectory(cartesian; jitter_std=0.0001, rng=MersenneTwister(10))
    @test jittered[1, :] == cartesian.nodes[1, :]
    offsets = reshape(jittered - cartesian.nodes, 3, 4, :)
    @test any(abs.(offsets[2:3, :, :]) .> 0)
    @test all(isapprox(offsets[:, readout, :], offsets[:, 1, :]; atol=1e-16) for readout in 2:4)
    swapped = LFDown.load_trajectory(nothing, "cartesian", (4, 3, 2); traj_axes="zxy")
    perturbed = LFDown.perturb_trajectory(swapped; jitter_std=0.0001, rng=MersenneTwister(10))
    @test perturbed[3, :] == swapped.nodes[3, :]
    radial = LFDown.radial_trajectory(10, 8)
    delta = LFDown.perturb_trajectory(radial; jitter_std=0.0001, rng=MersenneTwister(10)) - radial.nodes
    for spoke in 1:10
        first = (spoke - 1) * 8 + 1
        direction = radial.nodes[:, first+7] - radial.nodes[:, first]
        @test abs(dot(direction, delta[:, first])) < 1e-15
    end
    override = LFDown.perturb_trajectory(cartesian; jitter_std=0.0001, jitter_axes="xy", rng=MersenneTwister(10))
    @test override[3, :] == cartesian.nodes[3, :]
    @test any(override[1, :] .!= cartesian.nodes[1, :])
    @test_throws ArgumentError LFDown.perturb_trajectory(cartesian; jitter_axes="xx")
    @test_throws ArgumentError LFDown.perturb_trajectory(Trajectory(zeros(3, 2)); jitter_std=0.0001)
end
