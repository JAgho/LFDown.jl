LFDown.jl
=========

Fourier degradation of 3D/4D MR images to approximate a lower-resolution acquisition. Input and target NIfTIs must already be aligned with corresponding voxel axes. The existing centre crop/pad matches the input's physical FOV to the target without interpolating the input. The target supplies output dimensions, voxel sizes and spatial header geometry; it does not supply signal data.

## Running

Install the Julia dependencies once:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. src/cli.jl --help
```

A Cartesian acquisition with the default artificial T2 decay:

```sh
julia --project=. src/cli.jl \
    --input high_field.nii.gz --target low_field.nii.gz \
    --output degraded.nii.gz
```

A supplied acquisition with encoding errors and receiver noise:

```sh
julia --project=. src/cli.jl \
    --input high_field.nii.gz --target low_field.nii.gz \
    --traj-file acquisition.h5 --k-atlas nonlinearity.h5 \
    --k-shift 0.001 0 0 --jitter-std 0.0001 \
    --t2 100 --noise-std 0.02 --seed 42 \
    --output degraded.nii.gz
```

Synthetic 3D radial sampling is available as `--traj-spec radial:512:128` (512 spokes, 128 samples/spoke). With `radial:512`, the readout length defaults to the largest output dimension. Cartesian sampling is `--traj-spec cartesian`. `--traj-axes xzy` labels coordinate components and the generated scan axes. Older underscore spellings (`--traj_file`, `--traj_spec`, `--traj_axes`) remain accepted.

Use `--glob 'data/*.nii.gz' --outdir results --suffix _degraded` for multiple inputs. A single `--output` is permitted only for a single input. `--complex-output` preserves the complex image; otherwise output is Float32 magnitude. `--strategy cartesian_nyquist` selects the Cartesian pathway explicitly. `--strategy dummy` prints matched dimensions and writes nothing.

For Fourier downsampling without additional degradation, use `--t2 Inf`; shift, jitter and noise are already zero by default. Unlike the prototype's normalization, image intensity is preserved across resolution changes and processing a 4D input does not introduce a volume-count scale factor.

## Acquisition model

The steps are separate functions, in this order:

1. Generate/load the nominal trajectory, in acquisition order.
2. Transform its coordinates using a k-space atlas, then add a fixed shift and Gaussian phase-encoding jitter, held constant along each readout.
3. Fourier-sample each high-resolution volume at these actual coordinates.
4. Multiply each sample by `exp(-time_ms / T2_ms)`.
5. Add complex Gaussian receiver noise to the relaxed samples.
6. Perform weighted adjoint backprojection at the **nominal** coordinates, then optionally take magnitude.

Grid-aligned sampling uses FFTW. Other coordinates use NFFT.jl. Input/output frequency coordinates are related through the matched FOV, so a low-resolution acquisition samples the correct central portion of the high-resolution spectrum. Samples outside the input Nyquist range are rejected. Frequencies outside the output Nyquist range alias onto the output grid.

Defaults are T2 = **100 ms**, echo spacing = **5 ms**, **32 echoes/train**, and an additional first-echo decay time of **0 ms**. Without explicit sample times, each consecutive readout is one echo, and time resets after the specified echo train length. Cartesian readouts follow the first trajectory axis; radial readouts follow each spoke. These are synthetic defaults, not a calibrated scanner protocol. Use acquisition metadata for instrument-specific timing. `--first-echo-time` adds an initial decay offset; `--echo-spacing 0` with the default initial offset disables generated decay. Explicit file times take precedence over these timing flags.

Thermal receiver noise is not multiplied by the T2 envelope: relaxation changes signal and local SNR. With `--noise-std σ`, each real/imaginary quadrature gets independent noise with standard deviation `σ * noise_scale[j]`. A trajectory's optional noise scales model genuinely heteroscedastic receiver samples. Sampling density and reconstruction weights shape the reconstructed noise covariance. Relaxation alone does not make the absolute variance of additive thermal noise depend on echo time.

Fourier normalization is `sqrt(Nout)/Nin` for acquisition and `sqrt(Nout)/sum(weights)` for backprojection, where N is the spatial voxel count. Full Cartesian sampling therefore preserves constant image intensity, and `noise_std` is also the per-quadrature image noise standard deviation for an unweighted full Cartesian acquisition. Noise levels are absolute signal units, not an automatically estimated SNR; the default is zero so acquisition noise strength is an explicit choice.

The reconstruction is an adjoint, not an iterative image inverse. With `--density-compensation auto` (default), supplied weights take precedence; otherwise density compensation is estimated from the nominal coordinates. Cartesian nodes use inverse sample multiplicity, while nonuniform nodes use 10 fixed-point iterations (`--density-iterations`). Nonuniform weights use NFFTTools’ [Pipe–Menon density compensation](https://pubmed.ncbi.nlm.nih.gov/10025627/) on the NUFFT interpolation kernel, normalized to mean one. `--density-compensation none` uses supplied weights or unit weights; `estimate` overrides supplied weights. The built-in spherical radial trajectory supplies approximate radius-squared weights. Nonuniform backprojections retain the trajectory's point-spread function and can have biased intensities. Encoding perturbations are shared across volumes in a 4D input; receiver noise is independently drawn for each volume. A seed gives repeatability for the same input order and software environment. A uniform k-shift can mainly affect phase, so complex output is useful when inspecting it.

Stimulated echoes, RF/B1 imperfections, coil sensitivities and existing high-field image noise are not separately modelled. No registration, motion correction or relaxation correction is performed. The scalar T2 describes additional monoexponential decay, rather than a tissue-specific contrast conversion.

## Text trajectories

`--traj-file trajectory.csv` also accepts whitespace-delimited text. Each row is one sample:

```text
# kx ky kz [time_ms [weight [noise_scale]]]
-0.25, 0.00, 0.00, 0, 1, 1
 0.00, 0.00, 0.00, 5, 1, 2
 0.25, 0.00, 0.00, 10, 1, 1
```

Coordinates are cycles per **output voxel**, relative to k=0. A Cartesian frequency bin is `integer / output_size` along each axis. Multiply cycles/mm by the corresponding output voxel size in mm to convert units. Times are nonnegative additional decay times in ms and may reset between shots. The optional weight and noise scale must be finite and nonnegative. Blank lines and `#` comments are supported; column headings are not. With no explicit times, `--readout-length` groups samples into echoes (default: the output size along the first trajectory axis).

## HDF5 acquisitions

LFDown files have root attribute `lfdown_version = 1`. Trajectory and nonlinearity groups each have attribute `units = "cycles_per_voxel"`. Coordinates always refer to the target voxel grid. Array dimensions below distinguish the HDF5/C/Python order from Julia's reversed HDF5 order; the coordinate component is contiguous in Julia.

| Dataset | HDF5 / Python shape | Julia shape |
| --- | --- | --- |
| `trajectory/kspace` | `(shot, phase, readout, 3)` | `(3, readout, phase, shot)` |
| `trajectory/phase_encode` | `(shot, phase, 3)` | `(3, phase, shot)` |
| `trajectory/readout` | `(readout,)` | `(readout,)` |
| `trajectory/readout_direction` | `(3,)` | `(3,)` |
| `trajectory/times_ms` | `(shot, phase, readout)` | `(readout, phase, shot)` |
| `trajectory/echo_times_ms` | `(shot, phase)` | `(phase, shot)` |
| `trajectory/readout_times_ms` | `(readout,)` | `(readout,)` |
| `trajectory/weights`, `trajectory/noise_scale` | scalar, `(shot, phase)`, or `(shot, phase, readout)` | scalar, `(phase, shot)`, or `(readout, phase, shot)` |
| `nonlinearity/values` | `(kz, ky, kx, 3)` | `(3, kx, ky, kz)` |

Provide either full `kspace` or compact `phase_encode` plus `readout_direction`. The compact representation expands as `phase_encode[:, phase, shot] + readout[sample] * readout_direction`. `phase` means successive echo/readout lines within a shot, not an index in a Cartesian phase-encode grid; arbitrary nonuniform phase encodes are supported. Samples flatten with coordinate first, then readout, phase, shot.

For compact files, `readout` can be replaced by a scalar `readout_length`: this generates `(0:n-1 - floor(n/2))/n`. An explicit readout vector permits other extents, oversampling and polarity. If `readout_length` is also stored alongside coordinates, it must agree with their dimensions.

Timing can be full `times_ms`, or `echo_times_ms` plus optional signed `readout_times_ms` offsets. Their sum must be nonnegative. With neither timing form, CLI timing defaults apply. Echo times can be a scalar, per-line array, or full sample array. The two timing forms cannot be combined. Omitted weights are estimated by the default density compensation mode; omitted noise scales are one. Store explicit unit weights to request them under `auto`, or use `--density-compensation none`. If `metadata/matrix_size` is present, it must match target dimensions after `--traj-axes`, to avoid misinterpreting normalized frequencies.

For example, in Julia:

```julia
using LFDown

phase_encode = zeros(3, 8, 4)  # coordinate, phase, shot
phase_encode[1, :, :] .= collect(-4:3) ./ 8
phase_encode[2, :, :] .= reshape(collect(-2:1) ./ 4, 1, 4)
echo_times = repeat(reshape(collect(0:7) .* 5.0, 8, 1), 1, 4)
write_acquisition("acquisition.h5";
    phase_encode=phase_encode, readout_length=32,
    readout_direction=[0.0, 0.0, 1.0], echo_times_ms=echo_times)
```

`write_acquisition` can also write full coordinates, sample weights/noise scales, metadata and an atlas. It validates trajectories before installing the output and refuses to overwrite an existing file. One HDF5 file may contain both a trajectory and a nonlinearity group; select both explicitly with `--traj-file acquisition.h5 --k-atlas acquisition.h5`.

## K-space nonlinearity fields

`--k-atlas` accepts an LFDown HDF5 file or a 4D NIfTI with shape `(nx, ny, nz, 3)`. Values are displacements by default, or transformed absolute coordinates with `--k-atlas-mode absolute`. HDF5 stores its default mode in the `nonlinearity` group's `mode` attribute. NIfTI spatial affines are ignored for these k-space fields.

Each grid axis spans [-0.5, 0.5], including both endpoints. HDF5 may override this domain using three-element datasets `nonlinearity/lower` and `nonlinearity/upper`. Coordinates outside the atlas domain are rejected. Trilinear interpolation makes coarse control grids useful for smooth distortions while also permitting dense voxelwise k-space maps. The field acts on nominal k, before shift and jitter. Jitter defaults to the plane perpendicular to the nominal readout direction (`--jitter-axes auto`), with one independent offset per readout line. Compact HDF5 files provide this direction explicitly; otherwise it is inferred from each readout’s endpoints. For Cartesian acquisitions the readout axis is preserved exactly. Use `--jitter-axes xy` (or another subset of target xyz) to override the plane, or `xyz` for a deliberately unrestricted perturbation. Text/full-array trajectories with a single sample per readout need an explicit direction or axis override when jitter is enabled. `jitter_std` is the standard deviation along each phase-encoding direction. The example uses a small 0.0001 cycles/voxel; the default remains zero. Atlas axes/components are output xyz; `--traj-axes` only permutes the trajectory.

A smooth scaling field, saved to HDF5:

```julia
using LFDown

values = zeros(5, 5, 5, 3)
for z in 1:5, y in 1:5, x in 1:5
    kx = (x - 1) / 4 - 0.5
    values[x, y, z, 1] = 0.02 * kx
end
write_acquisition("nonlinearity.h5"; atlas=KSpaceAtlas(values))
```

## Code and checks

- `validation.jl`: shared argument checks.
- `trajectory.jl`: trajectory definitions, generators, text loading and timing.
- `hdf5.jl`: structured acquisitions and nonlinearity file I/O.
- `perturbation.jl`: coordinate shifts, jitter and atlas interpolation.
- `acquisition.jl`: relaxation and receiver noise.
- `downsample.jl`: Fourier operators and the degradation pathway.
- `LFDown.jl`, `io.jl`, `cli.jl`: NIfTI processing, file naming and command line interface.

```sh
julia --project=. test/runtests.jl
```

The Julia tests compare forward/adjoint sampling with a direct Fourier transform, check odd/even Cartesian grids, intensity and noise normalization, density compensation and supplied weights, encoding perturbations, relaxation/noise ordering, HDF5 round trips, and NIfTI/CLI output.
