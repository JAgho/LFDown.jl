# LFDown.jl

Simulate a lower-resolution MR acquisition from a 3D or 4D NIfTI image using Fourier sampling, encoding errors, T2 decay and receiver noise.

## Example: degrade an image to match a target acquisition

Suppose you have a high-resolution image, `high_field.nii.gz`, and a lower-resolution reference, `target.nii.gz`. You want a degraded image on the reference's voxel grid, with T2 blurring and additional noise.

The input supplies the signal. The target supplies the output dimensions, voxel sizes and spatial header geometry. Both images must already be aligned, with corresponding voxel axes. LFDown centre-crops or pads the input to match the target's physical field of view; it does not register images. The target resolution must be no finer than the FOV-matched input.

Install the dependencies once, from the repository directory:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Then run:

```sh
julia --project=. src/cli.jl \
    --input high_field.nii.gz \
    --target target.nii.gz \
    --t2 100 \
    --echo-spacing 5 \
    --echo-train-length 32 \
    --noise-std 0.02 \
    --seed 42 \
    --output degraded.nii.gz
```

This samples a Cartesian k-space grid at the target resolution, applies additional T2 decay over each echo train, adds complex receiver noise, and reconstructs a Float32 magnitude image. T2 and echo spacing are in milliseconds. Noise strength is in absolute signal units: `0.02` is an example to adjust to your input's intensity scale, not a target SNR.

The first echo has zero additional decay time by default. Shift, jitter and nonlinearity are disabled unless requested. For a 4D input, each volume is processed separately and the output retains the volume count.

### Use a measured trajectory and nonlinearity field

Keep the same input and target, and supply an acquisition file and an optional atlas:

```sh
julia --project=. src/cli.jl \
    --input high_field.nii.gz \
    --target target.nii.gz \
    --traj-file acquisition.h5 \
    --k-atlas nonlinearity.h5 \
    --jitter-std 0.00005 \
    --t2 100 \
    --noise-std 0.02 \
    --seed 42 \
    --output degraded.nii.gz
```

The acquisition file defines the sampling coordinates. If it includes sample times, those take precedence over the CLI echo-timing settings. Jitter defaults to the phase-encoding plane and stays constant along each readout. The [file formats](#supplementary-file-formats) below describe how to supply trajectories and atlases.

### Local diffantom example

On the development workstation, this uses the target created during validation and generates Cartesian sampling. The target file is a local validation artifact, not bundled with the repository.

```sh
julia --project=. -t 4 src/cli.jl \
    --input /cubric/data/c1869192/diffantom/diffusion/vol0000.nii.gz \
    --target /tmp/lfdown-validation/target.nii.gz \
    --traj-spec cartesian \
    --traj-axes zxy \
    --jitter-std 0.00005 \
    --t2 100 \
    --noise-std 25 \
    --seed 42 \
    --output /tmp/lfdown-validation/diffantom_cartesian.nii.gz
```

Here `zxy` makes z the readout axis, so the default jitter acts in x and y. The validation target defines a 74 × 66 × 60 output grid.

## CLI reference

Run commands from the repository directory. To display the available flags:

```sh
julia --project=. src/cli.jl --help
```

### Input and output

| Argument | Default | Meaning |
| --- | --- | --- |
| `--input FILE` | None | One 3D/4D NIfTI input. Specify exactly one of `--input` or `--glob`. |
| `--glob PATTERN` | None | Input file pattern. Quote it so the shell does not expand it. Matches are processed in sorted order. |
| `--target FILE` | Required | NIfTI defining the output grid and spatial header geometry. Its image intensities are unused. |
| `--output FILE` | Derived filename | Explicit output path, allowed only when one input is selected. |
| `--outdir DIR` | Each input's directory | Destination for derived filenames. Useful with `--glob`. |
| `--suffix TEXT` | `_downsampled` | Suffix inserted before `.nii` or `.nii.gz` when deriving output names. |
| `--complex-output` | Off | Write ComplexF32 output instead of Float32 magnitude. |

For several images:

```sh
julia --project=. src/cli.jl \
    --glob 'data/*.nii.gz' --target target.nii.gz \
    --outdir results --suffix _degraded
```

`--output` takes precedence over derived naming. Outputs cannot overwrite an input, the target, or a selected supplementary file.

### Trajectory and sampling

| Argument | Default | Meaning |
| --- | --- | --- |
| `--strategy NAME` | `trajectory` | `trajectory`, `cartesian_nyquist`, or `dummy`; see below. |
| `--traj-file FILE` | None | LFDown HDF5 acquisition or numeric text trajectory. Mutually exclusive with `--traj-spec`. |
| `--traj-spec SPEC` | `cartesian` | Generate `cartesian` or `radial:SPOKES[:SAMPLES]` sampling. |
| `--traj-axes AXES` | `xyz` | Labels the three trajectory components, and the scan axes of generated trajectories, as a permutation of xyz. |
| `--readout-length N` | Trajectory-dependent | Samples per echo/readout when generating times or grouping jitter offsets. Defaults to the Cartesian readout size, radial spoke size, or first trajectory-axis size for text files. HDF5 dimensions cannot be overridden. |

With `trajectory`, no file or specification means a generated Cartesian acquisition. For example, `radial:512:128` generates 512 spherical spokes with 128 samples each. Omitting the sample count uses the largest target dimension.

`cartesian_nyquist` selects the Cartesian pathway explicitly. Custom trajectories and axis permutations require `trajectory`. `dummy` prints the FOV-matched dimensions and writes nothing.

For a generated Cartesian acquisition, the first axis in `--traj-axes` is the readout axis. For a supplied file, the flag relabels coordinate components without reordering acquisition samples. The older spellings `--traj_file`, `--traj_spec` and `--traj_axes` are also accepted.

### Relaxation and echo timing

| Argument | Default | Meaning |
| --- | --- | --- |
| `--t2 MS` | `100` | T2 decay constant. Must be positive; `Inf` disables relaxation. |
| `--echo-spacing MS` | `5` | Time between consecutive echoes when the trajectory has no explicit times. Must be finite and nonnegative. |
| `--echo-train-length N` | `32` | Echoes per train before generated decay times reset. Must be positive. |
| `--first-echo-time MS` | `0` | Additional decay time at the first echo of each train. Must be finite and nonnegative. |

Explicit trajectory times override the three generated-timing settings. Otherwise, each readout is one echo: with the defaults, decay times are 0, 5, 10, …, 155 ms, then repeat for the next train. Cartesian readouts follow the first trajectory axis; radial readouts follow each spoke.

These are synthetic timing defaults. Use acquisition metadata to model a particular protocol. For Fourier downsampling without additional relaxation, pass `--t2 Inf`.

### Encoding errors

All shifts and jitter amplitudes are in **cycles per output voxel**.

| Argument | Default | Meaning |
| --- | --- | --- |
| `--k-shift DX DY DZ` | `0 0 0` | Fixed shift added to all sampled coordinates in output xyz order. |
| `--jitter-std SIGMA` | `0` | Gaussian jitter standard deviation along each permitted direction. One offset is drawn per readout and held constant along that line. Must be finite and nonnegative. |
| `--jitter-axes AXES` | `auto` | With `auto`, restrict jitter to the plane perpendicular to the readout. Alternatively, give a subset of output xyz, such as `xy`, `xz`, or `xyz`. |
| `--k-atlas FILE` | None | LFDown HDF5 nonlinearity field or a 4D NIfTI vector field. |
| `--k-atlas-mode MODE` | File mode; `displacement` for NIfTI | Override atlas interpretation with `displacement` or `absolute`. |

The atlas transforms nominal k-space coordinates first. The fixed shift and jitter are added afterwards. Reconstruction uses the nominal coordinates to model uncorrected encoding errors.

Compact HDF5 trajectories provide a readout direction. Otherwise, automatic jitter infers it from each readout's endpoints. A single-sample readout needs an explicit direction or `--jitter-axes` override when jitter is enabled. `--traj-axes` affects trajectory components; atlas components and explicit jitter axes always refer to output xyz.

### Receiver noise and repeatability

| Argument | Default | Meaning |
| --- | --- | --- |
| `--noise-std SIGMA` | `0` | Standard deviation of each real/imaginary noise quadrature, added after relaxation. Must be finite and nonnegative. |
| `--seed INTEGER` | Unseeded | Seed for repeatable jitter and noise with the same input order and software environment. |

An acquisition file may supply a per-sample `noise_scale`, giving quadrature standard deviation `SIGMA * noise_scale[j]`. Noise levels are absolute signal units; LFDown does not estimate an SNR automatically. For a full unweighted Cartesian acquisition, `SIGMA` is also the per-quadrature image noise standard deviation.

Encoding errors are shared across volumes of a 4D input. Receiver noise is independently drawn for each volume.

### Backprojection and density compensation

| Argument | Default | Meaning |
| --- | --- | --- |
| `--density-compensation MODE` | `auto` | `auto`: use supplied weights, otherwise estimate them. `none`: use supplied weights, otherwise ones. `estimate`: estimate weights even if the file supplies them. |
| `--density-iterations N` | `10` | Positive iteration count for estimated nonuniform density compensation. |

Cartesian density compensation uses inverse sample multiplicity. Nonuniform estimation uses NFFTTools' [Pipe–Menon method](https://pubmed.ncbi.nlm.nih.gov/10025627/) on the NUFFT interpolation kernel. Estimated weights are normalized to mean one. The generated spherical radial trajectory supplies approximate radius-squared weights.

Backprojection is a weighted adjoint, not an iterative image inverse. Nonuniform acquisitions retain their sampling point-spread function and may have biased intensities. A uniform k-shift can mainly affect phase; `--complex-output` is useful when inspecting it.

## Supplementary file formats

### Coordinate and time conventions

Trajectory and atlas coordinates are cycles per **output voxel**, relative to k=0. A Cartesian frequency bin is `integer / output_size` along each axis. Convert cycles/mm by multiplying by the corresponding output voxel size in mm.

Sample times are additional decay times in milliseconds. They must be finite and nonnegative, and can reset between shots. Weights and noise scales must also be finite and nonnegative; weights must have a positive sum.

### Text trajectories

Each row is one sample in acquisition order, with three required coordinate columns and up to three optional columns:

```text
# kx ky kz [time_ms [weight [noise_scale]]]
-0.25, 0.00, 0.00, 0, 1, 1
 0.00, 0.00, 0.00, 5, 1, 2
 0.25, 0.00, 0.00, 10, 1, 1
```

Comma or whitespace delimiters, blank lines and `#` comments are supported. Column headings are not. Optional columns must appear in the order shown. Without sample times, the CLI generates them using `--readout-length` and the echo-timing settings.

### HDF5 trajectories

An LFDown HDF5 file has root attribute `lfdown_version = 1`. Its `trajectory` group has attribute `units = "cycles_per_voxel"`.

Choose one coordinate representation:

| Dataset | HDF5 / Python shape | Julia shape | Purpose |
| --- | --- | --- | --- |
| `trajectory/kspace` | `(shot, phase, readout, 3)` | `(3, readout, phase, shot)` | Full sample coordinates. |
| `trajectory/phase_encode` | `(shot, phase, 3)` | `(3, phase, shot)` | Compact per-line offsets. Use instead of `kspace`. |
| `trajectory/readout` | `(readout,)` | `(readout,)` | Readout offsets for the compact representation. |
| `trajectory/readout_length` | Scalar | Scalar | Alternative to `readout`: generate centred Cartesian offsets. |
| `trajectory/readout_direction` | `(3,)` | `(3,)` | Direction vector required by the compact representation. |

HDF5 arrays reverse dimension order when read in Julia; the coordinate component is contiguous in Julia. Samples flatten with readout varying fastest, then phase, then shot. Here `phase` means successive echo/readout lines within a shot, so it can describe nonuniform phase encodes.

Compact coordinates expand as:

```text
k[:, sample, phase, shot] = phase_encode[:, phase, shot]
                         + readout[sample] * readout_direction
```

A scalar `readout_length = n` generates offsets `(j - floor(n/2))/n` for `j = 0, …, n-1`. Supply an explicit vector for other extents, oversampling or polarity. A stored readout length must agree with the coordinate dimensions.

Optional timing and sample fields:

| Dataset | HDF5 / Python shape | Julia shape |
| --- | --- | --- |
| `trajectory/times_ms` | `(shot, phase, readout)` | `(readout, phase, shot)` |
| `trajectory/echo_times_ms` | `(shot, phase)` | `(phase, shot)` |
| `trajectory/readout_times_ms` | `(readout,)` | `(readout,)` |
| `trajectory/weights`, `trajectory/noise_scale` | Scalar, `(shot, phase)`, or `(shot, phase, readout)` | Scalar, `(phase, shot)`, or `(readout, phase, shot)` |

Use either full `times_ms`, or `echo_times_ms` with optional signed `readout_times_ms` offsets. The two timing forms cannot be combined, and their resulting decay times must be nonnegative. `times_ms` and `echo_times_ms` also accept scalar, per-line or full sample arrays. With neither timing form, CLI timing settings apply.

Omitted noise scales are one. Omitted weights follow `--density-compensation`; store explicit ones or select `none` for unit weights. If `metadata/matrix_size` is present, it must match the target dimensions after applying `--traj-axes`.

### Nonlinearity atlases

For NIfTI input, use an array of shape `(nx, ny, nz, 3)`. Its spatial affine is ignored because this is a k-space vector field. Components are output xyz.

For HDF5 input, use the same root version attribute as an acquisition file, with:

| Field | Meaning |
| --- | --- |
| `nonlinearity` attribute `units` | Required: `"cycles_per_voxel"`. |
| `nonlinearity` attribute `mode` | `displacement` or `absolute`; defaults to `displacement`. |
| `nonlinearity/values` | HDF5 shape `(kz, ky, kx, 3)`; Julia shape `(3, kx, ky, kz)`. |
| `nonlinearity/lower` | Optional three-element lower coordinate bound; default `(-0.5, -0.5, -0.5)`. |
| `nonlinearity/upper` | Optional three-element upper coordinate bound; default `(0.5, 0.5, 0.5)`. |

Each grid axis spans its bounds, including both endpoints, and must contain at least two points. NIfTI atlases always use the default bounds. Coordinates outside the domain are rejected.

Values specify an offset in `displacement` mode or the transformed coordinate in `absolute` mode. Trilinear interpolation supports coarse control grids and dense maps. One HDF5 file can contain both a trajectory and an atlas; select both explicitly with `--traj-file acquisition.h5 --k-atlas acquisition.h5`.

### Write supplementary files in Julia

A compact Cartesian acquisition with z readout, eight x phase encodes and four y phase encodes:

```julia
using LFDown

phase_encode = zeros(3, 8, 4)  # coordinate, phase, shot
phase_encode[1, :, :] .= collect(-4:3) ./ 8
phase_encode[2, :, :] .= reshape(collect(-2:1) ./ 4, 1, 4)
echo_times = repeat(reshape(collect(0:7) .* 5.0, 8, 1), 1, 4)

write_acquisition("acquisition.h5";
    phase_encode=phase_encode,
    readout_length=32,
    readout_direction=[0.0, 0.0, 1.0],
    echo_times_ms=echo_times)
```

A coarse atlas that scales kx by 1.02:

```julia
using LFDown

values = zeros(5, 5, 5, 3)

for z in 1:5, y in 1:5, x in 1:5
    kx = (x - 1) / 4 - 0.5
    values[x, y, z, 1] = 0.02 * kx
end

write_acquisition("nonlinearity.h5"; atlas=KSpaceAtlas(values))
```

`write_acquisition` also accepts full coordinates, sample fields and metadata. It validates trajectories before installing the output and refuses to overwrite an existing file.

## Acquisition model and limits

The degradation pathway runs these steps in order:

1. Load or generate the nominal sampling coordinates in acquisition order.
2. Apply the k-space atlas, fixed shift and phase-encoding jitter to obtain actual coordinates.
3. Fourier-sample the high-resolution image at those actual coordinates.
4. Multiply samples by `exp(-time_ms / T2_ms)`.
5. Add complex Gaussian receiver noise.
6. Backproject at nominal coordinates, with the selected weights, and optionally take magnitude.

### Fourier sampling and normalization

Grid-aligned sampling uses FFTW; other coordinates use NFFT.jl. Input and output coordinates are related through the matched physical FOV. Samples outside the input Nyquist range are rejected; frequencies outside the output Nyquist range alias onto the output grid.

The acquisition scale is `sqrt(Nout)/Nin`; the backprojection scale is `sqrt(Nout)/sum(weights)`, where N is the spatial voxel count. Full Cartesian sampling preserves constant image intensity across resolution changes, with no volume-count scale factor for 4D data.

### Relaxation and noise

Relaxation attenuates signal, not thermal receiver noise. It changes local SNR across k-space. A supplied `noise_scale` models heteroscedastic receiver samples, while sampling density and reconstruction weights shape the reconstructed noise covariance. T2 decay alone does not make the absolute variance of additive receiver noise depend on echo time.

### Scope

The scalar T2 models additional monoexponential decay. It does not perform a tissue-specific contrast conversion. Stimulated echoes, RF/B1 imperfections, coil sensitivities and pre-existing high-field image noise are not separately modelled. Registration, motion correction and relaxation correction are outside this pathway.

## Code layout and checks

| File | Responsibility |
| --- | --- |
| `src/validation.jl` | Shared argument checks. |
| `src/trajectory.jl` | Trajectory definitions, generators, text loading and timing. |
| `src/hdf5.jl` | Acquisition and nonlinearity file I/O. |
| `src/perturbation.jl` | Coordinate shifts, jitter and atlas interpolation. |
| `src/acquisition.jl` | Relaxation and receiver noise. |
| `src/downsample.jl` | Fourier operators and the degradation pathway. |
| `src/LFDown.jl`, `src/io.jl`, `src/cli.jl` | NIfTI processing, file naming and CLI. |

Run the checks with:

```sh
julia --project=. test/runtests.jl
```

The tests cover direct-Fourier comparisons, odd/even Cartesian grids, intensity and noise normalization, density compensation, encoding perturbations, relaxation/noise ordering, HDF5 round trips and NIfTI/CLI output.
