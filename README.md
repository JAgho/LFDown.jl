# LFDown.jl

**LFDown.jl** is a Julia package for downsampling MR data to simulate
low-field MRI acquisition conditions using an extensible Fourier-based sampling scheme.

The package operates directly on 3D or 4D NIfTI volumes, matching the physical
field-of-view (FOV) of a target image before applying trajectory-based undersampling.

---

## Features

- Works with single NIfTI files or batches via glob patterns
- Matches physical FOV (not just array size) to a target NIfTI
- Supports 3D and 4D data

---

## Inputs

### Required
- **Input NIfTI**  
  - Single file: `--input`
  - Multiple files: `--glob`

- **Target NIfTI**  
  - `--target`  
  Defines the reference FOV and orientation.

### Trajectory (currently unimplemented)
- **Trajectory file**  
  - `--traj_file`  
  Intended to accept a 4D array of k-space trajectory positions.

**OR**

- **Trajectory specification string**  
  - `--traj_spec`  
  Describes a parametric trajectory (e.g. radial lines, Poisson undersampling).

---

## Arguments

- **Trajectory axes**  
  - `--traj_axes`  
  Specifies which trajectory dimensions correspond to NIfTI axes  
  (e.g. `xyz`, `xzy`, `yxz`).

> ⚠️ Both trajectory file loading and trajectory specification parsing are
> placeholders and not yet implemented.

---

## Outputs

You must choose **one** of the following:

### Single-file output
- `--output`  
  Valid **only** when using `--input` (not allowed with `--glob`).

### Batch output
- `--outdir`  
  Output directory for converted files.  
  Defaults to each input file’s directory when not specified.

### Optional
- `--suffix`  
  Appended to the filename stem of each output file.

---

## Command-line Usage

```text
usage: downsample_nifti.jl [--input INPUT] [--glob GLOB]
                           --target TARGET
                           [--traj_file TRAJ_FILE]
                           [--traj_spec TRAJ_SPEC]
                           [--traj_axes TRAJ_AXES]
                           [--output OUTPUT]
                           [--outdir OUTDIR]
                           [--suffix SUFFIX]
