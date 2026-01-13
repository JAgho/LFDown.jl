LFDown.jl
=======

Quick package to downsample MR data to simulate low-field type conditions according to an extensible Fourier scheme.


Inputs:     3D or 4D NIfTI to downsample (--input) OR a set of NIfTI files matching a pattern (--glob)
            3D or 4D NIfTI to use as a target FOV (--target)
            Trajectory files (--traj_file) unimplemented, will take a 4D array of trajectory positions

Args:       Trajectory axes (--traj_axes) specifying which dimensions of trajectory relate to which dimensions of the NIfTI
            OR
            Trajectory specification (--traj_spec) specifying a scheme for a trajectory, e.g. radial lines, poisson undersampling etc
            both presently unimplemented

Outputs:    SINGLE output filename (only valid for single --input; not allowed with --glob)
            OR
            Output directory (--outdir) (recommended when using --glob). Defaults to each input's directory 
            EXTENSIBLE WITH
            Suffix (--suffix) appended to the end of each converted file
        

```
usage: downsample_nifti.jl [--input INPUT] [--glob GLOB]
                        --target TARGET [--traj_file TRAJ_FILE]
                        [--traj_spec TRAJ_SPEC]
                        [--traj_axes TRAJ_AXES] [--output OUTPUT]
                        [--outdir OUTDIR] [--suffix SUFFIX]
```