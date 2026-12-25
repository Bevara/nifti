# nifti
This filter draws NIfTI-1 and NIfTI-2 medical volumes (.nii, .nii.gz) as one picture: the middle axial, coronal and sagittal slices side by side, in radiological convention, or the only slice of a flat file. Of a series, the first volume is shown.

It gives a view of what a file holds. It is not a medical device, and not for
diagnosis.

## What is drawn

From left to right, on black, three slices through the middle of the volume:

| Slice | Left of the picture | Top of the picture |
|---|---|---|
| axial | the patient's right | anterior |
| coronal | the patient's right | superior |
| sagittal | anterior | superior |

This is the **radiological convention**: the patient faces the reader, and the
patient's right is on the left of the axial and coronal slices. Nothing is
written on the picture to recall it.

- **Orientation** comes from the sform, or from the qform when there is no sform.
  The slices follow the axes of the volume: those of an oblique acquisition are
  brought to the closest axes of the patient, and not cut again through it. When
  a file has neither, the first axis goes to the patient's left, the second to
  the front, the third to the top, as in ANALYZE 7.5, FSL and nibabel.
- **Proportions** come from `pixdim`. The finest spacing gives one pixel per voxel,
  or a whole number of them for a small volume, up to a picture of 1024 pixels.
  Voxels are interpolated linearly, and averaged when a large volume is reduced
  (4096 pixels for the longest side).
- **Window**: `cal_min` to `cal_max` when they are set and meet the values of the
  file. Otherwise from the 1st to the 99th percentile of the first volume, or from
  its lowest to its highest value when the two are the same. NaN is black.
- **A flat file**, one voxel thick, is shown alone at its own size, along the same
  directions. The first row of a 2D file is therefore at the bottom, as in the
  usual NIfTI viewers, unless its orientation says otherwise.

## What is read

| | Read | Not read |
|---|---|---|
| Files | NIfTI-1 and NIfTI-2 in a single file, plain or compressed by gzip, both byte orders, header extensions skipped | pairs of .hdr and .img, ANALYZE 7.5 |
| Voxels | integers of 8 to 64 bits, signed or not, 32 and 64-bit floating point, RGB24, RGBA32 (the alpha is dropped) | complex numbers, 128-bit floating point, 1 bit |
| Values | `scl_slope` and `scl_inter` | |
| Dimensions | 2D and 3D, and the first volume of a series | files with a single voxel per volume (CIFTI) |

A file is taken from its extension, `nii` or `nii.gz`, or from its first bytes. A
`.gz` file that holds something else is left alone, and servers may send a
`.nii.gz` as `application/gzip`. A compressed file can hold a volume of up to 1 GB.

## Checks

The pictures were compared with those computed by numpy from the voxels, the
orientation and the scaling that nibabel 5.5 reads, for 28 files of all the
kinds above and for 1600 random ones written with nibabel's headers, up to 40
degrees oblique. No pixel is further from the exact value than the rounding to
8 bits (0.5); exact halves may round either way.

## Requirements

[CMake](https://cmake.org/) is used as a build system. To install it, follow
[Debian build instructions](developing_in_debian.md).

[Emscripten SDK](https://emscripten.org/) is required for building
WebAssembly artifacts. To install it, follow the
[Download and Install](https://emscripten.org/docs/getting_started/downloads.html)
guide:

```bash
cd $OPT

# Get the emsdk repo.
git clone https://github.com/emscripten-core/emsdk.git

# Enter that directory.
cd emsdk

# Download and install the latest SDK tools.
./emsdk install latest

# Make the "latest" SDK "active" for the current user. (writes ~/.emscripten file)
./emsdk activate latest
```

## Building the accessor

```bash
# Setup EMSDK and other environment variables. In practice EMSDK is set to be
# $OPT/emsdk.
source $OPT/emsdk/emsdk_env.sh

# Assuming you are in the root level of the cloned repo :
emcmake cmake .
emmake make
```

Once built, you can use and distribute nifti_1.wasm with your universal tags.

## Documentation

For more details, please visit our documentation at https://bevara.com/documentation/develop/.
