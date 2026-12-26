# nifti
This filter draws medical and microscopy volumes as one picture, from NIfTI-1 and NIfTI-2 (.nii, .nii.gz), NRRD, MetaImage (.mha) and MRC (.mrc, .map, .ccp4): the middle axial, coronal and sagittal slices side by side, in radiological convention, or the only slice of a flat file. Of a series, the first volume is shown.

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

### NRRD, MetaImage and MRC

| | Read | Not read |
|---|---|---|
| NRRD | header and voxels in one file; raw, gzip, text and hexadecimal; the spaces RAS, LAS and LPS | .nhdr, whose voxels are in another file; bzip2; blocks |
| MetaImage | .mha, compressed or not, or in text | .mhd, whose voxels are in another file |
| MRC | modes 0, 1, 2, 6, 12, 16 and 101, both byte orders, extended headers, any order of the axes; .mrc, .map, .ccp4, .rec, compressed by gzip or not | transforms (modes 3 and 4), bzip2; angles other than 90 degrees are drawn as if they were |

- **Components**: three or four on 8 bits are colours; of others, the first is shown.
- **Without a space**, an NRRD is drawn as a picture is: from the left, downwards.
- **MRC** is not made for patients: the three sections are x to the right and y
  upwards, x and z, then y to the right and z upwards. Of a stack of pictures, the
  first is shown. 8 bits are signed, unless IMOD or the range of an old file says not.

## Checks

The pictures were compared with those computed by numpy from the voxels, the
orientation and the scaling that nibabel 5.5 reads, for 28 files of all the
kinds above and for 1600 random ones written with nibabel's headers, up to 40
degrees oblique. No pixel is further from the exact value than the rounding to
8 bits (0.5); exact halves may round either way.

NRRD, MetaImage and MRC: 2,100 random volumes, written by pynrrd, SimpleITK and
mrcfile, were compared with the NIfTI that nibabel writes of the same volume. In
2,099 no pixel differs by more than one level; in the last one, up to 27 levels in
two of the three sections, because NIfTI rounds the axes to 32 bits: with the same
axes the pictures are identical. Files of EMDB and of the tests of pynrrd and
mrcfile were drawn too. 52,000 damaged files were read under AddressSanitizer
without a fault.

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
