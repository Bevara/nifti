/*
 *  Reader of NIfTI-1 and NIfTI-2 volumes, drawn as one RGB picture: the three
 *  middle slices side by side, or the only slice of a flat file.
 *
 *  Written from the NIfTI-1.1 and NIfTI-2 headers of the NIfTI Data Format
 *  Working Group. No GPAC nor emscripten dependency, zlib only, so that it can
 *  be compiled natively and checked against another reader.
 */

#ifndef _NIFTI_DRAW_H_
#define _NIFTI_DRAW_H_

#include <stddef.h>

typedef struct NiftiImage NiftiImage;

#define NIFTI_OK              0
#define NIFTI_ERR_MEMORY     -1
#define NIFTI_ERR_BITSTREAM  -2   /* truncated or damaged */
#define NIFTI_ERR_NOT_NIFTI  -3   /* not the format: ANALYZE 7.5 is one of these */
#define NIFTI_ERR_DETACHED   -4   /* a header whose voxels are in a .img file */
#define NIFTI_ERR_DATATYPE   -5   /* complex, 128-bit floating point, 1 bit */
#define NIFTI_ERR_EMPTY      -6   /* a single voxel per volume: nothing to draw */
#define NIFTI_ERR_ENCODING   -7   /* voxels compressed in a way that is not read: bzip2 */

/* Tells from the first bytes of a file, compressed or not, if it is NIfTI:
 * 1 if so, 0 if not, -1 if they are too few to say. */
int nifti_probe(const unsigned char *data, size_t size);

/* Reads the header and finds the voxels of the first volume. The file may be
 * compressed by gzip, which is seen from its first bytes. data must stay valid
 * until nifti_close(). On success *img is set, and so is the size of the
 * picture nifti_draw() makes. */
int nifti_open(const unsigned char *data, size_t size, NiftiImage **img,
               unsigned int *width, unsigned int *height);

/* Draws into rgb, width * height * 3 bytes, top row first. */
int nifti_draw(NiftiImage *img, unsigned char *rgb);

void nifti_close(NiftiImage *img);

#endif
