/*
 *  Volumes that are not NIfTI: NRRD, MetaImage (.mha) and MRC. Their readers
 *  give what nifti_draw.c draws.
 */

#ifndef _VOLUME_H_
#define _VOLUME_H_

#include <stddef.h>

typedef enum { KIND_UINT, KIND_INT, KIND_FLOAT, KIND_RGB } VoxelKind;

typedef struct
{
	const unsigned char *voxels; /* one after the other, the first axis the fastest */
	unsigned char *owned;        /* the same when they are not those of the file; to be freed */
	int big;                     /* big endian */
	VoxelKind kind;
	unsigned int bytes;          /* per voxel */
	size_t n[3];
	double slope, inter;
	double low, high;            /* a window, when high > low */
	double m[3][3];              /* a column per axis: towards the right, the front and the top */
	double spacing[3];
	int forward;                 /* the third slice also runs from the low end */
} Volume;

/* 1 if the file is one of these, 0 if not, -1 if its extension is to tell. */
int volume_probe(const unsigned char *data, size_t size);

/* The errors are those of nifti_draw.h. */
int volume_open(const unsigned char *data, size_t size, Volume *v);

/* Inflates a gzip or zlib stream, up to "most" bytes; NULL if it is damaged or
 * larger than what memory allows. */
unsigned char *volume_inflate(const unsigned char *data, size_t size, size_t most, size_t *got);

#endif
