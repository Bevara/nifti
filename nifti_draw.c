/*
 *  NIfTI-1 and NIfTI-2 volumes drawn as one RGB picture - see nifti_draw.h.
 *
 *  The header is not trusted: nothing is allocated nor looped over on its word
 *  before the voxels it announces are known to be in the file.
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "nifti_draw.h"
#include "volume.h"

#define NIFTI1_HEADER 348
#define NIFTI2_HEADER 540

/* The voxels of a compressed file are inflated in memory: 1 GB at most. */
#define MAX_INFLATED ((uint64_t)1 << 30)
/* Deflate cannot do better than 1032 to 1. */
#define MAX_DEFLATE_RATIO 1032

/* Black pixels between two slices. */
#define GAP 8
/* A small volume is enlarged up to this side; the longest side is never more
 * than MAX_SIDE, nor than BASE_SIDE when the volume has fewer voxels. */
#define BASE_SIDE 1024
#define MAX_SIDE 4096

/* One slice in the picture. Columns and rows run along two axes of the
 * patient, both from their high end. */
typedef struct
{
	int col, row, through;      /* 0: left to right, 1: posterior to anterior, 2: inferior to superior */
	unsigned int x, y, w, h;
	int forward;                /* its columns run from the low end instead */
} View;

struct NiftiImage
{
	const unsigned char *voxels;
	unsigned char *owned;       /* voxels inflated by us */
	unsigned char *file;        /* or the whole file */
	int swap;                   /* the byte order is not the one of this machine */
	VoxelKind kind;
	unsigned int bytes;         /* per voxel */
	size_t n[3];                /* voxels along each axis of the file */
	size_t step[3];             /* bytes between two voxels along each axis of the file */
	double slope, inter;
	double cal_min, cal_max;
	double spacing[3];          /* along each axis of the file */
	int axis[3];                /* the axis of the file along each axis of the patient */
	int flip[3];                /* and whether it runs the other way */
	unsigned int width, height;
	int nb_views;
	View views[3];
	double low, high;           /* the window */
};

typedef struct
{
	int version;
	int big;                    /* big endian file */
	int64_t dim[8];
	double pixdim[8];
	int datatype;
	uint64_t offset;
	double slope, inter, cal_min, cal_max;
	int qform, sform;
	double quatern[3];
	double srow[3][3];
} Header;

/* ------------------------------------------------------------------------- */
/* Header                                                                    */
/* ------------------------------------------------------------------------- */

static uint64_t get_uint(const unsigned char *p, int bytes, int big)
{
	uint64_t v = 0;
	int i;
	for (i = 0; i < bytes; i++)
		v = (v << 8) | p[big ? i : bytes - 1 - i];
	return v;
}

static int get_i16(const unsigned char *p, int big)
{
	return (int16_t)get_uint(p, 2, big);
}

static int get_i32(const unsigned char *p, int big)
{
	return (int32_t)get_uint(p, 4, big);
}

static double get_f32(const unsigned char *p, int big)
{
	uint32_t v = (uint32_t)get_uint(p, 4, big);
	float f;
	memcpy(&f, &v, 4);
	return f;
}

static double get_f64(const unsigned char *p, int big)
{
	uint64_t v = get_uint(p, 8, big);
	double f;
	memcpy(&f, &v, 8);
	return f;
}

static int parse_header(const unsigned char *p, size_t size, Header *h)
{
	double offset;
	int i, j;

	memset(h, 0, sizeof(*h));
	if (size < 4)
		return NIFTI_ERR_NOT_NIFTI;
	/* The first field is the size of the header: it tells the version and the
	 * byte order. */
	for (h->big = 0; h->big < 2; h->big++)
	{
		uint64_t first = get_uint(p, 4, h->big);
		if (first == NIFTI1_HEADER)
			h->version = 1;
		else if (first == NIFTI2_HEADER)
			h->version = 2;
		if (h->version)
			break;
	}
	if (!h->version)
		return NIFTI_ERR_NOT_NIFTI;

	if (h->version == 1)
	{
		if (size < NIFTI1_HEADER)
			return NIFTI_ERR_BITSTREAM;
		if (!memcmp(p + 344, "ni1", 4))
			return NIFTI_ERR_DETACHED;
		if (memcmp(p + 344, "n+1", 4))
			return NIFTI_ERR_NOT_NIFTI;
		for (i = 0; i < 8; i++)
		{
			h->dim[i] = get_i16(p + 40 + 2 * i, h->big);
			h->pixdim[i] = get_f32(p + 76 + 4 * i, h->big);
		}
		h->datatype = get_i16(p + 70, h->big);
		offset = get_f32(p + 108, h->big);
		h->slope = get_f32(p + 112, h->big);
		h->inter = get_f32(p + 116, h->big);
		h->cal_max = get_f32(p + 124, h->big);
		h->cal_min = get_f32(p + 128, h->big);
		h->qform = get_i16(p + 252, h->big);
		h->sform = get_i16(p + 254, h->big);
		for (i = 0; i < 3; i++)
		{
			h->quatern[i] = get_f32(p + 256 + 4 * i, h->big);
			for (j = 0; j < 3; j++)
				h->srow[i][j] = get_f32(p + 280 + 16 * i + 4 * j, h->big);
		}
		if (!(offset < 1e15))
			return NIFTI_ERR_BITSTREAM;
	}
	else
	{
		if (size < NIFTI2_HEADER)
			return NIFTI_ERR_BITSTREAM;
		if (!memcmp(p + 4, "ni2", 4))
			return NIFTI_ERR_DETACHED;
		if (memcmp(p + 4, "n+2", 4))
			return NIFTI_ERR_NOT_NIFTI;
		/* As in PNG, these four show a transfer that changed the ends of lines. */
		if (memcmp(p + 8, "\r\n\032\n", 4))
			return NIFTI_ERR_BITSTREAM;
		for (i = 0; i < 8; i++)
		{
			h->dim[i] = (int64_t)get_uint(p + 16 + 8 * i, 8, h->big);
			h->pixdim[i] = get_f64(p + 104 + 8 * i, h->big);
		}
		h->datatype = get_i16(p + 12, h->big);
		offset = (double)(int64_t)get_uint(p + 168, 8, h->big);
		h->slope = get_f64(p + 176, h->big);
		h->inter = get_f64(p + 184, h->big);
		h->cal_max = get_f64(p + 192, h->big);
		h->cal_min = get_f64(p + 200, h->big);
		h->qform = get_i32(p + 344, h->big);
		h->sform = get_i32(p + 348, h->big);
		for (i = 0; i < 3; i++)
		{
			h->quatern[i] = get_f64(p + 352 + 8 * i, h->big);
			for (j = 0; j < 3; j++)
				h->srow[i][j] = get_f64(p + 400 + 32 * i + 8 * j, h->big);
		}
		if (!(offset < 1e15))
			return NIFTI_ERR_BITSTREAM;
	}

	/* Some writers leave the offset at 0: the voxels then follow the header and
	 * the four bytes that announce its extensions. */
	if (offset < (h->version == 1 ? NIFTI1_HEADER : NIFTI2_HEADER))
		h->offset = (h->version == 1 ? NIFTI1_HEADER : NIFTI2_HEADER) + 4;
	else
		h->offset = (uint64_t)offset;

	if (h->dim[0] < 1 || h->dim[0] > 7)
		return NIFTI_ERR_BITSTREAM;
	for (i = 1; i <= 3; i++)
	{
		if (i > h->dim[0] || !h->dim[i])
			h->dim[i] = 1;
		if (h->dim[i] < 0 || h->dim[i] > INT32_MAX)
			return NIFTI_ERR_BITSTREAM;
	}
	if (h->dim[1] == 1 && h->dim[2] == 1 && h->dim[3] == 1)
		return NIFTI_ERR_EMPTY;
	return NIFTI_OK;
}

static int parse_datatype(int datatype, VoxelKind *kind, unsigned int *bytes)
{
	switch (datatype)
	{
	case 2:    *kind = KIND_UINT;  *bytes = 1; return 1;
	case 4:    *kind = KIND_INT;   *bytes = 2; return 1;
	case 8:    *kind = KIND_INT;   *bytes = 4; return 1;
	case 16:   *kind = KIND_FLOAT; *bytes = 4; return 1;
	case 64:   *kind = KIND_FLOAT; *bytes = 8; return 1;
	case 128:  *kind = KIND_RGB;   *bytes = 3; return 1;
	case 256:  *kind = KIND_INT;   *bytes = 1; return 1;
	case 512:  *kind = KIND_UINT;  *bytes = 2; return 1;
	case 768:  *kind = KIND_UINT;  *bytes = 4; return 1;
	case 1024: *kind = KIND_INT;   *bytes = 8; return 1;
	case 1280: *kind = KIND_UINT;  *bytes = 8; return 1;
	case 2304: *kind = KIND_RGB;   *bytes = 4; return 1;
	default:   return 0; /* 1: 1 bit, 32, 1792, 2048: complex, 1536: 128-bit float */
	}
}

/* ------------------------------------------------------------------------- */
/* Orientation                                                               */
/* ------------------------------------------------------------------------- */

/* m holds one column per axis of the file, in patient coordinates (right,
 * anterior, superior). Each axis of the patient gets the axis of the file
 * closest to it. Returns 0 if the matrix means nothing. */
static int orient(double m[3][3], int axis[3], int flip[3])
{
	static const int perms[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
	double best = -1, det;
	int i, j, k, zero = -1;

	for (j = 0; j < 3; j++)
	{
		double norm = sqrt(m[0][j] * m[0][j] + m[1][j] * m[1][j] + m[2][j] * m[2][j]);
		if (!isfinite(norm))
			return 0;
		if (norm < 1e-12)
		{
			if (zero >= 0)
				return 0;
			zero = j;
			continue;
		}
		for (i = 0; i < 3; i++)
			m[i][j] /= norm;
	}
	/* The third axis of a flat file is sometimes left at zero. */
	if (zero >= 0)
	{
		int a = (zero + 1) % 3, b = (zero + 2) % 3;
		for (i = 0; i < 3; i++)
			m[i][zero] = m[(i + 1) % 3][a] * m[(i + 2) % 3][b] - m[(i + 2) % 3][a] * m[(i + 1) % 3][b];
	}
	det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
	    - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
	    + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
	if (!(fabs(det) > 1e-6))
		return 0;

	for (k = 0; k < 6; k++)
	{
		double sum = 0;
		for (i = 0; i < 3; i++)
			sum += fabs(m[i][perms[k][i]]);
		if (sum > best + 1e-9)
		{
			best = sum;
			for (i = 0; i < 3; i++)
				axis[i] = perms[k][i];
		}
	}
	for (i = 0; i < 3; i++)
		flip[i] = m[i][axis[i]] < 0;
	return 1;
}

static void find_orientation(const Header *h, int axis[3], int flip[3])
{
	double m[3][3];
	int i;
	if (h->sform > 0)
	{
		memcpy(m, h->srow, sizeof(m));
		if (orient(m, axis, flip))
			return;
	}
	if (h->qform > 0)
	{
		double b = h->quatern[0], c = h->quatern[1], d = h->quatern[2];
		double sum = b * b + c * c + d * d, a = 0;
		double qfac = h->pixdim[0] < 0 ? -1 : 1;
		if (isfinite(sum))
		{
			if (1 - sum < 1e-7)
			{
				double norm = sqrt(sum);
				b /= norm;
				c /= norm;
				d /= norm;
			}
			else
				a = sqrt(1 - sum);
			m[0][0] = a * a + b * b - c * c - d * d;
			m[0][1] = 2 * (b * c - a * d);
			m[0][2] = 2 * (b * d + a * c) * qfac;
			m[1][0] = 2 * (b * c + a * d);
			m[1][1] = a * a + c * c - b * b - d * d;
			m[1][2] = 2 * (c * d - a * b) * qfac;
			m[2][0] = 2 * (b * d - a * c);
			m[2][1] = 2 * (c * d + a * b);
			m[2][2] = (a * a + d * d - b * b - c * c) * qfac;
			if (orient(m, axis, flip))
				return;
		}
	}
	/* No orientation: the order of ANALYZE 7.5, first axis towards the left. */
	for (i = 0; i < 3; i++)
	{
		axis[i] = i;
		flip[i] = i == 0;
	}
}

static double find_spacing(const Header *h, int i)
{
	double s = fabs(h->pixdim[i + 1]);
	if (isfinite(s) && s > 0)
		return s;
	if (h->sform > 0)
	{
		s = sqrt(h->srow[0][i] * h->srow[0][i] + h->srow[1][i] * h->srow[1][i] + h->srow[2][i] * h->srow[2][i]);
		if (isfinite(s) && s > 0)
			return s;
	}
	return 1;
}

/* ------------------------------------------------------------------------- */
/* Layout                                                                    */
/* ------------------------------------------------------------------------- */

static unsigned int to_pixels(double size)
{
	size = floor(size + 0.5);
	if (!(size >= 1))
		return 1;
	return size > MAX_SIDE ? MAX_SIDE : (unsigned int)size;
}

static void lay_out(NiftiImage *img)
{
	double n[3], s[3], extent[3], finest, wide, high, counted, drawn, limit, scale = 1;
	unsigned int px[3];
	int i, flat = -1;

	for (i = 0; i < 3; i++)
	{
		n[i] = (double)img->n[img->axis[i]];
		s[i] = img->spacing[img->axis[i]];
	}
	/* One voxel thick: a single picture. The third axis of the file first. */
	for (i = 2; i >= 0 && flat < 0; i--)
		if (img->n[i] == 1)
			for (flat = 0; img->axis[flat] != i; flat++)
				;

	if (flat >= 0)
	{
		int col = flat == 0 ? 1 : 0, row = flat == 2 ? 1 : 2;
		finest = s[col] < s[row] ? s[col] : s[row];
		extent[col] = wide = n[col] * (s[col] / finest);
		extent[row] = high = n[row] * (s[row] / finest);
		extent[flat] = 1;
		counted = n[col] > n[row] ? n[col] : n[row];
		drawn = n[col] * n[row];
		img->nb_views = 1;
		img->views[0].col = col;
		img->views[0].row = row;
		img->views[0].through = flat;
	}
	else
	{
		static const int axes[3][3] = {{0, 1, 2}, {0, 2, 1}, {1, 2, 0}}; /* axial, coronal, sagittal */
		finest = s[0] < s[1] ? s[0] : s[1];
		if (s[2] < finest)
			finest = s[2];
		for (i = 0; i < 3; i++)
			extent[i] = n[i] * (s[i] / finest);
		wide = 2 * extent[0] + extent[1];
		high = extent[1] > extent[2] ? extent[1] : extent[2];
		counted = 2 * n[0] + n[1];
		if (n[2] > counted)
			counted = n[2];
		drawn = n[0] * n[1] + n[0] * n[2] + n[1] * n[2];
		img->nb_views = 3;
		for (i = 0; i < 3; i++)
		{
			img->views[i].col = axes[i][0];
			img->views[i].row = axes[i][1];
			img->views[i].through = axes[i][2];
		}
		/* A small volume is enlarged, by a whole number. */
		scale = floor(BASE_SIDE / (wide > high ? wide : high));
		if (!(scale >= 1))
			scale = 1;
	}

	/* The spacing can lie: the picture is kept in proportion to the voxels. */
	limit = counted < BASE_SIDE ? BASE_SIDE : counted > MAX_SIDE ? MAX_SIDE : counted;
	if (wide * scale > limit)
		scale = limit / wide;
	if (high * scale > limit)
		scale = limit / high;
	limit = 8 * drawn;
	if (limit < (double)BASE_SIDE * BASE_SIDE)
		limit = (double)BASE_SIDE * BASE_SIDE;
	if (wide * scale * (high * scale) > limit)
		scale = sqrt(limit / wide / high);

	for (i = 0; i < 3; i++)
		px[i] = to_pixels(extent[i] * scale);
	img->width = img->height = 0;
	for (i = 0; i < img->nb_views; i++)
	{
		View *v = &img->views[i];
		v->w = px[v->col];
		v->h = px[v->row];
		v->x = img->width + (i ? GAP : 0);
		img->width = v->x + v->w;
		if (v->h > img->height)
			img->height = v->h;
	}
	for (i = 0; i < img->nb_views; i++)
		img->views[i].y = (img->height - img->views[i].h) / 2;
}

/* ------------------------------------------------------------------------- */
/* Compressed files                                                          */
/* ------------------------------------------------------------------------- */

/* Reads n bytes of the inflated file into out, or fewer at its end. A file may
 * be made of several gzip members. Returns 0 if the data are damaged. */
static int gz_read(z_stream *z, unsigned char *out, size_t n, size_t *got)
{
	*got = 0;
	while (*got < n)
	{
		size_t left = n - *got;
		int res;
		z->next_out = out + *got;
		z->avail_out = left > (1u << 30) ? (1u << 30) : (uInt)left;
		left = z->avail_out;
		res = inflate(z, Z_NO_FLUSH);
		*got += left - z->avail_out;
		if (res == Z_STREAM_END)
		{
			if (z->avail_in < 18 || z->next_in[0] != 0x1f || z->next_in[1] != 0x8b)
				return 1;
			if (inflateReset(z) != Z_OK)
				return 0;
		}
		else if (res == Z_BUF_ERROR)
			return 1; /* the input is finished */
		else if (res != Z_OK)
			return 0;
	}
	return 1;
}

static int inflate_volume(z_stream *z, const Header *h, const unsigned char *start,
                          size_t start_size, size_t need, unsigned char **out)
{
	unsigned char skipped[4096], *volume;
	uint64_t pos = start_size;
	size_t got, done = 0, room;

	while (pos < h->offset)
	{
		uint64_t left = h->offset - pos;
		size_t n = left > sizeof(skipped) ? sizeof(skipped) : (size_t)left;
		if (!gz_read(z, skipped, n, &got) || got != n)
			return NIFTI_ERR_BITSTREAM;
		pos += n;
	}

	/* The buffer grows as the voxels come: a header alone cannot claim it. */
	room = (size_t)z->total_in + z->avail_in;
	room = room > MAX_INFLATED / 4 ? (size_t)MAX_INFLATED : room * 4;
	if (room < 1 << 16)
		room = 1 << 16;
	if (room > need)
		room = need;
	volume = (unsigned char *)malloc(room);
	if (!volume)
		return NIFTI_ERR_MEMORY;
	if (h->offset < start_size)
	{
		done = start_size - (size_t)h->offset;
		if (done > need)
			done = need;
		memcpy(volume, start + h->offset, done);
	}
	while (done < need)
	{
		if (done == room)
		{
			size_t larger = room > need / 2 ? need : room * 2;
			unsigned char *grown = (unsigned char *)realloc(volume, larger);
			if (!grown)
			{
				free(volume);
				return NIFTI_ERR_MEMORY;
			}
			volume = grown;
			room = larger;
		}
		if (!gz_read(z, volume + done, room - done, &got) || got != room - done)
		{
			free(volume);
			return NIFTI_ERR_BITSTREAM;
		}
		done = room;
	}
	*out = volume;
	return NIFTI_OK;
}

/* ------------------------------------------------------------------------- */
/* Probing                                                                   */
/* ------------------------------------------------------------------------- */

int nifti_probe(const unsigned char *data, size_t size)
{
	unsigned char start[NIFTI1_HEADER];
	uint32_t first;

	if (size >= 2 && data[0] == 0x1f && data[1] == 0x8b)
	{
		size_t got;
		int sound;
		z_stream z;
		memset(&z, 0, sizeof(z));
		z.next_in = (Bytef *)data;
		z.avail_in = size > 65536 ? 65536 : (uInt)size;
		if (inflateInit2(&z, 16 + MAX_WBITS) != Z_OK)
			return -1;
		sound = gz_read(&z, start, sizeof(start), &got);
		inflateEnd(&z);
		if (!sound)
			return 0;
		data = start;
		size = got;
	}
	if (size < 8)
		return -1;
	first = (uint32_t)get_uint(data, 4, 0);
	if (first == NIFTI2_HEADER || first == __builtin_bswap32(NIFTI2_HEADER))
		return !memcmp(data + 4, "n+2", 4) || !memcmp(data + 4, "ni2", 4);
	if (first != NIFTI1_HEADER && first != __builtin_bswap32(NIFTI1_HEADER))
		return volume_probe(data, size);
	if (size < NIFTI1_HEADER)
		return -1;
	return !memcmp(data + 344, "n+1", 4) || !memcmp(data + 344, "ni1", 4);
}

/* ------------------------------------------------------------------------- */
/* Opening                                                                   */
/* ------------------------------------------------------------------------- */

static int is_little_endian(void)
{
	const uint16_t one = 1;
	return *(const unsigned char *)&one;
}

static int setup(NiftiImage *img, const Header *h, uint64_t max_bytes, size_t *volume)
{
	uint64_t count;
	int i;

	if (!parse_datatype(h->datatype, &img->kind, &img->bytes))
		return NIFTI_ERR_DATATYPE;
	/* The first volume must be in the file. */
	if (h->offset >= max_bytes)
		return NIFTI_ERR_BITSTREAM;
	count = (max_bytes - h->offset) / img->bytes;
	if ((uint64_t)h->dim[1] * (uint64_t)h->dim[2] > count
	    || (uint64_t)h->dim[3] > count / ((uint64_t)h->dim[1] * (uint64_t)h->dim[2]))
		return NIFTI_ERR_BITSTREAM;
	count = (uint64_t)h->dim[1] * (uint64_t)h->dim[2] * (uint64_t)h->dim[3] * img->bytes;
	if (count > SIZE_MAX)
		return NIFTI_ERR_MEMORY;
	*volume = (size_t)count;

	for (i = 0; i < 3; i++)
	{
		img->n[i] = (size_t)h->dim[i + 1];
		img->step[i] = i ? img->step[i - 1] * img->n[i - 1] : img->bytes;
		img->spacing[i] = find_spacing(h, i);
	}
	img->swap = h->big == is_little_endian();
	img->slope = 1;
	if (isfinite(h->slope) && h->slope != 0 && isfinite(h->inter))
	{
		img->slope = h->slope;
		img->inter = h->inter;
	}
	img->cal_min = h->cal_min;
	img->cal_max = h->cal_max;
	find_orientation(h, img->axis, img->flip);
	lay_out(img);
	return NIFTI_OK;
}

/* The other formats, whose reader has found the voxels. */
static int setup_volume(NiftiImage *img, const unsigned char *data, size_t size)
{
	Volume v;
	int i, err = volume_open(data, size, &v);
	if (err != NIFTI_OK)
		return err;
	img->voxels = v.voxels;
	img->owned = v.owned;
	img->kind = v.kind;
	img->bytes = v.bytes;
	img->swap = v.big == is_little_endian();
	img->slope = v.slope;
	img->inter = v.inter;
	img->cal_min = v.low;
	img->cal_max = v.high;
	for (i = 0; i < 3; i++)
	{
		img->n[i] = v.n[i];
		img->step[i] = i ? img->step[i - 1] * img->n[i - 1] : img->bytes;
		img->spacing[i] = v.spacing[i];
	}
	if (!orient(v.m, img->axis, img->flip))
		for (i = 0; i < 3; i++)
		{
			img->axis[i] = i;
			img->flip[i] = i < 2;
		}
	lay_out(img);
	if (v.forward && img->nb_views == 3)
		img->views[2].forward = 1;
	return NIFTI_OK;
}

int nifti_open(const unsigned char *data, size_t size, NiftiImage **out,
               unsigned int *width, unsigned int *height)
{
	NiftiImage *img;
	Header h;
	size_t volume;
	int err;

	*out = NULL;
	img = (NiftiImage *)calloc(1, sizeof(*img));
	if (!img)
		return NIFTI_ERR_MEMORY;

	if (size >= 18 && data[0] == 0x1f && data[1] == 0x8b)
	{
		unsigned char start[NIFTI2_HEADER];
		size_t got;
		z_stream z;
		uint64_t most = (uint64_t)size * MAX_DEFLATE_RATIO;

		memset(&z, 0, sizeof(z));
		z.next_in = (Bytef *)data;
		z.avail_in = size > UINT32_MAX ? UINT32_MAX : (uInt)size;
		if (inflateInit2(&z, 16 + MAX_WBITS) != Z_OK)
			err = NIFTI_ERR_MEMORY;
		else
		{
			err = gz_read(&z, start, sizeof(start), &got) ? parse_header(start, got, &h) : NIFTI_ERR_BITSTREAM;
			if (err == NIFTI_OK)
				err = setup(img, &h, most, &volume);
			if (err == NIFTI_OK && volume > MAX_INFLATED)
				err = NIFTI_ERR_MEMORY;
			if (err == NIFTI_OK)
				err = inflate_volume(&z, &h, start, got, volume, &img->owned);
			img->voxels = img->owned;
			inflateEnd(&z);
			if (err == NIFTI_ERR_NOT_NIFTI && volume_probe(start, got))
			{
				img->file = volume_inflate(data, size, (size_t)MAX_INFLATED, &got);
				err = img->file ? setup_volume(img, img->file, got) : NIFTI_ERR_BITSTREAM;
			}
		}
	}
	else
	{
		err = parse_header(data, size, &h);
		if (err == NIFTI_OK)
			err = setup(img, &h, size, &volume);
		if (err == NIFTI_OK)
			img->voxels = data + h.offset;
		else if (err == NIFTI_ERR_NOT_NIFTI)
			err = setup_volume(img, data, size);
	}
	if (err != NIFTI_OK)
	{
		nifti_close(img);
		return err;
	}
	*out = img;
	*width = img->width;
	*height = img->height;
	return NIFTI_OK;
}

void nifti_close(NiftiImage *img)
{
	if (!img)
		return;
	free(img->owned);
	free(img->file);
	free(img);
}

/* ------------------------------------------------------------------------- */
/* Voxels                                                                    */
/* ------------------------------------------------------------------------- */

/* The bits of a voxel, in the byte order of numbers. */
static uint64_t voxel_bits(const NiftiImage *img, const unsigned char *p)
{
	switch (img->bytes)
	{
	case 1:
		return *p;
	case 2:
	{
		uint16_t v;
		memcpy(&v, p, 2);
		return img->swap ? (uint16_t)((v >> 8) | (v << 8)) : v;
	}
	case 4:
	{
		uint32_t v;
		memcpy(&v, p, 4);
		return img->swap ? __builtin_bswap32(v) : v;
	}
	default:
	{
		uint64_t v;
		memcpy(&v, p, 8);
		return img->swap ? __builtin_bswap64(v) : v;
	}
	}
}

static double bits_to_value(const NiftiImage *img, uint64_t bits)
{
	double v;
	if (img->kind == KIND_FLOAT)
	{
		if (img->bytes == 4)
		{
			uint32_t b = (uint32_t)bits;
			float f;
			memcpy(&f, &b, 4);
			v = f;
		}
		else
			memcpy(&v, &bits, 8);
	}
	else if (img->kind == KIND_UINT)
		v = (double)bits;
	else if (img->bytes == 1)
		v = (int8_t)bits;
	else if (img->bytes == 2)
		v = (int16_t)bits;
	else if (img->bytes == 4)
		v = (int32_t)bits;
	else
		v = (double)(int64_t)bits;
	return v * img->slope + img->inter;
}

/* ------------------------------------------------------------------------- */
/* Window                                                                    */
/* ------------------------------------------------------------------------- */

/* Numbers of the type of the file, as unsigned integers in the same order.
 * Returns 0 for what is not a finite number. */
static int bits_to_key(const NiftiImage *img, uint64_t bits, uint64_t *key)
{
	unsigned int nb = img->bytes * 8;
	uint64_t sign = (uint64_t)1 << (nb - 1);
	if (img->kind == KIND_FLOAT)
	{
		uint64_t exponent = nb == 32 ? 0x7f800000u : (uint64_t)0x7ff << 52;
		if ((bits & exponent) == exponent)
			return 0;
		bits = (bits & sign) ? (nb == 32 ? (uint32_t)~bits : ~bits) : bits | sign;
	}
	else if (img->kind == KIND_INT)
		bits ^= sign;
	*key = bits;
	return 1;
}

static uint64_t key_to_bits(const NiftiImage *img, uint64_t key)
{
	unsigned int nb = img->bytes * 8;
	uint64_t sign = (uint64_t)1 << (nb - 1);
	if (img->kind == KIND_FLOAT)
		return (key & sign) ? key ^ sign : (nb == 32 ? (uint32_t)~key : ~key);
	return img->kind == KIND_INT ? key ^ sign : key;
}

/* Finds two values by their rank among the finite voxels: "skip" voxels are
 * lower than the first (skip is a share of them, 1 / divisor; none if 0), and
 * as many higher than the second. Exact, whatever the values are: the ranks are
 * narrowed 16 bits at a time, from counts. Returns 0 if no voxel is finite, or
 * an error. */
static int find_range(const NiftiImage *img, size_t divisor, double *low, double *high)
{
	size_t count = img->n[0] * img->n[1] * img->n[2], i, finite = 0, rank[2] = {0, 0};
	size_t *hist = (size_t *)malloc(2 * 65536 * sizeof(size_t));
	int shift = img->bytes <= 2 ? 0 : (int)img->bytes * 8 - 16, first = 1, k;
	uint64_t prefix[2] = {0, 0}, key;
	double v[2];

	if (!hist)
		return NIFTI_ERR_MEMORY;
	for (; shift >= 0; shift -= 16)
	{
		const unsigned char *p = img->voxels;
		memset(hist, 0, 2 * 65536 * sizeof(size_t));
		for (i = 0; i < count; i++, p += img->bytes)
		{
			if (!bits_to_key(img, voxel_bits(img, p), &key))
				continue;
			key >>= shift;
			if (first)
			{
				hist[key]++;
				finite++;
				continue;
			}
			for (k = 0; k < 2; k++)
				if (key >> 16 == prefix[k])
					hist[k * 65536 + (key & 0xffff)]++;
		}
		if (first)
		{
			if (!finite)
			{
				free(hist);
				return 0;
			}
			rank[0] = divisor ? (finite - 1) / divisor : 0;
			rank[1] = finite - 1 - rank[0];
			memcpy(hist + 65536, hist, 65536 * sizeof(size_t));
			first = 0;
		}
		for (k = 0; k < 2; k++)
		{
			size_t *h = hist + k * 65536;
			unsigned int bin = 0;
			while (bin < 65535 && rank[k] >= h[bin])
				rank[k] -= h[bin++];
			prefix[k] = (prefix[k] << 16) | bin;
		}
	}
	free(hist);
	for (k = 0; k < 2; k++)
		v[k] = bits_to_value(img, key_to_bits(img, prefix[k]));
	*low = v[0] < v[1] ? v[0] : v[1];
	*high = v[0] < v[1] ? v[1] : v[0];
	return 1;
}

static int find_window(NiftiImage *img)
{
	double min = 0, max = 0;
	int res;

	img->low = img->high = 0;
	/* The window of the file, unless it leaves out every voxel. */
	if (isfinite(img->cal_min) && isfinite(img->cal_max) && img->cal_max > img->cal_min)
	{
		res = find_range(img, 0, &min, &max);
		if (res <= 0)
			return res;
		if (img->cal_min < max && img->cal_max > min)
		{
			img->low = img->cal_min;
			img->high = img->cal_max;
			return NIFTI_OK;
		}
	}
	res = find_range(img, 100, &img->low, &img->high);
	if (res <= 0)
		return res;
	/* A mask that covers less than 1 % of the volume, for one. */
	if (!(img->low < img->high))
	{
		res = find_range(img, 0, &img->low, &img->high);
		if (res <= 0)
			return res;
	}
	return NIFTI_OK;
}

/* 0 to 255, not rounded. What is not a number is black. */
static double to_grey(const NiftiImage *img, double v)
{
	double t;
	if (!(v > img->low))
		return 0;
	if (v >= img->high)
		return 255;
	t = (v - img->low) / (img->high - img->low);
	return t > 0 ? (t < 1 ? t * 255 : 255) : 0;
}

/* ------------------------------------------------------------------------- */
/* Drawing                                                                   */
/* ------------------------------------------------------------------------- */

/* The voxels under pixel x of a line of "to" pixels made from "from" voxels:
 * the two nearest when enlarging, all those it covers when reducing. */
typedef struct
{
	size_t first, last;
	double a, b;
	int covers;
} Span;

static Span span_of(unsigned int x, unsigned int to, size_t from)
{
	Span s;
	s.covers = to < from;
	if (s.covers)
	{
		s.a = (double)x * (double)from / to;
		s.b = (double)(x + 1) * (double)from / to;
		s.first = (size_t)s.a;
		s.last = (size_t)ceil(s.b) - 1;
	}
	else
	{
		double c = ((double)x + 0.5) * (double)from / to - 0.5;
		if (c < 0)
			c = 0;
		s.first = (size_t)c;
		s.a = c - (double)s.first;
		s.b = 1;
		s.last = s.a > 0 ? s.first + 1 : s.first;
	}
	if (s.last >= from)
		s.last = from - 1;
	if (s.first > s.last)
		s.first = s.last;
	return s;
}

static double span_weight(const Span *s, size_t i)
{
	if (s->covers)
	{
		double a = s->a > (double)i ? s->a : (double)i;
		double b = s->b < (double)i + 1 ? s->b : (double)i + 1;
		return b > a ? (b - a) / (s->b - s->a) : 0;
	}
	if (s->first == s->last)
		return 1;
	return i == s->first ? 1 - s->a : s->a;
}

/* Where voxel i of an axis of the patient is, counted from its high end. */
static size_t offset_of(const NiftiImage *img, int patient, size_t i)
{
	int a = img->axis[patient];
	return (img->flip[patient] ? i : img->n[a] - 1 - i) * img->step[a];
}

static int draw_view(const NiftiImage *img, const View *v, unsigned char *rgb)
{
	size_t cols = img->n[img->axis[v->col]], rows = img->n[img->axis[v->row]];
	size_t depth = img->n[img->axis[v->through]], i, j;
	const unsigned char *slice;
	unsigned int channels = img->kind == KIND_RGB ? 3 : 1, x, y, c;
	double *line = (double *)malloc(cols * channels * sizeof(double));

	if (!line)
		return NIFTI_ERR_MEMORY;
	/* The middle, the same one whatever the direction of the axis in the file. */
	slice = img->voxels + offset_of(img, v->through, depth - 1 - depth / 2);

	for (y = 0; y < v->h; y++)
	{
		unsigned char *out = rgb + ((size_t)(v->y + y) * img->width + v->x) * 3;
		Span down = span_of(y, v->h, rows);
		memset(line, 0, cols * channels * sizeof(double));
		for (j = down.first; j <= down.last; j++)
		{
			const unsigned char *row = slice + offset_of(img, v->row, j);
			double weight = span_weight(&down, j);
			for (i = 0; i < cols; i++)
			{
				const unsigned char *p = row + offset_of(img, v->col, v->forward ? cols - 1 - i : i);
				if (channels == 1)
					line[i] += weight * to_grey(img, bits_to_value(img, voxel_bits(img, p)));
				else
					for (c = 0; c < 3; c++)
						line[i * 3 + c] += weight * p[c];
			}
		}
		for (x = 0; x < v->w; x++, out += 3)
		{
			Span across = span_of(x, v->w, cols);
			for (c = 0; c < channels; c++)
			{
				double sum = 0;
				for (i = across.first; i <= across.last; i++)
					sum += span_weight(&across, i) * line[i * channels + c];
				sum = floor(sum + 0.5);
				out[c] = sum < 255 ? (unsigned char)sum : 255;
			}
			if (channels == 1)
				out[1] = out[2] = out[0];
		}
	}
	free(line);
	return NIFTI_OK;
}

int nifti_draw(NiftiImage *img, unsigned char *rgb)
{
	int i, err;
	if (img->kind != KIND_RGB)
	{
		err = find_window(img);
		if (err != NIFTI_OK)
			return err;
	}
	memset(rgb, 0, (size_t)img->width * img->height * 3);
	for (i = 0; i < img->nb_views; i++)
	{
		err = draw_view(img, &img->views[i], rgb);
		if (err != NIFTI_OK)
			return err;
	}
	return NIFTI_OK;
}
