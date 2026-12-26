/*
 *  NRRD, MetaImage and MRC volumes - see volume.h.
 *
 *  No header is trusted: nothing is allocated nor looped over on its word before
 *  the voxels it announces are known to be in the file.
 */

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>

#include "nifti_draw.h"
#include "volume.h"

#define MAX_HEADER (1 << 20)
#define MAX_INFLATED ((size_t)1 << 30)
#define MAX_AXES 16
#define MRC_HEADER 1024

/* ------------------------------------------------------------------------- */
/* What the three share                                                      */
/* ------------------------------------------------------------------------- */

unsigned char *volume_inflate(const unsigned char *data, size_t size, size_t most, size_t *got)
{
	z_stream z;
	size_t room = size < most / 4 ? size * 4 : most, done = 0;
	unsigned char *out;
	int res = Z_OK;

	*got = 0;
	memset(&z, 0, sizeof(z));
	z.next_in = (Bytef *)data;
	z.avail_in = size > UINT32_MAX ? UINT32_MAX : (uInt)size;
	if (room < 65536)
		room = most < 65536 ? most : 65536;
	out = (unsigned char *)malloc(room ? room : 1);
	if (!out || inflateInit2(&z, 32 + MAX_WBITS) != Z_OK)
	{
		free(out);
		return NULL;
	}
	while (done < most)
	{
		size_t left;
		if (done == room)
		{
			size_t larger = room > most / 2 ? most : room * 2;
			unsigned char *grown = (unsigned char *)realloc(out, larger);
			if (!grown)
			{
				res = Z_MEM_ERROR;
				break;
			}
			out = grown;
			room = larger;
		}
		left = room - done;
		left = left > (1u << 30) ? (1u << 30) : left;
		z.next_out = out + done;
		z.avail_out = (uInt)left;
		res = inflate(&z, Z_NO_FLUSH);
		done += left - z.avail_out;
		if (res == Z_STREAM_END)
		{
			/* a gzip file may be made of several members */
			if (z.avail_in < 18 || z.next_in[0] != 0x1f || z.next_in[1] != 0x8b || inflateReset(&z) != Z_OK)
				break;
		}
		else if (res != Z_OK)
			break;
	}
	inflateEnd(&z);
	if (res != Z_OK && res != Z_STREAM_END && res != Z_BUF_ERROR)
	{
		free(out);
		return NULL;
	}
	*got = done;
	return out;
}

static int little_machine(void)
{
	const uint16_t one = 1;
	return *(const unsigned char *)&one;
}

/* What a header says of the array, before its three axes are chosen. */
typedef struct
{
	VoxelKind kind;
	unsigned int bytes;
	int big;
	int axes;
	uint64_t size[MAX_AXES];
	int parts;                   /* the first axis is that of the components */
	int spatial[3], nb_spatial;
	enum { ENC_RAW, ENC_DEFLATE, ENC_TEXT, ENC_HEX } encoding;
	const unsigned char *data;
	size_t length;
	int from_end;                /* the voxels are the last bytes */
} Array;

static int is_space(int c) { return c == ' ' || (c >= '\t' && c <= '\r'); }

static int hex_digit(int c)
{
	return c >= '0' && c <= '9' ? c - '0' : c >= 'a' && c <= 'f' ? c - 'a' + 10 : c >= 'A' && c <= 'F' ? c - 'A' + 10 : -1;
}

/* Numbers written in letters. In colours they stay on 8 bits; the others become
 * floating point numbers of this machine. */
static int read_text(const Array *a, size_t count, int rgb, unsigned char **out)
{
	const size_t item = rgb ? 1 : sizeof(double);
	size_t i;
	char *text, *p;
	unsigned char *values;
	if (count > a->length / 2 + 1)
		return NIFTI_ERR_BITSTREAM;
	text = (char *)malloc(a->length + 1);
	values = (unsigned char *)malloc(count * item);
	if (!text || !values)
	{
		free(text);
		free(values);
		return NIFTI_ERR_MEMORY;
	}
	memcpy(text, a->data, a->length);
	text[a->length] = 0;
	for (p = text, i = 0; i < count; i++)
	{
		char *end;
		double v;
		while (is_space(*p) || *p == ',')
			p++;
		v = strtod(p, &end);
		if (end == p)
			break;
		p = end;
		if (rgb)
			values[i] = (unsigned char)(v > 0 ? v < 255 ? v : 255 : 0);
		else
			memcpy(values + i * item, &v, item);
	}
	free(text);
	if (i < count)
	{
		free(values);
		return NIFTI_ERR_BITSTREAM;
	}
	*out = values;
	return NIFTI_OK;
}

static int read_hex(const Array *a, size_t need, unsigned char **out)
{
	unsigned char *values;
	size_t i, n = 0;
	if (need > a->length / 2)
		return NIFTI_ERR_BITSTREAM;
	values = (unsigned char *)calloc(need, 1);
	if (!values)
		return NIFTI_ERR_MEMORY;
	for (i = 0; i < a->length && n < need * 2; i++)
	{
		int d = hex_digit(a->data[i]);
		if (d >= 0)
		{
			values[n / 2] |= (unsigned char)(n & 1 ? d : d << 4);
			n++;
		}
		else if (!is_space(a->data[i]))
			break;
	}
	if (n < need * 2)
	{
		free(values);
		return NIFTI_ERR_BITSTREAM;
	}
	*out = values;
	return NIFTI_OK;
}

/* Finds the voxels of the first volume, and brings them together if they are
 * not: of several components, the first is kept unless they are colours. */
static int fetch(const Array *a, Volume *v)
{
	uint64_t stride[MAX_AXES], total = 1, last = 0, need;
	size_t step[3], x, y, z, got = 0;
	const unsigned char *from;
	unsigned char *owned = NULL;
	unsigned int bytes = a->bytes, pixel = a->bytes;
	int i, together = 1, err;
	int rgb = a->parts && a->kind == KIND_UINT && a->bytes == 1 && (a->size[0] == 3 || a->size[0] == 4);

	for (i = 0; i < a->axes; i++)
	{
		if (!a->size[i] || a->size[i] > INT32_MAX || total > ((uint64_t)1 << 40) / a->size[i])
			return NIFTI_ERR_BITSTREAM;
		stride[i] = total;
		total *= a->size[i];
	}
	for (i = 0; i < 3; i++)
	{
		int s = i < a->nb_spatial ? a->spatial[i] : -1;
		v->n[i] = s < 0 ? 1 : (size_t)a->size[s];
		stride[i] = s < 0 ? 0 : stride[s];  /* (s is at least i) */
		last += (v->n[i] - 1) * stride[i];
	}
	if (v->n[0] == 1 && v->n[1] == 1 && v->n[2] == 1)
		return NIFTI_ERR_EMPTY;
	need = last + (rgb ? a->size[0] : 1);          /* in elements */
	if (need > SIZE_MAX / 8 || total > SIZE_MAX / 8)
		return NIFTI_ERR_MEMORY;

	v->kind = a->kind;
	v->big = a->big;
	from = a->data;
	switch (a->encoding)
	{
	case ENC_RAW:
		if (need > a->length / bytes)
			return NIFTI_ERR_BITSTREAM;
		if (a->from_end)
		{
			if (total > a->length / bytes)
				return NIFTI_ERR_BITSTREAM;
			from += a->length - (size_t)total * bytes;
		}
		break;
	case ENC_DEFLATE:
		if (need * bytes > MAX_INFLATED)
			return NIFTI_ERR_MEMORY;
		owned = volume_inflate(a->data, a->length, (size_t)need * bytes, &got);
		if (!owned || got < need * bytes)
		{
			free(owned);
			return NIFTI_ERR_BITSTREAM;
		}
		from = owned;
		break;
	case ENC_TEXT:
		err = read_text(a, (size_t)need, rgb, &owned);
		if (err != NIFTI_OK)
			return err;
		if (!rgb)
		{
			v->kind = KIND_FLOAT;
			bytes = pixel = sizeof(double);
			v->big = !little_machine();
		}
		from = owned;
		break;
	default:
		err = read_hex(a, (size_t)need * bytes, &owned);
		if (err != NIFTI_OK)
			return err;
		from = owned;
	}
	if (rgb)
	{
		v->kind = KIND_RGB;
		pixel = (unsigned int)a->size[0];
	}
	v->bytes = pixel;

	for (i = 0, total = pixel; i < 3; i++)
	{
		step[i] = (size_t)stride[i] * bytes;
		if (v->n[i] > 1 && step[i] != total)
			together = 0;
		total *= v->n[i];
	}
	if (!together)
	{
		unsigned char *out = (unsigned char *)malloc((size_t)total), *p = out;
		if (!out)
		{
			free(owned);
			return NIFTI_ERR_MEMORY;
		}
		for (z = 0; z < v->n[2]; z++)
			for (y = 0; y < v->n[1]; y++)
				for (x = 0; x < v->n[0]; x++, p += pixel)
					memcpy(p, from + z * step[2] + y * step[1] + x * step[0], pixel);
		free(owned);
		from = owned = out;
	}
	v->voxels = from;
	v->owned = owned;
	return NIFTI_OK;
}

static void plain(Volume *v)
{
	int i;
	memset(v, 0, sizeof(*v));
	v->slope = 1;
	/* as pictures are: to the right (the left of a patient seen from the feet),
	 * downwards, and away */
	v->m[0][0] = -1;
	v->m[1][1] = -1;
	v->m[2][2] = 1;
	for (i = 0; i < 3; i++)
		v->spacing[i] = 1;
}

/* ------------------------------------------------------------------------- */
/* Headers made of lines                                                     */
/* ------------------------------------------------------------------------- */

/* The next line, without its end, in a copy that ends with a 0; NULL at the end. */
static char *next_line(char **at)
{
	char *line = *at, *p;
	if (!*line)
		return NULL;
	for (p = line; *p && *p != '\n'; p++)
		;
	*at = *p ? p + 1 : p;
	*p = 0;
	if (p > line && p[-1] == '\r')
		p[-1] = 0;
	return line;
}

static char *trim(char *s)
{
	size_t n;
	while (is_space(*s))
		s++;
	n = strlen(s);
	while (n && is_space(s[n - 1]))
		s[--n] = 0;
	return s;
}

static int lower(int c) { return c >= 'A' && c <= 'Z' ? c + 32 : c; }

static int same(const char *a, const char *b)
{
	while (*a && lower(*a) == lower(*b))
	{
		a++;
		b++;
	}
	return lower(*a) == lower(*b);
}

static int numbers(const char *s, double *out, int most)
{
	int n = 0;
	while (n < most)
	{
		char *end;
		double v = strtod(s, &end);
		if (end == s)
			break;
		out[n++] = v;
		s = end;
	}
	return n;
}

static int sizes(const char *s, uint64_t *out, int most)
{
	double v[MAX_AXES];
	int n = numbers(s, v, most), i;
	for (i = 0; i < n; i++)
	{
		if (!(v[i] >= 1 && v[i] <= INT32_MAX))
			return 0;
		out[i] = (uint64_t)v[i];
	}
	return n;
}

static char *copy_header(const unsigned char *data, size_t size)
{
	size_t n = size < MAX_HEADER ? size : MAX_HEADER;
	char *text = (char *)malloc(n + 1);
	if (text)
	{
		memcpy(text, data, n);
		text[n] = 0;
	}
	return text;
}

/* ------------------------------------------------------------------------- */
/* NRRD                                                                      */
/* ------------------------------------------------------------------------- */

typedef struct { const char *name; VoxelKind kind; unsigned int bytes; } TypeName;

static const TypeName nrrd_types[] = {
	{"signed char", KIND_INT, 1}, {"int8", KIND_INT, 1}, {"int8_t", KIND_INT, 1},
	{"uchar", KIND_UINT, 1}, {"unsigned char", KIND_UINT, 1}, {"uint8", KIND_UINT, 1}, {"uint8_t", KIND_UINT, 1},
	{"short", KIND_INT, 2}, {"short int", KIND_INT, 2}, {"signed short", KIND_INT, 2}, {"signed short int", KIND_INT, 2}, {"int16", KIND_INT, 2}, {"int16_t", KIND_INT, 2},
	{"ushort", KIND_UINT, 2}, {"unsigned short", KIND_UINT, 2}, {"unsigned short int", KIND_UINT, 2}, {"uint16", KIND_UINT, 2}, {"uint16_t", KIND_UINT, 2},
	{"int", KIND_INT, 4}, {"signed int", KIND_INT, 4}, {"int32", KIND_INT, 4}, {"int32_t", KIND_INT, 4},
	{"uint", KIND_UINT, 4}, {"unsigned int", KIND_UINT, 4}, {"uint32", KIND_UINT, 4}, {"uint32_t", KIND_UINT, 4},
	{"longlong", KIND_INT, 8}, {"long long", KIND_INT, 8}, {"long long int", KIND_INT, 8}, {"signed long long", KIND_INT, 8}, {"signed long long int", KIND_INT, 8}, {"int64", KIND_INT, 8}, {"int64_t", KIND_INT, 8},
	{"ulonglong", KIND_UINT, 8}, {"unsigned long long", KIND_UINT, 8}, {"unsigned long long int", KIND_UINT, 8}, {"uint64", KIND_UINT, 8}, {"uint64_t", KIND_UINT, 8},
	{"float", KIND_FLOAT, 4}, {"double", KIND_FLOAT, 8}, {NULL, KIND_UINT, 0}
};

static const TypeName meta_types[] = {
	{"MET_CHAR", KIND_INT, 1}, {"MET_UCHAR", KIND_UINT, 1}, {"MET_SHORT", KIND_INT, 2}, {"MET_USHORT", KIND_UINT, 2},
	{"MET_INT", KIND_INT, 4}, {"MET_UINT", KIND_UINT, 4}, {"MET_LONG", KIND_INT, 4}, {"MET_ULONG", KIND_UINT, 4},
	{"MET_LONG_LONG", KIND_INT, 8}, {"MET_ULONG_LONG", KIND_UINT, 8}, {"MET_FLOAT", KIND_FLOAT, 4}, {"MET_DOUBLE", KIND_FLOAT, 8}, {NULL, KIND_UINT, 0}
};

static int find_type(const TypeName *t, const char *name, Array *a)
{
	for (; t->name; t++)
		if (same(t->name, name))
		{
			a->kind = t->kind;
			a->bytes = t->bytes;
			return 1;
		}
	return 0;
}

/* The signs that bring a space to the right, the front and the top. */
static int nrrd_space(const char *s, double sign[3])
{
	static const struct { const char *name, *letters; double sign[3]; } spaces[] = {
		{"right-anterior-superior", "RAS", {1, 1, 1}}, {"left-anterior-superior", "LAS", {-1, 1, 1}}, {"left-posterior-superior", "LPS", {-1, -1, 1}}};
	size_t i;
	for (i = 0; i < 3; i++)
	{
		const size_t n = strlen(spaces[i].name);
		if ((!strncmp(s, spaces[i].name, n) && (!s[n] || s[n] == '-')) || (!strncmp(s, spaces[i].letters, 3) && (!s[3] || s[3] == 'T')))
		{
			memcpy(sign, spaces[i].sign, sizeof(spaces[i].sign));
			return 1;
		}
	}
	return 0;
}

static int nrrd_read(char *text, const unsigned char *data, size_t size, Volume *v)
{
	Array a;
	char *at = text, *line;
	double directions[MAX_AXES][3], spacings[MAX_AXES], sign[3] = {-1, -1, 1}, skip_lines = 0, skip_bytes = 0;
	int kinds[MAX_AXES], has_directions = 0, has_kinds = 0, has_type = 0, has_encoding = 0, has_end = 0, has_order = 0, i, j;
	size_t header;

	memset(&a, 0, sizeof(a));
	memset(kinds, 0, sizeof(kinds));
	for (i = 0; i < MAX_AXES; i++)
	{
		spacings[i] = NAN;
		directions[i][0] = NAN;
	}
	next_line(&at);
	while ((line = next_line(&at)))
	{
		char *value;
		if (!*line)
		{
			has_end = 1;
			break;
		}
		if (*line == '#')
			continue;
		value = strchr(line, ':');
		if (!value || value[1] == '=')   /* a key and a value, for programs */
			continue;
		*value = 0;
		value = trim(value + 1);
		line = trim(line);
		if (same(line, "type"))
		{
			if (!find_type(nrrd_types, value, &a))
				return NIFTI_ERR_DATATYPE;
			has_type = 1;
		}
		else if (same(line, "dimension"))
		{
			double d;
			if (numbers(value, &d, 1) != 1 || !(d >= 1 && d <= MAX_AXES))
				return NIFTI_ERR_BITSTREAM;
			a.axes = (int)d;
		}
		else if (same(line, "sizes"))
		{
			if (!a.axes || sizes(value, a.size, a.axes) != a.axes)
				return NIFTI_ERR_BITSTREAM;
		}
		else if (same(line, "encoding"))
		{
			has_encoding = 1;
			if (same(value, "raw"))
				a.encoding = ENC_RAW;
			else if (same(value, "gzip") || same(value, "gz"))
				a.encoding = ENC_DEFLATE;
			else if (same(value, "ascii") || same(value, "text") || same(value, "txt"))
				a.encoding = ENC_TEXT;
			else if (same(value, "hex"))
				a.encoding = ENC_HEX;
			else
				return NIFTI_ERR_ENCODING;
		}
		else if (same(line, "endian"))
		{
			a.big = same(value, "big");
			has_order = 1;
		}
		else if (same(line, "data file") || same(line, "datafile"))
			return NIFTI_ERR_DETACHED;
		else if (same(line, "line skip") || same(line, "lineskip"))
			numbers(value, &skip_lines, 1);
		else if (same(line, "byte skip") || same(line, "byteskip"))
			numbers(value, &skip_bytes, 1);
		else if (same(line, "spacings"))
			numbers(value, spacings, MAX_AXES);
		else if (same(line, "space"))
			nrrd_space(value, sign);
		else if (same(line, "space directions"))
		{
			char *p = value;
			for (i = 0; i < MAX_AXES && *p; i++)
			{
				while (is_space(*p))
					p++;
				if (*p == '(')
				{
					double d[3] = {0, 0, 0};
					for (j = 0, p++; j < 3; j++)
					{
						char *end;
						d[j] = strtod(p, &end);
						if (end == p)
						{
							d[j] = 0;
							break;
						}
						p = end;
						while (*p == ',' || is_space(*p))
							p++;
					}
					memcpy(directions[i], d, sizeof(d));
					has_directions = 1;
					while (*p && *p != ')')
						p++;
					if (*p)
						p++;
				}
				else       /* none */
					while (*p && !is_space(*p))
						p++;
			}
		}
		else if (same(line, "kinds"))
		{
			char *p = value;
			for (i = 0; i < MAX_AXES && *p; i++)
			{
				char *word = p;
				int more;
				while (*p && !is_space(*p))
					p++;
				more = *p != 0;
				*p = 0;
				kinds[i] = same(word, "domain") || same(word, "space") ? 1 : same(word, "none") || same(word, "???") ? 0 : 2;
				has_kinds |= kinds[i];
				if (more)
					for (p++; is_space(*p); p++)
						;
			}
		}
	}
	if (!has_type || !has_encoding || !a.axes || !a.size[0])
		return NIFTI_ERR_BITSTREAM;
	if (!has_end)
		return size > MAX_HEADER ? NIFTI_ERR_BITSTREAM : NIFTI_ERR_BITSTREAM;
	if (!has_order)
		a.big = 0;

	header = (size_t)(at - text);
	a.data = data + header;
	a.length = size - header;
	for (; skip_lines >= 1 && a.length; skip_lines--)
	{
		const unsigned char *e = (const unsigned char *)memchr(a.data, '\n', a.length);
		if (!e)
			return NIFTI_ERR_BITSTREAM;
		a.length -= (size_t)(e + 1 - a.data);
		a.data = e + 1;
	}
	if (skip_bytes == -1)
		a.from_end = a.encoding == ENC_RAW;
	else if (skip_bytes > 0 && a.encoding != ENC_DEFLATE)
	{
		if (skip_bytes > (double)a.length)
			return NIFTI_ERR_BITSTREAM;
		a.data += (size_t)skip_bytes;
		a.length -= (size_t)skip_bytes;
	}
	else if (skip_bytes)
		return NIFTI_ERR_ENCODING;     /* (they are counted once inflated) */

	/* the axes of space: those with a direction, or a kind, or else all but a
	 * short one in front, which has the components */
	for (i = 0; i < a.axes && a.nb_spatial < 3; i++)
	{
		int is = has_directions ? isfinite(directions[i][0]) != 0 : has_kinds & 1 ? kinds[i] == 1 : kinds[i] != 2 && !(i == 0 && !has_kinds && a.axes >= 3 && a.size[0] >= 2 && a.size[0] <= 4);
		if (is)
			a.spatial[a.nb_spatial++] = i;
	}
	if (!a.nb_spatial)
		return NIFTI_ERR_BITSTREAM;
	a.parts = a.spatial[0] > 0;

	plain(v);
	for (j = 0; j < a.nb_spatial; j++)
	{
		const int s = a.spatial[j];
		double length = fabs(spacings[s]);
		if (has_directions)
		{
			const double *d = directions[s];
			length = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
			for (i = 0; i < 3; i++)
				v->m[i][j] = d[i] * sign[i];
		}
		v->spacing[j] = isfinite(length) && length > 0 ? length : 1;
	}
	if (has_directions)
		for (; j < 3; j++)
			v->m[0][j] = v->m[1][j] = v->m[2][j] = 0;
	return fetch(&a, v);
}

/* ------------------------------------------------------------------------- */
/* MetaImage                                                                 */
/* ------------------------------------------------------------------------- */

static int is_true(const char *s) { return lower(*s) == 't' || *s == '1' || lower(*s) == 'y'; }

static int meta_read(char *text, const unsigned char *data, size_t size, Volume *v)
{
	Array a;
	char *at = text, *line;
	double spacing[MAX_AXES], matrix[MAX_AXES * MAX_AXES], head = 0, channels = 1, slope = 1, offset = 0;
	int has_type = 0, has_end = 0, has_sizes = 0, nb_matrix = 0, dims = 0, i, j;

	memset(&a, 0, sizeof(a));
	for (i = 0; i < MAX_AXES; i++)
		spacing[i] = NAN;
	while (!has_end && (line = next_line(&at)))
	{
		char *value = strchr(line, '=');
		if (!value)
			continue;
		*value = 0;
		value = trim(value + 1);
		line = trim(line);
		if (same(line, "ObjectType"))
		{
			if (!same(value, "Image"))
				return NIFTI_ERR_NOT_NIFTI;
		}
		else if (same(line, "NDims"))
		{
			double d;
			if (numbers(value, &d, 1) != 1 || !(d >= 1 && d < MAX_AXES))
				return NIFTI_ERR_BITSTREAM;
			dims = (int)d;
		}
		else if (same(line, "DimSize"))
		{
			if (!dims || sizes(value, a.size + 1, dims) != dims)
				return NIFTI_ERR_BITSTREAM;
			has_sizes = 1;
		}
		else if (same(line, "ElementType"))
		{
			char *array = strstr(value, "_ARRAY");
			if (array)
				*array = 0;
			if (!find_type(meta_types, value, &a))
				return NIFTI_ERR_DATATYPE;
			has_type = 1;
		}
		else if (same(line, "ElementNumberOfChannels"))
			numbers(value, &channels, 1);
		else if (same(line, "BinaryDataByteOrderMSB") || same(line, "ElementByteOrderMSB"))
			a.big = is_true(value);
		else if (same(line, "BinaryData"))
		{
			if (!is_true(value))
				a.encoding = ENC_TEXT;
		}
		else if (same(line, "CompressedData"))
		{
			if (is_true(value))
				a.encoding = ENC_DEFLATE;
		}
		else if (same(line, "ElementSpacing") || (same(line, "ElementSize") && !isfinite(spacing[0])))
			numbers(value, spacing, MAX_AXES);
		else if (same(line, "TransformMatrix") || same(line, "Rotation") || same(line, "Orientation"))
			nb_matrix = numbers(value, matrix, MAX_AXES * MAX_AXES);
		else if (same(line, "HeaderSize"))
			numbers(value, &head, 1);
		else if (same(line, "ElementToIntensityFunctionSlope"))
			numbers(value, &slope, 1);
		else if (same(line, "ElementToIntensityFunctionOffset"))
			numbers(value, &offset, 1);
		else if (same(line, "ElementDataFile"))
		{
			if (!same(value, "LOCAL"))
				return NIFTI_ERR_DETACHED;
			has_end = 1;
		}
	}
	if (!has_end || !has_sizes || !has_type || !(channels >= 1 && channels <= 65536))
		return NIFTI_ERR_BITSTREAM;
	a.size[0] = (uint64_t)channels;
	a.axes = dims + 1;
	a.parts = channels > 1;
	a.nb_spatial = dims < 3 ? dims : 3;
	for (i = 0; i < 3; i++)
		a.spatial[i] = i + 1;
	a.data = data + (at - text);
	a.length = size - (size_t)(at - text);
	if (head == -1)
		a.from_end = a.encoding == ENC_RAW;
	else if (head > 0)
	{
		if (head > (double)a.length)
			return NIFTI_ERR_BITSTREAM;
		a.data += (size_t)head;
		a.length -= (size_t)head;
	}

	plain(v);
	if (isfinite(slope) && slope != 0 && isfinite(offset))
	{
		v->slope = slope;
		v->inter = offset;
	}
	for (i = 0; i < a.nb_spatial; i++)
		if (isfinite(spacing[i]) && spacing[i] != 0)
			v->spacing[i] = fabs(spacing[i]);
	/* a row per axis, towards the left, the back and the top */
	if (dims >= 2 && nb_matrix == dims * dims)
	{
		const int k = dims < 3 ? dims : 3;
		for (j = 0; j < k; j++)
			for (i = 0; i < k; i++)
				v->m[i][j] = matrix[j * dims + i] * (i < 2 ? -1 : 1);
	}
	return fetch(&a, v);
}

/* ------------------------------------------------------------------------- */
/* MRC                                                                       */
/* ------------------------------------------------------------------------- */

static uint32_t word(const unsigned char *p, int big)
{
	return big ? (uint32_t)p[0] << 24 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 8 | p[3]
	           : (uint32_t)p[3] << 24 | (uint32_t)p[2] << 16 | (uint32_t)p[1] << 8 | p[0];
}

static double real(const unsigned char *p, int big)
{
	uint32_t b = word(p, big);
	float f;
	memcpy(&f, &b, 4);
	return f;
}

/* The byte order that makes sense of the header; -1 if none does. */
static int mrc_order(const unsigned char *p, size_t size)
{
	int big;
	if (size < 224)
		return -1;
	for (big = 0; big < 2; big++)
	{
		const uint32_t mode = word(p + 12, big), c = word(p + 64, big), r = word(p + 68, big), s = word(p + 72, big);
		int i, ok = mode <= 6 || mode == 12 || mode == 16 || mode == 101;
		for (i = 0; i < 3; i++)
			ok = ok && word(p + 4 * i, big) >= 1 && word(p + 4 * i, big) <= 1 << 24;
		/* old programs leave the order of the axes at 0 */
		ok = ok && ((!c && !r && !s) || (c >= 1 && c <= 3 && r >= 1 && r <= 3 && s >= 1 && s <= 3 && c != r && r != s && c != s));
		if (ok)
			return big;
	}
	return -1;
}

static double half(uint32_t v)
{
	const int e = v >> 10 & 31, m = v & 1023;
	const double a = e == 31 ? (m ? NAN : INFINITY) : e ? ldexp(m + 1024, e - 25) : ldexp(m, -24);
	return v & 0x8000 ? -a : a;
}

static int mrc_read(const unsigned char *data, size_t size, Volume *v)
{
	const int big = mrc_order(data, size);
	uint32_t mode, extended, order[3], cells[3], group;
	uint64_t count;
	size_t at, n, i;
	int k, stack;

	if (big < 0 || size < MRC_HEADER)
		return NIFTI_ERR_BITSTREAM;
	plain(v);
	v->big = big;
	for (k = 0; k < 3; k++)
	{
		v->n[k] = word(data + 4 * k, big);
		cells[k] = word(data + 28 + 4 * k, big);
		order[k] = word(data + 64 + 4 * k, big);
		if (!order[k])
			order[k] = (uint32_t)k + 1;
	}
	mode = word(data + 12, big);
	group = word(data + 88, big);
	extended = word(data + 92, big);
	if (extended > size - MRC_HEADER)
		return NIFTI_ERR_BITSTREAM;
	at = MRC_HEADER + extended;

	/* a stack of pictures, or of volumes: the first one */
	stack = group == 0 && cells[2] == 1 && v->n[2] > 1;
	if (stack)
		v->n[2] = 1;
	else if (group >= 401 && group <= 630 && cells[2] >= 1 && cells[2] < v->n[2])
		v->n[2] = cells[2];

	/* x to the right, y and z upwards */
	memset(v->m, 0, sizeof(v->m));
	for (k = 0; k < 3; k++)
	{
		const uint32_t axis = order[k] - 1;
		const double cell = real(data + 40 + 4 * axis, big);
		v->m[axis][k] = axis ? 1 : -1;
		if (isfinite(cell) && cell > 0 && cells[axis] >= 1 && cells[axis] < 1u << 24)
			v->spacing[k] = cell / cells[axis];
	}
	v->forward = 1;

	n = 0;
	count = (uint64_t)v->n[0] * v->n[1];
	if (count > size || count * v->n[2] > (uint64_t)size * 2)
		return NIFTI_ERR_BITSTREAM;
	n = (size_t)(count * v->n[2]);
	if (n == 1)
		return NIFTI_ERR_EMPTY;
	switch (mode)
	{
	case 0:
	{
		/* signed since 2014; IMOD says it in its own way, and before that
		 * programs did not agree */
		const uint32_t version = word(data + 108, big);
		int is_signed = 1;
		if (word(data + 152, big) == 1146047817u)
			is_signed = word(data + 156, big) & 1;
		else if (version != 20140 && version != 20141)
			is_signed = !(real(data + 80, big) > 127 && real(data + 76, big) >= 0);
		v->kind = is_signed ? KIND_INT : KIND_UINT;
		v->bytes = 1;
		break;
	}
	case 1: v->kind = KIND_INT; v->bytes = 2; break;
	case 2: v->kind = KIND_FLOAT; v->bytes = 4; break;
	case 6: v->kind = KIND_UINT; v->bytes = 2; break;
	case 12: v->kind = KIND_FLOAT; v->bytes = 2; break;
	case 16: v->kind = KIND_RGB; v->bytes = 3; break;
	case 101: v->kind = KIND_UINT; v->bytes = 1; break;
	default: return NIFTI_ERR_DATATYPE;     /* 3 and 4: transforms */
	}
	if (mode == 101)
	{
		/* two values per byte, the low half first; a line starts on a byte */
		const size_t line = (v->n[0] + 1) / 2;
		if (n / v->n[0] > (size - at) / line)
			return NIFTI_ERR_BITSTREAM;
		v->owned = (unsigned char *)malloc(n);
		if (!v->owned)
			return NIFTI_ERR_MEMORY;
		for (i = 0; i < n; i++)
		{
			const size_t x = i % v->n[0];
			v->owned[i] = data[at + i / v->n[0] * line + x / 2] >> (x & 1 ? 4 : 0) & 15;
		}
		v->voxels = v->owned;
		return NIFTI_OK;
	}
	if (n > (size - at) / v->bytes)
		return NIFTI_ERR_BITSTREAM;
	v->voxels = data + at;
	if (mode == 12)
	{
		if (n > SIZE_MAX / 4)
			return NIFTI_ERR_MEMORY;
		v->owned = (unsigned char *)malloc(n * 4);
		if (!v->owned)
			return NIFTI_ERR_MEMORY;
		for (i = 0; i < n; i++)
		{
			const unsigned char *p = data + at + i * 2;
			const float f = (float)half(big ? (uint32_t)p[0] << 8 | p[1] : (uint32_t)p[1] << 8 | p[0]);
			memcpy(v->owned + i * 4, &f, 4);
		}
		v->voxels = v->owned;
		v->bytes = 4;
		v->big = !little_machine();
	}
	return NIFTI_OK;
}

/* ------------------------------------------------------------------------- */

static int is_nrrd(const unsigned char *p, size_t size)
{
	return size >= 9 && !memcmp(p, "NRRD000", 7) && p[7] >= '1' && p[7] <= '9' && (p[8] == '\n' || p[8] == '\r');
}

static int is_meta(const unsigned char *p, size_t size)
{
	size_t i = 0, n = 0;
	static const char *const first[] = {"ObjectType", "NDims", "Comment"};
	int k;
	if (size > 512)
		size = 512;
	for (k = 0; k < 3; k++)
	{
		n = strlen(first[k]);
		if (size > n + 2 && !memcmp(p, first[k], n))
		{
			for (i = n; i < size && (p[i] == ' ' || p[i] == '\t'); i++)
				;
			return i < size && p[i] == '=';
		}
	}
	return 0;
}

int volume_probe(const unsigned char *data, size_t size)
{
	if (is_nrrd(data, size) || is_meta(data, size))
		return 1;
	if (size >= 224 && mrc_order(data, size) >= 0)
		return !memcmp(data + 208, "MAP", 3) ? 1 : -1;
	return 0;
}

int volume_open(const unsigned char *data, size_t size, Volume *v)
{
	const int nrrd = is_nrrd(data, size);
	char *text;
	int err;
	memset(v, 0, sizeof(*v));
	if (!nrrd && !is_meta(data, size))
		return size >= 224 && mrc_order(data, size) >= 0 ? mrc_read(data, size, v) : NIFTI_ERR_NOT_NIFTI;
	text = copy_header(data, size);
	if (!text)
		return NIFTI_ERR_MEMORY;
	err = nrrd ? nrrd_read(text, data, size, v) : meta_read(text, data, size, v);
	free(text);
	return err;
}
