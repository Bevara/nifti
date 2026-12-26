/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / NIfTI filter: NIfTI-1 and NIfTI-2 medical
 *  volumes, drawn as one picture.
 *
 *  The reader (nifti_draw.c) has no GPAC dependency, see nifti_draw.h.
 *
 *  A compressed volume is named x.nii.gz: GPAC takes "nii.gz" for its
 *  extension, not "gz". A name in .gz alone is taken only if the first bytes,
 *  once inflated, are those of a NIfTI header.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>

#include "nifti_draw.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
} GF_NiftiDecCtx;

/* .mrcs and .map are MRC too; many old ones have nothing in them that says so. */
#define NIFTI_EXTENSIONS "nii|nii.gz|nrrd|mha|mrc|mrcs|mrc.gz|map|map.gz|ccp4|rec"

/* Announced before the file is read, then corrected: the graph is resolved
 * from the size and the pixel format. */
#define DEFAULT_WIDTH 1024
#define DEFAULT_HEIGHT 384

static void niftidec_set_size(GF_FilterPid *opid, u32 width, u32 height)
{
	gf_filter_pid_set_property(opid, GF_PROP_PID_WIDTH, &PROP_UINT(width));
	gf_filter_pid_set_property(opid, GF_PROP_PID_HEIGHT, &PROP_UINT(height));
	gf_filter_pid_set_property(opid, GF_PROP_PID_STRIDE, &PROP_UINT(width * 3));
}

static GF_Err niftidec_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_NiftiDecCtx *ctx = (GF_NiftiDecCtx *)gf_filter_get_udta(filter);

	if (is_remove)
	{
		if (ctx->opid)
		{
			gf_filter_pid_remove(ctx->opid);
			ctx->opid = NULL;
		}
		ctx->ipid = NULL;
		return GF_OK;
	}
	if (!gf_filter_pid_check_caps(pid))
		return GF_NOT_SUPPORTED;

	ctx->ipid = pid;
	gf_filter_pid_set_framing_mode(pid, GF_TRUE);

	if (!ctx->opid)
		ctx->opid = gf_filter_pid_new(filter);

	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_VISUAL));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_CODECID, &PROP_UINT(GF_CODECID_RAW));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_PIXFMT, &PROP_UINT(GF_PIXEL_RGB));
	niftidec_set_size(ctx->opid, DEFAULT_WIDTH, DEFAULT_HEIGHT);

	return GF_OK;
}

static GF_Err niftidec_error(int err)
{
	switch (err)
	{
	case NIFTI_ERR_MEMORY:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] Not enough memory for this volume\n"));
		return GF_OUT_OF_MEM;
	case NIFTI_ERR_NOT_NIFTI:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] Not a NIfTI, NRRD, MetaImage or MRC file (ANALYZE 7.5 is not read)\n"));
		return GF_NOT_SUPPORTED;
	case NIFTI_ERR_DETACHED:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] The voxels of this header are in another file: a single .nii, .nrrd or .mha holds both\n"));
		return GF_NOT_SUPPORTED;
	case NIFTI_ERR_DATATYPE:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] Complex, 128-bit and 1-bit voxels, and blocks, are not supported\n"));
		return GF_NOT_SUPPORTED;
	case NIFTI_ERR_EMPTY:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] A single voxel per volume: nothing to draw\n"));
		return GF_NOT_SUPPORTED;
	case NIFTI_ERR_ENCODING:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] These voxels are compressed in a way that is not read (bzip2)\n"));
		return GF_NOT_SUPPORTED;
	default:
		GF_LOG(GF_LOG_ERROR, GF_LOG_CODEC, ("[NiftiDec] Truncated or damaged file\n"));
		return GF_NON_COMPLIANT_BITSTREAM;
	}
}

static GF_Err niftidec_process(GF_Filter *filter)
{
	GF_FilterPacket *pck, *dst_pck = NULL;
	NiftiImage *img = NULL;
	const u8 *data;
	u8 *output;
	u32 size;
	unsigned int width = 0, height = 0;
	int err;
	GF_NiftiDecCtx *ctx = (GF_NiftiDecCtx *)gf_filter_get_udta(filter);

	pck = gf_filter_pid_get_packet(ctx->ipid);
	if (!pck)
	{
		if (gf_filter_pid_is_eos(ctx->ipid))
		{
			gf_filter_pid_set_eos(ctx->opid);
			return GF_EOS;
		}
		return GF_OK;
	}
	data = gf_filter_pck_get_data(pck, &size);
	if (!data)
	{
		gf_filter_pid_drop_packet(ctx->ipid);
		return GF_IO_ERR;
	}

	err = nifti_open(data, size, &img, &width, &height);
	if (err == NIFTI_OK)
	{
		niftidec_set_size(ctx->opid, width, height);
		dst_pck = gf_filter_pck_new_alloc(ctx->opid, width * height * 3, &output);
		err = dst_pck ? nifti_draw(img, output) : NIFTI_ERR_MEMORY;
	}
	/* The volume may point into the packet. */
	nifti_close(img);
	gf_filter_pid_drop_packet(ctx->ipid);
	if (err != NIFTI_OK)
	{
		if (dst_pck)
			gf_filter_pck_discard(dst_pck);
		return niftidec_error(err);
	}

	gf_filter_pck_set_cts(dst_pck, 0);
	gf_filter_pck_set_sap(dst_pck, GF_FILTER_SAP_1);
	gf_filter_pck_send(dst_pck);

	gf_filter_pid_set_eos(ctx->opid);
	return GF_EOS;
}

/* Servers send .nii.gz as application/gzip, which GPAC then prefers to the
 * extension, and which is no reason to take a file: its first bytes are. */
static const char *niftidec_probe_data(const u8 *data, u32 size, GF_FilterProbeScore *score)
{
	int res = nifti_probe(data, size);
	if (res > 0)
	{
		*score = GF_FPROBE_SUPPORTED;
		return "image/x-nifti";
	}
	if (res < 0)
	{
		*score = GF_FPROBE_EXT_MATCH;
		return NIFTI_EXTENSIONS;
	}
	*score = GF_FPROBE_NOT_SUPPORTED;
	return NULL;
}

static const GF_FilterCapability NiftiDecCaps[] =
	{
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, NIFTI_EXTENSIONS),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_MIME, "image/x-nifti|application/x-nifti|image/nii"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_VISUAL),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_CODECID, GF_CODECID_RAW),
};

GF_FilterRegister NiftiDecoderRegister = {
	.name = "niftidec",
	GF_FS_SET_DESCRIPTION("Medical and microscopy volume viewer (NIfTI, NRRD, MetaImage, MRC)")
		GF_FS_SET_HELP("This filter draws the volumes of NIfTI (.nii, .nii.gz), NRRD, MetaImage (.mha) and MRC (.mrc, .map) as one picture: the middle axial, coronal and sagittal slices side by side, in radiological convention (the patient's right is on the left), or the only slice of a flat file. Of a series, the first volume is shown. Not for diagnosis.")
			.private_size = sizeof(GF_NiftiDecCtx),
	SETCAPS(NiftiDecCaps),
	.configure_pid = niftidec_configure_pid,
	.process = niftidec_process,
	.probe_data = niftidec_probe_data,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE niftidec_register(GF_FilterSession *session)
{
	return &NiftiDecoderRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_niftidec(void) {
    gf_filter_auto_register("niftidec", niftidec_register);
}
