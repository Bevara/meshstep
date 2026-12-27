/*
 *			GPAC - Multimedia Framework C SDK
 *
 *  This file is part of GPAC / STEP reader filter.
 *
 *  It reads the model and passes it on, in memory, to the filter that draws it
 *  (mesh3d). The reader (the other files) has no GPAC dependency, see mesh.h.
 */

#include <gpac/filters.h>
#include <gpac/constants.h>
#include <stdlib.h>
#include <string.h>

#include "mesh_reader.h"

typedef struct
{
	GF_FilterPid *ipid, *opid;
	Bool done;
} GF_MeshDmxCtx;

static GF_Err stepdmx_configure_pid(GF_Filter *filter, GF_FilterPid *pid, Bool is_remove)
{
	GF_MeshDmxCtx *ctx = (GF_MeshDmxCtx *)gf_filter_get_udta(filter);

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
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_STREAM_TYPE, &PROP_UINT(GF_STREAM_FILE));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_FILE_EXT, &PROP_STRING(MESH_STREAM_EXT));
	gf_filter_pid_set_property(ctx->opid, GF_PROP_PID_MIME, &PROP_STRING(MESH_STREAM_MIME));
	return GF_OK;
}

static Bool stepdmx_process_event(GF_Filter *filter, const GF_FilterEvent *evt)
{
	return GF_FALSE;
}

static void free_chunk(GF_Filter *filter, GF_FilterPid *pid, GF_FilterPacket *pck)
{
	u32 size;
	free((void *)gf_filter_pck_get_data(pck, &size));
}

/* The arrays of the model become the packets, without a copy. */
static GF_Err send_mesh(GF_MeshDmxCtx *ctx, Mesh *m)
{
	MeshPack pack;
	const void *data;
	size_t size;
	void **owner;
	u32 i;
	GF_Err e = mesh_pack(m, &pack) == MESH_OK ? GF_OK : GF_OUT_OF_MEM;
	for (i = 0; !e && mesh_pack_chunk(m, &pack, i, &data, &size, &owner); i++)
	{
		GF_FilterPacket *dst;
		if (!size)
			continue;
		if (owner)
			dst = gf_filter_pck_new_shared(ctx->opid, data, (u32)size, free_chunk);
		else
		{
			u8 *out;
			dst = gf_filter_pck_new_alloc(ctx->opid, (u32)size, &out);
			if (dst)
				memcpy(out, data, size);
		}
		if (!dst)
		{
			e = GF_OUT_OF_MEM;
			break;
		}
		if (owner)
			*owner = NULL;
		gf_filter_pck_set_framing(dst, GF_TRUE, GF_TRUE);
		gf_filter_pck_set_sap(dst, GF_FILTER_SAP_1);
		e = gf_filter_pck_send(dst);
	}
	free(pack.pictures);
	return e;
}

static GF_Err stepdmx_process(GF_Filter *filter)
{
	GF_FilterPacket *pck;
	const u8 *data;
	const char *why;
	u32 size;
	Mesh m;
	int res;
	GF_Err e;
	GF_MeshDmxCtx *ctx = (GF_MeshDmxCtx *)gf_filter_get_udta(filter);

	if (ctx->done)
		return GF_EOS;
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

	ctx->done = GF_TRUE;
	res = mesh_init(&m);
	if (res == MESH_OK)
		res = mesh_read(&m, data, size);
	gf_filter_pid_drop_packet(ctx->ipid);
	if (res == MESH_OK)
	{
		e = send_mesh(ctx, &m);
		mesh_release(&m);
		gf_filter_pid_set_eos(ctx->opid);
		return e ? e : GF_EOS;
	}
	mesh_release(&m);
	why = res == MESH_ERR_MEMORY ? "Not enough memory" :
	      res == MESH_ERR_VARIANT ? "Unsupported variant of this format" :
	      res == MESH_ERR_EXTERNAL ? "The data of this model are in other files" :
	      res == MESH_ERR_EMPTY ? "Nothing to draw in this file" : "Truncated or malformed file";
	GF_LOG(GF_LOG_ERROR, GF_LOG_CONTAINER, ("[StepDmx] %s\n", why));
	gf_filter_pid_set_eos(ctx->opid);
	return res == MESH_ERR_MEMORY ? GF_OUT_OF_MEM :
	       res == MESH_ERR_VARIANT || res == MESH_ERR_EXTERNAL ? GF_NOT_SUPPORTED : GF_NON_COMPLIANT_BITSTREAM;
}

/* No MIME type here: a filter that has some is only given the files that come with
 * one of them, and web servers have types of their own for these. */
static const GF_FilterCapability StepDmxCaps[] =
	{
		CAP_UINT(GF_CAPS_INPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
		CAP_STRING(GF_CAPS_INPUT, GF_PROP_PID_FILE_EXT, "stp|step|p21"),
		CAP_UINT(GF_CAPS_OUTPUT, GF_PROP_PID_STREAM_TYPE, GF_STREAM_FILE),
};

GF_FilterRegister StepDmxRegister = {
	.name = "stepdmx",
	GF_FS_SET_DESCRIPTION("STEP reader")
		GF_FS_SET_HELP("This filter reads the 3D models of STEP files (ISO 10303), turns their exact surfaces into triangles and passes them on to mesh3d, which draws them as a picture or as an interactive scene.")
			.private_size = sizeof(GF_MeshDmxCtx),
	.flags = GF_FS_REG_HIDE_WEIGHT,
	SETCAPS(StepDmxCaps),
	.configure_pid = stepdmx_configure_pid,
	.process = stepdmx_process,
	.process_event = stepdmx_process_event,
};

const GF_FilterRegister *EMSCRIPTEN_KEEPALIVE stepdmx_register(GF_FilterSession *session)
{
	return &StepDmxRegister;
}

#include "filter_register.h"
__attribute__((constructor))
void register_stepdmx(void)
{
	gf_filter_auto_register("stepdmx", stepdmx_register);
}
