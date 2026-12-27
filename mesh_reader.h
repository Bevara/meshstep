/*
 *  What this filter reads - called by dmx_step.c.
 */

#ifndef _MESH_READER_H_
#define _MESH_READER_H_

#include "mesh.h"

/* m has been through mesh_init(), and is to be freed whatever the result. */
int mesh_read(Mesh *m, const unsigned char *data, size_t size);

#endif
