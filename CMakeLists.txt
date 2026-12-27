cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

# Hidden symbols: the mesh_*.c files are in several modules of the same page.
add_definitions(-fpic -fvisibility=hidden)

SET(MESHSTEP_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dmx_step.c
        ${CMAKE_CURRENT_SOURCE_DIR}/mesh_core.c
        ${CMAKE_CURRENT_SOURCE_DIR}/mesh_chunk.c
        ${CMAKE_CURRENT_SOURCE_DIR}/mesh_step.c
        ${CMAKE_CURRENT_SOURCE_DIR}/face.c
        ${CMAKE_CURRENT_SOURCE_DIR}/geom.c
        ${CMAKE_CURRENT_SOURCE_DIR}/cdt.c
        ${CMAKE_CURRENT_SOURCE_DIR}/p21.c
)

SET(MESHSTEP_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(meshstep
        "${MESHSTEP_SRC}"
        ""
        []
        ""
        "${MESHSTEP_INC}"
        ""
        "1")
