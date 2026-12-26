cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

add_definitions(-fpic)

SET(NIFTI_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dec_nifti.c
        ${CMAKE_CURRENT_SOURCE_DIR}/nifti_draw.c
        ${CMAKE_CURRENT_SOURCE_DIR}/volume_read.c
)

# No third-party archive: the volumes are read in nifti_draw.c and
# volume_read.c. zlib (emscripten's port) inflates those that are compressed.
SET(NIFTI_LIBS)

SET(NIFTI_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(nifti
        "${NIFTI_SRC}"
        "${NIFTI_LIBS}"
        []
        ""
        "${NIFTI_INC}"
        "-s USE_ZLIB=1 -lz"
        "1")
