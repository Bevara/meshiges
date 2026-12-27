cmake_minimum_required(VERSION 3.7)
project(Filters)

include(filters.cmake)

# Hidden symbols: other modules of the same page may have the same names.
add_definitions(-fpic -fvisibility=hidden)

SET(MESHIGES_SRC
        ${CMAKE_CURRENT_SOURCE_DIR}/dmx_iges.c
        ${CMAKE_CURRENT_SOURCE_DIR}/iges.c
        ${CMAKE_CURRENT_SOURCE_DIR}/text.c
)

SET(MESHIGES_INC
        ${CMAKE_CURRENT_SOURCE_DIR}
        ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_filter(meshiges
        "${MESHIGES_SRC}"
        ""
        []
        ""
        "${MESHIGES_INC}"
        ""
        "1")
