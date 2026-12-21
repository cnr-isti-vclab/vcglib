cmake_minimum_required(VERSION 3.13)
project(trimesh_core_split)

if (VCG_HEADER_ONLY)
	set(SOURCES
		trimesh_core_split.cpp
		${VCG_INCLUDE_DIRS}/wrap/ply/plylib.cpp)
endif()

add_executable(trimesh_core_split
	${SOURCES})

target_link_libraries(
	trimesh_core_split
	PUBLIC
		vcglib
	)

