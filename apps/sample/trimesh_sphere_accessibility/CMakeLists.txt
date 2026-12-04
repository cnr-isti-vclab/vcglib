cmake_minimum_required(VERSION 3.13)
project(trimesh_sphere_accessibility)

if (VCG_HEADER_ONLY)
	set(SOURCES
		trimesh_sphere_accessibility.cpp)
endif()

add_executable(trimesh_sphere_accessibility
    ${VCG_INCLUDE_DIRS}/wrap/ply/plylib.cpp
	${SOURCES})

target_link_libraries(
	trimesh_sphere_accessibility
	PUBLIC
		vcglib
	)
