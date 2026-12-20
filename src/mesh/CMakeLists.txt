add_library(cfd_mesh STATIC src/Mesh.cpp src/RegularMesh.cpp)
target_include_directories(cfd_mesh PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
