add_library(cfd_physics STATIC src/Physics.cpp)
target_include_directories(cfd_physics PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
