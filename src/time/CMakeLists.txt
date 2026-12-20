add_library(cfd_time STATIC src/Time.cpp src/CrossTime.cpp)
target_include_directories(cfd_time PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_time PUBLIC cfd_physics cfd_mesh)
