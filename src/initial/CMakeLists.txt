add_library(cfd_initial STATIC src/Initial.cpp)
target_include_directories(cfd_initial PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_initial PUBLIC cfd_physics)
