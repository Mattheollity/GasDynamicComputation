add_library(cfd_filesystem STATIC src/Filesystem.cpp)
target_include_directories(cfd_filesystem PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
