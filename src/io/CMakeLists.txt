add_library(cfd_io STATIC src/JsonParser.cpp src/IO.cpp src/TaskConfig.cpp src/ExamConfig.cpp)
target_include_directories(cfd_io PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_io PUBLIC cfd_physics cfd_mesh cfd_filesystem cfd_schemes)
