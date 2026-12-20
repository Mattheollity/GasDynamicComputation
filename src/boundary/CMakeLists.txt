add_library(cfd_boundary STATIC
    src/OutflowBoundary.cpp
    src/PeriodicBoundary.cpp
    src/ReflectBoundary.cpp
)
target_include_directories(cfd_boundary PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_boundary PUBLIC cfd_physics cfd_mesh)
