add_library(cfd_cfdtoolkit STATIC src/SimulationInitializer.cpp src/SimulationOutput.cpp src/Reference.cpp src/CFDToolkit.cpp)
target_include_directories(cfd_cfdtoolkit PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_cfdtoolkit PUBLIC cfd_physics cfd_mesh cfd_riemann cfd_schemes cfd_initial cfd_boundary cfd_parallel cfd_io)
