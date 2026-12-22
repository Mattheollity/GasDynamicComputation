add_library(cfd_cfdtoolkit STATIC src/SimulationInitializer.cpp src/SimulationOutput.cpp src/Reference.cpp src/CFDToolkit.cpp src/ScalarRun.cpp)
target_include_directories(cfd_cfdtoolkit PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_cfdtoolkit PUBLIC cfd_physics cfd_mesh cfd_riemann cfd_schemes cfd_initial cfd_boundary cfd_parallel cfd_io)

# Build provenance for exam result directories.
execute_process(COMMAND git rev-parse --short HEAD
    WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
    OUTPUT_VARIABLE CFD_GIT_COMMIT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
if(NOT CFD_GIT_COMMIT)
    set(CFD_GIT_COMMIT "unknown")
endif()
string(TOUPPER "${CMAKE_BUILD_TYPE}" CFD_BUILD_TYPE_UPPER)
target_compile_definitions(cfd_cfdtoolkit PRIVATE
    CFD_GIT_COMMIT="${CFD_GIT_COMMIT}"
    CFD_COMPILER="${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}"
    CFD_BUILD_FLAGS="${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${CFD_BUILD_TYPE_UPPER}} -Wall -Wextra -Wpedantic")
