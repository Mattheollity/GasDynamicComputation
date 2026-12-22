add_library(cfd_riemann STATIC src/ExactRiemann.cpp src/HLLRiemann.cpp src/HLLCRiemann.cpp src/RoeRiemann.cpp src/OsherRiemann.cpp)
target_include_directories(cfd_riemann PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(cfd_riemann PUBLIC cfd_physics)
