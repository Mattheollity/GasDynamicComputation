add_executable(mesh_inheritance mesh_inheritance.cpp)
target_link_libraries(mesh_inheritance PRIVATE cfd_mesh)
add_test(NAME mesh_inheritance COMMAND mesh_inheritance)
add_executable(scheme_architecture scheme_architecture.cpp)
target_link_libraries(scheme_architecture PRIVATE cfd_cfdtoolkit)
add_test(NAME scheme_architecture COMMAND scheme_architecture)
add_test(NAME cli_cases COMMAND cfdtoolkit cases)
add_test(NAME cli_validation COMMAND cfdtoolkit validate --config ${PROJECT_SOURCE_DIR}/examples/sod.json)
add_test(NAME cli_godunov COMMAND cfdtoolkit run --case toro1 --scheme godunov --cells 50 --end 0.01 --output ${CMAKE_CURRENT_BINARY_DIR}/godunov)
add_test(NAME cli_gk COMMAND cfdtoolkit run --case toro1 --scheme gk --cells 50 --end 0.01 --output ${CMAKE_CURRENT_BINARY_DIR}/gk)
add_test(NAME cli_gkr COMMAND cfdtoolkit run --case toro1 --scheme gkr --cells 50 --end 0.01 --output ${CMAKE_CURRENT_BINARY_DIR}/gkr)
add_test(NAME cli_cross COMMAND cfdtoolkit run --case toro1 --scheme vnr --cells 50 --end 0.01 --output ${CMAKE_CURRENT_BINARY_DIR}/cross)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME task_workflow COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/task_workflow.py
        $<TARGET_FILE:cfdtoolkit> ${PROJECT_SOURCE_DIR}/examples/task)
endif()
foreach(method IN ITEMS eno weno limited maccormack)
    add_test(NAME cli_${method} COMMAND cfdtoolkit run --case toro1 --scheme ${method}
        --solver hll --cells 50 --cfl 0.2 --end 0.01
        --output ${CMAKE_CURRENT_BINARY_DIR}/${method})
endforeach()

if(Python3_Interpreter_FOUND)
    add_test(NAME numerical_regression COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/numerical_regression.py
        $<TARGET_FILE:cfdtoolkit> ${PROJECT_SOURCE_DIR}/examples/task)
endif()

if(Python3_Interpreter_FOUND)
    add_test(NAME exam_contract COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/exam_contract.py
        $<TARGET_FILE:cfdtoolkit> ${PROJECT_SOURCE_DIR}/inputs)
endif()

add_executable(high_order_test high_order.cpp)
target_link_libraries(high_order_test PRIVATE cfd_schemes)
add_test(NAME high_order_formulas COMMAND high_order_test)
if(Python3_Interpreter_FOUND)
    add_test(NAME exam_positive COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/exam_positive.py
        $<TARGET_FILE:cfdtoolkit> ${PROJECT_SOURCE_DIR}/inputs)
endif()


add_executable(exact_riemann_test exact_riemann.cpp)
target_link_libraries(exact_riemann_test PRIVATE cfd_riemann)
add_test(NAME exact_riemann_all_toro COMMAND exact_riemann_test)
