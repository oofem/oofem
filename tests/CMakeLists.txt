# tests/regression/CMakeLists.txt

# Ensure CTest is enabled
include(CTest)

# Find Python if some regression tests use Python scripts
find_package(Python3 COMPONENTS Interpreter)

if(USE_OOFEM_EXE)
set (oofem_REGRESSION_TEST_DIR "${oofem_SOURCE_DIR}/tests/regression")
set (oofem_BENCHMARK_DIR "${oofem_REGRESSION_TEST_DIR}/benchmark")
set (oofem_cmd $<TARGET_FILE:oofem>)
#file(TO_CMAKE_PATH "${oofem_TEST_DIR}/valgrind.supp" MEMORYCHECK_SUPPRESSIONS_FILE)
#set (CTEST_MEMORYCHECK_SUPPRESSIONS_FILE ${oofem_TEST_DIR}/tests/valgrind.supp)

if (USE_MPI_PARALLEL)
    set (test_rel_dir "tests/regression/partests")
    set (test_dir "${oofem_SOURCE_DIR}/${test_rel_dir}")
    file (GLOB parallel_tests RELATIVE "${test_dir}" "${test_dir}/*/")
    foreach (case ${parallel_tests})
        file (GLOB files "${test_dir}/${case}/${case}.oofem.in.*")
        list (LENGTH files num_files)
        add_test (NAME "${test_rel_dir}/${case}" WORKING_DIRECTORY ${test_dir}/${case} COMMAND "mpirun" "--oversubscribe" "-np" ${num_files} ${oofem_cmd} "-p" "-f" ${case}.oofem.in "-ksp_type" "cg")
    endforeach (case)
    # partest_brazil_2d_nl7 requires more time on testing server than default 1500
    set_tests_properties(${test_rel_dir}/brazil_2d_nl7 PROPERTIES TIMEOUT 2500)
endif ()

set (oofem_cmd $<TARGET_FILE:oofem> -Werror)
set (oofem_bare_cmd $<TARGET_FILE:oofem>)
function(oofem_regression_ctest dir label)
    cmake_parse_arguments(PARSE_ARGS "" "" "EXCLUDE;BARE_CMD" ${ARGN})

    # discover tests
    set (test_rel_dir "tests/regression")
    file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}/*.in")
    if(PARSE_ARGS_EXCLUDE)
        list(REMOVE_ITEM gg ${PARSE_ARGS_EXCLUDE})
    endif()
    foreach(case ${gg})
        set(current_cmd ${oofem_cmd})
        list(FIND PARSE_ARGS_BARE_CMD ${case} is_bare)
        if (is_bare GREATER -1)
            set(current_cmd ${oofem_bare_cmd})
        endif()
        add_test(NAME "${test_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
        set_tests_properties("${test_rel_dir}/${dir}/${case}" PROPERTIES LABELS ${label})
    endforeach(case)

    # discover benchmarks
    set (benchmark_rel_dir "tests/regression/benchmark")
    file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${benchmark_rel_dir}/${dir}" "${oofem_BENCHMARK_DIR}/${dir}/*.in")
    if(PARSE_ARGS_EXCLUDE)
        list(REMOVE_ITEM gg ${PARSE_ARGS_EXCLUDE})
    endif()
    foreach(case ${gg})
        set(current_cmd ${oofem_cmd})
        list(FIND PARSE_ARGS_BARE_CMD ${case} is_bare)
        if (is_bare GREATER -1)
            set(current_cmd ${oofem_bare_cmd})
        endif()
        add_test(NAME "${benchmark_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${benchmark_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
        set_tests_properties("${benchmark_rel_dir}/${dir}/${case}" PROPERTIES LABELS "${label};benchmark")
    endforeach(case)
    

    # repeat inside xml/ for both tests and benchmarks, if XML is enabled
    if(USE_XML)
        set (test_rel_dir "tests/regression")
        file(GLOB gg RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" "${oofem_REGRESSION_TEST_DIR}/${dir}/*.xml")
        set(xml_exclusions "")
        if(PARSE_ARGS_EXCLUDE)
            foreach(ex ${PARSE_ARGS_EXCLUDE})
                string(REPLACE ".in" ".xml" ex_xml ${ex})
                list(APPEND xml_exclusions ${ex_xml})
            endforeach()
            list(REMOVE_ITEM gg ${xml_exclusions})
        endif()
        set(xml_bare_cmd "")
        if(PARSE_ARGS_BARE_CMD)
            foreach(ex ${PARSE_ARGS_BARE_CMD})
                string(REPLACE ".in" ".xml" ex_xml ${ex})
                list(APPEND xml_bare_cmd ${ex_xml})
            endforeach()
        endif()
        foreach(case ${gg})
            # skip subproblems; they could be called something else than *.xml but then DataReader would not detect XML correctly
            if(${case} MATCHES "\\.(fragment|frag)\\.xml$")
                continue()
            endif()
            set(current_cmd ${oofem_cmd})
            list(FIND xml_bare_cmd ${case} is_bare)
            if (is_bare GREATER -1)
                set(current_cmd ${oofem_bare_cmd})
            endif()
            add_test(NAME "${test_rel_dir}/${dir}/${case}" WORKING_DIRECTORY "${oofem_SOURCE_DIR}/${test_rel_dir}/${dir}" COMMAND ${current_cmd} "-f" ${case})
            set_tests_properties("${test_rel_dir}/${dir}/${case}" PROPERTIES LABELS ${label})
        endforeach(case)
    endif()
endfunction()

function(add_oofem_benchmarks dir wildcard)
endfunction()

# Sequential test cases
if (USE_SM)
    oofem_regression_ctest(sm "sm" BARE_CMD "adapt02.in" EXCLUDE "jsonoutput01.in" "jsonexport01.in")
    oofem_regression_ctest(sm/NAFEMS "sm")
    if (USE_PETSC)
        # PETSc-only inputs live below the general SM directory so builds
        # without PETSc do not discover solvers and matrix types they lack.
        oofem_regression_ctest(sm/petsc "sm")
    endif()
    # likewise the inputs of the optional linear solvers (benchmark cubes checked against skyline)
    if (USE_ONEAPI OR USE_INTEL_MKL_PARDISO)
        oofem_regression_ctest(sm/pardiso "sm")
    endif()
    if (USE_MUMPS)
        oofem_regression_ctest(sm/mumps "sm")
    endif()
    if (USE_AMGCL)
        oofem_regression_ctest(sm/amgcl "sm")
    endif()


    if (NOT WIN32)
        message(STATUS "Identifying workflow tests for SM module 2")

        set (test_rel_dir "tests/regression/sm")
        file (GLOB sm_tests RELATIVE "${oofem_SOURCE_DIR}/${test_rel_dir}" "${oofem_SOURCE_DIR}/${test_rel_dir}/*.sh")
        foreach (case ${sm_tests})
            add_test (NAME "${test_rel_dir}/${case}" WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir} COMMAND bash ${case} ${oofem_cmd})
            set_tests_properties("${test_rel_dir}/${case}" PROPERTIES LABELS "workflow")
        endforeach (case)

        # Structured output (jsonoutput module): run the analysis (checked by errorcheck as usual)
        # and compare the JSON Lines output with the standard text output
        find_package(Python3 COMPONENTS Interpreter QUIET)
        if (Python3_Interpreter_FOUND)
            add_test (NAME "${test_rel_dir}/jsonoutput01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f jsonoutput01.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py jsonoutput01.out.m0.jsonl jsonoutput01.out")
            set_tests_properties("${test_rel_dir}/jsonoutput01.in" PROPERTIES LABELS "sm")
            add_test (NAME "${test_rel_dir}/jsonexport01.in"
                      WORKING_DIRECTORY ${oofem_SOURCE_DIR}/${test_rel_dir}
                      COMMAND bash -c "$<TARGET_FILE:oofem> -Werror -f jsonexport01.in && ${Python3_EXECUTABLE} -I ${oofem_SOURCE_DIR}/tools/jsonl_check.py --subset jsonexport01.out.m0.jsonl jsonexport01.out")
            set_tests_properties("${test_rel_dir}/jsonexport01.in" PROPERTIES LABELS "sm")
        endif ()
    endif()
endif ()


if (USE_FM)
    oofem_regression_ctest(fm "fm")
endif()

if (USE_TM)
    oofem_regression_ctest(tm "tm")
endif()

if (USE_AM)
    oofem_regression_ctest(am "am")
endif()

if (USE_LM)
    oofem_regression_ctest(lm "lm")
endif()

if (USE_TM AND USE_SM)
    oofem_regression_ctest(tmsm "tmsm")
endif()

if (USE_TM AND USE_FM)
    oofem_regression_ctest(tmfm "tmfm")
endif()

if (USE_TM AND USE_CEMHYD)
    oofem_regression_ctest(tmcemhyd "tmcemhyd")
endif()

if (USE_FM AND USE_SM AND USE_PFEM)
    oofem_regression_ctest(fmpfem "fmpfem")
endif()

if (USE_SM AND USE_MFRONT)
    oofem_regression_ctest(smmfront "smmfront")
endif()

if (USE_SM AND USE_PYTHON_EXTENSION)
    oofem_regression_ctest(sm/python "sm/python")
endif()

if (USE_MPM)
    # mpms_err_* are negative tests: they are expected to fail, and to say why. mpms_warn_* are
    # expected to succeed but to emit a diagnostic, which the suite's -Werror would otherwise
    # promote to a failure. Both are registered separately, below.
    oofem_regression_ctest(mpm "mpm" EXCLUDE mpms_err_dualto.in mpms_warn_dofquantity.in)
    # the optional direct solvers on an unsymmetric (thermo-mechanical) matrix
    if (USE_ONEAPI OR USE_INTEL_MKL_PARDISO)
        oofem_regression_ctest(mpm/pardiso "mpm")
    endif()
    if (USE_MUMPS)
        oofem_regression_ctest(mpm/mumps "mpm")
    endif()

    # Run through a pipe: the solver reports the error by throwing, which reaches ctest as a
    # crashed subprocess and would be judged a failure before PASS_REGULAR_EXPRESSION is consulted.
    # Piping makes the test's exit status that of the grep, i.e. "did it say the right thing".
    if (UNIX)
        add_test(NAME "tests/regression/mpm/mpms_err_dualto.in"
                 WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/mpm"
                 COMMAND bash -c "$<TARGET_FILE:oofem> -f mpms_err_dualto.in 2>&1 | grep -q 'supplied by more than one unknown'")
        set_tests_properties("tests/regression/mpm/mpms_err_dualto.in" PROPERTIES LABELS mpm)

        # This one must both run to completion and warn, so the pipeline checks the message and
        # PASS_REGULAR_EXPRESSION alone would not be enough. Run bare: with -Werror the warning
        # this deck exists to produce would abort it.
        add_test(NAME "tests/regression/mpm/mpms_warn_dofquantity.in"
                 WORKING_DIRECTORY "${oofem_SOURCE_DIR}/tests/regression/mpm"
                 COMMAND bash -c "$<TARGET_FILE:oofem> -f mpms_warn_dofquantity.in 2>&1 | tee /dev/stderr | grep -q 'conventionally carries'")
        set_tests_properties("tests/regression/mpm/mpms_warn_dofquantity.in" PROPERTIES LABELS mpm)
    endif()
endif()

if (USE_TM AND USE_SM AND USE_DSS AND USE_IML)
    oofem_regression_ctest(tmsmdssiml "tmsmdssiml")
endif()


# add unit tests from tests/unit

add_subdirectory(unit)

# Custom targets for test and benchmarks (which can conveniently be accessed from IDEs)

#ProcessorCount(N)
if (N EQUAL 0)
  set (N 1)
endif ()
if (USE_OPENMP_PARALLEL) # OPENMP will use all processors by default
  set (N 1)
endif ()

if (MSVC)
    add_custom_target (tests      COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^test" "-C" "Debug")
    add_custom_target (partests   COMMAND ${CMAKE_CTEST_COMMAND} "-R" "^partest" "-C" "Debug")
    add_custom_target (benchmarks COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^benchmark" "-C" "Debug")
else ()
    add_custom_target (tests      COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^test")
    add_custom_target (partests   COMMAND ${CMAKE_CTEST_COMMAND} "-R" "^partest")
    add_custom_target (benchmarks COMMAND ${CMAKE_CTEST_COMMAND} "-j${N}" "-R" "^benchmark")
endif ()

# Performance benchmarks (tools/bench, see tools/bench/README.md)
if (BUILD_PERF_BENCH AND Python3_Interpreter_FOUND)
    set (bench_dir "${oofem_SOURCE_DIR}/tools/bench")
    set (bench_work "${CMAKE_BINARY_DIR}/bench")
    # Smoke tests: small cubes solved with 1 and 2 threads; the scripts must work and the results
    # of both thread counts must agree (different summation order -> small differences allowed)
    set (bench_elems "")
    if (USE_SM)
        list (APPEND bench_elems lspace ltrspace)
    endif ()
    if (USE_MPM)
        list (APPEND bench_elems tmbrick11)
    endif ()
    foreach (elem ${bench_elems})
        set (case "${elem}_n4_skyline_mnr")
        add_test (NAME "tools/bench/${elem}"
                  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
                  COMMAND bash -c "rm -rf ${bench_work}/smoke/${case} && ${Python3_EXECUTABLE} -I ${bench_dir}/run_bench.py --oofem $<TARGET_FILE:oofem> --elem ${elem} --n 4 --threads 1 2 --repeat 1 --workdir ${bench_work}/smoke -o ${bench_work}/smoke/records.jsonl && ${Python3_EXECUTABLE} -I ${bench_dir}/compare.py results ${bench_work}/smoke/${case}/results_t1_r0.jsonl ${bench_work}/smoke/${case}/results_t2_r0.jsonl --rtol 1e-10")
        set_tests_properties ("tools/bench/${elem}" PROPERTIES LABELS "perf")
    endforeach ()
    # Baseline grid (long running): cmake --build . --target bench
    # Sizes are limited by the default skyline solver (memory and factorization time grow fast).
    add_custom_target (bench
        COMMAND ${Python3_EXECUTABLE} -I ${bench_dir}/run_bench.py --oofem $<TARGET_FILE:oofem>
                --elem ${bench_elems} --n 8 12 16 --threads 1 4 8 --repeat 3
                --workdir ${bench_work}/grid -o ${bench_work}/records.jsonl
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        DEPENDS oofem
        USES_TERMINAL)
endif ()
endif(USE_OOFEM_EXE)

######################## Tests of Python bindings ########################################
if (USE_PYBIND_BINDINGS)
    add_test (NAME "bindings/python/tests" WORKING_DIRECTORY ${oofem_SOURCE_DIR}/bindings/python/tests COMMAND ${Python3_EXECUTABLE} "-m" "pytest" ${oofem_SOURCE_DIR}/bindings/python/tests)
    set_tests_properties("bindings/python/tests" PROPERTIES ENVIRONMENT PYTHONPATH=${CMAKE_BINARY_DIR}:${oofem_SOURCE_DIR}/bindings/python/oofem)
endif()
######################## End of tests of Python bindings ########################################
