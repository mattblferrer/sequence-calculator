cmake_minimum_required(VERSION 3.25)
project(sequence_calculator CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
if(MSVC)
  message(FATAL_ERROR "Use GCC or Clang: BigInt needs __int128. See AGENTS.md.")
endif()

option(SANITIZE "Build with the address and undefined-behavior sanitizers (Linux or macOS)" OFF)
option(FAST_ALLOCATOR "Use mimalloc or jemalloc in check_native, if the computer has one (Linux or macOS)" ON)

add_compile_options(-Wall -Wextra)
if(SANITIZE)
  add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -g -O1)
  add_link_options(-fsanitize=address,undefined)
endif()
if(EMSCRIPTEN)
  # run the tests with the Node.js that comes with Emscripten, if CMake didn't find one
  if(NOT CMAKE_CROSSCOMPILING_EMULATOR)
    file(GLOB node $ENV{EMSDK}/node/*/node.exe $ENV{EMSDK}/node/*/bin/node)
    set(CMAKE_CROSSCOMPILING_EMULATOR ${node})
  endif()
  add_compile_options(-fwasm-exceptions)
  # Running out of memory must be an error the engine can report, not the end of the program.
  add_link_options(-fwasm-exceptions -sALLOW_MEMORY_GROWTH -sMAXIMUM_MEMORY=2GB -sABORTING_MALLOC=0 -sSTACK_SIZE=8MB)
endif()
if(MINGW)
  # The stack is only aligned to 16 bytes on Windows, but GCC may use instructions for data from AVX2 that need 32 there,
  # and crash (GCC bug 54412). With this, the assembler writes instructions that work with any address.
  add_compile_options(-Wa,-muse-unaligned-vector-move)
  add_link_options(-static)  # so the programs run without the compiler's DLLs on the PATH
endif()

add_library(engine STATIC
  src/num/limits.cpp
  src/num/big_math.cpp
  src/num/real.cpp
  src/native/registry.cpp
  src/native/primes.cpp
  src/native/divisors.cpp
  src/native/prime_sieve.cpp
  src/native/big_primes.cpp
  src/native/long_modulus.cpp
  src/native/prime_proofs.cpp
  src/native/prime_table.cpp
  src/native/grid_values.cpp
  src/native/search_parts.cpp
  src/native/column_formulas.cpp
  src/native/sums_of_terms.cpp
  src/native/number_table.cpp
  src/native/prime_sequences.cpp
  src/native/number_sequences.cpp
  src/native/square_sums.cpp
  src/native/value_table.cpp
  src/native/value_sequences.cpp
  src/native/multiplicative.cpp
  src/native/multiplicative_formulas.cpp
  src/native/tables.cpp
  src/native/linear_recurrences.cpp
  src/native/expressions.cpp
  src/native/reals.cpp
  src/native/fractions.cpp
  src/native/ratio_sums.cpp
  src/native/prime_powers.cpp
  src/native/formula_memory.cpp
  src/native/formula_blocks.cpp
  src/native/formulas.cpp
  src/native/formula_table.cpp
  src/native/formula_functions.cpp
  src/native/recurrences.cpp
  src/native/combinatorics.cpp
  src/native/partitions.cpp
  src/native/part_rules.cpp
  src/native/partition_sequences.cpp
  src/native/walks.cpp
  src/native/strip_paths.cpp
  src/native/self_avoiding_walks.cpp
  src/native/walk_sequences.cpp
  src/native/matrix_counts.cpp
  src/native/matrix_symmetry.cpp
  src/native/grids.cpp
  src/native/grid_rules.cpp
  src/native/grid_paths.cpp
  src/native/grid_sequences.cpp
  src/native/words.cpp
  src/native/number_strings.cpp
  src/native/word_collections.cpp
  src/native/substitutions.cpp
  src/native/permutation_counts.cpp
  src/native/word_counts.cpp
  src/native/string_states.cpp
  src/native/permutation_sequences.cpp
  src/native/simple_formulas.cpp
  src/native/digits.cpp
  src/native/digit_patterns.cpp
  src/native/digit_powers.cpp
  src/native/digit_bases.cpp
  src/native/digit_maps.cpp
  src/native/digit_searches.cpp
  src/native/digit_sequences.cpp
  src/native/digit_tools.cpp
  src/native/digit_table.cpp
  src/native/digit_lists.cpp
  src/native/modular_forms.cpp
  src/native/factor_functions.cpp
  src/native/factor_formulas.cpp
  src/native/factor_sequences.cpp
  src/native/factor_searches.cpp
  src/native/factor_values.cpp
  src/native/partition_counts.cpp
  src/native/number_searches.cpp
  src/native/greedy_sequences.cpp
  src/native/elementary_automata.cpp
  src/native/automaton_cycles.cpp
  src/native/plane_automata.cpp
  src/native/automaton_table.cpp
  src/native/polynomial_automata.cpp
  src/native/automaton_sums.cpp
  src/native/plane_growth.cpp
  src/native/automaton_steps.cpp
  src/native/automaton_rows.cpp
  src/native/toothpick_automata.cpp
  src/native/divisor_sets.cpp
  src/native/multiplicative_records.cpp
  src/native/transforms.cpp
  src/native/transform_functions.cpp
  src/native/modular_series.cpp
  src/native/bernoulli_numbers.cpp
  src/native/online_series.cpp
  src/native/generating_functions.cpp
  src/native/power_series.cpp
  src/native/two_variables.cpp
  src/native/structure_counts.cpp
  src/native/program_values.cpp
  src/native/programs.cpp
  src/native/triangles.cpp
  src/native/triangle_formulas.cpp
  src/native/triangle_table.cpp
  src/native/triangle_functions.cpp
  src/native/constants.cpp
  src/native/zeta_functions.cpp
  src/native/whole_zeta.cpp
  src/native/expansion.cpp
  src/native/prime_sums.cpp
  src/native/growth.cpp
  src/native/terms.cpp
  src/native/constant_digits.cpp
  src/native/continued_fractions.cpp
  src/native/unit_fractions.cpp
  src/native/square_roots.cpp
  src/native/rational_fractions.cpp
  src/engine/engine.cpp)
target_include_directories(engine PUBLIC src)

add_executable(seqcalc src/cli/main.cpp)
target_link_libraries(seqcalc engine)

if(EMSCRIPTEN)
  # the calculator for the web page: web/calculator.js and web/calculator.wasm
  add_executable(calculator src/wasm/exports.cpp)
  target_link_libraries(calculator engine)
  target_link_options(calculator PRIVATE
    --bind -sMODULARIZE -sEXPORT_NAME=createCalculator -sENVIRONMENT=worker -sFILESYSTEM=0 -sDYNAMIC_EXECUTION=0)
  set_target_properties(calculator PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/web)
else()
  find_package(Threads REQUIRED)
  add_executable(check_native tools/check_native.cpp)
  target_link_libraries(check_native engine Threads::Threads)
  # Linking one of these replaces malloc and new in the whole program. That doesn't work with the static programs on
  # Windows, and the sanitizers need their own.
  if(FAST_ALLOCATOR AND NOT SANITIZE AND NOT WIN32)
    # the names with a version are there without the package for developers
    find_library(ALLOCATOR NAMES mimalloc libmimalloc.so.2 jemalloc libjemalloc.so.2)
    if(ALLOCATOR)
      message(STATUS "check_native uses ${ALLOCATOR}")
      target_link_libraries(check_native ${ALLOCATOR})
    endif()
  endif()
  add_executable(fit_multiplicative tools/fit_multiplicative.cpp)
  target_link_libraries(fit_multiplicative engine Threads::Threads)
  add_executable(fit_constants tools/fit_constants.cpp)
  target_link_libraries(fit_constants engine Threads::Threads)
  add_executable(fit_series tools/fit_series.cpp)
  target_link_libraries(fit_series engine Threads::Threads)
  add_executable(fit_formula tools/fit_formula.cpp)
  target_link_libraries(fit_formula engine Threads::Threads)
  add_executable(fit_triangle tools/fit_triangle.cpp)
  target_link_libraries(fit_triangle engine Threads::Threads)
  add_executable(fit_search tools/fit_search.cpp)
  target_link_libraries(fit_search engine Threads::Threads)
endif()

enable_testing()
add_subdirectory(tests)
