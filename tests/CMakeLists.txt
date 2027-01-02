# C++ tests: each is a program that exits with 0 if everything passed.
foreach(name num native multiplicative multiplicative_formulas automaton_table digit_table digit_lists prime_tools prime_proofs column_formulas value_table engine)
  add_executable(test_${name} test_${name}.cpp)
  target_link_libraries(test_${name} engine)
  if(EMSCRIPTEN)  # the same tests in WebAssembly, run by the Node.js that comes with Emscripten
    target_link_options(test_${name} PRIVATE -sNODERAWFS -sEXIT_RUNTIME)
  endif()
  add_test(NAME ${name} COMMAND test_${name})
endforeach()

# These have so many tests that they run in parts, at the same time.
function(add_test_in_parts name parts)
  add_executable(test_${name} test_${name}.cpp)
  target_link_libraries(test_${name} engine)
  if(EMSCRIPTEN)
    target_link_options(test_${name} PRIVATE -sNODERAWFS -sEXIT_RUNTIME)
  endif()
  math(EXPR last "${parts} - 1")
  foreach(part RANGE ${last})
    add_test(NAME ${name}_${part} COMMAND test_${name} ${part} ${parts})
  endforeach()
endfunction()
add_test_in_parts(core 20)
add_test_in_parts(building_blocks 14)
add_test_in_parts(formulas 21)
add_test_in_parts(formula_sums 9)
add_test_in_parts(divisor_sets 4)
add_test_in_parts(constant_digits 31)
add_test_in_parts(continued_fractions 10)
add_test_in_parts(square_roots 8)
add_test_in_parts(rational_fractions 8)
add_test_in_parts(factor_sequences 22)
add_test_in_parts(factor_values 11)
add_test_in_parts(digit_sequences 17)
add_test_in_parts(digit_searches 22)
add_test_in_parts(digit_patterns 25)
add_test_in_parts(digit_powers 18)
add_test_in_parts(digit_bases 7)
add_test_in_parts(digit_maps 9)
add_test_in_parts(automata 25)
add_test_in_parts(automaton_rows 20)
add_test_in_parts(growing_automata 33)
add_test_in_parts(transforms 25)
add_test_in_parts(prime_table 12)
add_test_in_parts(number_table 12)
add_test_in_parts(number_sequences 16)
add_test_in_parts(prime_sequences 17)
add_test_in_parts(value_sequences 15)
add_test_in_parts(triangles 20)
add_test_in_parts(programs 3)
add_test_in_parts(partitions 22)
add_test_in_parts(walks 34)
add_test_in_parts(grids 26)
add_test_in_parts(grid_rules 9)
add_test_in_parts(word_rules 7)
add_test_in_parts(word_strings 13)
add_test_in_parts(permutations 16)
add_test_in_parts(words 10)

add_executable(test_series test_series.cpp)  # also in parts
target_link_libraries(test_series engine)
if(EMSCRIPTEN)
  target_link_options(test_series PRIVATE -sNODERAWFS -sEXIT_RUNTIME)
endif()
foreach(part RANGE 11)
  add_test(NAME series_${part} COMMAND test_series ${part})
endforeach()

add_executable(test_several_primes test_several_primes.cpp)  # also in parts
target_link_libraries(test_several_primes engine)
if(EMSCRIPTEN)
  target_link_options(test_several_primes PRIVATE -sEXIT_RUNTIME)
endif()
foreach(part RANGE 5)  # the last two don't exist in WebAssembly
  add_test(NAME several_primes_${part} COMMAND test_several_primes ${part})
endforeach()

if(NOT EMSCRIPTEN)
  target_link_libraries(test_num Threads::Threads)
  target_link_libraries(test_prime_tools Threads::Threads)
endif()

if(EMSCRIPTEN)
  return()
endif()

# Python's integers are the reference for the big number code.
if(NOT DEFINED ENV{VIRTUAL_ENV} AND EXISTS ${CMAKE_SOURCE_DIR}/.venv)
  set(ENV{VIRTUAL_ENV} ${CMAKE_SOURCE_DIR}/.venv)  # use it even if it isn't activated
endif()
set(Python3_FIND_VIRTUALENV FIRST)
find_package(Python3 REQUIRED COMPONENTS Interpreter)
add_executable(math_tool math_tool.cpp)
target_link_libraries(math_tool engine)
add_test(NAME big_numbers_vs_python
         COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/big_numbers_vs_python.py $<TARGET_FILE:math_tool>)

add_test(NAME import COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_import.py)

# skipped without the data to check: web/data for the first, reference for the second
add_test(NAME site_data COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_site_data.py $<TARGET_FILE:seqcalc>)
add_test(NAME reference COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_reference.py)
set_tests_properties(site_data reference PROPERTIES SKIP_RETURN_CODE 77)

add_test(NAME oeis_formulas COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_formulas.py)

add_test(NAME oeis_multiplicative
         COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_multiplicative.py)
add_test(NAME multiplicative_by_hand COMMAND Python3::Interpreter
         ${CMAKE_CURRENT_SOURCE_DIR}/test_multiplicative_by_hand.py $<TARGET_FILE:fit_multiplicative>)

add_test(NAME recurrences COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_recurrences.py $<TARGET_FILE:seqcalc>)

add_test(NAME power_series COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_power_series.py
         $<TARGET_FILE:fit_series> $<TARGET_FILE:seqcalc>)

add_test(NAME closed_forms COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_closed_forms.py
         $<TARGET_FILE:fit_formula> $<TARGET_FILE:seqcalc>)

add_test(NAME oeis_triangles COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_triangles.py
         $<TARGET_FILE:fit_triangle> $<TARGET_FILE:seqcalc>)
add_test(NAME oeis_triangle_series COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_triangle_series.py
         $<TARGET_FILE:fit_triangle> $<TARGET_FILE:seqcalc>)
add_test(NAME oeis_triangle_relations COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_triangle_relations.py
         $<TARGET_FILE:fit_triangle> $<TARGET_FILE:seqcalc>)
add_test(NAME oeis_triangle_pairs COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_triangle_pairs.py
         $<TARGET_FILE:fit_triangle> $<TARGET_FILE:seqcalc>)
add_test(NAME oeis_programs COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_programs.py
         $<TARGET_FILE:fit_triangle> $<TARGET_FILE:seqcalc>)

add_test(NAME rules COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_rules.py
         $<TARGET_FILE:fit_formula> $<TARGET_FILE:seqcalc>)

add_test(NAME pari COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_pari.py
         $<TARGET_FILE:fit_formula> $<TARGET_FILE:seqcalc>)
add_test(NAME mathematica COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_mathematica.py
         $<TARGET_FILE:fit_formula> $<TARGET_FILE:seqcalc>)

add_test(NAME constants COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_constants.py
         $<TARGET_FILE:fit_constants> $<TARGET_FILE:seqcalc>)

add_test(NAME read_continued_fractions COMMAND Python3::Interpreter
         ${CMAKE_CURRENT_SOURCE_DIR}/test_continued_fractions.py $<TARGET_FILE:fit_constants> $<TARGET_FILE:seqcalc>)

add_test(NAME automata_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_automata.py)
add_test(NAME digits_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_digits.py)
add_test(NAME digit_lists_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_digit_lists.py)
add_test(NAME primes_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_primes.py $<TARGET_FILE:fit_search>)
add_test(NAME number_searches_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_number_searches.py $<TARGET_FILE:fit_search>)
add_test(NAME values_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_values.py)
add_test(NAME walks_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_walks.py)
add_test(NAME words_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_words.py)
add_test(NAME partition_rules_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_partition_rules.py)

add_test(NAME oeis_triangle_parts COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_oeis_triangle_parts.py
         $<TARGET_FILE:fit_formula>)
add_test(NAME conditions COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_conditions.py)

add_test(NAME transforms_script COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_transforms.py
         $<TARGET_FILE:fit_formula> $<TARGET_FILE:seqcalc>)
add_test(NAME transforms_by_hand COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_transforms_by_hand.py
         $<TARGET_FILE:seqcalc>)

add_test(NAME check_native COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_check_native.py
         $<TARGET_FILE:check_native>)

add_test(NAME ai_use COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_ai_use.py)
add_test(NAME finish COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_finish.py)
add_test(NAME families COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/test_families.py)

# skipped without a web build, the packed data, or Playwright
add_test(NAME page COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/e2e/test_page.py)
set_tests_properties(page PROPERTIES SKIP_RETURN_CODE 77)

add_test(NAME published_terms COMMAND check_native
         --reference ${CMAKE_SOURCE_DIR}/reference --tables ${CMAKE_SOURCE_DIR}/web/data
         --wrong-bfiles ${CMAKE_SOURCE_DIR}/tools/wrong_bfiles.csv
         --wrong-terms ${CMAKE_SOURCE_DIR}/tools/wrong_terms.csv)
set_tests_properties(published_terms PROPERTIES SKIP_RETURN_CODE 77)
