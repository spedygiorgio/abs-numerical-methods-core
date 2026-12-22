# Compares the symbols exported by the shared library with the list kept in abi/.
#   cmake -DNM=nm -DLIBRARY=libabspack.so -DEXPECTED=abspack-2.symbols -P check_symbols.cmake
# A symbol that disappears breaks existing programs and is never acceptable within version 2.  A new
# function must be added to the list on purpose.
execute_process(COMMAND ${NM} -D --defined-only ${LIBRARY} OUTPUT_VARIABLE output RESULT_VARIABLE failed)
if(failed)
  message(FATAL_ERROR "cannot run ${NM} on ${LIBRARY}")
endif()
string(REGEX MATCHALL "[^\n]+" lines "${output}")
set(found "")
foreach(line ${lines})
  if(NOT line MATCHES " A ")                       # the version tag itself
    string(REGEX REPLACE "^.* ([^ @]+)(@.*)?$" "\\1" symbol "${line}")
    list(APPEND found ${symbol})
  endif()
endforeach()
list(SORT found)
file(STRINGS ${EXPECTED} expected)
list(SORT expected)
if(NOT "${found}" STREQUAL "${expected}")
  message(FATAL_ERROR "the exported symbols changed\n  expected: ${expected}\n  found:    ${found}")
endif()
