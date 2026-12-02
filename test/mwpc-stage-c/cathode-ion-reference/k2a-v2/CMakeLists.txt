# K2A-v2a experimental component; frozen K2AStrip and engine unchanged
cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(NA6PK2AV2 LANGUAGES CXX)
set(CIR "${CMAKE_CURRENT_SOURCE_DIR}/..")
set(ENGINE "${CIR}/spatial-ablation/engine/kernel_eval.cc")
add_executable(k2a_v2_scan k2a_v2_scan.cc "${ENGINE}")
add_executable(k2a_v2_test tests/k2a_v2_test.cc "${ENGINE}")
foreach(t IN ITEMS k2a_v2_scan k2a_v2_test)
  target_compile_features(${t} PRIVATE cxx_std_17)
  target_include_directories(${t} PRIVATE "${CIR}/k2a-inline")
  target_compile_options(${t} PRIVATE -O3 -Wall -Wextra -Wpedantic)
endforeach()

# Record source provenance, including the unchanged kernel engine and v1 evaluator.
foreach(f IN ITEMS "${CMAKE_CURRENT_SOURCE_DIR}/K2AV2.hh"
                   "${CMAKE_CURRENT_SOURCE_DIR}/k2a_v2_scan.cc"
                   "${CMAKE_CURRENT_SOURCE_DIR}/tests/k2a_v2_test.cc"
                   "${CIR}/k2a-inline/K2AStripEvaluator.hh"
                   "${CIR}/k2a-inline/MomentAccumulator.hh"
                   "${ENGINE}")
  file(SHA256 "${f}" sha)
  get_filename_component(name "${f}" NAME)
  string(APPEND shas "source_sha256 ${name} ${sha}\n")
endforeach()
file(WRITE "${CMAKE_BINARY_DIR}/k2a_v2_build_info.txt"
     "compiler ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}\n${shas}")
