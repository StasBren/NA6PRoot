# 2100 V primary LUT tools: separate CMake project; no existing CMake file is changed.
#   cmake -S <this dir> -B build && cmake --build build -j2
#   -DPRIMARY_LUT_NO_ROOT=ON builds only the dependency-free targets (unit test, k2a_strip_eval)
# Targets:
#   primary_lut_extract   read-only per-primary records + identity moments from archives (frozen Plane2100Archive.hh reader
#                         + BirthMoments.hh unchanged; linked like p3_birth_moments: Garfield::Garfield ROOT::Core/RIO/Tree)
#   primary_records_t0    synthetic unit test of PrimaryRecords.hh
#   k2a_strip_eval        the UNCHANGED compiled K2A evaluator (k2a-inline/k2a_strip_eval.cc + kernel_eval.cc, -O3)
#   mwpc_p3_noFW_penning057_seeded_primaries_v1  copy of the FROZEN 2100 V generator whose primary electrons come from a
#                         seed list instead of TrackHeed (marked blocks only: check_seeded_generator_diff.py); linked like
#                         the frozen target (Garfield::Garfield ROOT::Core/RIO/Tree)
cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(NA6PPrimaryLUT LANGUAGES CXX)
option(PRIMARY_LUT_NO_ROOT "build only the dependency-free targets (no Garfield++/ROOT)" OFF)
set(CIR "${CMAKE_CURRENT_SOURCE_DIR}/..")
set(AV "${CIR}/../../mwpc-avalanche")
set(FROZEN_GEN "${AV}/phaseB_native_muon_p3_noFW_penning057_cathode_ion_reference_v1.cxx")
set(SEEDED_GEN "${AV}/phaseB_native_muon_p3_noFW_penning057_seeded_primaries_v1.cxx")
file(SHA256 "${FROZEN_GEN}" FROZEN_SHA)
if(NOT FROZEN_SHA STREQUAL "1436a71575cc34c002b49130a017409364e551ed11a35d1ee31df17224f5874f")
  message(FATAL_ERROR "frozen generator source sha256 ${FROZEN_SHA} differs from the recorded frozen source")
endif()

add_executable(primary_records_t0 tests/primary_records_t0.cc)
target_include_directories(primary_records_t0 PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${CIR}/spatial-ablation")
target_compile_features(primary_records_t0 PRIVATE cxx_std_17)

add_executable(k2a_strip_eval "${CIR}/k2a-inline/k2a_strip_eval.cc" "${CIR}/spatial-ablation/engine/kernel_eval.cc")
target_compile_features(k2a_strip_eval PRIVATE cxx_std_17)
target_compile_options(k2a_strip_eval PRIVATE -O3)

# Lightweight batch output to avoid reloading the kernel and writing full 7us
# waveforms separately for every exploratory 10k-muon event. Physics still uses
# the exact UNMODIFIED K2A evaluator and kernel_eval implementation.
add_executable(k2a_batch_100ns k2a_batch_100ns.cc "${CIR}/spatial-ablation/engine/kernel_eval.cc")
target_include_directories(k2a_batch_100ns PRIVATE "${CIR}/k2a-inline")
target_compile_features(k2a_batch_100ns PRIVATE cxx_std_17)
target_compile_options(k2a_batch_100ns PRIVATE -O3)

if(NOT PRIMARY_LUT_NO_ROOT)
  find_package(Garfield REQUIRED)
  find_package(ROOT REQUIRED COMPONENTS Core RIO Tree)
  add_executable(primary_lut_extract primary_lut_extract.cc)
  target_include_directories(primary_lut_extract PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}" "${CIR}" "${CIR}/spatial-ablation")
  target_link_libraries(primary_lut_extract PRIVATE Garfield::Garfield ROOT::Core ROOT::RIO ROOT::Tree)
  target_compile_features(primary_lut_extract PRIVATE cxx_std_17)
  add_executable(mwpc_p3_noFW_penning057_seeded_primaries_v1 "${SEEDED_GEN}")
  target_link_libraries(mwpc_p3_noFW_penning057_seeded_primaries_v1 PRIVATE Garfield::Garfield ROOT::Core ROOT::RIO ROOT::Tree)
  target_compile_features(mwpc_p3_noFW_penning057_seeded_primaries_v1 PRIVATE cxx_std_17)
endif()

foreach(f IN ITEMS "${CMAKE_CURRENT_SOURCE_DIR}/PrimaryRecords.hh" "${CMAKE_CURRENT_SOURCE_DIR}/primary_lut_extract.cc"
                   "${CIR}/spatial-ablation/BirthMoments.hh" "${CIR}/Plane2100Archive.hh" "${CIR}/k2a-inline/K2AStripEvaluator.hh"
                   "${CIR}/spatial-ablation/engine/kernel_eval.cc" "${FROZEN_GEN}" "${SEEDED_GEN}")
  file(SHA256 "${f}" s)
  get_filename_component(n "${f}" NAME)
  string(APPEND SRC_SHAS "source_sha256 ${n} ${s}\n")
endforeach()
file(WRITE "${CMAKE_BINARY_DIR}/primary_lut_build_info.txt"
  "compiler ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}\nno_root ${PRIMARY_LUT_NO_ROOT}\n${SRC_SHAS}")

# Isolated optimization experiments. Frozen production targets unchanged.
add_executable(k2a_benchmark_reference k2a_sparse_benchmark.cc "${CIR}/spatial-ablation/engine/kernel_eval.cc")
add_executable(k2a_benchmark_sparse k2a_sparse_benchmark.cc kernel_eval_sparse_time.cc)
target_compile_definitions(k2a_benchmark_sparse PRIVATE SPARSE_EVAL)
foreach(t IN ITEMS k2a_benchmark_reference k2a_benchmark_sparse)
  target_compile_features(${t} PRIVATE cxx_std_17)
  target_compile_options(${t} PRIVATE -O3)
endforeach()

add_executable(k2a_bounded_pilot k2a_bounded_pilot.cc kernel_eval_sparse_time.cc)
target_compile_features(k2a_bounded_pilot PRIVATE cxx_std_17)
target_compile_options(k2a_bounded_pilot PRIVATE -O3)

add_executable(k2a_benchmark_anode k2a_sparse_benchmark.cc kernel_eval_anode_accum.cc)
target_compile_definitions(k2a_benchmark_anode PRIVATE SPARSE_EVAL)
target_compile_features(k2a_benchmark_anode PRIVATE cxx_std_17)
target_compile_options(k2a_benchmark_anode PRIVATE -O3)

# Approximate wire translation diagnostic only; preserve strict wire domain.
add_executable(k2a_benchmark_translated k2a_sparse_benchmark.cc kernel_eval_sparse_time.cc)
target_compile_definitions(k2a_benchmark_translated PRIVATE TRANSLATED_EVAL)
target_compile_features(k2a_benchmark_translated PRIVATE cxx_std_17)
target_compile_options(k2a_benchmark_translated PRIVATE -O3)

# Experimental central33 physical model; exact anode accumulation backend.
add_executable(k2a_benchmark_central33 k2a_sparse_benchmark.cc kernel_eval_anode_accum.cc)
target_compile_definitions(k2a_benchmark_central33 PRIVATE CENTRAL33_EVAL)
target_compile_features(k2a_benchmark_central33 PRIVATE cxx_std_17)
target_compile_options(k2a_benchmark_central33 PRIVATE -O3)

add_executable(k2a_central33_combined_pilot k2a_central33_combined_pilot.cc kernel_eval_anode_accum.cc)
target_compile_features(k2a_central33_combined_pilot PRIVATE cxx_std_17)
target_compile_options(k2a_central33_combined_pilot PRIVATE -O3)

add_executable(k2a_batch_central33_100ns k2a_batch_central33_100ns.cc kernel_eval_anode_accum.cc)
target_compile_features(k2a_batch_central33_100ns PRIVATE cxx_std_17)
target_compile_options(k2a_batch_central33_100ns PRIVATE -O3)

# Full-waveform (0-7000 ns, 10 ns) replay of existing cloud moments with the central33 v2 bounded evaluator and the
# anode-accumulation backend; compact binary waveforms for the PI chain (mip_chain_c33.py). No physics change.
add_executable(k2a_waveforms_central33 k2a_waveforms_central33.cc kernel_eval_anode_accum.cc)
target_compile_features(k2a_waveforms_central33 PRIVATE cxx_std_17)
target_compile_options(k2a_waveforms_central33 PRIVATE -O3)
