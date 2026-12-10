cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(step1_drift_elmer)

find_package(Garfield REQUIRED)

add_executable(step1_drift_elmer step1_drift_elmer.cc)
target_link_libraries(step1_drift_elmer Garfield::Garfield)
target_include_directories(step1_drift_elmer PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
