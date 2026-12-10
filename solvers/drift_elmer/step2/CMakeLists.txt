cmake_minimum_required(VERSION 3.12 FATAL_ERROR)
project(step2_weighting_elmer)

find_package(Garfield REQUIRED)

add_executable(step2_weighting_elmer step2_weighting_elmer.cc)
target_link_libraries(step2_weighting_elmer Garfield::Garfield)
target_include_directories(step2_weighting_elmer PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/..)
