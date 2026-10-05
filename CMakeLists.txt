cmake_minimum_required(VERSION 3.28)
project(glial LANGUAGES CXX)

# Plain -std=c++20 instead of gnu++20, also makes the flag explicit for clangd
set(CMAKE_CXX_EXTENSIONS OFF)

option(GLIAL_BUILD_TESTS "Build glial tests" ${PROJECT_IS_TOP_LEVEL})

find_package(Eigen3 REQUIRED)

add_library(glial
    src/genome.cpp
    src/genome/topology.cpp
    src/node.cpp
    src/utils.cpp
    # TODO: add src/AI_player.cpp src/AI_manager.cpp once decoupled from SFML
)
add_library(glial::glial ALIAS glial)
target_include_directories(glial PUBLIC include)
target_link_libraries(glial PUBLIC Eigen3::Eigen)
target_compile_features(glial PUBLIC cxx_std_20)

if(GLIAL_BUILD_TESTS)
    enable_testing()
    find_package(GTest REQUIRED)
    add_executable(glial_tests tests/genome_test.cpp)
    target_link_libraries(glial_tests PRIVATE glial::glial GTest::gtest_main)
    include(GoogleTest)
    gtest_discover_tests(glial_tests)
endif()
