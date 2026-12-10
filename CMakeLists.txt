cmake_minimum_required(VERSION 3.28)
project(glial LANGUAGES CXX)

# Plain -std=c++20 instead of gnu++20, also makes the flag explicit for clangd
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(GLIAL_BUILD_TESTS "Build glial tests" ${PROJECT_IS_TOP_LEVEL})

add_library(glial
    src/genome.cpp
    src/genome/topology.cpp
    src/utils.cpp
    src/network.cpp
    src/population.cpp
    # TODO: add src/AI_player.cpp src/AI_manager.cpp once decoupled from SFML
)
add_library(glial::glial ALIAS glial)
target_include_directories(glial PUBLIC include)
target_compile_features(glial PUBLIC cxx_std_20)
target_compile_options(glial PRIVATE -Wall -Wextra)

if(GLIAL_BUILD_TESTS)
    enable_testing()
    find_package(GTest REQUIRED)
    add_executable(glial_tests
        tests/network_test.cpp
        tests/genome_test.cpp
        tests/topology_test.cpp
        tests/population_test.cpp
    )
    target_link_libraries(glial_tests PRIVATE glial::glial GTest::gtest_main)
    include(GoogleTest)
    gtest_discover_tests(glial_tests)
endif()
