# glial

A framework-agnostic C++20 implementation of the NEAT genetic algorithm.

glial evolves from [Flinchy Finch](https://github.com/tom-ehh/personal-Flinchy-Finch), a relatively low-level NEAT implementation with a demo game inspired by Flappy Bird, originally tied to SFML. This project refactors and optimizes that code, decouples it from any graphics framework so it can be used with other engines, and modernizes it according to current C++ standards and best practices (C++ Core Guidelines).

## Requirements

- C++20 compiler
- CMake ≥ 3.28
- GoogleTest (tests only)

## Building

```sh
cmake -B build
cmake --build build
```

## Tests

```sh
ctest --test-dir build
```

Tests can be disabled with `-DGLIAL_BUILD_TESTS=OFF`.

## Roadmap

- [ ] Refactor
  - [x] Extract core from Flinchy Finch
  - [x] Move to a more SOLID approach
  - [x] Add centralized config
  - [x] Rework the evolution loop
  - [ ] Finalize framework independence
  - [ ] Tests
- [ ] Optimization
- [ ] Modernization
- [ ] Demo

## AI usage

AI tools (Claude) have been used in the development of this project.
