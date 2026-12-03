cmake_minimum_required(VERSION 3.13)
project(predicates_shewchuck LANGUAGES C)

add_library(predicates_shewchuck STATIC
    predicates.c
)

set_target_properties(predicates_shewchuck PROPERTIES
    C_STANDARD 99
    C_STANDARD_REQUIRED ON
)

target_include_directories(predicates_shewchuck PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})

# Exact arithmetic: no implicit FMA, no fast-math; the file is K&R C.
target_compile_options(predicates_shewchuck PRIVATE
    -ffp-contract=off -fno-fast-math -Wno-deprecated-non-prototype
)
