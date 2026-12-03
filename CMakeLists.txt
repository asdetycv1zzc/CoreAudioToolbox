cmake_minimum_required(VERSION 3.16)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    project(catb_aac_recovered LANGUAGES CXX)
endif()
include(GNUInstallDirs)
option(CATB_AAC_NATIVE_ARCH
    "Optimize the recovered encoder for the build machine CPU" OFF)

add_library(catb_aac_recovered STATIC)
add_library(catb::aac::recovered ALIAS catb_aac_recovered)
find_package(Threads REQUIRED)
target_link_libraries(catb_aac_recovered PUBLIC Threads::Threads)

add_subdirectory(src/analysis)
add_subdirectory(src/bitstream)
add_subdirectory(src/encoder)
add_subdirectory(src/math)
add_subdirectory(src/psychoacoustics)

target_include_directories(catb_aac_recovered
    PUBLIC
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
        "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/catb/aac/recovered>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>"
        "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/catb/aac/recovered>"
    PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}/src"
        "${CMAKE_CURRENT_SOURCE_DIR}/src/detail"
)
target_compile_features(catb_aac_recovered PUBLIC cxx_std_17)
set_target_properties(catb_aac_recovered PROPERTIES
    CXX_EXTENSIONS OFF
    EXPORT_NAME recovered
)

if(MSVC)
    target_compile_options(catb_aac_recovered PRIVATE /fp:strict)
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(catb_aac_recovered PRIVATE
        -fwrapv
        -fstrict-aliasing
        -ffp-contract=off
    )
    if(CATB_AAC_NATIVE_ARCH)
        target_compile_options(catb_aac_recovered PRIVATE -march=native)
    endif()
endif()

file(GLOB CATB_AAC_RECOVERED_PUBLIC_HEADERS CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/include/catb/aac/recovered/*.h")
install(TARGETS catb_aac_recovered
    EXPORT catb_aac_recovered_targets
    ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}")
install(FILES ${CATB_AAC_RECOVERED_PUBLIC_HEADERS}
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/catb/aac/recovered")
install(EXPORT catb_aac_recovered_targets
    FILE catb_aac_recovered-targets.cmake
    NAMESPACE catb::aac::
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/catb_aac_recovered")
install(FILES cmake/catb_aac_recovered-config.cmake
    DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/catb_aac_recovered")
