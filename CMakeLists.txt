cmake_minimum_required(VERSION 3.16)

project(eleobert-dbscan
    VERSION 1.0.0
    DESCRIPTION "A fast C++ implementation of the DBSCAN clustering algorithm"
    HOMEPAGE_URL "https://github.com/Eleobert/dbscan"
    LANGUAGES CXX)

# PROJECT_IS_TOP_LEVEL is only set automatically from CMake 3.21 onwards.
if(NOT DEFINED PROJECT_IS_TOP_LEVEL)
    if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
        set(PROJECT_IS_TOP_LEVEL ON)
    else()
        set(PROJECT_IS_TOP_LEVEL OFF)
    endif()
endif()

option(ELEOBERT_DBSCAN_BUILD_EXAMPLE "Build the example program" ${PROJECT_IS_TOP_LEVEL})
option(ELEOBERT_DBSCAN_INSTALL "Generate the install target and CMake package files" ${PROJECT_IS_TOP_LEVEL})

include(GNUInstallDirs)

# ---------------------------------------------------------------------------
# Library
# ---------------------------------------------------------------------------

# Every name a consumer can collide on is prefixed, because "dbscan" is a
# generic name and a project may well pull in several implementations at once
# (to benchmark them against each other, for instance):
#
#   package    find_package(eleobert-dbscan)
#   target     eleobert::dbscan
#   header     <eleobert/dbscan.hpp>
#   library    libeleobert-dbscan.a / .so
#
add_library(eleobert-dbscan dbscan.cpp)
add_library(eleobert::dbscan ALIAS eleobert-dbscan)

target_compile_features(eleobert-dbscan PUBLIC cxx_std_20)

# The header lives at the top of the source tree, but is consumed as
# <eleobert/dbscan.hpp>. Mirroring it into the build tree gives consumers the
# same include path whether they install the package or use it as a subproject,
# without moving the file. Editing dbscan.hpp re-runs the copy.
configure_file(dbscan.hpp "${CMAKE_CURRENT_BINARY_DIR}/include/eleobert/dbscan.hpp" COPYONLY)

target_include_directories(eleobert-dbscan
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    PRIVATE
        # nanoflann is an implementation detail: it is only included by
        # dbscan.cpp, never by the public header, so it is not installed.
        ${CMAKE_CURRENT_SOURCE_DIR}/vendor)

set_target_properties(eleobert-dbscan PROPERTIES
    EXPORT_NAME dbscan
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON)

# ---------------------------------------------------------------------------
# Example
# ---------------------------------------------------------------------------

if(ELEOBERT_DBSCAN_BUILD_EXAMPLE)
    add_executable(eleobert-dbscan-example example.cpp)
    set_target_properties(eleobert-dbscan-example PROPERTIES OUTPUT_NAME example)
    target_link_libraries(eleobert-dbscan-example PRIVATE eleobert::dbscan)
endif()

# ---------------------------------------------------------------------------
# Install
# ---------------------------------------------------------------------------

if(ELEOBERT_DBSCAN_INSTALL)
    include(CMakePackageConfigHelpers)

    set(ELEOBERT_DBSCAN_INSTALL_CMAKEDIR "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}"
        CACHE STRING "Installation directory for the CMake package files")

    install(TARGETS eleobert-dbscan
        EXPORT eleobert-dbscan-targets
        RUNTIME  DESTINATION ${CMAKE_INSTALL_BINDIR}
        LIBRARY  DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE  DESTINATION ${CMAKE_INSTALL_LIBDIR}
        INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

    install(FILES dbscan.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/eleobert)

    install(EXPORT eleobert-dbscan-targets
        FILE eleobert-dbscan-targets.cmake
        NAMESPACE eleobert::
        DESTINATION ${ELEOBERT_DBSCAN_INSTALL_CMAKEDIR})

    configure_package_config_file(
        "${CMAKE_CURRENT_SOURCE_DIR}/cmake/eleobert-dbscan-config.cmake.in"
        "${CMAKE_CURRENT_BINARY_DIR}/eleobert-dbscan-config.cmake"
        INSTALL_DESTINATION ${ELEOBERT_DBSCAN_INSTALL_CMAKEDIR})

    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/eleobert-dbscan-config-version.cmake"
        VERSION ${PROJECT_VERSION}
        COMPATIBILITY SameMajorVersion)

    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/eleobert-dbscan-config.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/eleobert-dbscan-config-version.cmake"
        DESTINATION ${ELEOBERT_DBSCAN_INSTALL_CMAKEDIR})

    # Allow use from a build tree without installing.
    export(EXPORT eleobert-dbscan-targets
        FILE "${CMAKE_CURRENT_BINARY_DIR}/eleobert-dbscan-targets.cmake"
        NAMESPACE eleobert::)
endif()
