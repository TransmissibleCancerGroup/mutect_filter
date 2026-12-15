cmake_minimum_required(VERSION 3.18)

# Get version from Git.
execute_process(
    COMMAND git describe --tags --match "v[0-9]*" --dirty
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
    OUTPUT_VARIABLE MF_VERSION_FULL
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
    RESULT_VARIABLE GIT_RESULT
)

if(GIT_RESULT EQUAL 0)
    # Remove leading v.
    string(REGEX REPLACE "^v" "" MF_VERSION_FULL "${MF_VERSION_FULL}")

    # Extract numeric X.Y.Z component.
    string(REGEX MATCH "^[0-9]+\\.[0-9]+\\.[0-9]+" 
           MF_VERSION_NUMERIC "${MF_VERSION_FULL}")
else()
    set(MF_VERSION_FULL "0.0.0-unknown")
    set(MF_VERSION_NUMERIC "0.0.0")
endif()

project(mutect_filter VERSION ${MF_VERSION_NUMERIC} LANGUAGES C CXX)


set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

option(STATIC_BUILD "Build a fully static executable (use with musl/Alpine)" OFF)

if(STATIC_BUILD)
  # Must come before any find_* call: only accept .a archives
  set(CMAKE_FIND_LIBRARY_SUFFIXES ".a")
  set(BUILD_SHARED_LIBS OFF)
endif()

find_package(ZLIB REQUIRED)
find_package(BZip2 REQUIRED)
find_package(LibLZMA REQUIRED)
find_package(Threads REQUIRED)
find_library(LIBDEFLATE_LIBRARY NAMES deflate REQUIRED)
find_path(LIBDEFLATE_INCLUDE_DIR libdeflate.h REQUIRED)
find_library(MATH_LIBRARY m)

include(ExternalProject)

set(HTSLIB_SOURCE_DIR  "${CMAKE_CURRENT_SOURCE_DIR}/htslib")
set(HTSLIB_INSTALL_DIR "${CMAKE_CURRENT_BINARY_DIR}/htslib")
set(HTSLIB_INCLUDE_DIR "${HTSLIB_INSTALL_DIR}/include")
set(HTSLIB_STATIC_LIB  "${HTSLIB_INSTALL_DIR}/lib/libhts.a")

get_filename_component(LIBDEFLATE_LIB_DIR "${LIBDEFLATE_LIBRARY}" DIRECTORY)

ExternalProject_Add(
  htslib
  SOURCE_DIR ${HTSLIB_SOURCE_DIR}
  DOWNLOAD_COMMAND ""
  UPDATE_COMMAND ""
  CONFIGURE_COMMAND cd ${HTSLIB_SOURCE_DIR} && autoreconf -i
  COMMAND ${HTSLIB_SOURCE_DIR}/configure
          --prefix=${HTSLIB_INSTALL_DIR}
          --disable-s3
          --disable-gcs
          --disable-libcurl
          --disable-plugins
          --with-libdeflate
          CC=${CMAKE_C_COMPILER}
          "CPPFLAGS=-I${LIBDEFLATE_INCLUDE_DIR}"
          "LDFLAGS=-L${LIBDEFLATE_LIB_DIR}"
  BUILD_COMMAND $(MAKE)
  INSTALL_COMMAND $(MAKE) install
  BUILD_BYPRODUCTS ${HTSLIB_STATIC_LIB}
)

file(MAKE_DIRECTORY ${HTSLIB_INCLUDE_DIR})
add_library(htslib::htslib STATIC IMPORTED GLOBAL)
set_target_properties(htslib::htslib PROPERTIES
  IMPORTED_LOCATION ${HTSLIB_STATIC_LIB}
  INTERFACE_INCLUDE_DIRECTORIES ${HTSLIB_INCLUDE_DIR}
  INTERFACE_LINK_LIBRARIES
    "${LIBDEFLATE_LIBRARY};ZLIB::ZLIB;BZip2::BZip2;LibLZMA::LibLZMA;Threads::Threads;${MATH_LIBRARY}"
)
add_dependencies(htslib::htslib htslib)

add_executable(mutect_filter main.cpp config.cpp input.cpp output.cpp site.cpp)
target_include_directories(mutect_filter SYSTEM PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/CLI11")
target_link_libraries(mutect_filter PRIVATE htslib::htslib)
target_compile_definitions(mutect_filter PRIVATE $<$<CONFIG:Debug,RelWithDebInfo>:DEBUG_BUILD>)
target_compile_definitions(mutect_filter PRIVATE MUTECT_FILTER_VERSION="${MF_VERSION_FULL}")
target_compile_options(mutect_filter PRIVATE -Wall -Wextra -Wpedantic)

if(STATIC_BUILD)
  set(MI_BUILD_SHARED OFF CACHE BOOL "" FORCE)
  set(MI_BUILD_STATIC OFF CACHE BOOL "" FORCE)
  set(MI_BUILD_OBJECT ON CACHE BOOL "" FORCE)
  set(MI_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(MI_OVERRIDE ON CACHE BOOL "" FORCE)
  set(MI_LIBC_MUSL ON CACHE BOOL "" FORCE)
  set(MI_NO_OPT_ARCH ON CACHE BOOL "" FORCE)
  add_subdirectory(mimalloc EXCLUDE_FROM_ALL)

  target_sources(mutect_filter PRIVATE $<TARGET_OBJECTS:mimalloc-obj>)
  target_link_options(mutect_filter PRIVATE -static)
  
endif()
