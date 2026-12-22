cmake_minimum_required(VERSION 3.16)
project(littoral VERSION 0.7.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

include(CheckCXXSourceCompiles)
find_package(Threads REQUIRED)
find_package(OpenMP)
find_package(PkgConfig QUIET)

option(LITTORAL_WITH_ZLIB_NG "Use zlib-ng for SIMD gzip inflate/deflate when available" ON)
set(USE_ZLIB_NG OFF)
if(LITTORAL_WITH_ZLIB_NG)
    if(PkgConfig_FOUND)
        pkg_check_modules(PC_ZLIBNG QUIET zlib-ng)
    endif()
    set(_ZNG_INC_HINTS ${PC_ZLIBNG_INCLUDE_DIRS})
    set(_ZNG_LIB_HINTS ${PC_ZLIBNG_LIBRARY_DIRS})
    if(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
        list(APPEND _ZNG_INC_HINTS "$ENV{CONDA_PREFIX}/include")
        list(APPEND _ZNG_LIB_HINTS "$ENV{CONDA_PREFIX}/lib" "$ENV{CONDA_PREFIX}/lib64")
    endif()
    if(DEFINED ENV{PREFIX} AND NOT "$ENV{PREFIX}" STREQUAL "")
        list(APPEND _ZNG_INC_HINTS "$ENV{PREFIX}/include")
        list(APPEND _ZNG_LIB_HINTS "$ENV{PREFIX}/lib" "$ENV{PREFIX}/lib64")
    endif()
    list(APPEND _ZNG_INC_HINTS
        /opt/homebrew/include
        /usr/local/include
        /usr/include
    )
    list(APPEND _ZNG_LIB_HINTS
        /opt/homebrew/lib
        /usr/local/lib
        /usr/local/lib64
        /usr/local/lib/x86_64-linux-gnu
        /usr/local/lib/aarch64-linux-gnu
        /usr/lib/x86_64-linux-gnu
        /usr/lib/aarch64-linux-gnu
        /usr/lib
        /usr/lib64
    )

    find_path(ZLIBNG_INCLUDE_DIR NAMES zlib-ng.h HINTS ${_ZNG_INC_HINTS})
    find_library(ZLIBNG_LIBRARY NAMES z-ng HINTS ${_ZNG_LIB_HINTS})
    if(ZLIBNG_INCLUDE_DIR AND ZLIBNG_LIBRARY)
        set(CMAKE_REQUIRED_INCLUDES "${ZLIBNG_INCLUDE_DIR}")
        set(CMAKE_REQUIRED_LIBRARIES "${ZLIBNG_LIBRARY}")
        set(CMAKE_REQUIRED_QUIET TRUE)
        check_cxx_source_compiles("
            #include <cstdint>
            #include <cstring>
            #include <zlib-ng.h>
            int main() {
                const uint8_t in[4] = {'A', 'C', 'G', 'T'};
                uint8_t gz[128]{}, out[16]{};
                zng_stream ds{};
                if (zng_deflateInit2(&ds, 1, Z_DEFLATED, 16 + MAX_WBITS, 8, Z_DEFAULT_STRATEGY) != Z_OK) return 1;
                ds.next_in = const_cast<uint8_t*>(in); ds.avail_in = 4;
                ds.next_out = gz; ds.avail_out = sizeof(gz);
                int dr = zng_deflate(&ds, Z_FINISH);
                uint32_t gz_len = static_cast<uint32_t>(sizeof(gz) - ds.avail_out);
                zng_deflateEnd(&ds);
                if (dr != Z_STREAM_END || gz_len == 0) return 2;
                zng_stream is{};
                if (zng_inflateInit2(&is, 16 + MAX_WBITS) != Z_OK) return 3;
                is.next_in = gz; is.avail_in = gz_len;
                is.next_out = out; is.avail_out = sizeof(out);
                int ir = zng_inflate(&is, Z_FINISH);
                int rr = zng_inflateReset(&is);
                zng_inflateEnd(&is);
                return (ir == Z_STREAM_END && rr == Z_OK && std::memcmp(in, out, 4) == 0) ? 0 : 4;
            }
        " LITTORAL_ZLIBNG_LINKS)
        unset(CMAKE_REQUIRED_INCLUDES)
        unset(CMAKE_REQUIRED_LIBRARIES)
        unset(CMAKE_REQUIRED_QUIET)
        if(LITTORAL_ZLIBNG_LINKS)
            set(USE_ZLIB_NG ON)
        endif()
    endif()
endif()
if(NOT USE_ZLIB_NG)
    find_package(ZLIB REQUIRED)
endif()

add_executable(littoral src/littoral/_native/main.cpp)
target_include_directories(littoral PRIVATE src/littoral/_native)
target_compile_options(littoral PRIVATE -O3 -ffp-contract=off -Wall -Wextra -Werror)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    target_compile_options(littoral PRIVATE -fPIE)
    target_link_options(littoral PRIVATE -pie)
endif()

if(USE_ZLIB_NG)
    message(STATUS "LITTORAL gzip backend: zlib-ng (${ZLIBNG_LIBRARY})")
    target_compile_definitions(littoral PRIVATE LITTORAL_USE_ZLIB_NG)
    target_include_directories(littoral PRIVATE "${ZLIBNG_INCLUDE_DIR}")
    target_link_libraries(littoral PRIVATE "${ZLIBNG_LIBRARY}")
else()
    message(STATUS "LITTORAL gzip backend: zlib")
    target_link_libraries(littoral PRIVATE ZLIB::ZLIB)
endif()

target_link_libraries(littoral PRIVATE Threads::Threads)
if(OpenMP_CXX_FOUND)
    target_link_libraries(littoral PRIVATE OpenMP::OpenMP_CXX)
endif()

install(TARGETS littoral RUNTIME DESTINATION bin)
