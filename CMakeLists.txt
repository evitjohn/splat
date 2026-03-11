cmake_minimum_required(VERSION 3.14)
project(splat VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# ---- find htslib ------------------------------------------------------------
# Tries: pkg-config, then HTSLIB_ROOT env/cmake var, then common paths

find_package(PkgConfig QUIET)
if(PkgConfig_FOUND)
    pkg_check_modules(HTS QUIET htslib)
endif()

if(HTS_FOUND)
    message(STATUS "Found htslib via pkg-config: ${HTS_LINK_LIBRARIES}")
else()
    # Manual search
    find_path(HTS_INCLUDE_DIR htslib/sam.h
        HINTS
            ${HTSLIB_ROOT}/include
            $ENV{HTSLIB_ROOT}/include
            $ENV{HOME}/htslib/include
            /opt/homebrew/include
            /usr/local/include
    )
    find_library(HTS_LIBRARY hts
        HINTS
            ${HTSLIB_ROOT}/lib
            $ENV{HTSLIB_ROOT}/lib
            $ENV{HOME}/htslib/lib
            /opt/homebrew/lib
            /usr/local/lib
    )

    if(HTS_INCLUDE_DIR AND HTS_LIBRARY)
        message(STATUS "Found htslib: ${HTS_LIBRARY}")
        set(HTS_INCLUDE_DIRS ${HTS_INCLUDE_DIR})
        set(HTS_LINK_LIBRARIES ${HTS_LIBRARY})
    else()
        message(FATAL_ERROR
            "htslib not found. Install it or set -DHTSLIB_ROOT=/path/to/htslib\n"
            "  brew install htslib          # macOS\n"
            "  apt-get install libhts-dev   # Ubuntu\n"
            "  conda install -c bioconda htslib")
    endif()
endif()

# ---- build splat_process binary ---------------------------------------------
add_executable(splat_process
    src/process_bam.cpp
    src/main.cpp
)

target_include_directories(splat_process PRIVATE
    src
    ${HTS_INCLUDE_DIRS}
)

target_link_libraries(splat_process PRIVATE
    ${HTS_LINK_LIBRARIES}
)

# Install to build/ by default (Snakefile references this)
install(TARGETS splat_process DESTINATION .)
