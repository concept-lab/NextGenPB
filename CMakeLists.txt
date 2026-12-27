cmake_minimum_required(VERSION 3.18)

project(nextgenpb_lite LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Preserve RPATHs to linked libraries (e.g. inside a Pixi/Conda prefix) on install
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
if(DEFINED ENV{CONDA_PREFIX})
  list(APPEND CMAKE_INSTALL_RPATH "$ENV{CONDA_PREFIX}/lib")
endif()

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(ExternalProject)
include(FetchContent)
include(ProcessorCount)
ProcessorCount(NPROC)
if(NPROC EQUAL 0)
  set(NPROC 2)
endif()

option(NGPB_ENABLE_OPENMP "Build LIS with OpenMP support if available" ON)
set(P4EST_ROOT "" CACHE PATH "Optional pre-installed no-MPI p4est prefix")
set(LIS_ROOT "" CACHE PATH "Optional pre-installed no-MPI LIS prefix")

# ---------------------------------------------------------------------------
# System dependencies (zlib, CGAL, Boost, Threads, optional OpenMP / TBB)
# ---------------------------------------------------------------------------
find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)
find_package(CGAL REQUIRED)
find_package(TBB REQUIRED)
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()
find_package(Boost REQUIRED COMPONENTS thread filesystem OPTIONAL_COMPONENTS system)

set(NGPB_USE_OPENMP OFF)
if(NGPB_ENABLE_OPENMP)
  find_package(OpenMP)
  if(OpenMP_C_FOUND)
    set(NGPB_USE_OPENMP ON)
  endif()
endif()

# ---------------------------------------------------------------------------
# 1. p4est (built without MPI, static)
# ---------------------------------------------------------------------------
if(P4EST_ROOT)
  set(P4EST_INCLUDE_DIR "${P4EST_ROOT}/include")
  find_library(P4EST_LIB NAMES p4est PATHS "${P4EST_ROOT}/lib" "${P4EST_ROOT}/lib64" NO_DEFAULT_PATH REQUIRED)
  find_library(SC_LIB NAMES sc PATHS "${P4EST_ROOT}/lib" "${P4EST_ROOT}/lib64" NO_DEFAULT_PATH REQUIRED)
  add_library(p4est::p4est UNKNOWN IMPORTED)
  set_target_properties(p4est::p4est PROPERTIES
    IMPORTED_LOCATION "${P4EST_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${P4EST_INCLUDE_DIR}"
  )
  add_library(p4est::sc UNKNOWN IMPORTED)
  set_target_properties(p4est::sc PROPERTIES
    IMPORTED_LOCATION "${SC_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${P4EST_INCLUDE_DIR}"
  )
else()
  set(P4EST_INSTALL_DIR "${CMAKE_BINARY_DIR}/deps/p4est")
  set(P4EST_INCLUDE_DIR "${P4EST_INSTALL_DIR}/include")
  set(P4EST_LIB "${P4EST_INSTALL_DIR}/lib/libp4est.a")
  set(SC_LIB "${P4EST_INSTALL_DIR}/lib/libsc.a")
  file(MAKE_DIRECTORY "${P4EST_INCLUDE_DIR}")

  set(P4EST_CPPFLAGS "$ENV{CPPFLAGS}")
  set(P4EST_LDFLAGS "$ENV{LDFLAGS}")
  if(DEFINED ENV{CONDA_PREFIX})
    set(P4EST_CPPFLAGS "-I$ENV{CONDA_PREFIX}/include ${P4EST_CPPFLAGS}")
    set(P4EST_LDFLAGS "-L$ENV{CONDA_PREFIX}/lib -Wl,-rpath,$ENV{CONDA_PREFIX}/lib ${P4EST_LDFLAGS}")
  else()
    if(ZLIB_INCLUDE_DIRS AND NOT ZLIB_INCLUDE_DIRS STREQUAL "/usr/include")
      set(P4EST_CPPFLAGS "-I${ZLIB_INCLUDE_DIRS} ${P4EST_CPPFLAGS}")
    endif()
    if(ZLIB_LIBRARIES)
      get_filename_component(_ZLIB_LIB_DIR "${ZLIB_LIBRARIES}" DIRECTORY)
      if(_ZLIB_LIB_DIR AND NOT _ZLIB_LIB_DIR STREQUAL "/usr/lib" AND NOT _ZLIB_LIB_DIR STREQUAL "/usr/lib/x86_64-linux-gnu")
        set(P4EST_LDFLAGS "-L${_ZLIB_LIB_DIR} -Wl,-rpath,${_ZLIB_LIB_DIR} ${P4EST_LDFLAGS}")
      endif()
    endif()
  endif()

  ExternalProject_Add(p4est_ep
    URL "https://github.com/cburstedde/p4est/releases/download/v2.8.6/p4est-2.8.6.tar.gz"
    URL_HASH SHA256=46ee0c6e5a24f45be97fba743f5ef3d9618c075b023e9421ded9fc8cf7811300
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    PREFIX "${CMAKE_BINARY_DIR}/deps/p4est_build"
    CONFIGURE_COMMAND <SOURCE_DIR>/configure
      --prefix=${P4EST_INSTALL_DIR}
      --disable-mpi
      --enable-static
      --disable-shared
      --without-blas
      --without-lapack
      "CC=${CMAKE_C_COMPILER}"
      "CFLAGS=-O2 -fPIC"
      "CPPFLAGS=${P4EST_CPPFLAGS}"
      "LDFLAGS=${P4EST_LDFLAGS}"
      "LIBS=-lm"
    BUILD_COMMAND make -j${NPROC}
    INSTALL_COMMAND make install
    BUILD_BYPRODUCTS "${P4EST_LIB}" "${SC_LIB}"
  )

  add_library(p4est::sc STATIC IMPORTED)
  set_target_properties(p4est::sc PROPERTIES
    IMPORTED_LOCATION "${SC_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${P4EST_INCLUDE_DIR}"
  )
  add_dependencies(p4est::sc p4est_ep)

  add_library(p4est::p4est STATIC IMPORTED)
  set_target_properties(p4est::p4est PROPERTIES
    IMPORTED_LOCATION "${P4EST_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${P4EST_INCLUDE_DIR}"
    INTERFACE_LINK_LIBRARIES "p4est::sc;ZLIB::ZLIB;m"
  )
  add_dependencies(p4est::p4est p4est_ep)
endif()

# ---------------------------------------------------------------------------
# 2. LIS (built without MPI, static)
# ---------------------------------------------------------------------------
if(LIS_ROOT)
  set(LIS_INCLUDE_DIR "${LIS_ROOT}/include")
  find_library(LIS_LIB NAMES lis PATHS "${LIS_ROOT}/lib" "${LIS_ROOT}/lib64" NO_DEFAULT_PATH REQUIRED)
  add_library(lis::lis UNKNOWN IMPORTED)
  set_target_properties(lis::lis PROPERTIES
    IMPORTED_LOCATION "${LIS_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${LIS_INCLUDE_DIR}"
  )
else()
  set(LIS_INSTALL_DIR "${CMAKE_BINARY_DIR}/deps/lis")
  set(LIS_INCLUDE_DIR "${LIS_INSTALL_DIR}/include")
  set(LIS_LIB "${LIS_INSTALL_DIR}/lib/liblis.a")
  file(MAKE_DIRECTORY "${LIS_INCLUDE_DIR}")

  set(LIS_EXTRA_FLAGS "")
  if(NGPB_USE_OPENMP)
    list(APPEND LIS_EXTRA_FLAGS "--enable-omp")
  endif()

  ExternalProject_Add(lis_ep
    URL "https://www.ssisc.org/lis/dl/lis-2.1.6.zip"
    URL_HASH SHA256=7e2c4c5a1b96d2aa21fe799c073d7ca3cd5be79f350593d83102e37ca9780821
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    PREFIX "${CMAKE_BINARY_DIR}/deps/lis_build"
    BUILD_IN_SOURCE TRUE
    CONFIGURE_COMMAND sh -c "chmod 755 configure config/install-sh && ./configure --prefix=${LIS_INSTALL_DIR} --enable-static --disable-shared ${LIS_EXTRA_FLAGS} CC='${CMAKE_C_COMPILER}' CFLAGS='-O2 -fPIC'"
    BUILD_COMMAND make -j${NPROC}
    INSTALL_COMMAND make install
    BUILD_BYPRODUCTS "${LIS_LIB}"
  )

  add_library(lis::lis STATIC IMPORTED)
  set_target_properties(lis::lis PROPERTIES
    IMPORTED_LOCATION "${LIS_LIB}"
    INTERFACE_INCLUDE_DIRECTORIES "${LIS_INCLUDE_DIR}"
  )
  if(NGPB_USE_OPENMP)
    set_property(TARGET lis::lis PROPERTY INTERFACE_LINK_LIBRARIES OpenMP::OpenMP_C m)
  else()
    set_property(TARGET lis::lis PROPERTY INTERFACE_LINK_LIBRARIES m)
  endif()
  add_dependencies(lis::lis lis_ep)
endif()

# ---------------------------------------------------------------------------
# 3. NanoShaper (static library built from fetched upstream sources)
# ---------------------------------------------------------------------------
FetchContent_Declare(
  nanoshaper
  URL "https://gitlab.iit.it/SDecherchi/nanoshaper/-/archive/6fbbc68ccbb4eaadc196f1053d6e826d54ed8fe4/nanoshaper-6fbbc68ccbb4eaadc196f1053d6e826d54ed8fe4.tar.gz"
  URL_HASH SHA256=09ea22b77caf39dda144e08aebba30debb375f9b5041672632fa326c9d4e86c8
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_GetProperties(nanoshaper)
if(NOT nanoshaper_POPULATED)
  FetchContent_Populate(nanoshaper)
endif()

file(GLOB NANOSHAPER_TOP_SRC "${nanoshaper_SOURCE_DIR}/src/*.cpp")
set_source_files_properties(
  "${nanoshaper_SOURCE_DIR}/src/main.cpp"
  PROPERTIES COMPILE_DEFINITIONS "main=nanoshaper_standalone_main"
)
set(NANOSHAPER_SOURCES
  ${NANOSHAPER_TOP_SRC}
  "${nanoshaper_SOURCE_DIR}/src/sturm/sturm.cpp"
  "${nanoshaper_SOURCE_DIR}/src/sturm/util.cpp"
  "${nanoshaper_SOURCE_DIR}/src/ply/ply.cpp"
  "${nanoshaper_SOURCE_DIR}/src/ConfigFile/ConfigFile.cpp"
)

add_library(NanoShaper OBJECT ${NANOSHAPER_SOURCES})
target_include_directories(NanoShaper PUBLIC
  "${nanoshaper_SOURCE_DIR}/src"
  "${nanoshaper_SOURCE_DIR}/src/ConfigFile"
  "${nanoshaper_SOURCE_DIR}/src/jama"
  "${nanoshaper_SOURCE_DIR}/src/tnt"
  "${nanoshaper_SOURCE_DIR}/src/sturm"
  "${nanoshaper_SOURCE_DIR}/src/octree"
)
target_compile_definitions(NanoShaper PUBLIC
  ENABLE_CGAL
  ENABLE_BOOST_THREADS
)
target_link_libraries(NanoShaper PUBLIC
  CGAL::CGAL
  Boost::thread
  Boost::filesystem
  Threads::Threads
)
if(TARGET Boost::system)
  target_link_libraries(NanoShaper PUBLIC Boost::system)
endif()
include(CGAL_TBB_support)
if(TARGET CGAL::TBB_support)
  target_link_libraries(NanoShaper PUBLIC CGAL::TBB_support)
else()
  target_compile_definitions(NanoShaper PUBLIC CGAL_LINKED_WITH_TBB)
  target_link_libraries(NanoShaper PUBLIC TBB::tbb)
endif()

# ---------------------------------------------------------------------------
# 4. BIMPP Lite (vendored MPI-free, Octave-free, MUMPS-free subset)
# ---------------------------------------------------------------------------
add_library(bimpp_lite STATIC
  third_party/bimpp_lite/bimutils.cpp
  third_party/bimpp_lite/bim_ordering.cpp
  third_party/bimpp_lite/bim_sparse.cpp
  third_party/bimpp_lite/bim_sparse_distributed.cpp
  third_party/bimpp_lite/bim_distributed_vector.cpp
  third_party/bimpp_lite/tmesh_3d.cpp
  third_party/bimpp_lite/quad_operators_3d.cpp
)
target_include_directories(bimpp_lite PUBLIC
  "${CMAKE_CURRENT_SOURCE_DIR}/third_party/bimpp_lite"
)
target_compile_definitions(bimpp_lite PUBLIC BIM_TIMING)
target_link_libraries(bimpp_lite PUBLIC p4est::p4est p4est::sc Boost::headers)

# ---------------------------------------------------------------------------
# 5. NextGenPB Lite executable (ngpb-lite)
# ---------------------------------------------------------------------------
add_executable(ngpb-lite
  src/poisson_boltzmann.cpp
  src/pb_class.cpp
  src/raytracer.cpp
  src/readpdb.cpp
  src/vtk_class.cpp
)
target_include_directories(ngpb-lite PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/addons"
)
target_compile_definitions(ngpb-lite PRIVATE BIM_TIMING)
target_link_libraries(ngpb-lite PRIVATE
  bimpp_lite
  NanoShaper
  lis::lis
  p4est::p4est
  p4est::sc
  ZLIB::ZLIB
  Threads::Threads
  m
)

if(SKBUILD)
  install(TARGETS ngpb-lite RUNTIME DESTINATION nextgenpb_lite/bin)
  set(notices nextgenpb_lite/licenses)
  install(FILES third_party/bimpp_lite/COPYING DESTINATION ${notices}/bimpp)
  install(FILES "${nanoshaper_SOURCE_DIR}/license.txt" DESTINATION ${notices}/nanoshaper)
  file(STRINGS "${nanoshaper_SOURCE_DIR}/src/ConfigFile/ConfigFile.h" config_license LIMIT_COUNT 23)
  list(JOIN config_license "\n" config_license)
  file(WRITE "${CMAKE_BINARY_DIR}/ConfigFile.txt" "${config_license}\n")
  install(FILES "${CMAKE_BINARY_DIR}/ConfigFile.txt" DESTINATION ${notices}/nanoshaper)
  if(TARGET lis_ep)
    ExternalProject_Get_Property(lis_ep SOURCE_DIR)
    install(FILES "${SOURCE_DIR}/COPYING" DESTINATION ${notices}/lis)
  endif()
  if(TARGET p4est_ep)
    ExternalProject_Get_Property(p4est_ep SOURCE_DIR)
    install(DIRECTORY "${SOURCE_DIR}/" DESTINATION ${notices}/p4est
      FILES_MATCHING PATTERN "COPYING" PATTERN "AUTHORS" PATTERN "LICENSE")
  endif()
  if(NGPB_WHEEL_NOTICES)
    install(DIRECTORY "${NGPB_WHEEL_NOTICES}/" DESTINATION ${notices})
  endif()
else()
  install(TARGETS ngpb-lite RUNTIME DESTINATION bin)
endif()
