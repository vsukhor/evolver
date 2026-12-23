cmake_minimum_required(VERSION 3.21)
project(evolver VERSION 2.70 LANGUAGES C)

# Same as the Makefile: optimise by default, and keep assertions (no -DNDEBUG).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
string(REGEX REPLACE "[-/]DNDEBUG" "" CMAKE_C_FLAGS_RELEASE "${CMAKE_C_FLAGS_RELEASE}")

# The sources are C89 with a few features of C99, such as // comments and
# "long long". Extensions are on for the POSIX functions.
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS ON)

option(EVOLVER_WERROR "Treat compiler warnings as errors" ON)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/bin")
# Visual Studio would otherwise add a directory named after the build type.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASE "${PROJECT_SOURCE_DIR}/bin")

set(OpenGL_GL_PREFERENCE GLVND)
set(THREADS_PREFER_PTHREAD_FLAG ON)
if(WIN32 AND NOT MSVC)
  message(FATAL_ERROR "On Windows, use Visual C++; other compilers are not supported.")
endif()
find_package(OpenGL REQUIRED)
if(NOT APPLE) # macOS has GLUT as a framework
  find_package(GLUT REQUIRED)
endif()
if(NOT WIN32)
  find_package(Threads REQUIRED)
endif()

# Listed by name: src/ also has files for other systems and graphics libraries.
# lexyy.c, ytab.c and ytab.h are generated files kept in src/; as in the
# Makefile, they are not regenerated from datafile.lex and command.yac.
set(sources
  alice bk boundary calcforc check cnstrnt command curtest diffuse display
  dodecGroup dump eval_all eval_sec evalmore evaltree exprint filgraph filml
  filmq fixvol gauss geomgraph glutgraph grapher graphgen help hessian hessian2
  hessian3 hidim iterate khyp klein knot1 knot2 knot3 kusner lagrange lexinit
  lexinit2 lexyy machine matrix meanint method1 method2 method3 method4 method5
  metis metric mindeg model modify mvgraph odrv painter pixgraph popfilm psgraph
  quantity query quotient registry sdrv simequi2 simplex skeleton softimag
  sqcurve sqcurve2 sqcurve3 storage stringl stringq symtable teix tmain tordup
  torus torvol trirevis userfunc userio utility variable veravg verpopst wulff
  yexparse ytab zoom)
list(TRANSFORM sources REPLACE "(.+)" "src/\\1.c")

add_executable(evolver ${sources})

if(MSVC)
  # /W4 is the counterpart of -Wall -Wextra -pedantic. Turned off are warnings
  # that those options do not give either:
  #   4244 4245 4267 4305 4310  conversions that can lose data
  #   4057                      pointers to types that differ only in sign
  #   4127                      constant condition
  #   4131                      old-style function definition (bison's skeleton)
  #   4204 4221                 initialisers that C99 allows
  #   4324                      structure padded for alignment
  #   4456 4457 4458 4459       declaration hides another one
  #   4611                      setjmp and C++ destructors
  #   4702                      unreachable code
  #   4706                      assignment used as a condition
  #   4996                      "deprecated" standard functions such as strcpy
  target_compile_options(evolver PRIVATE /W4
    /wd4244 /wd4245 /wd4267 /wd4305 /wd4310 /wd4057 /wd4127 /wd4131 /wd4204
    /wd4221 /wd4324 /wd4456 /wd4457 /wd4458 /wd4459 /wd4611 /wd4702 /wd4706
    /wd4996)
  if(EVOLVER_WERROR)
    target_compile_options(evolver PRIVATE /WX)
  endif()
else()
  target_compile_options(evolver PRIVATE -Wall -Wextra -pedantic)
  if(EVOLVER_WERROR)
    target_compile_options(evolver PRIVATE -Werror)
  endif()
endif()

if(WIN32)
  target_compile_definitions(evolver PRIVATE WIN32 MSC WINTHREADS OOGL)
  target_link_libraries(evolver PRIVATE GLUT::GLUT OpenGL::GLU OpenGL::GL psapi)
  # As on Linux; the default of 1 MB is small for the arrays on the stack.
  target_link_options(evolver PRIVATE /STACK:8388608)
elseif(APPLE)
  target_compile_definitions(evolver PRIVATE LINUX MAC_OS_X OOGL PTHREADS GL_SILENCE_DEPRECATION)
  target_link_libraries(evolver PRIVATE "-framework GLUT" "-framework OpenGL" Threads::Threads)
else()
  target_compile_definitions(evolver PRIVATE LINUX OOGL PTHREADS)
  # GLUT::GLUT also names X libraries that evolver does not use; leave them out.
  target_link_options(evolver PRIVATE -Wl,--as-needed)
  target_link_libraries(evolver PRIVATE
    GLUT::GLUT OpenGL::GLU OpenGL::GL Threads::Threads m)
endif()
