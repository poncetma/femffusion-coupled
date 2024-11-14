##
#  CMake script for time diffusion project
##

# Set the name of the project and target:
SET(TARGET "femffusion")
# Declare all source files the target consists of:
FILE(GLOB_RECURSE TARGET_SRC  "*.cc")
FILE(GLOB_RECURSE TARGET_INC  "*.h")
SET(TARGET_SRC ${TARGET_SRC}  ${TARGET_INC})

#DEAL_II_INITIALIZE_CACHED_VARIABLES()
#INCLUDE_DIRECTORIES(${CMAKE_SOURCE_DIR}/include)

# Set the executable
ADD_EXECUTABLE(${TARGET} ${TARGET_SRC})

# Usually, you will not need to modify anything beyond this point...
CMAKE_MINIMUM_REQUIRED(VERSION 2.8.8)


FIND_PACKAGE(deal.II 9.1.1 QUIET
  HINTS ${deal.II_DIR} ${DEAL_II_DIR} ../ ../../ $ENV{DEAL_II_DIR}
  )
IF(NOT ${deal.II_FOUND})
  MESSAGE(FATAL_ERROR "\n"
    "*** Could not locate deal.II. ***\n\n"
    "You may want to either pass a flag -DDEAL_II_DIR=/path/to/deal.II to cmake\n"
    "or set an environment variable \"DEAL_II_DIR\" that contains this path."
    )
ENDIF()
#
# Are all dependencies fullfilled?
#
IF(NOT DEAL_II_WITH_PETSC OR NOT DEAL_II_WITH_SLEPC)
  MESSAGE(FATAL_ERROR "
Error! The deal.II library found at ${DEAL_II_PATH} was not configured with
    DEAL_II_WITH_PETSC = ON
    DEAL_II_WITH_SLEPC = ON
which is required for this tutorial step."
    )
ENDIF()

PROJECT(${TARGET})
#SET (TARGET ${TARGET}.exe)
# Set the executable
#ADD_EXECUTABLE(${TARGET} ${TARGET_SRC})

DEAL_II_SETUP_TARGET(${TARGET} RELEASE)
#DEAL_II_INITIALIZE_CACHED_VARIABLES()


#DEAL_II_INVOKE_AUTOPILOT()

#Try moving this to the end, since DEAL_II_INVOKE_AUTOPILOT() does important stuff

#--Copy stuff related to preCICE from the elasticity solver example
# the environment variable precice_DIR is searched by default
FIND_PACKAGE(precice 3.0
        #HINTS ${precice_DIR} ${PRECICE_DIR} $ENV{PRECICE_DIR}
  )
  
IF(NOT ${precice_FOUND})
   MESSAGE(FATAL_ERROR "\n"
    "*** Could not locate a (sufficiently recent) version of preCICE. ***\n\n"
    "You may want to either pass a flag -Dprecice_DIR=/path/to/precice to cmake\n"
    "(where the path points to the installation prefix or the build directory)\n"
    " or set an environment variable \"precice_DIR\" that contains this path."
    )
ENDIF()
MESSAGE(STATUS "Using the preCICE version found at ${precice_DIR}")

TARGET_LINK_LIBRARIES(${TARGET} precice::precice)
