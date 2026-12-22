# Platform-specific workarounds.
#
# Each quirk below states which platforms it applies to and what goes wrong without it.
# Keep the conditions as narrow as possible. Quirks are part of igraph, not user options:
# they record what is needed for igraph to build and work correctly out of the box.
#
# Anything a quirk changes must also be visible to CMake's feature checks
# (check_symbol_exists() etc.), so that checks and build see the same headers.
# This file is include()d before any check is run. Checks may use
# cmake_push_check_state() and cmake_pop_check_state() to isolate their own settings,
# but must not pass the RESET option, which would discard the quirks.
#
# Attention: _POSIX_C_SOURCE is not usually suitable as a quirk. On several systems
# (FreeBSD, OpenBSD, Solaris, macOS) it hides interfaces that the system's own C and
# C++ headers rely on, and breaks the build.

# Define a preprocessor macro for the build and for all subsequent feature checks.
# This must be a macro, not a function: a function would only modify a local copy of
# CMAKE_REQUIRED_DEFINITIONS.
macro(igraph_quirk_definition definition reason)
  add_compile_definitions(${definition})
  list(APPEND CMAKE_REQUIRED_DEFINITIONS "-D${definition}")
  message(STATUS "Platform quirk: defining ${definition} (${reason})")
endmacro()

# MinGW-w64 only: by default, printf/scanf come from the Microsoft C runtime that the
# toolchain targets, either the UCRT or the old msvcrt.dll. msvcrt.dll is not
# C99-conforming. It also treats long double as double.
# __USE_MINGW_ANSI_STDIO selects mingw-w64's own C99-conforming implementation.
if(MINGW)
  igraph_quirk_definition(__USE_MINGW_ANSI_STDIO=1 "C99-conforming stdio on MinGW")
endif()
