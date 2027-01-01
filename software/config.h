/* FSA 1.15.9 single-process build. Replaces the Autoconf header for this target. */
#pragma once
#define PACKAGE "fsa"
#define PACKAGE_STRING "FSA 1.15.9"
#define HAVE_STDINT_H 1
#ifdef __linux__
#define HAVE_STRUCT_SYSINFO_TOTALRAM 1
#define HAVE_STRUCT_SYSINFO_MEM_UNIT 1
#endif
