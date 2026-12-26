m4_include([version.m4])
AC_INIT([FSA], VERSION_NUMBER, [fsa@math.berkeley.edu])

AC_CONFIG_SRCDIR([config.h.in])
AC_CONFIG_HEADERS([config.h])
AC_CONFIG_AUX_DIR([build-aux])

 # Make sure CXXFLAGS is defined so that AC_PROG_CXX doesn't set it.
CXXFLAGS="$CXXFLAGS"

# Checks for programs.
AC_PROG_AWK
AC_PROG_CXX
AC_PROG_CC
AC_PROG_MAKE_SET
AC_PROG_RANLIB
AC_PROG_INSTALL

# Checks for header files.
AC_CHECK_HEADERS([stdlib.h string.h unistd.h])

# Checks for typedefs, structures, and compiler characteristics.
AC_HEADER_STDBOOL
AC_C_INLINE
AC_TYPE_PID_T
AC_TYPE_SIZE_T
AC_CHECK_TYPES([ptrdiff_t])

# Checks for library functions.
AC_FUNC_FORK
AC_CHECK_FUNCS([floor memmove pow regcomp sqrt strchr strcspn strspn strstr])

# Add options for compiler flags
AC_ARG_ENABLE([optim],
              [AS_HELP_STRING([--enable-optim@<:@=0|1|2|3@:>@],
	                      [set optimization level (default is 3)])],
              [if test "x$enable_optim" = xyes; then enable_optim=3; fi],
              [enable_optim=3])
AC_ARG_ENABLE([debug],
              [AS_HELP_STRING([--enable-debug],
	                      [enable debugging info (default is no)])],
              [], [enable_debug=no])

AC_ARG_ENABLE([profile],
              [AS_HELP_STRING([--enable-profile],
	                      [enable profiling (default is no)])],
              [], [enable_profile=no])
AC_ARG_ENABLE([fast-math],
              [AS_HELP_STRING([--disable-fast-math],
	                      [disable fast-math optimization])],
              [], [enable_fast_math=yes])

# Set compiler flags according to specified options
AS_IF([test "x$enable_optim" != xno], [CXXFLAGS="$CXXFLAGS -O$enable_optim"])
AS_IF([test "x$enable_debug" = xyes],
      [CXXFLAGS="$CXXFLAGS -g -DDEBUG"],
      [CXXFLAGS="$CXXFLAGS -DNDEBUG"])
AS_IF([test "x$enable_profile" = xyes], [CXXFLAGS="$CXXFLAGS -pg"])
AS_IF([test "x$enable_fast_math" = xyes], [CXXFLAGS="$CXXFLAGS -ffast-math"])

# Add option for compiling for condor standard environment
AC_ARG_ENABLE([condor],
              [AS_HELP_STRING([--enable-condor],
	                      [Build for condor standard environment
                               (default is no)])],
              [], [enable_condor=no])

# Set compiler depending on condor option
AS_IF([test "x$enable_condor" = xyes],
      [AC_CHECK_PROG([has_condor],[condor_compile],["yes"])
       if test "x$has_condor" = xyes ; then
          CXX="condor_compile $CXX"; CC="condor_compile $CC";
       else
          AC_MSG_FAILURE([--enable-condor given, but condor_compile was not found in path])
       fi])


# Add option for building applet.
AC_ARG_ENABLE([applet],
              [AS_HELP_STRING([--enable-applet],
	                      [Build the MAD GUI as an applet
                               (default is no)])],
              [],
	      [enable_applet=no])

# Define whether to use applet or not.
AS_IF([test "x$enable_applet" = xyes],
      [MAD_MAIN_CLASS=mad.MadApplet],
      [MAD_MAIN_CLASS=mad.MAD])
AC_ARG_VAR([MAD_MAIN_CLASS],[Main class for MAD GUI])

# Add option for using mummer
AC_ARG_WITH([mummer],
            [AS_HELP_STRING([--with-mummer@<:@=yes|no|check|PATH@:>@],
                            [Use mummer for aligning long sequences. Specify
                             PATH to mummer executable if not in current path.
                             [check]])],
            [],
	    [with_mummer=check])

# Search for mummer executable if not specified
AS_IF([test "x$with_mummer" = xcheck || test "x$with_mummer" = xyes],
      [AC_PATH_PROG([MUMMER_EXEC],[mummer],["no"])],
      [MUMMER_EXEC=$with_mummer])

# Check mummer executable and if everything is correct, define macro
AS_IF([test "x$MUMMER_EXEC" = xno && test "x$with_mummer" = xyes],
      [AC_MSG_FAILURE([--with-mummer given, but mummer was not found in path])],
      [test "x$MUMMER_EXEC" != xno && test ! -x $MUMMER_EXEC],
      [AC_MSG_FAILURE(["$MUMMER_EXEC" is not a valid mummer executable])],
      [test "x$MUMMER_EXEC" != xno],
      [AC_DEFINE_UNQUOTED([MUMMER_EXEC],["$MUMMER_EXEC"],[Path to mummer])])

# Checks for structures/functions that can be used to determine system memory
AC_CHECK_MEMBERS([struct sysinfo.totalram], [], [], [#include <sys/sysinfo.h>])
AC_CHECK_DECLS([sysctl, CTL_HW, HW_PHYSMEM], [], [], [#include <sys/sysctl.h>])

AM_INIT_AUTOMAKE([-Wall -Werror tar-ustar foreign])

AC_CONFIG_FILES([Makefile
                 src/fsa/Makefile
                 src/annealing/Makefile
                 src/util/Makefile
                 src/seq/Makefile
                 display/Makefile
		 display/mad/manifest.mf
                 perl/Makefile
                 examples/Makefile
		 doc/Makefile
		 doc/version.tex])

AC_OUTPUT
