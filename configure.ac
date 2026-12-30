# The version lives in src/definitions.h (MIGRATEVERSION), which is what the
# program prints. Read it here so configure cannot drift behind a bump, as it
# had (configure said 7.0.150 while the program said 7.0.152). CMakeLists.txt
# reads the same line. m4_esyscmd_s runs at autoreconf time, so after bumping
# the version regenerate configure with `autoreconf -f -i`: without -f,
# autom4te.cache replays the previous expansion and configure keeps reporting
# the old version (seen while making this very change).
AC_INIT([migrate-n],
        m4_esyscmd_s([awk '/define MIGRATEVERSION/ {gsub(/"/, "", $3); print $3}' src/definitions.h]),
        [beerli@fsu.edu])
AC_CONFIG_SRCDIR([src/main.c])
AC_CONFIG_HEADERS([config.h])
AC_CONFIG_MACRO_DIRS([m4])
AM_INIT_AUTOMAKE([foreign subdir-objects])

AC_PROG_CC
AC_PROG_CXX
AC_PROG_INSTALL

# No native Windows build: MinGW (also MSYS2 UCRT64 and MINGW64) has no
# sys/resource.h, execinfo.h, strsep or drand48. Say so here instead of failing
# in the middle of make. WSL2 and Cygwin do not define _WIN32.
AC_MSG_CHECKING([for a Unix-like system])
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([[
#ifdef _WIN32
#error native Windows
#endif
]], [])],
  [AC_MSG_RESULT([yes])],
  [AC_MSG_RESULT([no])
   AC_MSG_ERROR([this compiler builds native Windows programs, which migrate does not support.
  On Windows use WSL2 with Ubuntu (in PowerShell: wsl --install -d Ubuntu)
  and build migrate there as on Linux; see README.])])

AC_CHECK_LIB([m], [pow], [MATHLIBS="-lm"], [MATHLIBS=""])
AC_SUBST([MATHLIBS])

# --- MPI (optional) ----------------------------------------------------
# migrate-n-mpi is built only when a working MPI C wrapper is found. The old
# code ran `mpicc -showme:compile` unconditionally, so on a machine without
# MPI it left MPICC=mpicc, built migrate-n-mpi anyway and failed at the link
# step with "mpicc: command not found" -- after compiling everything.
AC_ARG_VAR([MPICC], [MPI C compiler wrapper (default: mpicc or mpiicc, if found)])
AC_ARG_VAR([MPICFLAGS], [MPI compile flags (default: asked from MPICC)])
AC_ARG_VAR([MPILIBS], [MPI link flags (default: asked from MPICC)])
AC_ARG_ENABLE([mpi],
  [AS_HELP_STRING([--disable-mpi],
    [do not build migrate-n-mpi even when an MPI compiler is found])],
  [enable_mpi=$enableval], [enable_mpi=auto])

have_mpi=no
if test "x$enable_mpi" != xno; then
  if test -z "$MPICC"; then
    AC_CHECK_PROGS([MPICC], [mpicc mpiicc], [])
  fi
  if test -n "$MPICC"; then
    AC_MSG_CHECKING([whether $MPICC reports its compile and link flags])
    mpi_c=`$MPICC -showme:compile 2>/dev/null`
    mpi_l=`$MPICC -showme:link 2>/dev/null`
    if test -n "$mpi_c" || test -n "$mpi_l"; then
      # Open MPI
      test -n "$MPICFLAGS" || MPICFLAGS=$mpi_c
      test -n "$MPILIBS"   || MPILIBS=$mpi_l
      have_mpi=yes
      AC_MSG_RESULT([yes])
    elif $MPICC -E - < /dev/null > /dev/null 2>&1; then
      # MPICH, Intel MPI and the Cray wrappers do not answer -showme, but
      # they already carry the right flags, so use the wrapper as it is.
      have_mpi=yes
      AC_MSG_RESULT([no, using $MPICC as the compiler directly])
    else
      AC_MSG_RESULT([no, and it does not run])
    fi
  fi
  if test "x$have_mpi" = xno && test "x$enable_mpi" = xyes; then
    AC_MSG_ERROR([--enable-mpi was given but no working MPI C wrapper was found.
  Install Open MPI or MPICH, or name the wrapper yourself:
    ./configure MPICC=/path/to/mpicc])
  fi
fi
AM_CONDITIONAL([HAVE_MPI], [test "x$have_mpi" = xyes])
AC_SUBST([MPICC])
AC_SUBST([MPICFLAGS])
AC_SUBST([MPILIBS])

# Always-on preprocessor macros
CPPFLAGS="$CPPFLAGS -DPRETTY -DNEWVERSION -D_REENTRANT"

# Optional: enable debug mode
AC_ARG_ENABLE(debug,
  [AS_HELP_STRING([--enable-debug], [Enable debug build with -g and -Wall])],
  [enable_debug=$enableval],
  [enable_debug=no])
AM_CONDITIONAL([DEBUG_MODE], [test "$enable_debug" = "yes"])
if test "$enable_debug" = "yes"; then
  CFLAGS="-g -Wall -DDEBUG"
  CXXFLAGS="-g -Wall -DDEBUG"
else
  CFLAGS="-O3 -DNDEBUG"
  CXXFLAGS="-O3 -DNDEBUG"
fi
# --- zlib --------------------------------------------------------------
# Found through pkg-config when that is available, otherwise by a plain
# header-and-library check. pkg-config alone is not enough: macOS ships zlib
# (SDK headers and libz.tbd) but no zlib.pc, and Homebrew's zlib is keg-only,
# so on a stock Mac the old PKG_CHECK_MODULES silently took its not-found
# branch and the build quietly lost compressed-file support. m4_ifdef also
# keeps a machine without pkg-config's m4 macros from producing a configure
# script that dies on an unexpanded PKG_CHECK_MODULES.
AC_ARG_WITH([zlib],
  [AS_HELP_STRING([--without-zlib],
    [build without zlib; gzipped files can then not be read or written])],
  [], [with_zlib=yes])

have_zlib=no
if test "x$with_zlib" != xno; then
  m4_ifdef([PKG_CHECK_MODULES],
    [PKG_CHECK_MODULES([ZLIB], [zlib], [have_zlib=yes], [have_zlib=no])],
    [AC_MSG_NOTICE([pkg-config m4 macros not installed; looking for zlib directly])])
  if test "x$have_zlib" = xno; then
    AC_CHECK_HEADER([zlib.h],
      [AC_CHECK_LIB([z], [deflate],
        [have_zlib=yes
         ZLIB_CFLAGS=""
         ZLIB_LIBS="-lz"])])
  fi
  if test "x$have_zlib" = xno; then
    AC_MSG_ERROR([zlib was not found.

  zlib is needed to read and write gzipped files. Install it with

    sudo apt-get install zlib1g-dev     (Ubuntu/Debian)
    sudo dnf install zlib-devel         (Fedora/RHEL)
    xcode-select --install              (macOS: the SDK carries zlib)

  or build without it: ./configure --without-zlib

  Note: lib/zlib in this tree is upstream zlib kept for reference only.
  The build does not compile it, so having it there does not help.])
  fi
fi
AM_CONDITIONAL([USE_SYSTEM_ZLIB], [test "x$have_zlib" = xyes])
AC_SUBST([ZLIB_CFLAGS])
AC_SUBST([ZLIB_LIBS])

# libharu: the bundled lib/haru (synced from libharu-pdfua, which carries
# fixes that tagged PDF reports need) unless --with-system-libhpdf. A system
# libharu is tested for the /ToUnicode CMap fix (tools/check_libhpdf_tounicode.c);
# --with-system-libhpdf=force links it without that test.
AC_ARG_WITH([system-libhpdf],
  [AS_HELP_STRING([--with-system-libhpdf@<:@=force@:>@],
    [link a system libharu (pkg-config libhpdf) instead of the bundled one; it is
     checked for the /ToUnicode fix of libharu-pdfua, force skips the check @<:@no@:>@])],
  [], [with_system_libhpdf=no])
have_libhpdf=no
if test "x$with_system_libhpdf" != xno; then
  m4_ifdef([PKG_CHECK_MODULES],
    [PKG_CHECK_MODULES([LIBHPDF], [libhpdf], [have_libhpdf=yes],
      [AC_MSG_ERROR([--with-system-libhpdf: pkg-config finds no libhpdf; drop the option to use the bundled libharu])])],
    [AC_MSG_ERROR([--with-system-libhpdf needs pkg-config and its m4 macros, which are not
  installed here. Install pkg-config, or drop the option to use the bundled
  libharu in lib/haru.])])
  if test "x$with_system_libhpdf" = xforce; then
    AC_MSG_WARN([system libharu linked without the /ToUnicode check (--with-system-libhpdf=force)])
  elif test "x$cross_compiling" = xyes; then
    AC_MSG_WARN([cross-compiling: cannot run the /ToUnicode check of the system libharu])
  else
    AC_MSG_CHECKING([whether the system libharu writes a valid /ToUnicode CMap])
    hpdf_check_out=`$CC $CFLAGS $LIBHPDF_CFLAGS -I$srcdir/src -o conftest_hpdf$EXEEXT $srcdir/tools/check_libhpdf_tounicode.c $LDFLAGS $LIBHPDF_LIBS -lz -lm 2>&1 && ./conftest_hpdf$EXEEXT 2>&1`
    hpdf_check_rc=$?
    rm -f conftest_hpdf$EXEEXT
    case $hpdf_check_rc in
      0) AC_MSG_RESULT([yes]) ;;
      1) AC_MSG_RESULT([no])
         AC_MSG_ERROR([the system libharu lacks the /ToUnicode CMap fix that libharu-pdfua
  carries ($hpdf_check_out). Tagged PDF reports would not map symbol glyphs
  to Unicode and would fail PDF/UA-1. Drop --with-system-libhpdf to use the
  bundled libharu, or use --with-system-libhpdf=force to link it anyway.]) ;;
      *) AC_MSG_RESULT([unknown])
         AC_MSG_ERROR([could not build or run tools/check_libhpdf_tounicode.c against the
  system libharu: $hpdf_check_out
  (--with-system-libhpdf=force links it without the check)]) ;;
    esac
  fi
fi
AM_CONDITIONAL([USE_SYSTEM_LIBHPDF], [test "$have_libhpdf" = "yes"])
AC_SUBST([LIBHPDF_CFLAGS])
AC_SUBST([LIBHPDF_LIBS])
if test "$have_libhpdf" = yes; then
  AC_MSG_NOTICE([libharu: system library ($LIBHPDF_LIBS)])
else
  hpdf_synced=`sed -n 's/.*libharu-pdfua commit \([[0-9a-f]]*\).*/libharu-pdfua \1/p' $srcdir/lib/haru/SYNCED_FROM 2>/dev/null`
  AC_MSG_NOTICE([libharu: bundled lib/haru ($hpdf_synced)])
fi

# Output
AC_CONFIG_FILES([
  Makefile
  src/Makefile
  lib/haru/include/hpdf_config.h
])
AC_OUTPUT

# A build that quietly dropped a feature is the thing this file keeps getting
# wrong, so say plainly what was decided.
if test "x$have_zlib" = xyes; then
  summary_zlib="yes${ZLIB_LIBS:+ ($ZLIB_LIBS)}"
else
  summary_zlib="NO - gzipped files cannot be read or written"
fi
if test "x$have_libhpdf" = xyes; then
  summary_hpdf="system ($LIBHPDF_LIBS)"
else
  summary_hpdf="bundled lib/haru${hpdf_synced:+ ($hpdf_synced)}"
fi
if test "x$have_mpi" = xyes; then
  summary_mpi="yes ($MPICC)"
else
  summary_mpi="no - serial migrate-n only"
fi
echo ""
echo "  migrate $PACKAGE_VERSION is configured:"
echo ""
echo "    C compiler .............. $CC $CFLAGS"
echo "    install prefix .......... $prefix"
echo "    zlib .................... $summary_zlib"
echo "    libharu (PDF report) .... $summary_hpdf"
echo "    migrate-n-mpi ........... $summary_mpi"
echo ""
echo "  Now run: make"
echo ""


