AM_CFLAGS=-std=c99

include_HEADERS = cm.h cm-arith.h

lib_LTLIBRARIES = libcm.la
if MPI
lib_LTLIBRARIES += libcm_mpi.la
endif

libcm_la_LDFLAGS = -version-info 2:1:1

libcm_la_SOURCES = cm.h cm-arith.h cm-impl.h get_version.c \
   timer.c file.c nt.c qdev.c modular.c modpol.c mpzx.c classgroup.c \
   modclass.c curve.c param.c class.c jmodp.c pari.c \
   ecpp.c flint.c cornacchia.c

if GMP_HGCD
# GMP's internal half gcd needs gmp-impl.h from a configured GMP source
# tree; compile the wrapper separately with the source tree first in the
# include path, so that no other file sees GMP internals.
noinst_LTLIBRARIES = libgmphgcd.la
libgmphgcd_la_SOURCES = gmphgcd.c
libgmphgcd_la_CPPFLAGS = -I$(GMP_SRC)
libgmphgcd_la_CFLAGS = -std=gnu99
libcm_la_LIBADD = libgmphgcd.la
endif

if MPI
libcm_mpi_la_SOURCES = $(libcm_la_SOURCES) mpi.c

libcm_mpi_la_CFLAGS = $(libcm_CFLAGS) $(MPI_CFLAGS) -DWITH_MPI

libcm_mpi_la_LDFLAGS = $(libcm_la_LDFLAGS) $(MPI_CLDFLAGS)
if GMP_HGCD
libcm_mpi_la_LIBADD = libgmphgcd.la
endif
endif
