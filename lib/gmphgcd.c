/*

gmphgcd.c - access to GMP's internal half gcd

Copyright (C) 2022 Robert Gerbicz
Copyright (C) 2026 Greg Childers

This file is part of CM.

The half gcd wrapper follows corn.c by Robert Gerbicz
(https://github.com/gerbicz/CM), released as "Free software, sell,
resell, use, modify it, whatever you want".

CM is free software; you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the
Free Software Foundation; either version 3 of the license, or (at your
option) any later version.

CM is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or
FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License
for more details.

You should have received a copy of the GNU General Public License along
with CM; see the file COPYING. If not, write to the Free Software
Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

/* This file is compiled only when configure is given --with-gmp-src
   pointing to a configured GMP source tree, since it needs the internal
   header gmp-impl.h. It is kept separate so that nothing else in CM
   includes GMP internals; the functions below are declared in
   cm-impl.h. */

#include <stdio.h>
#include <string.h>
#include <stdbool.h>
#include "gmp-impl.h"

/*****************************************************************************/

bool cm_gmp_hgcd_usable (void)
   /* Return true if the GMP library linked at run time has the same
      version as the source tree this file was compiled against, so that
      the internal structures and functions used below match. */
{
   char version [32];

   snprintf (version, sizeof (version), "%i.%i.%i", __GNU_MP_VERSION,
      __GNU_MP_VERSION_MINOR, __GNU_MP_VERSION_PATCHLEVEL);

   return strcmp (version, gmp_version) == 0;
}

/*****************************************************************************/

mp_size_t cm_gmp_halfgcd (mpz_srcptr a, mpz_srcptr b, mpz_ptr a0, mpz_ptr b0)
   /* Apply GMP's half gcd to the non-negative pair (a, b): a0 and b0 are
      set to a pair of consecutive remainders of the Euclidean algorithm
      on (a, b) of roughly half their size, and the number of limbs of
      the result is returned. A return value of 0 means that no reduction
      was possible; then a0 and b0 are undefined. a and b are not
      modified. */
{
   mp_size_t asize = SIZ (a);
   mp_size_t bsize = SIZ (b);
   mp_size_t n = MAX (asize, bsize);
   mp_size_t matrix_scratch, hgcd_scratch, nn, na, nb;
   mp_ptr ap, bp, tp;
   struct hgcd_matrix M;
   TMP_DECL;

   if (asize < 0 || bsize < 0 || n == 0)
      return 0;

   TMP_MARK;
   ap = TMP_ALLOC_LIMBS (n);
   bp = TMP_ALLOC_LIMBS (n);
   MPN_COPY (ap, PTR (a), asize);
   MPN_COPY (bp, PTR (b), bsize);
   if (asize < n)
      MPN_ZERO (ap + asize, n - asize);
   if (bsize < n)
      MPN_ZERO (bp + bsize, n - bsize);

   /* Scratch space as in GMP's mpn/generic/gcd.c. */
   matrix_scratch = MPN_HGCD_MATRIX_INIT_ITCH (n);
   hgcd_scratch = mpn_hgcd_itch (n);
   tp = TMP_ALLOC_LIMBS (matrix_scratch + hgcd_scratch);

   mpn_hgcd_matrix_init (&M, n, tp);
   nn = mpn_hgcd (ap, bp, n, &M, tp + matrix_scratch);

   if (nn != 0) {
      /* Both results have at most nn limbs; normalise them separately
         since the top limb of either may be zero. */
      na = nn;
      MPN_NORMALIZE (ap, na);
      MPZ_REALLOC (a0, na);
      MPN_COPY (PTR (a0), ap, na);
      SIZ (a0) = na;
      nb = nn;
      MPN_NORMALIZE (bp, nb);
      MPZ_REALLOC (b0, nb);
      MPN_COPY (PTR (b0), bp, nb);
      SIZ (b0) = nb;
   }

   TMP_FREE;

   return nn;
}
