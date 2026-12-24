/*

tcornacchia.c - test Cornacchia's algorithm via GMP's half gcd against
the PARI based implementation

Copyright (C) 2026 Greg Childers

This file is part of CM.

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

#include "cm-impl.h"

#ifdef HAVE_GMP_HGCD

/*****************************************************************************/

static int_cl_t random_d (gmp_randstate_t state, int bits)
   /* Return a random negative d = 0 or 1 mod 4 with |d| < 2^bits,
      |d| >= 3. */
{
   int_cl_t d;

   do {
      d = -(int_cl_t) gmp_urandomb_ui (state, bits);
      /* Move -d up to the next value that is 0 or 3 mod 4. */
      d -= (-d) % 4 == 1 ? 2 : ((-d) % 4 == 2 ? 1 : 0);
   } while (-d < 3 || -d == 4);

   return d;
}

/*****************************************************************************/

static bool test_solution (gmp_randstate_t state, int bits, int dbits)
   /* Construct a prime p = (t^2 - d v^2) / 4 of about bits bits and the
      root t / v of d modulo p; check that both implementations find the
      solution and agree. */
{
   mpz_t t, v, p, root, t1, v1, t2, v2;
   int_cl_t d;
   bool ok1, ok2, ok;

   mpz_init (t);
   mpz_init (v);
   mpz_init (p);
   mpz_init (root);
   mpz_init (t1);
   mpz_init (v1);
   mpz_init (t2);
   mpz_init (v2);

   do {
      d = random_d (state, dbits);
      mpz_urandomb (t, state, bits / 2);
      mpz_urandomb (v, state, (bits - (int) (log2 ((double) -d))) / 2);
      /* Make t and d v of the same parity so that 4 | t^2 - d v^2. */
      if ((mpz_odd_p (t) != 0) != ((d % 2 != 0) && mpz_odd_p (v) != 0))
         mpz_add_ui (t, t, 1);
      mpz_pow_ui (p, v, 2);
      mpz_mul_si (p, p, -d);
      mpz_addmul (p, t, t);
      mpz_divexact_ui (p, p, 4);
   } while (mpz_sgn (t) == 0 || mpz_sgn (v) == 0
      || mpz_sizeinbase (p, 2) <= 512 || !mpz_probab_prime_p (p, 2));

   /* root = t / v mod p satisfies root^2 = d mod p. */
   mpz_invert (root, v, p);
   mpz_mul (root, root, t);
   mpz_mod (root, root, p);

   ok1 = cm_pari_cornacchia (t1, v1, p, root, d);
   ok2 = cm_cornacchia (t2, v2, p, root, d);
   ok = ok1 && ok2 && mpz_cmpabs (t1, t) == 0 && mpz_cmpabs (t2, t) == 0
      && mpz_cmpabs (v1, v) == 0 && mpz_cmpabs (v2, v) == 0;
   printf ("%5lu bits, d = %12"PRIicl": pari %s, gmp %s%s\n",
      (unsigned long) mpz_sizeinbase (p, 2), d,
      ok1 ? "solved" : "none", ok2 ? "solved" : "none",
      ok ? "" : "   ***** FAILURE");

   mpz_clear (t);
   mpz_clear (v);
   mpz_clear (p);
   mpz_clear (root);
   mpz_clear (t1);
   mpz_clear (v1);
   mpz_clear (t2);
   mpz_clear (v2);

   return ok;
}

/*****************************************************************************/

static bool test_random (gmp_randstate_t state, int bits, int no)
   /* For a random prime p of bits bits, call both implementations with
      no random discriminants and random "roots" (so that almost surely
      there is no solution) and check that they agree. */
{
   mpz_t p, root, t1, v1, t2, v2;
   int_cl_t d;
   int i;
   bool ok1, ok2, ok = true;

   mpz_init (p);
   mpz_init (root);
   mpz_init (t1);
   mpz_init (v1);
   mpz_init (t2);
   mpz_init (v2);

   mpz_urandomb (p, state, bits);
   mpz_setbit (p, bits - 1);
   mpz_nextprime (p, p);

   for (i = 0; i < no; i++) {
      d = random_d (state, 34);
      mpz_urandomm (root, state, p);
      ok1 = cm_pari_cornacchia (t1, v1, p, root, d);
      ok2 = cm_cornacchia (t2, v2, p, root, d);
      if (ok1 != ok2 || (ok1 && mpz_cmp (t1, t2) != 0)) {
         printf ("%5i bits, random d = %12"PRIicl": pari %i, gmp %i"
            "   ***** FAILURE\n", bits, d, ok1, ok2);
         ok = false;
      }
   }
   printf ("%5i bits, %i random inputs: %s\n", bits, no,
      ok ? "agree" : "disagree");

   mpz_clear (p);
   mpz_clear (root);
   mpz_clear (t1);
   mpz_clear (v1);
   mpz_clear (t2);
   mpz_clear (v2);

   return ok;
}

/*****************************************************************************/

int main (void)
{
   const int bits [] = {600, 1000, 2000, 4000};
   const int dbits [] = {20, 31, 32, 34};
   gmp_randstate_t state;
   int i, j;
   bool ok = true;

   cm_pari_init ();
   gmp_randinit_default (state);
   gmp_randseed_ui (state, 20261224);

   if (!cm_gmp_hgcd_usable ()) {
      printf ("GMP library %s does not match the source tree; skipping\n",
         gmp_version);
      return 77;
   }

   for (i = 0; i < 4; i++) {
      for (j = 0; j < 4; j++)
         ok &= test_solution (state, bits [i], dbits [j]);
      ok &= test_random (state, bits [i], 50);
   }

   gmp_randclear (state);
   cm_pari_clear ();

   return ok ? 0 : 1;
}

#else

int main (void)
{
   printf ("CM was built without --with-gmp-src; skipping\n");
   return 77;
}

#endif
