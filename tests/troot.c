/*

troot.c - test file for cube roots and root finding in low degree

Copyright (C) 2026 Greg Childers

This file is part of CM.

CM is free software; you can redistribute it and/or modify it under
the terms of the GNU General Public License as published by the Free
Software Foundation; either version 3 of the License, or (at your
option) any later version.

CM is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
details.

You should have received a copy of the GNU General Public License along
with CM; see the file COPYING. If not, write to the Free Software
Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

#include "cm-impl.h"

/* The tests cover cm_nt_mpz_cuberoot exhaustively for small primes, and
   root finding by mpzx_oneroot_split_mod for polynomials of degree 2
   and 3 with known roots modulo random primes of several sizes,
   including primes above the gwnum threshold of 8192 bits and primes
   congruent to 1 modulo high powers of 3 (which exercise the discrete
   logarithm part of the cube root algorithm) and to 2 modulo 3 (which
   exercise the fall-back to the generic splitting algorithm). */

static gmp_randstate_t state;
static mpz_t primorial;
   /* product of the primes up to 1000, to sieve prime candidates */

/*****************************************************************************/

static void test_cuberoot_small (void)
   /* Check the cube root function for all residues modulo a few small
      primes with various 3-adic valuations of p-1. */
{
   const unsigned long int primes [] = {5, 7, 11, 13, 17, 19, 31, 37, 43,
      61, 73, 109, 163, 271, 487, 757, 1459, 2917};
      /* 487-1 = 2 * 3^5, 757-1 = 4 * 27 * 7, 1459-1 = 2 * 3^6,
         2917-1 = 4 * 3^6 */
   mpz_t p, a, root, e, test;
   unsigned int i;
   unsigned long int x;
   bool expected, got;

   mpz_init (p);
   mpz_init (a);
   mpz_init (root);
   mpz_init (e);
   mpz_init (test);

   for (i = 0; i < sizeof (primes) / sizeof (primes [0]); i++) {
      mpz_set_ui (p, primes [i]);
      mpz_sub_ui (e, p, 1ul);
      mpz_divexact_ui (e, e, 3ul);
      for (x = 0; x < primes [i]; x++) {
         mpz_set_ui (a, x);
         if (x == 0 || primes [i] % 3 == 2)
            expected = true;
         else {
            mpz_powm (test, a, e, p);
            expected = (mpz_cmp_ui (test, 1ul) == 0);
         }
         mpz_set_ui (root, 12345ul);
         got = cm_nt_mpz_cuberoot (root, a, p);
         if (got != expected) {
            printf ("Cube root existence wrong for p=%lu, a=%lu\n",
               primes [i], x);
            exit (1);
         }
         if (got) {
            mpz_powm_ui (test, root, 3ul, p);
            if (mpz_cmp (test, a) != 0) {
               printf ("Cube root wrong for p=%lu, a=%lu\n", primes [i], x);
               exit (1);
            }
         }
         else if (mpz_cmp_ui (root, 12345ul) != 0) {
            printf ("Cube root modified its output on failure for "
               "p=%lu, a=%lu\n", primes [i], x);
            exit (1);
         }
      }
   }

   mpz_clear (p);
   mpz_clear (a);
   mpz_clear (root);
   mpz_clear (e);
   mpz_clear (test);
}

/*****************************************************************************/

static void random_prime (mpz_ptr p, unsigned int bits, unsigned int mod3,
   unsigned int val3)
   /* Return a random probable prime of about the given number of bits.
      If mod3 is 1 or 2, the prime is congruent to mod3 modulo 3; if
      mod3 is 1 and val3 >= 1, then p-1 is divisible by 3^val3 and
      not by 3^(val3+1). Otherwise no condition is imposed. */
{
   mpz_t m, step, g;

   mpz_init (m);
   mpz_init (step);
   mpz_init (g);

   if (mod3 == 0) {
      mpz_urandomb (p, state, bits);
      mpz_setbit (p, bits - 1);
      mpz_nextprime (p, p);
   }
   else if (mod3 == 2) {
      /* p = 3m + 2; candidates with a prime factor up to 1000 are sieved
         out by a gcd before the expensive primality test. */
      mpz_set_ui (step, 3ul);
      mpz_urandomb (m, state, bits - 2);
      mpz_setbit (m, bits - 3);
      mpz_mul_ui (p, m, 3ul);
      mpz_add_ui (p, p, 2ul);
      mpz_gcd (m, p, primorial);
      while (mpz_cmp_ui (m, 1ul) != 0 || !mpz_probab_prime_p (p, 20)) {
         mpz_add (p, p, step);
         mpz_gcd (m, p, primorial);
      }
   }
   else {
      /* p = 3^val3 * m + 1 with m not divisible by 3 */
      mpz_ui_pow_ui (step, 3ul, val3);
      mpz_urandomb (m, state, bits - 2 * val3);
      mpz_setbit (m, bits - 2 * val3 - 1);
      do {
         mpz_add_ui (m, m, 1ul);
         if (mpz_divisible_ui_p (m, 3ul))
            mpz_add_ui (m, m, 1ul);
         mpz_mul (p, step, m);
         mpz_add_ui (p, p, 1ul);
         mpz_gcd (g, p, primorial);
      } while (mpz_cmp_ui (g, 1ul) != 0 || !mpz_probab_prime_p (p, 20));
   }

   mpz_clear (m);
   mpz_clear (step);
   mpz_clear (g);
}

/*****************************************************************************/

static void test_cuberoot_large (mpz_srcptr p)
   /* Check cube roots of a random cube and, for p = 1 mod 3, of a random
      non-cube. */
{
   mpz_t a, c, root, e;
   bool res;

   mpz_init (a);
   mpz_init (c);
   mpz_init (root);
   mpz_init (e);

   mpz_urandomm (a, state, p);
   mpz_powm_ui (c, a, 3ul, p);
   res = cm_nt_mpz_cuberoot (root, c, p);
   if (!res) {
      printf ("Cube root of a cube not found\n");
      exit (1);
   }
   mpz_powm_ui (e, root, 3ul, p);
   if (mpz_cmp (e, c) != 0) {
      printf ("Cube root wrong\n");
      exit (1);
   }

   if (mpz_fdiv_ui (p, 3) == 1) {
      mpz_sub_ui (e, p, 1ul);
      mpz_divexact_ui (e, e, 3ul);
      do {
         mpz_urandomm (a, state, p);
         mpz_powm (c, a, e, p);
      } while (mpz_cmp_ui (c, 1ul) == 0);
      if (cm_nt_mpz_cuberoot (root, a, p)) {
         printf ("Cube root of a non-cube returned\n");
         exit (1);
      }
   }

   mpz_clear (a);
   mpz_clear (c);
   mpz_clear (root);
   mpz_clear (e);
}

/*****************************************************************************/

static void test_roots (mpz_srcptr p, int deg)
   /* Build a monic polynomial of degree deg with random roots modulo p
      and check that mpzx_oneroot_split_mod finds one of them. */
{
   mpz_t r [3], root, tmp;
   mpzx_t f;
   int i, j;
   bool found;

   for (i = 0; i < deg; i++) {
      mpz_init (r [i]);
      mpz_urandomm (r [i], state, p);
   }
   mpz_init (root);
   mpz_init (tmp);

   /* f = prod (X - r_i), built up one factor at a time. */
   mpzx_init (f, deg);
   mpz_set_ui (f->coeff [0], 1ul);
   for (i = 0; i < deg; i++) {
      /* Multiply the polynomial of degree i stored in coeff [0..i]
         by X - r_i. */
      mpz_set (f->coeff [i+1], f->coeff [i]);
      for (j = i; j >= 1; j--) {
         mpz_mul (tmp, f->coeff [j], r [i]);
         mpz_sub (f->coeff [j], f->coeff [j-1], tmp);
         mpz_mod (f->coeff [j], f->coeff [j], p);
      }
      mpz_mul (f->coeff [0], f->coeff [0], r [i]);
      mpz_neg (f->coeff [0], f->coeff [0]);
      mpz_mod (f->coeff [0], f->coeff [0], p);
   }

   mpzx_oneroot_split_mod (root, f, p, NULL, false, false);

   found = false;
   for (i = 0; i < deg; i++)
      if (mpz_cmp (root, r [i]) == 0)
         found = true;
   if (!found) {
      printf ("Root finding in degree %i failed for p=", deg);
      mpz_out_str (stdout, 10, p);
      printf ("\n");
      exit (1);
   }

   for (i = 0; i < deg; i++)
      mpz_clear (r [i]);
   mpz_clear (root);
   mpz_clear (tmp);
   mpzx_clear (f);
}

/*****************************************************************************/

int main (void)
{
   const unsigned int bits [] = {64, 200, 1000, 3000, 9000};
   mpz_t p;
   unsigned int i, mod3, val3;
   int deg;

   gmp_randinit_default (state);
   gmp_randseed_ui (state, 20261224ul);
   mpz_init (primorial);
   mpz_primorial_ui (primorial, 1000ul);
   cm_pari_init ();
   mpz_init (p);

   printf ("cube roots modulo small primes: ");
   fflush (stdout);
   test_cuberoot_small ();
   printf ("ok\n");

   for (i = 0; i < sizeof (bits) / sizeof (bits [0]); i++) {
      printf ("%u bits: ", bits [i]);
      fflush (stdout);
      /* Higher 3-adic valuations exercise the discrete logarithm in the
         cube root algorithm; they are only tested below the gwnum
         threshold, since generating many large primes is slow. */
      for (mod3 = 1; mod3 <= 2; mod3++)
         for (val3 = 1; val3 <= (mod3 == 1 && bits [i] < 8192 ? 3 : 1);
              val3++) {
            random_prime (p, bits [i], mod3, val3);
            test_cuberoot_large (p);
            for (deg = 2; deg <= 3; deg++)
               test_roots (p, deg);
            printf (".");
            fflush (stdout);
         }
      printf (" ok\n");
   }

   mpz_clear (p);
   mpz_clear (primorial);
   cm_pari_clear ();
   gmp_randclear (state);

   return 0;
}
