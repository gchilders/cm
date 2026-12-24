/*

tpow.c - test the resumable and checkpointed computation of
(X+a)^e modulo m and p used for root finding in ECPP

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

#define _XOPEN_SOURCE 700
#include <sys/stat.h>
#include <unistd.h>
#include "cm-impl.h"

#if defined (HAVE_FLINT) && defined (HAVE_FLINT3)

static const char *tmpdir = "tpow_tmp";

/*****************************************************************************/

typedef struct {
   long int target;
      /* Capture the state at the first callback with bit <= target. */
   bool hit;
   long int bit;
   mpzx_t g;
   mpzx_srcptr m;
   mpz_srcptr p;
   unsigned long int a;
   int n;
} capture_t;

static void capture (mpzx_srcptr g, long int bit, void *data)
   /* Callback simulating an interruption: record the state in memory and
      write it to the checkpoint file, once. */
{
   capture_t *c = (capture_t *) data;

   if (!c->hit && bit <= c->target) {
      c->hit = true;
      c->bit = bit;
      mpzx_set (c->g, g);
      if (!cm_file_write_pow (tmpdir, c->m, c->p, c->a, c->n, bit, g)) {
         printf ("cm_file_write_pow failed\n");
         exit (1);
      }
   }
}

/*****************************************************************************/

static void xplusa (mpzx_ptr g, unsigned long int a, mpz_srcptr p)
   /* Set g = X + a reduced modulo p, the starting state of the power. */
{
   mpzx_set_deg (g, 1);
   mpz_set_ui (g->coeff [1], 1);
   mpz_set_ui (g->coeff [0], a);
   mpz_mod (g->coeff [0], g->coeff [0], p);
}

/*****************************************************************************/

static void check (mpzx_srcptr g, mpzx_srcptr ref, const char *what)
{
   if (mpzx_cmp (g, ref) != 0) {
      printf ("FAILED: %s differs from the reference\n", what);
      exit (1);
   }
}

/*****************************************************************************/

static void test_one (int deg, int bits, gmp_randstate_t state)
   /* Test with a random prime p of the given number of bits, a random
      monic m of degree deg and a random exponent e of about bits bits. */
{
   mpz_t p, e;
   mpzx_t m, ref, g;
   unsigned long int a;
   int n;
   long int L, bit;
   capture_t c;

   mpz_init (p);
   mpz_init (e);
   mpzx_init (m, -1);
   mpzx_init (ref, -1);
   mpzx_init (g, -1);
   mpzx_init (c.g, -1);

   mpz_urandomb (p, state, bits);
   mpz_setbit (p, bits - 1);
   mpz_nextprime (p, p);
   mpz_urandomb (e, state, bits);
   mpz_setbit (e, bits - 1);
   L = (long int) mpz_sizeinbase (e, 2);
   mpzx_set_deg (m, deg);
   for (int i = 0; i < deg; i++)
      mpz_urandomm (m->coeff [i], state, p);
   mpz_set_ui (m->coeff [deg], 1);
   a = gmp_urandomm_ui (state, 1000000) + 1;
   n = 2 + (int) gmp_urandomm_ui (state, 100);

   printf ("deg %3i, bits %5i: ", deg, bits);
   fflush (stdout);

   /* Reference: FLINT's own non-interruptible function, cross-checked
      against PARI. */
   cm_flint_mpzx_xplusa_pow_modmod (ref, a, e, m, p);
   cm_pari_mpzx_xplusa_pow_modmod (g, a, e, m, p);
   check (g, ref, "PARI");

   /* Resumable computation from scratch, without checkpoints. */
   xplusa (g, a, p);
   cm_flint_mpzx_xplusa_pow_modmod_resume (g, a, e, m, p, L - 2, 0,
      NULL, NULL);
   check (g, ref, "resumable power without checkpoints");

   /* Run with callbacks after (nearly) every bit; capture one state at or
      below a random bit, and check the final result as well. */
   c.target = (long int) gmp_urandomm_ui (state, (unsigned long int) (L - 1));
   c.hit = false;
   c.m = m;
   c.p = p;
   c.a = a;
   c.n = n;
   xplusa (g, a, p);
   cm_flint_mpzx_xplusa_pow_modmod_resume (g, a, e, m, p, L - 2, 1e-12,
      capture, &c);
   check (g, ref, "resumable power with checkpoints");
   if (!c.hit) {
      printf ("FAILED: no checkpoint callback\n");
      exit (1);
   }

   /* Resume from the captured state in memory. */
   mpzx_set (g, c.g);
   cm_flint_mpzx_xplusa_pow_modmod_resume (g, a, e, m, p, c.bit - 1, 0,
      NULL, NULL);
   check (g, ref, "power resumed from memory");

   /* Resume from the checkpoint file. */
   if (!cm_file_read_pow (tmpdir, &bit, g, m, p, a, n)) {
      printf ("FAILED: cm_file_read_pow\n");
      exit (1);
   }
   if (bit != c.bit) {
      printf ("FAILED: read bit %li instead of %li\n", bit, c.bit);
      exit (1);
   }
   check (g, c.g, "state read from file");
   cm_flint_mpzx_xplusa_pow_modmod_resume (g, a, e, m, p, bit - 1, 0,
      NULL, NULL);
   check (g, ref, "power resumed from file");

   /* A file for another attempt or another root of unity is not
      accepted. */
   if (cm_file_read_pow (tmpdir, &bit, g, m, p, a + 1, n)) {
      printf ("FAILED: checkpoint for a different a accepted\n");
      exit (1);
   }
   if (cm_file_read_pow (tmpdir, &bit, g, m, p, a, n + 1)) {
      printf ("FAILED: checkpoint for a different n accepted\n");
      exit (1);
   }

   /* A complete result is written and read back with bit -1. */
   if (!cm_file_write_pow (tmpdir, m, p, a, n, -1, ref)) {
      printf ("FAILED: writing the complete power\n");
      exit (1);
   }
   mpzx_set_deg (g, -1);
   if (!cm_file_read_pow (tmpdir, &bit, g, m, p, a, n) || bit != -1) {
      printf ("FAILED: reading the complete power\n");
      exit (1);
   }
   check (g, ref, "complete power read from file");

   /* After removal, nothing is read. */
   cm_file_remove_pow (tmpdir, m, p);
   if (cm_file_read_pow (tmpdir, &bit, g, m, p, a, n)) {
      printf ("FAILED: checkpoint still read after removal\n");
      exit (1);
   }

   printf ("ok (L = %li, interrupted at bit %li)\n", L, c.bit);

   mpz_clear (p);
   mpz_clear (e);
   mpzx_clear (m);
   mpzx_clear (ref);
   mpzx_clear (g);
   mpzx_clear (c.g);
}

/*****************************************************************************/

int main (void)
{
   gmp_randstate_t state;
   const int degs [] = {2, 3, 7, 20, 61};
   const int bits [] = {200, 1000, 3000};
   unsigned int i, j;

   if (mkdir (tmpdir, 0700) != 0) {
      printf ("Could not create directory %s\n", tmpdir);
      /* It may be left over from a previous run; continue. */
   }

   cm_pari_init ();
   gmp_randinit_default (state);
   gmp_randseed_ui (state, 20261224ul);

   for (i = 0; i < sizeof (degs) / sizeof (degs [0]); i++)
      for (j = 0; j < sizeof (bits) / sizeof (bits [0]); j++)
         test_one (degs [i], bits [j], state);

   gmp_randclear (state);
   cm_pari_clear ();
   rmdir (tmpdir);

   return 0;
}

#else

int main (void)
{
   printf ("FLINT 3 is not available; the checkpointed power is not "
           "compiled in.\n");
   return 77;
}

#endif
