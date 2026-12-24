/*

flint.c - functions using flint

Copyright (C) 2022, 2023 Andreas Enge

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

#ifdef HAVE_FLINT
/* Work around what looks like a bug in flint-3, see
   https://github.com/flintlib/flint2/issues/1390
   None of the undefined constants are used in CM, so it does not matter
   that they end up as FLINT specific values. */
#undef PACKAGE_BUGREPORT
#undef PACKAGE_NAME
#undef PACKAGE_STRING
#undef PACKAGE_TARNAME
#undef PACKAGE_URL
#undef PACKAGE_VERSION
#include <flint/fmpz.h>
#include <flint/fmpz_vec.h>
#include <flint/fmpz_mod.h>
#include <flint/fmpz_mod_poly.h>

static void mpzx_set_fmpz_mod_poly (mpzx_ptr f, fmpz_mod_poly_t ff,
   const fmpz_mod_ctx_t ctx);
static void fmpz_mod_poly_set_mpzx (fmpz_mod_poly_t ff, mpzx_srcptr f,
   const fmpz_mod_ctx_t ctx);

/*****************************************************************************/
/*                                                                           */
/* Conversion functions between FLINT and internal types.                    */
/*                                                                           */
/*****************************************************************************/

static void mpzx_set_fmpz_mod_poly (mpzx_ptr f, fmpz_mod_poly_t ff,
   const fmpz_mod_ctx_t ctx)
{
   int deg, i;
   fmpz_t tmp;

   fmpz_init (tmp);

   deg = fmpz_mod_poly_degree (ff, ctx);
   mpzx_set_deg (f, deg);
   for (i = 0; i <= deg; i++) {
      fmpz_mod_poly_get_coeff_fmpz (tmp, ff, i, ctx);
      fmpz_get_mpz (f->coeff [i], tmp);
   }

   fmpz_clear (tmp);
}

/*****************************************************************************/

static void fmpz_mod_poly_set_mpzx (fmpz_mod_poly_t ff, mpzx_srcptr f,
   const fmpz_mod_ctx_t ctx)
{
   int deg, i;
   fmpz_t tmp;

   fmpz_init (tmp);

   deg = f->deg;
   fmpz_mod_poly_realloc (ff, deg + 1, ctx);
   for (i = 0; i <= deg; i++) {
      fmpz_set_mpz (tmp, f->coeff [i]);
      fmpz_mod_poly_set_coeff_fmpz (ff, i, tmp, ctx);
   }

   fmpz_clear (tmp);
}

/*****************************************************************************/
/*                                                                           */
/* Various simple functions.                                                 */
/*                                                                           */
/*****************************************************************************/

void cm_flint_init ()
{
}

/*****************************************************************************/

void cm_flint_clear ()

{
   /* Clear FLINT cache. */
   flint_cleanup ();
}

/*****************************************************************************/

void cm_flint_print_library ()
{
   printf ("FLINT: include %s, lib %s\n", FLINT_VERSION, flint_version);
}

/*****************************************************************************/
/*                                                                           */
/* Functions for mpz modulo p relying on FLINT.                              */
/*                                                                           */
/*****************************************************************************/

#ifdef HAVE_FLINT3
void cm_flint_mpz_powm (mpz_ptr z, mpz_srcptr a, mpz_srcptr e, mpz_srcptr p)
{
   fmpz_t zp, ap, ep, pp;
   fmpz_mod_ctx_t ctx;

   fmpz_init (pp);
   fmpz_set_mpz (pp, p);
   fmpz_init (ap);
   fmpz_set_mpz (ap, a);
   fmpz_init (ep);
   fmpz_set_mpz (ep, e);
   fmpz_mod_ctx_init (ctx, pp);
   fmpz_init (zp);

   fmpz_mod_pow_fmpz (zp, ap, ep, ctx);

   fmpz_get_mpz (z, zp);

   fmpz_clear (pp);
   fmpz_clear (ap);
   fmpz_clear (ep);
   fmpz_mod_ctx_clear (ctx);
   fmpz_clear (zp);
}
#endif

/*****************************************************************************/
/*                                                                           */
/* Function for product tree relying on FLINT.                               */
/*                                                                           */
/*****************************************************************************/

#ifdef HAVE_FLINT3
void cm_flint_tree_gcd (mpz_t *gcd, mpz_srcptr n, mpz_t *m, int no_m)
   /* This is a copy-paste of the static function tree_gcd from nt.c
      with fmpz types. */
{
   fmpz_t np;
   mpz_t tmp;
   fmpz_t **tree;
   int *width;
   int levels;
   int i, j;

   fmpz_init (np);
   fmpz_set_mpz (np, n);
   mpz_init (tmp);

   /* Compute the height of the subproduct tree of the m in levels. */
   for (i = no_m, levels = 1; i > 1; i = (i+1) / 2, levels++);

   /* Compute bottom-up a subproduct tree with m on the leaves. */
   tree = (fmpz_t **) malloc (levels * sizeof (fmpz_t *));
   width = (int *) malloc (levels * sizeof (int));
   width [0] = no_m;
   tree [0] = (fmpz_t *) malloc (no_m * sizeof (fmpz_t));
   for (j = 0; j < no_m; j++) {
      fmpz_init (tree [0][j]);
      fmpz_set_mpz (tree [0][j], m [j]);
   }
   for (i = 1; i < levels; i++) {
      width [i] = (width [i-1] + 1) / 2;
      tree [i] = (fmpz_t *) malloc (width [i] * sizeof (fmpz_t));
      for (j = 0; j < width [i-1] / 2; j++) {
         fmpz_init (tree [i][j]);
         fmpz_mul (tree [i][j], tree [i-1][2*j], tree [i-1][2*j+1]);
      }
      if (width [i-1] % 2 != 0)
         fmpz_init_set (tree [i][j], tree [i-1][2*j]);
   }

   /* Replace the tree tops by n modulo the entry. */
   for (j = 0; j < width [levels-1]; j++)
      fmpz_mod (tree [levels-1][j], np, tree [levels-1][j]);

   /* Replace top-down the tree entries by n modulo the entry. */
   for (i = levels - 2; i >= 0; i--) {
      for (j = 0; j < (width [i] / 2) * 2; j++)
         fmpz_mod (tree [i][j], tree [i+1][j/2], tree [i][j]);
      if (width [i] % 2 != 0)
         fmpz_set (tree [i][j], tree [i+1][j/2]);
   }

   /* Compute the gcd of n mod m [j] and m [j]. */
   for (j = 0; j < no_m; j++) {
      fmpz_get_mpz (tmp, tree [0][j]);
      mpz_gcd (gcd [j], tmp, m [j]);
   }

   /* Clear the tree. */
   for (i = 0; i < levels; i++) {
      for (j = 0; j < width [i]; j++)
         fmpz_clear (tree [i][j]);
      free (tree [i]);
   }
   free (tree);
   free (width);
   fmpz_clear (np);
   mpz_clear (tmp);
}
#endif

/*****************************************************************************/
/*                                                                           */
/* Functions for mpzx modulo p relying on FLINT.                             */
/*                                                                           */
/*****************************************************************************/

void cm_flint_mpzx_xplusa_pow_modmod (mpzx_ptr g, unsigned long int a,
   mpz_srcptr e, mpzx_srcptr m, mpz_srcptr p)
   /* Compute g = (X+a)^e modulo m and p. */
{
   fmpz_t pp, ep, ap;
   fmpz_mod_ctx_t ctx;
   fmpz_mod_poly_t mp, gp, minv;

   fmpz_init (pp);
   fmpz_set_mpz (pp, p);
   fmpz_init (ap);
   fmpz_init (ep);
   fmpz_mod_ctx_init (ctx, pp);
   fmpz_mod_poly_init (mp, ctx);
   fmpz_mod_poly_init (gp, ctx);
   fmpz_mod_poly_init (minv, ctx);

   fmpz_set_mpz (ep, e);
   fmpz_set_ui (ap, a);
   fmpz_mod_poly_set_mpzx (mp, m, ctx);
   fmpz_mod_poly_reverse (minv, mp, mp->length, ctx);
   fmpz_mod_poly_inv_series (minv, minv, mp->length, ctx);

   fmpz_mod_poly_powmod_linear_fmpz_preinv (gp, ap, ep, mp, minv, ctx);

   mpzx_set_fmpz_mod_poly (g, gp, ctx);

   fmpz_clear (pp);
   fmpz_clear (ep);
   fmpz_clear (ap);
   fmpz_mod_poly_clear (mp, ctx);
   fmpz_mod_poly_clear (gp, ctx);
   fmpz_mod_poly_clear (minv, ctx);
   fmpz_mod_ctx_clear (ctx);
}

/*****************************************************************************/

#ifdef HAVE_FLINT3
static void mpzx_set_fmpz_vec (mpzx_ptr g, const fmpz *v, slong len)
   /* Set g to the polynomial with the len coefficients in v, which are
      assumed to be reduced modulo the modulus of ctx; the degree of g is
      determined by the highest non-zero coefficient, and is -1 for the
      zero polynomial. Unlike mpzx_set_fmpz_mod_poly, this works on a raw
      coefficient vector that need not be normalised. */
{
   slong deg, i;

   for (deg = len - 1; deg >= 0 && fmpz_is_zero (v + deg); deg--);
   mpzx_set_deg (g, (int) deg);
   for (i = 0; i <= deg; i++)
      fmpz_get_mpz (g->coeff [i], v + i);
}

/*****************************************************************************/

void cm_flint_mpzx_xplusa_pow_modmod_resume (mpzx_ptr g,
   unsigned long int a, mpz_srcptr e, mpzx_srcptr m, mpz_srcptr p,
   long int bit, double interval, cm_pow_checkpoint_f checkpoint,
   void *data)
   /* Compute g = (X+a)^e modulo m and p by left-to-right binary
      exponentiation, in a form that can be interrupted and resumed.
      Let L be the number of bits of e > 0; the bits are numbered from L-1
      (the most significant one, which is always 1) down to 0. After bit
      i has been processed, the intermediate result is
      (X+a)^(e >> i) modulo m and p.
      On input, g must contain the intermediate result after bit bit+1,
      and the function processes bits bit down to 0 (so nothing happens
      for bit = -1). A computation from scratch is started with g = X + a
      and bit = L - 2.
      m must be monic of degree at least 2 with coefficients reduced
      modulo p; g must have degree less than that of m with coefficients
      reduced modulo p.
      If interval > 0 and checkpoint is not NULL, then whenever the
      wall-clock time since the start of the function or since the
      previous checkpoint exceeds interval seconds, the function calls
      checkpoint (g, i, data) after processing bit i, with g holding the
      intermediate result; this allows the caller to save the state so
      that the computation can be resumed after an interruption.
      The main loop follows _fmpz_mod_poly_powmod_linear_fmpz_preinv of
      FLINT 3.0.0 (Copyright (C) 2020 Daniel Schultz, LGPL 2.1 or later),
      which is not interruptible. Apart from the checkpoint test, the
      work per bit is identical: one squaring, one Newton reduction with
      the precomputed inverse of the reversed modulus, and for a set bit
      a linear-time multiplication by X+a. */
{
   fmpz_t pp, ap, t, lcinv;
   fmpz_mod_ctx_t ctx;
   fmpz_mod_poly_t mp, minv;
   fmpz *res, *T, *Q, *f, *finv;
   slong lenf, lenfinv, lenT, lenQ;
   long int i, j;
   struct timeval time_old, time_new;
   double elapsed;

   lenf = m->deg + 1;
   if (lenf < 3 || g->deg >= m->deg) {
      printf ("***** Error: cm_flint_mpzx_xplusa_pow_modmod_resume called "
              "with deg m = %i, deg g = %i\n", m->deg, g->deg);
      exit (1);
   }

   fmpz_init (pp);
   fmpz_set_mpz (pp, p);
   fmpz_init (ap);
   fmpz_set_ui (ap, a);
   fmpz_init (t);
   fmpz_init (lcinv);
   fmpz_mod_ctx_init (ctx, pp);
   fmpz_mod_poly_init (mp, ctx);
   fmpz_mod_poly_init (minv, ctx);

   /* Reduce a modulo p, as FLINT expects. */
   fmpz_mod_set_fmpz (ap, ap, ctx);

   /* Set up the modulus and the inverse of its reversal, exactly as in
      cm_flint_mpzx_xplusa_pow_modmod. */
   fmpz_mod_poly_set_mpzx (mp, m, ctx);
   fmpz_mod_poly_reverse (minv, mp, lenf, ctx);
   fmpz_mod_poly_inv_series (minv, minv, lenf, ctx);
   f = mp->coeffs;
   finv = minv->coeffs;
   lenfinv = minv->length;

   /* The intermediate result has lenf-1 coefficients (not normalised);
      its square has 2*lenf-3, and the quotient of the division by m
      has lenf-2. */
   lenT = 2 * lenf - 3;
   lenQ = lenT - lenf + 1;
   res = _fmpz_vec_init (lenf - 1);
   T = _fmpz_vec_init (lenT + lenQ);
   Q = T + lenT;

   /* Load the starting state; coefficients beyond the degree of g stay
      zero. */
   for (j = 0; j <= g->deg; j++) {
      fmpz_set_mpz (res + j, g->coeff [j]);
      fmpz_mod_set_fmpz (res + j, res + j, ctx);
   }

   gettimeofday (&time_old, NULL);
   for (i = bit; i >= 0; i--) {
      /* Square and reduce. */
      _fmpz_mod_poly_sqr (T, res, lenf - 1, ctx);
      _fmpz_mod_poly_divrem_newton_n_preinv (Q, res, T, lenT, f, lenf,
         finv, lenfinv, ctx);

      if (mpz_tstbit (e, i)) {
         /* Multiply by X+a and reduce modulo m: the new leading term
            res [lenf-2] * X^(lenf-1) is cancelled by subtracting
            res [lenf-2] / lc (m) times m. finv [0] is 1 / lc (m). */
         j = lenf - 1;
         fmpz_mod_mul (lcinv, finv + 0, res + j - 1, ctx);
         fmpz_mod_neg (lcinv, lcinv, ctx);
         for (j--; j > 0; j--) {
            fmpz_mul (t, ap, res + j);
            fmpz_addmul (t, lcinv, f + j);
            fmpz_add (t, t, res + j - 1);
            fmpz_mod_set_fmpz (res + j, t, ctx);
         }
         fmpz_mul (t, ap, res + j);
         fmpz_addmul (t, lcinv, f + j);
         fmpz_mod_set_fmpz (res + j, t, ctx);
      }

      /* Checkpoint if enough wall-clock time has passed. The test costs
         one gettimeofday per bit, negligible next to the squaring. */
      if (interval > 0 && checkpoint != NULL) {
         gettimeofday (&time_new, NULL);
         elapsed =   (double) (time_new.tv_sec - time_old.tv_sec)
                   + (double) (time_new.tv_usec - time_old.tv_usec) / 1e6;
         if (elapsed >= interval) {
            mpzx_set_fmpz_vec (g, res, lenf - 1);
            checkpoint (g, i, data);
            gettimeofday (&time_old, NULL);
         }
      }
   }

   mpzx_set_fmpz_vec (g, res, lenf - 1);

   _fmpz_vec_clear (res, lenf - 1);
   _fmpz_vec_clear (T, lenT + lenQ);
   fmpz_clear (pp);
   fmpz_clear (ap);
   fmpz_clear (t);
   fmpz_clear (lcinv);
   fmpz_mod_poly_clear (mp, ctx);
   fmpz_mod_poly_clear (minv, ctx);
   fmpz_mod_ctx_clear (ctx);
}
#endif

/*****************************************************************************/

void cm_flint_mpzx_gcd_mod (mpzx_ptr h, mpzx_srcptr f, mpzx_srcptr g,
   mpz_srcptr p)
   /* Compute h = gcd (f, g) modulo p without imposing a normalisation of the
      leading coefficient of h. */
{
   fmpz_t pp;
   fmpz_mod_ctx_t ctx;
   fmpz_mod_poly_t fp, gp, hp;

   fmpz_init (pp);
   fmpz_set_mpz (pp, p);
   fmpz_mod_ctx_init (ctx, pp);
   fmpz_mod_poly_init (fp, ctx);
   fmpz_mod_poly_init (gp, ctx);
   fmpz_mod_poly_init (hp, ctx);

   fmpz_mod_poly_set_mpzx (fp, f, ctx);
   fmpz_mod_poly_set_mpzx (gp, g, ctx);

   fmpz_mod_poly_gcd (hp, fp, gp, ctx);

   mpzx_set_fmpz_mod_poly (h, hp, ctx);

   fmpz_clear (pp);
   fmpz_mod_poly_clear (fp, ctx);
   fmpz_mod_poly_clear (gp, ctx);
   fmpz_mod_poly_clear (hp, ctx);
   fmpz_mod_ctx_clear (ctx);
}

#endif

