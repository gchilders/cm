/*

mpzx.c - code for handling polynomials with mpz coefficients
Unless stated otherwise, the functions and their prototypes are
inspired by mpfrcx.

Copyright (C) 2021, 2022, 2023 Andreas Enge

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

/*****************************************************************************/

static void quadratic_basis (ctype omega, int_cl_t d);
static bool mpcx_get_mpzxx (mpzx_ptr g, mpzx_ptr h, mpcx_srcptr f,
   ctype omega);
static uint64_t mpz_hash (mpz_srcptr z);
static uint64_t mpzx_hash (mpzx_srcptr f);
static void mpzx_xplusa_pow_modmod (mpzx_ptr g, unsigned long int a,
   mpz_srcptr e, int n, mpzx_srcptr m, mpz_srcptr p, const char *tmpdir,
   bool debug);
static void mpzx_monic_mod (mpzx_ptr f, mpz_srcptr p);
static void mpzx_gcd_mod (mpzx_ptr h, mpzx_srcptr f, mpzx_srcptr g,
   mpz_srcptr p);
static bool mpzx_eval_is_zero_mod (mpzx_srcptr f, mpz_srcptr x,
   mpz_srcptr p);
static bool mpzx_oneroot_quadratic_mod (mpz_ptr root, mpzx_srcptr f,
   mpz_srcptr p);
static bool mpzx_oneroot_cubic_mod (mpz_ptr root, mpzx_srcptr f,
   mpz_srcptr p);
static void mpzx_onefactor_split_mod (mpzx_ptr factor,
   mpzx_srcptr f, mpz_srcptr p, const char *tmpdir, bool debug);

/*****************************************************************************/

static void quadratic_basis (ctype omega, int_cl_t d)
   /* Compute the standard omega such that [1, omega] is an integral basis
      of the imaginary quadratic order with discriminant d, that is,
      omega = sqrt(d)/2 if d is divisible by 4,
      omega = (1+sqrt(d))/2 otherwise. */
{
   fsqrt_ui (cimagref (omega), (unsigned long int) (-d));
   if (cm_classgroup_mod (d, (uint_cl_t) 4) == 0)
      fset_ui (crealref (omega), 0);
   else
      fset_ui (crealref (omega), 1);
   cdiv_2ui (omega, omega, 1);
}

/*****************************************************************************/
/*****************************************************************************/

void mpzx_init (mpzx_ptr f, int deg)
   /* Initialise a polynomial of degree deg, that is, with deg+1
      coefficients, and also set its degree. Unlike for mpfrx, for
      instance, there is no distinction between the available space
      and the degree, since in our applications the degree is usually
      known beforehand. */
{
   int i;

   f->deg = deg;
   f->coeff = (mpz_t *) malloc ((deg + 1) * sizeof (mpz_t));
   for (i = 0; i <= deg; i++)
      mpz_init (f->coeff [i]);
}

/*****************************************************************************/

void mpzx_clear (mpzx_ptr f)
{
   int i;

   for (i = 0; i <= f->deg; i++)
      mpz_clear (f->coeff [i]);
   free (f->coeff);
}

/*****************************************************************************/

void mpzx_set_deg (mpzx_ptr f, int deg)
   /* Modify the degree of f to deg; this destroys the content of f if
      the old and the new degree are different. Otherwise the function
      does nothing. */
{
   if (deg != f->deg) {
      mpzx_clear (f);
      mpzx_init (f, deg);
   }
}

/*****************************************************************************/

void mpzx_set (mpzx_ptr f, mpzx_srcptr g)
   /* Set f to g. */
{
   int i;

   mpzx_set_deg (f, g->deg);
   for (i = 0; i <= g->deg; i++)
      mpz_set (f->coeff [i], g->coeff [i]);
}

/*****************************************************************************/

int mpzx_cmp (mpzx_srcptr f, mpzx_srcptr g)
   /* Compare f and g. The return value is 0 when both are equal, -1 when
      f is smaller than g and +1 when f is larger than g for some arbitrary
      ordering. */
{
   int i, cmp;

   if (f->deg < g->deg)
      return -1;
   else if (f->deg > g->deg)
      return 1;
   else /* the degrees are equal */ {
      for (i = f->deg; i >= 0; i--) {
         cmp = mpz_cmp (f->coeff [i], g->coeff [i]);
         if (cmp != 0)
            return cmp;
      }
      return 0;
   }
}

/*****************************************************************************/

void mpzx_mod (mpzx_ptr g, mpzx_srcptr f, mpz_srcptr p)
   /* Compute g = f modulo p. */
{
   int i;

   mpzx_set_deg (g, f->deg);
   for (i = 0; i <= f->deg; i++)
      mpz_mod (g->coeff [i], f->coeff [i], p);
}

/*****************************************************************************/

bool cm_mpfrx_get_mpzx (mpzx_ptr g, mpfrx_srcptr f)
   /* Try to round f to g; the return value reflects the success of the
      operation. It is assumed that g already has the same degree as f. */
{
   int k;
   bool ok = true;

   for (k = 0; k <= mpfrx_get_deg (f); k++)
      ok &= cm_nt_fget_z (g->coeff [k], mpfrx_get_coeff (f, k));

   return ok;
}

/*****************************************************************************/

static bool mpcx_get_mpzxx (mpzx_ptr g, mpzx_ptr h, mpcx_srcptr f,
   ctype omega)
   /* Try to round f such that f = g + omega*h. It is assumed that g and h
      already have the same degree as f. The return value reflects the
      success of the operation. */
{
   int k;
   bool ok = true;

   for (k = 0; k <= mpcx_get_deg (f); k++)
      ok &= cm_nt_cget_zz (g->coeff [k], h->coeff [k],
         mpcx_get_coeff (f, k), omega);

   return ok;
}

/*****************************************************************************/

bool cm_mpcx_get_quadraticx (mpzx_ptr g, mpzx_ptr h, mpcx_srcptr f,
   int_cl_t d)
   /* Try to round f such that f = g + omega*h, where omega is the second
      element of the standard basis attached to the fundamental
      discriminant d. It is assumed that g and h already have the same
      degree as f. The return value reflects the success of the operation. */
{
   ctype omega;
   bool ok;

   cinit (omega, cget_prec (mpcx_get_coeff (f, 0)));
   quadratic_basis (omega, d);

   ok = mpcx_get_mpzxx (g, h, f, omega);

   cclear (omega);

   return ok;
}

/*****************************************************************************/

size_t mpzx_out_str (FILE* stream, int base, mpzx_srcptr f)
{
   if (stream == NULL)
      stream = stdout;

   if (f->deg == -1) {
      fprintf (stream, "(-1 0)");
      return (size_t) 6u;
   }
   else {
      size_t s = f->deg + 3u; /* for '(', ')' and the spaces */
      int i;

      fprintf (stream, "(");
      s += fprintf (stream, "%i ", f->deg);
      for (i = f->deg; i >= 0; i--) {
         s += mpz_out_str (stream, base, f->coeff [i]);
         if (i > 0)
            fprintf (stream, " ");
         else
            fprintf (stream, ")");
      }

      return s;
   }
}

/*****************************************************************************/

bool mpzx_inp_str (mpzx_ptr f, FILE *stream, int base)
{
   int res;
   int deg, i;
   char c;

   if (stream == NULL)
      stream = stdin;

   res = (fscanf (stream, " (%d", &deg) == 1 && deg >= -1);
   if (!res)
      return false;
   mpzx_set_deg (f, deg);
   if (deg == -1)
      res &= (fscanf (stream, " %i)", &i) == 1 && i == 0);
   else {
      for (i = deg; i >= 0; i--)
         res &= (mpz_inp_str (f->coeff [i], stream, base) != 0);
      res &= (fscanf (stream, " %c", &c) == 1 && c == ')');
   }

   return res;
}

/*****************************************************************************/

void mpzx_print_pari (FILE* file, mpzx_srcptr f, char *var)
   /* Print the polynomial f in a format understood by PARI.
      var contains the variable name; if it is NULL, the function
      uses "x". */
{
   const char *x = (var == NULL ? "x" : var);
   int i, cmp;

   if (f->deg == -1)
      fprintf (file, "0");
   else {
      for (i = f->deg; i >= 0; i--) {
         cmp = mpz_cmp_ui (f->coeff [i], 0);
         if (cmp != 0) {
            if (cmp > 0 && i != f->deg)
               fprintf (file, "+");
            if (mpz_cmp_ui (f->coeff [i], 1) == 0) {
               if (i == 0)
                  fprintf (file, "1");
            }
            else if (mpz_cmp_si (f->coeff [i], -1) == 0)
               if (i == 0)
                  fprintf (file, "-1");
               else
                  fprintf (file, "-");
            else
               mpz_out_str (file, 10, f->coeff [i]);
            if (i > 0 && mpz_cmpabs_ui (f->coeff [i], 1) != 0)
               fprintf (file, "*");
            if (i >= 1)
               fprintf (file, "%s", x);
            if (i >= 2)
               fprintf (file, "^%i", i);
         }
      }
   }
}


/*****************************************************************************/

void mpzxx_print_pari (FILE* file, mpzx_srcptr g, mpzx_srcptr h, char *var)
   /* Print the polynomial f = g + omega*h in a format understood by PARI.
      var contains the variable name; if it is NULL, the function
      uses "x". */
{
   fprintf (file, "(");
   mpzx_print_pari (file, g, var);
   fprintf (file, ")+o*(");
   mpzx_print_pari (file, h, var);
   fprintf (file, ")");
}

/*****************************************************************************/
/*****************************************************************************/

void mpzx_tower_init (mpzx_tower_ptr twr, int levels, int *d)
{
   int i, j, deg;

   twr->levels = levels;
   twr->d = (int *) malloc (levels * sizeof (int));
   deg = 1;
   for (i = 0; i < levels; i++) {
      twr->d [i] = d [i];
      deg *= d [i];
   }
   twr->deg = deg;
   twr->W = (mpzx_t **) malloc (levels * sizeof (mpzx_t *));
   twr->W [0] = (mpzx_t *) malloc (1 * sizeof (mpzx_t));
   mpzx_init (twr->W [0][0], d [0]);
   deg = 1;
   for (i = 1; i < levels; i++) {
      twr->W [i] = (mpzx_t *) malloc ((d [i] + 1) * sizeof (mpzx_t));
      deg *= d [i - 1];
      for (j = 0; j <= d [i]; j++)
         mpzx_init (twr->W [i][j], deg-1);
   }
}

/*****************************************************************************/

void mpzx_tower_clear (mpzx_tower_ptr twr)
{
   int i, j;

   mpzx_clear (twr->W [0][0]);
   free (twr->W [0]);
   for (i = 1; i < twr->levels; i++) {
      for (j = 0; j <= twr->d [i]; j++)
         mpzx_clear (twr->W [i][j]);
      free (twr->W [i]);
   }
   free (twr->W);
   free (twr->d);
}

/*****************************************************************************/

bool cm_mpfrx_tower_get_mpzx_tower (mpzx_tower_ptr tz, mpfrx_tower_srcptr tf)
   /* Try to round the floating point field tower tf to the integral tower
      tz, assuming that tz is already initialised with the correct degrees.
      The return value reflects the success of the operation. */
{
   int i, j;
   bool ok;

   ok = cm_mpfrx_get_mpzx (tz->W [0][0], tf->W [0][0]);
   for (i = 1; i < tf->levels; i++)
      for (j = tf->d [i]; j >= 0; j--)
         ok &= cm_mpfrx_get_mpzx (tz->W [i][j], tf->W [i][j]);

   return ok;
}

/*****************************************************************************/
bool cm_mpcx_tower_get_quadratic_tower (mpzx_tower_ptr t1,
   mpzx_tower_ptr t2, mpcx_tower_srcptr tc, int_cl_t d)
   /* Try to round the complex floating point field tower tc as
      "tc = t1 + omega*t2", where omega is the second basis element of the
      standard basis for the imaginary-quadratic number field of
      discriminant d. t1 and t2 are assumed to be initialised with the
      correct degree sequence. The return value reflects the success of
      the operation. */
{
   int i, j;
   ctype omega;
   bool ok;

   cinit (omega, cget_prec (mpcx_get_coeff (tc->W [0][0], 0)));
   quadratic_basis (omega, d);

   ok = cm_mpcx_get_quadraticx (t1->W [0][0], t2->W [0][0], tc->W [0][0], d);
   for (i = 1; i < tc->levels; i++)
      for (j = tc->d [i]; j >= 0; j--)
         ok = cm_mpcx_get_quadraticx (t1->W [i][j], t2->W [i][j], tc->W [i][j], d);

   cclear (omega);

   return ok;

}

/*****************************************************************************/

void mpzx_tower_print_pari (FILE* file, mpzx_tower_srcptr twr, char *fun,
   char *var)
   /* Print the number field tower twr in a format understood by PARI.
      fun contains the base name used for the polynomials; if it is NULL,
      the function uses "f". var contains the base name for the variables;
      if it is NULL, the function uses "x". */

{
   const char *f = (fun == NULL ? "f" : fun);
   const char *x = (var == NULL ? "x" : var);
   int i, j;
   char xi [22]; /* long enough to hold x18446744073709551615; assumes that
                    var contains only one character */

   fprintf (file, "%s1 = ", f);
   sprintf (xi, "%s1", x);
   mpzx_print_pari (file, twr->W [0][0], xi);
   printf (";\n");
   for (i = 1; i < twr->levels; i++) {
      printf ("%s%i = ", f, i+1);
      sprintf (xi, "%s%u", x, (unsigned int) i);
      for (j = twr->d [i]; j >= 0; j--) {
         if (j < twr->d [i])
            printf ("+");
         printf ("(");
         mpzx_print_pari (file, twr->W [i][j], xi);
         if (j >= 2)
            printf (")*%s%i^%i", x, i+1, j);
         else if (j == 1)
            printf (")*%s%i", x, i+1);
         else
            printf (")");
      }
      printf (";\n");
   }
}

/*****************************************************************************/

void mpzxx_tower_print_pari (FILE* file, mpzx_tower_srcptr g,
   mpzx_tower_srcptr h, char *fun,
   char *var)
   /* Print the number field tower f = g + omega * h in a format
      understood by PARI.
      fun contains the base name used for the polynomials; if it is NULL,
      the function uses "f". var contains the base name for the variables;
      if it is NULL, the function uses "x". */

{
   const char *f = (fun == NULL ? "f" : fun);
   const char *x = (var == NULL ? "x" : var);
   int i, j;
   char xi [22]; /* long enough to hold x18446744073709551615; assumes that
                    var contains only one character */

   fprintf (file, "%s1 = ", f);
   sprintf (xi, "%s1", x);
   mpzxx_print_pari (file, g->W [0][0], h->W [0][0], xi);
   printf (";\n");
   for (i = 1; i < g->levels; i++) {
      printf ("%s%i = ", f, i+1);
      sprintf (xi, "%s%u", x, (unsigned int) i);
      for (j = g->d [i]; j >= 0; j--) {
         if (j < g->d [i])
            printf ("+");
         printf ("(");
         mpzxx_print_pari (file, g->W [i][j], h->W [i][j], xi);
         if (j >= 2)
            printf (")*%s%i^%i", x, i+1, j);
         else if (j == 1)
            printf (")*%s%i", x, i+1);
         else
            printf (")");
      }
      printf (";\n");
   }
}

/*****************************************************************************/
/*****************************************************************************/

static uint64_t mpz_hash (mpz_srcptr z)
   /* Return a hash value for z, without special thought to potential
      collisions. */
{
   int len;
   mp_limb_t h;
   int i;

   len = (z->_mp_size >= 0 ? z->_mp_size : -z->_mp_size);
   h = (mp_limb_t) z->_mp_size;
   for (i = 0; i < len; i++)
      h ^= z->_mp_d [i];

   return (uint64_t) h;
}

/*****************************************************************************/

static uint64_t mpzx_hash (mpzx_srcptr f)
   /* Return a hash value for f, without special thought to potential
      collisions. */
{
   uint64_t h, h0;
   unsigned int deg, shift, i;

   h = (uint64_t) f->deg;
   if (f->deg >= 0) {
      deg = (unsigned int) f->deg;
      for (i = 0; i <= deg; i++) {
         h0 = mpz_hash (f->coeff [i]);
         /* Circular shift by the position to break symmetries, so that
            at least polynomials such as X^2+X-1 and X^2-X+1 do not get
            the same hash value. */
         shift = i % 64;
         if (shift != 0)
            h0 = (h0 << shift) | (h0 >> (64 - shift));
         h ^= h0;
      }
   }

   return h;
}

/*****************************************************************************/

uint64_t mpzx_mod_hash (mpzx_srcptr f, mpz_srcptr p)
   /* Returns a hash value for f modulo p, without special thought to
      potential collisions. */
{
   return mpzx_hash (f) ^ mpz_hash (p);
}

/*****************************************************************************/
/*                                                                           */
/* Functions for mpzx modulo p                                               */
/*                                                                           */
/*****************************************************************************/

#if defined (HAVE_FLINT) && defined (HAVE_FLINT3)
typedef struct {
   const char *tmpdir;
   mpzx_srcptr m;
   mpz_srcptr p;
   unsigned long int a;
   int n;
   long int L;
   bool debug;
   bool written;
} pow_checkpoint_data_t;

/*****************************************************************************/

static double pow_checkpoint_interval (void)
   /* Return the number of seconds between two checkpoints of a power
      computation. It is read once from the environment variable
      CM_ECPP_CHECKPOINT; the default is one hour. A value of 0 (or an
      unparsable one) disables writing checkpoints, while existing ones
      are still read. */
{
   static bool init = false;
   static double interval = 3600.0;
   char *env;

   if (!init) {
      env = getenv ("CM_ECPP_CHECKPOINT");
      if (env != NULL) {
         interval = strtod (env, NULL);
         if (!(interval > 0))
            interval = 0;
      }
      init = true;
   }

   return interval;
}

/*****************************************************************************/

static void pow_checkpoint (mpzx_srcptr g, long int bit, void *data)
   /* Callback for cm_flint_mpzx_xplusa_pow_modmod_resume: write the
      intermediate result g after bit bit to a checkpoint file. */
{
   pow_checkpoint_data_t *d = (pow_checkpoint_data_t *) data;

   if (cm_file_write_pow (d->tmpdir, d->m, d->p, d->a, d->n, bit, g)) {
      d->written = true;
      if (d->debug)
         cm_file_printf ("    Power checkpoint at bit %li of %li\n",
            bit, d->L);
   }
   else
      cm_file_printf ("***** Warning: Could not write power checkpoint "
         "to %s\n", d->tmpdir);
}
#endif

/*****************************************************************************/

static void mpzx_xplusa_pow_modmod (mpzx_ptr g, unsigned long int a,
   mpz_srcptr e, int n, mpzx_srcptr m, mpz_srcptr p, const char *tmpdir,
   bool debug)
   /* Compute g = (X+a)^e modulo m and p, where e = (p-1)/n.
      If tmpdir is different from NULL and FLINT 3 is available, the
      computation is checkpointed periodically to a file in tmpdir, and
      it is resumed from such a file if one exists for the same m, p, a
      and n (see cm_file_write_pow). For large inputs this single power
      can take days, so without this the factor checkpoints of
      mpzx_oneroot_split_mod are of no help under a job time limit.
      The parameter n is only used to validate a checkpoint file. */
{
#if defined (HAVE_FLINT) && defined (HAVE_FLINT3)
   long int bit, L;
   double interval;
   pow_checkpoint_data_t data;
   cm_timer_t clock;

   if (tmpdir == NULL || m->deg < 2 || mpz_cmp_ui (e, 1) <= 0) {
      /* Nothing to checkpoint, or a trivial case that the resumable
         function does not handle. */
      cm_flint_mpzx_xplusa_pow_modmod (g, a, e, m, p);
      return;
   }

   L = (long int) mpz_sizeinbase (e, 2);
   interval = pow_checkpoint_interval ();

   if (cm_file_read_pow (tmpdir, &bit, g, m, p, a, n)
       && bit >= -1 && bit <= L - 2) {
      if (debug)
         cm_file_printf ("    Read power checkpoint at bit %li of %li\n",
            bit, L);
      if (bit == -1)
         /* The power is complete. */
         return;
      /* Continue with the next bit. */
      bit--;
   }
   else {
      /* Start from scratch with g = X + a, which accounts for the leading
         bit L-1 of e. */
      mpzx_set_deg (g, 1);
      mpz_set_ui (g->coeff [1], 1);
      mpz_set_ui (g->coeff [0], a);
      mpz_mod (g->coeff [0], g->coeff [0], p);
      bit = L - 2;
   }

   data.tmpdir = tmpdir;
   data.m = m;
   data.p = p;
   data.a = a;
   data.n = n;
   data.L = L;
   data.debug = debug;
   data.written = false;

   cm_timer_start (clock);
   cm_flint_mpzx_xplusa_pow_modmod_resume (g, a, e, m, p, bit, interval,
      pow_checkpoint, &data);
   cm_timer_stop (clock);

   /* Record the complete power (bit -1), so that an interruption during
      the gcd phase that follows does not require recomputing it. This is
      skipped for short computations, to avoid creating a file for every
      small step; the file is removed once a factor has been written. */
   if (interval > 0
       && (data.written || cm_timer_wc_get (clock) >= interval / 10))
      cm_file_write_pow (tmpdir, m, p, a, n, -1, g);
#else
   (void) n;
   (void) tmpdir;
   (void) debug;
#ifdef HAVE_FLINT
   cm_flint_mpzx_xplusa_pow_modmod (g, a, e, m, p);
#else
   cm_pari_mpzx_xplusa_pow_modmod (g, a, e, m, p);
#endif
#endif
}

/*****************************************************************************/

static void mpzx_monic_mod (mpzx_ptr f, mpz_srcptr p)
   /* Divide f in place by its dominant coefficient. */
{
   mpz_t inv;
   int i;

   if (mpz_cmp_ui (f->coeff [f->deg], 1) != 0) {
      mpz_init (inv);
      mpz_invert (inv, f->coeff [f->deg], p);
      for (i = 0; i < f->deg; i++)
         mpz_mul (f->coeff [i], f->coeff [i], inv);
      mpz_set_ui (f->coeff [f->deg], 1);
      mpzx_mod (f, f, p);
      mpz_clear (inv);
   }
}

/*****************************************************************************/

static void mpzx_gcd_mod (mpzx_ptr h, mpzx_srcptr f, mpzx_srcptr g,
   mpz_srcptr p)
   /* Compute h = gcd (f, g) modulo p and choose h monic. */
{
#ifdef HAVE_FLINT
   cm_flint_mpzx_gcd_mod (h, f, g, p);
#else
   cm_pari_mpzx_gcd_mod (h, f, g, p);
#endif
   mpzx_monic_mod (h, p);
}

/*****************************************************************************/
/*                                                                           */
/* Functions for finding roots of polynomials.                               */
/*                                                                           */
/*****************************************************************************/

static bool mpzx_eval_is_zero_mod (mpzx_srcptr f, mpz_srcptr x,
   mpz_srcptr p)
   /* Return whether f (x) = 0 modulo p, by Horner's scheme. */
{
   mpz_t v;
   int i;
   bool res;

   mpz_init_set (v, f->coeff [f->deg]);
   for (i = f->deg - 1; i >= 0; i--) {
      mpz_mul (v, v, x);
      mpz_add (v, v, f->coeff [i]);
      mpz_mod (v, v, p);
   }
   res = (mpz_cmp_ui (v, 0ul) == 0);
   mpz_clear (v);

   return res;
}

/*****************************************************************************/

static bool mpzx_oneroot_quadratic_mod (mpz_ptr root, mpzx_srcptr f,
   mpz_srcptr p)
   /* For a monic polynomial f = X^2 + b X + c of degree 2 with
      coefficients reduced modulo the odd prime p, try to compute a root
      modulo p by the quadratic formula; return true on success.
      The square root is computed by Tonelli-Shanks in cm_nt_mpz_tonelli,
      whose modular exponentiations use gwnum for large p, which is
      much faster than the generic integer arithmetic of PARI at the
      sizes occurring in ECPP. */
{
   mpz_t disc, s;
   bool res;

   mpz_init (disc);
   mpz_init (s);

   /* disc = b^2 - 4c */
   mpz_mul (disc, f->coeff [1], f->coeff [1]);
   mpz_submul_ui (disc, f->coeff [0], 4ul);
   mpz_mod (disc, disc, p);

   if (mpz_cmp_ui (disc, 0ul) == 0)
      mpz_set_ui (s, 0ul);
   else if (mpz_jacobi (disc, p) == 1)
      cm_nt_mpz_tonelli (s, disc, p);
   else {
      /* Cannot happen if f splits completely, but better to fail than
         to let Tonelli-Shanks abort. */
      mpz_clear (disc);
      mpz_clear (s);
      return false;
   }

   /* root = (s - b) / 2 */
   mpz_sub (root, s, f->coeff [1]);
   if (mpz_odd_p (root))
      mpz_add (root, root, p);
   mpz_tdiv_q_2exp (root, root, 1);
   mpz_mod (root, root, p);

   res = mpzx_eval_is_zero_mod (f, root, p);

   mpz_clear (disc);
   mpz_clear (s);

   return res;
}

/*****************************************************************************/

static bool mpzx_oneroot_cubic_mod (mpz_ptr root, mpzx_srcptr f,
   mpz_srcptr p)
   /* For a monic polynomial f = X^3 + b X^2 + c X + d of degree 3 with
      coefficients reduced modulo the prime p > 3 and splitting completely
      modulo p, try to compute a root by Cardano's formula; return true on
      success. Only the case p = 1 mod 3 is handled: Then the primitive
      cube roots of unity lie in the prime field and all quantities in
      Cardano's formula can be computed there, with one square root
      (cm_nt_mpz_tonelli) and one cube root (cm_nt_mpz_cuberoot). For
      p = 2 mod 3 the square root would lie in a quadratic extension,
      and the function returns false, leaving the work to the generic
      splitting algorithm.

      With beta = b/3, the substitution X = T - beta yields the depressed
      cubic T^3 + P T + Q with P = c - 3 beta^2 and
      Q = 2 beta^3 - c beta + d. For P = 0 a root is given by
      T = (-Q)^(1/3). Otherwise let E = (Q/2)^2 + (P/3)^3, which is a
      square since -3 is a square and the discriminant -108 E of a
      split polynomial is a square; with S a square root of E, choose
      u with u^3 = -Q/2 + S and v = -P/(3u). Then T = u + v is a root.
      Since f splits, the Lagrange resolvent u lies in the prime field,
      so that the cube root exists. */
{
   mpz_t inv3, beta, P, Q, E, S, u, v, tmp;
   bool res;

   if (mpz_fdiv_ui (p, 3) != 1)
      return false;

   mpz_init (inv3);
   mpz_init (beta);
   mpz_init (P);
   mpz_init (Q);
   mpz_init (E);
   mpz_init (S);
   mpz_init (u);
   mpz_init (v);
   mpz_init (tmp);

   /* inv3 = (2p+1)/3 is the inverse of 3 modulo p = 1 mod 3. */
   mpz_mul_2exp (inv3, p, 1);
   mpz_add_ui (inv3, inv3, 1ul);
   mpz_divexact_ui (inv3, inv3, 3ul);

   /* beta = b/3 */
   mpz_mul (beta, f->coeff [2], inv3);
   mpz_mod (beta, beta, p);
   /* P = c - 3 beta^2 */
   mpz_mul (tmp, beta, beta);
   mpz_mul_ui (tmp, tmp, 3ul);
   mpz_sub (P, f->coeff [1], tmp);
   mpz_mod (P, P, p);
   /* Q = 2 beta^3 - c beta + d = beta (2 beta^2 - c) + d */
   mpz_mul (Q, beta, beta);
   mpz_mul_2exp (Q, Q, 1);
   mpz_sub (Q, Q, f->coeff [1]);
   mpz_mul (Q, Q, beta);
   mpz_add (Q, Q, f->coeff [0]);
   mpz_mod (Q, Q, p);

   if (mpz_cmp_ui (P, 0ul) == 0) {
      /* T^3 = -Q */
      mpz_sub (tmp, p, Q);
      res = cm_nt_mpz_cuberoot (u, tmp, p);
      mpz_set_ui (v, 0ul);
   }
   else {
      /* Q/2 and P/3 */
      if (mpz_odd_p (Q))
         mpz_add (Q, Q, p);
      mpz_tdiv_q_2exp (Q, Q, 1);
      mpz_mul (P, P, inv3);
      mpz_mod (P, P, p);
      /* E = (Q/2)^2 + (P/3)^3 */
      mpz_mul (E, Q, Q);
      mpz_mul (tmp, P, P);
      mpz_mul (tmp, tmp, P);
      mpz_add (E, E, tmp);
      mpz_mod (E, E, p);
      if (mpz_cmp_ui (E, 0ul) == 0)
         mpz_set_ui (S, 0ul);
      else if (mpz_jacobi (E, p) == 1)
         cm_nt_mpz_tonelli (S, E, p);
      else {
         res = false;
         goto cleanup;
      }
      /* u^3 = -Q/2 + S; if this is 0, use the conjugate -Q/2 - S, which
         is then non-zero since P is non-zero. */
      mpz_sub (u, S, Q);
      mpz_mod (u, u, p);
      if (mpz_cmp_ui (u, 0ul) == 0) {
         mpz_add (u, S, Q);
         mpz_sub (u, p, u);
         mpz_mod (u, u, p);
      }
      res = cm_nt_mpz_cuberoot (u, u, p);
      if (res) {
         /* v = -(P/3) / u */
         mpz_invert (v, u, p);
         mpz_mul (v, v, P);
         mpz_sub (v, p, v);
         mpz_mod (v, v, p);
      }
   }

   if (res) {
      /* root = u + v - beta */
      mpz_add (root, u, v);
      mpz_sub (root, root, beta);
      mpz_mod (root, root, p);
      res = mpzx_eval_is_zero_mod (f, root, p);
   }

cleanup:
   mpz_clear (inv3);
   mpz_clear (beta);
   mpz_clear (P);
   mpz_clear (Q);
   mpz_clear (E);
   mpz_clear (S);
   mpz_clear (u);
   mpz_clear (v);
   mpz_clear (tmp);

   return res;
}

/*****************************************************************************/

static void mpzx_onefactor_split_mod (mpzx_ptr factor,
   mpzx_srcptr f, mpz_srcptr p, const char *tmpdir, bool debug)
   /* Compute in factor a non-trivial monic factor of the monic polynomial f
      over the prime field of characteristic p, assuming that f splits
      completely and that its coefficients are reduced modulo p.
      If tmpdir is different from NULL, the long power computation is
      checkpointed in files in this directory. */
{
   int n, target, min, i;
   unsigned long int a;
   mpz_t root, zeta, e, zeta_i;
   mpzx_t fact, pow, gcd;
   cm_timer_t clock, clock2;
   bool direct;

   cm_timer_start (clock);

   /* In degree at most 3, try the closed formulas first. They need a
      few modular exponentiations in the prime field, which use gwnum for
      large p, instead of the exponentiation of a polynomial modulo f (or,
      previously, PARI's formulas with its slower integer arithmetic; in
      the ECPP runs for which this matters, a quadratic level then took
      about 12 minutes and a cubic one about 3 hours). The formulas can
      only fail for a cubic when p = 2 mod 3, or for a polynomial that
      does not split; then the generic algorithm below is used. */
   direct = false;
   if (f->deg <= 3) {
      mpz_init (root);
      cm_timer_start (clock2);
      if (f->deg == 1) {
         mpz_sub (root, p, f->coeff [0]);
         mpz_mod (root, root, p);
         direct = true;
      }
      else if (f->deg == 2)
         direct = mpzx_oneroot_quadratic_mod (root, f, p);
      else
         direct = mpzx_oneroot_cubic_mod (root, f, p);
      cm_timer_stop (clock2);
      if (debug)
         cm_file_printf ("    Time for direct root (%s): %.1lf\n",
            direct ? "success" : "failure", cm_timer_get (clock2));
      if (direct) {
         /* Create a factor of degree 1, which is somewhat artificial. */
         mpzx_set_deg (factor, 1);
         mpz_set_ui (factor->coeff [1], 1);
         if (mpz_cmp_ui (root, 0) == 0)
            mpz_set_ui (factor->coeff [0], 0);
         else
            mpz_sub (factor->coeff [0], p, root);
      }
      mpz_clear (root);
   }

   if (!direct) {
      mpz_init (zeta);
      n = cm_pari_good_root_of_unity (zeta, p, f->deg);
      /* Fix a target degree of the factor for early abort to avoid more
         gcds when the factor is "small enough". The average degree of
         the gcd is f->deg / n; we stop at about twice that, with a bound
         guaranteed to be at most f->deg - 1 and at least 1 since
         2 <= n <= f->deg. */
      target = (2 * f->deg) / n - 1;
      if (debug)
         cm_file_printf ("    n = %i, target = %i\n", n, target);
      mpz_init (e);
      mpz_sub_ui (e, p, 1);
      mpz_divexact_ui (e, e, n);
      mpzx_init (pow, f->deg - 1);
      mpzx_init (gcd, -1);
      mpz_init (zeta_i);
      mpzx_init (fact, -1);
      /* Set a to a "random", but deterministic value. */
      a = (unsigned long int) mpzx_mod_hash (f, p);
      while (fact->deg == -1) {
         cm_timer_start (clock2);
         a++;
         mpzx_xplusa_pow_modmod (pow, a, e, n, f, p, tmpdir, debug);
         cm_timer_stop (clock2);
         if (debug)
            cm_file_printf ("    Time for power: %.1lf\n",
               cm_timer_get (clock2));
         mpz_set_ui (zeta_i, 1);
         if (pow->deg >= 1)
            for (i = 1;
               i <= n && (fact->deg == -1 || fact->deg > target);
               i++) {
               cm_timer_start (clock2);
               mpz_mul (zeta_i, zeta_i, zeta);
               mpz_mod (zeta_i, zeta_i, p); /* zeta^i */
               /* Shift the power and compute the gcd with f. */
               mpz_sub (pow->coeff [0], pow->coeff [0], zeta_i);
               mpz_mod (pow->coeff [0], pow->coeff [0], p);
               mpzx_gcd_mod (gcd, pow, f, p);
               /* Shift the power back. */
               mpz_add (pow->coeff [0], pow->coeff [0], zeta_i);
               mpz_mod (pow->coeff [0], pow->coeff [0], p);
               cm_timer_stop (clock2);
               if (debug)
                  cm_file_printf ("    Time for gcd, degree %i: %.1lf\n",
                     gcd->deg, cm_timer_get (clock2));
               if (gcd->deg >= 1) {
                  /* Consider the smaller one of gcd and f / gcd. Since gcd
                     usually has a low degree, this optimisation is of
                     interest only when f has low degree, so without much
                     impact overall. */
                  min = CM_MIN (gcd->deg, f->deg - gcd->deg);
                  if (fact->deg == -1 || min < fact->deg) {
                     if (min != gcd->deg)
                        cm_pari_mpzx_divexact_mod (gcd, f, gcd, p);
                     mpzx_clear (fact);
                     fact [0] = gcd [0];
                     mpzx_init (gcd, -1);
                  }
               }
            }
      }

      mpzx_set (factor, fact);

      mpz_clear (zeta);
      mpz_clear (e);
      mpzx_clear (pow);
      mpzx_clear (gcd);
      mpz_clear (zeta_i);
      mpzx_clear (fact);
   }

   cm_timer_stop (clock);
}

/*****************************************************************************/

void mpzx_oneroot_split_mod (mpz_ptr root, mpzx_srcptr f, mpz_srcptr p,
   const char *tmpdir, bool verbose, bool debug)
   /* Compute in root a root of the polynomial f over the prime field
      of characteristic p, assuming that f splits completely. */
{
   mpzx_t F, factor;
   cm_timer_t clock;

   cm_timer_start (clock);
   if (verbose && f->deg > 1)
      cm_file_printf ("  Root finding in degree %i\n", f->deg);

   mpzx_init (F, f->deg);
   mpzx_init (factor, -1);
   mpzx_mod (F, f, p);
   mpzx_monic_mod (F, p);

   while (F->deg != 1) {
      /* Try to read a factor of F from a checkpointing file. */
      if (tmpdir != NULL && cm_file_read_factor (tmpdir, factor, F, p)) {
         if (debug)
            cm_file_printf ("    Read factor of degree %i\n", factor->deg);
      }
      else {
         /* Find a factor. */
         mpzx_onefactor_split_mod (factor, F, p, tmpdir, debug);

         /* Write the factor to a checkpointing file. */
         if (tmpdir != NULL)
            cm_file_write_factor (tmpdir, factor, F, p);
      }
      /* The factor file supersedes any checkpoint of the power
         computation for F; remove it (also when the factor was read, in
         case a previous run was interrupted between the two steps). */
      if (tmpdir != NULL)
         cm_file_remove_pow (tmpdir, F, p);

      /* Replace F by the factor. */
      mpzx_set (F, factor);
   }

   if (mpz_cmp_ui (F->coeff [0], 0) == 0)
      mpz_set_ui (root, 0);
   else
      mpz_sub (root, p, F->coeff [0]);

   mpzx_clear (F);
   mpzx_clear (factor);

   cm_timer_stop (clock);
   if (verbose && f->deg > 1)
      cm_file_printf ("  Time for root: %.1f\n", cm_timer_get (clock));
}

/*****************************************************************************/

