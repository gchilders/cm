/*

cornacchia.c - Cornacchia's algorithm using GMP's half gcd

Copyright (C) 2022 Robert Gerbicz
Copyright (C) 2026 Greg Childers

This file is part of CM.

The algorithm and its implementation follow corn.c by Robert Gerbicz
(https://github.com/gerbicz/CM), released as "Free software, sell,
resell, use, modify it, whatever you want"; it was adapted to the CM
library and its residue computations were widened to 64 bits.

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

/* Solve 4p = T^2 + D V^2 for an odd prime p and D > 0, D = 0 or 3 mod 4,
   given a square root of -D modulo p.

   Outline:
   1. Make root a square root of -D modulo 4p and apply GMP's half gcd to
      (2p, root); its output pair (a0, b0) consists of consecutive
      remainders of the Euclidean algorithm of about half the size.
   2. Continue the Euclidean algorithm only on the top few limbs of
      (a0, b0) while tracking the transformation matrix, until the
      remainder drops below 2 sqrt (p); this takes constant time. With
      probability about eps the truncated quotients differ from the true
      ones; then the candidate T is wrong and the final checks reject it,
      so that at worst a solution is missed, but never a wrong one
      returned.
   3. Cheap necessary conditions on T modulo 8, modulo D and modulo the
      odd primes up to 53 (quadratic residuosity of D (4p - T^2)) come
      before the full square test, which is the only expensive step left.
   Any (T, V) returned satisfies 4p = T^2 + D V^2 exactly. */

/*****************************************************************************/

static void copy_toplimbs (mpz_ptr a, mpz_srcptr b, mp_size_t numlimb)
   /* Set a to the top numlimb limbs of b, which has at least that many
      limbs. */
{
   mpz_tdiv_q_2exp (a, b, (mpz_size (b) - numlimb) * GMP_NUMB_BITS);
}

/*****************************************************************************/

static int legendre_small (long int a, int q)
   /* Return the Legendre symbol (a / q) for an odd prime q < 64,
      computed by Euler's criterion. */
{
   long int r = 1, b, e;

   a %= q;
   if (a < 0)
      a += q;
   if (a == 0)
      return 0;
   for (b = a, e = (q - 1) / 2; e > 0; e >>= 1) {
      if (e & 1)
         r = (r * b) % q;
      b = (b * b) % q;
   }

   return (r == 1 ? 1 : -1);
}

/*****************************************************************************/

static bool corn_solve (const int_cl_t D, mpz_srcptr p, mpz_ptr root,
   mpz_ptr T, mpz_ptr V, bool *fail)
   /* Solve 4p = T^2 + D V^2 for odd p, D > 0 with D = 0 or 3 mod 4,
      given root with root^2 = -D mod p, 0 < root < p; root is modified.
      V may be NULL. The return value indicates whether a solution was
      found. *fail is set to true when the half gcd step could not be
      carried out, so that the caller should fall back to another
      implementation. */
{
   /* 1/eps, where eps bounds the probability that the Euclidean steps on
      the truncated numbers go wrong; a much smaller eps only slows the
      code down. */
   const unsigned long int inveps = 1000000;
   /* Odd primes whose product still fits into 64 bits, and the
      product. */
   const int ptab [] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
      47, 53, 0};
   const unsigned long int prodprimes = 16294579238595022365UL;
   bool ans = false;
   mpz_t p2, a0, b0, sq, tmp, u, t, q, m00, m01, m10, m11, qres;
   mp_size_t ret, limbs, limbs2;
   unsigned long int R0, R1, r4p;
   int g, j, r0, r1, r2, r3, r5, res, qq;

   mpz_init (p2);
   mpz_init (a0);
   mpz_init (b0);
   mpz_init (sq);
   mpz_init (tmp);
   mpz_init (u);
   mpz_init (t);
   mpz_init (q);
   mpz_init (m00);
   mpz_init (m01);
   mpz_init (m10);
   mpz_init (m11);
   mpz_init (qres);

   mpz_mul_2exp (p2, p, 1);

   /* Give root the parity of D; then root^2 = -D mod 4 and so
      root^2 = -D mod 4p. */
   if ((D % 2 != 0) != (mpz_odd_p (root) != 0))
      mpz_add (root, root, p);

   ret = cm_gmp_halfgcd (p2, root, a0, b0);
   if (ret == 0) {
      *fail = true;
      goto mydel;
   }
   if (mpz_cmp (a0, b0) < 0)
      mpz_swap (a0, b0);

   limbs = mpz_size (p);

   /* Drop the low limbs2 = (limbs+1)/2 - g limbs of a0 and b0 for the
      remaining Euclidean steps; g = 1 or 2 is almost always enough.
      Choose the smallest g for which the truncated b0 is small compared
      to sq^2, that is, t < eps * sq^2. */
   for (g = 1; ; g++) {
      limbs2 = (limbs + 1) / 2 - g;
      if ((mp_size_t) mpz_size (a0) <= limbs2
          || (mp_size_t) mpz_size (b0) <= limbs2)
         continue;
      if (limbs2 < 0 || g >= 10) {
         /* The numbers are too small for the truncation approach; let
            the caller use another method. */
         *fail = true;
         goto mydel;
      }
      /* sq: the top limbs of 2 * sqrt (p), at the same scale as u and t. */
      copy_toplimbs (sq, p, limbs - 2 * limbs2);
      mpz_sqrt (sq, sq);
      mpz_mul_2exp (sq, sq, 1);
      copy_toplimbs (u, a0, mpz_size (a0) - limbs2);
      copy_toplimbs (t, b0, mpz_size (b0) - limbs2);
      mpz_pow_ui (tmp, sq, 2);
      mpz_fdiv_q_ui (tmp, tmp, inveps);
      if (mpz_cmp (t, tmp) < 0)
         break;
   }

   /* Euclidean algorithm on the truncated numbers, maintaining
      u = m00*a0 + m01*b0 and t = m10*a0 + m11*b0 for the full numbers. */
   mpz_set_ui (m00, 1);
   mpz_set_ui (m01, 0);
   mpz_set_ui (m10, 0);
   mpz_set_ui (m11, 1);
   while (mpz_cmp (u, sq) > 0 && mpz_cmp (t, sq) > 0) {
      mpz_fdiv_q (q, u, t);
      mpz_submul (u, t, q);
      mpz_submul (m00, m10, q);
      mpz_submul (m01, m11, q);
      mpz_swap (u, t);
      mpz_swap (m00, m10);
      mpz_swap (m01, m11);
   }
   /* Now T = m10*a0 + m11*b0 is the first remainder below 2 sqrt (p). */

   /* Necessary condition modulo 8: V^2 is 0, 1 or 4 mod 8, so
      4p - T^2 = D V^2 is 0, D or 4D mod 8. */
   mpz_fdiv_r_2exp (tmp, a0, 3);
   r0 = mpz_get_ui (tmp);
   mpz_fdiv_r_2exp (tmp, m10, 3);
   r1 = mpz_get_ui (tmp);
   mpz_fdiv_r_2exp (tmp, b0, 3);
   r2 = mpz_get_ui (tmp);
   mpz_fdiv_r_2exp (tmp, m11, 3);
   r3 = mpz_get_ui (tmp);
   mpz_fdiv_r_2exp (tmp, p, 3);
   r4p = 4 * mpz_get_ui (tmp);
   r5 = D & 7;
   res = (r4p - (r0 * r1 + r2 * r3) * (r0 * r1 + r2 * r3)) & 7;
   if (res != 0 && res != r5 && res != ((4 * r5) & 7))
      goto mydel;

   /* Reconstruct T in a0. */
   mpz_mul (a0, a0, m10);
   mpz_addmul (a0, b0, m11);

   /* Necessary condition modulo D: T^2 = 4p mod D. The residues need
      an unsigned long, since D may exceed 2^31. */
   mpz_fdiv_r_ui (tmp, p, D);
   mpz_mul_ui (tmp, tmp, 4);
   r4p = mpz_fdiv_r_ui (tmp, tmp, D);
   mpz_fdiv_r_ui (tmp, a0, D);
   mpz_mul (tmp, tmp, tmp);
   mpz_mod_ui (tmp, tmp, D);
   if (mpz_cmp_ui (tmp, r4p) != 0)
      goto mydel;

   /* D (4p - T^2) = (D V)^2 must be a square modulo every small prime. */
   R0 = mpz_fdiv_r_ui (tmp, a0, prodprimes);
   R1 = mpz_fdiv_r_ui (tmp, p, prodprimes);
   for (j = 0; ptab [j] != 0; j++) {
      qq = ptab [j];
      r0 = R0 % qq;
      r1 = (R1 % qq) << 2;
      r2 = D % qq;
      r1 = ((r1 - r0 * r0) * r2) % qq;
      if (legendre_small (r1, qq) == -1)
         goto mydel;
   }

   /* Full test: compute V^2 = (4p - T^2) / D and check for a square. */
   mpz_pow_ui (tmp, a0, 2);
   mpz_submul_ui (tmp, p, 4);
   mpz_neg (tmp, tmp);
   if (mpz_sgn (tmp) > 0) {
      mpz_divexact_ui (tmp, tmp, D);
      if (V == NULL) {
         if (mpz_perfect_square_p (tmp)) {
            ans = true;
            mpz_set (T, a0);
         }
      }
      else {
         mpz_sqrtrem (V, qres, tmp);
         if (mpz_sgn (qres) == 0) {
            ans = true;
            mpz_set (T, a0);
         }
      }
   }

mydel:
   mpz_clear (p2);
   mpz_clear (a0);
   mpz_clear (b0);
   mpz_clear (sq);
   mpz_clear (tmp);
   mpz_clear (u);
   mpz_clear (t);
   mpz_clear (q);
   mpz_clear (m00);
   mpz_clear (m01);
   mpz_clear (m10);
   mpz_clear (m11);
   mpz_clear (qres);

   return ans;
}

#endif /* HAVE_GMP_HGCD */

/*****************************************************************************/

bool cm_cornacchia (mpz_ptr t, mpz_ptr v, mpz_srcptr p, mpz_srcptr root,
   const int_cl_t d)
   /* Same interface as cm_pari_cornacchia: compute t (and v if not NULL)
      with 4p = t^2 - d v^2 for the odd prime p and the imaginary-quadratic
      discriminant d, a square modulo p with |d| < 4p; root, if not NULL,
      is a precomputed square root of d modulo p. The return value
      indicates whether such a t exists.
      When CM was configured with --with-gmp-src and the GMP library at
      run time matches, GMP's half gcd is used for p of more than 512
      bits, which is faster than the PARI based version; otherwise, or
      when the half gcd cannot be applied, cm_pari_cornacchia is
      called. */
{
#ifdef HAVE_GMP_HGCD
   /* Checked once per process whether the GMP library matches the
      header the half gcd wrapper was compiled with. */
   static int usable = -1;
   const unsigned long int limit_gmp_hgcd = 512;
   bool ans = false, fail = false;
   mpz_t rootloc;

   if (usable == -1) {
      usable = cm_gmp_hgcd_usable () ? 1 : 0;
      if (!usable)
         printf ("***** Warning: GMP library version %s differs from the "
            "source tree CM was built with;\n      falling back to PARI "
            "for Cornacchia's algorithm.\n", gmp_version);
   }

   if (!usable || mpz_sizeinbase (p, 2) <= limit_gmp_hgcd)
      return cm_pari_cornacchia (t, v, p, root, d);

   mpz_init (rootloc);
   if (root != NULL)
      mpz_set (rootloc, root);
   else
      cm_nt_mpz_tonelli_si (rootloc, d, p);

   ans = corn_solve (-d, p, rootloc, t, v, &fail);
   if (fail)
      ans = cm_pari_cornacchia (t, v, p, rootloc, d);

   mpz_clear (rootloc);

   return ans;
#else
   return cm_pari_cornacchia (t, v, p, root, d);
#endif
}
