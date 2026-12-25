/*

nt.c - number theoretic helper functions

Copyright (C) 2009, 2010, 2015, 2021, 2022, 2023 Andreas Enge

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
#include "gwnum/giants.h"
#include "gwnum/gwnum.h"
#include "gwnum/gwcommon.h"
#include "gwnum/gwthread.h"

static void cm_mpz_powm (mpz_ptr z, mpz_srcptr a, mpz_srcptr e, mpz_srcptr p);
#ifndef HAVE_FLINT3
static void tree_gcd (mpz_t *gcd, mpz_srcptr n, mpz_t *m, int no_m);
#endif
void gw_powm ( mpz_ptr mr, mpz_srcptr mb_inp, mpz_srcptr me, mpz_srcptr mn );
static void cm_nt_mpz_tonelli_with_generator (mpz_ptr root, mpz_srcptr a,
   mpz_srcptr p, unsigned int e, mpz_srcptr q, mpz_srcptr z);

/*****************************************************************************/

long int cm_nt_gcd (long int a, long int b)
   /* returns the positive gcd of a and b */

{
   long int r, a_local, b_local;

   if (a == 0)
      return b;
   else if (b == 0)
      return a;
   else
   {
      if (a < 0)
         a_local = -a;
      else
         a_local = a;
      if (b < 0)
         b_local = -b;
      else
         b_local = b;
      r = a_local % b_local;
      while (r > 0)
      {
         a_local = b_local;
         b_local = r;
         r = a_local % b_local;
      }
      return b_local;
   }
}

/*****************************************************************************/

int cm_nt_kronecker (int_cl_t a, int_cl_t b)
   /* Compute the Kronecker symbol (a / b) following Algorithm 1.4.12
      in Cohen93 (by the binary algorithm). */
{
   const int tab [8] = {0, 1, 0, -1, 0, -1, 0, 1};
   int k;
   int_cl_t r;

   /* step 1 */
   if (b == 0) {
      if (a == 1 || a == -1)
         return 1;
      else
         return 0;
   }

   /* step 2*/
   if (a % 2 == 0 && b % 2 == 0)
      return 0;

   while (b % 4 == 0)
      b >>= 2;
   if (b % 2 == 0) {
      b >>= 1;
      k = tab [cm_classgroup_mod (a, (uint_cl_t) 8)];
   }
   else
      k = 1;

   if (b < 0) {
      b = -b;
      if (a < 0)
         k = -k;
   }

   /* step 3 */
   a = cm_classgroup_mod (a, b);

   /* steps 4 to 6 */
   while (a != 0) {
      while (a % 4 == 0)
         a >>= 2;
      if (a % 2 == 0) {
         a >>= 1;
         k *= tab [cm_classgroup_mod (b, (uint_cl_t) 8)];
      }
      if (b > a) {
         r = b - a;
         if (   cm_classgroup_mod (a, (uint_cl_t) 4) == 3
             && cm_classgroup_mod (b, (uint_cl_t) 4) == 3)
            k = -k;
         b = a;
         a = r;
      }
      else
         a -= b;
   }

   if (b > 1)
      return 0;
   else
      return k;
}

/*****************************************************************************/

static void cm_mpz_powm (mpz_ptr z, mpz_srcptr a, mpz_srcptr e, mpz_srcptr p)
{
   gw_powm (z, a, e, p);
}

/*****************************************************************************/

#define INI_FFT_SIZE 0 // Increase if trouble
#define MAX_STRING_LENGTH 200000
#define GW_THRESHOLD 8192
#define SAFE 64 // Careful loops for large base loop.
#define ROUND_OFF_LIMIT 0.35
#define ZQ 17586324677945679473ULL // 64 bit prime for Gerbicz EDAC
#define w2m(wx,gx,mx) gwtogiant(&gwdata,wx,gx);gtompz(gx,mx);

/*****************************************************************************/

void small_base_exp ( mpz_ptr mr, double db, mpz_srcptr me, mpz_srcptr mn )
{
    int fft_size = INI_FFT_SIZE;
    int string_length;
    int g_length;
    int j;
    int zstep;
    unsigned zb = db;
    char string [MAX_STRING_LENGTH];
    mpz_t zr, zn, zc, zrq;
    gwnum wr, wc;
    gwhandle gwdata;
    giant gr, gn;
    mpz_init ( zr );
    mpz_init ( zn );
    mpz_init ( zc );
    mpz_init ( zrq );
    mpz_mul_ui ( zn, mn, ZQ );
    mpz_get_str ( string, 10, zn );
    string_length = strlen ( string );
    zstep = ceil ( sqrt ( string_length ) ) + 1;
    g_length = ( string_length >> 2 ) + 16;
    gr  = newgiant ( g_length );
    gn  = newgiant ( g_length );
    ctog ( string, gn );
    gwinit ( &gwdata );
    gwset_maxmulbyconst ( &gwdata, (long) db );
    gwset_larger_fftlen_count ( &gwdata, fft_size );
    gwsetup_general_mod_giant ( &gwdata, gn );
    gwsetmulbyconst ( &gwdata, (long) db );
    wr = gwalloc ( &gwdata );
    wc = gwalloc ( &gwdata );
    gwerror_checking ( &gwdata, 1 );
    dbltogw ( &gwdata, db, wr );
    mpz_set_ui ( zr, zb );
    for ( int i = mpz_sizeinbase ( me, 2 ) - 2; i >= 0; )
    {
        mpz_set ( zc, zr );
        gwcopy ( &gwdata, wr, wc );
        for ( j = 0; j < zstep && i >= 0; j++, i-- )
        {
            if ( mpz_tstbit ( me, i ) )
            {
                gwsquare2 ( &gwdata, wr, wr, GWMUL_MULBYCONST ); // From gwnum.h
                mpz_mul ( zr, zr, zr );
                mpz_mul_ui ( zr, zr, zb );
                mpz_mod_ui ( zr, zr, ZQ );
            }
            else
            {
                gwsquare2 ( &gwdata, wr, wr, 0x0000 );
                mpz_mul ( zr, zr, zr );
                mpz_mod_ui ( zr, zr, ZQ );
            }
        }
        w2m ( wr, gr, mr );
        mpz_mod_ui ( zrq, mr, ZQ );
        if ( gw_get_maxerr ( &gwdata ) > ROUND_OFF_LIMIT || mpz_cmp ( zrq, zr ) != 0 )
        {
	  //            printf ( "*** (sm) Upping FFT size due to round off error or Gerbicz error before bit %d.\n", i );
            gwtogiant ( &gwdata, wc, gr );
            gwdone ( &gwdata );
            gwinit ( &gwdata );
            gwset_maxmulbyconst ( &gwdata, (long) db );
            gwset_larger_fftlen_count ( &gwdata, ++fft_size );
            gwsetup_general_mod_giant ( &gwdata, gn );
            gwsetmulbyconst ( &gwdata, (long) db );
            wr = gwalloc ( &gwdata );
            wc = gwalloc ( &gwdata );
            gwerror_checking ( &gwdata, 1 );
            gianttogw ( &gwdata, gr, wr );
            mpz_set ( zr, zc );
            i += j;
        }
    }
    w2m ( wr, gr, mr );
    gwdone ( &gwdata );
    mpz_mod ( mr, mr, mn );
    mpz_clear ( zr );
    mpz_clear ( zn );
    mpz_clear ( zc );
    mpz_clear ( zrq );
    free ( gn );
    free ( gr );
}

/*****************************************************************************/

void medium_base_exp ( mpz_ptr mr, double db, mpz_srcptr me, mpz_srcptr mn )
{
    int fft_size = INI_FFT_SIZE;
    int string_length;
    int g_length;
    int zstep;
    int j;
    unsigned zb = db;
    char string [MAX_STRING_LENGTH];
    mpz_t zr, zn, zc, zrq;
    giant gr, gn;
    gwnum wr, wc;
    gwhandle gwdata;
    mpz_init ( zr );
    mpz_init ( zn );
    mpz_init ( zc );
    mpz_init ( zrq );
    mpz_mul_ui ( zn, mn, ZQ );
    mpz_get_str ( string, 10, zn );
    string_length = strlen ( string );
    zstep = ceil ( sqrt ( string_length ) ) + 1;
    g_length = ( string_length >> 2 ) + 16;
    gr = newgiant ( g_length );
    gn = newgiant ( g_length );
    ctog ( string, gn );
    gwinit ( &gwdata );
    gwset_larger_fftlen_count ( &gwdata, fft_size );
    gwsetup_general_mod_giant ( &gwdata, gn );
    wr = gwalloc ( &gwdata );
    wc = gwalloc ( &gwdata );
    gwerror_checking ( &gwdata, 1 );
    dbltogw ( &gwdata, db, wr );
    mpz_set_ui ( zr, zb );
    for ( int i = mpz_sizeinbase ( me, 2 ) - 2 ; i >= 0; )
    {
        gwcopy ( &gwdata, wr, wc );
        mpz_set ( zc, zr );
        for ( j = 0; j < zstep && i >= 0; j++, i-- )
        {
            gwsquare2 ( &gwdata, wr, wr, 0x0000 );
            mpz_mul ( zr, zr, zr );
            mpz_mod_ui ( zr, zr, ZQ );
            if ( mpz_tstbit ( me, i ) )
            {
                gwsmallmul ( &gwdata, db, wr );
                mpz_mul_ui ( zr, zr, zb );
                mpz_mod_ui ( zr, zr, ZQ );
            }
        }
        w2m ( wr, gr, mr );
        mpz_mod_ui ( zrq, mr, ZQ );
        if ( gw_get_maxerr ( &gwdata ) > ROUND_OFF_LIMIT || mpz_cmp ( zrq, zr ) != 0 )
        {
	  //            printf ( "*** (md) Upping FFT size due to round off error or Gerbicz error before bit %d.\n", i );
            gwtogiant ( &gwdata, wc, gr );
            gwdone ( &gwdata );
            gwinit ( &gwdata );
            gwset_larger_fftlen_count ( &gwdata, ++fft_size );
            gwsetup_general_mod_giant ( &gwdata, gn );
            wr = gwalloc ( &gwdata );
            wc = gwalloc ( &gwdata );
            gwerror_checking ( &gwdata, 1 );
            gianttogw ( &gwdata, gr, wr );
            mpz_set ( zr, zc );
            i += j;
        }
    }
    w2m ( wr, gr, mr );
    gwdone ( &gwdata );
    mpz_mod ( mr, mr, mn );
    mpz_clear ( zr );
    mpz_clear ( zn );
    mpz_clear ( zc );
    mpz_clear ( zrq );
    free ( gn );
    free ( gr );
}

/*****************************************************************************/

void large_base_exp ( mpz_ptr mr, mpz_srcptr mb, mpz_srcptr me, mpz_srcptr mn )
{
    int fft_size = INI_FFT_SIZE;
    int string_length;
    int g_length;
    int j = mpz_sizeinbase ( me, 2 ) - 2;
    int k = j - SAFE;
    int zstep;
    char string [MAX_STRING_LENGTH];
    mpz_t zr, zb, zn, zc, zrq;
    giant gr, gb, gn;
    gwnum wr, wb, wc;
    gwhandle gwdata;
    mpz_init ( zr );
    mpz_init ( zn );
    mpz_init_set ( zb, mb );
    mpz_init ( zc );
    mpz_init ( zrq );
    mpz_mod_ui ( zb, zb, ZQ );
    mpz_mul_ui ( zn, mn, ZQ );
    mpz_get_str ( string, 10, zn );
    string_length = strlen ( string );
    zstep = ceil ( sqrt ( string_length ) ) + 1;
    g_length = ( string_length >> 2 ) + 16;
    gr = newgiant ( g_length );
    gb = newgiant ( g_length );
    gn = newgiant ( g_length );
    ctog ( string, gn );
    gwinit ( &gwdata );
    gwset_larger_fftlen_count ( &gwdata, fft_size );
    gwsetup_general_mod_giant ( &gwdata, gn );
    wr = gwalloc ( &gwdata );
    wb = gwalloc ( &gwdata );
    wc = gwalloc ( &gwdata );
    gwerror_checking ( &gwdata, 1 );
    mpztog ( mb, gb );
    gianttogw ( &gwdata, gb, wb );
    gwcopy ( &gwdata, wb, wr );
    mpz_set ( zr, zb );
    for ( int i = j; i > k; i-- )
    {
        gwmul3_carefully ( &gwdata, wr, wr, wr, 0x0000 );
        mpz_mul ( zr, zr, zr );
        mpz_mod_ui ( zr, zr, ZQ );
        if ( mpz_tstbit ( me, i ) )
        {
            gwmul_carefully ( &gwdata, wb, wr );
            mpz_mul ( zr, zr, zb );
            mpz_mod_ui ( zr, zr, ZQ );
        }
    }
    for ( int i = k ; i > SAFE; )
    {
        gwcopy ( &gwdata, wr, wc );
        mpz_set ( zc, zr );
        for ( j = 0; j < zstep && i > SAFE; j++, i-- )
        {
            gwsquare2 ( &gwdata, wr, wr, 0x0000 );
            mpz_mul ( zr, zr, zr );
            mpz_mod_ui ( zr, zr, ZQ );
            if ( mpz_tstbit ( me, i ) )
            {
                gwmul3 ( &gwdata, wb, wr, wr, 0x0002 );
                mpz_mul (zr, zr, zb );
                mpz_mod_ui ( zr, zr, ZQ );
            }
        }
        w2m ( wr, gr, mr );
        mpz_mod_ui ( zrq, mr, ZQ );
        if ( gw_get_maxerr ( &gwdata ) > ROUND_OFF_LIMIT || mpz_cmp ( zrq, zr ) != 0 )
        {
	  //            printf ( "*** (lg) Upping FFT size due to round off error or Gerbicz error before bit %d.\n", i );
            gwtogiant ( &gwdata, wc, gr );
            gwdone ( &gwdata );
            gwinit ( &gwdata );
            gwset_larger_fftlen_count ( &gwdata, ++fft_size );
            gwsetup_general_mod_giant ( &gwdata, gn );
            wr = gwalloc ( &gwdata );
            wb = gwalloc ( &gwdata );
            wc = gwalloc ( &gwdata );
            gwerror_checking ( &gwdata, 1 );
            gianttogw ( &gwdata, gb, wb );
            gianttogw ( &gwdata, gr, wr );
            mpz_set ( zr, zc );
            i += j;
        }
    }
    for ( int i = SAFE; i >= 0; i-- )
    {
        gwmul3_carefully ( &gwdata, wr, wr, wr, 0x0000 );
        mpz_mul ( zr, zr, zr );
        mpz_mod_ui ( zr, zr, ZQ );
        if ( mpz_tstbit ( me, i ) )
        {
            gwmul_carefully ( &gwdata, wb, wr );
            mpz_mul ( zr, zr, zb );
	    mpz_mod_ui ( zr, zr, ZQ );
        }
    }
    w2m ( wr, gr, mr );
    mpz_mod_ui ( zrq, mr, ZQ );
    if ( mpz_cmp ( zrq, zr ) != 0 )
    {
	   printf ( "Uh oh!!\n" );
	   exit ( -1 );
    }
    gwdone ( &gwdata );
    mpz_mod ( mr, mr, mn );
    mpz_clear ( zr );
    mpz_clear ( zn );
    mpz_clear ( zc );
    mpz_clear ( zrq );
    mpz_clear ( zb );
    free ( gn );
    free ( gr );
}

/*****************************************************************************/

int gw_prp ( mpz_srcptr mn )
{ // base 3 euler
    int size = mpz_sizeinbase ( mn, 2 );
    if ( size < GW_THRESHOLD )
    {
      if ( size < 3000 )
	   {
	      return ( mpz_probab_prime_p ( mn, 0 ) > 0 );
	   }
      else
	   {
	      return ( mpz_millerrabin ( mn, 1 ) > 0 );
	   }
    }
    int res = 0;
    mpz_t mr;
    mpz_t me;
    mpz_init ( mr );
    mpz_init ( me );
    mpz_sub_ui ( me, mn, 1 );
    mpz_tdiv_q_2exp ( me, me, 1 );
    small_base_exp ( mr, 3.0, me, mn );
    if ( mpz_cmp_ui ( mr, 1 ) == 0 )
    {
        res = 1;
    }
    else
    {
        mpz_add_ui ( mr, mr, 1 );
        mpz_mod (mr, mr, mn );
        if ( mpz_cmp_ui ( mr, 0 ) == 0 )
        {
            res = 1;
        }
    }
    mpz_clear ( mr );
    mpz_clear ( me );
    return ( res );
}

/*****************************************************************************/

void gw_powm ( mpz_ptr mr, mpz_srcptr mb_inp, mpz_srcptr me, mpz_srcptr mn )
{
    if ( mpz_sizeinbase ( me, 2 ) < GW_THRESHOLD )
    {
#ifdef HAVE_FLINT3
      cm_flint_mpz_powm (mr, mb_inp, me, mn);
#else
      mpz_powm (mr, mb_inp, me, mn);
#endif
      return;
    }
    int base_sign = mpz_sgn ( mb_inp );
    int base_size = mpz_sizeinbase ( mb_inp, 2 );
    double db;
    mpz_t mb;
    mpz_init_set ( mb, mb_inp );
    if ( base_sign == -1 )
    {
        mpz_neg ( mb, mb );
    }
    if ( base_size < 26 )
    {
        db = (double) mpz_get_ui ( mb );
        if ( base_size < 9 )
        {
            small_base_exp ( mr, db, me, mn );
        }
        else
        {
            medium_base_exp ( mr, db, me, mn );
        }
    }
    else
    {
	    large_base_exp ( mr, mb, me, mn );
    }
    if ( base_sign == -1 && mpz_odd_p ( me ) )
    {
        mpz_neg ( mr, mr );
        mpz_mod ( mr, mr, mn );
    }
    mpz_clear ( mb );

}

/*****************************************************************************/

int cm_nt_is_prime (mpz_srcptr n)

{
   /* According to Table 1 of
      https://doi.org/10.1090/S0025-5718-1989-0982368-4
      the probability that a Miller-Rabin test fails for a random number
      and a random base for numbers with 900 digits is less than 10^(-109).
      We hope that this still holds for the fixed base 2. */
   return gw_prp (n);
}

/*****************************************************************************/

unsigned long int cm_nt_next_prime (const unsigned long int n)
   /* returns the prime following n */

{
   static bool init = true;
#ifdef WITH_MPI
   static unsigned long int P [664579];
      /* primes up to 10^7 */
#else
   static unsigned long int P [9592];
      /* primes up to 10^5 */
#endif
   const unsigned int size = sizeof (P) / sizeof (unsigned long int);

   if (init) {
      mpz_t p;
      unsigned int i;

      mpz_init_set_ui (p, 0ul);
      for (i = 0; i < size; i++) {
         mpz_nextprime (p, p);
         P [i] = mpz_get_ui (p);
      }

      mpz_clear (p);
      init = false;
   }

   if (n < P [size - 1]) {
      /* search in prime list; loop invariants:
         left <= right
         P [0], ..., P [left - 1] <= n
         P [right], ..., P [size - 1] > n      */
      unsigned int left = 0, right = size - 1, middle;
      while (left != right) {
         middle = (left + right) / 2; /* < right */
         if (P [middle] > n)
            right = middle; /* becomes smaller */
         else
            left = middle + 1; /* becomes bigger, remains <= right */
      }
      return P [left];
   }
   else {
      printf ("***** Error: cm_nt_next_prime called with an argument\n"
         "that is too large for the precomputed list.\n");
      exit (1);
   }
}

/*****************************************************************************/

void cm_nt_factor (uint_cl_t d, uint_cl_t *factors, unsigned int *exponents)
   /* Factor d by trial division. The prime factors are stored in factors,
      their multiplicities in exponents, which must provide sufficiently
      much space. The list of prime factors is terminated by 0, so that
      17 entries suffice for the 64 bit type. */

{
   uint_cl_t p, p2;
   int i;

   i = 0;
   p = 2;
   p2 = 4;
   do {
      if (d % p == 0) {
         factors [i] = p;
         exponents [i] = 1;
         d /= p;
         while (d % p == 0) {
            exponents [i]++;
            d /= p;
         }
         i++;
      }
      /* We may wish to use cm_nt_next_prime, but its implementation
         is slow beyond the precomputed table. */
      if (p == 2) {
         p = 3;
         p2 = 9;
      }
      else {
         p2 += 4*(p+1);
         p += 2;
      }
   } while (p2 <= d);

   if (d != 1) {
     /* There is a prime factor left. */
     factors [i] = d;
     exponents [i] = 1;
     i++;
   }

   factors [i] = 0;
}

/*****************************************************************************/

uint_cl_t cm_nt_largest_factor (uint_cl_t n)
   /* Return the largest prime factor of n or 1 if n==1. */
{
   uint_cl_t factors [17];
   unsigned int exponents [17];
   int i;

   cm_nt_factor (n, factors, exponents);
   for (i = 0; factors [i] != 0; i++);

   if (i == 0)
      return 1;
   else
      return factors [i - 1];
}

/*****************************************************************************/

unsigned int cm_nt_mpz_tonelli_generator (mpz_ptr q, mpz_ptr z,
   mpz_srcptr p)
   /* For p an odd prime, compute and return e such that p-1 = 2^e * q with
      q odd. If e>1 (that is, p != 3 mod 4), also q and a generator z of
      the 2-Sylow subgroup of (Z/pZ)^* are returned. Otherwise q and z
      are not modified. */
{
   unsigned int e = mpz_scan1 (p, 1);

   if (e > 1) {
      mpz_tdiv_q_2exp (q, p, e);
      for (mpz_set_ui (z, 2ul); mpz_legendre (z, p) != -1;
         mpz_add_ui (z, z, 1ul));
      cm_mpz_powm (z, z, q, p);
   }

   return e;
}

/*****************************************************************************/

static void cm_nt_mpz_tonelli_with_generator (mpz_ptr root, mpz_srcptr a,
   mpz_srcptr p, unsigned int e, mpz_srcptr q, mpz_srcptr z)
   /* Compute a square root of a modulo p by the Tonelli-Shanks algorithm,
      see Cohen93, Algorithm 1.5. */
{
   mpz_t a_local, y, x, b, tmp;
   unsigned long int r, m;

   mpz_init (a_local);
   mpz_tdiv_r (a_local, a, p);
   if (mpz_cmp_ui (a_local, 0ul) == 0) {
      mpz_set_ui (root, 0ul);
      mpz_clear (a_local);
      return;
   }

   mpz_init (y);
   mpz_init (x);
   mpz_init (b);
   mpz_init (tmp);

   if (e == 1) /* p=3 (mod 4) */ {
      mpz_add_ui (tmp, p, 1ul);
      mpz_tdiv_q_2exp (tmp, tmp, 2ul);
      cm_mpz_powm (x, a_local, tmp, p);
   }
   else {
      /* initialisation */
      mpz_set (y, z);
      r = e;
      mpz_sub_ui (tmp, q, 1ul);
      mpz_tdiv_q_2exp (tmp, tmp, 1ul);
      cm_mpz_powm (x, a_local, tmp, p);
      mpz_powm_ui (b, x, 2ul, p);
      mpz_mul (b, b, a_local);
      mpz_mod (b, b, p);
      mpz_mul (x, x, a_local);
      mpz_mod (x, x, p);
      while (mpz_cmp_ui (b, 1ul) != 0) {
         /* find exponent */
         m = 1;
         mpz_powm_ui (tmp, b, 2ul, p);
         while (mpz_cmp_ui (tmp, 1ul) != 0) {
            m++;
            mpz_powm_ui (tmp, tmp, 2ul, p);
         }
         if (m == r) {
            printf ("*** mpz_tonelli called with a = ");
            mpz_out_str (stdout, 10, a);
            printf (" and p = ");
            mpz_out_str (stdout, 10, p);
            printf (",\nbut a is not a square modulo p!\n");
            exit (1);
         }
         r = 1ul << (r - m - 1);
         mpz_powm_ui (tmp, y, r, p);
         mpz_powm_ui (y, tmp, 2ul, p);
         r = m;
         mpz_mul (x, x, tmp);
         mpz_mod (x, x, p);
         mpz_mul (b, b, y);
         mpz_mod (b, b, p);
      }
   }

   mpz_set (root, x);

   mpz_clear (a_local);
   mpz_clear (y);
   mpz_clear (x);
   mpz_clear (b);
   mpz_clear (tmp);
}

/*****************************************************************************/

void cm_nt_mpz_tonelli (mpz_ptr root, mpz_srcptr a, mpz_srcptr p)
{
   unsigned int e;
   mpz_t q, z;

   mpz_init (q);
   mpz_init (z);

   e = cm_nt_mpz_tonelli_generator (q, z, p);
   cm_nt_mpz_tonelli_with_generator (root, a, p, e, q, z);

   mpz_clear (q);
   mpz_clear (z);
}

/*****************************************************************************/

int cm_nt_good_root_of_unity (mpz_ptr zeta, mpz_srcptr p, const int deg)
   /* Compute in zeta a root of unity in F_p with p odd that is suitable
      for finding a root of a totally split polynomial of degree deg > 1;
      its order n is returned. A good choice seems to be n close to deg;
      we decrement it until it divides p-1.
      This replaces cm_pari_good_root_of_unity: The exponentiation goes
      through cm_mpz_powm and thus gwnum for large p, whereas PARI's
      integer arithmetic made this preparatory step take about ten
      minutes per attempt at 160000 bits. The order check uses only
      exponentiations with small exponents. */
{
   mpz_t pm1, e, base, tmp;
   uint_cl_t factors [17];
   unsigned int exponents [17];
   int n, i;
   bool primitive;

   mpz_init (pm1);
   mpz_sub_ui (pm1, p, 1ul);
   for (n = deg; mpz_fdiv_ui (pm1, (unsigned long int) n) != 0; n--);
      /* ends at the latest with n = 2 since p is odd */

   if (n == 2)
      /* The only primitive square root of unity is -1. */
      mpz_set (zeta, pm1);
   else {
      mpz_init (e);
      mpz_init (base);
      mpz_init (tmp);
      cm_nt_factor ((uint_cl_t) n, factors, exponents);
      mpz_divexact_ui (e, pm1, (unsigned long int) n);
      /* zeta = base^((p-1)/n) has order dividing n; it is primitive if
         and only if zeta^(n/q) != 1 for all primes q dividing n. */
      for (mpz_set_ui (base, 2ul); ; mpz_add_ui (base, base, 1ul)) {
         cm_mpz_powm (zeta, base, e, p);
         primitive = (mpz_cmp_ui (zeta, 1ul) != 0);
         for (i = 0; primitive && factors [i] != 0; i++) {
            mpz_powm_ui (tmp, zeta, (unsigned long int) (n / factors [i]),
               p);
            if (mpz_cmp_ui (tmp, 1ul) == 0)
               primitive = false;
         }
         if (primitive)
            break;
      }
      mpz_clear (e);
      mpz_clear (base);
      mpz_clear (tmp);
   }

   mpz_clear (pm1);

   return n;
}

/*****************************************************************************/

bool cm_nt_mpz_cuberoot (mpz_ptr root, mpz_srcptr a, mpz_srcptr p)
   /* For a prime p > 3 and an integer a, compute a cube root of a modulo p
      and return true if one exists; otherwise return false and leave root
      unchanged. The root is reduced modulo p; when a is a non-zero cube
      and p = 1 mod 3, one of the three roots is returned.

      For p = 2 mod 3 cubing is a bijection and the root is a^((2p-1)/3).
      For p = 1 mod 3 we use the Adleman-Manders-Miller algorithm, the
      analogue of Tonelli-Shanks for cube roots: with p-1 = 3^s t and
      3 not dividing t, choose k in {1, 2} such that 3 divides tk+1 and
      set x = a^((tk+1)/3). Then x^3 = a h with h = (a^t)^k an element of
      the 3-Sylow subgroup S of (Z/pZ)^*, which is cyclic of order 3^s.
      Writing h = g^L for a generator g of S, a is a cube if and only if
      3 divides L, and then x g^(-L/3) is a cube root. The discrete
      logarithm L is obtained digit by digit in base 3 (Pohlig-Hellman),
      which only requires exponentiations with small exponents.

      The large modular exponentiations go through cm_mpz_powm, so that
      they profit from gwnum for large p. */
{
   mpz_t a_local, t, e, x, at, h, g, ginv, ginvpow, omega, omega2, tmp;
   unsigned long int s, j, d, L, pow3;
   unsigned int k;
   bool res;

   mpz_init (a_local);
   mpz_mod (a_local, a, p);

   if (mpz_cmp_ui (a_local, 0ul) == 0) {
      mpz_set_ui (root, 0ul);
      mpz_clear (a_local);
      return true;
   }

   mpz_init (t);
   mpz_init (e);
   mpz_init (x);

   if (mpz_fdiv_ui (p, 3) == 2) {
      /* Cubing is a bijection; the inverse is the (2p-1)/3-rd power. */
      mpz_mul_2exp (e, p, 1);
      mpz_sub_ui (e, e, 1ul);
      mpz_divexact_ui (e, e, 3ul);
      cm_mpz_powm (root, a_local, e, p);
      res = true;
      mpz_clear (a_local);
      mpz_clear (t);
      mpz_clear (e);
      mpz_clear (x);
      return res;
   }

   mpz_init (at);
   mpz_init (h);
   mpz_init (g);
   mpz_init (ginv);
   mpz_init (ginvpow);
   mpz_init (omega);
   mpz_init (omega2);
   mpz_init (tmp);

   /* Write p-1 = 3^s t. */
   mpz_sub_ui (t, p, 1ul);
   for (s = 0; mpz_divisible_ui_p (t, 3ul); s++)
      mpz_divexact_ui (t, t, 3ul);

   /* Choose k with tk = -1 mod 3 and compute x = a^((tk+1)/3)
      and h = (a^t)^k. */
   k = (mpz_fdiv_ui (t, 3) == 1 ? 2 : 1);
   mpz_mul_ui (e, t, k);
   mpz_add_ui (e, e, 1ul);
   mpz_divexact_ui (e, e, 3ul);
   cm_mpz_powm (x, a_local, e, p);
   cm_mpz_powm (at, a_local, t, p);
   if (k == 1)
      mpz_set (h, at);
   else {
      mpz_mul (h, at, at);
      mpz_mod (h, h, p);
   }

   /* Find a generator g of the 3-Sylow subgroup as c^t for a non-cube c,
      recognised by omega = g^(3^(s-1)) being a non-trivial cube root of
      unity. */
   mpz_ui_pow_ui (e, 3ul, s - 1);
   for (mpz_set_ui (tmp, 2ul); ; mpz_add_ui (tmp, tmp, 1ul)) {
      cm_mpz_powm (g, tmp, t, p);
      mpz_powm (omega, g, e, p);
      if (mpz_cmp_ui (omega, 1ul) != 0)
         break;
   }
   mpz_mul (omega2, omega, omega);
   mpz_mod (omega2, omega2, p);
   mpz_invert (ginv, g, p);

   /* Compute the discrete logarithm L of h with respect to g, from the
      least significant base 3 digit upwards. After treating digit j,
      h is replaced by h g^(-d_j 3^j), so that the remaining logarithm is
      divisible by 3^(j+1), and raising to the power 3^(s-1-j-1) in the
      next round yields a cube root of unity. */
   res = true;
   L = 0;
   pow3 = 1; /* 3^j */
   mpz_set (ginvpow, ginv); /* g^(-3^j) */
   for (j = 0; j < s && res; j++) {
      mpz_ui_pow_ui (e, 3ul, s - 1 - j);
      mpz_powm (tmp, h, e, p);
      if (mpz_cmp_ui (tmp, 1ul) == 0)
         d = 0;
      else if (mpz_cmp (tmp, omega) == 0)
         d = 1;
      else if (mpz_cmp (tmp, omega2) == 0)
         d = 2;
      else {
         /* Cannot happen for a prime p; treat it as a failure rather
            than returning a wrong result. */
         res = false;
         break;
      }
      if (j == 0 && d != 0)
         /* L is not divisible by 3, so a is not a cube. */
         res = false;
      else if (d != 0) {
         L += d * pow3;
         mpz_powm_ui (tmp, ginvpow, d, p);
         mpz_mul (h, h, tmp);
         mpz_mod (h, h, p);
      }
      if (j + 1 < s) {
         pow3 *= 3;
         mpz_powm_ui (ginvpow, ginvpow, 3ul, p);
      }
   }

   if (res) {
      /* root = x g^(-L/3); L/3 < 3^(s-1) fits into an unsigned long
         since 3^s divides p-1 and s is small. */
      mpz_powm_ui (tmp, ginv, L / 3, p);
      mpz_mul (tmp, tmp, x);
      mpz_mod (tmp, tmp, p);
      /* Verify the result; this is cheap and protects against any
         slip in the reasoning above. */
      mpz_powm_ui (e, tmp, 3ul, p);
      if (mpz_cmp (e, a_local) == 0)
         mpz_set (root, tmp);
      else
         res = false;
   }

   mpz_clear (a_local);
   mpz_clear (t);
   mpz_clear (e);
   mpz_clear (x);
   mpz_clear (at);
   mpz_clear (h);
   mpz_clear (g);
   mpz_clear (ginv);
   mpz_clear (ginvpow);
   mpz_clear (omega);
   mpz_clear (omega2);
   mpz_clear (tmp);

   return res;
}

/*****************************************************************************/

void cm_nt_mpz_tonelli_si_with_generator (mpz_ptr root,
   const long int a, mpz_srcptr p, unsigned int e, mpz_srcptr q,
   mpz_srcptr z)
{
   mpz_t tmp_a;

   mpz_init_set_si (tmp_a, a);
   cm_nt_mpz_tonelli_with_generator (root, tmp_a, p, e, q, z);
   mpz_clear (tmp_a);
}

/*****************************************************************************/

void cm_nt_mpz_tonelli_si (mpz_ptr root, const long int a, mpz_srcptr p)
   /* computes a square root of a modulo p */

{
   mpz_t tmp_a;

   mpz_init_set_si (tmp_a, a);
   cm_nt_mpz_tonelli (root, tmp_a, p);
   mpz_clear (tmp_a);
}

/*****************************************************************************/

#ifndef HAVE_FLINT3
static void tree_gcd (mpz_t *gcd, mpz_srcptr n, mpz_t *m, int no_m)
   /* This is the workhorse behind the cm_nt_mpz_tree_gcd function; it
      assumes that the total size of the no_m entries of m is less than
      that of n and directly computes a tree. */
{
   mpz_t **tree;
   int *width;
   int levels;
   int i, j;

   /* Compute the height of the subproduct tree of the m in levels. */
   for (i = no_m, levels = 1; i > 1; i = (i+1) / 2, levels++);

   /* Compute bottom-up a subproduct tree with m on the leaves. */
   tree = (mpz_t **) malloc (levels * sizeof (mpz_t *));
   width = (int *) malloc (levels * sizeof (int));
   width [0] = no_m;
   tree [0] = (mpz_t *) malloc (no_m * sizeof (mpz_t));
   for (j = 0; j < no_m; j++)
      mpz_init_set (tree [0][j], m [j]);
   for (i = 1; i < levels; i++) {
      width [i] = (width [i-1] + 1) / 2;
      tree [i] = (mpz_t *) malloc (width [i] * sizeof (mpz_t));
      for (j = 0; j < width [i-1] / 2; j++) {
         mpz_init (tree [i][j]);
         mpz_mul (tree [i][j], tree [i-1][2*j], tree [i-1][2*j+1]);
      }
      if (width [i-1] % 2 != 0) {
         mpz_init (tree [i][j]);
         mpz_set (tree [i][j], tree [i-1][2*j]);
      }
   }

   /* Replace the tree tops by n modulo the entry. */
   for (j = 0; j < width [levels-1]; j++)
      mpz_mod (tree [levels-1][j], n, tree [levels-1][j]);

   /* Replace top-down the tree entries by n modulo the entry. */
   for (i = levels - 2; i >= 0; i--) {
      for (j = 0; j < (width [i] / 2) * 2; j++)
         mpz_mod (tree [i][j], tree [i+1][j/2], tree [i][j]);
      if (width [i] % 2 != 0)
         mpz_set (tree [i][j], tree [i+1][j/2]);
   }

   /* Compute the gcd of n mod m [j] and m [j]. */
   for (j = 0; j < no_m; j++)
      mpz_gcd (gcd [j], tree [0][j], m [j]);

   /* Clear the tree. */
   for (i = 0; i < levels; i++) {
      for (j = 0; j < width [i]; j++)
         mpz_clear (tree [i][j]);
      free (tree [i]);
   }
   free (tree);
   free (width);
}
#endif

/*****************************************************************************/

void cm_nt_mpz_tree_gcd (mpz_t *gcd, mpz_srcptr n, mpz_t *m, int no_m)
   /* Given a (large) positive integer n and an array of (smaller) no_m >= 1
      positive integers in m, compute the gcd of n with all the m and return
      them in gcd, which needs to provide sufficient space and initialised
      entries. */
{
   const unsigned long int size_n = mpz_sizeinbase (n, 2);
   unsigned long int size_m;
   int offset, no_batch;

   for (offset = 0; offset < no_m; offset += no_batch) {
      /* Treat the entries m [offset], ..., m [offset + no_batch - 1],
         where no_batch is chosen such that their product is at most
         size_n / 2; this keeps the subproduct tree of the m, which
         can require a considerable amount of memory, of a size such
         that reduction of n modulo the product at the root still
         requires some work. */
      for (size_m = mpz_sizeinbase (m [offset], 2), no_batch = 1;
           offset + no_batch < no_m
              && size_m + mpz_sizeinbase (m [offset + no_batch], 2)
                 < size_n / 2;
           size_m += mpz_sizeinbase (m [offset + no_batch], 2), no_batch++);
#ifdef HAVE_FLINT3
      cm_flint_tree_gcd (gcd + offset, n, m + offset, no_batch);
#else
      tree_gcd (gcd + offset, n, m + offset, no_batch);
#endif
   }
}

/*****************************************************************************/
/*****************************************************************************/

bool cm_nt_fget_z (mpz_t out, ftype in)
   /* Tries to round the real value in to an integer value out. The return
      value reflects the success of the operation. */

{
   ftype rounded, diff;
   bool ok;
   mp_exp_t expo;

   finit (rounded, fget_prec (in));
   finit (diff, fget_prec (in));

   fround (rounded, in);
   fsub (diff, in, rounded);
   if (fsgn (diff) == 0 || (- fget_exp (diff)) >= 10) {
      expo = fget_z_exp (out, rounded);
      if (expo > 0)
         ok = false;
      else if (expo < 0) {
         mpz_tdiv_q_2exp (out, out, (unsigned long int) (-expo));
         ok = true;
      }
      else
         ok = true;
   }
   else
      ok = false;

   if (!ok) {
      printf ("***** Error in rounding:\n");
      fout_str (stdout, 10, 0ul, in);
      printf ("\n");
      fout_str (stdout, 10, 0ul, rounded);
      printf ("\n");
   }

   fclear (rounded);
   fclear (diff);

   return ok;
}

/*****************************************************************************/

bool cm_nt_cget_zz (mpz_ptr out1, mpz_ptr out2, ctype in, ctype omega)
   /* Tries to round the complex value to an imaginary-quadratic integer
      out1+out2*omega, where omega is the second element of an integral
      basis (or more generally, a non-real complex number). The return
      value reflects the success of the operation. */
{
   ftype tmp;
   bool ok;

   finit (tmp, cget_prec (in));

   fdiv (tmp, cimagref (in), cimagref (omega));
   ok = cm_nt_fget_z (out2, tmp);

   if (ok) {
      fmul_z (tmp, crealref (omega), out2);
      fsub (tmp, crealref (in), tmp);
      ok = cm_nt_fget_z (out1, tmp);
   }

   fclear (tmp);

   return ok;
}

/*****************************************************************************/
/*****************************************************************************/
