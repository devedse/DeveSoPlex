// Generates test vectors for SoPlexSharp's BigFloat from MPFR (the arithmetic of C++ SoPlex's precision boosting).
// Every value is written exactly as "sign mantissa(hex) exponent precision" (value = (-1)^sign * M * 2^E).
// Usage: mpfrvectors <count per operation> <seed> > vectors.txt
// Build: g++ -O2 mpfrvectors.cpp -o mpfrvectors -lmpfr -lgmp
#include <mpfr.h>
#include <gmp.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <random>
#include <string>
#include <cmath>

static std::mt19937_64 rng;

static void put(const mpfr_t x)
{
   long prec = mpfr_get_prec(x);
   if(mpfr_zero_p(x)) { printf(" %c 0 0 %ld", mpfr_signbit(x) ? '1' : '0', prec); return; }
   if(mpfr_inf_p(x)) { printf(" %c inf 0 %ld", mpfr_signbit(x) ? '1' : '0', prec); return; }
   if(mpfr_nan_p(x)) { printf(" 0 nan 0 %ld", prec); return; }
   mpz_t m; mpz_init(m);
   mpfr_exp_t e = mpfr_get_z_2exp(m, x);
   int neg = mpz_sgn(m) < 0;
   mpz_abs(m, m);
   char* s = mpz_get_str(nullptr, 16, m);
   printf(" %d %s %ld %ld", neg, s, (long)e, prec);
   free(s);
   mpz_clear(m);
}

// random value with precision prec: random mantissa (sometimes structured), exponent in [emin, emax]
static void rnd(mpfr_t x, long prec, int emin, int emax)
{
   mpfr_set_prec(x, prec);
   mpz_t m; mpz_init(m);
   int kind = rng() % 10;
   if(kind == 0) mpz_set_ui(m, 1);                                       // power of two
   else if(kind == 1) { mpz_set_ui(m, 1); mpz_mul_2exp(m, m, prec); mpz_sub_ui(m, m, 1); } // all ones
   else if(kind == 2) { mpz_set_ui(m, rng() | 1); }                      // few bits (like converted doubles)
   else
   {
      mpz_set_ui(m, 0);
      for(long i = 0; i < prec; i += 64) { mpz_mul_2exp(m, m, 64); mpz_add_ui(m, m, rng()); }
   }
   mpfr_set_z(x, m, MPFR_RNDN); // m has at most prec+63 bits: round to prec bits
   mpz_clear(m);
   int e = emin + (int)(rng() % (unsigned)(emax - emin + 1));
   mpfr_set_exp(x, e);
   if(rng() & 1) mpfr_neg(x, x, MPFR_RNDN);
}

int main(int argc, char** argv)
{
   int count = argc > 1 ? atoi(argv[1]) : 1000;
   rng.seed(argc > 2 ? strtoull(argv[2], nullptr, 10) : 1);
   const long precs[] = {53, 64, 101, 128, 168, 191, 192, 256, 284, 333, 423};
   const int np = sizeof(precs) / sizeof(precs[0]);
   mpfr_t a, b, r;
   mpfr_inits2(64, a, b, r, (mpfr_ptr)0);
   const char* ops[] = {"add", "sub", "mul", "div", "sqrt"};
   for(int op = 0; op < 5; op++)
   {
      for(int i = 0; i < count; i++)
      {
         long pa = precs[rng() % np], pb = precs[rng() % np];
         if(rng() % 3 == 0) pb = pa;
         long pr = pa > pb ? pa : pb;
         if(rng() % 4 == 0) pr = precs[rng() % np]; // also results at other precisions
         int spread = (rng() % 4 == 0) ? 400 : (rng() % 2 ? 3 : 70);
         rnd(a, pa, -spread, spread);
         rnd(b, pb, -spread, spread);
         if(op <= 1 && rng() % 5 == 0)
         {
            // tie cases: b = +-half ulp of a (at precision pr), or b close to -a (cancellation)
            if(rng() & 1) { mpfr_set_prec(b, 2); mpfr_set_ui_2exp(b, 1, mpfr_get_exp(a) - pr - 1, MPFR_RNDN); if(rng() & 1) mpfr_neg(b, b, MPFR_RNDN); }
            else { mpfr_set_prec(b, pa); mpfr_neg(b, a, MPFR_RNDN); mpfr_nextabove(b); }
         }
         if(op == 4) mpfr_abs(a, a, MPFR_RNDN);
         mpfr_set_prec(r, pr);
         switch(op)
         {
         case 0: mpfr_add(r, a, b, MPFR_RNDN); break;
         case 1: mpfr_sub(r, a, b, MPFR_RNDN); break;
         case 2: mpfr_mul(r, a, b, MPFR_RNDN); break;
         case 3: mpfr_div(r, a, b, MPFR_RNDN); break;
         case 4: mpfr_sqrt(r, a, MPFR_RNDN); break;
         }
         printf("%s", ops[op]); put(a); put(b); put(r); printf("\n");
      }
   }

   // conversions: rational -> prec bits (mpfr_set_q), value -> double (mpfr_get_d)
   mpq_t q; mpq_init(q);
   for(int i = 0; i < count; i++)
   {
      long pr = precs[rng() % np];
      mpz_t n, d; mpz_inits(n, d, nullptr);
      int nb = 1 + rng() % 300, db = 1 + rng() % 300;
      mpz_set_ui(n, 0); for(int k = 0; k < nb; k += 32) { mpz_mul_2exp(n, n, 32); mpz_add_ui(n, n, rng() & 0xffffffffu); }
      mpz_set_ui(d, 0); for(int k = 0; k < db; k += 32) { mpz_mul_2exp(d, d, 32); mpz_add_ui(d, d, rng() & 0xffffffffu); }
      if(mpz_sgn(d) == 0) mpz_set_ui(d, 3);
      if(rng() & 1) mpz_neg(n, n);
      mpq_set_num(q, n); mpq_set_den(q, d); mpq_canonicalize(q);
      mpfr_set_prec(r, pr);
      mpfr_set_q(r, q, MPFR_RNDN);
      char* ns = mpz_get_str(nullptr, 16, mpq_numref(q)); char* ds = mpz_get_str(nullptr, 16, mpq_denref(q));
      printf("setq %s %s", ns, ds); put(r); printf("\n");
      free(ns); free(ds); mpz_clears(n, d, nullptr);
   }
   for(int i = 0; i < count; i++)
   {
      long pa = precs[rng() % np];
      int spread = rng() % 8 == 0 ? 1100 : 60;
      rnd(a, pa, -spread, spread);
      if(rng() % 6 == 0)
      {
         // halfway between two doubles
         mpfr_set_prec(a, pa); double base = std::ldexp(1.0 + (double)(rng() >> 12) / 4503599627370496.0, (int)(rng() % 200) - 100);
         mpfr_set_d(a, base, MPFR_RNDN); mpfr_set_prec(b, pa); mpfr_set_ui_2exp(b, 1, mpfr_get_exp(a) - 54, MPFR_RNDN);
         mpfr_add(a, a, b, MPFR_RNDN);
      }
      double d = mpfr_get_d(a, MPFR_RNDN);
      printf("getd"); put(a); printf(" %a\n", d);
   }

   // ties with a sticky part (appended, so the vectors above do not change): b = +-(half ulp of a at precision pr)
   // +- a tiny part k bits below it, operands and result at the same precision; for large k the tiny part lies below
   // the guard bits of a - b and decides the rounding of exact-looking ties
   for(int op = 0; op < 2; op++)
   {
      for(int i = 0; i < count; i++)
      {
         long pa = precs[rng() % np];
         long pr = pa;
         int spread = rng() % 2 ? 3 : 70;
         rnd(a, pa, -spread, spread);
         long k = 2 + (long)(rng() % (unsigned long)(pa - 3)); // b = 2^E +- 2^(E-k) is exact at precision pa
         mpfr_t t; mpfr_init2(t, 2);
         mpfr_set_prec(b, pa);
         mpfr_set_ui_2exp(b, 1, mpfr_get_exp(a) - pr - 1, MPFR_RNDN);
         mpfr_set_ui_2exp(t, 1, mpfr_get_exp(a) - pr - 1 - k, MPFR_RNDN);
         if(rng() & 1) mpfr_sub(b, b, t, MPFR_RNDN); else mpfr_add(b, b, t, MPFR_RNDN);
         mpfr_clear(t);
         if(rng() & 1) mpfr_neg(b, b, MPFR_RNDN);
         mpfr_set_prec(r, pr);
         if(op == 0) mpfr_add(r, a, b, MPFR_RNDN); else mpfr_sub(r, a, b, MPFR_RNDN);
         printf("%s", ops[op]); put(a); put(b); put(r); printf("\n");
      }
   }

   // partial cancellation (appended as well): b = -a +- 2^(E-k) at the precision of a, so that a + b (or a - (-b))
   // loses about k leading bits; covers every amount of cancellation up to the full precision
   for(int op = 0; op < 2; op++)
   {
      for(int i = 0; i < count; i++)
      {
         long pa = precs[rng() % np];
         long pr = rng() % 4 == 0 ? precs[rng() % np] : pa;
         int spread = rng() % 2 ? 3 : 70;
         rnd(a, pa, -spread, spread);
         long k = 1 + (long)(rng() % (unsigned long)pa);
         mpfr_t t; mpfr_init2(t, 2);
         mpfr_set_ui_2exp(t, 1, mpfr_get_exp(a) - k, MPFR_RNDN);
         if(rng() & 1) mpfr_neg(t, t, MPFR_RNDN);
         mpfr_set_prec(b, pa);
         mpfr_sub(b, t, a, MPFR_RNDN); // b = -a + t (rounded to pa bits if the exponent changes)
         if(op == 1) mpfr_neg(b, b, MPFR_RNDN);
         mpfr_set_prec(r, pr);
         if(op == 0) mpfr_add(r, a, b, MPFR_RNDN); else mpfr_sub(r, a, b, MPFR_RNDN);
         printf("%s", ops[op]); put(a); put(b); put(r); printf("\n");
      }
   }

   mpq_clear(q);
   mpfr_clears(a, b, r, (mpfr_ptr)0);
   return 0;
}
