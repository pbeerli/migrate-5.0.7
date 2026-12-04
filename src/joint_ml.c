/*------------------------------------------------------------------------
  Mittag-Leffler alpha in the joint multi-locus combination (2026-11-01).

  Waiting-time functions. A population's clock with rate lambda and index
  alpha, with u = lambda^(1/alpha) t, survives with S(u) = E_alpha(-u^alpha)
  and has the density f(u) = u^(alpha-1) E_{alpha,alpha}(-u^alpha) in u.
  Both are Laplace transforms of the spectral density of the Mittag-Leffler
  distribution; with r = e^s
    S(u) = int exp(-u e^s) g(s) ds,   f(u) = int exp(s - u e^s) g(s) ds,
    g(s) = sin(alpha pi) / (pi (4 sinh^2(alpha s / 2) + 4 cos^2(alpha pi / 2))).
  The table holds log S and log f on a grid of log u for rows in
  b = log(1 - alpha) (the alpha -> 1 limit is not uniform in u: a tail of
  weight about (1 - alpha) u^-alpha takes over from exp(-u); in b it is
  smooth), with cubic splines in log u and four-point Lagrange
  interpolation in b. Above JML_AONE alpha is 1 (exponential).
  Table entries come from the power series (small u) or the asymptotic
  series (large u) where those are exact, otherwise from the integral.

  Spells and the normalizer: docs/joint_mlalpha_design.md, sections 6-7.
  A population's spells depend on its free immigration rates M_j only
  through M_tot (in lambda) and log M_j at a migration to j; with uniform
  priors U(0, mmax) the integral over the M_j reduces to M_tot with the
  factor D(M_tot) = int_simplex prod w_j^m_j 1{w_j <= mmax/M_tot} dw (closed
  form for one and two routes). The inner integral over (Theta, M_tot) at
  fixed alpha is an adaptive Gauss-Hermite rule around the mode in logit
  coordinates; the caller integrates alpha with Gauss-Legendre nodes.
------------------------------------------------------------------------*/
#include "migration.h"
#include "tools.h"
#include "sighandler.h"
#include "joint_ml.h"
#include "mlf_hastings.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define JML_LU0 (-25.0)
#define JML_LUH 0.02
#define JML_NLU 2501
#define JML_BH 0.05
#define JML_AONE (1.0 - 1e-6)
#define JML_GH 9          /* Gauss-Hermite nodes per dimension */

static struct
{
  long nb;
  double b0;              /* b of row 0; rows increase in b */
  double *S, *S2, *F, *F2;
  double amin, amax;
} T;

/* ------------------------------------------------------- quadrature */

typedef struct
{
  double u, e;            /* u, 1 - alpha */
  double a, sa, ca;       /* alpha, sin(alpha pi), cos(alpha pi / 2) */
  int dens;               /* 0: S, 1: f */
} jml_fx;

static double
jml_g (const jml_fx *p, double s)
{
  const double sh = sinh (0.5 * p->a * s);
  return p->sa / (PI * (4.0 * sh * sh + 4.0 * p->ca * p->ca));
}

static double
jml_integrand (const jml_fx *p, double s)
{
  const double es = exp (s);
  const double x = p->u * es;
  if (x > 745.0)
    return 0.0;
  return (p->dens ? es : 1.0) * exp (-x) * jml_g (p, s);
}

static const double gk_x[8] = {0.991455371120812639, 0.949107912342758525, 0.864864423359769073,
                               0.741531185599394440, 0.586087235467691130, 0.405845151377397167,
                               0.207784955007898468, 0.0};
static const double gk_wk[8] = {0.022935322010529225, 0.063092092629978553, 0.104790010322250184,
                                0.140653259715525919, 0.169004726639267903, 0.190350578064785410,
                                0.204432940075298892, 0.209482141084727828};
static const double gk_wg[4] = {0.129484966168869693, 0.279705391489276668, 0.381830050505118945,
                                0.417959183673469388};

static double
jml_gk15 (const jml_fx *p, double a, double b, double *err)
{
  const double c = 0.5 * (a + b), h = 0.5 * (b - a);
  double fc = jml_integrand (p, c);
  double rk = fc * gk_wk[7], rg = fc * gk_wg[3];
  long j;
  for (j = 0; j < 7; j++)
    {
      const double d = h * gk_x[j];
      const double f = jml_integrand (p, c - d) + jml_integrand (p, c + d);
      rk += gk_wk[j] * f;
      if (j % 2 == 1)
        rg += gk_wg[j / 2] * f;
    }
  *err = fabs ((rk - rg) * h);
  return rk * h;
}

static double
jml_adapt (const jml_fx *p, double a, double b, double tol, long depth)
{
  double err;
  const double v = jml_gk15 (p, a, b, &err);
  if (err <= tol || depth >= 40)
    return v;
  const double m = 0.5 * (a + b);
  return jml_adapt (p, a, m, 0.5 * tol, depth + 1) + jml_adapt (p, m, b, 0.5 * tol, depth + 1);
}

static int
jml_cmp (const void *x, const void *y)
{
  const double a = *(const double *) x, b = *(const double *) y;
  return a < b ? -1 : (a > b ? 1 : 0);
}

/* log S (dens 0) or log f (dens 1) at log u for 1 - alpha = e */
static double
jml_direct (double lu, double e, int dens)
{
  jml_fx p;
  double pts[12], lo, hi, w, v = 0.0, est = 0.0, err;
  long n = 0, i;
  const double kk[8] = {-30.0, -10.0, -3.0, -1.0, 1.0, 3.0, 10.0, 30.0};
  p.u = exp (lu);
  p.e = e;
  p.a = 1.0 - e;
  p.sa = sin (PI * e);
  p.ca = sin (0.5 * PI * e);
  p.dens = dens;
  lo = -45.0 / p.a;
  hi = -lu + log (60.0);
  if (hi < 5.0)
    hi = 5.0;
  w = PI * e / p.a;   /* width of the peak of g at s = 0 */
  pts[n++] = lo;
  if (0.0 > lo && 0.0 < hi)
    pts[n++] = 0.0;
  if (-lu > lo && -lu < hi)
    pts[n++] = -lu;
  for (i = 0; i < 8; i++)
    if (kk[i] * w > lo && kk[i] * w < hi)
      pts[n++] = kk[i] * w;
  pts[n++] = hi;
  qsort (pts, (size_t) n, sizeof (double), jml_cmp);
  for (i = 0; i + 1 < n; i++)
    est += jml_gk15 (&p, pts[i], pts[i + 1], &err);
  for (i = 0; i + 1 < n; i++)
    if (pts[i + 1] > pts[i])
      v += jml_adapt (&p, pts[i], pts[i + 1], 1e-12 * fabs (est) / (double) (n - 1), 0);
  return log (v);
}

/* 1 / Gamma(n + d) for an integer n and a small d >= 0 (or n + d > 0);
   n and d apart so that sin(pi x) keeps the digits of d near a pole */
static double
jml_rgamma (double n, double d)
{
  const double x = n + d;
  if (x > 0.0)
    return exp (-lgamma (x));
  if (d == 0.0)
    return 0.0;
  return (fmod (-n, 2.0) == 0.0 ? 1.0 : -1.0) * sin (PI * d) * exp (lgamma (1.0 - x)) / PI;
}

/* log S (dens 0) or log f (dens 1) by series where they are exact to
   ~1e-15; returns 0 and leaves *out alone where the integral is needed.
   Small z = u^alpha: E_{a,b}(-z) = sum_k (-z)^k / Gamma(a k + b), b = 1 (S)
   or b = a (f, times u^(a-1)). Large u: the asymptotic series
   E_{a,b}(-z) ~ sum_k>=1 (-1)^(k+1) z^-k / Gamma(b - a k), used only when its
   smallest term and the exp(-u) part it misses are below 1e-16 of the sum. */
static int
jml_series (double lu, double e, int dens, double *out)
{
  const double a = 1.0 - e, b = dens ? a : 1.0;
  const double lz = a * lu, z = exp (lz);
  long k;
  if (z <= 0.5)
    {
      double sum = 0.0, t;   /* sum of the terms k >= 1, relative to the first */
      const double l0 = -lgamma (b);
      for (k = 1; k < 2000; k++)
        {
          t = exp ((double) k * lz - lgamma (a * (double) k + b) - l0);
          sum += (k & 1) ? -t : t;
          if (t < 1e-18)
            break;
        }
      if (k >= 2000)
        return 0;
      *out = l0 + log1p (sum) + (dens ? (a - 1.0) * lu : 0.0);
      return 1;
    }
  if (lu > 2.0)
    {
      double sum = 0.0, t, prev = HUGE_VAL;
      const double u = exp (lu);
      for (k = 1; k < 400; k++)
        {
          /* b - a k = (1 - k) + d, d = e k (S) or e (k - 1) (f, b = a) */
          const double r = jml_rgamma (1.0 - (double) k, e * (double) (dens ? k - 1 : k));
          t = exp (-(double) k * lz) * r;
          if (fabs (t) > prev && fabs (t) > 0.0)
            return 0;   /* terms grow before they are small enough */
          sum += (k & 1) ? t : -t;
          if (r != 0.0)
            prev = fabs (t);
          if (fabs (t) < 1e-17 * fabs (sum) && k > 2)
            break;
        }
      if (k >= 400 || sum <= 0.0 || 10.0 * exp (-u) > 1e-16 * sum)
        return 0;
      *out = log (sum) + (dens ? (a - 1.0) * lu : 0.0);
      return 1;
    }
  return 0;
}

/* natural cubic spline second derivatives of y on the uniform log u grid */
static void
jml_spline (const double *y, double *y2)
{
  double *u = (double *) mycalloc (JML_NLU, sizeof (double));
  long i;
  y2[0] = u[0] = 0.0;
  for (i = 1; i < JML_NLU - 1; i++)
    {
      const double p = 0.5 * y2[i - 1] + 2.0;
      y2[i] = -0.5 / p;
      u[i] = (y[i + 1] - 2.0 * y[i] + y[i - 1]) / JML_LUH;
      u[i] = (3.0 * u[i] / JML_LUH - 0.5 * u[i - 1]) / p;
    }
  y2[JML_NLU - 1] = 0.0;
  for (i = JML_NLU - 2; i >= 0; i--)
    y2[i] = y2[i] * y2[i + 1] + u[i];
  myfree (u);
}

/// builds the table for alpha in [amin, amax] (once per run)
void
jml_table_init (double amin, double amax)
{
  long r, j;
  double bhi, blo;
  if (amax > JML_AONE)   /* clamp first: the check below compares clamped values */
    amax = JML_AONE;
  if (amin < 0.05)
    amin = 0.05;
  if (T.S != NULL && amin >= T.amin && amax <= T.amax)
    return;
  myfree (T.S);
  myfree (T.S2);
  myfree (T.F);
  myfree (T.F2);
  blo = log (1.0 - amax) - 2.0 * JML_BH;   /* stencil margins */
  bhi = log (1.0 - amin) + 2.0 * JML_BH;
  if (bhi > log (0.97))
    bhi = log (0.97);
  T.nb = (long) ceil ((bhi - blo) / JML_BH) + 1;
  T.b0 = blo;
  T.S = (double *) mycalloc ((size_t) (T.nb * JML_NLU), sizeof (double));
  T.S2 = (double *) mycalloc ((size_t) (T.nb * JML_NLU), sizeof (double));
  T.F = (double *) mycalloc ((size_t) (T.nb * JML_NLU), sizeof (double));
  T.F2 = (double *) mycalloc ((size_t) (T.nb * JML_NLU), sizeof (double));
  for (r = 0; r < T.nb; r++)
    {
      const double e = exp (T.b0 + JML_BH * (double) r);
      for (j = 0; j < JML_NLU; j++)
        {
          const double lu = JML_LU0 + JML_LUH * (double) j;
          /* series where they are exact, the integral in between
             (7.0.149: 1 in 10 points integrated, 9x faster) */
          if (!jml_series (lu, e, 0, &T.S[r * JML_NLU + j]))
            T.S[r * JML_NLU + j] = jml_direct (lu, e, 0);
          if (!jml_series (lu, e, 1, &T.F[r * JML_NLU + j]))
            T.F[r * JML_NLU + j] = jml_direct (lu, e, 1);
        }
      jml_spline (T.S + r * JML_NLU, T.S2 + r * JML_NLU);
      jml_spline (T.F + r * JML_NLU, T.F2 + r * JML_NLU);
    }
  T.amin = amin;
  T.amax = amax;
}

/// the table at one alpha: Lagrange combination of four rows
void
jml_alpha_set (jml_alpha *A, double alpha)
{
  long r0, j, q;
  double w[4];
  A->alpha = alpha;
  A->one = alpha >= JML_AONE;
  A->lga = lgamma (alpha);
  A->lg1a = lgamma (1.0 + alpha);
  if (A->one)
    return;
  if (A->S == NULL)
    {
      A->S = (double *) mycalloc (JML_NLU, sizeof (double));
      A->S2 = (double *) mycalloc (JML_NLU, sizeof (double));
      A->F = (double *) mycalloc (JML_NLU, sizeof (double));
      A->F2 = (double *) mycalloc (JML_NLU, sizeof (double));
    }
  const double x = (log (1.0 - alpha) - T.b0) / JML_BH;
  r0 = (long) floor (x) - 1;
  if (r0 < 0)
    r0 = 0;
  if (r0 > T.nb - 4)
    r0 = T.nb - 4;
  for (q = 0; q < 4; q++)
    {
      double v = 1.0;
      long m;
      for (m = 0; m < 4; m++)
        if (m != q)
          v *= (x - (double) (r0 + m)) / (double) (q - m);
      w[q] = v;
    }
  for (j = 0; j < JML_NLU; j++)
    {
      A->S[j] = A->S2[j] = A->F[j] = A->F2[j] = 0.0;
      for (q = 0; q < 4; q++)
        {
          const long i = (r0 + q) * JML_NLU + j;
          A->S[j] += w[q] * T.S[i];
          A->S2[j] += w[q] * T.S2[i];
          A->F[j] += w[q] * T.F[i];
          A->F2[j] += w[q] * T.F2[i];
        }
    }
  /* the spline as a cubic in t per interval:
     y = y_j + t (y_j+1 - y_j) + h^2/6 [y2_j (-2t + 3t^2 - t^3) + y2_j+1 (t^3 - t)] */
  if (A->cS == NULL)
    {
      A->cS = (double *) mycalloc (4 * JML_NLU, sizeof (double));
      A->cF = (double *) mycalloc (4 * JML_NLU, sizeof (double));
    }
  {
    const double h6 = JML_LUH * JML_LUH / 6.0;
    for (j = 0; j < JML_NLU - 1; j++)
      {
        A->cS[4 * j] = A->S[j];
        A->cS[4 * j + 1] = A->S[j + 1] - A->S[j] - h6 * (2.0 * A->S2[j] + A->S2[j + 1]);
        A->cS[4 * j + 2] = 3.0 * h6 * A->S2[j];
        A->cS[4 * j + 3] = h6 * (A->S2[j + 1] - A->S2[j]);
        A->cF[4 * j] = A->F[j];
        A->cF[4 * j + 1] = A->F[j + 1] - A->F[j] - h6 * (2.0 * A->F2[j] + A->F2[j + 1]);
        A->cF[4 * j + 2] = 3.0 * h6 * A->F2[j];
        A->cF[4 * j + 3] = h6 * (A->F2[j + 1] - A->F2[j]);
      }
  }
}

void
jml_alpha_free (jml_alpha *A)
{
  myfree (A->S);
  myfree (A->S2);
  myfree (A->F);
  myfree (A->F2);
  myfree (A->cS);
  myfree (A->cF);
  memset (A, 0, sizeof (*A));
}

/* the evaluation's hot helpers: inlined into the spell loops whatever the
   compiler's (link-time) inlining decides (6.1.122: a 25% slowdown of the
   normalizer came and went with unrelated code in jml_pop_logp()) */
#if defined(__GNUC__) || defined(__clang__)
#define JML_HOT static inline __attribute__ ((always_inline))
#else
#define JML_HOT static inline
#endif

JML_HOT double
jml_spl (const double *c, double lu)
{
  const double x = (lu - JML_LU0) * (1.0 / JML_LUH);
  long j = (long) x;
  if (j > JML_NLU - 2)
    j = JML_NLU - 2;
  const double t = x - (double) j;
  c += 4 * j;
  return ((c[3] * t + c[2]) * t + c[1]) * t + c[0];
}

static const double jml_luhi = JML_LU0 + JML_LUH * (JML_NLU - 1);

/* test only: MIGRATE_JML_EXACT=1 evaluates S and f by direct integration
   instead of the table (slow; for density checks, MIGRATE_JC_MLCHECK) */
static int
jml_exact (void)
{
  static int on = -1;
  if (on < 0)
    on = getenv ("MIGRATE_JML_EXACT") != NULL && atol (getenv ("MIGRATE_JML_EXACT")) == 1;
  return on;
}

JML_HOT double
jml_logS_i (const jml_alpha *A, double lu)
{
  const double a = A->alpha;
  if (A->one)
    return -exp (lu);
  if (lu < JML_LU0)   /* u -> 0: S = 1 - u^a / Gamma(1 + a) */
    return log1p (-exp (a * lu - A->lg1a));
  if (lu > jml_luhi)  /* u -> inf: S ~ u^-a / Gamma(1 - a) */
    return A->S[JML_NLU - 1] - a * (lu - jml_luhi);
  if (jml_exact ())
    return jml_direct (lu, 1.0 - a, 0);
  return jml_spl (A->cS, lu);
}

JML_HOT double
jml_logf_i (const jml_alpha *A, double lu)
{
  const double a = A->alpha;
  if (A->one)
    return -exp (lu);
  if (lu < JML_LU0)   /* f = u^(a-1) / Gamma(a) */
    return (a - 1.0) * lu - A->lga;
  if (lu > jml_luhi)  /* f ~ a u^(-a-1) / Gamma(1 - a) */
    return A->F[JML_NLU - 1] - (a + 1.0) * (lu - jml_luhi);
  if (jml_exact ())
    return jml_direct (lu, 1.0 - a, 1);
  return jml_spl (A->cF, lu);
}

inline double
jml_logS (const jml_alpha *A, double lu)
{
  return jml_logS_i (A, lu);
}

double
jml_logf (const jml_alpha *A, double lu)
{
  return jml_logf_i (A, lu);
}

/* ------------------------------------------------------- spells */

/* log(e^x + e^y) */
JML_HOT double
jml_lse (double x, double y)
{
  if (x == -HUGE_VAL)
    return y;
  if (y == -HUGE_VAL)
    return x;
  return x > y ? x + log1p (exp (y - x)) : y + log1p (exp (x - y));
}

/* log k and log(k(k-1)) for lineage counts (tabulated up to JML_KTAB) */
#define JML_KTAB 4096
static double jml_lkt[JML_KTAB], jml_lkkt[JML_KTAB];
static int jml_ktinit = 0;

static void
jml_ktab_init (void)
{
  long k;
  jml_lkt[0] = jml_lkkt[0] = jml_lkkt[1] = -HUGE_VAL;
  for (k = 1; k < JML_KTAB; k++)
    {
      jml_lkt[k] = log ((double) k);
      if (k > 1)
        jml_lkkt[k] = log ((double) k * (double) (k - 1));
    }
  jml_ktinit = 1;
}

static inline double
jml_logk (long k)
{
  if (!jml_ktinit)
    jml_ktab_init ();
  return k < JML_KTAB ? jml_lkt[k] : log ((double) k);
}

static inline double
jml_logkk (long k)
{
  if (!jml_ktinit)
    jml_ktab_init ();
  return k < JML_KTAB ? jml_lkkt[k] : log ((double) k * (double) (k - 1));
}

/// per-spell parts of the growth/gate clock at a fixed growth rate g and
/// gate dg (JML_PREW per spell): [0] log(k(k-1)) + g a0 + log(expm1(g dt)/g)
/// (-inf for k < 2), [1] log(k ov), ov the spell's part below the gate (dt
/// without one; -inf if none), [2] g (a0 + dt), [3] 1 for a migration above
/// the gate (density 0); u = cpair e^[0] + mrate e^[1] as mlh_logu_exp()
void
jml_grow_pre (const double *sp, long n, double g, double dg, double *pre)
{
  long i;
  for (i = 0; i < n; i++)
    {
      const long kind = JML_PKIND (sp[JML_SPW * i]);
      const double k = (double) JML_PK (sp[JML_SPW * i]);
      const double dt = exp (sp[JML_SPW * i + 1]), a0 = sp[JML_SPW * i + 2];
      double *pr = pre + JML_PREW * i;
      double ov = dt;
      pr[3] = 0.0;
      if (dg < HUGE_VAL)
        {
          ov = (a0 + dt < dg ? a0 + dt : dg) - a0;
          if (kind >= 2 && a0 + dt > dg * (1.0 + 1e-12))
            pr[3] = 1.0;
        }
      pr[0] = k > 1.0 ? mlh_logu_exp (k * (k - 1.0), 0.0, g, a0, dt) : -HUGE_VAL;
      pr[1] = (ov > 0.0 && k > 0.0) ? log (k * ov) : -HUGE_VAL;
      pr[2] = g * (a0 + dt);
    }
}

/* jml_pop_logp() with growth or a gate, the per-spell clock parts given
   (pre, jml_grow_pre()): log u = lse(log cpair + pre0, log mrate + pre1).
   Its own function: the loops are hot and compiled better apart */
static inline double
jml_pop_logp_pre (const double *sp, long n, const double *pre, const double *lrate, double cpair,
                  double mrate, const jml_alpha *A)
{
  double v = 0.0;
  long i;
  const double lcp = log (cpair), lmr = mrate > 0.0 ? log (mrate) : -HUGE_VAL;
  for (i = 0; i < n; i++)
    {
      const long kind = JML_PKIND (sp[JML_SPW * i]);
      const double *pr = pre + JML_PREW * i;
      if (pr[3] != 0.0)
        return -HUGE_VAL;
      const double lu = jml_lse (pr[0] + lcp, pr[1] + lmr);
      if (kind >= 2 && lrate[kind] == -HUGE_VAL)
        return -HUGE_VAL;
      if (lu == -HUGE_VAL)
        {
          if (kind > 0)
            return -HUGE_VAL;
          continue;
        }
      const double lr = kind > 0 ? lrate[kind] + (kind == 1 ? pr[2] : 0.0) : 0.0;
      if (A->one)
        v += lr - (lu > log (HUGE) ? HUGE : exp (lu));
      else if (kind == 0)
        v += jml_logS_i (A, lu);
      else
        v += jml_logf_i (A, lu) + lr;
    }
  return v;
}

/* jml_pop_logp() with growth or a gate (INVARIANT scale): u from the
   spell's start a0 and length; with a gate dg (6.1.120) the migration part
   of the clock runs only below dg (no restart there), and a migration above
   it has density 0. log u = lse(log(k(k-1) cpair) + g a0 + log(expm1(g dt)/g),
   log(k mrate ov)) as mlh_logu_exp(), with the logs of cpair, mrate, |g|
   once per call and of k, k(k-1) from a table (6.1.122) */
static __attribute__ ((noinline)) double
jml_pop_logp_grow (const double *sp, long n, const double *lrate, double cpair, double mrate,
                   const jml_alpha *A, double g, double dg)
{
  double v = 0.0;
  long i;
  const double lcp = log (cpair), lmr = mrate > 0.0 ? log (mrate) : -HUGE_VAL;
  const double lag = g != 0.0 ? log (fabs (g)) : 0.0;
  for (i = 0; i < n; i++)
    {
      const long kind = JML_PKIND (sp[JML_SPW * i]);
      const long kk = JML_PK (sp[JML_SPW * i]);
      const double k = (double) kk;
      const double ldt = sp[JML_SPW * i + 1], dt = exp (ldt), a0 = sp[JML_SPW * i + 2];
      double lov = ldt;
      if (dg < HUGE_VAL)
        {
          const double ov = (a0 + dt < dg ? a0 + dt : dg) - a0;
          lov = ov > 0.0 ? log (ov) : -HUGE_VAL;
          if (kind >= 2 && a0 + dt > dg * (1.0 + 1e-12))   /* the stored event may round above it */
            return -HUGE_VAL;
        }
      /* log u in log space: exp(g a0) overflows for g a0 > 709 */
      double lco = -HUGE_VAL;
      if (kk > 1)
        {
          const double x = g * dt;
          const double le = x == 0.0 ? ldt
            : (x > 0.0 ? ((x > 30.0) ? x + log1p (-exp (-x)) : log (expm1 (x))) : log (-expm1 (x))) - lag;
          lco = lcp + jml_logkk (kk) + g * a0 + le;
        }
      const double lu = jml_lse (lco, (kk > 0 && lov > -HUGE_VAL) ? lmr + jml_logk (kk) + lov : -HUGE_VAL);
      if (kind >= 2 && lrate[kind] == -HUGE_VAL)
        return -HUGE_VAL;
      if (lu == -HUGE_VAL)
        {
          if (kind > 0)
            return -HUGE_VAL;
          continue;
        }
      const double lr = kind > 0 ? lrate[kind] + (kind == 1 ? g * (a0 + dt) : 0.0) : 0.0;
      if (A->one)
        v += lr - (lu > log (HUGE) ? HUGE : exp (lu));
      else if (kind == 0)
        v += jml_logS_i (A, lu);
      else
        v += jml_logf_i (A, lu) + lr;
    }
  return v;
}

/// log density of one population's spells; M[j]: rate of a lineage of the
/// population moving to j (0 when there is no route). The spells carry log dt
/// (jml_spells_prepare()) and are sorted by k, so that log lambda is computed
/// once per k. scale, lc: the clock's time scale (mittag-leffler-scale, log c
/// the log sites of the locus for ML_SCALE_LOCUS), as mlh_rate().
double
jml_pop_logp (const double *sp, long n, long numpop, double mu, double inh,
              double theta, const double *M, const jml_alpha *A, int scale, double lc,
              double g, double dg, const double *pre)
{
  double mtot = 0.0, v = 0.0, lrate[3 + 2];
  long i, j, lastk = -1;
  double lam = 0.0, ll = 0.0, lls = 0.0;
  if (!(theta > 0.0))
    return -HUGE_VAL;
  for (j = 0; j < numpop; j++)
    {
      mtot += M[j];
      lrate[2 + j] = M[j] > 0.0 ? log (M[j] / mu) : -HUGE_VAL;
    }
  const double cpair = 1.0 / (mu * inh * theta);   /* k(k-1) cpair = coalescence rate */
  const double mrate = mtot / mu;
  const double a = A->alpha, ia = 1.0 / a;
  lrate[1] = log (2.0 * cpair);
  if (pre != NULL && (g != 0.0 || dg < HUGE_VAL))
    return jml_pop_logp_pre (sp, n, pre, lrate, cpair, mrate, A);
  if (g != 0.0 || dg < HUGE_VAL)
    return jml_pop_logp_grow (sp, n, lrate, cpair, mrate, A, g, dg);
  for (i = 0; i < n; i++)
    {
      const long kind = JML_PKIND (sp[JML_SPW * i]);
      const long kk = JML_PK (sp[JML_SPW * i]);
      const double ldt = sp[JML_SPW * i + 1];
      if (kk != lastk)
        {
          const double k = (double) kk;
          lam = k * (k - 1.0) * cpair + k * mrate;
          ll = lam > 0.0 ? log (lam) : -HUGE_VAL;
          /* log of the scaled clock rate */
          lls = scale == ML_SCALE_INVARIANT ? a * ll : (scale == ML_SCALE_LOCUS ? ll + (a - 1.0) * lc : ll);
          lastk = kk;
        }
      if (kind >= 2 && lrate[kind] == -HUGE_VAL)
        return -HUGE_VAL;
      if (!(lam > 0.0))
        {
          if (kind > 0)
            return -HUGE_VAL;
          continue;
        }
      if (A->one)
        v += (kind > 0 ? lrate[kind] : 0.0) - lam * exp (ldt);
      else
        {
          const double lu = lls * ia + ldt;
          if (kind == 0)
            v += jml_logS_i (A, lu);
          else
            v += jml_logf_i (A, lu) + lls * ia - ll + lrate[kind];
        }
    }
  return v;
}

/* sort key: population, then k */
static int
jml_spcmp (const void *x, const void *y)
{
  const double a = *(const double *) x, b = *(const double *) y;
  return a < b ? -1 : (a > b ? 1 : 0);
}

/// spells as the evaluation needs them: dt -> log dt, sorted by
/// (population, k) (the code orders them so)
void
jml_spells_prepare (double *sp, long n, long numpop)
{
  long i;
  for (i = 0; i < n; i++)   /* a tie (dt = 0) would make an event density infinite for alpha < 1 */
    sp[JML_SPW * i + 1] = log (sp[JML_SPW * i + 1] > 1e-300 ? sp[JML_SPW * i + 1] : 1e-300);
  /* code = ((k numpop + pop)(numpop + 2) + kind): sort by (pop, k) */
  double *key = (double *) mycalloc ((size_t) ((JML_SPW + 1) * (n > 0 ? n : 1)), sizeof (double));
  for (i = 0; i < n; i++)
    {
      const long code = (long) sp[JML_SPW * i];
      const long pop = JML_POP (code, numpop), k = JML_K (code, numpop);
      key[(JML_SPW + 1) * i] = (double) pop * 1e9 + (double) k;
      memcpy (key + (JML_SPW + 1) * i + 1, sp + JML_SPW * i, JML_SPW * sizeof (double));
    }
  qsort (key, (size_t) n, (JML_SPW + 1) * sizeof (double), jml_spcmp);
  for (i = 0; i < n; i++)
    {
      const long code = (long) key[(JML_SPW + 1) * i + 1];
      memcpy (sp + JML_SPW * i, key + (JML_SPW + 1) * i + 1, JML_SPW * sizeof (double));
      sp[JML_SPW * i] = (double) (JML_K (code, numpop) * 8 + JML_KIND (code, numpop));
    }
  myfree (key);
}

/* ------------------------------------------------------- normalizer */

/* regularized incomplete beta I_x(a, b) (continued fraction) */
static double
jml_betacf (double a, double b, double x)
{
  const double tiny = 1e-300;
  double c = 1.0, d = 1.0 - (a + b) * x / (a + 1.0), h;
  long m;
  if (fabs (d) < tiny)
    d = tiny;
  d = 1.0 / d;
  h = d;
  for (m = 1; m <= 500; m++)
    {
      const double m2 = 2.0 * m;
      double aa = m * (b - m) * x / ((a - 1.0 + m2) * (a + m2));
      d = 1.0 + aa * d;
      if (fabs (d) < tiny) d = tiny;
      c = 1.0 + aa / c;
      if (fabs (c) < tiny) c = tiny;
      d = 1.0 / d;
      h *= d * c;
      aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + 1.0 + m2));
      d = 1.0 + aa * d;
      if (fabs (d) < tiny) d = tiny;
      c = 1.0 + aa / c;
      if (fabs (c) < tiny) c = tiny;
      d = 1.0 / d;
      const double del = d * c;
      h *= del;
      if (fabs (del - 1.0) < 1e-15)
        break;
    }
  return h;
}

static double
jml_ibeta (double a, double b, double x)
{
  if (x <= 0.0)
    return 0.0;
  if (x >= 1.0)
    return 1.0;
  const double lbt = lgamma (a + b) - lgamma (a) - lgamma (b) + a * log (x) + b * log1p (-x);
  if (x < (a + 1.0) / (a + b + 2.0))
    return exp (lbt) * jml_betacf (a, b, x) / a;
  return 1.0 - exp (lbt) * jml_betacf (b, a, 1.0 - x) / b;
}

/* log D(M_tot): r = 1 or 2 routes with m[] migrations, c = mmax / M_tot */
static double
jml_logD (long r, const long *m, double c)
{
  if (r <= 1)
    return c >= 1.0 ? 0.0 : -HUGE_VAL;
  const double a = (double) m[0] + 1.0, b = (double) m[1] + 1.0;
  const double lo = c < 1.0 ? 1.0 - c : 0.0, hi = c < 1.0 ? c : 1.0;
  if (hi <= lo)
    return -HUGE_VAL;
  double v;
  if (lo <= 0.0)
    return lgamma (a) + lgamma (b) - lgamma (a + b);
  /* 1 - I_lo - (1 - I_hi): the two tails, accurately for small tails */
  v = 1.0 - jml_ibeta (a, b, lo) - jml_ibeta (b, a, 1.0 - hi);
  if (!(v > 0.0))
    return -HUGE_VAL;
  return lgamma (a) + lgamma (b) - lgamma (a + b) + log (v);
}

static double
jml_logsig (double y)
{
  return y > 0.0 ? -log1p (exp (-y)) : y - log1p (exp (y));
}

static double
jml_sig (double y)
{
  return y > 0.0 ? 1.0 / (1.0 + exp (-y)) : exp (y) / (1.0 + exp (y));
}

typedef struct
{
  const double *sp;
  long n, numpop, pop;
  double mu, inh;
  int scale;
  double lc;
  const jml_alpha *A;
  jml_inner *I;
  long m[2];
  double *M;          /* numpop scratch */
  double *spr;        /* spells with every migration mapped to route 0 */
  double *pre;        /* jml_grow_pre() of spr at a fixed g / gate, or NULL */
} jml_ctx;

static int
jml_precheck (void)
{
  static int on = -1;
  if (on < 0)
    on = getenv ("MIGRATE_JML_PRECHECK") != NULL && atol (getenv ("MIGRATE_JML_PRECHECK")) == 1;
  return on;
}

/* log integrand in y = (logit Theta, logit M_tot / (r mmax)), with
   Jacobians, the Theta prior and the uniform M priors */
static double
jml_h (jml_ctx *c, const double *y)
{
  jml_inner *I = c->I;
  const double th = I->tlo + (I->thi - I->tlo) * jml_sig (y[0]);
  double v = jml_logsig (y[0]) + jml_logsig (-y[0]) + log (I->thi - I->tlo) + I->logprior (I->ctx, th);
  long j;
  for (j = 0; j < c->numpop; j++)
    c->M[j] = 0.0;
  if (I->r > 0)
    {
      const double span = (double) I->r * I->mmax;
      const double mt = span * jml_sig (y[1]);
      if (!(mt > 0.0))
        return -HUGE_VAL;
      c->M[I->mig_to[0]] = mt;   /* every migration at rate M_tot */
      v += jml_logsig (y[1]) + jml_logsig (-y[1]) + log (span)
        + (double) (I->r - 1) * log (mt) + jml_logD (I->r, c->m, I->mmax / mt)
        - (double) I->r * log (I->mmax);
    }
  if (v == -HUGE_VAL)
    return v;
  const double lp = jml_pop_logp (c->spr, c->n, c->numpop, c->mu, c->inh, th, c->M, c->A, c->scale, c->lc, I->gfix,
                                  I->gated ? I->dgate : HUGE_VAL, c->pre);
  if (c->pre != NULL && jml_precheck ())
    {   /* test only (MIGRATE_JML_PRECHECK=1): the precomputed clock against the direct one */
      static long nchk = 0;
      static double worst = 0.0;
      const double lq = jml_pop_logp (c->spr, c->n, c->numpop, c->mu, c->inh, th, c->M, c->A, c->scale, c->lc,
                                      I->gfix, I->gated ? I->dgate : HUGE_VAL, NULL);
      const double dd = (lp == lq) ? 0.0 : (isfinite (lp) && isfinite (lq) ? fabs (lp - lq) : HUGE_VAL);
      if (dd > worst)
        worst = dd;
      if (++nchk % 1000000 == 0 || dd > 1e-8)
        fprintf (stderr, "JML_PRECHECK n=%ld diff %.3g (%.12g vs %.12g) worst %.3g\n", nchk, dd, lp, lq, worst);
    }
  return v + lp;
}

/* test switches: MIGRATE_JML_LAPCHECK=1 records, per dimension, the
   difference between the Laplace approximation (the 1-node rule at the
   same mode and Hessian) and the Gauss-Hermite value; MIGRATE_JML_LAPLACE=1
   returns the Laplace value instead */
static double
jml_lapstat (long d, double gh, double lap)
{
  static long n[4];
  static double sum[4], sabs[4], mx[4];
  static int on = -1, use = -1;
  if (on < 0)
    {
      on = getenv ("MIGRATE_JML_LAPCHECK") != NULL && atol (getenv ("MIGRATE_JML_LAPCHECK")) == 1;
      use = getenv ("MIGRATE_JML_LAPLACE") != NULL && atol (getenv ("MIGRATE_JML_LAPLACE")) == 1;
    }
  if (on && isfinite (gh) && isfinite (lap) && d >= 1 && d <= 3)
    {
      const double x = lap - gh;
      n[d]++;
      sum[d] += x;
      sabs[d] += fabs (x);
      if (fabs (x) > mx[d])
        mx[d] = fabs (x);
      if (n[d] % 2000 == 0)
        fprintf (stderr, "JML_LAPCHECK d=%ld n=%ld mean(lap-gh) %.4g mean|lap-gh| %.4g max|lap-gh| %.4g\n",
                 d, n[d], sum[d] / n[d], sabs[d] / n[d], mx[d]);
    }
  return use ? lap : gh;
}

/* ---- growth: the inner integral over (Theta, M_tot, g) ----
   coordinates y = (logit Theta, [logit M_tot / (r mmax)], logit g), the
   same Newton mode search and adaptive Gauss-Hermite rule as the
   two-dimensional case, written for any d <= 3 */
#define JML_GHG 7         /* Gauss-Hermite nodes per dimension with growth */
static double
jml_hg (jml_ctx *c, const double *y, long d)
{
  jml_inner *I = c->I;
  const double th = I->tlo + (I->thi - I->tlo) * jml_sig (y[0]);
  double v = jml_logsig (y[0]) + jml_logsig (-y[0]) + log (I->thi - I->tlo) + I->logprior (I->ctx, th);
  long j;
  const double yg = y[d - 1];
  const double g = I->glo + (I->ghi - I->glo) * jml_sig (yg);
  v += jml_logsig (yg) + jml_logsig (-yg) + log (I->ghi - I->glo) + I->glogprior (I->gctx, g);
  for (j = 0; j < c->numpop; j++)
    c->M[j] = 0.0;
  if (I->r > 0)
    {
      const double span = (double) I->r * I->mmax;
      const double mt = span * jml_sig (y[1]);
      if (!(mt > 0.0))
        return -HUGE_VAL;
      c->M[I->mig_to[0]] = mt;
      v += jml_logsig (y[1]) + jml_logsig (-y[1]) + log (span)
        + (double) (I->r - 1) * log (mt) + jml_logD (I->r, c->m, I->mmax / mt)
        - (double) I->r * log (I->mmax);
    }
  if (v == -HUGE_VAL || !isfinite (v))
    return -HUGE_VAL;
  /* g = 0 exactly: the plain density (the growth form divides by g) */
  return v + jml_pop_logp (c->spr, c->n, c->numpop, c->mu, c->inh, th, c->M, c->A, c->scale, c->lc,
                           fabs (g) > 1e-12 ? g : 1e-12, I->gated ? I->dgate : HUGE_VAL, NULL);
}

/* Newton steps: at most 2 in any coordinate, the whole step scaled so that
   it keeps its direction (clipping each coordinate on its own turned
   ascent steps into descent steps; the line search then failed at the
   start and the Laplace value or the Gauss-Hermite rule sat far from the
   mode, 2026-11-28) */
static void
jml_step_cap (double *step, long d)
{
  double mx = 0.0;
  long i;
  for (i = 0; i < d; i++)
    if (fabs (step[i]) > mx)
      mx = fabs (step[i]);
  if (mx > 2.0)
    for (i = 0; i < d; i++)
      step[i] *= 2.0 / mx;
}

/* Cholesky of a symmetric positive definite d x d matrix (row major), FALSE
   when it is not */
static int
jml_chol (const double *A, long d, double *L)
{
  long i, j, k;
  for (i = 0; i < d * d; i++)
    L[i] = 0.0;
  for (i = 0; i < d; i++)
    for (j = 0; j <= i; j++)
      {
        double s = A[i * d + j];
        for (k = 0; k < j; k++)
          s -= L[i * d + k] * L[j * d + k];
        if (i == j)
          {
            if (!(s > 0.0))
              return 0;
            L[i * d + i] = sqrt (s);
          }
        else
          L[i * d + j] = s / L[j * d + j];
      }
  return 1;
}

/* gradient and Hessian by central differences */
static void
jml_gradhess (jml_ctx *c, const double *y, long d, double h0, double hd, double *gr, double *H)
{
  long q, r;
  double yy[3];
  for (q = 0; q < d; q++)
    {
      memcpy (yy, y, sizeof (double) * (size_t) d);
      yy[q] = y[q] + hd;
      const double fp = jml_hg (c, yy, d);
      yy[q] = y[q] - hd;
      const double fm = jml_hg (c, yy, d);
      gr[q] = (fp - fm) / (2.0 * hd);
      H[q * d + q] = (fp - 2.0 * h0 + fm) / (hd * hd);
    }
  for (q = 0; q < d; q++)
    for (r = q + 1; r < d; r++)
      {
        double f[4];
        long s;
        for (s = 0; s < 4; s++)
          {
            memcpy (yy, y, sizeof (double) * (size_t) d);
            yy[q] += (s & 1) ? -hd : hd;
            yy[r] += (s & 2) ? -hd : hd;
            f[s] = jml_hg (c, yy, d);
          }
        /* f(++) - f(-+) - f(+-) + f(--) */
        H[q * d + r] = H[r * d + q] = (f[0] - f[1] - f[2] + f[3]) / (4.0 * hd * hd);
      }
}

/* -H made positive definite by a diagonal shift, into A */
static void
jml_posdef (const double *H, long d, double *A, double *L)
{
  double shift = 0.0;
  long i, it;
  for (it = 0; it < 60; it++)
    {
      for (i = 0; i < d * d; i++)
        A[i] = -H[i];
      for (i = 0; i < d; i++)
        A[i * d + i] += shift;
      if (jml_chol (A, d, L))
        return;
      shift = shift > 0.0 ? 4.0 * shift : 1e-8;
    }
  for (i = 0; i < d * d; i++)
    A[i] = (i % (d + 1) == 0) ? 1.0 : 0.0;
  jml_chol (A, d, L);
}

static double
jml_inner_grow (jml_ctx *c)
{
  jml_inner *I = c->I;
  const long d = I->r > 0 ? 3 : 2;
  double y[3], gr[3], H[9], A[9], L[9], Ci[9], LC[9];
  long i, j, it, q;
  static double ghx[JML_GHG], ghw[JML_GHG];
  static int ghinit = 0;
  if (!ghinit)
    {   /* 7-point Gauss-Hermite */
      const double x7[4] = {0.0, 0.816287882858964663, 1.673551628767471446, 2.651961356835233492};
      const double w7[4] = {0.810264617556807327, 0.425607252610127800, 0.0545155828191270306,
                            0.000971781245099519154};
      ghx[3] = x7[0];
      ghw[3] = w7[0];
      for (q = 1; q < 4; q++)
        {
          ghx[3 + q] = x7[q];
          ghx[3 - q] = -x7[q];
          ghw[3 + q] = ghw[3 - q] = w7[q];
        }
      ghinit = 1;
    }
  /* a warm start where the integrand is 0 or not a number (a gate moved
     past an event, 6.1.120): search again; NaN once stuck for good */
  if (I->started && !(jml_hg (c, I->y, d) > -HUGE_VAL))
    I->started = 0;
  if (!I->started)
    {   /* coarse search: Theta and M as without growth, g at the middle,
           then g alone */
      double best = -HUGE_VAL, z[3];
      for (i = 0; i < 25; i++)
        for (j = 0; j < (d == 3 ? 25 : 1); j++)
          {
            z[0] = -12.0 + (double) i;
            if (d == 3)
              z[1] = -14.0 + (double) j;
            z[d - 1] = 0.0;
            const double v = jml_hg (c, z, d);
            if (v > best)
              {
                best = v;
                memcpy (I->y, z, sizeof (double) * (size_t) d);
              }
          }
      memcpy (z, I->y, sizeof (double) * (size_t) d);
      for (i = 0; i < 25; i++)
        {
          z[d - 1] = -12.0 + (double) i;
          const double v = jml_hg (c, z, d);
          if (v > best)
            {
              best = v;
              I->y[d - 1] = z[d - 1];
            }
        }
      I->started = 1;
    }
  memcpy (y, I->y, sizeof (double) * (size_t) d);
  const double hd = 1e-3;
  double h0 = jml_hg (c, y, d);
  for (it = 0; it < 60; it++)
    {
      double step[3];
      jml_gradhess (c, y, d, h0, hd, gr, H);
      jml_posdef (H, d, A, L);
      /* step = A^-1 g: forward and back substitution */
      double tmp[3];
      for (i = 0; i < d; i++)
        {
          double s = gr[i];
          for (j = 0; j < i; j++)
            s -= L[i * d + j] * tmp[j];
          tmp[i] = s / L[i * d + i];
        }
      for (i = d - 1; i >= 0; i--)
        {
          double s = tmp[i];
          for (j = i + 1; j < d; j++)
            s -= L[j * d + i] * step[j];
          step[i] = s / L[i * d + i];
        }
      double sz = 0.0;
      jml_step_cap (step, d);
      for (q = 0; q < d; q++)
        {
          sz += fabs (step[q]);
        }
      double lam = 1.0, hn = -HUGE_VAL, yn[3];
      for (q = 0; q < 30; q++)
        {
          for (i = 0; i < d; i++)
            yn[i] = y[i] + lam * step[i];
          hn = jml_hg (c, yn, d);
          if (hn >= h0)
            {
              memcpy (y, yn, sizeof (double) * (size_t) d);
              break;
            }
          lam *= 0.5;
        }
      const double gain = hn - h0;
      if (hn >= h0)
        h0 = hn;
      if (sz < 1e-6 || (gain >= 0.0 && gain < 1e-10) || q == 30)
        break;
    }
  jml_gradhess (c, y, d, h0, hd, gr, H);
  memcpy (I->y, y, sizeof (double) * (size_t) d);
  jml_posdef (H, d, A, L);
  /* C = A^-1 from L (A = L L^T), then its Cholesky factor LC */
  for (j = 0; j < d; j++)
    {
      double e[3] = {0.0, 0.0, 0.0}, t[3], x[3];
      e[j] = 1.0;
      for (i = 0; i < d; i++)
        {
          double s = e[i];
          for (q = 0; q < i; q++)
            s -= L[i * d + q] * t[q];
          t[i] = s / L[i * d + i];
        }
      for (i = d - 1; i >= 0; i--)
        {
          double s = t[i];
          for (q = i + 1; q < d; q++)
            s -= L[q * d + i] * x[q];
          x[i] = s / L[i * d + i];
        }
      for (i = 0; i < d; i++)
        Ci[i * d + j] = x[i];
    }
  for (i = 0; i < d; i++)
    for (j = 0; j < i; j++)
      Ci[i * d + j] = Ci[j * d + i] = 0.5 * (Ci[i * d + j] + Ci[j * d + i]);
  if (!jml_chol (Ci, d, LC))
    return -HUGE_VAL;
  double ldet = 0.0;
  for (i = 0; i < d; i++)
    ldet += log (LC[i * d + i]);
  /* adaptive Gauss-Hermite over JML_GHG^d nodes */
  const long nn = d == 3 ? JML_GHG * JML_GHG * JML_GHG : JML_GHG * JML_GHG;
  double *vals = (double *) mycalloc ((size_t) nn, sizeof (double));
  double mx = -HUGE_VAL, sum = 0.0;
  long idx;
  for (idx = 0; idx < nn; idx++)
    {
      long ii[3] = {idx % JML_GHG, (idx / JML_GHG) % JML_GHG, (idx / (JML_GHG * JML_GHG)) % JML_GHG};
      double x[3], z[3], v = 0.0;
      for (i = 0; i < d; i++)
        {
          x[i] = M_SQRT2 * ghx[ii[i]];
          v += log (ghw[ii[i]]) + ghx[ii[i]] * ghx[ii[i]];
        }
      for (i = 0; i < d; i++)
        {
          z[i] = y[i];
          for (j = 0; j <= i; j++)
            z[i] += LC[i * d + j] * x[j];
        }
      v += jml_hg (c, z, d);
      vals[idx] = v;
      if (v > mx)
        mx = v;
    }
  if (mx == -HUGE_VAL)
    {
      myfree (vals);
      return -HUGE_VAL;
    }
  for (idx = 0; idx < nn; idx++)
    sum += exp (vals[idx] - mx);
  myfree (vals);
  return jml_lapstat (d, mx + log (sum) + ldet + 0.5 * (double) d * LOG2,
                      h0 + ldet + 0.5 * (double) d * log (2.0 * PI));
}

/* ---- skyline=PARAM: one population's spells with Theta multipliers ----
   a spell's clock runs through the segments without restarting
   (mlh_u_spell()): u = sum_s w_s len_s with w_s the scaled rate of the
   segment, rate_s = k(k-1) / (mu inh Theta tau_s) + k M_tot / mu; an event
   at the end in segment e: f(u) scaled(rate_e)^(1/alpha) / rate_e times
   its own rate (mlh_logp_perpop_sky()) */
double
jml_pop_logp_sky (const double *sp, long n, long numpop, double mu, double inh,
                  double theta, const double *M, const jml_alpha *A, int scale, double lc,
                  long ns, const double *segt, const double *tau, double g)
{
  double mtot = 0.0, v = 0.0, lrate[3 + 2];
  long i, j, s;
  if (!(theta > 0.0))
    return -HUGE_VAL;
  for (j = 0; j < numpop; j++)
    {
      mtot += M[j];
      lrate[2 + j] = M[j] > 0.0 ? log (M[j] / mu) : -HUGE_VAL;
    }
  const double cpair = 1.0 / (mu * inh * theta), mrate = mtot / mu;
  const double a = A->alpha, ia = 1.0 / a, lcs = (a - 1.0) * lc;
  if (g != 0.0)
    {   /* growth (INVARIANT scale, 6.1.120): in segment s the pair rate is
           k(k-1) cpair / tau_s exp(g (t - segt[s])), growth restarting at
           every segment start as in the per-locus density (mlh_gstart());
           u = int lambda dt summed over the segments in log space */
      for (i = 0; i < n; i++)
        {
          const long kind = JML_PKIND (sp[JML_SPW * i]);
          const double k = (double) JML_PK (sp[JML_SPW * i]);
          const double a0 = sp[JML_SPW * i + 2], b = a0 + exp (sp[JML_SPW * i + 1]);
          double lu = -HUGE_VAL;
          long sb = 0;
          if (kind >= 2 && lrate[kind] == -HUGE_VAL)
            return -HUGE_VAL;
          for (s = 0; s < ns; s++)
            {
              const double lo = a0 > segt[s] ? a0 : segt[s], hi = b < segt[s + 1] ? b : segt[s + 1];
              if (b > segt[s])
                sb = s;
              if (!(hi > lo))
                continue;
              const double t0 = s > 0 ? segt[s] : 0.0;   /* segt[0] = -inf: growth from time 0 */
              const double us = mlh_logu_exp (k > 1.0 ? k * (k - 1.0) * cpair / tau[s] : 0.0, k * mrate, g,
                                              lo - t0, hi - lo);
              if (us > -HUGE_VAL)
                lu = lu > us ? lu + log1p (exp (us - lu)) : us + (lu > -HUGE_VAL ? log1p (exp (lu - us)) : 0.0);
            }
          if (lu == -HUGE_VAL)
            {
              if (kind > 0)
                return -HUGE_VAL;
              continue;
            }
          const double lr = kind == 1 ? log (2.0 * cpair / tau[sb]) + g * (b - (sb > 0 ? segt[sb] : 0.0))
            : (kind >= 2 ? lrate[kind] : 0.0);
          if (A->one)
            v += lr - (lu > log (HUGE) ? HUGE : exp (lu));
          else if (kind == 0)
            v += jml_logS (A, lu);
          else
            v += jml_logf (A, lu) + lr;
        }
      return v;
    }
  for (i = 0; i < n; i++)
    {
      const long kind = JML_PKIND (sp[JML_SPW * i]);
      const double k = (double) JML_PK (sp[JML_SPW * i]);
      const double a0 = sp[JML_SPW * i + 2], b = a0 + exp (sp[JML_SPW * i + 1]);
      double u = 0.0, lam_end = 0.0;
      long sb = 0;
      if (kind >= 2 && lrate[kind] == -HUGE_VAL)
        return -HUGE_VAL;
      for (s = 0; s < ns; s++)
        {
          const double lo = a0 > segt[s] ? a0 : segt[s], hi = b < segt[s + 1] ? b : segt[s + 1];
          const double lam = k * (k - 1.0) * cpair / tau[s] + k * mrate;
          if (b > segt[s])
            {
              sb = s;
              lam_end = lam;
            }
          if (!(hi > lo) || !(lam > 0.0))
            continue;
          if (A->one || scale == ML_SCALE_INVARIANT)
            u += lam * (hi - lo);
          else
            u += exp (ia * (log (lam) + (scale == ML_SCALE_LOCUS ? lcs : 0.0))) * (hi - lo);
        }
      if (!(u > 0.0) || !(lam_end > 0.0))
        {
          if (kind > 0)
            return -HUGE_VAL;
          continue;
        }
      const double lr = kind == 1 ? log (2.0 * cpair / tau[sb]) : (kind >= 2 ? lrate[kind] : 0.0);
      if (A->one)
        v += lr - u;
      else if (kind == 0)
        v += jml_logS (A, log (u));
      else
        {
          const double ll = log (lam_end);
          const double lls = scale == ML_SCALE_INVARIANT ? a * ll : (scale == ML_SCALE_LOCUS ? ll + lcs : ll);
          v += jml_logf (A, log (u)) + lls * ia - ll + lr;
        }
    }
  return v;
}

/* the integrand in y = (logit Theta, [logit M_tot / (r mmax)], w_1..):
   priors, Jacobians, the multipliers' prior, the spells */
static double
jml_hsky (jml_ctx *c, const double *y, long d)
{
  jml_inner *I = c->I;
  const double th = I->tlo + (I->thi - I->tlo) * jml_sig (y[0]);
  double v = jml_logsig (y[0]) + jml_logsig (-y[0]) + log (I->thi - I->tlo) + I->logprior (I->ctx, th);
  double tau[JML_DMAX + 1], prev = 0.0;
  long j, s, off = 1;
  for (j = 0; j < c->numpop; j++)
    c->M[j] = 0.0;
  if (I->r > 0)
    {
      const double span = (double) I->r * I->mmax;
      const double mt = span * jml_sig (y[1]);
      if (!(mt > 0.0))
        return -HUGE_VAL;
      c->M[I->mig_to[0]] = mt;
      v += jml_logsig (y[1]) + jml_logsig (-y[1]) + log (span)
        + (double) (I->r - 1) * log (mt) + jml_logD (I->r, c->m, I->mmax / mt)
        - (double) I->r * log (I->mmax);
      off = 2;
    }
  tau[0] = 1.0;
  for (s = 1; s < I->nseg; s++)
    {
      const double yy = y[off + s - 1];
      double w;
      if (I->skytype == SKYPRIOR_LOGUNIFORM)
        {   /* flat in w on [log a, log b] (as the recursion jc_sky_logR()) */
          const double la = log (I->skya) > -SKYLINE_HISTMAX ? log (I->skya) : -SKYLINE_HISTMAX;
          const double lb = log (I->skyb) < SKYLINE_HISTMAX ? log (I->skyb) : SKYLINE_HISTMAX;
          w = la + (lb - la) * jml_sig (yy);
          v += jml_logsig (yy) + jml_logsig (-yy) + log (lb - la);
        }
      else
        {   /* normal random walk on w, sd skya (normalized, as the kernel
               of jc_sky_logR()), |w| <= SKYLINE_HISTMAX. w is the logit
               map of y onto (-SKYLINE_HISTMAX, SKYLINE_HISTMAX) with its
               Jacobian: with w = y and the hard bound, deep genealogies put
               the mode on the bound (gradient and Hessian infinite there),
               and Laplace was off by up to 80 log units per genealogy
               (2026-11-28) */
          w = SKYLINE_HISTMAX * (2.0 * jml_sig (yy) - 1.0);
          v += jml_logsig (yy) + jml_logsig (-yy) + log (2.0 * SKYLINE_HISTMAX);
          const double x = (w - prev) / I->skya;
          v += -0.5 * x * x - log (I->skya) - 0.5 * log (2.0 * PI);
          prev = w;
        }
      tau[s] = exp (w);
    }
  double g = I->gfix;
  if (I->grow)
    {   /* growth rate: the last coordinate, logit onto [glo, ghi] */
      const double yg = y[d - 1];
      g = I->glo + (I->ghi - I->glo) * jml_sig (yg);
      v += jml_logsig (yg) + jml_logsig (-yg) + log (I->ghi - I->glo) + I->glogprior (I->gctx, g);
    }
  if (v == -HUGE_VAL || !isfinite (v))
    return -HUGE_VAL;
  return v + jml_pop_logp_sky (c->spr, c->n, c->numpop, c->mu, c->inh, th, c->M, c->A, c->scale, c->lc,
                               I->nseg, I->segt, tau, (I->grow || g != 0.0) ? (fabs (g) > 1e-12 ? g : 1e-12) : 0.0);
}

/* Cholesky of a symmetric positive definite d x d matrix, FALSE if not */
static int
jml_cholg (const double *A, long d, double *L)
{
  long i, j, k;
  for (i = 0; i < d * d; i++)
    L[i] = 0.0;
  for (i = 0; i < d; i++)
    for (j = 0; j <= i; j++)
      {
        double s = A[i * d + j];
        for (k = 0; k < j; k++)
          s -= L[i * d + k] * L[j * d + k];
        if (i == j)
          {
            if (!(s > 0.0))
              return 0;
            L[i * d + i] = sqrt (s);
          }
        else
          L[i * d + j] = s / L[j * d + j];
      }
  return 1;
}

/* solve L L^T x = b */
static void
jml_cholsolve (const double *L, long d, const double *b, double *x)
{
  double t[JML_DMAX];
  long i, j;
  for (i = 0; i < d; i++)
    {
      double s = b[i];
      for (j = 0; j < i; j++)
        s -= L[i * d + j] * t[j];
      t[i] = s / L[i * d + i];
    }
  for (i = d - 1; i >= 0; i--)
    {
      double s = t[i];
      for (j = i + 1; j < d; j++)
        s -= L[j * d + i] * x[j];
      x[i] = s / L[i * d + i];
    }
}

static void
jml_sky_gradhess (jml_ctx *c, const double *y, long d, double h0, double *g, double *H)
{
  const double hd = 1e-3;
  double yy[JML_DMAX];
  long q, r, s;
  for (q = 0; q < d; q++)
    {
      memcpy (yy, y, sizeof (double) * (size_t) d);
      yy[q] = y[q] + hd;
      const double fp = jml_hsky (c, yy, d);
      yy[q] = y[q] - hd;
      const double fm = jml_hsky (c, yy, d);
      g[q] = (fp - fm) / (2.0 * hd);
      H[q * d + q] = (fp - 2.0 * h0 + fm) / (hd * hd);
    }
  for (q = 0; q < d; q++)
    for (r = q + 1; r < d; r++)
      {
        double f[4];
        for (s = 0; s < 4; s++)
          {
            memcpy (yy, y, sizeof (double) * (size_t) d);
            yy[q] += (s & 1) ? -hd : hd;
            yy[r] += (s & 2) ? -hd : hd;
            f[s] = jml_hsky (c, yy, d);
          }
        H[q * d + r] = H[r * d + q] = (f[0] - f[1] - f[2] + f[3]) / (4.0 * hd * hd);
      }
}

/* -H made positive definite by a diagonal shift, its Cholesky factor */
static void
jml_sky_posdef (const double *H, long d, double *L)
{
  double A[JML_DMAX * JML_DMAX], shift = 0.0;
  long i, it;
  for (it = 0; it < 80; it++)
    {
      for (i = 0; i < d * d; i++)
        A[i] = -H[i];
      for (i = 0; i < d; i++)
        A[i * d + i] += shift;
      if (jml_cholg (A, d, L))
        return;
      shift = shift > 0.0 ? 4.0 * shift : 1e-8;
    }
  for (i = 0; i < d * d; i++)
    A[i] = (i % (d + 1) == 0) ? 1.0 : 0.0;
  jml_cholg (A, d, L);
}

/* the inner integral with skyline multipliers: Newton to the mode, then
   tensor Gauss-Hermite (7 nodes) up to JML_GHMAXD dimensions, the Laplace
   approximation above (MIGRATE_JML_GHMAXD overrides); see
   docs/force_compatibility.md note b */
static double
jml_inner_sky (jml_ctx *c)
{
  jml_inner *I = c->I;
  const long d = 1 + (I->r > 0 ? 1 : 0) + (I->nseg - 1) + (I->grow ? 1 : 0);
  double y[JML_DMAX], g[JML_DMAX], H[JML_DMAX * JML_DMAX], L[JML_DMAX * JML_DMAX];
  double C[JML_DMAX * JML_DMAX], LC[JML_DMAX * JML_DMAX];
  long i, j, it, q;
  static long ghmaxd = -1;
  if (ghmaxd < 0)
    ghmaxd = getenv ("MIGRATE_JML_GHMAXD") != NULL ? atol (getenv ("MIGRATE_JML_GHMAXD")) : JML_GHMAXD;
  if (d > JML_DMAX)
    return -HUGE_VAL;
  /* a warm start where the integrand is 0 or not a number (a gate moved
     past an event, 6.1.120): search again; NaN once stuck for good */
  if (I->started && !(jml_hsky (c, I->y, d) > -HUGE_VAL))
    I->started = 0;
  if (!I->started)
    {   /* coarse search over Theta (and M_tot) with every multiplier at 1 */
      double best = -HUGE_VAL, z[JML_DMAX];
      for (q = 0; q < d; q++)
        z[q] = 0.0;
      if (I->skytype == SKYPRIOR_LOGUNIFORM)
        for (q = 1 + (I->r > 0 ? 1 : 0); q < d - (I->grow ? 1 : 0); q++)
          {   /* the logit of w = 0 */
            const double la = log (I->skya) > -SKYLINE_HISTMAX ? log (I->skya) : -SKYLINE_HISTMAX;
            const double lb = log (I->skyb) < SKYLINE_HISTMAX ? log (I->skyb) : SKYLINE_HISTMAX;
            const double p = (0.0 - la) / (lb - la);
            z[q] = (p > 0.0 && p < 1.0) ? log (p / (1.0 - p)) : 0.0;
          }
      memcpy (I->y, z, sizeof (double) * (size_t) d);
      for (i = 0; i < 25; i++)
        for (j = 0; j < (I->r > 0 ? 25 : 1); j++)
          {
            z[0] = -12.0 + (double) i;
            if (I->r > 0)
              z[1] = -14.0 + (double) j;
            const double v = jml_hsky (c, z, d);
            if (v > best)
              {
                best = v;
                memcpy (I->y, z, sizeof (double) * (size_t) d);
              }
          }
      if (I->grow)
        {   /* then the growth rate alone */
          memcpy (z, I->y, sizeof (double) * (size_t) d);
          for (i = 0; i < 25; i++)
            {
              z[d - 1] = -12.0 + (double) i;
              const double v = jml_hsky (c, z, d);
              if (v > best)
                {
                  best = v;
                  I->y[d - 1] = z[d - 1];
                }
            }
        }
      I->started = 1;
    }
  memcpy (y, I->y, sizeof (double) * (size_t) d);
  double h0 = jml_hsky (c, y, d);
  if (h0 == -HUGE_VAL)
    {   /* the warm start may lie outside (another genealogy's mode) */
      for (q = 0; q < d; q++)
        y[q] = 0.0;
      h0 = jml_hsky (c, y, d);
    }
  for (it = 0; it < 100; it++)
    {
      double step[JML_DMAX], sz = 0.0, lam = 1.0, hn = -HUGE_VAL, yn[JML_DMAX];
      jml_sky_gradhess (c, y, d, h0, g, H);
      jml_sky_posdef (H, d, L);
      jml_cholsolve (L, d, g, step);
      jml_step_cap (step, d);
      for (i = 0; i < d; i++)
        {
          sz += fabs (step[i]);
        }
      for (q = 0; q < 30; q++)
        {
          for (i = 0; i < d; i++)
            yn[i] = y[i] + lam * step[i];
          hn = jml_hsky (c, yn, d);
          if (hn >= h0)
            {
              memcpy (y, yn, sizeof (double) * (size_t) d);
              break;
            }
          lam *= 0.5;
        }
      const double gain = hn - h0;
      if (hn >= h0)
        h0 = hn;
      if (sz < 1e-7 || (gain >= 0.0 && gain < 1e-11) || q == 30)
        break;
    }
  if (h0 == -HUGE_VAL)
    return -HUGE_VAL;
  jml_sky_gradhess (c, y, d, h0, g, H);
  memcpy (I->y, y, sizeof (double) * (size_t) d);
  jml_sky_posdef (H, d, L);
  for (j = 0; j < d; j++)
    {   /* C = (-H)^-1 */
      double e[JML_DMAX], x[JML_DMAX];
      for (i = 0; i < d; i++)
        e[i] = i == j ? 1.0 : 0.0;
      jml_cholsolve (L, d, e, x);
      for (i = 0; i < d; i++)
        C[i * d + j] = x[i];
    }
  for (i = 0; i < d; i++)
    for (j = 0; j < i; j++)
      C[i * d + j] = C[j * d + i] = 0.5 * (C[i * d + j] + C[j * d + i]);
  if (!jml_cholg (C, d, LC))
    return -HUGE_VAL;
  double ldet = 0.0;
  for (i = 0; i < d; i++)
    ldet += log (LC[i * d + i]);
  const double lap = h0 + ldet + 0.5 * (double) d * log (2.0 * PI);
  if (d > ghmaxd)
    return lap;
  static const double x7[4] = {0.0, 0.816287882858964663, 1.673551628767471446, 2.651961356835233492};
  static const double w7[4] = {0.810264617556807327, 0.425607252610127800, 0.0545155828191270306,
                               0.000971781245099519154};
  long nn = 1, idx;
  for (q = 0; q < d; q++)
    nn *= 7;
  double *vals = (double *) mycalloc ((size_t) nn, sizeof (double));
  double mx = -HUGE_VAL, sum = 0.0;
  for (idx = 0; idx < nn; idx++)
    {
      long rem = idx;
      double xv[JML_DMAX], zz[JML_DMAX], v = 0.0;
      for (q = 0; q < d; q++)
        {
          const long k = rem % 7 - 3, aa = k < 0 ? -k : k;
          rem /= 7;
          xv[q] = M_SQRT2 * (k < 0 ? -x7[aa] : x7[aa]);
          v += log (w7[aa]) + x7[aa] * x7[aa];
        }
      for (i = 0; i < d; i++)
        {
          zz[i] = y[i];
          for (j = 0; j <= i; j++)
            zz[i] += LC[i * d + j] * xv[j];
        }
      v += jml_hsky (c, zz, d);
      vals[idx] = v;
      if (v > mx)
        mx = v;
    }
  for (idx = 0; idx < nn && mx > -HUGE_VAL; idx++)
    sum += exp (vals[idx] - mx);
  myfree (vals);
  if (mx == -HUGE_VAL)
    return -HUGE_VAL;
  return jml_lapstat (d, mx + log (sum) + ldet + 0.5 * (double) d * LOG2, lap);
}

/// log of one population's inner integral at fixed alpha
double
jml_inner_log (const double *sp, long n, long numpop, long pop, double mu,
               double inh, const jml_alpha *A, int scale, double lc, jml_inner *I)
{
  jml_ctx c;
  const long d = I->r > 0 ? 2 : 1;
  double y[2], g[2], H[4], h0, L[4];
  long i, j, it, q;
  static double ghx[JML_GH], ghw[JML_GH];
  static int ghinit = 0;
  if (!ghinit)
    {   /* Gauss-Hermite nodes and weights (Golub-Welsch would be overkill:
           the 9-point rule) */
      const double x9[5] = {0.0, 0.723551018752837573, 1.468553289216667931,
                            2.266580584531843111, 3.190993201781527830};
      const double w9[5] = {0.720235215606050971, 0.432651559002555750, 0.0884745273943765732,
                            0.00494362427553694721, 0.0000396069772632643819};
      ghx[4] = x9[0];
      ghw[4] = w9[0];
      for (q = 1; q < 5; q++)
        {
          ghx[4 + q] = x9[q];
          ghx[4 - q] = -x9[q];
          ghw[4 + q] = ghw[4 - q] = w9[q];
        }
      ghinit = 1;
    }
  memset (&c, 0, sizeof (c));
  c.sp = sp;
  c.n = n;
  c.numpop = numpop;
  c.pop = pop;
  c.mu = mu;
  c.inh = inh;
  c.scale = scale;
  c.lc = lc;
  c.A = A;
  c.I = I;
  c.M = (double *) mycalloc ((size_t) numpop, sizeof (double));
  c.spr = (double *) mycalloc ((size_t) (JML_SPW * (n > 0 ? n : 1)), sizeof (double));
  for (i = 0; i < n; i++)
    {
      long kind = JML_PKIND (sp[JML_SPW * i]);
      memcpy (c.spr + JML_SPW * i, sp + JML_SPW * i, JML_SPW * sizeof (double));
      if (kind >= 2)
        {
          for (q = 0; q < I->r; q++)
            if (I->mig_to[q] == kind - 2)
              c.m[q < 2 ? q : 1] += 1;
          c.spr[JML_SPW * i] += (double) (I->mig_to[0] - (kind - 2));
        }
    }
  if (I->nseg > 1)
    {
      const double v = jml_inner_sky (&c);
      myfree (c.M);
      myfree (c.spr);
      return v;
    }
  if (I->grow)
    {
      const double v = jml_inner_grow (&c);
      myfree (c.M);
      myfree (c.spr);
      return v;
    }
  /* fixed growth rate (shared growth, integrated outside) or a gate: the
     clock's per-spell parts once (jml_grow_pre()) */
  if (I->gfix != 0.0 || I->gated)
    {
      c.pre = (double *) mycalloc ((size_t) (JML_PREW * (n > 0 ? n : 1)), sizeof (double));
      jml_grow_pre (c.spr, n, I->gfix, I->gated ? I->dgate : HUGE_VAL, c.pre);
    }
  /* mode: Newton in y with central differences, from the warm start (or a
     coarse search the first time) */
  /* a warm start where the integrand is 0 or not a number (a gate moved
     past an event, 6.1.120): search again; NaN once stuck for good */
  if (I->started && !(jml_h (&c, I->y) > -HUGE_VAL))
    I->started = 0;
  if (!I->started)
    {
      double best = -HUGE_VAL;
      for (i = 0; i < 25; i++)
        for (j = 0; j < (d == 2 ? 25 : 1); j++)
          {
            double z[2] = {-12.0 + 1.0 * (double) i, d == 2 ? -14.0 + 1.0 * (double) j : 0.0};
            const double v = jml_h (&c, z);
            if (v > best)
              {
                best = v;
                I->y[0] = z[0];
                I->y[1] = z[1];
              }
          }
      I->started = 1;
    }
  y[0] = I->y[0];
  y[1] = d == 2 ? I->y[1] : 0.0;
  const double hd = 1e-3;
  h0 = jml_h (&c, y);
  for (it = 0; it < 50; it++)
    {
      double yy[2], fpp, fmm, fpm, fmp, step[2], det;
      for (q = 0; q < d; q++)
        {
          yy[0] = y[0];
          yy[1] = y[1];
          yy[q] = y[q] + hd;
          const double fp = jml_h (&c, yy);
          yy[q] = y[q] - hd;
          const double fm = jml_h (&c, yy);
          g[q] = (fp - fm) / (2.0 * hd);
          H[q * 2 + q] = (fp - 2.0 * h0 + fm) / (hd * hd);
        }
      if (d == 2)
        {
          yy[0] = y[0] + hd; yy[1] = y[1] + hd; fpp = jml_h (&c, yy);
          yy[0] = y[0] - hd; yy[1] = y[1] - hd; fmm = jml_h (&c, yy);
          yy[0] = y[0] + hd; yy[1] = y[1] - hd; fpm = jml_h (&c, yy);
          yy[0] = y[0] - hd; yy[1] = y[1] + hd; fmp = jml_h (&c, yy);
          H[1] = H[2] = (fpp - fpm - fmp + fmm) / (4.0 * hd * hd);
        }
      /* Newton on -h with the Hessian made negative definite */
      if (d == 1)
        {
          const double hh = H[0] < -1e-6 ? H[0] : -1e-6;
          step[0] = -g[0] / hh;
          step[1] = 0.0;
        }
      else
        {
          double a = H[0], b = H[1], dd = H[3];
          const double tr = a + dd, dt = a * dd - b * b;
          if (!(a < 0.0 && dt > 0.0))
            {   /* not negative definite: gradient step */
              (void) tr;
              a = dd = -1.0;
              b = 0.0;
            }
          det = a * dd - b * b;
          step[0] = -(dd * g[0] - b * g[1]) / det;
          step[1] = -(-b * g[0] + a * g[1]) / det;
        }
      jml_step_cap (step, d);
      double lam = 1.0, hn = -HUGE_VAL;
      for (q = 0; q < 30; q++)
        {
          double yn[2] = {y[0] + lam * step[0], y[1] + lam * step[1]};
          hn = jml_h (&c, yn);
          if (hn >= h0)
            {
              y[0] = yn[0];
              y[1] = yn[1];
              break;
            }
          lam *= 0.5;
        }
      const double gain = hn - h0;
      if (hn >= h0)
        h0 = hn;
      if (fabs (step[0]) + fabs (step[1]) < 1e-6 || (gain >= 0.0 && gain < 1e-10) || q == 30)
        break;
    }
  /* Hessian at the mode, its inverse's Cholesky factor */
  {
    double yy[2];
    for (q = 0; q < d; q++)
      {
        yy[0] = y[0];
        yy[1] = y[1];
        yy[q] = y[q] + hd;
        const double fp = jml_h (&c, yy);
        yy[q] = y[q] - hd;
        const double fm = jml_h (&c, yy);
        H[q * 2 + q] = (fp - 2.0 * h0 + fm) / (hd * hd);
      }
    if (d == 2)
      {
        double fpp, fmm, fpm, fmp;
        yy[0] = y[0] + hd; yy[1] = y[1] + hd; fpp = jml_h (&c, yy);
        yy[0] = y[0] - hd; yy[1] = y[1] - hd; fmm = jml_h (&c, yy);
        yy[0] = y[0] + hd; yy[1] = y[1] - hd; fpm = jml_h (&c, yy);
        yy[0] = y[0] - hd; yy[1] = y[1] + hd; fmp = jml_h (&c, yy);
        H[1] = H[2] = (fpp - fpm - fmp + fmm) / (4.0 * hd * hd);
      }
  }
  I->y[0] = y[0];
  I->y[1] = y[1];
  /* A = -H (positive definite: eigenvalues floored), C = A^-1 = L L^T */
  if (d == 1)
    {
      const double a = -H[0] > 1e-8 ? -H[0] : 1e-8;
      L[0] = 1.0 / sqrt (a);
    }
  else
    {
      double a = -H[0], b = -H[1], dd = -H[3];
      const double m = 0.5 * (a + dd), s = sqrt (0.25 * (a - dd) * (a - dd) + b * b);
      double l1 = m + s, l2 = m - s;
      if (l2 < 1e-8 || l1 < 1e-8)
        {   /* floor the eigenvalues */
          double v1x, v1y, nv;
          if (fabs (b) > 1e-300)
            {
              v1x = l1 - dd;
              v1y = b;
            }
          else
            {
              v1x = a >= dd ? 1.0 : 0.0;
              v1y = a >= dd ? 0.0 : 1.0;
            }
          nv = sqrt (v1x * v1x + v1y * v1y);
          v1x /= nv;
          v1y /= nv;
          if (l1 < 1e-8) l1 = 1e-8;
          if (l2 < 1e-8) l2 = 1e-8;
          a = l1 * v1x * v1x + l2 * v1y * v1y;
          b = (l1 - l2) * v1x * v1y;
          dd = l1 * v1y * v1y + l2 * v1x * v1x;
        }
      const double det = a * dd - b * b;
      const double c00 = dd / det, c01 = -b / det, c11 = a / det;
      L[0] = sqrt (c00);
      L[1] = 0.0;
      L[2] = c01 / L[0];
      L[3] = sqrt (c11 - L[2] * L[2] > 0.0 ? c11 - L[2] * L[2] : 1e-300);
    }
  /* adaptive Gauss-Hermite */
  double mx = -HUGE_VAL, sum = 0.0;
  double vals[JML_GH * JML_GH];
  for (i = 0; i < JML_GH; i++)
    for (j = 0; j < (d == 2 ? JML_GH : 1); j++)
      {
        const double x0 = M_SQRT2 * ghx[i], x1 = d == 2 ? M_SQRT2 * ghx[j] : 0.0;
        double z[2];
        z[0] = y[0] + L[0] * x0;
        z[1] = d == 2 ? y[1] + L[2] * x0 + L[3] * x1 : 0.0;
        double v = jml_h (&c, z);
        v += log (ghw[i]) + ghx[i] * ghx[i];
        if (d == 2)
          v += log (ghw[j]) + ghx[j] * ghx[j];
        vals[i * JML_GH + j] = v;
        if (v > mx)
          mx = v;
      }
  if (mx == -HUGE_VAL)
    {
      myfree (c.M);
      myfree (c.spr);
      if (c.pre != NULL)
        myfree (c.pre);
      return -HUGE_VAL;
    }
  for (i = 0; i < JML_GH; i++)
    for (j = 0; j < (d == 2 ? JML_GH : 1); j++)
      sum += exp (vals[i * JML_GH + j] - mx);
  myfree (c.M);
  myfree (c.spr);
  if (c.pre != NULL)
    myfree (c.pre);
  {
    const double ld = log (L[0]) + (d == 2 ? log (L[3]) : 0.0);
    return jml_lapstat (d, mx + log (sum) + ld + 0.5 * (double) d * LOG2,
                        h0 + ld + 0.5 * (double) d * log (2.0 * PI));
  }
}

/// Gauss-Legendre: 3 panels of 8 nodes on [amin, amax]
void
jml_alpha_nodes (double amin, double amax, double *x, double *w)
{
  static const double gx[4] = {0.183434642495649805, 0.525532409916328986,
                               0.796666477413626740, 0.960289856497536232};
  static const double gw[4] = {0.362683783378361983, 0.313706645877887287,
                               0.222381034453374471, 0.101228536290376259};
  long p, q, n = 0;
  const double h = (amax - amin) / 3.0;
  for (p = 0; p < 3; p++)
    {
      const double c = amin + h * (p + 0.5);
      for (q = 0; q < 4; q++)
        {
          x[n] = c - 0.5 * h * gx[q];
          w[n++] = 0.5 * h * gw[q];
          x[n] = c + 0.5 * h * gx[q];
          w[n++] = 0.5 * h * gw[q];
        }
    }
}

/* ------------------------------------------------ test: skyline x ML
   MIGRATE_JML_SKYTEST=ns (2..8): one population's spells with ns skyline
   segments on Theta (multipliers tau_s, log random-walk prior with sd sig,
   tau_0 = 1), segment boundaries equally spaced over 0.9 of the genealogy's
   depth; the log integral over (logit Theta, log tau_1..ns-1) by the
   Laplace approximation and by tensor Gauss-Hermite with 5 and 7 nodes per
   dimension around the same mode (a test of Laplace in more dimensions;
   the joint does not use this) */
#define JML_SKYMAX 8
typedef struct
{
  const double *sp;
  long n, d;
  double mu, inh, sig, tlo, thi;
  const jml_alpha *A;
  double segt[JML_SKYMAX + 1];
} jml_skyctx;

static double
jml_sky_h (const jml_skyctx *z, const double *y)
{
  const long d = z->d, ns = d;
  const double th = z->tlo + (z->thi - z->tlo) * jml_sig (y[0]);
  double v = jml_logsig (y[0]) + jml_logsig (-y[0]);   /* uniform prior x Jacobian */
  double tau[JML_SKYMAX], prev = 0.0;
  long s, i;
  tau[0] = 1.0;
  for (s = 1; s < ns; s++)
    {
      const double x = (y[s] - prev) / z->sig;
      v += -0.5 * x * x - log (z->sig) - 0.5 * log (2.0 * PI);
      tau[s] = exp (y[s]);
      prev = y[s];
    }
  if (!(th > 0.0))
    return -HUGE_VAL;
  const double cpair = 1.0 / (z->mu * z->inh * th);
  for (i = 0; i < z->n; i++)
    {
      const long kind = JML_PKIND (z->sp[JML_SPW * i]);
      const double k = (double) JML_PK (z->sp[JML_SPW * i]);
      const double a = z->sp[JML_SPW * i + 2], b = a + exp (z->sp[JML_SPW * i + 1]);
      double u = 0.0;
      long sb = 0;
      for (s = 0; s < ns; s++)
        {
          const double lo = a > z->segt[s] ? a : z->segt[s];
          const double hi = b < z->segt[s + 1] ? b : z->segt[s + 1];
          if (hi > lo)
            u += k * (k - 1.0) * cpair / tau[s] * (hi - lo);
          if (b > z->segt[s])
            sb = s;
        }
      if (!(u > 0.0))
        {
          if (kind > 0)
            return -HUGE_VAL;
          continue;
        }
      const double lr = kind == 1 ? log (2.0 * cpair / tau[sb]) : 0.0;
      if (kind >= 2)
        return -HUGE_VAL;   /* one population, no migration */
      if (z->A->one)
        v += lr - u;
      else if (kind == 0)
        v += jml_logS (z->A, log (u));
      else
        v += jml_logf (z->A, log (u)) + lr;
    }
  return v;
}

static int
jml_cholg_t (const double *A, long d, double *L)
{
  long i, j, k;
  for (i = 0; i < d * d; i++)
    L[i] = 0.0;
  for (i = 0; i < d; i++)
    for (j = 0; j <= i; j++)
      {
        double s = A[i * d + j];
        for (k = 0; k < j; k++)
          s -= L[i * d + k] * L[j * d + k];
        if (i == j)
          {
            if (!(s > 0.0))
              return 0;
            L[i * d + i] = sqrt (s);
          }
        else
          L[i * d + j] = s / L[j * d + j];
      }
  return 1;
}

/* Hessian (and gradient) by central differences */
static void
jml_sky_gh (const jml_skyctx *z, const double *y, double h0, double *g, double *H)
{
  const long d = z->d;
  const double hd = 1e-3;
  double yy[JML_SKYMAX];
  long q, r, s;
  for (q = 0; q < d; q++)
    {
      memcpy (yy, y, sizeof (double) * (size_t) d);
      yy[q] = y[q] + hd;
      const double fp = jml_sky_h (z, yy);
      yy[q] = y[q] - hd;
      const double fm = jml_sky_h (z, yy);
      g[q] = (fp - fm) / (2.0 * hd);
      H[q * d + q] = (fp - 2.0 * h0 + fm) / (hd * hd);
    }
  for (q = 0; q < d; q++)
    for (r = q + 1; r < d; r++)
      {
        double f[4];
        for (s = 0; s < 4; s++)
          {
            memcpy (yy, y, sizeof (double) * (size_t) d);
            yy[q] += (s & 1) ? -hd : hd;
            yy[r] += (s & 2) ? -hd : hd;
            f[s] = jml_sky_h (z, yy);
          }
        H[q * d + r] = H[r * d + q] = (f[0] - f[1] - f[2] + f[3]) / (4.0 * hd * hd);
      }
}

/* solve L L^T x = b */
static void
jml_cholsolve_t (const double *L, long d, const double *b, double *x)
{
  double t[JML_SKYMAX];
  long i, j;
  for (i = 0; i < d; i++)
    {
      double s = b[i];
      for (j = 0; j < i; j++)
        s -= L[i * d + j] * t[j];
      t[i] = s / L[i * d + i];
    }
  for (i = d - 1; i >= 0; i--)
    {
      double s = t[i];
      for (j = i + 1; j < d; j++)
        s -= L[j * d + i] * x[j];
      x[i] = s / L[i * d + i];
    }
}

/// skyline test: out[0] Laplace, out[1] GH 5, out[2] GH 7 (log integrals)
void
jml_skytest (const double *sp, long n, double mu, double inh, double tlo, double thi,
             const jml_alpha *A, long ns, double sig, double *out)
{
  jml_skyctx z;
  const long d = ns;
  double y[JML_SKYMAX], g[JML_SKYMAX], H[JML_SKYMAX * JML_SKYMAX], Am[JML_SKYMAX * JML_SKYMAX];
  double L[JML_SKYMAX * JML_SKYMAX], C[JML_SKYMAX * JML_SKYMAX], LC[JML_SKYMAX * JML_SKYMAX];
  long i, j, it, q;
  memset (&z, 0, sizeof (z));
  z.sp = sp; z.n = n; z.d = d; z.mu = mu; z.inh = inh; z.sig = sig; z.tlo = tlo; z.thi = thi; z.A = A;
  double depth = 0.0;
  for (i = 0; i < n; i++)
    {
      const double b = sp[JML_SPW * i + 2] + exp (sp[JML_SPW * i + 1]);
      if (b > depth)
        depth = b;
    }
  for (q = 0; q < ns; q++)
    z.segt[q] = 0.9 * depth * (double) q / (double) ns;
  z.segt[0] = -HUGE_VAL;
  z.segt[ns] = HUGE_VAL;
  out[0] = out[1] = out[2] = NAN;
  /* start: Theta by a coarse search, multipliers at 1 */
  double best = -HUGE_VAL, yb = 0.0;
  for (q = 0; q < d; q++)
    y[q] = 0.0;
  for (i = 0; i < 25; i++)
    {
      y[0] = -12.0 + (double) i;
      const double v = jml_sky_h (&z, y);
      if (v > best)
        {
          best = v;
          yb = y[0];
        }
    }
  y[0] = yb;
  double h0 = jml_sky_h (&z, y);
  for (it = 0; it < 200; it++)
    {
      double step[JML_SKYMAX], shift = 0.0;
      jml_sky_gh (&z, y, h0, g, H);
      for (q = 0; q < 60; q++)
        {
          for (i = 0; i < d * d; i++)
            Am[i] = -H[i];
          for (i = 0; i < d; i++)
            Am[i * d + i] += shift;
          if (jml_cholg_t (Am, d, L))
            break;
          shift = shift > 0.0 ? 4.0 * shift : 1e-8;
        }
      jml_cholsolve_t (L, d, g, step);
      double sz = 0.0;
      jml_step_cap (step, d);
      for (i = 0; i < d; i++)
        {
          sz += fabs (step[i]);
        }
      double lam = 1.0, hn = -HUGE_VAL, yn[JML_SKYMAX];
      for (q = 0; q < 30; q++)
        {
          for (i = 0; i < d; i++)
            yn[i] = y[i] + lam * step[i];
          hn = jml_sky_h (&z, yn);
          if (hn >= h0)
            {
              memcpy (y, yn, sizeof (double) * (size_t) d);
              break;
            }
          lam *= 0.5;
        }
      const double gain = hn - h0;
      if (hn >= h0)
        h0 = hn;
      if (sz < 1e-7 || (gain >= 0.0 && gain < 1e-12) || q == 30)
        break;
    }
  jml_sky_gh (&z, y, h0, g, H);
  for (i = 0; i < d * d; i++)
    Am[i] = -H[i];
  if (!jml_cholg_t (Am, d, L))
    return;
  for (j = 0; j < d; j++)
    {
      double e[JML_SKYMAX] = {0}, x[JML_SKYMAX];
      e[j] = 1.0;
      jml_cholsolve_t (L, d, e, x);
      for (i = 0; i < d; i++)
        C[i * d + j] = x[i];
    }
  for (i = 0; i < d; i++)
    for (j = 0; j < i; j++)
      C[i * d + j] = C[j * d + i] = 0.5 * (C[i * d + j] + C[j * d + i]);
  if (!jml_cholg_t (C, d, LC))
    return;
  double ldet = 0.0;
  for (i = 0; i < d; i++)
    ldet += log (LC[i * d + i]);
  out[0] = h0 + ldet + 0.5 * (double) d * log (2.0 * PI);
  /* tensor Gauss-Hermite, 5 and 7 nodes */
  static const double x5[3] = {0.0, 0.958572464613818507, 2.020182870456085632};
  static const double w5[3] = {0.945308720482941881, 0.393619323152241159, 0.0199532420590459132};
  static const double x7[4] = {0.0, 0.816287882858964663, 1.673551628767471446, 2.651961356835233492};
  static const double w7[4] = {0.810264617556807327, 0.425607252610127800, 0.0545155828191270306,
                               0.000971781245099519154};
  long r;
  for (r = 0; r < 2; r++)
    {
      const long m = r == 0 ? 5 : 7, hm = m / 2;
      const double *xx = r == 0 ? x5 : x7, *ww = r == 0 ? w5 : w7;
      long nn = 1, idx;
      for (q = 0; q < d; q++)
        nn *= m;
      double mx = -HUGE_VAL, sum = 0.0;
      double *vals = (double *) malloc (sizeof (double) * (size_t) nn);
      for (idx = 0; idx < nn; idx++)
        {
          long rem = idx;
          double xv[JML_SKYMAX], zz[JML_SKYMAX], v = 0.0;
          for (q = 0; q < d; q++)
            {
              const long k = rem % m - hm;
              rem /= m;
              const long a = k < 0 ? -k : k;
              xv[q] = M_SQRT2 * (k < 0 ? -xx[a] : xx[a]);
              v += log (ww[a]) + xx[a] * xx[a];
            }
          for (i = 0; i < d; i++)
            {
              zz[i] = y[i];
              for (j = 0; j <= i; j++)
                zz[i] += LC[i * d + j] * xv[j];
            }
          v += jml_sky_h (&z, zz);
          vals[idx] = v;
          if (v > mx)
            mx = v;
        }
      for (idx = 0; idx < nn && mx > -HUGE_VAL; idx++)
        sum += exp (vals[idx] - mx);
      free (vals);
      out[1 + r] = mx + log (sum) + ldet + 0.5 * (double) d * LOG2;
    }
}
