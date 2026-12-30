/*------------------------------------------------------
 Mittag-Leffler Hastings correction for genealogy moves

 send questions concerning this software to:
 Peter Beerli
 beerli@fsu.edu

 Copyright 2026 Peter Beerli

 Permission is hereby granted, free of charge, to any person obtaining a copy
 of this software and associated documentation files (the "Software"), to deal
 in the Software without restriction, including without limitation the rights
 to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies
 of the Software, and to permit persons to whom the Software is furnished to do
 so, subject to the following conditions:

 The above copyright notice and this permission notice shall be included in all copies
 or substantial portions of the Software.

 THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
 INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
 PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
 HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
 CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE
 OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 */
/*! \file mlf_hastings.c

 The genealogy move (newtree_update() in speciate.c) removes the branch above
 the origin and re-simulates it on the residual tree R with independent
 competing clocks (coalescence, migration) that restart at every event of R
 and at every event of the moving lineage. For exponential waiting times this
 is the conditional prior and the acceptance ratio is the data likelihood
 ratio alone. For Mittag-Leffler waiting times (alpha < 1) the proposal
 differs from the tree density used by probg_treetimes(), so the move is
 accepted with
     L(G')/L(G) * p(G')/p(G) * q(G | G') / q(G' | G).
 For alpha = 1 the p and q factors cancel exactly.

 Two details of the move matter for q(G | G'):
 - above the top of R only the root lineage remains. The moving lineage runs
   alone (the root lineage frozen) up to the horizon max(t_old, top of R), and
   jointly with the root lineage above it; the root lineage's migrations there
   become events of G'. The reverse move therefore works on
   R' = R - D + P2, where P2 are those new root-lineage events and D the
   events of R that the move removes (migration nodes above a new root);
 - the reverse move's horizon is max(t_new, top of R').
 See docs/mittag_leffler_in_migrate.tex.
 */
#include "migration.h"
#include "sighandler.h"
#include "tools.h"
#include "options.h"
#include "mittag_leffler.h"
#include "mlf_hastings.h"
#include "joint_ml.h"
#include "world.h"
#include "speciate.h"
#include "bayes.h"

#ifdef DMALLOC_FUNC_CHECK
#include <dmalloc.h>
#endif

/* one event of a genealogy above the origin: the interval ending at the
   event has k[] lineages per population */
/* log density of an ML event at zero waiting time. The density diverges as
   t^(alpha - 1) at 0, so two events at exactly the same time (a floating-point
   tie from a proposal) gave log p(G) = +inf: such a genealogy was always
   accepted and the chain stayed there. A tie has probability 0, so it gets
   density 0 and is rejected. */
#define MLH_LOG0 ((double) -HUGE)

typedef struct
{
  double age;
  char type;      /* 'c' coalescence, 'm' migration, 'd' divergence, 't' other */
  long below;     /* population below the event */
  long above;     /* population above the event */
} mlh_event;

typedef struct
{
  long n;
  long alloc;
  long numpop;
  long rootpop;   /* population of the root lineage above the last event */
  mlh_event *ev;
  long *k;
} mlh_list;

/* a lineage path: start, migrations (time, from = population above,
   to = population below), end */
typedef struct
{
  double start;
  long startpop;
  long n;
  const migr_table_fmt *mig;
  double end;
} mlh_path;

/* the density is a sum over populations and splits; with mlh_one >= 0 only
   this population's terms are computed, else with a mask those of the
   populations it marks (NULL: all) */
static long mlh_one = -1;
static const boolean *mlh_mask = NULL;
#define MLH_IN(p) (mlh_one >= 0 ? (p) == mlh_one : (mlh_mask == NULL || mlh_mask[p]))
#define MLH_FROM (mlh_one >= 0 ? mlh_one : 0)
#define MLH_TO(np) (mlh_one >= 0 ? mlh_one + 1 : (np))

static mlh_list mlh_R2;      /* R' */
static mlh_list mlh_Gold;    /* predicted G above the origin */
static mlh_list mlh_Gnew;    /* predicted G' above the origin */
static migr_table_fmt *mlh_oldmig = NULL;
static long mlh_oldmig_alloc = 0;
static migr_table_fmt *mlh_dropped = NULL;
static long mlh_dropped_alloc = 0;

static void mlh_reserve(mlh_list *L, long n, long numpop)
{
  if (L->alloc < n || L->numpop != numpop)
    {
      long a = n + 64;
      L->ev = (mlh_event *) myrealloc(L->ev, (size_t) a * sizeof(mlh_event));
      L->k = (long *) myrealloc(L->k, (size_t) (a * numpop) * sizeof(long));
      L->alloc = a;
      L->numpop = numpop;
    }
}

static void mlh_push(mlh_list *L, double age, char type, long below, long above,
                     const long *k)
{
  mlh_reserve(L, L->n + 1, L->numpop);
  L->ev[L->n].age = age;
  L->ev[L->n].type = type;
  L->ev[L->n].below = below;
  L->ev[L->n].above = above;
  memcpy(L->k + L->n * L->numpop, k, (size_t) L->numpop * sizeof(long));
  L->n++;
}

static char mlh_type(char nodetype)
{
  switch (nodetype)
    {
    case 'i':
      return 'c';
    case 'm':
      return 'm';
    case 'd':
      return 'd';
    default:
      return 't';
    }
}

/* the events of a timelist strictly above age s */
static void mlh_from_tl(mlh_list *L, timelist_fmt *tv, double s, long numpop)
{
  long i;
  L->n = 0;
  mlh_reserve(L, tv->T, numpop);
  L->rootpop = tv->tl[tv->T - 2].eventnode->pop;
  for (i = 0; i <= tv->T - 2; i++)
    {
      vtlist *t = &tv->tl[i];
      if (t->age <= s)
        continue;
      mlh_push(L, t->age, mlh_type(t->eventnode->type),
               t->eventnode->actualpop, t->eventnode->pop, t->lineages);
    }
}

/* ---- log-space helpers (2026-11-30): with growth exp(g t) overflows for
   g t > 709 (inf - inf gave NaN densities) and the Mittag-Leffler table
   fails for arguments beyond 1e200, so rates and rescaled times are carried
   as logs ---- */

/* log(e^x + e^y) */
static double mlh_lse(double x, double y)
{
  if (x == -HUGE_VAL)
    return y;
  if (y == -HUGE_VAL)
    return x;
  return (x > y) ? x + log1p(exp(y - x)) : y + log1p(exp(x - y));
}

static double mlh_log(double x)
{
  return (x > 0.0) ? log(x) : -HUGE_VAL;
}

/* -e^x, at least -HUGE */
static double mlh_negexp(double x)
{
  return (x > log(HUGE)) ? MLH_LOG0 : -exp(x);
}

/* log(expm1(g d) / g) for d > 0 (positive for either sign of g) */
static double mlh_lexpm1g(double g, double d)
{
  const double x = g * d;
  if (x == 0.0)
    return log(d);
  if (x > 0.0)
    return ((x > 30.0) ? x + log1p(-exp(-x)) : log(expm1(x))) - log(g);
  return log(-expm1(x)) - log(-g);
}

/* log E_{alpha,beta}(-x), x = e^lx, beta 1 or alpha. Beyond 1e50 the
   leading term of the asymptotic series (Podlubny 1999, Thm 1.4):
   E_a(-x) ~ x^-1 / Gamma(1 - a), E_{a,a}(-x) ~ a x^-2 / Gamma(1 - a) */
#define MLH_LXBIG 115.0
static double mlh_logE(double alpha, double beta, double lx)
{
  if (lx == -HUGE_VAL)
    return -lgamma(beta);
  if (lx > MLH_LXBIG)
    return (beta == 1.0) ? -lx - lgamma(1.0 - alpha)
      : log(alpha) - 2.0 * lx - lgamma(1.0 - alpha);
  return creal(mittag_leffler(alpha, beta, -exp(lx)));
}

/* ---- waiting-time densities ---- */
static double mlh_logS(double lambda, double alpha, double t)
{
  if (t <= 0.0 || lambda <= 0.0)
    return 0.0;
  if (alpha >= 1.0)
    return -lambda * t;
  return mlh_logE(alpha, 1.0, log(lambda) + alpha * log(t));
}

static double mlh_logf(double lambda, double alpha, double t)
{
  if (alpha >= 1.0)
    return log(lambda) - lambda * t;
  if (t <= 0.0)
    return MLH_LOG0;
  return log(lambda) + (alpha - 1.0) * log(t)
    + mlh_logE(alpha, alpha, log(lambda) + alpha * log(t));
}

double mlh_alpha(world_fmt *world, long pop)
{
  if (world->has_mlalpha && world->options->mlalphapops[pop] != 0)
    return world->mlalpha[world->options->mlalphapops[pop] - 1];
  return 1.0;
}

/* growth rate of pop (0 without growth): Theta(t) = Theta exp(-g t), so the
   coalescence rate grows as exp(g t) backwards in time */
static double mlh_growth(world_fmt *world, long pop)
{
  double g;
  if (!world->has_growth || world->options->growpops[pop] == 0)
    return 0.0;
  g = world->growth[world->options->growpops[pop] - 1];
  return (fabs(g) > EPSILON) ? g : 0.0;
}

/* ---- time scale of the ML clocks (mittag-leffler-scale) ----
   SITE: survival E_a(-lambda t^a), t in substitutions per site;
   LOCUS: E_a(-lambda c^(a-1) t^a), c the sites of the locus (the clock runs
   in locus time c t at rate lambda / c);
   INVARIANT: E_a(-(lambda t)^a), lambda keeps its units on any time scale.
   Every clock is E_a(-mlh_rate(lambda) t^a); the competing events of a
   clock still split by rate / lambda. */

/* sites of a locus: the sum over its subloci; SNP data with the total
   number of sites given (freqs-from-data [S]) use S */
double mlh_locus_sites(world_fmt *world, long locus)
{
  long s, n = 0;
  const long total = snp_total_sites(world->options->snpsites, world->options->snpsites_num, locus);
  if (total > 0 && strchr(SNPTYPES, world->options->datatype))
    return (double) total;
  for (s = world->sublocistarts[locus]; s < world->sublocistarts[locus + 1]; s++)
    n += world->mutationmodels[s].numsites;
  return n > 0 ? (double) n : 1.0;
}

/* log c for LOCUS (0 otherwise), cached per locus */
static double mlh_logc(world_fmt *world)
{
  static double *lc = NULL;
  static long nlc = 0;
  const long locus = world->locus;
  if (world->options->mlscale != ML_SCALE_LOCUS)
    return 0.0;
  if (locus >= nlc)
    {
      long i, n = world->loci + 1;
      lc = (double *) myrealloc(lc, sizeof(double) * (size_t) n);
      for (i = nlc; i < n; i++)
        lc[i] = -1.0;   /* not set (log c >= 0) */
      nlc = n;
    }
  if (lc[locus] < 0.0)
    lc[locus] = log(mlh_locus_sites(world, locus));
  return lc[locus];
}

double mlh_rate(world_fmt *world, double lambda, double alpha)
{
  if (alpha >= 1.0 || lambda <= 0.0)
    return lambda;
  switch (world->options->mlscale)
    {
    case ML_SCALE_LOCUS:
      return lambda * exp((alpha - 1.0) * mlh_logc(world));
    case ML_SCALE_INVARIANT:
      return pow(lambda, alpha);
    default:
      return lambda;
    }
}

/* log mlh_rate() from log lambda */
static double mlh_lograte(world_fmt *world, double ll, double alpha)
{
  if (alpha >= 1.0 || ll == -HUGE_VAL)
    return ll;
  switch (world->options->mlscale)
    {
    case ML_SCALE_LOCUS:
      return ll + (alpha - 1.0) * mlh_logc(world);
    case ML_SCALE_INVARIANT:
      return alpha * ll;
    default:
      return ll;
    }
}

/* growth: a clock with rate lambda0 exp(g t) becomes one with rate
   *lam0 exp(*g t) (for INVARIANT (lambda0 exp(g t))^a) */
void mlh_rate_growth(world_fmt *world, double *lam0, double *g, double alpha)
{
  if (alpha >= 1.0)
    return;
  if (world->options->mlscale == ML_SCALE_INVARIANT)
    *g *= alpha;
  *lam0 = mlh_rate(world, *lam0, alpha);
}

/* ---- divergence (normal split-time hazard, independent of alpha) ----
   a lineage in a derived population pop moves to its ancestral population
   at a time with a truncated-normal distribution; conditioned on survival
   to t0 this is what time_to_speciate_normalorig() draws */

/* log survival from t0 to t1 of a lineage in pop */
static double mlh_div_wait(world_fmt *world, long pop, double t0, double t1)
{
  long i;
  double v = 0.0;
  if (!world->has_speciation || t1 <= t0)
    return 0.0;
  for (i = 0; i < world->species_model_size; i++)
    {
      species_fmt *sp = &world->species_model[i];
      if (sp->to != pop)
        continue;
      /* the distribution's own waiting term (normal or exponential), as in
         probg_treetimes_local() */
      v += (*log_prob_wait_speciate)(t0, t1, world->param0[sp->paramindex_mu],
                                     world->param0[sp->paramindex_sigma], sp);
    }
  return v;
}

/* log hazard of the split of a lineage of 'below' into 'above' at t */
static double mlh_div_point(world_fmt *world, long below, long above, double t)
{
  species_fmt *sp = get_fixed_species_model(above, below, world->species_model,
                                            world->species_model_size);
  if (sp == NULL)
    return (double) -HUGE;
  return (*log_point_prob_speciate)(t, world->param0[sp->paramindex_mu],
                                    world->param0[sp->paramindex_sigma], sp);
}

/* divergence terms of the events of L above 'start': every lineage of a
   derived population waits, and each split event has its hazard */
static double mlh_div_logp(world_fmt *world, const mlh_list *L, double start)
{
  const long numpop = L->numpop;
  long i, pop;
  double logp = 0.0, t0 = start;
  if (!world->has_speciation)
    return 0.0;
  for (i = 0; i < L->n; i++)
    {
      const mlh_event *e = &L->ev[i];
      const long *kb = L->k + i * numpop;
      for (pop = 0; pop < numpop; pop++)
        if (kb[pop] > 0 && MLH_IN (pop))
          logp += (double) kb[pop] * mlh_div_wait(world, pop, t0, e->age);
      if (e->type == 'd' && MLH_IN (e->below))
        logp += mlh_div_point(world, e->below, e->above, e->age);
      t0 = e->age;
    }
  return logp;
}

/* ML survival and density of a clock that has run for rescaled time u,
   u = int lambda(s)^(1/alpha) ds, given as lu = log u; lle is the log of
   the (scaled) rate at the end */
static double mlh_logS_u(double lu, double alpha)
{
  if (lu == -HUGE_VAL)
    return 0.0;
  if (alpha >= 1.0)
    return mlh_negexp(lu);
  return mlh_logE(alpha, 1.0, alpha * lu);
}

static double mlh_logf_u(double lu, double lle, double alpha)
{
  if (lu == -HUGE_VAL || lle == -HUGE_VAL)
    return MLH_LOG0;
  if (alpha >= 1.0)
    return lle + mlh_negexp(lu);
  return (alpha - 1.0) * lu + lle / alpha + mlh_logE(alpha, alpha, alpha * lu);
}

/* log u, u = int_a^b (A exp(g s) + B)^(1/alpha) ds */
static double mlh_lu_growth(double A, double B, double g, double alpha,
                           double a, double b)
{
  static const double x8[4] = {0.1834346424956498, 0.5255324099163290,
                               0.7966664774136267, 0.9602898564975363};
  static const double w8[4] = {0.3626837833783620, 0.3137066458778873,
                               0.2223810344533745, 0.1012285362903763};
  const double lA = mlh_log(A), lB = mlh_log(B), d = b - a;
  double m = -HUGE_VAL, sum = 0.0, h, mid;
  long n, j, i, side;
  if (b <= a)
    return -HUGE_VAL;
  if (alpha >= 1.0)
    return mlh_lse((A > 0.0) ? lA + g * a + mlh_lexpm1g(g, d) : -HUGE_VAL, lB + log(d));
  if (A <= 0.0)
    return lB / alpha + log(d);
  if (g == 0.0)
    return log(A + B) / alpha + log(d);
  if (B <= 0.0)
    return (lA + g * a) / alpha + mlh_lexpm1g(g / alpha, d);
  /* Gauss-Legendre (8 points) on pieces over which exp(g s / alpha)
     changes by at most a factor e^0.25; the sum is kept relative to its
     largest term m */
  n = (long) ceil(fabs(g) * d / alpha / 0.25);
  if (n < 1)
    n = 1;
  if (n > 4000)
    n = 4000;
  h = d / n;
  for (j = 0; j < n; j++)
    {
      mid = a + (j + 0.5) * h;
      for (i = 0; i < 4; i++)
        for (side = -1; side <= 1; side += 2)
          {
            const double v = mlh_lse(lA + g * (mid + side * 0.5 * h * x8[i]), lB) / alpha;
            if (v > m)
              {
                sum = sum * exp(m - v) + w8[i];
                m = v;
              }
            else
              sum += w8[i] * exp(v - m);
          }
    }
  return log(0.5 * h) + m + log(sum);
}

/* log u, u = int mlh_rate(A exp(g s) + B)^(1/alpha) ds over [a, b] */
static double mlh_lu_scaled(world_fmt *world, double A, double B, double g, double alpha,
                           double a, double b)
{
  if (alpha >= 1.0 || world->options->mlscale == ML_SCALE_SITE)
    return mlh_lu_growth(A, B, g, alpha, a, b);
  if (world->options->mlscale == ML_SCALE_INVARIANT)
    return mlh_lu_growth(A, B, g, 1.0, a, b);
  return (alpha - 1.0) / alpha * mlh_logc(world) + mlh_lu_growth(A, B, g, alpha, a, b);
}

/* log(A exp(g a0) expm1(g dt) / g + B dt), the u of the INVARIANT-scale
   joint (joint_ml.c) */
double mlh_logu_exp(double A, double B, double g, double a0, double dt)
{
  if (dt <= 0.0)
    return -HUGE_VAL;
  return mlh_lse((A > 0.0) ? log(A) + g * a0 + mlh_lexpm1g(g, dt) : -HUGE_VAL, mlh_log(B) + log(dt));
}

/* skyline=PARAM segment containing time t (0 without segments); the
   multipliers of segment s are timek[s * numpop2 + parameter] */
static long mlh_seg(world_fmt *world, double t)
{
  long s = world->timeelements - 2;
  if (s <= 0)
    return 0;
  while (s > 0 && t < world->times[s])
    s--;
  return s;
}

/* pair coalescence rate in pop: 2/(mu theta), theta the locus Theta
   (inheritance scalar x the reference Theta param0) */
static double mlh_pairrate_s(world_fmt *world, long pop, long seg)
{
  return 2.0 / (world->options->mu_rates[world->locus]
                * world->options->inheritance_scalars[world->locus]
                * world->param0[pop] * world->timek[seg * world->numpop2 + pop]);
}

/* migration rate of one lineage in pop 'below' moving to 'above' (backwards
   in time), as in time_to_migration() */
static double mlh_migrate_s(world_fmt *world, long above, long below, long seg)
{
  long i = m2mmm(above, below, world->numpop);
  if (world->options->custm2[i] == '0')
    return 0.0;
  return world->data->geo[i] * migration_M(world, i, below)
    * world->timek[seg * world->numpop2 + i] / world->options->mu_rates[world->locus];
}

/* total migration rate out of pop for one lineage */
static double mlh_migtotal_s(world_fmt *world, long pop, long seg)
{
  long i;
  double sum = 0.0;
  for (i = world->mstart[pop]; i < world->mend[pop]; i++)
    {
      if (world->options->custm2[i] == '0')
        continue;
      sum += world->data->geo[i] * migration_M(world, i, pop) * world->timek[seg * world->numpop2 + i];
    }
  return sum / world->options->mu_rates[world->locus];
}

static double mlh_pairrate(world_fmt *world, long pop)
{
  return mlh_pairrate_s(world, pop, 0);
}

static double mlh_migrate(world_fmt *world, long above, long below)
{
  return mlh_migrate_s(world, above, below, 0);
}

static double mlh_migtotal(world_fmt *world, long pop)
{
  return mlh_migtotal_s(world, pop, 0);
}

/* log survival of all migration clocks of a lineage in pop over dt */
static double mlh_logS_mig_s(world_fmt *world, long pop, double dt, long seg)
{
  long i;
  double alpha = mlh_alpha(world, pop), logs = 0.0;
  const double mu = world->options->mu_rates[world->locus];
  if (alpha >= 1.0)
    return -mlh_migtotal_s(world, pop, seg) * dt;
  for (i = world->mstart[pop]; i < world->mend[pop]; i++)
    {
      if (world->options->custm2[i] == '0')
        continue;
      logs += mlh_logS(mlh_rate(world, world->data->geo[i] * migration_M(world, i, pop)
                                * world->timek[seg * world->numpop2 + i] / mu, alpha), alpha, dt);
    }
  return logs;
}

static double mlh_logS_mig(world_fmt *world, long pop, double dt)
{
  return mlh_logS_mig_s(world, pop, dt, 0);
}

/* migration out of a daughter population (forward in time): backwards, a
   lineage may take route i into a daughter only up to its mean split time
   (species_mig_gate(), as time_to_migration() and probg_treetimes_local());
   the gate closes the route inside a running clock (the clock does not
   restart at D). With alpha < 1 only on the INVARIANT scale (main.c), where
   the clock time u = int lambda(s) ds stays additive (6.1.120) */
static boolean mlh_gated(world_fmt *world)
{
  return world->has_speciation && species_mig_gated_model(world);
}

static double mlh_route_gate(world_fmt *world, long i)
{
  long from, to;
  m2mm(i, world->numpop, &from, &to);
  return species_mig_gate(world, from);
}

/* integral over [a, b] of the migration rate of one lineage in pop
   (segment seg), each route only up to its gate */
static double mlh_migexp_s(world_fmt *world, long pop, long seg, double a, double b)
{
  long i;
  double sum = 0.0;
  for (i = world->mstart[pop]; i < world->mend[pop]; i++)
    {
      double e;
      if (world->options->custm2[i] == '0')
        continue;
      e = mlh_route_gate(world, i);
      if (e > b)
        e = b;
      if (e > a)
        sum += world->data->geo[i] * migration_M(world, i, pop) * world->timek[seg * world->numpop2 + i] * (e - a);
    }
  return sum / world->options->mu_rates[world->locus];
}

/* the migration rate of one lineage in pop at age t (routes past their gate
   are closed) */
static double mlh_migtotal_at(world_fmt *world, long pop, long seg, double t)
{
  long i;
  double sum = 0.0;
  for (i = world->mstart[pop]; i < world->mend[pop]; i++)
    {
      if (world->options->custm2[i] == '0' || t > mlh_route_gate(world, i))
        continue;
      sum += world->data->geo[i] * migration_M(world, i, pop) * world->timek[seg * world->numpop2 + i];
    }
  return sum / world->options->mu_rates[world->locus];
}

#ifdef MIGRATE_MLH_VERIFY
/* ---- the interval density of probg_treetimes() before the per-population
   model (one alpha per whole-tree interval); kept as a reference: equal to
   mlh_logp_perpop() for one population or alpha = 1 ---- */
static double mlh_interval(world_fmt *world, double dt, const long *k,
                           const mlh_event *e)
{
  const long numpop = world->numpop;
  const double alpha = mlh_alpha(world, e->below);
  double lam = 0.0, rate;
  long pop;
  if (e->type == 't')
    return 0.0;
  for (pop = 0; pop < numpop; pop++)
    {
      if (k[pop] > 1)
        lam += k[pop] * (k[pop] - 1) * mlh_pairrate(world, pop) / 2.0;
      if (k[pop] > 0)
        lam += k[pop] * mlh_migtotal(world, pop);
    }
  rate = (e->type == 'c') ? mlh_pairrate(world, e->below)
    : mlh_migrate(world, e->above, e->below);
  if (alpha >= 1.0)
    return log(rate) - lam * dt;
  if (dt <= 0.0)
    return MLH_LOG0;
  return (alpha - 1.0) * log(dt)
    + creal(mittag_leffler(alpha, alpha, -lam * pow(dt, alpha))) + log(rate);
}

static double mlh_logp_list(world_fmt *world, const mlh_list *L, double s)
{
  long i;
  double age = s, logp = 0.0;
  for (i = 0; i < L->n; i++)
    {
      logp += mlh_interval(world, L->ev[i].age - age, L->k + i * L->numpop, &L->ev[i]);
      age = L->ev[i].age;
    }
  return logp;
}
#endif

/* ---- per-population tree density (docs/mittag_leffler_in_migrate.tex,
   section "Per-population alpha") ----
   Every population runs its own ML clock with its own alpha. The clock of
   pop carries its coalescences and the migrations of its lineages
   (backwards in time; forwards these are immigrations into pop) and runs
   over a spell, the stretch during which k[pop] does not change. A spell
   ends with an event of pop, or is censored when k[pop] changes for another
   reason (a lineage arriving, a sample); either way the clock restarts. */

/* total rate of pop's clock with kp lineages */
static double mlh_lambda(world_fmt *world, long pop, long kp)
{
  double lam = 0.0;
  if (kp > 1)
    lam += kp * (kp - 1) * mlh_pairrate(world, pop) / 2.0;
  if (kp > 0)
    lam += kp * mlh_migtotal(world, pop);
  return lam;
}

/* origin of pop's growth clock in segment seg: with skyline=PARAM a Theta
   with free multipliers ('*') restarts its growth at the start of every
   segment, Theta(t) = Theta tau_s exp(-g (t - t_s)) (2026-11-17); a constant
   ('c') or growth-linked ('g') Theta grows continuously from time 0; the
   tree proposal (time_to_coalescence()) draws with the same origin, since
   without Mittag-Leffler the tree moves have no Hastings correction */
static boolean mlh_norestart = FALSE;   /* MIGRATE_MLH_RESTARTCHECK only */

double mlh_gstart(world_fmt *world, long pop, long seg)
{
  if (mlh_norestart || seg <= 0 || world->skymodel2 == NULL || world->skymodel2[pop] != '*')
    return 0.0;
  return world->times[seg];
}

/* log rescaled time of pop's clock with kp lineages from a to b; the rate
   changes at skyline=PARAM segment boundaries (the clock does not restart
   there) and, with growth, continuously */
static double mlh_u_lin(world_fmt *world, long pop, long kp, double a, double b)
{   /* u = sum (A + B)(y - x) over the segments, no growth and no gates */
  long s = mlh_seg(world, a);
  const long s0 = s, last = mlh_seg(world, b);
  double ul = 0.0;
  for (; s <= last; s++)
    {
      const double x = (s == s0) ? a : world->times[s];
      const double y = (s == last) ? b : world->times[s + 1];
      const double A = (kp > 1) ? kp * (kp - 1) * mlh_pairrate_s(world, pop, s) / 2.0 : 0.0;
      const double B = (kp > 0) ? kp * mlh_migtotal_s(world, pop, s) : 0.0;
      if (y > x && A + B > 0.0)
        ul += (A + B) * (y - x);
    }
  return ul;
}

static double mlh_lu_spell(world_fmt *world, long pop, long kp, double a, double b)
{
  const double alpha = mlh_alpha(world, pop);
  const double g = mlh_growth(world, pop);
  long s = mlh_seg(world, a), last = mlh_seg(world, b);
  const boolean gated = mlh_gated(world);
  double u = -HUGE_VAL;
  if (g == 0.0 && !gated && (alpha >= 1.0 || world->options->mlscale == ML_SCALE_INVARIANT))
    {   /* no growth: u = sum (A + B)(y - x) cannot overflow; summed directly
           (6.1.122: the log-space sum of 6.1.119 made skyline runs ~45% slower) */
      const double ul = mlh_u_lin(world, pop, kp, a, b);
      return ul > 0.0 ? log(ul) : -HUGE_VAL;
    }
  for (; s <= last; s++)
    {
      double x = (s == mlh_seg(world, a)) ? a : world->times[s];
      double y = (s == last) ? b : world->times[s + 1];
      double A = (kp > 1) ? kp * (kp - 1) * mlh_pairrate_s(world, pop, s) / 2.0 : 0.0;
      const double t0 = (g != 0.0) ? mlh_gstart(world, pop, s) : 0.0;
      if (gated)   /* alpha = 1 or INVARIANT: u is additive, the migration part per route */
        {
          u = mlh_lse(mlh_lse(u, mlh_lu_scaled(world, A, 0.0, g, alpha, x - t0, y - t0)),
                      (kp > 0) ? mlh_log(kp * mlh_migexp_s(world, pop, s, x, y)) : -HUGE_VAL);
          continue;
        }
      double B = (kp > 0) ? kp * mlh_migtotal_s(world, pop, s) : 0.0;
      u = mlh_lse(u, mlh_lu_scaled(world, A, B, g, alpha, x - t0, y - t0));
    }
  return u;
}

/* the same density with skyline=PARAM segments (piecewise-constant
   multipliers) */
static double mlh_logp_perpop_sky(world_fmt *world, const mlh_list *L, double *a)
{
  const long numpop = L->numpop;
  const boolean gated = mlh_gated(world);
  long i, pop, x;
  double logp = 0.0;
  for (i = 0; i < L->n; i++)
    {
      const mlh_event *e = &L->ev[i];
      const long *kb = L->k + i * numpop;
      const long *ka = (i + 1 < L->n) ? L->k + (i + 1) * numpop : NULL;
      x = -1;
      if ((e->type == 'c' || e->type == 'm') && !MLH_IN (e->below))
        {
          x = e->below;
          a[x] = e->age;
        }
      else if (e->type == 'c' || e->type == 'm')
        {
          const long s = mlh_seg(world, e->age);
          double alpha, g, A, B, lle, lrate;
          x = e->below;
          alpha = mlh_alpha(world, x);
          g = mlh_growth(world, x);
          if (alpha >= 1.0 && g == 0.0 && !gated)
            {   /* exponential clock: log f = log rate - u, no logs of u
                   (7.0.149: 7.0.145 took exp(log u) here) */
              const double r = (e->type == 'c') ? mlh_pairrate_s(world, x, s)
                : mlh_migrate_s(world, e->above, x, s);
              logp += (r > 0.0) ? log(r) - mlh_u_lin(world, x, kb[x], a[x], e->age) : MLH_LOG0;
              a[x] = e->age;
              goto censor;
            }
          A = (kb[x] > 1) ? kb[x] * (kb[x] - 1) * mlh_pairrate_s(world, x, s) / 2.0 : 0.0;
          if (gated)
            {
              if (e->type == 'm' && e->age > mlh_route_gate(world, m2mmm(e->above, x, world->numpop)))
                return (double) -HUGE;   /* into a daughter before it exists (forward) */
              B = kb[x] * mlh_migtotal_at(world, x, s, e->age);
            }
          else
            B = kb[x] * mlh_migtotal_s(world, x, s);
          const double gt = (g != 0.0) ? g * (e->age - mlh_gstart(world, x, s)) : 0.0;
          lle = (g == 0.0) ? mlh_log(A + B) : mlh_lse(mlh_log(A) + gt, mlh_log(B));
          lrate = (e->type == 'c') ? mlh_log(mlh_pairrate_s(world, x, s)) + gt
            : mlh_log(mlh_migrate_s(world, e->above, x, s));
          logp += (lle == -HUGE_VAL || lrate == -HUGE_VAL) ? MLH_LOG0
            : mlh_logf_u(mlh_lu_spell(world, x, kb[x], a[x], e->age),
                         mlh_lograte(world, lle, alpha), alpha) - lle + lrate;
          a[x] = e->age;
        }
    censor:
      for (pop = MLH_FROM; pop < MLH_TO (numpop); pop++)
        {
          if (pop == x || (ka != NULL && ka[pop] == kb[pop]) || (ka == NULL && kb[pop] == 0))
            continue;
          if (ka != NULL && MLH_IN (pop))   /* censored */
            {
              const double alpha = mlh_alpha(world, pop);
              if (alpha >= 1.0 && !gated && mlh_growth(world, pop) == 0.0)
                logp -= mlh_u_lin(world, pop, kb[pop], a[pop], e->age);
              else
                logp += mlh_logS_u(mlh_lu_spell(world, pop, kb[pop], a[pop], e->age), alpha);
            }
          a[pop] = e->age;
        }
    }
  return logp;
}

/* log density of the events of L (and of everything L's populations wait
   through) given the start a[pop] of each population's spell open below the
   first event of L; a[] is updated. The process stops at the last event. */
static double mlh_logp_perpop(world_fmt *world, const mlh_list *L, double *a)
{
  const long numpop = L->numpop;
  long i, pop, x;
  double logp = 0.0;
  if (world->timeelements > 2 || mlh_gated(world))   /* the general form covers the gates */
    return mlh_logp_perpop_sky(world, L, a);
  for (i = 0; i < L->n; i++)
    {
      const mlh_event *e = &L->ev[i];
      const long *kb = L->k + i * numpop;
      const long *ka = (i + 1 < L->n) ? L->k + (i + 1) * numpop : NULL;
      x = -1;
      if ((e->type == 'c' || e->type == 'm') && !MLH_IN (e->below))
        {
          x = e->below;
          a[x] = e->age;
        }
      else if (e->type == 'c' || e->type == 'm')
        {
          double alpha, dt, lam, rate, g;
          x = e->below;
          alpha = mlh_alpha(world, x);
          dt = e->age - a[x];
          lam = mlh_lambda(world, x, kb[x]);
          rate = (e->type == 'c') ? mlh_pairrate(world, x)
            : mlh_migrate(world, e->above, x);
          g = mlh_growth(world, x);
          /* f(dt) * rate / lam */
          if (g != 0.0 && kb[x] > 1)
            {           /* coalescence part of the rate grows as exp(g t) */
              double A = kb[x] * (kb[x] - 1) * mlh_pairrate(world, x) / 2.0;
              double B = kb[x] * mlh_migtotal(world, x);
              double lle = mlh_lse(log(A) + g * e->age, mlh_log(B));
              double lrate = mlh_log(rate) + ((e->type == 'c') ? g * e->age : 0.0);
              logp += (lrate == -HUGE_VAL) ? MLH_LOG0
                : mlh_logf_u(mlh_lu_scaled(world, A, B, g, alpha, a[x], e->age),
                             mlh_lograte(world, lle, alpha), alpha) - lle + lrate;
            }
          else if (alpha >= 1.0)
            logp += log(rate) - lam * dt;
          else
            {           /* f(dt) rate / lam, f the density of the scaled clock */
              const double lams = mlh_rate(world, lam, alpha);
              logp += (dt <= 0.0) ? MLH_LOG0 : (alpha - 1.0) * log(dt) + log(lams / lam)
                + creal(mittag_leffler(alpha, alpha, -lams * pow(dt, alpha))) + log(rate);
            }
          a[x] = e->age;
        }
      for (pop = MLH_FROM; pop < MLH_TO (numpop); pop++)
        {
          if (pop == x || (ka != NULL && ka[pop] == kb[pop]) || (ka == NULL && kb[pop] == 0))
            continue;
          if (ka != NULL && MLH_IN (pop))   /* censored: k[pop] changed by another population's event */
            {
              const double g = mlh_growth(world, pop);
              if (g != 0.0 && kb[pop] > 1)
                logp += mlh_logS_u(mlh_lu_scaled(world, kb[pop] * (kb[pop] - 1) * mlh_pairrate(world, pop) / 2.0,
                                                kb[pop] * mlh_migtotal(world, pop), g,
                                                mlh_alpha(world, pop), a[pop], e->age),
                                   mlh_alpha(world, pop));
              else
                logp += mlh_logS(mlh_rate(world, mlh_lambda(world, pop, kb[pop]), mlh_alpha(world, pop)),
                                 mlh_alpha(world, pop), e->age - a[pop]);
            }
          a[pop] = e->age;
        }
    }
  return logp;
}

/* ---- spells of the current genealogy for the joint combination
   (joint_ml.c): the same traversal as mlh_logp_perpop() without skyline
   segments. Each spell is JML_SPW (3) doubles: an integer code
   ((k * numpop + pop) * (numpop + 2) + kind), kind 0 censored, 1
   coalescence, 2 + j migration of a lineage of pop to j (backwards), its
   length dt and its start (the age where it begins; with growth the
   coalescence rate depends on it). Spells are sorted by population
   (stable). ---- */
long mlh_spells(world_fmt *world, double **buf, long *alloc)
{
  static mlh_list L;
  const long numpop = world->numpop;
  const double np2 = (double) (numpop + 2);
  double *a = (double *) mycalloc((size_t) numpop, sizeof(double));
  long i, pop, x, n = 0, q, pass;
  double *tmp;
  mlh_from_tl(&L, world->treetimes, -1.0, numpop);
  for (pop = 0; pop < numpop; pop++)
    a[pop] = (L.n > 0) ? L.ev[0].age : 0.0;
  tmp = (double *) mycalloc((size_t) (JML_SPW * 2 * (L.n + 1) * (numpop + 1)), sizeof(double));
  for (i = 0; i < L.n; i++)
    {
      const mlh_event *e = &L.ev[i];
      const long *kb = L.k + i * numpop;
      const long *ka = (i + 1 < L.n) ? L.k + (i + 1) * numpop : NULL;
      x = -1;
      if (e->type == 'c' || e->type == 'm')
        {
          const long kind = (e->type == 'c') ? 1 : 2 + e->above;
          x = e->below;
          tmp[JML_SPW * n] = ((double) kb[x] * numpop + x) * np2 + kind;
          tmp[JML_SPW * n + 1] = e->age - a[x];
          tmp[JML_SPW * n + 2] = a[x];
          n++;
          a[x] = e->age;
        }
      for (pop = 0; pop < numpop; pop++)
        {
          if (pop == x || (ka != NULL && ka[pop] == kb[pop]) || (ka == NULL && kb[pop] == 0))
            continue;
          if (ka != NULL && kb[pop] > 0)   /* censored */
            {
              tmp[JML_SPW * n] = ((double) kb[pop] * numpop + pop) * np2;
              tmp[JML_SPW * n + 1] = e->age - a[pop];
              tmp[JML_SPW * n + 2] = a[pop];
              n++;
            }
          a[pop] = e->age;
        }
    }
  if (*alloc < JML_SPW * n)
    {
      *alloc = JML_SPW * n + 64;
      *buf = (double *) myrealloc(*buf, (size_t) *alloc * sizeof(double));
    }
  q = 0;
  for (pass = 0; pass < numpop; pass++)
    for (i = 0; i < n; i++)
      if (((long) (tmp[JML_SPW * i] / np2)) % numpop == pass)
        {
          memcpy(*buf + JML_SPW * q, tmp + JML_SPW * i, JML_SPW * sizeof(double));
          q++;
        }
  myfree(tmp);
  myfree(a);
  return n;
}

/* ---- events of the current genealogy for sharp splits in the joint
   combination (joint_combine.c, 6.1.120): the spells there depend on where
   the crossings sit, so the events travel too and the joint rebuilds the
   spells with every crossing of a split at its time. Records of JML_SPW
   doubles appended at record index 'at' of *buf: a header (number of
   events, age of the first event, its lineage counts: count of population p
   times 2^(17 p)), then per event its age, code ((type * numpop + below) *
   numpop + above, type 0 tip/other, 1 coalescence, 2 migration, 3 split)
   and its change of the lineage counts (change of population p + 512,
   times 1024^p; the last event, the root, has none). Returns the number of
   records. ---- */
long mlh_events(world_fmt *world, double **buf, long *alloc, long at)
{
  static mlh_list L;
  const long numpop = world->numpop;
  long i, p, need;
  mlh_from_tl(&L, world->treetimes, -1.0, numpop);
  need = JML_SPW * (at + 1 + L.n);
  if (*alloc < need)
    {
      *alloc = need + 64;
      *buf = (double *) myrealloc(*buf, (size_t) *alloc * sizeof(double));
    }
  double *h = *buf + JML_SPW * at;
  double kc = 0.0;
  for (p = 0; p < numpop; p++)
    kc += (double) (L.n > 0 ? L.k[p] : 0) * ldexp(1.0, (int) (17 * p));
  h[0] = (double) L.n;
  h[1] = L.n > 0 ? L.ev[0].age : 0.0;
  h[2] = kc;
  for (i = 0; i < L.n; i++)
    {
      const mlh_event *e = &L.ev[i];
      double *r = h + JML_SPW * (1 + i);
      const long type = e->type == 'c' ? 1 : (e->type == 'm' ? 2 : (e->type == 'd' ? 3 : 0));
      double dc = 0.0;
      r[0] = e->age;
      r[1] = (double) ((type * numpop + e->below) * numpop + e->above);
      if (i + 1 < L.n)
        for (p = 0; p < numpop; p++)
          dc += (double) (L.k[(i + 1) * numpop + p] - L.k[i * numpop + p] + 512) * ldexp(1.0, (int) (10 * p));
      r[2] = dc;
    }
  return 1 + L.n;
}

/* log p(G|params) from the spells with the run's own Mittag-Leffler
   functions: equals mlh_probg_treetimes() (a check of the spells; with
   growth as mlh_logp_perpop(), from the spell's start) */
double mlh_spells_logp(world_fmt *world, const double *sp, long n)
{
  const long numpop = world->numpop;
  const long np2 = numpop + 2;
  double logp = 0.0;
  long i;
  for (i = 0; i < n; i++)
    {
      const long code = (long) sp[JML_SPW * i];
      const long kind = code % np2;
      const long pop = (code / np2) % numpop;
      const long k = (code / np2) / numpop;
      const double dt = sp[JML_SPW * i + 1], a0 = sp[JML_SPW * i + 2];
      const double alpha = mlh_alpha(world, pop);
      const double lam = mlh_lambda(world, pop, k);
      const double g = mlh_growth(world, pop);
      if (world->timeelements > 2 || mlh_gated(world))
        {   /* skyline=PARAM segments or gated routes: as mlh_logp_perpop_sky() */
          const double age = a0 + dt;
          const long sb = mlh_seg(world, age);
          const double A = (k > 1) ? k * (k - 1) * mlh_pairrate_s(world, pop, sb) / 2.0 : 0.0;
          const double B = k * (mlh_gated(world) ? mlh_migtotal_at(world, pop, sb, age) : mlh_migtotal_s(world, pop, sb));
          if (kind >= 2 && mlh_gated(world) && age > mlh_route_gate(world, m2mmm(kind - 2, pop, numpop)))
            {
              logp += (double) -HUGE;
              continue;
            }
          const double gt = (g != 0.0) ? g * (age - mlh_gstart(world, pop, sb)) : 0.0;
          const double u = mlh_lu_spell(world, pop, k, a0, age);
          if (kind == 0)
            logp += mlh_logS_u(u, alpha);
          else
            {
              const double lle = (g == 0.0) ? mlh_log(A + B) : mlh_lse(mlh_log(A) + gt, mlh_log(B));
              const double lrate = (kind == 1) ? mlh_log(mlh_pairrate_s(world, pop, sb)) + gt
                : mlh_log(mlh_migrate_s(world, kind - 2, pop, sb));
              logp += (lle == -HUGE_VAL || lrate == -HUGE_VAL) ? MLH_LOG0
                : mlh_logf_u(u, mlh_lograte(world, lle, alpha), alpha) - lle + lrate;
            }
          continue;
        }
      if (g != 0.0 && k > 1)
        {
          const double A = k * (k - 1) * mlh_pairrate(world, pop) / 2.0, B = k * mlh_migtotal(world, pop);
          const double u = mlh_lu_scaled(world, A, B, g, alpha, a0, a0 + dt);
          if (kind == 0)
            logp += mlh_logS_u(u, alpha);
          else
            {
              const double lle = mlh_lse(log(A) + g * (a0 + dt), mlh_log(B));
              const double lrate = (kind == 1) ? mlh_log(mlh_pairrate(world, pop)) + g * (a0 + dt)
                : mlh_log(mlh_migrate(world, kind - 2, pop));
              logp += (lrate == -HUGE_VAL) ? MLH_LOG0
                : mlh_logf_u(u, mlh_lograte(world, lle, alpha), alpha) - lle + lrate;
            }
          continue;
        }
      if (kind == 0)
        logp += mlh_logS(mlh_rate(world, lam, alpha), alpha, dt);
      else
        {
          const double rate = (kind == 1) ? mlh_pairrate(world, pop) : mlh_migrate(world, kind - 2, pop);
          logp += mlh_logf(mlh_rate(world, lam, alpha), alpha, dt) - log(lam) + log(rate);
        }
    }
  return logp;
}

/* spell starts of all populations at time s, from a timelist whose events
   at or below s are those of the tree (R or G); pop 'atpop' has an event at
   s itself (the origin) */
static void mlh_spellstarts(timelist_fmt *tv, double s, long numpop, long atpop,
                            double *a)
{
  long i, pop;
  for (pop = 0; pop < numpop; pop++)
    a[pop] = 0.0;
  for (i = 0; i + 1 <= tv->T - 2 && tv->tl[i].age < s; i++)
    for (pop = 0; pop < numpop; pop++)
      if (tv->tl[i + 1].lineages[pop] != tv->tl[i].lineages[pop])
        a[pop] = tv->tl[i].age;
  if (atpop >= 0)
    a[atpop] = s;
}

/* number of events (coalescences and migrations) of the current tree; each
   contributes one event factor to mlh_logp_perpop() */
long mlh_count_events(world_fmt *world)
{
  return mlh_count_events_above(world, -1.0);
}

/* the same for the events older than t0 (the scaler with tip dates) */
long mlh_count_events_above(world_fmt *world, double t0)
{
  timelist_fmt *tv = world->treetimes;
  long i, n = 0;
  for (i = 0; i <= tv->T - 2; i++)
    if (mlh_type(tv->tl[i].eventnode->type) != 't' && tv->tl[i].age > t0)
      n++;
  return n;
}

/* skyline=PARAM: until 7.0.101 / 6.1.77 the density was zero where a
   segment value (parameter x multiplier) left the parameter's prior range;
   that truncated the joint prior (without data Theta and M came out below
   their prior means). The multipliers stay limited to exp(+-SKYLINE_HISTMAX)
   by the multiplier move. */

/* probg_treetimes() for Mittag-Leffler runs within mlh_supported() */
/* test switches read once (getenv was ~1% of a skyline run) */
static int mlh_env(int *v, const char *name)
{
  if (*v < 0)
    *v = getenv(name) != NULL;
  return *v;
}

/* The density in parts (as probg_parts() for the standard coalescent): the
   Mittag-Leffler clocks of each population and the waits and crossings of
   each split are kept with everything they were computed from, and only a
   part whose tree or parameters differ is computed again (2026-12-30: a new
   Theta or alpha touches one population of 11). MIGRATE_PGCHECK=1 compares
   every value with the full density. */
typedef struct
{
  long numpop, ns, nkey;
  mlh_list L;             /* the events the parts belong to */
  double start;
  boolean tree;
  double *key;            /* numpop x nkey: the parameters of each population's part */
  double *v, *div;        /* the parts of the populations and splits */
  boolean *ok, *dok;
  double *dkey;           /* ns x 4: mean, spread, bounds */
  double *buf, *a;
} mlh_cache;

void mlh_parts_free(world_fmt *world)
{
  mlh_cache *c = (mlh_cache *) world->mlhcache;
  if (c == NULL)
    return;
  myfree(c->L.ev);
  myfree(c->L.k);
  myfree(c->key);
  myfree(c->v);
  myfree(c->div);
  myfree(c->ok);
  myfree(c->dok);
  myfree(c->dkey);
  myfree(c->buf);
  myfree(c->a);
  myfree(c);
  world->mlhcache = NULL;
}

/* the next event of L at or after i that concerns pop: its lineage number
   changes, or the end of the list with lineages in it; L->n: none */
static long mlh_pop_next(const mlh_list *L, long i, long pop)
{
  for (; i < L->n; i++)
    {
      const long k = L->k[i * L->numpop + pop];
      if (i + 1 < L->n ? L->k[(i + 1) * L->numpop + pop] != k : k != 0)
        return i;
      if (L->ev[i].below == pop && L->ev[i].type != 't')
        return i;
    }
  return L->n;
}

/* the leading events that are the same in both lists for every population;
   -1: the lists are the same */
static long mlh_same_start(const mlh_list *A, const mlh_list *B)
{
  const size_t w = (size_t) A->numpop * sizeof(long);
  long i;
  for (i = 0; i < A->n && i < B->n; i++)
    {
      const mlh_event *a = &A->ev[i], *b = &B->ev[i];
      if (a->age != b->age || a->type != b->type || a->below != b->below || a->above != b->above
          || memcmp(A->k + i * A->numpop, B->k + i * B->numpop, w) != 0)
        break;
    }
  return (i == A->n && i == B->n) ? -1 : i;
}

/* has pop the same history in both lists? Then its terms are the same.
   start: from mlh_same_start(); the event before it is looked at again,
   since a change of k is seen from the next event's numbers */
static boolean mlh_pop_same(const mlh_list *A, const mlh_list *B, long pop, long start)
{
  long i, j;
  if (start < 0)
    return TRUE;
  i = j = (start > 0) ? start - 1 : 0;
  for (;; i++, j++)
    {
      i = mlh_pop_next(A, i, pop);
      j = mlh_pop_next(B, j, pop);
      if (i >= A->n || j >= B->n)
        return i >= A->n && j >= B->n;
      const mlh_event *a = &A->ev[i], *b = &B->ev[j];
      const boolean ia = a->below == pop && a->type != 't', ib = b->below == pop && b->type != 't';
      if (a->age != b->age || ia != ib || A->k[i * A->numpop + pop] != B->k[j * B->numpop + pop])
        return FALSE;
      if (ia && (a->type != b->type || (a->type != 'c' && a->above != b->above)))
        return FALSE;
    }
}

/* everything the clocks of pop depend on apart from the tree */
static long mlh_popkey(world_fmt *world, long pop, boolean gated, double *key)
{
  const long nseg = world->timeelements > 2 ? world->timeelements - 1 : 0;
  long i, sg, n = 0;
  key[n++] = mlh_alpha(world, pop);
  key[n++] = mlh_growth(world, pop);
  key[n++] = world->options->mu_rates[world->locus];
  key[n++] = world->options->inheritance_scalars[world->locus];
  key[n++] = (double) world->locus;
  key[n++] = world->param0[pop];
  for (sg = 0; sg < nseg; sg++)
    {
      key[n++] = world->times[sg];
      key[n++] = world->timek[sg * world->numpop2 + pop];
    }
  for (i = world->mstart[pop]; i < world->mend[pop]; i++)
    {
      key[n++] = world->param0[i];
      if (gated)
        key[n++] = mlh_route_gate(world, i);
      for (sg = 0; sg < nseg; sg++)
        key[n++] = world->timek[sg * world->numpop2 + i];
    }
  return n;
}

/* the waits and crossings of split i */
static double mlh_div_split(world_fmt *world, const mlh_list *L, long i, double start)
{
  species_fmt *sp = &world->species_model[i];
  const double mu = world->param0[sp->paramindex_mu], sigma = world->param0[sp->paramindex_sigma];
  double v = 0.0, t0 = start;
  long q;
  for (q = 0; q < L->n; q++)
    {
      const mlh_event *e = &L->ev[q];
      const long k = L->k[q * L->numpop + sp->to];
      if (k > 0 && e->age > t0)
        v += (double) k * (*log_prob_wait_speciate)(t0, e->age, mu, sigma, sp);
      if (e->type == 'd' && e->below == sp->to && e->above == sp->from)
        v += (*log_point_prob_speciate)(e->age, mu, sigma, sp);
      t0 = e->age;
    }
  return v;
}

static double mlh_logp_full(world_fmt *world, const mlh_list *L, double start)
{
  double *a = (double *) mycalloc((size_t) world->numpop, sizeof(double));
  double lp;
  long p;
  for (p = 0; p < world->numpop; p++)
    a[p] = start;
  lp = mlh_logp_perpop(world, L, a) + mlh_div_logp(world, L, start);
  myfree(a);
  return lp;
}

static int mlh_partcheck = -1;

static double mlh_logp_parts(world_fmt *world, const mlh_list *L, double start)
{
  const long np = world->numpop, ns = world->has_speciation ? world->species_model_size : 0;
  const boolean gated = mlh_gated(world);
  mlh_cache *c = (mlh_cache *) world->mlhcache;
  double sum = 0.0;
  long i, p, q;
  if (mlh_partcheck < 0)
    mlh_partcheck = getenv("MIGRATE_PGCHECK") != NULL ? 1 : getenv("MIGRATE_MLH_NOPARTS") != NULL ? 2 : 0;
  if (mlh_partcheck == 2 || L->n == 0)
    return mlh_logp_full(world, L, start);
  for (p = 0; p < ns; p++)
    for (q = 0; q < p; q++)
      if (world->species_model[p].from == world->species_model[q].from
          && world->species_model[p].to == world->species_model[q].to)
        return mlh_logp_full(world, L, start);
  if (c != NULL && (c->numpop != np || c->ns != ns))
    {
      mlh_parts_free(world);
      c = NULL;
    }
  if (c == NULL)
    {
      const size_t n = (size_t) np;
      c = (mlh_cache *) mycalloc(1, sizeof(mlh_cache));
      c->numpop = np;
      c->ns = ns;
      c->nkey = 6 + 2 * (world->timeelements + 1) + np * (2 + world->timeelements);
      c->key = (double *) mycalloc(n * (size_t) c->nkey, sizeof(double));
      c->buf = (double *) mycalloc((size_t) c->nkey, sizeof(double));
      c->a = (double *) mycalloc(n, sizeof(double));
      c->v = (double *) mycalloc(n, sizeof(double));
      c->ok = (boolean *) mycalloc(n, sizeof(boolean));
      c->div = (double *) mycalloc((size_t) ns + 1, sizeof(double));
      c->dok = (boolean *) mycalloc((size_t) ns + 1, sizeof(boolean));
      c->dkey = (double *) mycalloc((size_t) (4 * ns) + 1, sizeof(double));
      world->mlhcache = c;
    }
  /* the tree: only the populations whose history changed */
  const long from = c->tree ? mlh_same_start(&c->L, L) : 0;
  for (p = 0; p < np; p++)
    if (!c->tree || c->start != start || !mlh_pop_same(&c->L, L, p, from))
      {
        c->ok[p] = FALSE;
        for (i = 0; i < ns; i++)
          if (world->species_model[i].to == p)
            c->dok[i] = FALSE;
      }
  if (from >= 0)
    {
      mlh_reserve(&c->L, L->n, np);
      c->L.n = L->n;
      c->L.rootpop = L->rootpop;
      memcpy(c->L.ev, L->ev, (size_t) L->n * sizeof(mlh_event));
      memcpy(c->L.k, L->k, (size_t) (L->n * np) * sizeof(long));
    }
  c->start = start;
  c->tree = TRUE;
  for (p = 0; p < np; p++)
    {
      const long n = mlh_popkey(world, p, gated, c->buf);
      double *key = c->key + p * c->nkey;
      if (!c->ok[p] || memcmp(key, c->buf, (size_t) n * sizeof(double)) != 0)
        {
          for (q = 0; q < np; q++)
            c->a[q] = start;
          mlh_one = p;
          c->v[p] = mlh_logp_perpop(world, L, c->a);
          mlh_one = -1;
          memcpy(key, c->buf, (size_t) n * sizeof(double));
          c->ok[p] = TRUE;
        }
      sum += c->v[p];
    }
  for (i = 0; i < ns; i++)
    {
      const species_fmt *sp = &world->species_model[i];
      const double k[4] = { world->param0[sp->paramindex_mu], world->param0[sp->paramindex_sigma], sp->min, sp->max };
      if (!c->dok[i] || memcmp(c->dkey + 4 * i, k, sizeof(k)) != 0)
        {
          c->div[i] = mlh_div_split(world, L, i, start);
          memcpy(c->dkey + 4 * i, k, sizeof(k));
          c->dok[i] = TRUE;
        }
      sum += c->div[i];
    }
  for (q = 0; q < L->n && ns > 0; q++)   /* a crossing without a split */
    if (L->ev[q].type == 'd')
      {
        for (i = 0; i < ns; i++)
          if (world->species_model[i].to == L->ev[q].below && world->species_model[i].from == L->ev[q].above)
            break;
        if (i == ns)
          return mlh_logp_full(world, L, start);
      }
  if (!(fabs(sum) < 1e30))   /* an impossible state: terms of -HUGE (3.4e38), one per interval */
    return mlh_logp_full(world, L, start);
  if (mlh_partcheck == 1)
    {
      static double worst = 0.0;
      static long n = 0;
      const double full = mlh_logp_full(world, L, start), d = fabs(sum - full) / (1.0 + fabs(full));
      n++;
      if (d > worst || n % 100000 == 0)
        {
          worst = MAX(worst, d);
          fprintf(stderr, "PGCHECK ML %ld densities: largest relative difference %g (%.17g, full %.17g)\n", n, worst, sum, full);
        }
    }
  return sum;
}

double mlh_probg_treetimes(world_fmt *world)
{
  static int env_gatecheck = -1, env_restartcheck = -1, env_a1check = -1, env_infcheck = -1;
  static mlh_list L;
  static double *a = NULL;
  static long aalloc = 0;
  const long numpop = world->numpop;
  long pop;
  if (aalloc < numpop)
    {
      a = (double *) myrealloc(a, (size_t) numpop * sizeof(double));
      aalloc = numpop;
    }
  mlh_from_tl(&L, world->treetimes, -1.0, numpop);
  for (pop = 0; pop < numpop; pop++)
    a[pop] = (L.n > 0) ? L.ev[0].age : 0.0;
#ifdef MIGRATE_MLH_VERIFY
  {
    static double worst = 0.0;
    boolean alpha1 = TRUE;
    const double a0 = a[0];
    double pp = mlh_logp_perpop(world, &L, a) + mlh_div_logp(world, &L, a0);
    double pi = mlh_logp_list(world, &L, a0);
    for (pop = 0; pop < numpop; pop++)
      if (mlh_alpha(world, pop) < 1.0)
        alpha1 = FALSE;
    if ((numpop == 1 || alpha1) && !world->has_growth && !world->has_speciation && fabs(pp - pi) > worst)
      {
        worst = fabs(pp - pi);
        fprintf(stderr, "MLHVERIFY probg per-pop vs interval density: worst |diff| = %g (logp %g)\n",
                worst, pp);
      }
    return pp;
  }
#else
  {
    const double a0 = a[0];
    if (mlh_env(&env_gatecheck, "MIGRATE_MLH_GATECHECK") && world->timeelements > 2 && !world->has_mlalpha)
      {   /* with every skyline multiplier at 1 the segment density must equal
             probg_treetimes_local() (gated migration included) */
        static double worst = 0.0;
        const long nk = (world->timeelements - 1) * world->numpop2;
        double *keep = (double *) mycalloc((size_t) nk, sizeof(double));
        double *b = (double *) mycalloc((size_t) numpop, sizeof(double));
        long q;
        memcpy(keep, world->timek, sizeof(double) * (size_t) nk);
        for (q = 0; q < nk; q++)
          world->timek[q] = 1.0;
        for (pop = 0; pop < numpop; pop++)
          b[pop] = a[pop];
        const double x1 = mlh_logp_perpop(world, &L, b) + mlh_div_logp(world, &L, a0);
        const long te = world->timeelements;
        world->timeelements = 2;   /* the standard density */
        const double x2 = probg_treetimes_local(world, world->treetimes);
        world->timeelements = te;
        memcpy(world->timek, keep, sizeof(double) * (size_t) nk);
        if (fabs(x1 - x2) > worst)
          {
            worst = fabs(x1 - x2);
            fprintf(stderr, "MLH_GATECHECK segments (multipliers 1) vs probg_treetimes_local: worst |diff| = %g (logp %g)\n",
                    worst, x2);
          }
        myfree(keep);
        myfree(b);
      }
    if (mlh_env(&env_restartcheck, "MIGRATE_MLH_RESTARTCHECK") && world->timeelements > 2 && world->has_growth)
      {   /* restarted growth with tau_s equals continuous growth with
             tau_s exp(g t_s) */
        static double worst = 0.0;
        const long nk = (world->timeelements - 1) * world->numpop2;
        double *keep = (double *) mycalloc((size_t) nk, sizeof(double));
        double *b = (double *) mycalloc((size_t) numpop, sizeof(double));
        long sg;
        for (pop = 0; pop < numpop; pop++)
          b[pop] = a[pop];
        const double x1 = mlh_logp_perpop(world, &L, b);
        memcpy(keep, world->timek, sizeof(double) * (size_t) nk);
        for (sg = 1; sg < world->timeelements - 1; sg++)
          for (pop = 0; pop < numpop; pop++)
            world->timek[sg * world->numpop2 + pop] *= exp(mlh_growth(world, pop) * mlh_gstart(world, pop, sg));
        mlh_norestart = TRUE;
        for (pop = 0; pop < numpop; pop++)
          b[pop] = a[pop];
        const double x2 = mlh_logp_perpop(world, &L, b);
        mlh_norestart = FALSE;
        memcpy(world->timek, keep, sizeof(double) * (size_t) nk);
        if (fabs(x1 - x2) / (1.0 + fabs(x1)) > worst)
          {
            worst = fabs(x1 - x2) / (1.0 + fabs(x1));
            fprintf(stderr, "MLH_RESTARTCHECK restart vs rescaled continuous: worst relative |diff| = %g (logp %g, diff %g)\n",
                    worst, x1, x1 - x2);
          }
        myfree(keep);
        myfree(b);
      }
    {
      const double lp = mlh_logp_parts(world, &L, a0);
      if (mlh_env(&env_a1check, "MIGRATE_MLH_A1CHECK") && world->timeelements <= 2)
        {   /* every alpha 1: the density must equal probg_treetimes_local(),
               which has no skyline segments (with segments use
               MIGRATE_MLH_GATECHECK, which sets the multipliers to 1) */
          static long nchk = 0;
          static double worst = 0.0;
          boolean all1 = TRUE;
          for (pop = 0; pop < numpop; pop++)
            if (mlh_alpha(world, pop) < 1.0)
              all1 = FALSE;
          if (all1)
            {
              const double x2 = probg_treetimes_local(world, world->treetimes);
              nchk++;
              if (fabs(lp - x2) > worst)
                {
                  worst = fabs(lp - x2);
                  fprintf(stderr, "MLH_A1CHECK %ld: mlh %.10g local %.10g diff %g (g %g)\n",
                          nchk, lp, x2, lp - x2, mlh_growth(world, 0));
                }
            }
        }
      if (!isfinite(lp) && mlh_env(&env_infcheck, "MIGRATE_MLH_INFCHECK"))
        {
          static long shown = 0;
          long i;
          if (shown++ < 3)
            {
              fprintf(stderr, "MLH_INFCHECK logp %g locus %ld, %ld events:\n", lp, world->locus, L.n);
              for (i = 0; i < L.n; i++)
                fprintf(stderr, "  %c %ld->%ld age %.17g dt %.3g\n", L.ev[i].type, L.ev[i].below,
                        L.ev[i].above, L.ev[i].age, i > 0 ? L.ev[i].age - L.ev[i - 1].age : 0.0);
            }
        }
      return lp;
    }
  }
#endif
}

/* population of a path just below time t */
static long mlh_pathpop(const mlh_path *P, double t)
{
  long j, pop = P->startpop;
  for (j = 0; j < P->n && P->mig[j].time < t; j++)
    pop = P->mig[j].from;
  return pop;
}

/* G = background B (above s) + moving path P coalescing at P->end;
   B already holds the root lineage's events (drops and additions applied);
   beyond the last event of B only the root lineage remains */
static void mlh_merge(mlh_list *G, const mlh_list *B, const mlh_path *P,
                      long numpop)
{
  long ib = 0, im = 0, pop;
  long *k = (long *) mycalloc(numpop, sizeof(long));
  const long rootpop = B->rootpop;
  boolean done = FALSE;
  G->n = 0;
  mlh_reserve(G, B->n + P->n + 2, numpop);
  for (;;)
    {
      const double tb = (ib < B->n) ? B->ev[ib].age : (double) HUGE;
      const double tm = done ? (double) HUGE : ((im < P->n) ? P->mig[im].time : P->end);
      if (ib >= B->n && done)
        break;
      if (tm < tb)
        {                               /* event of the moving lineage */
          if (ib < B->n)
            memcpy(k, B->k + ib * numpop, (size_t) numpop * sizeof(long));
          else
            {
              memset(k, 0, (size_t) numpop * sizeof(long));
              k[rootpop] = 1;
            }
          pop = mlh_pathpop(P, tm);
          k[pop] += 1;
          if (im < P->n)
            {
              mlh_push(G, tm, P->mig[im].event == 'd' ? 'd' : 'm',
                       P->mig[im].to, P->mig[im].from, k);
              im++;
            }
          else
            {
              mlh_push(G, tm, 'c', pop, pop, k);
              done = TRUE;
            }
          continue;
        }
      memcpy(k, B->k + ib * numpop, (size_t) numpop * sizeof(long));
      if (!done)
        k[mlh_pathpop(P, tb)] += 1;
      mlh_push(G, tb, B->ev[ib].type, B->ev[ib].below, B->ev[ib].above, k);
      ib++;
    }
  myfree(k);
}

/* ---- proposal density of a path ---- */
/* first entry of B above time t, with newtree_update()'s SMALLEPSILON rule */
static long mlh_first(const mlh_list *B, double t)
{
  long i = 0;
  while (i < B->n && (B->ev[i].age < t || B->ev[i].age - t < SMALLEPSILON))
    i++;
  return i;
}

/* log density of all clocks of a lineage in pop firing 'which' at dt:
   which = -1 coalescence, -2 none (survival only), else a migration to
   population 'which' (backwards) */
static double mlh_clocks_s(world_fmt *world, long pop, long kcoal, long which,
                           double t0, double dt, long seg)
{
  const double alpha = mlh_alpha(world, pop);
  const double lc = (kcoal > 0) ? kcoal * mlh_pairrate_s(world, pop, seg) : 0.0;
  const double g = mlh_growth(world, pop);
  double logq;
  if (g != 0.0 && lc > 0.0)
    {                   /* coalescence rate lc exp(g t) (proposal: time_to_coalescence) */
      double u = mlh_lu_scaled(world, lc, 0.0, g, alpha, t0, t0 + dt);
      if (which == -1)
        logq = mlh_logf_u(u, mlh_lograte(world, log(lc) + g * (t0 + dt), alpha), alpha);
      else
        logq = mlh_logS_u(u, alpha);
    }
  else if (which == -1)
    logq = mlh_logf(mlh_rate(world, lc, alpha), alpha, dt);
  else
    logq = mlh_logS(mlh_rate(world, lc, alpha), alpha, dt);
  if (alpha >= 1.0 && mlh_gated(world))
    {   /* each route only up to its gate (time_to_migration()) */
      if (which >= 0)
        {
          if (t0 + dt > mlh_route_gate(world, m2mmm(which, pop, world->numpop)))
            return (double) -HUGE;
          logq += log(mlh_migrate_s(world, which, pop, seg));
        }
      return logq - mlh_migexp_s(world, pop, seg, t0, t0 + dt);
    }
  if (mlh_gated(world))
    {   /* alpha < 1: every route has its own clock; one whose draw falls
           beyond its gate has no event (time_to_migration()), so it
           survives at most up to the gate */
      const double mu = world->options->mu_rates[world->locus];
      long i;
      for (i = world->mstart[pop]; i < world->mend[pop]; i++)
        {
          long from, to;
          double end, lm;
          if (world->options->custm2[i] == '0')
            continue;
          m2mm(i, world->numpop, &from, &to);
          lm = mlh_rate(world, world->data->geo[i] * migration_M(world, i, pop)
                        * world->timek[seg * world->numpop2 + i] / mu, alpha);
          if (from == which)
            {
              if (t0 + dt > mlh_route_gate(world, i))
                return (double) -HUGE;
              logq += mlh_logf(lm, alpha, dt);
              continue;
            }
          end = mlh_route_gate(world, i) - t0;
          if (end > dt)
            end = dt;
          if (end > 0.0)
            logq += mlh_logS(lm, alpha, end);
        }
      return logq;
    }
  if (mlh_gated(world))
    {   /* alpha < 1: every route has its own clock; one whose draw falls
           beyond its gate has no event (time_to_migration()), so it
           survives at most up to the gate */
      const double mu = world->options->mu_rates[world->locus];
      long i;
      for (i = world->mstart[pop]; i < world->mend[pop]; i++)
        {
          long from, to;
          double end, lm;
          if (world->options->custm2[i] == '0')
            continue;
          m2mm(i, world->numpop, &from, &to);
          lm = mlh_rate(world, world->data->geo[i] * migration_M(world, i, pop)
                        * world->timek[seg * world->numpop2 + i] / mu, alpha);
          if (from == which)
            {
              if (t0 + dt > mlh_route_gate(world, i))
                return (double) -HUGE;
              logq += mlh_logf(lm, alpha, dt);
              continue;
            }
          end = mlh_route_gate(world, i) - t0;
          if (end > dt)
            end = dt;
          if (end > 0.0)
            logq += mlh_logS(lm, alpha, end);
        }
      return logq;
    }
  if (which >= 0)
    {
      double lm = mlh_migrate_s(world, which, pop, seg);
      if (alpha >= 1.0)
        logq += log(lm) - mlh_migtotal_s(world, pop, seg) * dt;
      else
        logq += mlh_logS_mig_s(world, pop, dt, seg) - mlh_logS(mlh_rate(world, lm, alpha), alpha, dt)
          + mlh_logf(mlh_rate(world, lm, alpha), alpha, dt);
    }
  else
    logq += mlh_logS_mig_s(world, pop, dt, seg);
  return logq;
}

/* the same over [t0, t0 + dt] when skyline=PARAM segment boundaries lie
   inside: the proposal redraws all clocks at each boundary */
static double mlh_clocks(world_fmt *world, long pop, long kcoal, long which,
                         double t0, double dt)
{
  double t = t0, logq = 0.0;
  const double end = t0 + dt;
  long s = mlh_seg(world, t0);
  if (world->timeelements <= 2)
    return mlh_clocks_s(world, pop, kcoal, which, t0, dt, 0);
  while (s + 2 < world->timeelements && world->times[s + 1] < end)
    {
      logq += mlh_clocks_s(world, pop, kcoal, -2, t, world->times[s + 1] - t, s);
      t = world->times[s + 1];
      s++;
    }
  return logq + mlh_clocks_s(world, pop, kcoal, which, t, end - t, s);
}

/* one step of a lineage in pop over [t0, t0 + dt]: its ML clocks (kcoal
   partners) and its split clock; it ends in event ev (NULL: survives, a
   coalescence when coal) */
static double mlh_step(world_fmt *world, long pop, long kcoal, const migr_table_fmt *ev,
                       boolean coal, double t0, double dt)
{
  const double w = mlh_div_wait(world, pop, t0, t0 + dt);
  if (coal)
    return mlh_clocks(world, pop, kcoal, -1, t0, dt) + w;
  if (ev == NULL)
    return mlh_clocks(world, pop, kcoal, -2, t0, dt) + w;
  if (ev->event == 'd')
    return mlh_clocks(world, pop, kcoal, -2, t0, dt) + w
      + mlh_div_point(world, pop, ev->from, t0 + dt);
  return mlh_clocks(world, pop, kcoal, ev->from, t0, dt) + w;
}

/* q(P, Q | B, h): moving path P on background B (the residual tree), root
   lineage events Q above the horizon h */
static double mlh_path_logq(world_fmt *world, const mlh_list *B,
                            const mlh_path *P, const migr_table_fmt *Q, long nq,
                            double h)
{
  double age = P->start, e;
  long pop = P->startpop, im = 0, iq = 0, i, kp;
  long p2 = B->rootpop;
  double logq = 0.0;
  /* inside the residual tree: one slice per entry of B */
  for (i = mlh_first(B, P->start); i < B->n; i++)
    {
      const double b = B->ev[i].age;
      for (;;)
        {
          kp = B->k[i * B->numpop + pop];
          e = (im < P->n) ? P->mig[im].time : P->end;
          if (e >= b)
            break;
          if (im < P->n)
            {
              logq += mlh_step(world, pop, kp, &P->mig[im], FALSE, age, e - age);
              pop = P->mig[im].from;
              im++;
              age = e;
              continue;
            }
          if (kp < 1)
            return (double) -HUGE;
          return logq + mlh_step(world, pop, kp, NULL, TRUE, age, e - age) - log((double) kp);
        }
      logq += mlh_step(world, pop, kp, NULL, FALSE, age, b - age);
      age = b;
    }
  /* phase 1: the root lineage waits in p2 up to the horizon */
  while (age < h)
    {
      e = (im < P->n) ? P->mig[im].time : P->end;
      if (e >= h)
        {
          logq += mlh_step(world, pop, pop == p2 ? 1 : 0, NULL, FALSE, age, h - age);
          age = h;
          break;
        }
      if (im < P->n)
        {
          logq += mlh_step(world, pop, pop == p2 ? 1 : 0, &P->mig[im], FALSE, age, e - age);
          pop = P->mig[im].from;
          im++;
          age = e;
          continue;
        }
      if (pop != p2)
        return (double) -HUGE;
      return logq + mlh_step(world, pop, 1, NULL, TRUE, age, e - age);
    }
  if (nq > 0 && Q[0].time < age)
    return (double) -HUGE;   /* the root lineage cannot move below h */
  /* phase 2: both lineages, all clocks restart at every event */
  for (;;)
    {
      double e1 = (im < P->n) ? P->mig[im].time : P->end;
      double e2 = (iq < nq) ? Q[iq].time : (double) HUGE;
      if (e1 < e2)
        {
          logq += mlh_step(world, p2, 0, NULL, FALSE, age, e1 - age);
          if (im < P->n)
            {
              logq += mlh_step(world, pop, pop == p2 ? 1 : 0, &P->mig[im], FALSE, age, e1 - age);
              pop = P->mig[im].from;
              im++;
              age = e1;
              continue;
            }
          if (pop != p2)
            return (double) -HUGE;
          return logq + mlh_step(world, pop, 1, NULL, TRUE, age, e1 - age);
        }
      logq += mlh_step(world, pop, pop == p2 ? 1 : 0, NULL, FALSE, age, e2 - age);
      logq += mlh_step(world, p2, 0, &Q[iq], FALSE, age, e2 - age);
      p2 = Q[iq].from;
      iq++;
      age = e2;
    }
}

/* ---- the move ---- */
static void mlh_push_mig(migr_table_fmt **tab, long *alloc, long n,
                         double time, long from, long to, char event)
{
  if (n >= *alloc)
    {
      *alloc = n + 32;
      *tab = (migr_table_fmt *) myrealloc(*tab, (size_t) *alloc * sizeof(migr_table_fmt));
    }
  (*tab)[n].time = time;
  (*tab)[n].from = from;
  (*tab)[n].to = to;
  (*tab)[n].event = event;
}

/* the per-population density applies to Mittag-Leffler runs and, for any
   alpha, to skyline=PARAM runs (the interval density ignores the segment
   multipliers) */
/* divergence is covered for the normal and exponential split-time
   distributions, untied (d/D) and tied (t/T) splits: every derived
   population waits with its own species model (a tied group shares the
   parameter values) and each split event has the hazard of its pair, as in
   probg_treetimes_local(). The normal "shortcut" scores the split at the
   middle of its interval and is not covered. */
static boolean mlh_div_supported(world_fmt *world)
{
  if (!world->has_speciation)
    return TRUE;
  return world->species_model_dist == NORMAL_DIST || world->species_model_dist == EXP_DIST;
}

boolean mlh_density_applies(world_fmt *world)
{
  return (world->has_mlalpha || world->timeelements > 2) && mlh_div_supported(world);
}

/* runs the Hastings correction covers (skyline=PARAM segments, growth,
   tip dates and normal-distribution divergence are included) */
boolean mlh_supported(world_fmt *world)
{
  return mlh_div_supported(world);
}

/* population of the reassigned tip before an assignment move */
static long mlh_assign_oldpop = -1;

void mlh_set_assignment(long oldpop)
{
  mlh_assign_oldpop = oldpop;
}

/* log of p(G')/p(G) * q(G | G')/q(G' | G) for the proposal that is about to
   be decided in acceptlike(); R is the residual timelist. For an assignment
   move the tip's lineage is not part of R, so the same formula applies with
   the old path starting in the tip's old population (the choice of the
   individual and of the new population is symmetric) */
double mlh_log_correction(world_fmt *world, proposal_fmt *proposal,
                          timelist_fmt *R, boolean assign)
{
  static mlh_list B;
  const long numpop = world->numpop;
  const double s = proposal->origin->tyme;
  const double t_old = proposal->oback->tyme;
  const double t_new = proposal->time;
  long nold = 0, ndrop = 0, i, ctop;
  double top, top2, h_f, h_r;
  mlh_path Pnew, Pold;
  node *p;
  double logp_new, logp_old, logq_new, logq_old;

  mlh_from_tl(&B, R, s, numpop);
  /* the old path: migration nodes on the branch from the origin to oback */
  for (p = proposal->origin->back; p->type == 'm' || p->type == 'd'; p = p->next->back)
    {
      node *pt = showtop(p);
      mlh_push_mig(&mlh_oldmig, &mlh_oldmig_alloc, nold++, pt->tyme, pt->pop, pt->actualpop,
                   p->type == 'd' ? 'd' : 'm');
    }
  Pold.start = Pnew.start = s;
  Pnew.startpop = proposal->origin->pop;
  Pold.startpop = assign ? mlh_assign_oldpop : proposal->origin->pop;
  Pold.n = nold;
  Pold.mig = mlh_oldmig;
  Pold.end = t_old;
  Pnew.n = proposal->migr_table_counter;
  Pnew.mig = proposal->migr_table;
  Pnew.end = t_new;

  top = (B.n > 0) ? B.ev[B.n - 1].age : s;
  h_f = (t_old > top) ? t_old : top;

  /* G: R plus the old path */
  mlh_merge(&mlh_Gold, &B, &Pold, numpop);

  /* D: a tree has no migration nodes above its top coalescence, so the
     root lineage's events of R above max(t_new, top coalescence of R) are
     removed */
  ctop = B.n - 1;
  while (ctop >= 0 && (B.ev[ctop].type == 'm' || B.ev[ctop].type == 'd'))
    ctop--;
  mlh_R2.n = 0;
  mlh_reserve(&mlh_R2, B.n + proposal->migr_table_counter2 + 1, numpop);
  mlh_R2.rootpop = B.rootpop;
  for (i = 0; i < B.n; i++)
    {
      if (i > ctop && B.ev[i].age > t_new)
        {
          if (ndrop == 0)
            mlh_R2.rootpop = B.ev[i].below;
          mlh_push_mig(&mlh_dropped, &mlh_dropped_alloc, ndrop++,
                       B.ev[i].age, B.ev[i].above, B.ev[i].below, B.ev[i].type);
        }
      else
        mlh_push(&mlh_R2, B.ev[i].age, B.ev[i].type, B.ev[i].below,
                 B.ev[i].above, B.k + i * numpop);
    }
  /* P2: the root lineage's new migrations above the horizon */
  {
    long *k = (long *) mycalloc(numpop, sizeof(long));
    for (i = 0; i < proposal->migr_table_counter2; i++)
      {
        memset(k, 0, (size_t) numpop * sizeof(long));
        k[proposal->migr_table2[i].to] = 1;
        mlh_push(&mlh_R2, proposal->migr_table2[i].time,
                 proposal->migr_table2[i].event == 'd' ? 'd' : 'm',
                 proposal->migr_table2[i].to, proposal->migr_table2[i].from, k);
        mlh_R2.rootpop = proposal->migr_table2[i].from;
      }
    myfree(k);
  }
  /* G': R' plus the new path */
  mlh_merge(&mlh_Gnew, &mlh_R2, &Pnew, numpop);

  top2 = (mlh_R2.n > 0) ? mlh_R2.ev[mlh_R2.n - 1].age : s;
  h_r = (t_new > top2) ? t_new : top2;

  /* spells open at s started below s and are the same in G and G' (the
     tip of an assignment move lies at time 0, where all spells start) */
  {
    static double *a = NULL, *b = NULL;
    static boolean *in = NULL;
    static long aalloc = 0;
    long pop;
    if (aalloc < numpop)
      {
        a = (double *) myrealloc(a, (size_t) numpop * sizeof(double));
        b = (double *) myrealloc(b, (size_t) numpop * sizeof(double));
        in = (boolean *) myrealloc(in, (size_t) numpop * sizeof(boolean));
        aalloc = numpop;
      }
    if (mlh_partcheck < 0)
      mlh_partcheck = getenv("MIGRATE_PGCHECK") != NULL ? 1 : getenv("MIGRATE_MLH_NOPARTS") != NULL ? 2 : 0;
    mlh_spellstarts(R, s, numpop, Pold.startpop, a);
    mlh_spellstarts(R, s, numpop, Pnew.startpop, b);
    double fo = 0.0, fn = 0.0;
    if (mlh_partcheck == 1)
      {
        double *t = (double *) mycalloc((size_t) numpop, sizeof(double));
        memcpy(t, a, (size_t) numpop * sizeof(double));
        fo = mlh_logp_perpop(world, &mlh_Gold, t) + mlh_div_logp(world, &mlh_Gold, s);
        memcpy(t, b, (size_t) numpop * sizeof(double));
        fn = mlh_logp_perpop(world, &mlh_Gnew, t) + mlh_div_logp(world, &mlh_Gnew, s);
        myfree(t);
      }
    /* a population with the same history in G and G' cancels */
    const long from = mlh_same_start(&mlh_Gold, &mlh_Gnew);
    for (pop = 0; pop < numpop; pop++)
      in[pop] = mlh_partcheck == 2 || a[pop] != b[pop] || !mlh_pop_same(&mlh_Gold, &mlh_Gnew, pop, from);
    mlh_mask = in;
    logp_old = mlh_logp_perpop(world, &mlh_Gold, a) + mlh_div_logp(world, &mlh_Gold, s);
    logp_new = mlh_logp_perpop(world, &mlh_Gnew, b) + mlh_div_logp(world, &mlh_Gnew, s);
    mlh_mask = NULL;
    if (mlh_partcheck == 1 && fabs(fo) < 1e30 && fabs(fn) < 1e30)
      {
        static double worst = 0.0;
        static long n = 0;
        const double d = fabs((fn - fo) - (logp_new - logp_old)) / (1.0 + fabs(fo));
        n++;
        if (d > worst || n % 100000 == 0)
          {
            worst = MAX(worst, d);
            fprintf(stderr, "PGCHECK ML %ld tree moves: largest relative difference %g\n", n, worst);
          }
      }
  }
  logq_new = mlh_path_logq(world, &B, &Pnew, proposal->migr_table2,
                           proposal->migr_table_counter2, h_f);
  logq_old = mlh_path_logq(world, &mlh_R2, &Pold, mlh_dropped, ndrop, h_r);
#ifdef MIGRATE_MLH_VERIFY
  mlh_verify_record(world, logp_new - logp_old, logq_old - logq_new);
#endif
  /* G' with density 0 (an event tie, MLH_LOG0) is rejected; its proposal
     density can be 0 as well, and the two would cancel */
  if (logp_old <= -HUGE / 2.0)
    {   /* the current genealogy is impossible (a start tree with crossings
           beyond a split's truncation, each worth -HUGE): it has no
           stationary mass, so any move that does not add impossible terms
           may leave it; the ratio terms are meaningless here, and the
           check below would reject every move whose reverse path is
           impossible too, which kept such chains there for the whole run
           (heated swaps then handed them to the cold chain) */
      return (logp_new >= logp_old) ? 0.0 : (double) -HUGE;
    }
  if (logq_old <= -HUGE / 2.0 || logp_new <= -HUGE / 2.0)
    return (double) -HUGE;
  return (logp_new - logp_old) + (logq_old - logq_new);
}

#ifdef MIGRATE_MLH_VERIFY
/* ---- verification harness: compare the predicted lists with the trees
   the move actually builds, and check that the correction is 1 for
   alpha = 1 ---- */
static double mlh_worst_alpha1 = 0.0;
static long mlh_nrecord = 0, mlh_nbad_g = 0, mlh_nbad_gold = 0, mlh_nbad_r = 0;

void mlh_verify_record(world_fmt *world, double dlogp, double dlogq)
{
  long pop;
  boolean alpha1 = TRUE;
  for (pop = 0; pop < world->numpop; pop++)
    if (mlh_alpha(world, pop) < 1.0)
      alpha1 = FALSE;
  mlh_nrecord++;
  if (alpha1 && fabs(dlogp + dlogq) > mlh_worst_alpha1)
    {
      mlh_worst_alpha1 = fabs(dlogp + dlogq);
      fprintf(stderr, "MLHVERIFY alpha=1 worst |dlogp+dlogq| = %g (dlogp %g) after %li moves\n",
              mlh_worst_alpha1, dlogp, mlh_nrecord);
    }
}

static boolean mlh_same(const mlh_list *A, const mlh_list *B, const char *what,
                        long *nbad)
{
  long i, pop;
  boolean ok = (A->n == B->n);
  for (i = 0; ok && i < A->n; i++)
    {
      if (fabs(A->ev[i].age - B->ev[i].age) > 1e-12 * (1.0 + fabs(A->ev[i].age))
          || A->ev[i].type != B->ev[i].type
          || (A->ev[i].type != 't' && (A->ev[i].below != B->ev[i].below
                                       || A->ev[i].above != B->ev[i].above)))
        ok = FALSE;
      for (pop = 0; ok && pop < A->numpop; pop++)
        if (A->k[i * A->numpop + pop] != B->k[i * B->numpop + pop])
          ok = FALSE;
    }
  if (!ok && (*nbad)++ < 20)
    {
      fprintf(stderr, "MLHVERIFY %s mismatch (predicted %li events, actual %li)\n",
              what, A->n, B->n);
      for (i = 0; i < A->n || i < B->n; i++)
        {
          if (i < A->n)
            fprintf(stderr, "  P %.10f %c %li->%li k0=%li", A->ev[i].age, A->ev[i].type,
                    A->ev[i].below, A->ev[i].above, A->k[i * A->numpop]);
          else
            fprintf(stderr, "  P -");
          if (i < B->n)
            fprintf(stderr, "   A %.10f %c %li->%li k0=%li\n", B->ev[i].age, B->ev[i].type,
                    B->ev[i].below, B->ev[i].above, B->k[i * B->numpop]);
          else
            fprintf(stderr, "   A -\n");
        }
    }
  return ok;
}

/* before the move: the predicted G must be the current tree */
void mlh_verify_before(world_fmt *world, double s)
{
  static mlh_list A;
  mlh_from_tl(&A, &world->treetimes[0], s, world->numpop);
  mlh_same(&mlh_Gold, &A, "G", &mlh_nbad_gold);
}

/* after an accepted move: the predicted G' and R' must be the new tree and
   its residual for the same origin */
void mlh_verify_after(world_fmt *world, proposal_fmt *R2prop, timelist_fmt *R2, double s)
{
  static mlh_list A;
  (void) R2prop;
  mlh_from_tl(&A, &world->treetimes[0], s, world->numpop);
  mlh_same(&mlh_Gnew, &A, "G'", &mlh_nbad_g);
  mlh_from_tl(&A, R2, s, world->numpop);
  mlh_same(&mlh_R2, &A, "R'", &mlh_nbad_r);
  if (mlh_nrecord % 100000 == 0)
    fprintf(stderr, "MLHVERIFY %li moves: G mismatches %li, G' %li, R' %li\n",
            mlh_nrecord, mlh_nbad_gold, mlh_nbad_g, mlh_nbad_r);
}
#endif
