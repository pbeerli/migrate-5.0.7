/*! \file convergence.c
  Did the chains of a locus converge?  (design: docs/convergence_design.md of migrate 7)

  For every stored genealogy of the cold chain a few numbers are kept: the
  estimated parameters, the data log likelihood, the height and the length of
  the tree, for every split the oldest split time that the tree allows
  without migration (its split limit), the numbers of migrations and
  of coalescences per population. When all replicates of
  a locus are in, every quantity gets

  - the split R-hat: every replicate cut into halves, the variance between
    the halves against the variance within;
  - the number of independent samples: the stored samples of all replicates
    over the autocorrelation time tau (initial positive pairs of the
    autocovariance averaged over the replicates; deviations from each
    replicate's own mean).

  A locus passes with R-hat below CONV_RHAT for every quantity, at least
  CONV_INDEP independent samples and a burn-in of at least CONV_BURN tau for
  the slowest one. One replicate cannot be tested: a chain that is stuck
  looks converged on its own.

  Nothing here draws random numbers or changes the state of a chain. The
  locus worker holds the samples of its replicates until the locus is done;
  above CONV_MAXROW stored samples of a replicate every second one is kept.

  MIGRATE_CONV_TRACE=prefix writes the compared samples (for the reference
  tests/convergence_check.py of migrate 7).
*/
#include "migration.h"
#include "sighandler.h"
#include "tools.h"
#include "world.h"
#include "bayes.h"
#include "convergence.h"
#ifdef HAVE_UNISTD_H
#include <unistd.h>
#endif

extern int myID;

#define CONV_RHAT 1.1     /* limits tested 2026-12-27, see the design note */
#define CONV_INDEP 100.0
#define CONV_BURN 3.0
#define CONV_MAXROW 8192
#define CONV_MINROW 10    /* fewer stored samples: not tested */
#define CONV_MAXSPLIT 64

/* the samples of one replicate */
typedef struct
{
  long nq, n, alloc;
  long every, seen;   /* one of `every` stored samples is kept */
  double burn;        /* burn-in in updates */
  float *x;           /* n rows of nq */
} conv_trace;

/* the result of one locus */
typedef struct
{
  boolean valid;
  long nrep, n;
  double rhat, indep, tau, burn;  /* tau and burn in updates */
  long qr, qs;                    /* the quantities with the largest R-hat, the fewest independent samples */
} conv_result;
#define CONV_NRES 8

static conv_trace conv_cur;
static conv_trace *conv_rep = NULL;
static long conv_nrep = 0;
static conv_result *conv_res = NULL;
static long conv_nres = 0;

/* the splits of the model: daughter clades and groups with one split time */
static long conv_ns = 0, conv_ng = 0;
static long conv_sgroup[CONV_MAXSPLIT], conv_gfirst[CONV_MAXSPLIT];
static unsigned long long *conv_popmask = NULL; /* per population: the splits whose daughter clade holds it */
static boolean conv_ready = FALSE;

static void
conv_setup (world_fmt *world)
{
  long s, q;
  boolean more;
  if (conv_ready)
    return;
  conv_ready = TRUE;
  conv_popmask = (unsigned long long *) mycalloc ((size_t) world->numpop, sizeof (unsigned long long));
  if (!world->has_speciation)
    return;
  conv_ns = world->species_model_size < CONV_MAXSPLIT ? world->species_model_size : CONV_MAXSPLIT;
  for (s = 0; s < conv_ns; s++)
    conv_popmask[world->species_model[s].to] |= 1ULL << s;
  /* a population below a daughter belongs to the daughter's clade too */
  do
    {
      more = FALSE;
      for (s = 0; s < conv_ns; s++)
        {
          const long d = world->species_model[s].to, a = world->species_model[s].from;
          const unsigned long long m = conv_popmask[d] | conv_popmask[a];
          if (m != conv_popmask[d])
            {
              conv_popmask[d] = m;
              more = TRUE;
            }
        }
    }
  while (more);
  for (s = 0; s < conv_ns; s++)
    {   /* tied splits (t: those of the same ancestor) are one quantity */
      for (q = 0; q < s; q++)
        if (world->species_model[s].type == 't' && world->species_model[q].type == 't'
            && world->species_model[q].from == world->species_model[s].from)
          break;
      if (q < s)
        conv_sgroup[s] = conv_sgroup[q];
      else
        {
          conv_gfirst[conv_ng] = s;
          conv_sgroup[s] = conv_ng++;
        }
    }
}

/* the quantities: 0 .. nstore-1 the estimated parameters, then */
#define CQ_LIKE 0
#define CQ_HEIGHT 1
#define CQ_LENGTH 2
#define CQ_MIG 3
#define CQ_SPLIT 4         /* one per split time, then one per population */

static long
conv_numq (world_fmt *world)
{
  conv_setup (world);
  return (bayes_rowlen (world) - 2) + CQ_SPLIT + conv_ng + world->numpop;
}

static void
conv_name (world_fmt *world, long q, char *name, size_t size)
{
  const long np = bayes_rowlen (world) - 2;
  long k = q - np;
  conv_setup (world);
  if (k < 0)
    {
      const long j = world->bayes->sparam[q], sp0 = world->numpop2 + (world->bayes->mu ? 1 : 0);
      const long nps = world->numparamcumvec[SPLITSTDPRIOR], npg = world->numparamcumvec[GROWTHPRIOR];
      long from, to;
      if (j < world->numpop)
        snprintf (name, size, "Theta_%li", j + 1);
      else if (j < world->numpop2)
        {
          m2mm (j, world->numpop, &from, &to);
          snprintf (name, size, "%s_%li->%li", migration_is_M (world, j) ? "M" : "xNm", from + 1, to + 1);
        }
      else if (j < sp0)
        snprintf (name, size, "rate");
      else if (j < nps)
        snprintf (name, size, "%c_%li->%li", (j - sp0) % 2 == 0 ? 'D' : 'S',
                  world->species_model[(j - sp0) / 2].from + 1, world->species_model[(j - sp0) / 2].to + 1);
      else if (j < npg)
        snprintf (name, size, "growth %li", j - nps + 1);
      else if (j < world->numparamcumvec[MLFPRIOR])
        snprintf (name, size, "ML-alpha %li", j - npg + 1);
      else
        snprintf (name, size, "UEP rate");
    }
  else if (k == CQ_LIKE)
    snprintf (name, size, "ln L");
  else if (k == CQ_HEIGHT)
    snprintf (name, size, "tree height");
  else if (k == CQ_LENGTH)
    snprintf (name, size, "tree length");
  else if (k == CQ_MIG)
    snprintf (name, size, "migrations");
  else if (k < CQ_SPLIT + conv_ng)
    {
      const species_fmt *s = &world->species_model[conv_gfirst[k - CQ_SPLIT]];
      snprintf (name, size, "limit of D_%li->%li", s->from + 1, s->to + 1);
    }
  else
    snprintf (name, size, "coalescences in %li", k - CQ_SPLIT - conv_ng + 1);
}

/* the spread S of a sharp split (splitstd=0) is no parameter: the sampler
   keeps it in a tiny range above 0 (priors.c; the bound as in the Joint) */
static boolean
conv_placeholder (world_fmt *world, long q)
{
  const bayes_fmt *b = world->bayes;
  long s, j;
  if (q >= bayes_rowlen (world) - 2 || !world->has_speciation)
    return FALSE;
  j = b->sparam[q];
  for (s = 0; s < world->species_model_size; s++)
    if (world->species_model[s].paramindex_sigma == j)
      return (boolean) (b->maxparam[j] <= 1e-5 * b->maxparam[world->species_model[s].paramindex_mu]);
  return FALSE;
}

/* ------------------------------------------------ the tree quantities */

/* the masks of a subtree: splits whose daughter clade holds one tip, all tips */
static double
conv_walk (node *p, unsigned long long *any, unsigned long long *all, double *len, double *lim)
{
  p = showtop (p);
  const double t = p->tyme;
  if (p->type == 't')
    {
      const long pop = p->actualpop;
      *any = *all = conv_popmask[pop];
      return t;
    }
  {
    unsigned long long a1, b1, a2, b2, mixed;
    const double t1 = conv_walk (crawlback (p->next), &a1, &b1, len, lim);
    const double t2 = conv_walk (crawlback (p->next->next), &a2, &b2, len, lim);
    long s;
    *len += (t - t1) + (t - t2);
    *any = a1 | a2;
    *all = b1 & b2;
    mixed = *any & ~*all;
    for (s = 0; s < conv_ns; s++)
      if (((mixed >> s) & 1ULL) && t < lim[s])
        lim[s] = t;
  }
  return t;
}

static double
conv_log (double x)
{
  return log (x > 1e-300 ? x : 1e-300);
}

void
conv_record_sample (world_fmt *world)
{
  conv_trace *c = &conv_cur;
  const long nq = conv_numq (world), np = bayes_rowlen (world) - 2;
  const MYREAL *row;
  double lim[CONV_MAXSPLIT], height = 0.0, len = 0.0, mig = 0.0;
  float *x;
  long i, s, q;
  if (!world->cold)
    return;
  if (c->every < 1)
    c->every = 1;
  if (c->seen++ % c->every != 0)
    return;
  if (c->n >= CONV_MAXROW)
    {   /* keep every second one */
      for (i = 1; 2 * i < c->n; i++)
        memcpy (c->x + i * nq, c->x + 2 * i * nq, sizeof (float) * (size_t) nq);
      c->n = i;
      c->every *= 2;
      if ((c->seen - 1) % c->every != 0)
        return;
    }
  if (c->n >= c->alloc || c->nq != nq)
    {
      c->alloc = c->alloc > 0 && c->nq == nq ? 2 * c->alloc : 512;
      c->x = (float *) myrealloc (c->x, sizeof (float) * (size_t) (c->alloc * nq));
      c->nq = nq;
    }
  x = c->x + c->n++ * nq;
  memset (x, 0, sizeof (float) * (size_t) nq);
  /* the row bayes_save() has just written */
  row = world->bayes->params;
  if (!world->options->has_bayesmdimfile)
    row += (world->bayes->numparams - 1) * bayes_rowlen (world);
  for (q = 0; q < np; q++)
    x[q] = (float) row[2 + q];
  x += np;
  for (s = 0; s < CONV_MAXSPLIT; s++)
    lim[s] = HUGE_VAL;
    {
      const vtlist *tl = world->treetimes->tl;
      const long T = world->treetimes->T;
      unsigned long long any, all;
      height = conv_walk (crawlback (world->root->next), &any, &all, &len, lim);
      for (i = 0; i < T - 1; i++)
        {
          const node *e = tl[i].eventnode;
          if (e->type == 'i')
            x[CQ_SPLIT + conv_ng + e->actualpop] += 1.0f;
          else if (e->type == 'm')
            mig += 1.0;
        }
    }
  /* a split is not older than the split above it */
  for (i = 0; i < conv_ns; i++)
    {
      boolean change = FALSE;
      for (s = 0; s < conv_ns; s++)
        for (q = 0; q < conv_ns; q++)
          if ((world->species_model[q].to == world->species_model[s].from || conv_sgroup[q] == conv_sgroup[s])
              && lim[q] < lim[s])
            {
              lim[s] = lim[q];
              change = TRUE;
            }
      if (!change)
        break;
    }
  x[CQ_LIKE] = (float) world->likelihood[world->G];
  x[CQ_HEIGHT] = (float) conv_log (height);
  x[CQ_LENGTH] = (float) conv_log (len);
  x[CQ_MIG] = (float) mig;
  for (i = 0; i < conv_ng; i++)
    {   /* no such coalescence: the height */
      const double l = lim[conv_gfirst[i]];
      x[CQ_SPLIT + i] = (float) conv_log (l < HUGE_VAL ? l : height);
    }
}

/* ------------------------------------------------ replicates */

static void
conv_reset (conv_trace *c)
{
  c->n = c->seen = 0;
  c->every = 1;
  c->burn = 0.0;
}

/* before the first replicate of a locus */
void
conv_locus_begin (world_fmt *world, long maxreplicate)
{
  long r;
  (void) world;
  for (r = 0; r < conv_nrep; r++)
    if (conv_rep[r].x != NULL)
      myfree (conv_rep[r].x);
  conv_nrep = maxreplicate > 1 ? maxreplicate : 1;
  conv_rep = (conv_trace *) myrealloc (conv_rep, sizeof (conv_trace) * (size_t) conv_nrep);
  memset (conv_rep, 0, sizeof (conv_trace) * (size_t) conv_nrep);
}

/* before a replicate is run on this rank */
void
conv_replicate_begin (world_fmt *world)
{
  (void) world;
  conv_reset (&conv_cur);
}

/* the updates burn-in took (fewer than asked for with automatic stopping) */
void
conv_burnin (world_fmt *world, long updates)
{
  if (world->cold)
    conv_cur.burn = (double) updates;
}

/* a replicate run here or received is complete: it moves to its place */
void
conv_replicate_end (world_fmt *world, long replicate)
{
  (void) world;
  if (replicate < 0 || replicate >= conv_nrep)
    return;
  if (conv_rep[replicate].x != NULL)
    myfree (conv_rep[replicate].x);
  conv_rep[replicate] = conv_cur;
  memset (&conv_cur, 0, sizeof (conv_cur));
  conv_reset (&conv_cur);
}

long
conv_pack_replicate (MYREAL **buffer)
{
  const conv_trace *c = &conv_cur;
  const long m = c->n * c->nq;
  long i;
  *buffer = (MYREAL *) myrealloc (*buffer, sizeof (MYREAL) * (size_t) (m + 4));
  (*buffer)[0] = (MYREAL) c->n;
  (*buffer)[1] = (MYREAL) c->nq;
  (*buffer)[2] = (MYREAL) c->every;
  (*buffer)[3] = (MYREAL) c->burn;
  for (i = 0; i < m; i++)
    (*buffer)[4 + i] = (MYREAL) c->x[i];
  return m + 4;
}

void
conv_unpack_replicate (const MYREAL *buffer)
{
  conv_trace *c = &conv_cur;
  long i, m;
  conv_reset (c);
  c->n = (long) buffer[0];
  c->nq = (long) buffer[1];
  c->every = (long) buffer[2];
  c->burn = (double) buffer[3];
  m = c->n * c->nq;
  c->alloc = c->n;
  c->x = (float *) myrealloc (c->x, sizeof (float) * (size_t) (m > 0 ? m : 1));
  for (i = 0; i < m; i++)
    c->x[i] = (float) buffer[4 + i];
}

/* ------------------------------------------------ the statistics */

/* split R-hat of m chains of n values, each cut into halves; -1: constant */
static double
conv_rhat (const double *x, long m, long n)
{
  const long h = n / 2, M = 2 * m;
  double W = 0.0, B = 0.0, g = 0.0;
  double *mean = (double *) mycalloc ((size_t) M, sizeof (double));
  long c, i;
  for (c = 0; c < M; c++)
    {
      const double *y = x + (c / 2) * n + (c % 2) * h;
      double v = 0.0;
      for (i = 0; i < h; i++)
        mean[c] += y[i];
      mean[c] /= (double) h;
      for (i = 0; i < h; i++)
        v += (y[i] - mean[c]) * (y[i] - mean[c]);
      W += v / (double) (h - 1);
      g += mean[c];
    }
  W /= (double) M;
  g /= (double) M;
  for (c = 0; c < M; c++)
    B += (mean[c] - g) * (mean[c] - g);
  B /= (double) (M - 1);
  myfree (mean);
  if (W <= 0.0)
    return B > 0.0 ? HUGE_VAL : -1.0;
  return sqrt ((double) (h - 1) / (double) h + B / W);
}

/* autocorrelation time in samples: 1 + 2 sum rho, over pairs of lags while
   their sum is positive, rho from the autocovariance averaged over chains */
static double
conv_tau (double *x, long m, long n)
{
  double a0 = 0.0, tau = 1.0;
  long c, i, k;
  for (c = 0; c < m; c++)
    {
      double *y = x + c * n, s = 0.0;
      for (i = 0; i < n; i++)
        s += y[i];
      s /= (double) n;
      for (i = 0; i < n; i++)
        {
          y[i] -= s;
          a0 += y[i] * y[i];
        }
    }
  if (a0 <= 0.0)
    return (double) n;
  for (k = 1; k < n - 1; k += 2)
    {
      double a = 0.0;
      for (c = 0; c < m; c++)
        {
          const double *y = x + c * n;
          for (i = 0; i + k < n; i++)
            a += y[i] * y[i + k];
          for (i = 0; i + k + 1 < n; i++)
            a += y[i] * y[i + k + 1];
        }
      if (a < 0.0)
        break;
      tau += 2.0 * a / a0;
    }
  return tau;
}

static void
conv_dump (world_fmt *world, long locus, long q0)
{
  static FILE *f = NULL;
  const char *pre = getenv ("MIGRATE_CONV_TRACE");
  long r, i, q;
  if (pre == NULL)
    return;
  if (f == NULL)
    {
      char name[LINESIZE];
      snprintf (name, sizeof (name), "%s.%d.txt", pre, myID);
      f = fopen (name, "w");
      if (f == NULL)
        return;
    }
  fprintf (f, "# locus %li lincr %li", locus + 1, world->options->lincr);
  for (q = 0; q < q0; q++)
    {
      char name[CONV_CELL];
      conv_name (world, q, name, sizeof (name));
      fprintf (f, "\t%s", name);
    }
  fprintf (f, "\n");
  for (r = 0; r < conv_nrep; r++)
    for (i = 0; i < conv_rep[r].n; i++)
      {
        fprintf (f, "%li %li %li %.0f", locus + 1, r + 1, conv_rep[r].every, conv_rep[r].burn);
        for (q = 0; q < q0; q++)
          fprintf (f, " %.9g", conv_rep[r].x[i * q0 + q]);
        fprintf (f, "\n");
      }
  fflush (f);
}

static void
conv_result_alloc (world_fmt *world)
{
  if (conv_res == NULL)
    {
      conv_nres = world->loci;
      conv_res = (conv_result *) mycalloc ((size_t) conv_nres, sizeof (conv_result));
    }
}

/* after the last replicate of a locus */
void
conv_locus_end (world_fmt *world, long locus)
{
  long nq, r, i, q, m = 0, n = 0, every = 1;
  double burn = 0.0;
  double *x;
  conv_result *R;
  if (!world->options->bayes_infer)
    return;
  nq = conv_numq (world);
  conv_result_alloc (world);
  R = &conv_res[locus];
  memset (R, 0, sizeof (conv_result));
  conv_dump (world, locus, nq);
  for (r = 0; r < conv_nrep; r++)
    {   /* the replicates that ran, cut to the shortest */
      const conv_trace *c = &conv_rep[r];
      if (c->n < CONV_MINROW || c->nq != nq)
        continue;
      if (m == 0 || c->n < n)
        n = c->n;
      if (m == 0 || c->burn < burn)
        burn = c->burn;
      if (c->every > every)
        every = c->every;
      m++;
    }
  if (m > 0)
    {
      x = (double *) mycalloc ((size_t) (m * n), sizeof (double));
      R->valid = TRUE;
      R->nrep = m;
      R->n = n;
      R->burn = burn;
      R->rhat = -1.0;
      R->indep = -1.0;
      for (q = 0; q < nq; q++)
        {
          double rh, tau, ind;
          long c = 0;
          if (conv_placeholder (world, q))
            continue;
          for (r = 0; r < conv_nrep; r++)
            if (conv_rep[r].n >= CONV_MINROW && conv_rep[r].nq == nq)
              {
                for (i = 0; i < n; i++)
                  x[c * n + i] = (double) conv_rep[r].x[i * nq + q];
                c++;
              }
          rh = conv_rhat (x, m, n);
          if (rh < 0.0)
            continue;   /* the same value everywhere: nothing to compare */
          tau = conv_tau (x, m, n);
          ind = (double) (m * n) / tau;
          if (rh > R->rhat)
            {
              R->rhat = rh;
              R->qr = q;
            }
          if (R->indep < 0.0 || ind < R->indep)
            {
              R->indep = ind;
              R->tau = tau * (double) (every * world->options->lincr);
              R->qs = q;
            }
        }
      if (R->rhat < 0.0)
        R->valid = FALSE;
      myfree (x);
    }
  for (r = 0; r < conv_nrep; r++)
    {
      if (conv_rep[r].x != NULL)
        myfree (conv_rep[r].x);
      memset (&conv_rep[r], 0, sizeof (conv_trace));
    }
}

long
conv_pack_results (world_fmt *world, MYREAL **buffer)
{
  long l, z = 1, n = 0;
  *buffer = (MYREAL *) myrealloc (*buffer, sizeof (MYREAL) * (size_t) (1 + (CONV_NRES + 1) * world->loci));
  for (l = 0; l < conv_nres; l++)
    if (conv_res[l].valid)
      {
        const conv_result *R = &conv_res[l];
        MYREAL *b = *buffer + z;
        b[0] = (MYREAL) l;
        b[1] = (MYREAL) R->nrep;
        b[2] = (MYREAL) R->n;
        b[3] = (MYREAL) R->rhat;
        b[4] = (MYREAL) R->indep;
        b[5] = (MYREAL) R->tau;
        b[6] = (MYREAL) R->burn;
        b[7] = (MYREAL) R->qr;
        b[8] = (MYREAL) R->qs;
        z += CONV_NRES + 1;
        n++;
      }
  (*buffer)[0] = (MYREAL) n;
  return z;
}

void
conv_unpack_results (world_fmt *world, const MYREAL *buffer)
{
  long k;
  conv_result_alloc (world);
  for (k = 0; k < (long) buffer[0]; k++)
    {
      const MYREAL *b = buffer + 1 + k * (CONV_NRES + 1);
      conv_result *R = &conv_res[(long) b[0]];
      R->valid = TRUE;
      R->nrep = (long) b[1];
      R->n = (long) b[2];
      R->rhat = (double) b[3];
      R->indep = (double) b[4];
      R->tau = (double) b[5];
      R->burn = (double) b[6];
      R->qr = (long) b[7];
      R->qs = (long) b[8];
    }
}

/* ------------------------------------------------ report */

/* 0 passed, 1 failed, -1 not tested; why: what failed */
static int
conv_verdict (const conv_result *R, char *why, size_t size)
{
  why[0] = '\0';
  if (!R->valid || R->nrep < 2)
    return -1;
  snprintf (why, size, "%s%s%s", R->rhat < CONV_RHAT ? "" : " R-hat", R->indep >= CONV_INDEP ? "" : " samples",
            R->burn >= CONV_BURN * R->tau ? "" : " burn-in");
  return why[0] != '\0';
}

long
conv_rows (world_fmt *world)
{
  long l;
  (void) world;
  for (l = 0; l < conv_nres; l++)
    if (conv_res[l].valid)
      return conv_nres;
  return 0;
}

const char *
conv_column (long col)
{
  static const char *name[CONV_COLS] = { "Locus", "Chains", "Largest R-hat", "Independent samples", "Burn-in/tau", "Result" };
  return name[col];
}

boolean
conv_row (world_fmt *world, long row, char cell[CONV_COLS][CONV_CELL])
{
  const conv_result *R = &conv_res[row];
  char name[CONV_CELL], why[CONV_CELL];
  int v;
  long i;
  if (world->data->skiploci[row])
    return FALSE;
  for (i = 1; i < CONV_COLS; i++)
    snprintf (cell[i], CONV_CELL, "-");
  snprintf (cell[0], CONV_CELL, "%li", row + 1);
  v = conv_verdict (R, why, sizeof (why));
  if (R->valid)
    {
      snprintf (cell[1], CONV_CELL, "%li", R->nrep);
      if (R->nrep > 1)
        {
          conv_name (world, R->qr, name, sizeof (name));
          if (R->rhat < 1000.0)
            snprintf (cell[2], CONV_CELL, "%.2f %.36s", R->rhat, name);
          else
            snprintf (cell[2], CONV_CELL, ">1000 %.36s", name);
        }
      conv_name (world, R->qs, name, sizeof (name));
      snprintf (cell[3], CONV_CELL, "%.0f %.36s", R->indep, name);
      snprintf (cell[4], CONV_CELL, "%.1f", R->burn / R->tau);
    }
  snprintf (cell[5], CONV_CELL, "%s%s", v < 0 ? "not tested" : v ? "FAILED:" : "passed", v > 0 ? why : "");
  return TRUE;
}

static long
conv_count (world_fmt *world, long *tested, long *loci)
{
  char why[CONV_CELL];
  long l, passed = 0;
  *tested = *loci = 0;
  for (l = 0; l < conv_nres; l++)
    {
      const int v = conv_verdict (&conv_res[l], why, sizeof (why));
      if (world->data->skiploci[l])
        continue;
      *loci += 1;
      *tested += v >= 0;
      passed += v == 0;
    }
  return passed;
}

/* the line at the top of the results */
boolean
conv_summary (world_fmt *world, char *line, size_t size)
{
  long tested, loci;
  const long passed = conv_count (world, &tested, &loci);
  if (conv_rows (world) == 0)
    return FALSE;
  if (tested == 0)
    snprintf (line, size, "Convergence: not tested, one chain per locus (replicate=YES:10 is recommended)");
  else if (passed == loci)
    snprintf (line, size, "Convergence: %li of %li loci passed", passed, loci);
  else
    snprintf (line, size, "Convergence: %li of %li loci passed%s; see the table of convergence", passed, loci,
              loci > 1 ? ", All and Joint include the loci that failed" : "");
  return TRUE;
}

const char *
conv_note (long i)
{
  static const char *note[] = {
    "The replicates of a locus, each from its own random tree, are compared on",
    "the parameters and on the trees. A locus passes with R-hat below 1.1 for",
    "every quantity and, for the slowest one, at least 100 independent samples",
    "and a burn-in of 10 autocorrelation times (tau). If a locus fails, make the",
    "chains longer: more chains of the same length do not cure a short burn-in.",
    "The limits are guidelines. One chain cannot show that it is stuck.",
    NULL
  };
  return note[i];
}

void
conv_print (FILE *file, world_fmt *world)
{
  static const int width[CONV_COLS] = { 5, 6, 26, 28, 11, 0 };
  char cell[CONV_COLS][CONV_CELL], line[LINESIZE];
  const long n = conv_rows (world);
  long i, k;
  if (n == 0)
    return;
  fprintf (file, "\n\nConvergence of the chains of each locus\n");
  fprintf (file, "=======================================\n\n");
  for (i = 0; conv_note (i) != NULL; i++)
    fprintf (file, "%s\n", conv_note (i));
  fprintf (file, "\n");
  for (k = 0; k < CONV_COLS; k++)
    fprintf (file, k < CONV_COLS - 1 ? "%-*s " : "%-*s\n", width[k], conv_column (k));
  for (i = 0; i < 90; i++)
    fputc ('-', file);
  fputc ('\n', file);
  for (i = 0; i < n; i++)
    if (conv_row (world, i, cell))
      for (k = 0; k < CONV_COLS; k++)
        fprintf (file, k < CONV_COLS - 1 ? "%-*s " : "%-*s\n", width[k], cell[k]);
  if (conv_summary (world, line, sizeof (line)))
    fprintf (file, "\n%s\n\n", line);
}

/* into "Potential problems" */
void
conv_warn (world_fmt *world)
{
  long tested, loci, l, z = 0, shown = 0;
  char list[LINESIZE / 2] = "", why[CONV_CELL];
  const long passed = conv_count (world, &tested, &loci);
  if (tested == 0 || passed == loci)
    return;
  for (l = 0; l < conv_nres; l++)
    if (!world->data->skiploci[l] && conv_verdict (&conv_res[l], why, sizeof (why)) != 0)
      {
        if (shown++ < 20)
          z += snprintf (list + z, sizeof (list) - (size_t) z, "%s%li", z > 0 ? ", " : "", l + 1);
      }
  record_warnings (world, "Convergence: %li of %li loci did not pass (loci %s%s). Their estimates%s are less reliable "
                   "than their intervals suggest; run longer chains (long-inc, long-sample, burn-in)",
                   loci - passed, loci, list, shown > 20 ? ", ..." : "", loci > 1 ? ", and All and Joint," : "");
}
