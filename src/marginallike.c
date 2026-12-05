// marginal likelihood summaries in migrate
// MIT opensource license
// consolidation from other files to simplify future changes
// (c) Peter Beerli 2021
//

#include "migration.h"
#include "sighandler.h"
#include "bayes.h"
#include "tools.h"
#include "data.h"
#include "sort.h"
#include "world.h"
extern int myID;

void calculate_BF(world_fmt **universe, option_fmt *options);
MYREAL combine_scaling_factor(world_fmt *world);
void  print_marginal_order(char *buf, long *bufsize, world_fmt *world);

#if defined(MPI) && !defined(PARALIO)
void      print_marginal_like(float *temp, long *z, world_fmt * world);
#else /*not MPI*/
void      print_marginal_like(char *temp, long *c, world_fmt * world);
#endif

MYREAL sumbezier(long intervals, MYREAL x0, MYREAL y0, MYREAL x1, MYREAL y1, MYREAL x2, MYREAL y2, MYREAL *ratio);
boolean ti_binned (world_fmt *world, long locus, double *ti, double *bti);



MYREAL combine_scaling_factor(world_fmt *world)
{ 
  const long np = world->numparam;//world->numpop2 + world->species_model_size * 2 + world->grownum;
  const long np1 = world->numparamcumvec[SPLITSTDPRIOR];//np -  world->grownum;
  long pop;
  long i;
  MYREAL scaling_factor=0.0;
  bayes_fmt * bayes = world->bayes;
  boolean *visited;
  visited = (boolean *) mycalloc(np,sizeof(boolean));
  for(i=0;i<np;i++)
    {
      if(i<np1)
	{
      if(bayes->map[i][1] == INVALID)
	{
	  /* '0' and constant 'c' entries are fixed: no prior, nothing to
	     integrate, so they add nothing to the scaling factor */
	  continue;
	}
      else
	{
	  pop  = bayes->map[i][1];
	    }
	}
      else
	{
	  pop = i;
	}
      if(visited[pop]==TRUE)
	continue;
      visited[pop] = TRUE;
      //      scaling_factor += exp(bayes->scaling_factors[pop] - bayes->maxmaxvala);
      scaling_factor += bayes->scaling_factors[pop]; //PRODUCT_parameters(scalinfactorcalculation_see_bayes.c)
#ifdef DEBUG
      printf("%i> scaling factor test: %li  %li k=%f k_pop=%f %f\n",myID, i, pop, scaling_factor, bayes->scaling_factors[pop], bayes->maxmaxvala);
#endif
    }
  //  scaling_factor = log(scaling_factor) + bayes->maxmaxvala;
  if(world->options->has_bayesfile)
    {
#ifdef DEBUG
      printf("# Scaling factor %20.20f\n",scaling_factor);
#endif
      fprintf(world->bayesfile, "# Scaling factor %20.20f\n",scaling_factor);
    }
  myfree(visited);
  return scaling_factor;
}



/// integrates over a Bezier curve between two points
/// calculates two handle points that are set to adhoc values
/// so that the x values of the handle are the the x value of the lowest point
/// and the y values are set to about 80% of the min to max interval for the left point
/// and a value that is the the y value from ax + b where a is calculated from a 
/// third point to the right and the second point, the third point is not used for the
/// the Bezier curve otherwise
MYREAL sumbezier(long intervals, MYREAL x0, MYREAL y0, MYREAL x1, MYREAL y1, MYREAL x2, MYREAL y2, MYREAL *ratio)
{
  const MYREAL inv_interval = 1./intervals;
  const MYREAL sx0 = x0;
  const MYREAL sx1 = x0;
  const MYREAL sy0 = 0.2 * y0 + 0.8 * y2;
  const MYREAL sy1 = (-x2 * y1 + x1 * y2)/(x1 - x2);
  MYREAL t     = 0.0;
  MYREAL t2    = 0.0;
  MYREAL t3    = 0.0;
  MYREAL onet  = 1.0;
  MYREAL onet2 = 1.0;
  MYREAL onet3 = 1.0;
  MYREAL newx;
  MYREAL newy;
  MYREAL oldx;
  MYREAL oldy;
  MYREAL sum = 0.0;
  // integrate over intervals between x0 and x1 and return sum
  // intialize with t=0.0
  oldx = x0;
  oldy = y0;
  //fprintf(stdout,"\n\n%f %f %f %f %f %f\n",x2,y2,sx0,sy0, x0,y0);
  long it;
  /* integer steps: summing inv_interval 100 times overshoots 1.0 and the
     old loop (t <= 1.0) skipped the last slice, which made BTI too high by
     about 3 Delta-beta |mean log L| / intervals (fixed 2026-12-02) */
  for(it = 1; it <= intervals; it++)
    {
      t = it * inv_interval;
      onet  = 1.0 - t;
      onet2 = onet * onet;
      onet3 = onet2 * onet;
      onet2 *= 3.0 * t;
      t2 = t * t;
      t3 = t2 * t;
      t2 *=  3.0 * onet;
      //      newx = 3sx0 (1-t)^2 t + 3 sx1 (1-t) t^2 + (1-t)^3 x0 + t^3 x1
      newx = sx0 * onet2 + sx1 * t2 + onet3 * x0 + t3 * x1;
      newy = sy0 * onet2 + sy1 * t2 + onet3 * y0 + t3 * y1;
      //fprintf(stdout,"%f %f\n",newx,newy);
      //printf("\"log mL:\", %i, %f, %f, %f, %f\n", myID, newx, oldx, newy, oldy); 
      sum += (newx - oldx) * (newy + oldy)/2.;
      *ratio += oldy - newy;
      oldx = newx;
      oldy = newy;
    }
#ifdef DEBUG
  //fprintf(stdout,"%f %f %f %f %f %f sum=%f (sum_nobezier %f)\n\n\n",x0,y0,x1,y1,sx1,sy1,sum,(x1-x0)*(y1-y0)/2.0);
#endif
  return sum;
}


/// calculate values for the marginal likelihood using thermodynamic integration
/// based on a method by Friel and Pettitt 2005
/// (http://www.stats.gla.ac.uk/research/TechRep2005/05.10.pdf)
/// this is the same method described in Lartillot and Phillippe 2006 Syst Bio
/// integrate over all temperature using a simple trapezoidal rule
/// prob(D|model) is only accurate with intervals for temperatures from 1/0 to 1/1.
/// reports also the harmonic mean
void calculate_BF(world_fmt **universe, option_fmt *options)
{
  long i;
  world_fmt * world = universe[0];
  MYREAL xx, xx2;
  long locus = universe[0]->locus;
  long hc = options->heated_chains;
  if(world->data->skiploci[locus])
    return;
  if(world->likelihood[world->G] <= (double) -HUGE)
    return;
  //am contains the counter
  world->am[locus] += 1;
  //locus = world->locus;
  xx = world->likelihood[world->G];
  if(xx <= (double) -HUGE)
    {
      warning("%i> l=%li likelihood < -HUGE", myID, locus);
      return;
    }
  if(xx > world->hmscale[locus])
    {
      xx2 = EXP(world->hmscale[locus] - xx);
      world->hm[locus] += (xx2 - world->hm[locus])/ (world->am[locus]);
    }
  else
    {
      world->hm[locus] *= EXP(xx - world->hmscale[locus]);
      world->hmscale[locus] = xx;
      world->hm[locus] += (1. - world->hm[locus])/ (world->am[locus]);
    }
  //thermodynamic section: calculates one-pass averages of the loglike for the different temperatures
  //stored in the cold chain
  if(options->heating)
    {
      //#ifdef DEBUG
      //printf("%i>BF: %li*4*i:",myID, locus);
      //#endif 
      for (i = 0; i < hc; i++)
	{
	  long ii = locus * hc + i;
	  xx = universe[i]->likelihood[universe[i]->G];
	  if (world->am[locus] > 0.0 || xx > (double) -HUGE)
	    world->bf[ii] += (xx - world->bf[ii])/ (world->am[locus]);
	  else
	    {
	      warning("[%i] locus %li chain %li: TI sample skipped (am=%f, log L=%g)\n", myID, locus, i, world->am[locus], xx);
	    }
	  if ((options->adaptiveheat != NOTADAPTIVE || options->heat_tune)
	      && world->tibins != NULL && xx > (double) -HUGE)
	    {   /* Bin the sample by its own beta, so the beta travels with the
		   value. Adaptive heating needs it because the temperature
		   moves; heating=TUNE needs it because the ladder is tuned per
		   worker and pack_BF_buffer() ships bf[] without any beta, so
		   the master cannot pair the shipped means with the right
		   quadrature weights. Binning also keeps the replicate merge
		   in unpack_BF_buffer() correct: bins add up by beta, while
		   bf[] would be averaged by chain index across ranks whose
		   ladders differ. */
	      const double beta = universe[i]->heat;
	      long bin = (long) (pow (beta > 0.0 ? beta : 0.0, 0.25) * TI_NBINS);
	      double *tb;
	      if (bin >= TI_NBINS)
		bin = TI_NBINS - 1;
	      if (bin < 0)
		bin = 0;
	      tb = world->tibins + 3 * (locus * TI_NBINS + bin);
	      tb[0] += 1.0;
	      tb[1] += xx;
	      tb[2] += beta;
	    }
	  /* stepping stones (Xie et al. 2011): for every chain but the cold
	     one, the running mean of L^(beta_{i-1} - beta_i) from the hotter
	     chain i, as steppingstones[ii] * exp(steppingstone_scalars[ii])
	     (rescaled to the largest term) */
	  if (i > 0)
	    {
	      const double x = (universe[i-1]->heat - universe[i]->heat) * xx;
	      const double n = world->am[locus];
	      if (n <= 1.0)
		{
		  world->steppingstone_scalars[ii] = x;
		  world->steppingstones[ii] = 1.0;
		}
	      else if (x > world->steppingstone_scalars[ii])
		{
		  world->steppingstones[ii] *= EXP(world->steppingstone_scalars[ii] - x);
		  world->steppingstone_scalars[ii] = x;
		  world->steppingstones[ii] += (1.0 - world->steppingstones[ii]) / n;
		}
	      else
		world->steppingstones[ii] += (EXP(x - world->steppingstone_scalars[ii]) - world->steppingstones[ii]) / n;
	    }
	  else
	    {
	      world->steppingstones[ii] = 1.0;   /* log 1 = 0: no ratio for the cold chain */
	      world->steppingstone_scalars[ii] = 0.0;
	    }
#ifdef DEBUG
	  //  printf("%f ",world->bf[locus * hc + i]); 
#endif
	  if (isnan(world->bf[locus * hc + i]))
	    {
	      world->data->skiploci[locus] = TRUE;
	      world->bf[locus * hc + i] = 0.0;
	    }
	}
#ifdef DEBUG
      //printf("\n");
#endif
    }
}

void  print_marginal_order(char *buf, long *bufsize, world_fmt *world)
{
  long i;

  for(i=0;i<world->options->heated_chains;i++)
    *bufsize += mysnprintf(buf+ *bufsize,LINESIZE,"# --  %s = %f\n", "Thermodynamic temperature", world->options->heat[i]);
  *bufsize += mysnprintf(buf+ *bufsize,LINESIZE,"# --  %s\n", "Marginal log(likelihood) [Thermodynamic integration]");
  *bufsize += mysnprintf(buf+ *bufsize,LINESIZE,"# --  %s\n", "Marginal log(likelihood) [Harmonic mean]");
}

/* The TI total written into the bayesfile / mdim record.

   A static ladder -- including heating=TUNE, whose ladder is tuned in
   burn-in and then frozen before any sample is taken -- is described by
   options->heat[], and the caller has already integrated over it. ADAPTIVE
   heating is not: every chain's beta moves during the run, so no single
   ladder describes the samples that were collected.

   The old adaptive branch read options->averageheat[], which world.c
   allocates with mycalloc and which NOTHING in the program ever writes, so
   this column was the trapezoid of a row of zeros. It would have been wrong
   even if filled, because averageheat accumulates 1/heat, i.e. temperature,
   while the quadrature needs beta. calculate_BF() already bins every sample
   by its own beta for precisely this case, so integrate those bins instead;
   that is also what the outfile's TI column reports, so the two now agree
   instead of disagreeing silently. Fewer than two occupied bins leaves
   nothing honest to print, hence NAN. */
static MYREAL ti_lsum_adaptive (world_fmt *world, long locus, MYREAL lsum)
{
  double ti_b, bti_b;
  if (world->options->adaptiveheat == NOTADAPTIVE)
    return lsum;
  return ti_binned (world, locus, &ti_b, &bti_b) ? (MYREAL) ti_b : (MYREAL) NAN;
}

#if defined(MPI) && !defined(PARALIO) /* */

void      print_marginal_like(float *temp, long *z, world_fmt * world)
{
  long locus = world->locus;
  long t;
  long hc = world->options->heated_chains; 
  MYREAL lsum; 
  MYREAL heat0, heat1;

  if(world->options->heating)
    {
      lsum = 0.;
      for(t=1; t < hc; t++)
	{
	  heat0 = 1./world->options->heat[t-1];
	  heat1 = 1./world->options->heat[t];
	  temp[*z] = (float) world->bf[locus * hc + t-1];
	  *z += 1;
	  lsum += (heat0 - heat1) * ((world->bf[locus * hc + t-1] + world->bf[locus * hc + t]) * 0.5);
	}
      temp[(*z)++] =  (float) world->bf[locus * hc + t-1];
      lsum = ti_lsum_adaptive (world, locus, lsum);
      temp[(*z)++] =  (float) lsum;
#ifdef DEBUG
      //printf("@MARGLIKE %f %f\n@",  world->bf[locus * hc + t-1], temp[(*z)-2]);
#endif
    }
  temp[(*z)++] =  (float) (world->hmscale[locus] - log(world->hm[locus]));
#ifdef STEPPINGSTONE
  for(t=0; t < hc; t++)
    {
      temp[(*z)++] = (float) world->steppingstones[locus * hc + t];
      temp[(*z)++] = (float) world->steppingstone_scalars[locus * hc + t];
    }
#endif
}
#else /*not MPI or MPI & PARALIO*/
void      print_marginal_like(char *temp, long *c, world_fmt * world)
{
  long locus = world->locus;
  long t;
  long hc = world->options->heated_chains;  
  MYREAL lsum;
  MYREAL heat0, heat1;
  if(world->options->heating)
    {
      lsum = 0.;
      for(t=1; t < hc; t++)
	{
	  heat0 = 1./ world->options->heat[t-1];
	  heat1 = 1./ world->options->heat[t];
	  *c += mysnprintf(temp+ *c,LINESIZE,"\t%f", world->bf[locus * hc + t-1]);
	  lsum += (heat0 - heat1) * ((world->bf[locus * hc + t-1] + world->bf[locus * hc + t]) * 0.5);
	}
      *c += mysnprintf(temp + *c,LINESIZE,"\t%f", world->bf[locus * hc + t-1]);
      lsum = ti_lsum_adaptive (world, locus, lsum);
      *c += mysnprintf(temp + *c,LINESIZE,"\t%f", lsum);
    }
  *c += mysnprintf(temp + *c,LINESIZE,"\t%f", world->hmscale[locus] - log(world->hm[locus]));
#ifdef STEPPINGSTONE
  for(t=0; t < hc; t++)
    {
      *c += mysnprintf(temp+ *c,LINESIZE,"\t%f", world->steppingstones[locus * hc + t]);
      *c += mysnprintf(temp+ *c,LINESIZE,"\t%f",world->steppingstone_scalars[locus * hc + t]);
    }
#endif
}
#endif /*not MPI*/

/// stepping-stone log marginal likelihood of one locus: the sum over the
/// heated chains of log mean L^(beta_{i-1} - beta_i) (samples of the
/// hotter chain i), plus beta_min E[log L] for the step from the hottest
/// chain to beta = 0
double ss_locus_logml (world_fmt *world, long locus)
{
  const long hc = world->options->heated_chains;
  double sum = 0.0;
  long i;
  for (i = 1; i < hc; i++)
    sum += log (world->steppingstones[locus * hc + i]) + world->steppingstone_scalars[locus * hc + i];
  if (hc > 0 && world->options->heat[hc - 1] > 0.0)
    sum += world->bf[locus * hc + hc - 1] / world->options->heat[hc - 1];
  return sum;
}

/// adaptive heating: thermodynamic integration over the samples binned by
/// their beta (the chains' temperatures change during the run, so one mean
/// of log L per chain, placed at its average temperature, is biased): the
/// trapezoid over the bin means from beta 1 down to the hottest bin, and the
/// Bezier version that replaces the hottest segment as sumbezier() does
/// with the chains. FALSE with fewer than two occupied bins.
boolean ti_binned (world_fmt *world, long locus, double *ti, double *bti)
{
  double b[TI_NBINS], l[TI_NBINS], last = 0.0, ratio2 = 0.0;
  long k, n = 0;
  if (world->tibins == NULL)   /* not a binned-heating run */
    return FALSE;
  for (k = TI_NBINS - 1; k >= 0; k--)   /* from beta 1 down */
    {
      const double *tb = world->tibins + 3 * (locus * TI_NBINS + k);
      if (tb[0] > 0.0)
        {
          b[n] = tb[2] / tb[0];
          l[n] = tb[1] / tb[0];
          n++;
        }
    }
  if (n < 2)
    return FALSE;
  /* the strips from the top bin to beta 1 and from the bottom bin to
     beta 0, with the end bins' mean log L */
  *ti = (1.0 - b[0]) * l[0] + b[n - 1] * l[n - 1];
  for (k = 0; k + 1 < n; k++)
    {
      last = (b[k] - b[k + 1]) * 0.5 * (l[k] + l[k + 1]);
      *ti += last;
    }
  *bti = *ti;
  if (n >= 3)
    *bti = *ti - last + sumbezier (100L, b[n - 1], l[n - 1], b[n - 2], l[n - 2], b[n - 3], l[n - 3], &ratio2);
  return TRUE;
}

/* ---- locus-level checkpoint of the marginal-likelihood accumulators ----
   With bayes-allfile and recover=YES a restarted run skips the loci whose
   samples are all in the bayes-allfile; their posterior histograms are read
   back from it, and the running TI means are in its records, but not the
   stepping-stone sums or the beta bins of adaptive heating. Whoever finishes
   a locus (serial run, MPI locus worker after merging the replicates)
   therefore writes them to "<bayesallfile>.ckpt.<locus>"; a recovered run
   reads them back for the loci it skipped (ckpt_restore(), called before
   the marginal-likelihood tables, after the MPI results arrived). */
static void ckpt_filename (option_fmt *options, long locus, char *name)
{
  snprintf (name, LINESIZE, "%s.ckpt.%li", options->bayesmdimfilename, locus);
}

/// TRUE when a recovered run skipped every replicate of this locus
boolean ckpt_locus_skipped (option_fmt *options, long locus)
{
  const long repmax = number_replicates2 (options);
  long r;
  if (!options->checkpointing || options->unfinished == NULL)
    return FALSE;
  for (r = 0; r < repmax; r++)
    if (options->unfinished[locus][r] < options->lsteps - 1)
      return FALSE;
  return TRUE;
}

/// writes the marginal-likelihood accumulators of a finished locus
void ckpt_write_locus (world_fmt *world, option_fmt *options, long locus)
{
  const long hc = world->options->heated_chains;
  char name[LINESIZE];
  FILE *f;
  long i;
  if (!options->has_bayesmdimfile || !options->heating || ckpt_locus_skipped (options, locus))
    return;
  ckpt_filename (options, locus, name);
  if ((f = fopen (name, "w")) == NULL)
    return;
  fprintf (f, "migrate-ckpt 1 %li %li %d\n", locus, hc, TI_NBINS);
  fprintf (f, "%.17g %.17g %.17g\n", world->am[locus], world->hmscale[locus], world->hm[locus]);
  for (i = 0; i < hc; i++)
    fprintf (f, "%.17g %.17g %.17g\n", world->bf[locus * hc + i], world->steppingstones[locus * hc + i],
             world->steppingstone_scalars[locus * hc + i]);
  for (i = 0; i < 3 * TI_NBINS; i++)
    fprintf (f, "%.17g\n",
             world->tibins != NULL ? world->tibins[3 * TI_NBINS * locus + i] : 0.0);
  fclose (f);
}

/// a fresh run (no recover) removes checkpoint files of an earlier run
void ckpt_remove_all (option_fmt *options, long loci)
{
  char name[LINESIZE];
  long locus;
  if (!options->has_bayesmdimfile || options->checkpointing)
    return;
  for (locus = 0; locus < loci; locus++)
    {
      ckpt_filename (options, locus, name);
      remove (name);
    }
}

/// a recovered run: the accumulators of the skipped loci from their files
void ckpt_restore (world_fmt *world, option_fmt *options)
{
  const long hc = world->options->heated_chains;
  char name[LINESIZE];
  long locus, i;
  if (!options->checkpointing || !options->heating)
    return;
  for (locus = 0; locus < world->loci; locus++)
    {
      FILE *f;
      long l2, hc2, nb2, version;
      if (!ckpt_locus_skipped (options, locus))
        continue;
      ckpt_filename (options, locus, name);
      if ((f = fopen (name, "r")) == NULL
          || fscanf (f, "migrate-ckpt %li %li %li %li", &version, &l2, &hc2, &nb2) != 4
          || l2 != locus || hc2 != hc || nb2 != TI_NBINS)
        {
          if (f != NULL)
            fclose (f);
          warning ("recover: no checkpoint of the marginal-likelihood sums for locus %li (%s);"
                   " its stepping-stone value is not available\n", locus + 1, name);
          continue;
        }
      if (fscanf (f, "%lf %lf %lf", &world->am[locus], &world->hmscale[locus], &world->hm[locus]) != 3)
        warning ("recover: %s is incomplete\n", name);
      for (i = 0; i < hc; i++)
        if (fscanf (f, "%lf %lf %lf", &world->bf[locus * hc + i], &world->steppingstones[locus * hc + i],
                    &world->steppingstone_scalars[locus * hc + i]) != 3)
          warning ("recover: %s is incomplete\n", name);
      for (i = 0; i < 3 * TI_NBINS; i++)
        {
          double tb = 0.0;
          if (fscanf (f, "%lf", &tb) != 1)
            warning ("recover: %s is incomplete\n", name);
          else if (world->tibins != NULL)
            world->tibins[3 * TI_NBINS * locus + i] = tb;
        }
      fclose (f);
    }
}

/*------------------------------------------------------------------------
  Prior mass of the genealogy prior with growth (2026-12-02).

  With exponential growth Theta_i(t) = Theta_i exp(-g_i t) (t backward)
  and g_i < 0, the coalescence rate k(k-1) exp(g_i t) / Theta_i decays and
  its integral to infinity is finite: a genealogy may never reach its MRCA.
  p(G|phi) then integrates to P_c(phi) < 1 over the genealogies that do,
  and the power posterior at beta = 0 has the mass
      Z_l(0) = E_prior[P_c(phi)] < 1,
  while thermodynamic integration and stepping stones assume Z(0) = 1:
  every per-locus marginal likelihood was too high by -log Z_l(0) (0.6 per
  locus with a growth prior U(-1000, 1000), so a growth model beat the
  constant model on constant-size data). growth_prior_logmass() estimates
  log Z_l(0) by drawing phi from the prior (importance draws: uniform, or
  log-uniform for positive parameters with a wide range, weighted by the
  prior density) and simulating the structured coalescent with growth with
  the rates of probg_treetimes_local(): coalescence k(k-1) e^{g t} /
  (r h Theta) (r = locus rate, h = inheritance scalar), migration per
  lineage M / r along every route (migration_M(), so xNm entries are
  M = xNm / Theta), tips entering at their dates (find_tipdate()). A draw
  fails when the coalescence hazard still possible for the remaining
  lineages falls below 1e-12. Own random stream: the MCMC is unchanged.
  Splits: each lineage in a daughter population crosses into the parent at
  its own time (Normal(D, S) truncated to (t, D max], or exponential with
  mean D), routes into a daughter close at its D, D and S come from their
  priors (tree order enforced). skyline=PARAM: Theta tau_s in segment s, a
  free ('*') Theta restarting its growth at the segment start, migration
  rates times their multipliers, the multipliers drawn from their prior.
  Not simulated with Weibull splits, divergence-order=RANK, splitstd-cv or
  Mittag-Leffler: 0 when
  no root population of the split tree can have a negative growth rate
  (every lineage reaches one and then coalesces), NAN otherwise.
------------------------------------------------------------------------*/
#define GZ_DRAWS 20000
#define GZ_MAXEVENTS 2000000L

typedef struct { unsigned long long s; } gz_rng;

static double gz_unif (gz_rng *r)
{   /* splitmix64 */
  unsigned long long z = (r->s += 0x9E3779B97F4A7C15ULL);
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return ((double) (z >> 11) + 0.5) / 9007199254740992.0;
}

/* a draw from [lo, hi], its log importance weight log prior - log q */
static double gz_draw (world_fmt *world, long p, gz_rng *r, double *logw)
{
  const double lo = world->bayes->minparam[p], hi = world->bayes->maxparam[p];
  double x;
  if (!(hi > lo))
    return lo;
  if (lo > 0.0 && hi / lo > 1000.0)
    {
      x = exp (log (lo) + (log (hi) - log (lo)) * gz_unif (r));
      *logw += scaling_prior_joint (world, p, x) + log (x) + log (log (hi) - log (lo));
    }
  else
    {
      x = lo + (hi - lo) * gz_unif (r);
      *logw += scaling_prior_joint (world, p, x) + log (hi - lo);
    }
  return x;
}

/* the coalescence and migration hazard over the next d time units */
static double gz_hazard (double d, double m, const double *a, const double *gg, long n)
{
  double h = m * d;
  long p;
  for (p = 0; p < n; p++)
    if (a[p] > 0.0)
      h += fabs (gg[p]) > 1e-12 ? a[p] * expm1 (gg[p] * d) / gg[p] : a[p] * d;
  return h;
}

/* standard normal and exponential variates from the private stream */
static double gz_norm (gz_rng *r)
{
  const double u1 = gz_unif (r), u2 = gz_unif (r);
  return sqrt (-2.0 * log (u1)) * cos (6.283185307179586 * u2);
}

/* a standard normal above a (and at most b): plain rejection for a <= 0.5,
   Robert's (1995) exponential proposal in the tail */
static double gz_tnorm (gz_rng *r, double a, double b)
{
  long tries;
  for (tries = 0; tries < 100000; tries++)
    {
      double z;
      if (a <= 0.5)
        z = gz_norm (r);
      else
        {
          const double lam = 0.5 * (a + sqrt (a * a + 4.0));
          z = a - log (gz_unif (r)) / lam;
          if (gz_unif (r) > exp (-0.5 * (z - lam) * (z - lam)))
            continue;
        }
      if (z > a && z <= b)
        return z;
    }
  return a;
}

typedef struct {
  long nl;          /* live lineages */
  long *lpop;       /* their populations */
  double *cross;    /* their split (crossing) times, HUGE_VAL when none */
  long *k;          /* lineages per population */
  long *split;      /* per population: the split that created it (it is the daughter), -1 */
  double *gate;     /* per population: D of that split (migration into it closes), HUGE_VAL */
  long nseg;        /* skyline=PARAM segments (1 without) */
} gz_ws;

/* skyline=PARAM segment of time t and the multiplier of parameter k there */
static long gz_seg (world_fmt *world, const gz_ws *w, double t)
{
  long s = w->nseg - 1;
  while (s > 0 && t < world->times[s])
    s--;
  return s;
}

static double gz_tau (world_fmt *world, const gz_ws *w, long s, long k)
{
  return w->nseg > 1 ? world->timek[s * world->numpop2 + k] : 1.0;
}

/* origin of pop's growth clock in segment s: a Theta with free multipliers
   restarts its growth at every segment start (mlh_gstart()) */
static double gz_gstart (world_fmt *world, const gz_ws *w, long pop, long s)
{
  if (w->nseg <= 1 || s <= 0 || world->skymodel2 == NULL || world->skymodel2[pop] != '*')
    return 0.0;
  return world->times[s];
}

/* crossing time of a lineage in daughter population pop at time t: the
   sampler's split clock (speciate.c): Normal(D, S) truncated to (t, D max],
   or exponential with mean D */
static double gz_cross (world_fmt *world, gz_rng *r, long pop, double t, const gz_ws *w)
{
  const long c = w->split[pop];
  if (c < 0)
    return HUGE_VAL;
  const species_fmt *sp = &world->species_model[c];
  const double D = world->param0[sp->paramindex_mu];
  const double S = world->param0[sp->paramindex_sigma];
  if (world->species_model_dist == EXP_DIST)
    return t - D * log (gz_unif (r));
  const double b1 = (sp->max > sp->min) ? sp->max : HUGE_VAL;
  if (!(S > 0.0))
    return D > t ? D : t;
  const double z = gz_tnorm (r, (t - D) / S, isfinite (b1) ? (b1 - D) / S : HUGE_VAL);
  return D + S * z;
}

static void gz_add (gz_ws *w, long pop, double cross)
{
  w->lpop[w->nl] = pop;
  w->cross[w->nl] = cross;
  w->nl++;
  w->k[pop]++;
}

static void gz_remove (gz_ws *w, long i)
{
  w->k[w->lpop[i]]--;
  w->nl--;
  w->lpop[i] = w->lpop[w->nl];
  w->cross[i] = w->cross[w->nl];
}

/* the i-th lineage (0-based) of population pop */
static long gz_pick (const gz_ws *w, long pop, long i)
{
  long q;
  for (q = 0; q < w->nl; q++)
    if (w->lpop[q] == pop && i-- == 0)
      return q;
  return -1;
}

/* per-lineage migration rate out of pop (backward) at time t: routes into a
   daughter population close at its D (species_mig_gate()) */
static double gz_route_rate (world_fmt *world, long e, long pop, long s, double mu_rate, const gz_ws *w)
{
  if (world->options->custm2[e] == '0')
    return 0.0;
  return world->data->geo[e] * migration_M (world, e, pop) * gz_tau (world, w, s, e) / mu_rate;
}

static double gz_migrate_rate (world_fmt *world, long pop, double t, double mu_rate, const gz_ws *w)
{
  const long s = gz_seg (world, w, t);
  double m = 0.0;
  long e, from, to;
  for (e = world->mstart[pop]; e < world->mend[pop]; e++)
    {
      m2mm (e, world->numpop, &from, &to);
      if (t < w->gate[from])
        m += gz_route_rate (world, e, pop, s, mu_rate, w);
    }
  return m;
}

/* one genealogy from the prior at world->param0 / world->growth: TRUE when
   it reaches its MRCA. tdate: per population the sorted sampling times */
static boolean gz_simulate (world_fmt *world, gz_rng *r, long *ntip, double **tdate,
                            double theta_rate, double mu_rate, gz_ws *w, long *capped)
{
  const long numpop = world->numpop;
  const MYREAL *geo = world->data->geo;
  const long nh = numpop;
  long pop, e, pending = 0, events = 0;
  long *next = (long *) mycalloc ((size_t) numpop, sizeof (long));
  double t = 0.0;
  double a[64], gg[64], mig[64], rc[64];
  boolean ok = FALSE;
  w->nl = 0;
  for (pop = 0; pop < numpop; pop++)
    {
      const long gw = (world->has_growth && world->options->growpops[pop] != 0) ? world->options->growpops[pop] - 1 : -1;
      gg[pop] = gw >= 0 ? world->growth[gw] : 0.0;
      w->k[pop] = 0;
      pending += ntip[pop];
    }
  for (pop = 0; pop < numpop; pop++)
    while (next[pop] < ntip[pop] && tdate[pop][next[pop]] <= 0.0)
      {
        gz_add (w, pop, gz_cross (world, r, pop, 0.0, w));
        next[pop]++;
        pending--;
      }
  while (TRUE)
    {
      if (w->nl <= 1 && pending == 0)
        {
          ok = TRUE;
          break;
        }
      /* the next scheduled change: a sample, a crossing, a gate */
      double ts = HUGE_VAL;
      long spop = -1, sline = -1, i;
      char skind = 0;
      for (pop = 0; pop < numpop; pop++)
        if (next[pop] < ntip[pop] && tdate[pop][next[pop]] < ts)
          {
            ts = tdate[pop][next[pop]];
            spop = pop;
            skind = 's';
          }
      for (i = 0; i < w->nl; i++)
        if (w->cross[i] < ts)
          {
            ts = w->cross[i];
            sline = i;
            skind = 'c';
          }
      for (pop = 0; pop < numpop; pop++)
        if (w->gate[pop] > t && w->gate[pop] < ts)
          {
            ts = w->gate[pop];
            skind = 'g';
          }
      const long seg = gz_seg (world, w, t);
      if (seg + 1 < w->nseg && world->times[seg + 1] < ts)
        {
          ts = world->times[seg + 1];
          skind = 'b';
        }
      /* rates on [t, ts) */
      double m = 0.0, sup = 0.0;
      boolean infinite = FALSE, now = FALSE;
      long nowpop = -1;
      for (pop = 0; pop < numpop; pop++)
        {
          const double x = theta_rate * world->param0[pop] * gz_tau (world, w, seg, pop);
          a[pop] = 0.0;
          mig[pop] = w->k[pop] > 0 ? gz_migrate_rate (world, pop, t, mu_rate, w) : 0.0;
          m += w->k[pop] * mig[pop];
          if (w->k[pop] < 2)
            continue;
          const double la = log ((double) (w->k[pop] * (w->k[pop] - 1)) / x) + gg[pop] * (t - gz_gstart (world, w, pop, seg));
          if (la > 600.0)
            {
              now = TRUE;
              nowpop = pop;
              continue;
            }
          a[pop] = exp (la);
          if (gg[pop] >= 0.0)
            infinite = TRUE;
          else
            sup += a[pop] / (-gg[pop]);
        }
      if (now)
        {   /* a rate beyond e^600: two lineages of that population coalesce at once */
          gz_remove (w, gz_pick (w, nowpop, 0));
          gz_remove (w, gz_pick (w, nowpop, 0));
          gz_add (w, nowpop, gz_cross (world, r, nowpop, t, w));
          continue;
        }
      if (m > 0.0)
        infinite = TRUE;
      if (!isfinite (ts) && m > 0.0)
        {   /* every lineage in a population without a split ahead: fail when
               the coalescence hazard left, for all lineages in every such
               population, is negligible; a population with g >= 0 completes */
          boolean anygrow = FALSE;
          double bound = 0.0;
          for (pop = 0; pop < numpop; pop++)
            {
              if (w->split[pop] >= 0)
                continue;
              const double x = theta_rate * world->param0[pop] * gz_tau (world, w, seg, pop);
              if (gg[pop] >= 0.0)
                {
                  anygrow = TRUE;
                  break;
                }
              bound += (double) w->nl * (w->nl - 1) / x * exp (gg[pop] * (t - gz_gstart (world, w, pop, seg))) / (-gg[pop]);
            }
          if (!anygrow && bound < 1e-12)
            break;
        }
      if (++events > GZ_MAXEVENTS)
        {
          (*capped)++;
          ok = TRUE;   /* counted as complete; reported */
          break;
        }
      const double E = -log (gz_unif (r));
      const double dmax = ts - t;
      double lo = 0.0, hi;
      int it;
      if (isfinite (dmax) && gz_hazard (dmax, m, a, gg, nh) < E)
        {   /* nothing before the scheduled change */
          t = ts;
          if (skind == 's')
            {
              gz_add (w, spop, gz_cross (world, r, spop, t, w));
              next[spop]++;
              pending--;
            }
          else if (skind == 'c')
            {   /* the lineage moves into the parent population */
              const long parent = world->species_model[w->split[w->lpop[sline]]].from;
              gz_remove (w, sline);
              gz_add (w, parent, gz_cross (world, r, parent, t, w));
            }
          continue;
        }
      if (isfinite (dmax))
        hi = dmax;
      else
        {
          if (!infinite && sup < E)
            break;   /* never */
          hi = 1e-6;
          while (gz_hazard (hi, m, a, gg, nh) < E && hi < 1e300)
            hi *= 2.0;
        }
      for (it = 0; it < 200 && hi - lo > 1e-14 * hi; it++)
        {
          const double mid = 0.5 * (lo + hi);
          if (gz_hazard (mid, m, a, gg, nh) < E)
            lo = mid;
          else
            hi = mid;
        }
      t += hi;
      double tot = m, u;
      for (pop = 0; pop < numpop; pop++)
        {
          rc[pop] = a[pop] > 0.0 ? a[pop] * exp (gg[pop] * hi) : 0.0;
          tot += rc[pop];
        }
      u = gz_unif (r) * tot;
      for (pop = 0; pop < numpop; pop++)
        {
          if (u < rc[pop])
            {   /* two random lineages of pop coalesce */
              long kk, i1;
              for (kk = 0; kk < 2; kk++)
                {
                  i1 = (long) (gz_unif (r) * w->k[pop]);
                  if (i1 >= w->k[pop])
                    i1 = w->k[pop] - 1;
                  gz_remove (w, gz_pick (w, pop, i1));
                }
              gz_add (w, pop, gz_cross (world, r, pop, t, w));
              break;
            }
          u -= rc[pop];
        }
      if (pop < numpop)
        continue;
      for (pop = 0; pop < numpop; pop++)
        {   /* a migration out of pop along one of its open routes */
          const double rp = w->k[pop] * mig[pop];
          if (u < rp && w->k[pop] > 0)
            {
              double v = u / w->k[pop];
              long qi = (long) (gz_unif (r) * w->k[pop]);
              if (qi >= w->k[pop])
                qi = w->k[pop] - 1;
              const long q = gz_pick (w, pop, qi);
              for (e = world->mstart[pop]; e < world->mend[pop]; e++)
                {
                  long from, to;
                  m2mm (e, numpop, &from, &to);
                  if (!(t - hi < w->gate[from]))
                    continue;
                  const double rr = gz_route_rate (world, e, pop, gz_seg (world, w, t - hi), mu_rate, w);
                  if (v < rr)
                    {
                      gz_remove (w, q);
                      gz_add (w, from, gz_cross (world, r, from, t, w));
                      break;
                    }
                  v -= rr;
                }
              break;
            }
          u -= rp;
        }
    }
  myfree (next);
  return ok;
}

/// log Z_l(0) of one locus (<= 0): 0 when no growth rate can be negative;
/// NAN for models it does not handle. err: its Monte Carlo error.
double growth_prior_logmass (world_fmt *world, option_fmt *options, long locus, double *err)
{
  const long numpop = world->numpop, npx = world->numparamcumvec[SPLITSTDPRIOR];
  long pop, p, j, d;
  boolean neg = FALSE;
  *err = 0.0;
  if (!world->has_growth)
    return 0.0;
  boolean *negpop = (boolean *) mycalloc ((size_t) numpop, sizeof (boolean));
  for (pop = 0; pop < numpop; pop++)
    if (world->options->growpops[pop] != 0)
      {
        p = npx + pop;
        if (world->bayes->minparam[p] < 0.0
            || (world->bayes->maxparam[p] <= world->bayes->minparam[p] && world->growth[world->options->growpops[pop] - 1] < 0.0))
          negpop[pop] = neg = TRUE;
      }
  /* splits are simulated with the normal (sharp: S -> 0) and exponential
     split clocks, tree order or none, S as its own parameter; Weibull,
     divergence-order=RANK and splitstd-cv are not */
  const boolean split_ok = !world->has_speciation
    || ((world->species_model_dist == NORMAL_DIST || world->species_model_dist == NORMALSHORTCUT_DIST
         || world->species_model_dist == EXP_DIST)
        && world->options->divergence_order != DIVORDER_RANK && !world->options->splitstd_cv);
  if (neg && (!split_ok || world->has_mlalpha || numpop > 64))
    {   /* not simulated; but every lineage ends in a root population of the
           split tree (a population that never splits off another): when no
           root can have a negative growth rate, every genealogy completes */
      boolean rootneg = FALSE;
      for (pop = 0; pop < numpop; pop++)
        {
          boolean child = FALSE;
          for (j = 0; world->has_speciation && j < world->species_model_size; j++)
            if (world->species_model[j].to == pop)
              child = TRUE;
          if (!child && negpop[pop])
            rootneg = TRUE;
        }
      myfree (negpop);
      return rootneg ? NAN : 0.0;
    }
  myfree (negpop);
  if (!neg)
    return 0.0;
  const double mu_rate = world->options->mu_rates[locus];
  const double theta_rate = mu_rate * world->options->inheritance_scalars[locus];
  const long genomes = number_genomes (world->options->datatype);
  /* tips per population and their times (mutation scale) */
  long *ntip = (long *) mycalloc ((size_t) numpop, sizeof (long));
  double **tdate = (double **) mycalloc ((size_t) numpop, sizeof (double *));
  for (pop = 0; pop < numpop; pop++)
    {
      /* tips: the individuals (a random subset) times the genomes per
         individual, as buildtree() counts them (numalleles there) */
      const long nind = world->data->numind[pop][locus];
      const long top = (options->randomsubset > 0 && options->randomsubset < nind) ? options->randomsubset : nind;
      ntip[pop] = top * genomes;
      tdate[pop] = (double *) mycalloc ((size_t) (ntip[pop] + 1), sizeof (double));
      for (j = 0; j < ntip[pop]; j++)
        {
          double dt = 0.0;
          if (world->options->has_datefile && nind > 0)
            {   /* a random subset's own dates are not known here: spread */
              const long ind = (j * nind) / ntip[pop];
              dt = world->data->sampledates[pop][locus][ind].date * world->options->generation_year
                * world->options->meanmu[locus] * mu_rate;
            }
          tdate[pop][j] = dt;
        }
      qsort (tdate[pop], (size_t) ntip[pop], sizeof (double), numcmp);
    }
  /* save the state the draws overwrite */
  const long np = world->numparam;
  double *save = (double *) mycalloc ((size_t) np, sizeof (double));
  double *gsave = (double *) mycalloc ((size_t) (world->grownum + 1), sizeof (double));
  memcpy (save, world->param0, sizeof (double) * (size_t) np);
  memcpy (gsave, world->growth, sizeof (double) * (size_t) world->grownum);
  long ntot = 0;
  for (pop = 0; pop < numpop; pop++)
    ntot += ntip[pop];
  gz_ws w;
  w.lpop = (long *) mycalloc ((size_t) (ntot + 2), sizeof (long));
  w.cross = (double *) mycalloc ((size_t) (ntot + 2), sizeof (double));
  w.k = (long *) mycalloc ((size_t) numpop, sizeof (long));
  w.split = (long *) mycalloc ((size_t) numpop, sizeof (long));
  w.gate = (double *) mycalloc ((size_t) numpop, sizeof (double));
  for (pop = 0; pop < numpop; pop++)
    w.split[pop] = -1;
  w.nseg = (world->options->skyline_param && world->timeelements > 2 && world->timek != NULL) ? world->timeelements - 1 : 1;
  const long ntk = w.nseg > 1 ? world->timeelements * world->numpop2 : 0;
  double *tksave = ntk > 0 ? (double *) mycalloc ((size_t) ntk, sizeof (double)) : NULL;
  if (ntk > 0)
    memcpy (tksave, world->timek, sizeof (double) * (size_t) ntk);
  for (j = 0; world->has_speciation && j < world->species_model_size; j++)
    w.split[world->species_model[j].to] = j;
  double *lw = (double *) mycalloc ((size_t) GZ_DRAWS, sizeof (double));
  char *okv = (char *) mycalloc ((size_t) GZ_DRAWS, sizeof (char));
  gz_rng r;
  long capped = 0;
  r.s = 0x5DEECE66DULL ^ ((unsigned long long) options->inseed * 1000003ULL) ^ (unsigned long long) (locus + 1) * 0x9E3779B97F4A7C15ULL;
  for (d = 0; d < GZ_DRAWS; d++)
    {
      double logw = 0.0;
      long q;
      memcpy (world->param0, save, sizeof (double) * (size_t) np);
      for (p = 0; p < npx; p++)
        {
          boolean use = p < world->numpop2;   /* Theta, M, and the split D and S */
          for (j = 0; !use && world->has_speciation && j < world->species_model_size; j++)
            if (p == world->species_model[j].paramindex_mu || p == world->species_model[j].paramindex_sigma)
              use = TRUE;
          if (!use)
            continue;
          if (shortcut (p, world, &q))
            {
              if (q >= 0 && q < p)
                world->param0[p] = world->param0[q];   /* tied: as its representative */
              continue;                                 /* fixed ('0', 'c') */
            }
          world->param0[p] = gz_draw (world, p, &r, &logw);
        }
      for (j = 0; j < world->grownum; j++)
        {
          long pp = -1;
          for (pop = 0; pop < numpop; pop++)
            if (world->options->growpops[pop] == j + 1)
              {
                pp = npx + pop;
                break;
              }
          if (pp < 0)
            continue;
          if (world->bayes->maxparam[pp] > world->bayes->minparam[pp])
            world->growth[j] = gz_draw (world, pp, &r, &logw);
        }
      if (w.nseg > 1)
        {   /* skyline multipliers of the free entries: their prior (random walk
               on log tau from tau = 1, or log-uniform), within exp(+-SKYLINE_HISTMAX) */
          long kk, ss;
          memcpy (world->timek, tksave, sizeof (double) * (size_t) ntk);
          for (kk = 0; kk < world->numpop2; kk++)
            {
              double x = 0.0;
              if (world->skymodel2[kk] != '*')
                continue;
              for (ss = 1; ss < w.nseg; ss++)
                {
                  if (world->skyptype[kk] == SKYPRIOR_LOGUNIFORM)
                    x = log (world->skypa[kk]) + (log (world->skypb[kk]) - log (world->skypa[kk])) * gz_unif (&r);
                  else
                    x += world->skypa[kk] * gz_norm (&r);
                  if (fabs (x) > SKYLINE_HISTMAX)
                    logw = -HUGE_VAL;
                  world->timek[ss * world->numpop2 + kk] = exp (x);
                }
            }
        }
      for (pop = 0; pop < numpop; pop++)
        w.gate[pop] = w.split[pop] >= 0 ? world->param0[world->species_model[w.split[pop]].paramindex_mu] : HUGE_VAL;
      if (world->has_speciation && world->options->divergence_order == DIVORDER_TREE)
        {   /* a split is younger than the split that created its ancestor */
          long c2, c3;
          for (c2 = 0; c2 < world->species_model_size; c2++)
            for (c3 = 0; c3 < world->species_model_size; c3++)
              if (c3 != c2 && world->species_model[c3].to == world->species_model[c2].from
                  && world->param0[world->species_model[c2].paramindex_mu]
                     > world->param0[world->species_model[c3].paramindex_mu])
                logw = -HUGE_VAL;
        }
      lw[d] = logw;
      okv[d] = isfinite (logw) && gz_simulate (world, &r, ntip, tdate, theta_rate, mu_rate, &w, &capped) ? 1 : 0;
    }
  memcpy (world->param0, save, sizeof (double) * (size_t) np);
  memcpy (world->growth, gsave, sizeof (double) * (size_t) world->grownum);
  if (ntk > 0)
    {
      memcpy (world->timek, tksave, sizeof (double) * (size_t) ntk);
      myfree (tksave);
    }
  /* self-normalised: Z = sum w ok / sum w; error by the delta method */
  double mx = -HUGE_VAL, sw = 0.0, swo = 0.0, v = 0.0;
  for (d = 0; d < GZ_DRAWS; d++)
    if (lw[d] > mx)
      mx = lw[d];
  for (d = 0; d < GZ_DRAWS; d++)
    {
      const double wd = exp (lw[d] - mx);
      sw += wd;
      swo += wd * okv[d];
    }
  const double Z = swo / sw;
  for (d = 0; d < GZ_DRAWS; d++)
    {
      const double wd = exp (lw[d] - mx) / sw;
      v += wd * wd * (okv[d] - Z) * (okv[d] - Z);
    }
  *err = Z > 0.0 ? sqrt (v) / Z : HUGE_VAL;
  if (capped > 0)
    fprintf (stderr, "growth_prior_logmass: locus %ld, %ld of %d prior genealogies hit the event limit\n",
             locus + 1, capped, GZ_DRAWS);
  for (pop = 0; pop < numpop; pop++)
    myfree (tdate[pop]);
  myfree (tdate);
  myfree (ntip);
  myfree (save);
  myfree (gsave);
  myfree (w.lpop);
  myfree (w.cross);
  myfree (w.k);
  myfree (w.split);
  myfree (w.gate);
  myfree (lw);
  myfree (okv);
  return Z > 0.0 ? log (Z) : -HUGE_VAL;
}
