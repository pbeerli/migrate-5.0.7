/*------------------------------------------------------
 Bayesian inference
 of migration rate  and effectice population size
 using a Metropolis-Hastings Monte Carlo algorithm
 -------------------------------------------------------
 Bayesian   R O U T I N E S
 
 send questions concerning this software to:
 Peter Beerli
 beerli@fsu.edu
 
 Copyright 1997-2002 Peter Beerli and Joseph Felsenstein
 Copyright 2003-2008 Peter Beerli
 Copyright 2009-2018 Peter Beerli and Michal Palczewski
 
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
 
 $Id: bayes.c 2170 2013-09-19 12:08:27Z beerli $
 */
/*! \file bayes.c
 
 bayes.c contains functions to handle the Bayesian implementation of migrate
 it is triggered through the options->bayes_infer=TRUE.
 
 */
#include <assert.h>
#include <stdlib.h>
#include "definitions.h"
#include "migration.h"
#include "options.h"
#include "bayes.h"
#include "convergence.h"
#include "joint_combine.h"
#include "random.h"
#include "tools.h"
#include "sighandler.h"
#include "world.h"
#include "tree.h"
#include "slice.h"
#include "reporter.h"
#include "haplotype.h"
#include "mcmc.h"
#include "skyparam.h"
#include "speciate.h"
#include "correlation.h"
#include "autotune.h"
#include "priors.h"
#include "mittag_leffler.h"
#include "growth.h"
#include "mlalpha.h"
#include "savitzky_golay.h"
#include "kernel_smooth.h"
#ifdef PRETTY
#include "pretty.h"
#endif
#ifdef MPI
#include "migrate_mpi.h"
#else
extern int myID;
#endif
#include "mlf_hastings.h"

// counter for bayesallfile on a per locus basis
//extern long * mdimfilecount;
extern double page_height;

extern void reprecalc_world(world_fmt *world, long that);
#if defined(MPI) && !defined(PARALIO)
extern void print_marginal_like(float *temp, long *z, world_fmt * world);
#else
extern void print_marginal_like(char *temp, long *z, world_fmt * world);
#endif
extern void  print_marginal_order(char *buf, long *bufsize, world_fmt *world);

void  set_map_groups(long numpop, long t, long size, longpair *map, long lastold);
//boolean bayes_accept (MYREAL newval, MYREAL oldval, MYREAL heat, MYREAL hastingsratio);
void bayes_print_accept(FILE * file,  world_fmt *world);
//long bayes_update (world_fmt * world);

// function pointers for the bayes machinery

//MYREAL (**log_prior_ratio) (MYREAL, MYREAL, bayes_fmt *, long);
 logpriorratioptr * log_prior_ratio;
//MYREAL (*log_prior_ratiotheta) (MYREAL, MYREAL, bayes_fmt *, long);
//MYREAL (*log_prior_ratiomig) (MYREAL, MYREAL, bayes_fmt *, long);
//MYREAL (*log_prior_ratiospec) (MYREAL, MYREAL, bayes_fmt *, long);
//MYREAL (*log_prior_ratiorate) (MYREAL, MYREAL, bayes_fmt *, long);
//MYREAL (*log_prior_ratioall) (MYREAL, MYREAL, bayes_fmt *, long);

//MYREAL (**log_prior) (world_fmt *, long);//for heating
 logpriorptr * log_prior;
//MYREAL (*log_prior_theta) (world_fmt *, long);//for heating
//MYREAL (*log_prior_mig) (world_fmt *, long);//for heating
//MYREAL (*log_prior_spec) (world_fmt *, long);//for heating
//MYREAL (*log_prior_rate) (world_fmt *, long);//for heating
// for scaling multiple loci correctly
//
//MYREAL (**log_prior_1) (world_fmt *, long, MYREAL);
 logprior1ptr * log_prior_1;
// MYREAL (*log_prior_theta1) (world_fmt *, long, MYREAL);
// MYREAL (*log_prior_mig1) (world_fmt *, long, MYREAL);
// MYREAL (*log_prior_spec1) (world_fmt *, long, MYREAL);
// MYREAL (*log_prior_rate1) (world_fmt *, long, MYREAL);
//
//MYREAL (**propose_new) (MYREAL, long, bayes_fmt *, MYREAL *);
 profuncptr * propose_new;
// MYREAL (*propose_newtheta) (MYREAL, long, bayes_fmt *, MYREAL *);
// MYREAL (*propose_newmig) (MYREAL,  long, bayes_fmt *, MYREAL *);
// MYREAL (*propose_newspec) (MYREAL,  long, bayes_fmt *, MYREAL *);
// MYREAL (*propose_newrate) (MYREAL,  long, bayes_fmt *, MYREAL *);

//MYREAL (**hastings_ratio) (MYREAL , MYREAL, MYREAL, MYREAL, bayes_fmt *, long );
 hastratioptr * hastings_ratio;
// MYREAL (*hastings_ratiotheta) (MYREAL , MYREAL, MYREAL, MYREAL, bayes_fmt *, long );
// MYREAL (*hastings_ratiomig) (MYREAL , MYREAL, MYREAL, MYREAL, bayes_fmt *, long );
// MYREAL (*hastings_ratiospec) (MYREAL , MYREAL, MYREAL, MYREAL, bayes_fmt *, long );
// MYREAL (*hastings_ratiorate) (MYREAL , MYREAL, MYREAL, MYREAL, bayes_fmt *, long );


MYINLINE MYREAL probWait(long *lines,MYREAL *locallparam, long numpop, long numpop2,long skyz);
MYINLINE MYREAL skyprobWait(world_fmt *world, long *lines, MYREAL *locallparam, long numpop, long numpop2, long skyz);

void calculate_credibility_interval(world_fmt * world, long locus);
void calc_hpd_credibility(world_fmt *world,long locus, long numpop2, long numparam);
void bayes_combine_loci(world_fmt * world);
void print_locus_histogram_header(FILE *bayesfile, MYREAL *deltas, char *custm2, long numpop, long numparam, boolean usem, boolean mu, world_fmt *world);
void print_locus_histogram(FILE *bayesfile, world_fmt * world, long locus, long numparam);
void print_loci_histogram(FILE *bayesfile, world_fmt * world, long locus, long numparam);
void bayes_set_param(MYREAL *param, MYREAL newparam, long which, char *custm2, long numpop);
void adjust_bayes_min_max(world_fmt* world, MYREAL **mini, MYREAL **maxi, MYREAL **adjmini, MYREAL **adjmaxi);
void bayes_progress(world_fmt *world, long ten);
void init_global_function_arrays( long numparam);
void destroy_global_function_arrays(void);
void which_prior (prior_fmt *bayes_priors,  world_fmt *world);
void adjust_llocalparam(MYREAL *locallparam, world_fmt * world,  long locus,  long skyz);
MYREAL probg_treetimesCOMPLEX(world_fmt *world);
MYREAL scaling_prior(world_fmt *world, long numparam, MYREAL val);
void calculate_plotter_priors(world_fmt *world);
void print_bayes_verbose(long which, world_fmt *world, MYREAL newparam, boolean success);
MYREAL uniform_proposal(long which, world_fmt * world, MYREAL *oldparam, boolean *success);
void traverse_adjust(node *theNode, MYREAL new_old_ratio);
void recalc_timelist_1 (world_fmt * world, MYREAL new_old_ratio);
void bayes_save_parameter(world_fmt *world, long pnum, long step);
static void joint_keep_flagged_all(world_fmt *world, long loci);
MYINLINE  void select_prior_param(int selector, long i, bayes_fmt *bayes, prior_fmt *prior);
void construct_param_hist(world_fmt *world, long locus, long npa, long pa, long numbin, MYREAL *mini,
                          MYREAL *maxi, double **results,
                          long *total, MYREAL *themean, MYREAL *thestd);
void construct_locus_histogram(world_fmt *world, long locus, MYREAL *mini, MYREAL *maxi, double **results);
void find_bayes_min_max(world_fmt* world, MYREAL **mini, MYREAL **maxi, MYREAL **adjmaxi);
void print_param_order(char **buf, long *bufsize, long *allocbufsize, world_fmt *world);
void print_bayes_credibility(FILE *file, MYREAL *cred, long numpop);
void     find_bayes_mode(world_fmt *world, long locus, long numparam);
//##
#ifdef ZNZ
void	  print_bayes_tofile(znzFile mdimfile, MYREAL *params, bayes_fmt *bayes, world_fmt *world, long numpop2, long mdiminterval, long locus, long replicate, long step);
#else
void	  print_bayes_tofile(FILE *mdimfile, MYREAL *params, bayes_fmt *bayes, world_fmt *world, long numpop2, long mdiminterval, long locus, long replicate, long step);
#endif
#ifdef DEBUG
extern void print_bf_values(world_fmt * world);
#endif

void recalc_timelist (world_fmt * world, MYREAL new_ratio , MYREAL old_ratio);
void handle_averages(char representant, MYREAL newparam, long which, long numpop, char *custm2,  MYREAL * param);

MYREAL probg_treetimes_local(world_fmt* world, timelist_fmt * treetimes);
MYREAL probg_parts(world_fmt *world, timelist_fmt *treetimes);

/// \brief set param within min max
///
/* ---- histogram bins: uniform in the parameter, or in log(parameter) for a
   LOGUNIFORM prior (bayes->logbin); mini is the histogram's lower bound ---- */
long bayes_hist_bin (const bayes_fmt *bayes, long pa, MYREAL mini, MYREAL value)
{
  if (bayes->logbin[pa] > 0.0)
    return (value > 0.0 && mini > 0.0) ? (long) floor (log (value / mini) / bayes->deltahist[pa]) : 0;
  return (long) floor ((value - mini) / bayes->deltahist[pa]);
}

MYREAL bayes_hist_lower (const bayes_fmt *bayes, long pa, MYREAL mini, long bin)
{
  if (bayes->logbin[pa] > 0.0)
    return mini * exp ((MYREAL) bin * bayes->deltahist[pa]);
  return mini + (MYREAL) bin * bayes->deltahist[pa];
}

MYREAL bayes_hist_width (const bayes_fmt *bayes, long pa, MYREAL mini, long bin)
{
  if (bayes->logbin[pa] > 0.0)
    return bayes_hist_lower (bayes, pa, mini, bin) * expm1 (bayes->deltahist[pa]);
  return bayes->deltahist[pa];
}

MYREAL bayes_hist_mid (const bayes_fmt *bayes, long pa, MYREAL mini, long bin)
{
  return bayes_hist_lower (bayes, pa, mini, bin) + 0.5 * bayes_hist_width (bayes, pa, mini, bin);
}

void check_min_max_param(MYREAL *param0, MYREAL minparam, MYREAL maxparam)
{
    if(*param0 > maxparam)
        *param0 = maxparam;
    else
    {
        if(*param0 < minparam)
            *param0 = minparam;
    }
}

void init_global_function_arrays( long numparam)
{
    // windows pointer mockery needed here ?
    log_prior_ratio = (logpriorratioptr *) mycalloc(numparam , sizeof( MYREAL (*)  (MYREAL, MYREAL, bayes_fmt *, long)));
    log_prior = (logpriorptr *) mycalloc(numparam , sizeof( MYREAL (*)  (world_fmt *, long)));
    log_prior_1 = (logprior1ptr * ) mycalloc(numparam , sizeof( MYREAL (*)  (world_fmt *, long, MYREAL)));
    //  propose_new = (MYREAL (*) (MYREAL, long, bayes_fmt *, MYREAL *)) calloc(numparam , sizeof( MYREAL (*)  (MYREAL, long, bayes_fmt *, MYREAL *)));
    propose_new = (profuncptr *) mycalloc(numparam,sizeof(profuncptr));
    hastings_ratio = (hastratioptr *) mycalloc(numparam , sizeof(hastratioptr));
}

void destroy_global_function_arrays()
{
  myfree(log_prior_ratio);
  myfree(log_prior);
  myfree(log_prior_1);
  myfree(propose_new);
  myfree(hastings_ratio);
}

/// Map a parameter index to its prior GROUP (THETAPRIOR, MIGPRIOR, ...).
/// This mirrors the mapping done inline in bayes_update(); it is factored out
/// so that which_prior() and autotune_proposal() classify parameters the same
/// way. Note this is the parameter group, not the distribution kind.
/// TRUE if `which` is the spread (sigma) slot of a divergence model; the
/// divergence block holds (mu, sigma) pairs (speciate.c)
static boolean is_divergence_sigma(world_fmt *world, long which)
{
  long i;
  for (i = 0; i < world->species_model_size; i++)
    if (world->species_model[i].paramindex_sigma == which)
      return TRUE;
  return FALSE;
}

long prior_group_of(world_fmt *world, long which)
{
  const long numpop  = world->numpop;
  const long numpop2 = world->numpop2;
  const long npx = world->numparamcumvec[SPLITSTDPRIOR];
  const long npg = world->numparamcumvec[GROWTHPRIOR];
  if (which < numpop)
    return THETAPRIOR;
  if (which < numpop2)
    return MIGPRIOR;
  if (world->bayes != NULL && world->bayes->mu && which == numpop2)
    return RATEPRIOR;
  /* sigma slots used to be SPECIESTIMEPRIOR, so bayes-proposals=
     DIVERGENCESTD ... was never consulted */
  if (which < npx)
    return is_divergence_sigma(world, which) ? SPECIESSTDPRIOR : SPECIESTIMEPRIOR;
  if (which < npg)
    return GROWTHPRIOR;
  return MLFPRIOR;
}

/// \brief Decide which prior distribution for the THETA parameter to use
/// Decide which prior distribution to use for THETA: the functionpointers propose_newparam_x will hold
/// either the Exponential prior distribution or a Uniform prior distribution or .. other priors ..
/// each prior distribution has its own specific hastings ratio that will be calculated in the
/// function ptr hastings_ratio
void which_prior (prior_fmt *bayes_priors,  world_fmt *world)
{
  long kind;
  long i;
  long pa0;
  init_global_function_arrays(world->numparam);
  for (pa0=0; pa0<world->numparam; pa0++)
    {
      if(shortcut(pa0,world,&i))
            continue;
      
        kind = bayes_priors[i].kind;
        switch (kind)
        {
            case UNIFORMPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, bayes_fmt *, long)) log_prior_ratio_uni;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_uni;
                log_prior_1[i] = (MYREAL (*) (world_fmt *, long, MYREAL)) log_prior_uni1;
                propose_new[i] = (MYREAL (*) (MYREAL, long, world_fmt *, MYREAL *)) propose_uni_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_uni;
                break;
            case EXPPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_exp;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_exp;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_exp1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_exp_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long )) hastings_ratio_exp;
                break;
            case WEXPPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_wexp;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_wexp;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_wexp1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_expb_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_expb;
                break;
            case MULTPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL,bayes_fmt *, long)) log_prior_ratio_mult;
                log_prior[i] = (MYREAL (*) (world_fmt * , long)) log_prior_mult;
                log_prior_1[i] = (MYREAL (*) (world_fmt * ,  long, MYREAL)) log_prior_mult1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_mult_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long )) hastings_ratio_mult;
                break;
            case BETAPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_beta;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_beta;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_beta1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_beta_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_beta;
                break;
            case GAMMAPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_gamma;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_gamma;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_gamma1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_gamma_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_gamma;
                break;
            case NORMALPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_normal;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_normal;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_normal1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_normal_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_normal;
                break;
            case WGAMMAPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_wgamma;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_wgamma;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_wgamma1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_wgamma_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_wgamma;
                break;
            case WBETAPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_wbeta;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_wbeta;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_wbeta1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_wbeta_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_wbeta;
                break;
            case LOGUNIFORMPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, bayes_fmt *, long)) log_prior_ratio_logunif;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_logunif;
                log_prior_1[i] = (MYREAL (*) (world_fmt *, long, MYREAL)) log_prior_logunif1;
                propose_new[i] = (MYREAL (*) (MYREAL, long, world_fmt *, MYREAL *)) propose_logunif_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_logunif;
                break;
            case WNORMALPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL,  MYREAL, bayes_fmt *, long)) log_prior_ratio_wnormal;
                log_prior[i] = (MYREAL (*) (world_fmt *, long)) log_prior_wnormal;
                log_prior_1[i] = (MYREAL (*) (world_fmt *,  long, MYREAL)) log_prior_wnormal1;
                propose_new[i] = (MYREAL (*) (MYREAL,  long, world_fmt *, MYREAL * )) propose_wnormal_newparam;
                hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_wnormal;
                break;
            default:
                error("Prior distribution hookup failed");
                //break;
        }
        // A multiplicative (log-scale) proposal is a property of the PROPOSAL,
        // not of the prior, so only the proposal and its Jacobian are swapped;
        // log_prior_ratio/log_prior stay those of the chosen prior. This is
        // what MULTPRIOR got wrong: it replaced the prior ratio with the
        // Jacobian as well, so the Jacobian was counted twice.
        if (world->options->multiplier_proposal[prior_group_of(world, i)])
          {
            propose_new[i] = (MYREAL (*) (MYREAL, long, world_fmt *, MYREAL *)) propose_mult_newparam;
            hastings_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, MYREAL, MYREAL, bayes_fmt *, long)) hastings_ratio_mult;
            /* the independence-draw priors' ratios are 0 (their own proposal
               cancels the prior); with another proposal the density ratio is
               needed, which the windowed variants compute */
            switch (kind)
              {
              case EXPPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, bayes_fmt *, long)) log_prior_ratio_wexp;
                break;
              case GAMMAPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, bayes_fmt *, long)) log_prior_ratio_wgamma;
                break;
              case NORMALPRIOR:
                log_prior_ratio[i] = (MYREAL (*) (MYREAL, MYREAL, bayes_fmt *, long)) log_prior_ratio_wnormal;
                break;
              case LOGUNIFORMPRIOR:   /* delta is the log-window width */
                propose_new[i] = (MYREAL (*) (MYREAL, long, world_fmt *, MYREAL *)) propose_mult_log_newparam;
                break;
              default:
                break;
              }
          }
    }
}

/// \brief fixes start parameter that are outside of the bayesian mini/maxi values
///
/// Fixes parameter start values that are outside of the Bayesian minimum and maximum
/// values. Only called in a Bayesian analysis
void bayes_check_and_fix_param(world_fmt *world)
{
     long i;
    //    long frompop, topop;
    //MYREAL theta;
     const  long npp = world->numparam;//world->numpop2 + ( long) world->bayes->mu + 2 * world->species_model_size + world->grownum;
    MYREAL *maxparam = world->bayes->maxparam;
    MYREAL *minparam = world->bayes->minparam;
    
    for (i=0; i< npp; i++)
    {
        check_min_max_param(&world->param0[i],minparam[i],maxparam[i]);
    }
}


void adjust_llocalparam(MYREAL *locallparam, world_fmt * world,  long locus,  long skyz)
{
     long msta;
     long msto;
     long r;
     long j;
     long numpop = world->numpop;
     long numpop2 = world->numpop2;
    
    const MYREAL *geo = world->data->geo;
    const MYREAL *lgeo = world->data->lgeo;
    const MYREAL mu_rate = world->options->mu_rates[locus];
    const MYREAL lmu_rate = world->options->lmu_rates[locus];
    const MYREAL  inheritance = world->options->inheritance_scalars[locus];
    const MYREAL linheritance = log(inheritance);
    MYREAL *param0 = world->param0;
    MYREAL *localparam;
    MYREAL *sm;
    MYREAL *skyparam;
    MYREAL pk;
     long s = skyz * (numpop2);
    localparam = locallparam + numpop2;
    sm = localparam + numpop;
    skyparam = sm + numpop;
    for (r = 0; r < numpop; r++)
    {
        locallparam[r] = LOG2 - (log(skyparam[s+r]*param0[r]) + linheritance + lmu_rate);
        localparam[r] = -1. / (skyparam[s+r]*param0[r] * mu_rate * inheritance);
        msta = world->mstart[r];
        msto = world->mend[r];
        sm[r] = 0.0;
        for (j = msta; j < msto; j++)
        {
            if (param0[j] > 0.0)
	      {
		pk = migration_M(world, j, r);   /* M, or xNm/Theta (use-M=NO, S/M entries) */
		sm[r] -= skyparam[s+j] * geo[j] * pk / mu_rate;
		locallparam[j] = LOG(skyparam[s+j] * pk) + lgeo[j] - lmu_rate;
	      }
        }
    }
}

extern long m2mmm(long frompop, long topop, long numpop);
/*MYREAL probg_treetimes(world_fmt *world)
{
  for(i=1; i<T-1;i++)
    {
      tli1 = &tl[i-1];
      t0 = tli1->age;
      tli = &tl[i];
      t1 = tli->age; 
      k = tli->lineages;
      type = tli->eventnode->type;
      
      deltatime = t0 - t1; // should be negative
      sumprob += deltatime * probWait(k,locallparam, world->numpop, world->numpop2, skyz);//theta and M
      sumprob += deltatime * wait_event_species(world,tli,tli1->age,tli->age,TRUE,&eventprob);
    }
}
*/
//MYREAL probg_treetimesSIMPLE(world_fmt* world)

MYREAL probg_treetimes(world_fmt* world)
{
    /* Mittag-Leffler: every population runs its own clock with its own
       alpha (mlf_hastings.c); only a divergence distribution other than
       normal or exponential still uses the interval density below */
    if (mlh_density_applies(world))
      {
#ifdef MIGRATE_MLH_VERIFY
        /* for alpha = 1 both densities describe the structured coalescent
           (with growth) */
        static MYREAL worst = 0.0;
        MYREAL pp = mlh_probg_treetimes(world);
        long pop;
        boolean alpha1 = TRUE;
        for (pop = 0; pop < world->numpop; pop++)
          if (mlh_alpha(world, pop) < 1.0)
            alpha1 = FALSE;
        if (alpha1 && (world->has_growth || world->timeelements > 2 || world->has_speciation
                       || world->options->has_datefile))
          {
            MYREAL pi = probg_treetimes_local(world, world->treetimes);
            if (fabs(pp - pi) > worst)
              {
                worst = fabs(pp - pi);
                fprintf(stderr, "MLHVERIFY probg per-pop vs interval density (growth, segments or divergence): worst |diff| = %g (logp %g)\n",
                        worst, pp);
              }
          }
        return pp;
#else
        return mlh_probg_treetimes(world);
#endif
      }
    return probg_parts(world, world->treetimes);
}

/* the immigration routes of every population with a nonzero rate and their
   rates, once per density call: the waiting term of an interval used to
   call migration_M() for all numpop - 1 routes of every population
   (numpop^2 per interval; mostly fixed zeros in stepping-stone models).
   Skipped routes contribute exactly 0, so the sums are unchanged. */
static void probg_routes(world_fmt *world, const MYREAL *geo, long **route, long **nroute, MYREAL **mval)
{
  static long *r = NULL, *nr = NULL;
  static MYREAL *mv = NULL;
  static long alloc = 0;
  long pop, pop2;
  if (alloc < world->numpop2)
    {
      r = (long *) myrealloc (r, sizeof (long) * (size_t) world->numpop2);
      nr = (long *) myrealloc (nr, sizeof (long) * (size_t) world->numpop2);
      mv = (MYREAL *) myrealloc (mv, sizeof (MYREAL) * (size_t) world->numpop2);
      alloc = world->numpop2;
    }
  for (pop = 0; pop < world->numpop; pop++)
    {
      nr[pop] = 0;
      for (pop2 = world->mstart[pop]; pop2 < world->mend[pop]; pop2++)
        {
          mv[pop2] = migration_M(world, pop2, pop);
          if (geo[pop2] * mv[pop2] != 0.0)
            r[world->mstart[pop] + nr[pop]++] = pop2;
        }
    }
  *route = r;
  *nroute = nr;
  *mval = mv;
}

/* The interval density of probg_treetimes_local() as a sum of independent
   parts: one per population (its coalescences, depends on Theta and growth),
   one per split (its waits and crossings, depends on D and S) and one for
   migration. A parameter proposal changes one or two of them, but walked
   over all intervals, populations and splits of the tree, twice (68% of the
   run time with 11 populations and 5 splits, 2026-12-30). The parts are kept
   with a copy of everything they were computed from (the time list and the
   parameters), and a part is computed again when any of it differs, so no
   caller has to announce a change. Not for Mittag-Leffler, splits with the
   same two populations (one is drawn at random) and impossible states: those
   use probg_treetimes_local(). MIGRATE_PGCHECK=1 compares every value. */
typedef struct
{
  double mu, sigma, min, max;
  long from, to;
  boolean ok;
  double v;
} pg_split;

typedef struct _pg_cache
{
  long numpop, numpop2, ns, nt, cap;   /* nt: intervals held */
  MYREAL *t;              /* nt + 1 ages */
  char *type;
  long *from, *to, *k;    /* k: nt x numpop lineages */
  boolean tree;
  double *A;              /* per population: sum of k(k-1) dt, coalescences */
  long *nc;
  double *theta, *g, *coal;
  boolean *cok;
  long nmig;              /* migration events */
  double *mpar, mrate, mig;
  boolean mok;
  pg_split *s;
} pg_cache;

static pg_cache *
pg_make (world_fmt *world)
{
  pg_cache *c = (pg_cache *) mycalloc (1, sizeof (pg_cache));
  const size_t n = (size_t) world->numpop;
  c->numpop = world->numpop;
  c->numpop2 = world->numpop2;
  c->ns = world->has_speciation ? world->species_model_size : 0;
  c->A = (double *) mycalloc (n, sizeof (double));
  c->nc = (long *) mycalloc (n, sizeof (long));
  c->theta = (double *) mycalloc (n, sizeof (double));
  c->g = (double *) mycalloc (n, sizeof (double));
  c->coal = (double *) mycalloc (n, sizeof (double));
  c->cok = (boolean *) mycalloc (n, sizeof (boolean));
  c->mpar = (double *) mycalloc ((size_t) world->numpop2 + 1, sizeof (double));
  c->s = (pg_split *) mycalloc ((size_t) c->ns + 1, sizeof (pg_split));
  return c;
}

void
probg_parts_free (world_fmt *world)
{
  pg_cache *c = (pg_cache *) world->pgcache;
  if (c == NULL)
    return;
  myfree (c->t);
  myfree (c->type);
  myfree (c->from);
  myfree (c->to);
  myfree (c->k);
  myfree (c->A);
  myfree (c->nc);
  myfree (c->theta);
  myfree (c->g);
  myfree (c->coal);
  myfree (c->cok);
  myfree (c->mpar);
  myfree (c->s);
  myfree (c);
  world->pgcache = NULL;
}

/* takes the time list into the cache; the parts stay valid when it is the
   one they were computed from */
static void
pg_tree (pg_cache *c, const timelist_fmt *treetimes)
{
  const long nt = treetimes->T - 2, np = c->numpop;
  const vtlist *tl = treetimes->tl;
  boolean same = c->tree && nt == c->nt;
  long i, p;
  if (nt > c->cap)
    {
      c->cap = nt + nt / 2 + 16;
      c->t = (MYREAL *) myrealloc (c->t, sizeof (MYREAL) * (size_t) (c->cap + 1));
      c->type = (char *) myrealloc (c->type, sizeof (char) * (size_t) c->cap);
      c->from = (long *) myrealloc (c->from, sizeof (long) * (size_t) c->cap);
      c->to = (long *) myrealloc (c->to, sizeof (long) * (size_t) c->cap);
      c->k = (long *) myrealloc (c->k, sizeof (long) * (size_t) (c->cap * np));
    }
  if (same && c->t[0] != tl[0].age)
    same = FALSE;
  c->t[0] = tl[0].age;
  for (i = 0; i < nt; i++)
    {
      const vtlist *e = &tl[i + 1];
      const char type = e->eventnode == NULL ? e->type : e->eventnode->type;
      const long from = e->eventnode == NULL ? e->from : e->eventnode->pop;
      const long to = e->eventnode == NULL ? e->to : e->eventnode->actualpop;
      if (same && c->t[i + 1] == e->age && c->type[i] == type && c->from[i] == from && c->to[i] == to
          && memcmp (c->k + i * np, e->lineages, sizeof (long) * (size_t) np) == 0)
        continue;
      same = FALSE;
      c->t[i + 1] = e->age;
      c->type[i] = type;
      c->from[i] = from;
      c->to[i] = to;
      memcpy (c->k + i * np, e->lineages, sizeof (long) * (size_t) np);
    }
  if (same)
    return;
  c->nt = nt;
  c->tree = TRUE;
  c->mok = FALSE;
  c->nmig = 0;
  for (p = 0; p < np; p++)
    {
      c->cok[p] = FALSE;
      c->A[p] = 0.0;
      c->nc[p] = 0;
    }
  for (p = 0; p < c->ns; p++)
    c->s[p].ok = FALSE;
  for (i = 0; i < nt; i++)
    {
      const double dt = c->t[i + 1] - c->t[i];
      const long *k = c->k + i * np;
      for (p = 0; p < np; p++)
        if (k[p] > 1)
          c->A[p] += dt * (double) (k[p] * (k[p] - 1));
      if (c->type[i] == 'i')
        c->nc[c->to[i]]++;
      else if (c->type[i] == 'm')
        c->nmig++;
    }
}

/* the coalescences of population pop */
static double
pg_coal (const pg_cache *c, long pop, double x, double g)
{
  double v = 0.0;
  long i;
  if (!(fabs (g) > EPSILON))
    return -c->A[pop] / x + (double) c->nc[pop] * (LOG2 - log (x));
  for (i = 0; i < c->nt; i++)
    {
      const long k = c->k[i * c->numpop + pop];
      const double t0 = c->t[i], t1 = c->t[i + 1];
      if (k > 1 && t1 > t0)
        v -= (double) (k * (k - 1)) * exp (g * t0) * (expm1 (g * (t1 - t0)) / g) / x;
      if (c->type[i] == 'i' && c->to[i] == pop)
        v += LOG2 + g * t1 - log (x);
    }
  return v;
}

/* the waits and crossings of split s */
static double
pg_splitpart (const world_fmt *world, const pg_cache *c, species_fmt *s, double mu, double sigma)
{
  double v = 0.0;
  long i;
  for (i = 0; i < c->nt; i++)
    {
      const long k = c->k[i * c->numpop + s->to];
      if (k > 0)
        v += (double) k * (*log_prob_wait_speciate) (c->t[i], c->t[i + 1], mu, sigma, s);
      if (c->type[i] == 'd' && c->from[i] == s->from && c->to[i] == s->to)
        v += (*log_point_prob_speciate) (world->species_model_dist == NORMALSHORTCUT_DIST
                                         ? (c->t[i] + c->t[i + 1]) / 2.0 : c->t[i + 1], mu, sigma, s);
    }
  return v;
}

/* the waits and events of all migration routes */
static double
pg_migration (world_fmt *world, const pg_cache *c)
{
  const MYREAL *geo = world->data->geo;
  const double mu_rate = world->options->mu_rates[world->locus];
  long *route, *nroute, i, pop, r;
  MYREAL *mval;
  double v = 0.0;
  probg_routes (world, geo, &route, &nroute, &mval);
  for (pop = 0; pop < c->numpop; pop++)
    for (r = world->mstart[pop]; r < world->mstart[pop] + nroute[pop]; r++)
      {
        long gfrom, gto;
        double gate, a = 0.0;
        m2mm (route[r], c->numpop, &gfrom, &gto);
        gate = species_mig_gate (world, gfrom);
        for (i = 0; i < c->nt; i++)
          {
            const double end = MIN (gate, (double) c->t[i + 1]);
            if (end > c->t[i])
              a += (double) c->k[i * c->numpop + pop] * (end - c->t[i]);
          }
        v -= a * geo[route[r]] * mval[route[r]] / mu_rate;
      }
  for (i = 0; i < c->nt; i++)
    if (c->type[i] == 'm')
      {
        const long mroute = m2mmm (c->from[i], c->to[i], c->numpop);
        if (c->t[i + 1] > species_mig_gate (world, c->from[i]))
          return (double) -HUGE;
        v += log (geo[mroute] * migration_M (world, mroute, c->to[i]) / mu_rate);
      }
  return v;
}

MYREAL
probg_parts (world_fmt *world, timelist_fmt *treetimes)
{
  static int check = -1;
  pg_cache *c = (pg_cache *) world->pgcache;
  const double mu_rate = world->options->mu_rates[world->locus];
  const double theta_rate = mu_rate * world->options->inheritance_scalars[world->locus];
  const MYREAL *param0 = world->param0;
  double sum = 0.0;
  long p, q;
  boolean mig, same;
  if (world->has_mlalpha || treetimes->T < 3)
    return probg_treetimes_local (world, treetimes);
  if (c != NULL && (c->numpop != world->numpop || c->ns != (world->has_speciation ? world->species_model_size : 0)))
    {
      probg_parts_free (world);
      c = NULL;
    }
  if (c == NULL)
    {
      c = pg_make (world);
      world->pgcache = c;
    }
  for (p = 0; p < c->ns; p++)
    for (q = 0; q < p; q++)
      if (world->species_model[p].from == world->species_model[q].from
          && world->species_model[p].to == world->species_model[q].to)
        return probg_treetimes_local (world, treetimes);
  pg_tree (c, treetimes);
  for (p = 0; p < c->numpop; p++)
    {
      const long gp = world->has_growth ? world->options->growpops[p] : 0;
      const double x = theta_rate * param0[p], g = gp != 0 ? world->growth[gp - 1] : 0.0;
      if (!c->cok[p] || x != c->theta[p] || g != c->g[p])
        {
          c->coal[p] = (c->nc[p] > 0 || c->A[p] > 0.0) ? pg_coal (c, p, x, g) : 0.0;
          c->theta[p] = x;
          c->g[p] = g;
          c->cok[p] = TRUE;
        }
      sum += c->coal[p];
    }
  for (p = 0; p < c->ns; p++)
    {
      species_fmt *s = &world->species_model[p];
      pg_split *e = &c->s[p];
      const double mu = param0[s->paramindex_mu], sigma = param0[s->paramindex_sigma];
      if (!e->ok || e->mu != mu || e->sigma != sigma || e->min != s->min || e->max != s->max
          || e->from != s->from || e->to != s->to)
        {
          e->v = pg_splitpart (world, c, s, mu, sigma);
          e->mu = mu;
          e->sigma = sigma;
          e->min = s->min;
          e->max = s->max;
          e->from = s->from;
          e->to = s->to;
          e->ok = TRUE;
        }
      sum += e->v;
    }
  /* migration: its rates, also through Theta (xNm) and the split times
     (a route into a daughter population ends at the split) */
  mig = c->nmig > 0;
  for (p = c->numpop; p < c->numpop2 && !mig; p++)
    mig = param0[p] != 0.0;
  if (mig)
    {
      same = c->mok && c->mrate == mu_rate;
      for (p = 0; p < c->numpop2 && same; p++)
        same = c->mpar[p] == param0[p];
      if (world->has_speciation)   /* the gates */
        same = FALSE;
      if (!same)
        {
          c->mig = pg_migration (world, c);
          c->mrate = mu_rate;
          for (p = 0; p < c->numpop2; p++)
            c->mpar[p] = param0[p];
          c->mok = TRUE;
        }
      sum += c->mig;
    }
  if (!(fabs (sum) < 1e100))   /* an impossible state */
    return probg_treetimes_local (world, treetimes);
  if (check < 0)
    check = getenv ("MIGRATE_PGCHECK") != NULL;
  if (check)
    {
      static double worst = 0.0;
      static long n = 0;
      const double old = probg_treetimes_local (world, treetimes), d = fabs (sum - old) / (1.0 + fabs (old));
      n++;
      if (d > worst || n % 1000000 == 0)
        {
          worst = MAX (worst, d);
          fprintf (stderr, "PGCHECK %ld densities: largest relative difference %g (%.17g, before %.17g)\n", n, worst, sum, old);
        }
    }
  return sum;
}

/* density over whole-tree intervals of the time list treetimes (the
   genealogy's own, world->treetimes, or a proposal's); for Mittag-Leffler
   one alpha per interval (see docs/mittag_leffler_in_migrate.tex). Entries
   without an event node take type and populations from the list. */
/* a route whose backward destination is a daughter population waits only
   up to that split's mean time (species_mig_gate()): the fraction of the
   interval's waiting term [t0, t1] that the route keeps */
static double probg_gate_factor(world_fmt *world, long route, double t0, double t1,
                                double deltatime, double deltatime2, boolean has_mlalpha, double mlalpha)
{
  long gfrom, gto;
  m2mm(route, world->numpop, &gfrom, &gto);
  const double gate = species_mig_gate(world, gfrom);
  if (!(t1 > gate))
    return 1.0;
  if (!(deltatime2 > 0.0))
    return 0.0;
  const double len = gate > t0 ? gate - t0 : 0.0;
  return has_mlalpha ? pow(len, mlalpha) / (-deltatime) : len / deltatime2;
}

MYREAL probg_treetimes_local(world_fmt* world, timelist_fmt * treetimes)
{
    const MYREAL *geo = world->data->geo;
    //const MYREAL *lgeo = world->data->lgeo;
    const  long numpop = world->numpop;
    //const  long numpop2 = world->numpop2;
    //const long locus = world->locus;
    const  long npp = world->numparamcumvec[RATEPRIOR];
    const  long nppall = world->numparamcumvec[SPLITSTDPRIOR]; //OK, don't add growth here!
    const MYREAL like = world->likelihood[world->G];
    species_fmt *s;
    long i;
    long pop;
    long ypop;
    MYREAL t0;
    MYREAL t1;
    double tx;
    MYREAL *param0 = world->param0;
    const long T = treetimes->T;
    vtlist *tl = treetimes->tl;
    vtlist *tli;
    vtlist *tli1;
    MYREAL mu;
    MYREAL sigma;
    MYREAL sumprob = 0.0;
    MYREAL deltatime = 0.0;
    MYREAL deltatime2 = 0.0;
    MYREAL waitprobcoal=0.0;
    MYREAL waitprobmig=0.0;
    MYREAL waitprob_spec = 0.0;
    MYREAL eventprob=0.0;
    long *k;
    char type;
    MYREAL pk;
    boolean usem = world->options->usem;   /* DEBUGMIG branch only */
    long pop2;
    long kpop;
    long msta;
    long msto;
    double kpopmurate;
    double sum;
    const MYREAL mu_rate = world->options->mu_rates[world->locus];
    /* coalescence runs at the locus Theta: inheritance scalar x Theta of the
       reference locus (param0); migration (M = m/mu) does not depend on Ne */
    const MYREAL theta_rate = mu_rate * world->options->inheritance_scalars[world->locus];
    double mlalpha = 1.0;// = world->mlalpha;
    (void) usem;
    // DIAGNOSTIC (remove after finding bug)
#ifdef DEBUGMIG
    // Per-migration-parameter sufficient statistics for the conditional
    //     p(M_p | G)  ~  M_p^n_p * exp(-L_p * M_p) * prior(M_p)
    // which is a (truncated) Gamma with shape n_p+1 and rate L_p + 1/scale.
    // L_p is the PURE migration opportunity, sum over intervals of
    // (k_pop/mu_rate) * geo * dt, with NO factor of M in it -- that is what
    // makes it usable as the Gamma rate. The older version folded M into the
    // weight and could only report n/(L*M), which cannot be compared against a
    // sampled M.
#define DEBUGMIG_MAXPAR 64
    static long _diagcnt = 0;
    static long _diagevery = -1;
    double _total_wmig = 0.0;
    double _total_mig_ep = 0.0;
    long   _n_mig = 0;
    double _opp[DEBUGMIG_MAXPAR];      // pure opportunity L_p per parameter
    long   _nmig_par[DEBUGMIG_MAXPAR]; // migration events n_p per parameter
    {
      long _z;
      for (_z = 0; _z < DEBUGMIG_MAXPAR; _z++)
	{
	  _opp[_z] = 0.0;
	  _nmig_par[_z] = 0;
	}
    }
    if (_diagevery < 0)
      {
	const char *_e = getenv("MIGRATE_PROBG_EVERY");
	_diagevery = (_e != NULL) ? atol(_e) : 5000;
	if (_diagevery < 0)
	  _diagevery = 0;
      }
#endif
    //double mlinheritance = world->mlinheritance;
    //assert(mlinheritance==2.0);
    boolean has_mlalpha = world->has_mlalpha; //mlalpha<1.0;
    //boolean hasnot_mlalpha = !has_mlalpha;
    double x;
    double g;
    long * growpops = world->options->growpops;
    double *growth=NULL;
    if (world->has_growth)
      {
	growth = world->growth;
      }
    long * mlalphapops = world->options->mlalphapops;
    double *mlalphas=NULL;
    if (world->has_mlalpha)
      {
	mlalphas = world->mlalpha;
      }

    //double alphapart = exp(LGAMMA(1.0+mlalpha));
    //const MYREAL lmu_rate = world->options->lmu_rates[world->locus];
#ifndef DEBUGMIG
    /* the immigration routes of every population with a nonzero rate, once
       per call: the waiting term of an interval used to visit all numpop - 1
       routes of every population (numpop^2 per interval; mostly fixed zeros
       in stepping-stone models). Skipped routes contribute exactly 0. */
    static long *route = NULL, *nroute = NULL;
    static long route_alloc = 0;
    if (route_alloc < world->numpop2)
      {
        route = (long *) myrealloc (route, sizeof (long) * (size_t) world->numpop2);
        nroute = (long *) myrealloc (nroute, sizeof (long) * (size_t) world->numpop2);
        route_alloc = world->numpop2;
      }
    for (pop = 0; pop < numpop; pop++)
      {
        nroute[pop] = 0;
        for (pop2 = world->mstart[pop]; pop2 < world->mend[pop]; pop2++)
          if (param0[pop2] * geo[pop2] != 0.0)
            route[world->mstart[pop] + nroute[pop]++] = pop2;
      }
#endif
    const boolean gated = world->has_speciation;
    for(i=1; i<T-1;i++)
    {
      tli1 = &tl[i-1];
      t0 = tli1->age;
      tli = &tl[i];
      t1 = tli->age; 
      k = tli->lineages;// the lineages are filled in the actual timeslice: e.g. tli1=time=0=lasttip lineages are not
      //printf("%i> %li %li %lf %lf %lf %lf \n" ,myID, k[0], k[1], t0, t1, sumprob, eventprob);
      // build up yet and may look like [4,5], if tli is a 'm' event then the lineages at the event are [5,5] and
      // after that, say, [6,4] [CHECK ON OTHER TIME INTERVALS -- not done yet]
      if (tli->eventnode == NULL)
	{
	  type = tli->type;
	  ypop = tli->to;
	}
      else
	{
	  type = tli->eventnode->type;
	  ypop = tli->eventnode->actualpop;
	}
      deltatime = t0 - t1; // should be negative
      deltatime2 = t1 - t0; // should be positive
      if(has_mlalpha)
	{
	  long xx = mlalphapops[ypop];
	  if (xx == 0)
	    mlalpha = 1.0;
	  else
	    mlalpha = mlalphas[xx-1];
	  deltatime = -pow(deltatime2,mlalpha);
	  // BUG FIX: this fprintf was a leftover diagnostic from an
	  // abandoned investigation (commit 095d4ef) that never got
	  // guarded or removed -- it fired unconditionally on every
	  // timelist event of every ML-alpha (Mittag-Leffler) run,
	  // spamming stderr. Found while auditing this tree against
	  // migrate-codex-7, which never had it (already commented out).
	  //fprintf(stderr,"%i> -(t1-t0)^a=-(%f)^%f=%f\n",myID,t1-t0,mlalpha,deltatime);
	  if (mlalpha < 1.0 && world->options->mlscale != ML_SCALE_SITE)
	    error("mittag-leffler-scale=LOCUS or INVARIANT needs the per-population Mittag-Leffler density, which this divergence distribution does not have\n");
	}
      /* an interval ending at a tip has its waiting terms but no event:
         with dated tips these intervals have length (skipping them, as
         before, dropped part of p(G) and biased Theta low) */
        {
	  waitprobcoal = 0.0;
	  waitprobmig = 0.0;
	  waitprob_spec = 0.0;
	  // coalescence with fixed or exp growing population size
	  for(pop=0;pop<numpop;pop++)
	    {
	      kpop = k[pop];
	      if (kpop>1)
		{
		  if (world->has_growth && growpops[pop]!=0 && (fabs(growth[growpops[pop]-1])>EPSILON))
		    {
		      x = theta_rate * param0[pop];
		      g = growth[growpops[pop]-1];
		      //		  waitprob += kpop * (kpop - 1) / (x * exp(-g * t1));
		      /* exp(g t0) (exp(g (t1 - t0)) - 1) / g: exact for short
		         intervals; exp(g t1) - exp(g t0) cancelled there and,
		         deep in the tree, became inf - inf, which was then set
		         to -HUGE (= -FLT_MAX on macOS), so such states tied */
		      if (t1 > t0)   /* a zero-length interval waits for nothing */
			waitprobcoal += -kpop * (kpop - 1) * exp(g * t0) * (expm1(g * (t1 - t0)) / g) / x;
		      assert(!isnan(waitprobcoal));
		    }
		  else
		    {
		      waitprobcoal += deltatime * kpop * (kpop - 1) / (theta_rate * param0[pop]);
		      assert(!isnan(waitprobcoal));
		      // BUG FIX: another leftover from the same abandoned
		      // diagnostic (095d4ef) -- deltatime==0 is a legitimate
		      // zero-length interval (t0==t1), not a bug, so this
		      // could abort a real run in a debug build. Removed;
		      // codex-7 never had it.
		    }
		}
	      msta = world->mstart[pop];
	      msto = world->mend[pop];
	      kpopmurate = kpop/mu_rate;

	      sum=0.0;
#ifndef DEBUGMIG
	      /* M of each route: param0, or xNm/Theta (use-M=NO, S/M entries) */
	      for (long r = msta; r < msta + nroute[pop]; r++)
		{
		  pop2 = route[r];
		  pk = migration_M(world, pop2, pop);
		  sum += kpopmurate * geo[pop2] * pk
		    * (gated ? probg_gate_factor(world, pop2, t0, t1, deltatime, deltatime2, has_mlalpha, mlalpha) : 1.0);
		}
#else
	      if (usem)
		{
		  for (pop2 = msta; pop2 < msto; pop2++)
		    {
		      pk = param0[pop2] * geo[pop2];
		      sum += kpopmurate * pk;
#ifdef DEBUGMIG
		      /* opportunity WITHOUT the parameter: the coefficient of
		         M_pop2 in -waitprobmig, usable directly as a Gamma rate */
		      if (pop2 < DEBUGMIG_MAXPAR)
			_opp[pop2] += kpopmurate * geo[pop2] * deltatime2;
#endif
		    }
		}
	      else
		{
		  for (pop2 = msta; pop2 < msto; pop2++)
		    {
		      pk = param0[pop2] / param0[pop];
		      sum += kpopmurate * geo[pop2] * pk;
#ifdef DEBUGMIG
		      if (pop2 < DEBUGMIG_MAXPAR)
			_opp[pop2] += kpopmurate * geo[pop2] * deltatime2 / param0[pop];
#endif
		    }
		}
#endif /* DEBUGMIG */
	      waitprobmig += sum;
	    }
	  waitprobmig *= deltatime;
#ifdef DEBUGMIG
	  _total_wmig += waitprobmig;
#endif
	  assert(!isnan(waitprobmig));
	  if (world->has_speciation)
	    {
	      /* the splits themselves, not a search of the table for each of the
	         2 numpop^2 possible split parameters (29% of the time of a run
	         with 11 populations, 2026-12-30) */
	      long q;
	      for(q=0; q<world->species_model_size; q++)
		{
		  s = &world->species_model[q];
		  if (s->paramindex_mu < npp || s->paramindex_mu >= nppall)
		    {
		      continue;
		    }
		  else
		    {
		      mu = param0[s->paramindex_mu];
		      sigma = param0[s->paramindex_sigma];
		      kpop = k[s->to];
		      if (kpop>0)
			waitprob_spec += kpop * (*log_prob_wait_speciate)(t0,t1,mu,sigma,s);
		      assert(!isnan(waitprob_spec));
		    }
		}
	    }
	  const long from = tli->eventnode == NULL ? tli->from : tli->eventnode->pop;
	  const long to = tli->eventnode == NULL ? tli->to : tli->eventnode->actualpop;
	  const long xpop = to;
	  assert(xpop == ypop);
	  switch(type)
	    {
	    case 'i':
	      if (world->has_growth && growpops[xpop]!= 0 && (fabs(growth[growpops[xpop]-1])>EPSILON))
		{
		  x = theta_rate * param0[xpop];
		  g = growth[growpops[xpop]-1];
		  eventprob = LOG2 + g * (t1) - LOG(x);
		  assert(!isnan(eventprob));
		  //eventprob =  LOG2 + log((exp(g * t1)/(x * g));
		}
	      else
		{
		  x = theta_rate * param0[xpop];
		  eventprob = LOG2 - log(x);
		  assert(!isnan(eventprob));
		}
	      break;
	    case 'm':
	      if (gated && t1 > species_mig_gate(world, from))
		return (MYREAL) -HUGE;   /* into a daughter before it exists (forward) */
	      eventprob = log(migration_M(world, m2mmm(from, to, (long) numpop), to));
	      /* the event density is the route's full rate, as in the waiting
	         term: geo * M / mu_rate (it used to be M alone, wrong for moves
	         that change the number of migration events or rescale times) */
	      eventprob += log(geo[m2mmm(from, to, (long) numpop)] / mu_rate);
	      assert(!isnan(eventprob));
#ifdef DEBUGMIG
	      _n_mig++;
	      _total_mig_ep += eventprob;
	      {
		long _midx = m2mmm(from,
				   to, (long)numpop);
		if (_midx >= 0 && _midx < DEBUGMIG_MAXPAR)
		  _nmig_par[_midx]++;
	      }
#endif	      
	      break;
	    case 'd':
	      s = get_fixed_species_model(from,to, world->species_model, world->species_model_size);
	      mu = param0[s->paramindex_mu];
	      sigma = param0[s->paramindex_sigma];
	      if (world->species_model_dist == NORMALSHORTCUT_DIST)
	      	tx = (t0+t1)/2.0;
	      else
		tx = t1;
	      eventprob = (*log_point_prob_speciate)(tx,mu,sigma,s);//-log(k[s->to]) no 1/ necessary;
	      assert(!isnan(eventprob));
	      break;
	    case 't':
	      eventprob = 0.0;
	      break;
	    default:
	      error("point prob failed");
	    }
	}
      //sumprob += deltatime * (waitprob + waitprob_spec) + eventprob;
      if(has_mlalpha)
	{
	  	  long xx = mlalphapops[ypop];
	  if (xx == 0)
	    mlalpha = 1.0;
	  else
	    mlalpha = mlalphas[xx-1];	 
	   //mittag-leffler
	  double pw = waitprobcoal + waitprobmig + waitprob_spec;
	  MYCOMPLEX mlfc = mittag_leffler(mlalpha, mlalpha, pw);
	  double mlfval = creal(mlfc);    
	  double mittag_result = LOG(deltatime2)*(mlalpha-1.0) + mlfval + eventprob;
	  if (type == 't')
	    {   /* no event: survival E_alpha(pw) instead of the density */
	      mittag_result = creal(mittag_leffler(mlalpha, 1.0, pw));
	    }
	  sumprob += mittag_result;
	  assert(!isnan(sumprob));
	  //fprintf(stderr,"%i> locus %li sumprob=%f\n",myID,locus,sumprob);
	}
      else
	{
	  //#ifdef DEBUGWEIRD
	  if (isinf(waitprobcoal) && isinf(eventprob))
	    {
	      waitprobcoal = 0.0;
	      eventprob = 0.0;
	    }
	  //#endif
	  sumprob += waitprobcoal + waitprobmig + waitprob_spec + eventprob;
	  assert(!isnan(sumprob));
	}
      //printf("%i> progtreetimes(): sumprob=%f waitcoal=%f + waitmig=%f + waitspec=%f + eventprob=%f\n",myID, sumprob,waitprobcoal,waitprobmig,waitprob_spec, eventprob);
      //      if (world->heat<=1.0)
      //	printf("%i> l=%li %c (%li,%li) t0=%lf t1=%lf sp=%lf ep=%lf\n" ,myID, world->locus, type, k[0], k[1], t0, t1, sumprob, eventprob);
    }
    assert(!isnan(sumprob));
#ifdef DEBUGMIG
    /* Machine-readable dump of the sufficient statistics of the conditional
         p(M_p | G)  ~  Gamma(shape n_p + 1, rate L_p + 1/prior_scale)
       one line per migration parameter, next to the M_p being scored. If the
       sampler is self-consistent the PIT values F(M_p; n_p+1, L_p) are
       Uniform(0,1) -- see tests/probg_conditional_check.py.
       Interval from MIGRATE_PROBG_EVERY (default 5000, 0 disables). */
    _diagcnt++;
    if (_diagevery > 0 && (_diagcnt % _diagevery) == 0)
      {
	long _p;
	const long _mlo = world->numpop;
	const long _mhi = world->numpop + world->numpop * (world->numpop - 1);
	for (_p = _mlo; _p < _mhi && _p < DEBUGMIG_MAXPAR; _p++)
	  {
	    fprintf(stderr,
		    "PROBG\t%li\t%li\t%g\t%li\t%li\t%.10g\t%.10g\t%.10g\n",
		    _diagcnt, world->locus, (double) world->heat, _p,
		    _nmig_par[_p], _opp[_p], param0[_p], sumprob);
	  }
      }
#endif
    return sumprob; //+ like;
}

//newlocal
// used for assignment calculation [see world.c: updating(), speciate.c newtree_update()]
//end new local

/// \brief Calculate Prob(g|param)Prob(D|G) from world->treetimes.
///
/// Calculate Prob(g|param)Prob(D|G) from world->treetimes
// uses as input    vtlist *tl = world->treetimes->tl;
// uses as input    world->treetimes->T
// to allow for custom p(g*|theta) calculation, but currently not needed
//MYREAL probg_treetimesX(world_fmt *world, vtlist *tl, long T);
MYREAL probg_treetimesCOMPLEX(world_fmt *world)
//{
//  return probg_treetimesX(world,world->treetimes->tl,world->treetimes->T);
//}
//MYREAL probg_treetimesX(world_fmt *world, vtlist *tl, long T)
{
  warning("probg_treetimesCOMPLEX needs mlalpha treatement [not done yet]");
    long numpop = world->numpop;
    long numpop2 = world->numpop2;
    long locus = world->locus;
    MYREAL like = world->likelihood[world->G];
    boolean notsky = (!world->options->skyline);
    // each locus is run with its native theta
    // we do not need to adjust for inheritance
    // before the combining over loci.
    // const MYREAL  inheritance = 1.0;
    // const MYREAL linheritance = 0.0;
    long T = world->treetimes->T;
    vtlist *tl = world->treetimes->tl; // perhaps comment this out to
    // making probgtreetimes more general
    // so that it can be used in the proposal structure in MCMC1.c
    vtlist *tli = &(tl[0]);
    vtlist *tli1= NULL;
    
    long i;
    long tlif = tli->from;
    long tlit = tli->to;
    
    MYREAL deltatime = tl[0].age;
    MYREAL sumprob = 0.;
    MYREAL eventprob=0.;
    //xcode MYREAL k;
    
    //const MYREAL *geo = world->data->geo;
    //const MYREAL *lgeo = world->data->lgeo;
    MYREAL *param0 = world->param0;
    MYREAL *locallparam;
    MYREAL *localparam;
    MYREAL *sm;
    MYREAL *skyparam;
    MYREAL skytime;
     long skyz;
    const MYREAL lmu_rate = world->options->lmu_rates[locus];
    MYREAL pw;
     long addition=0;
     long skypnum = world->timeelements*(numpop2+addition);
    MYREAL specw;
    locallparam = (MYREAL *) mycalloc ((numpop2 + 2 * numpop + skypnum), sizeof (MYREAL));
    
    // pointers into the localparam vector
    localparam = locallparam + numpop2;
    sm = localparam + numpop;
    skyparam = sm + numpop;
    // fill localparam vector with data
    memcpy (localparam, param0, sizeof (MYREAL) * (size_t) numpop);
    memcpy (skyparam, world->timek, sizeof (MYREAL) * (size_t) skypnum);
    skyz = 0;
    adjust_llocalparam(locallparam, world, locus, skyz);
    if(tl[0].eventnode->type == 't')
    {
        eventprob = 0.0;
        //deltatime = 0.0; //the first tip might be in the past,
        // this makes sure that if all sample have dual date > 0 that
        // we do not calculate strange probabilities,
        // this is a problem only for the first entry.
    }
    else
    {
        // k = tli->lineages[tlit];
        //eventprob = ((tlif==tlit) ? (locallparam[tlif]) : locallparam[mm2m(tlif,tlit, numpop)]);
        if(notsky)
        {
            if (tlif == tlit)
                eventprob = locallparam[tlif];
            else if (tl[0].eventnode->type == 'd')
                eventprob = 0.0;
            else
	      eventprob = locallparam[mm2m(tlif,tlit, (long) numpop)];
            sumprob = deltatime * probWait(tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz) + eventprob;
        }
        else
        {
            warning("check eventprob in bayes.c:466");
            eventprob = ((tlif==tlit) ? (locallparam[tlif]) : (tl[0].eventnode->type == 'd' ? 0.0 : locallparam[mm2m(tlif,tlit, (long) numpop)]));
            sumprob = deltatime * skyprobWait(world, tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz) + eventprob;
        }
        if (world->has_speciation)
        {
	  if (tl[0].eventnode->type == 'd')
	    {
	      specw = wait_event_species(world, tli, 0, tli->age, TRUE, &eventprob);
	      specw += eventprob;
	    }
	  else
	    {
	      specw = wait_event_species(world, tli, 0, tli->age, FALSE, &eventprob);
	    }
	  sumprob += specw; 
        }
    }
    skytime = world->times[1];
    // is is something
    for(i=1; i<T-1;i++)
    {
        tli = &tl[i];
        tli1 = &tl[i-1];
        //goes through all tipnodes if they are contemporary
        if(tli->age==0.0)
            continue;
        tlif = tli->from;
        tlit = tli->to;
        
        if(tli->eventnode ==NULL)
            continue;
       
        if(tli->eventnode->type == 't')
        {
            eventprob = 0.0;
        }
        else
        {
            // k = tli->lineages[tlit];
	  eventprob = ((tlif==tlit) ? (locallparam[tlif]) :  (tli->eventnode->type == 'd' ? 0.0 : locallparam[mm2m(tlif,tlit, (long) numpop)]));
        }
        if(skytime > tli->age || notsky)
        {
            deltatime = (tli->age - tli1->age);
            if(notsky)
            {
	      pw = probWait(tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz);
            }
            else
            {
	      pw = skyprobWait(world, tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz);
	      eventprob = ((tlif==tlit) ? (LOG2 - log(skyparam[skyz*(numpop2)+( long) tlit] * param0[tlit]) + lmu_rate) :  (tli->eventnode->type == 'd' ? 0.0 : locallparam[mm2m(tlif,tlit, (long) numpop)]));
            }
	    if(tli->eventnode->type != 'd')
	      {
		specw = wait_event_species(world, tli, tli1->age, tli->age, FALSE, &eventprob);
	      }
	    else
	      {
		specw = wait_event_species(world, tli, tli1->age, tli->age, TRUE, &eventprob);
	      }
            pw *= deltatime;
            pw += specw;
            pw += eventprob;
            sumprob += pw;
        }
        else
        {
            deltatime = (skytime - tli1->age);
            specw = wait_event_species(world, tli, tli1->age, skytime, FALSE, &eventprob);
            pw = skyprobWait(world, tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz);
            pw *= deltatime;
            pw += specw;
            sumprob += pw;
            //up to the next sky boundary
            deltatime = (tli->age - skytime);
            pw = skyprobWait(world, tli->lineages, locallparam, (long) numpop, (long) numpop2, (long) skyz);
            if (tli->eventnode->type != 'd')
	      {
                eventprob = ((tlif==tlit) ?
                             (LOG2 - log(skyparam[skyz*(numpop2)+ ( long) tlit] * param0[tlit]) + lmu_rate)
                             : locallparam[mm2m(tlif,tlit, (long) numpop)]);
		specw = wait_event_species(world, tli, skytime, tli->age, FALSE, &eventprob);
	      }
            else
	      {
		specw = wait_event_species(world, tli, skytime, tli->age, TRUE, &eventprob);
	      }
            pw *= deltatime;
            pw += specw;
            pw += eventprob;
            sumprob += pw;
            skyz++;
            skytime = world->times[skyz+1];
            adjust_llocalparam(locallparam, world, locus, skyz);
        }
    //printf(" bayes.c:505: i=%li sumprob=%f eventprob=%f specw=%f pw=%f\n",i, sumprob, eventprob, specw, pw);
}
myfree(locallparam);
//printf("ln p(d|m)=%f+%f=%f\n",sumprobWait, like ,sumprob + like);
return /*-LOG(world->treetimes->T-1) +*/ (sumprob + like + calculate_prior(world));
}

///
/// calculates the waiting time part for prob(g|param)
/// ignoring speciation nodes
MYINLINE
MYREAL probWait(long *lines, MYREAL *locallparam, long numpop, long numpop2, long skyz)
{
    MYREAL *invtheta = locallparam + numpop2;
    MYREAL *msum = invtheta + numpop;
    MYREAL *skyparam = msum + numpop + skyz * (numpop2);//why was this numpop2+1 ?? replace this
    long j;
    register double line0 = (double) lines[0];
    double line01 = (line0 * line0) - line0;
    register double line1;
    double line11;
    register double line2;
    double line21;
    register double line3;
    double line31;
    MYREAL probm = 0.;
    MYREAL probth = 0.;
    warning("this needs to be called with complex and is disable for now");
    switch(numpop)
    {
        case 1:
            probth = line01 * invtheta[0]/skyparam[0];
            //should be zero! probm = msum[0] * line0;
            return probth; // + probm;
        case 2:
            line1 = (double) lines[1];
            line11 = (line1 * line1) - line1;
            probm = msum[0] * line0 + msum[1] * line1;
            probth = invtheta[0]/skyparam[0] * line01 + invtheta[1]/skyparam[1] * line11;
            return probth + probm;
        case 3:
            line1 = (double) lines[1];
            line2 = (double) lines[2];
            line11 = line1 * (line1 - 1.0) * invtheta[1];
            probm = msum[0] * line0 + msum[1] * line1 + msum[2] * line2;
            line21 = line2 * (line2 - 1.0) * invtheta[2];
            //    probth = invtheta[0]/skyparam[0] * line01 + invtheta[1]/skyparam[1] * line11 + invtheta[2]/skyparam[2] * line21;
            probth = invtheta[0] * line01 + line11 + line21;
            return probth + probm;
        case 4:
            line1 = (double) lines[1];
            line11 = (line1 * line1) - line1;
            line2 = (double) lines[2];
            line21 = (line2 * line2) - line2;
            line3 = (double) lines[3];
            line31 = (line3 * line3) - line3;
            probm = msum[0] * line0 + msum[1] * line1 + msum[2] * line2 + msum[3] * line3;
            probth = invtheta[0]/skyparam[0] * line01 + invtheta[1]/skyparam[1] * line11 + invtheta[2]/skyparam[2] * line21 + invtheta[3]/skyparam[3] * line31;
            return probth + probm;
        default:
            line1 = (double) lines[1];
            line11 = (line1 * line1) - line1;
            line2 = (double) lines[2];
            line21 = (line2 * line2) - line2;
            line3 = (double) lines[3];
            line31 = (line3 * line3) - line3;
            probm = msum[0] * line0 + msum[1] * line1 + msum[2] * line2 + msum[3] * line3;
            probth = invtheta[0]/skyparam[0] * line01 + invtheta[1]/skyparam[1] * line11 + invtheta[2]/skyparam[2] * line21 + invtheta[3]/skyparam[3] * line31;
            for(j=4; j < numpop; j++)
            {
                const double linex = (double) lines[j];
                probth += ((linex * linex) - linex) * invtheta[j]/skyparam[j];
                probm += linex * msum[j];
            }
            return probth + probm;
    }
}

///
/// calculates the waiting time part for prob(g|param) with the skyline plot
MYINLINE
MYREAL skyprobWait(world_fmt *world, long *lines, MYREAL *locallparam, long numpop, long numpop2, long skyz)
{
    MYREAL *invtheta = locallparam + numpop2;
    MYREAL *msum = invtheta + numpop;// ignored and recalculated
    MYREAL *skyparam = msum + numpop + skyz * (numpop2);
    long j;
    MYREAL probm = 0.;
    MYREAL probth = 0.;
    MYREAL tmp=0.0;
    long msta, msto, i;
    const MYREAL mu_rate = world->options->mu_rates[world->locus];
    const MYREAL invmu_rate = 1.0/mu_rate;
    const MYREAL inheritance_scalar = world->options->inheritance_scalars[world->locus];
    const MYREAL iii = inheritance_scalar * mu_rate;
    for(j=0; j < numpop; j++)
    {
        const long linex = lines[j];
        MYREAL denom = iii *  world->param0[j] * skyparam[j];
        MYREAL invdenom = 1.0 / denom;
        probth -= ((linex * linex) - linex) * invdenom;
        msta = world->mstart[j];
        msto = world->mend[j];
        tmp = 0.0;
        for (i = msta; i < msto; i++)
        {
            //1229 if (!world->options->custm2[i]=='d')
            tmp += world->data->geo[i] * migration_M(world, i, j) * skyparam[i] * invmu_rate;
        }
        probm -= linex * tmp;
    }
    return probth + probm;
}

///
/// do we accept parameter update
boolean
bayes_accept (MYREAL newval, MYREAL oldval, MYREAL heat, MYREAL hastingsratio)
{
    MYREAL r;
    // Heated chains sample the power posterior L^heat * p(G|params) * prior:
    // only the data-likelihood difference (newval - oldval, which callers set
    // to the data likelihood, or to p(G|params) with heat = 1) is heated, never
    // the Hastings, prior or genealogy terms (fixed 2026-10-01; heating those
    // too, together with a whole-posterior swap score, pulled the cold chain
    // away from its posterior).
    MYREAL diff = (newval - oldval) * heat + hastingsratio;
    if (diff >= 0.0)
        return TRUE;
    r = LOG (RANDUM ());
    if (r < diff)
        return TRUE;
    else
        return FALSE;
}

///
/// log prior ratios for all parameters
// MYREAL log_prior_ratio_all(world_fmt *world, MYREAL *newvals)
// {
//   long np = world->numpop;
//   long np2 = world->numpop2;
//   long npp = np2 + (world->bayes->mu * world->loci);
//   MYREAL logmax = -MYREAL_MAX;
//   long pop;
//   MYREAL ratio = 0;
//   MYREAL *vals;
//   vals = (MYREAL *) mycalloc(npp,sizeof(MYREAL));
//   for(pop = 0; pop < np; pop++)
//     {
//       vals[pop] = log_prior_ratiotheta(newvals[pop], -1., world->bayes,0L);
//       if(logmax < vals[pop])
// 	logmax = vals[pop];
//     }
//   for(pop = np; pop < np2; pop++)
//     {
//       vals[pop] = log_prior_ratiomig(newvals[pop], -1., world->bayes,0L);
//       if(logmax < vals[pop])
// 	logmax = vals[pop];
//     }
//   if(world->bayes->mu)
//     {
//       vals[pop] = log_prior_ratiorate(newvals[pop], -1., world->bayes,0L);
//       if(logmax < vals[pop])
// 	logmax = vals[pop];
//     }
//   ratio = 0;
//   for(pop = 0; pop < npp; pop++)
//     ratio += EXP(vals[pop]-logmax);
//   myfree(vals);
//   return log(ratio)+logmax;
// }

///
/// Log Prior distribution ratios between old and new parameter:
// UNIFORM
// $$p[x] = \frac{1}{b-a} $$
// in reality I use a window to propose new parameters
// but the distribution should be still the same $p[x]$
// the prior distribution for the new parameter and the old are the same
MYREAL log_prior_ratio_uni(MYREAL newparam,
                           MYREAL oldparam,
                           bayes_fmt * bayes,
                           long which)
{
  (void) oldparam;
    if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
      return (double) -HUGE;
    else
        return 0.0;
}

//
// Uniform prior distribution for theta or migration rate used in heating acceptance
MYREAL log_prior_uni(world_fmt *world, long numparam)
{
  long numpop = (long) world->numpop;
  long start = (long) ((numparam <= numpop || numpop==1) ? 0 : numpop);
  long stop = (long) ((start == numpop) ? (long) world->numpop2 : numpop);
  long i;
    //  long frompop;
    //long topop;
  MYREAL * param0 = world->param0;
  bayes_fmt * bayes = world->bayes;
  MYREAL value=0.0;
  MYREAL mu;
  MYREAL p0;
  
  if(numparam>stop) // rate change
    {
      mu = world->options->mu_rates[world->locus];
      i = (long) (world->numpop2 + world->locus);
      if((mu > bayes->maxparam[i]) || (mu < bayes->minparam[i]))
	return (double) -HUGE;
      else
	return  -LOG(bayes->maxparam[i] - bayes->minparam[i]);
    }
  // migration or theta parameters
  for(i = start; i < stop; i++)
    {
      if(!strchr("0c", world->options->custm2[i]))
        {
            p0 = param0[i];
            if((p0 > bayes->maxparam[i]) || (p0 < bayes->minparam[i]))
	      return (double) -HUGE;
            else
                value += -LOG(bayes->maxparam[i] - bayes->minparam[i]);
        }
    }
    return value;
}

//
// log-uniform prior: density 1/(x log(b/a)) on [a,b], a > 0
MYREAL log_prior_logunif1(world_fmt *world, long numparam, MYREAL val)
{
  bayes_fmt * bayes = world->bayes;
  const MYREAL a = bayes->minparam[numparam], b = bayes->maxparam[numparam];
  if (val < a || val > b || a <= 0.0 || val <= 0.0)
    return (double) -HUGE;
  return -LOG(val) - LOG(LOG(b / a));
}

MYREAL log_prior_ratio_logunif(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
  if (newparam > bayes->maxparam[which] || newparam < bayes->minparam[which] || newparam <= 0.0)
    return (double) -HUGE;
  /* the slice sampler (expslice) passes oldparam = -1 and expects the log
     prior density up to a constant */
  if (oldparam <= 0.0)
    return -LOG(newparam);
  return LOG(oldparam / newparam);
}

// log-uniform prior of a parameter group, as log_prior_uni() (heating)
MYREAL log_prior_logunif(world_fmt *world, long numparam)
{
  long numpop = (long) world->numpop;
  long start = (long) ((numparam <= numpop || numpop==1) ? 0 : numpop);
  long stop = (long) ((start == numpop) ? (long) world->numpop2 : numpop);
  long i;
  MYREAL value = 0.0, lp;
  if (numparam > stop) // rate change
    return log_prior_logunif1(world, (long) (world->numpop2 + world->locus),
                              world->options->mu_rates[world->locus]);
  for (i = start; i < stop; i++)
    if (!strchr("0c", world->options->custm2[i]))
      {
        lp = log_prior_logunif1(world, i, world->param0[i]);
        if (lp <= (double) -HUGE)
          return (double) -HUGE;
        value += lp;
      }
  return value;
}

//
// uniform prior distribution, returns log(1/(b-a))
MYREAL log_prior_uni1(world_fmt *world, long numparam, MYREAL val)
{
    bayes_fmt * bayes = world->bayes;
    long i = numparam;
    //  long frompop;
    //long topop;
    MYREAL retval = (double) -HUGE;
    MYREAL p0;
    //@@if(i>=world->numpop && !world->options->usem)
    //@@  {
    //@@    m2mm(i,world->numpop,&frompop,&topop);
    //@@    p0 = val * world->param0[topop];
    //@@  }
    //@@else
    //@@  {
    p0 = val;
    //@@  }
    
    if((p0 <= bayes->maxparam[i]) && (p0 >= bayes->minparam[i]))
    {
        retval = bayes->maxparam[i] - bayes->minparam[i];
        if (retval > 0.0)
            return -log(retval);
    }
    return retval;
}

//
// Log Prior distribution ratios between old and new parameter:
// EXPONENTIAL
// $$p[x] = Integrate[Exp[-u/mean]/mean, {u, a, x}]/-Exp[-b/mean] + Exp[-a/mean] $$
// the ratio between old and new parameter prior will be then
// $$
//\frac{e^{-\frac{a}{\text{mean}}}-e^{-\frac{x}{\text{mean}}
//}}{e^{-\frac{a}{\text{mean}}}-e^{-\frac{\text{x0}}{\tex
//						     t{mean}}}}
// $$
//
// The log(hastingsratio) for this move is not zero but cancels with the log_prior_ratio_exp
// so instead of calculating stuff that goes away we set in both places the value to zero
MYREAL log_prior_ratio_exp(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
  (void) oldparam;
    if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
      return (double) -HUGE;
    else
        return 0.;
    //  MYREAL imean = 1./bayes->priormean[which];
    //MYREAL precalc = exp(-bayes->minparam[which] *imean);
    //MYREAL xo = EXP(-oldparam * imean);
    //MYREAL xn = EXP(-newparam * imean);
    //MYREAL idenom = 1./(precalc - xo );
    //MYREAL nom = (precalc - xn );
    //return log(nom * idenom);
}

//
// Exponential prior distribution for theta or migration rate used in heating acceptance
// Out[12]//TextForm=
//   b/mean                  (a - c)/mean
// E       (-a + c + (-1 + E            ) mean)
// --------------------------------------------
//                a/mean    b/mean
//              -E       + E
// a: lower bound
// b: upper bound
// c: parameter value
// (Power(E,b/m)*(-1 + Power(E,(a - c)/m)))/(Power(E,a/m) - Power(E,b/m))
MYREAL log_prior_exp(world_fmt *world, long numparam)
{
    return log_prior_gamma(world,numparam);
}

//
// return probability of prior_exp with value
MYREAL log_prior_exp1(world_fmt *world, long numparam, MYREAL value)
{
    return log_prior_gamma1(world,numparam,value);
}



//
// Log Prior distribution ratios between old and new parameter, for the
// WINDOWED gamma-family priors (WEXPPRIOR, WGAMMAPRIOR): unlike
// EXPPRIOR/GAMMAPRIOR, the proposal (propose_windowed_gamma_newparam(), a
// symmetric reflected-window move) is NOT the target distribution itself, so
// this ratio can't just cancel to 0/-HUGE -- it has to be the real
// truncated-gamma log-density ratio between newparam and oldparam. Uses the
// same logpdf_truncgamma() that log_prior_gamma()/log_prior_gamma1() use, so
// this is consistent with the density reported for heating.
MYREAL log_prior_ratio_wgamma(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
    if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
      return (double) -HUGE;
    else
      {
        MYREAL a = bayes->alphaparam[which];
        MYREAL b = bayes->betaparam[which];
        MYREAL minp = bayes->minparam[which];
        MYREAL maxp = bayes->maxparam[which];
        return logpdf_truncgamma(a,b,minp,maxp,newparam) - logpdf_truncgamma(a,b,minp,maxp,oldparam);
      }
}

MYREAL log_prior_ratio_wexp(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
    return log_prior_ratio_wgamma(newparam, oldparam, bayes, which);
}

MYREAL log_prior_wexp(world_fmt *world, long numparam)
{
    return log_prior_exp(world, numparam);
}

MYREAL log_prior_wexp1(world_fmt *world, long numparam, MYREAL value)
{
    return log_prior_exp1(world, numparam, value);
}

MYREAL log_prior_wgamma(world_fmt *world, long numparam)
{
    return log_prior_gamma(world, numparam);
}

MYREAL log_prior_wgamma1(world_fmt *world, long numparam, MYREAL value)
{
    return log_prior_gamma1(world, numparam, value);
}

//
// Log Prior distribution ratio for the WINDOWED beta prior (WBETAPRIOR):
// same reasoning as log_prior_ratio_wgamma() above -- the reflected-window
// proposal is not an independence draw from the target, so this needs the
// real truncated-beta log-density ratio. This is (not coincidentally) the
// same formula log_prior_ratio_beta() already computes; it is reused here
// unchanged since it is exactly what a symmetric-proposal acceptance step
// needs, regardless of which prior kind's proposal it is attached to.
MYREAL log_prior_ratio_wbeta(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
    return log_prior_ratio_beta(newparam, oldparam, bayes, which);
}

MYREAL log_prior_wbeta(world_fmt *world, long numparam)
{
    return log_prior_beta(world, numparam);
}

MYREAL log_prior_wbeta1(world_fmt *world, long numparam, MYREAL value)
{
    return log_prior_beta1(world, numparam, value);
}

//
// Log Prior distribution ratio for the WINDOWED normal prior (WNORMALPRIOR).
// Normal(mean, std) prior (std stored in alphaparam): the ratio is the
// difference of squared standardized deviations from the mean; the
// truncation normalizer is identical for newparam/oldparam (same [min,max])
// and cancels.
MYREAL log_prior_ratio_wnormal(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
    if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
      return (double) -HUGE;
    else
      {
        MYREAL mean = bayes->meanparam[which];
        MYREAL std = bayes->alphaparam[which];
        MYREAL xn = (newparam - mean) / std;
        MYREAL xo = (oldparam - mean) / std;
        return (xo*xo - xn*xn) / 2.0;
      }
}

MYREAL log_prior_wnormal(world_fmt *world, long numparam)
{
    return log_prior_normal(world, numparam);
}

MYREAL log_prior_wnormal1(world_fmt *world, long numparam, MYREAL value)
{
    return log_prior_normal1(world, numparam, value);
}
//
// Log Prior distribution ratios between old and new parameter:
// MULTIPLIER
// $$p[x] = 1/(lambda m)
// the ratio between old and new parameter prior will be then
// $$
//
// $$
MYREAL log_prior_ratio_mult(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
    if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
      return (double) -HUGE;
    else
    {
        if(newparam > 0.0)
            return log(newparam/oldparam);
        else
            return -MYREAL_MAX;
    }
}


// incorrect
MYREAL log_prior_mult(world_fmt *world, long numparam)
{
  long numpop = (long) world->numpop;
  long numpop2 = (long) world->numpop2;
  long locus = (long) world->locus;
    long start = ((numparam <= numpop || numpop==1) ? 0 : numpop);
    long stop = ((start == numpop) ? numpop2 : numpop);
    MYREAL * param0 = world->param0;
    MYREAL minp;
    MYREAL maxp;
    MYREAL mean;
    MYREAL imean;
    bayes_fmt *bayes = world->bayes;
    MYREAL value = 0.0;
    MYREAL mu;
    long i;
    
    if(numparam>stop) // rate change
    {
        i = numpop2 + locus;
        mu = world->options->mu_rates[locus];
        if((mu > bayes->maxparam[i]) || (mu < bayes->minparam[i]))
	  return (double) -HUGE;
        else
        {
            maxp = bayes->maxparam[i];
            minp = bayes->minparam[i];
            mean = bayes->meanparam[i];
            imean = 1.0 / mean;
            value += log(EXP(maxp * imean) * (-minp + param0[i] + EXP((minp-param0[i]) * imean))/
                         (EXP(maxp * imean) - EXP(minp * imean)));
        }
        
    }
    for(i = start; i < stop; i++)
    {
        if(!strchr("0c", world->options->custm2[i]))
        {
            maxp = bayes->maxparam[i];
            minp = bayes->minparam[i];
            mean = bayes->meanparam[i];
            imean = 1.0 / mean;
            if((param0[i] > bayes->maxparam[i]) || (param0[i] < bayes->minparam[i]))
	      return (double) -HUGE;
            else
            {
                value += log(EXP(maxp * imean) * (-minp + param0[i] + EXP((minp-param0[i]) * imean))/
                             (EXP(maxp * imean) - EXP(minp * imean)));
            }
        }
    }
    return value;
}

//
//
MYREAL log_prior_mult1(world_fmt *world, long numparam, MYREAL val)
{
    bayes_fmt * bayes = world->bayes;
    long i = numparam;
    MYREAL retval = (double) -HUGE;
    MYREAL minp;
    MYREAL maxp;
    MYREAL mean;
    MYREAL imean;
    if((val <= bayes->maxparam[i]) && (val >= bayes->minparam[i]))
    {
        maxp = bayes->maxparam[i];
        minp = bayes->minparam[i];
        mean = bayes->meanparam[i];
        imean = 1.0 / mean;
        retval = log(EXP(maxp * imean) * (-minp + val + EXP((minp-val) * imean))/(EXP(maxp * imean) - EXP(minp * imean)));
    }
    return retval;
}


/* ---- splitstd-cv (docs/split_std_cv_plan.md) ---------------------------
   The SPLITSTD prior is a prior on c = S/D: p(S|D) = p_c(S/D) / D. S stays
   the sampled parameter. Its bayes fields hold S-unit ranges [cmin Dmin,
   cmax Dmax] (bounds, histogram bins, plots; check_bayes_priors() converts
   options->bayes_priors); the c prior's fields (options->splitcv_prior) are
   swapped in to evaluate the prior or to propose in c-space. */
#define SPLITCV_NF 11   /* 10 bayes fields, then the prior kind */
static MYREAL *splitcv_cf = NULL;   /* numparam x SPLITCV_NF fields of the c priors */

static void splitcv_get (const bayes_fmt *b, long i, MYREAL *f)
{
  f[0] = b->minparam[i]; f[1] = b->maxparam[i]; f[2] = b->meanparam[i]; f[3] = b->priormean[i];
  f[4] = b->alphaparam[i]; f[5] = b->alphaorigparam[i]; f[6] = b->betaparam[i];
  f[7] = b->deltahist[i]; f[8] = b->logbin[i]; f[9] = b->delta[i];
}

/* delta (f[9]) is not put back: S moves always run in c-space, so
   bayes->delta of an S holds the c window (set in splitcv_setup()) */
static void splitcv_put (bayes_fmt *b, long i, const MYREAL *f)
{
  b->minparam[i] = f[0]; b->maxparam[i] = f[1]; b->meanparam[i] = f[2]; b->priormean[i] = f[3];
  b->alphaparam[i] = f[4]; b->alphaorigparam[i] = f[5]; b->betaparam[i] = f[6];
  b->deltahist[i] = f[7]; b->logbin[i] = f[8];
}

/* TRUE when splitstd-cv is on and parameter i is the S of a split (*pm: its D) */
boolean splitcv_is_s (world_fmt *world, long i, long *pm)
{
  long k;
  if (!world->options->splitstd_cv || splitcv_cf == NULL)
    return FALSE;
  for (k = 0; k < world->species_model_size; k++)
    if (world->species_model[k].paramindex_sigma == i)
      {
        if (pm != NULL)
          *pm = world->species_model[k].paramindex_mu;
        return TRUE;
      }
  return FALSE;
}

/* end of bayes_fill(): the c priors' bayes fields, and the c window as the
   proposal width of every S */
void splitcv_setup (world_fmt *world)
{
  bayes_fmt *bayes = world->bayes;
  const long np = world->numparam;
  long k;
  if (!world->options->splitstd_cv || !world->has_speciation)
    return;
  if (splitcv_cf == NULL && world->options->splitcv_prior == NULL)
    error ("splitstd-cv: the c priors are not set (check_bayes_priors() did not run first)");
  if (splitcv_cf == NULL)
    {
      splitcv_cf = (MYREAL *) mycalloc ((size_t) (np * SPLITCV_NF + 1), sizeof (MYREAL));
      for (k = 0; k < world->species_model_size; k++)
        {
          const long ps = world->species_model[k].paramindex_sigma;
          MYREAL keep[SPLITCV_NF];
          prior_fmt *c = &world->options->splitcv_prior[ps];
          splitcv_get (bayes, ps, keep);
          select_prior_param (c->kind, ps, bayes, c);
          splitcv_get (bayes, ps, splitcv_cf + ps * SPLITCV_NF);
          splitcv_cf[ps * SPLITCV_NF + 10] = (MYREAL) c->kind;
          splitcv_put (bayes, ps, keep);
        }
    }
  for (k = 0; k < world->species_model_size; k++)
    {
      const long ps = world->species_model[k].paramindex_sigma;
      bayes->delta[ps] = splitcv_cf[ps * SPLITCV_NF + 9];
    }
}

/* swap the c prior of S parameter ps in (on) or out (off); keep holds the S fields */
static void splitcv_swap (bayes_fmt *b, long ps, MYREAL *keep, boolean on)
{
  if (on)
    {
      splitcv_get (b, ps, keep);
      splitcv_put (b, ps, splitcv_cf + ps * SPLITCV_NF);
    }
  else
    splitcv_put (b, ps, keep);
}

/* log p(S|D) = log p_c(S/D) - log D */
MYREAL splitcv_logprior (world_fmt *world, long ps, MYREAL S, MYREAL D)
{
  MYREAL keep[SPLITCV_NF], lp;
  if (!(D > 0.0))
    return (double) -HUGE;
  splitcv_swap (world->bayes, ps, keep, TRUE);
  lp = (*log_prior_1[ps]) (world, ps, S / D);
  splitcv_swap (world->bayes, ps, keep, FALSE);
  if (!(lp > (double) -HUGE) || !isfinite (lp))
    return (double) -HUGE;
  return lp - LOG (D);
}

/* the c prior of S parameter ps: its kind, f = min, max, mean, priormean,
   alpha, alphaorig, beta (the bayes fields select_prior_param() fills) */
int splitcv_cprior (world_fmt *world, long ps, MYREAL *f)
{
  long i;
  (void) world;
  for (i = 0; i < 7; i++)
    f[i] = splitcv_cf[ps * SPLITCV_NF + i];
  return (int) splitcv_cf[ps * SPLITCV_NF + 10];
}

/* the c prior's bounds of S parameter ps */
void splitcv_cbounds (long ps, MYREAL *cmin, MYREAL *cmax, MYREAL *cmean)
{
  *cmin = splitcv_cf[ps * SPLITCV_NF];
  *cmax = splitcv_cf[ps * SPLITCV_NF + 1];
  *cmean = splitcv_cf[ps * SPLITCV_NF + 2];
}

/* ---- divergence-order: marginal prior of an ordered mean split time ------
   With divergence-order TREE or RANK the prior of the mean split times is
   the product of their priors restricted to the order, so the marginal of
   one D is not its own prior; the All row (and the prior plots) must use
   the marginal, else NODATA gives All = prior_o^L / prior^(L-1). The order
   pairs (child D <= partner D) form a forest; sum-product on a common grid
   gives every marginal exactly up to the grid: up-messages are cumulative
   masses of the child subtrees, down-messages upper-tail masses of the
   partner side. A tied group (one parameter) is one node; a fixed D is a
   point mass. */
#define ORDM_G 4096
static boolean ordm_done = FALSE;
static long    ordm_n = 0;          /* nodes */
static long   *ordm_node = NULL;    /* numparam -> node with a table, -1: own prior */
static double *ordm_e = NULL;       /* G+1 grid edges */
static double *ordm_lm = NULL;      /* nodes x G log marginal density */
static double *ordm_min = NULL, *ordm_max = NULL;

/* the parameter that stands for p: tied splits (t, the splits of one
   ancestor) share the D of the first one in the species model */
static long ordm_rep (world_fmt *world, long p)
{
  long j, k, q;
  const species_fmt *s = world->species_model;
  if (shortcut (p, world, &j) && j >= 0)
    return j;
  for (k = 0; k < world->species_model_size; k++)
    if (s[k].type == 't' && s[k].paramindex_mu == p)
      for (q = 0; q < k; q++)
        if (s[q].type == 't' && s[q].from == s[k].from)
          return s[q].paramindex_mu;
  return p;
}

static void ordm_setup (world_fmt *world)
{
  const long ns = world->species_model_size, np = world->numparam, G = ORDM_G;
  bayes_fmt *b = world->bayes;
  long k, q, g, h, *rep, *par, *ord, *used;
  double lo = MYREAL_MAX, hi = -MYREAL_MAX, *x, *w, *f, *U, *A, *T;
  boolean logg;
  ordm_done = TRUE;
  ordm_node = (long *) mycalloc ((size_t) (np + 1), sizeof (long));
  for (k = 0; k <= np; k++)
    ordm_node[k] = -1;
  if (!world->has_speciation || world->options->divergence_order == DIVORDER_NONE || ns < 2)
    return;
  /* nodes: distinct D parameters */
  rep = (long *) mycalloc ((size_t) ns, sizeof (long));
  par = (long *) mycalloc ((size_t) ns, sizeof (long));
  used = (long *) mycalloc ((size_t) ns, sizeof (long));
  ordm_n = 0;
  for (k = 0; k < ns; k++)
    {
      const long p = ordm_rep (world, world->species_model[k].paramindex_mu);
      for (q = 0; q < ordm_n; q++)
        if (rep[q] == p)
          break;
      if (q == ordm_n)
        rep[ordm_n++] = p;
    }
  for (k = 0; k < ordm_n; k++)
    par[k] = -1;
  for (k = 0; k < ns; k++)
    {
      const long c = species_order_partner (world, k);
      long nc, nq;
      if (c < 0)
        continue;
      const long pc = ordm_rep (world, world->species_model[k].paramindex_mu);
      const long pq = ordm_rep (world, world->species_model[c].paramindex_mu);
      for (nc = 0; rep[nc] != pc; nc++);
      for (nq = 0; rep[nq] != pq; nq++);
      if (nc != nq && par[nc] < 0)
        {
          par[nc] = nq;
          used[nc] = used[nq] = 1;
        }
    }
  for (k = 0; k < ordm_n; k++)
    if (used[k])
      break;
  if (k == ordm_n)
    {
      myfree (rep); myfree (par); myfree (used);
      return;
    }
  /* grid over all prior ranges, logarithmic when they span > 3 decades */
  ordm_min = (double *) mycalloc ((size_t) ordm_n, sizeof (double));
  ordm_max = (double *) mycalloc ((size_t) ordm_n, sizeof (double));
  for (k = 0; k < ordm_n; k++)
    {
      ordm_min[k] = b->minparam[rep[k]];
      ordm_max[k] = b->maxparam[rep[k]];
      if (ordm_min[k] < lo) lo = ordm_min[k];
      if (ordm_max[k] > hi) hi = ordm_max[k];
    }
  if (!(hi > lo))
    hi = lo + 1.0;
  logg = lo > 0.0 && hi / lo > 1000.0;
  ordm_e = (double *) mycalloc ((size_t) (G + 1), sizeof (double));
  x = (double *) mycalloc ((size_t) G, sizeof (double));
  w = (double *) mycalloc ((size_t) G, sizeof (double));
  for (g = 0; g <= G; g++)
    ordm_e[g] = logg ? exp (log (lo) + (log (hi) - log (lo)) * (double) g / (double) G)
                     : lo + (hi - lo) * (double) g / (double) G;
  for (g = 0; g < G; g++)
    {
      x[g] = 0.5 * (ordm_e[g] + ordm_e[g + 1]);
      w[g] = ordm_e[g + 1] - ordm_e[g];
    }
  /* own prior densities */
  f = (double *) mycalloc ((size_t) (ordm_n * G), sizeof (double));
  for (k = 0; k < ordm_n; k++)
    {
      double *fk = f + k * G;
      if (!(ordm_max[k] > ordm_min[k]))
        {   /* fixed: point mass in its cell */
          for (g = 0; g < G - 1 && ordm_e[g + 1] <= ordm_min[k]; g++);
          fk[g] = 1.0 / w[g];
          continue;
        }
      for (g = 0; g < G; g++)
        if (x[g] >= ordm_min[k] && x[g] <= ordm_max[k])
          {
            const double lp = (*log_prior_1[rep[k]]) (world, rep[k], x[g]);
            fk[g] = (lp > (double) -HUGE && isfinite (lp)) ? exp (lp) : 0.0;
          }
    }
  /* post-order: children before their partner */
  ord = (long *) mycalloc ((size_t) ordm_n, sizeof (long));
  {
    long *depth = (long *) mycalloc ((size_t) ordm_n, sizeof (long)), d, m = 0, maxd = 0;
    for (k = 0; k < ordm_n; k++)
      {
        for (d = 0, q = par[k]; q >= 0 && d <= ordm_n; q = par[q], d++);
        depth[k] = d;
        if (d > maxd) maxd = d;
      }
    for (d = maxd; d >= 0; d--)
      for (k = 0; k < ordm_n; k++)
        if (depth[k] == d)
          ord[m++] = k;
    myfree (depth);
  }
  U = (double *) mycalloc ((size_t) (ordm_n * G), sizeof (double));
  A = (double *) mycalloc ((size_t) (ordm_n * G), sizeof (double));
  T = (double *) mycalloc ((size_t) G, sizeof (double));
  for (h = 0; h < ordm_n; h++)
    {   /* up: U_k(x) = mass of k's subtree with D_k <= x */
      double cum = 0.0;
      k = ord[h];
      for (g = 0; g < G; g++)
        {
          double m = f[k * G + g];
          for (q = 0; q < ordm_n; q++)
            if (par[q] == k)
              m *= U[q * G + g];
          U[k * G + g] = cum + 0.5 * m * w[g];
          cum += m * w[g];
        }
    }
  for (h = ordm_n - 1; h >= 0; h--)
    {   /* down: A_k(x) = mass of the rest with D_partner >= x */
      double cum = 0.0;
      k = ord[h];
      if (par[k] < 0)
        {
          for (g = 0; g < G; g++)
            A[k * G + g] = 1.0;
          continue;
        }
      q = par[k];
      for (g = 0; g < G; g++)
        {
          long s;
          T[g] = f[q * G + g] * A[q * G + g];
          for (s = 0; s < ordm_n; s++)
            if (s != k && par[s] == q)
              T[g] *= U[s * G + g];
        }
      for (g = G - 1; g >= 0; g--)
        {
          A[k * G + g] = cum + 0.5 * T[g] * w[g];
          cum += T[g] * w[g];
        }
    }
  ordm_lm = (double *) mycalloc ((size_t) (ordm_n * G), sizeof (double));
  for (k = 0; k < ordm_n; k++)
    {
      double sum = 0.0, *lm = ordm_lm + k * G;
      for (g = 0; g < G; g++)
        {
          double m = f[k * G + g] * A[k * G + g];
          for (q = 0; q < ordm_n; q++)
            if (par[q] == k)
              m *= U[q * G + g];
          lm[g] = m;
          sum += m * w[g];
        }
      for (g = 0; g < G; g++)
        lm[g] = (lm[g] > 0.0 && sum > 0.0) ? log (lm[g] / sum) : (double) -HUGE;
      if (used[k] && ordm_max[k] > ordm_min[k] && sum > 0.0)
        ordm_node[rep[k]] = k;
    }
  for (k = 0; k < ns; k++)   /* every member of a tied group uses the group's marginal */
    {
      const long p = world->species_model[k].paramindex_mu;
      if (world->species_model[k].type == 't')
        ordm_node[p] = ordm_node[ordm_rep (world, p)];
    }
  myfree (rep); myfree (par); myfree (used); myfree (ord);
  myfree (x); myfree (w); myfree (f); myfree (U); myfree (A); myfree (T);
}

/* log prior density of parameter p at v as a marginal: the ordered
   marginal for a mean split time under divergence-order, else its prior */
static MYREAL order_marginal_logprior (world_fmt *world, long p, MYREAL v)
{
  long k, g, a, z;
  const long G = ORDM_G;
  if (!ordm_done)
    ordm_setup (world);
  k = ordm_node[p];
  if (k < 0)
    return (*log_prior_1[p]) (world, p, v);
  if (v < ordm_min[k] || v > ordm_max[k])
    return (double) -HUGE;
  a = 0; z = G;   /* cell of v: ordm_e[a] <= v < ordm_e[a+1] */
  while (z - a > 1)
    {
      const long m = (a + z) / 2;
      if (ordm_e[m] <= v) a = m; else z = m;
    }
  g = a;
  {   /* linear interpolation of the log density between cell mids */
    const double *lm = ordm_lm + k * G;
    const double xm = 0.5 * (ordm_e[g] + ordm_e[g + 1]);
    const long g2 = (v >= xm) ? (g + 1 < G ? g + 1 : g) : (g > 0 ? g - 1 : g);
    const double xm2 = 0.5 * (ordm_e[g2] + ordm_e[g2 + 1]);
    if (g2 == g || !(lm[g2] > (double) -HUGE) || !(lm[g] > (double) -HUGE))
      return lm[g];
    return lm[g] + (lm[g2] - lm[g]) * (v - xm) / (xm2 - xm);
  }
}

/* marginal prior of S, int p_c(S/D)/D p(D) dD over the D prior (plots and
   the All row divide by it); p(D) is the ordered marginal under
   divergence-order */
static MYREAL splitcv_marginal (world_fmt *world, long ps, long pm, MYREAL S)
{
  const bayes_fmt *b = world->bayes;
  const long n = 400;
  const MYREAL lo = b->minparam[pm], hi = b->maxparam[pm];
  MYREAL m = (double) -HUGE, sum = 0.0, *v;
  long g;
  if (!(hi > lo))
    return splitcv_logprior (world, ps, S, lo);
  v = (MYREAL *) mycalloc ((size_t) n, sizeof (MYREAL));
  for (g = 0; g < n; g++)
    {
      const MYREAL D = lo + (hi - lo) * (g + 0.5) / n;
      const MYREAL pd = order_marginal_logprior (world, pm, D);
      const MYREAL ps_ = splitcv_logprior (world, ps, S, D);
      v[g] = (pd > (double) -HUGE && ps_ > (double) -HUGE) ? pd + ps_ + LOG ((hi - lo) / n) : (double) -HUGE;
      if (v[g] > m)
        m = v[g];
    }
  if (!(m > (double) -HUGE))
    {
      myfree (v);
      return (double) -HUGE;
    }
  for (g = 0; g < n; g++)
    if (v[g] > (double) -HUGE)
      sum += EXP (v[g] - m);
  myfree (v);
  return m + LOG (sum);
}

/* sum over the S parameters of log p(S|D), as calculate_prior() counts them */
MYREAL splitcv_sum (world_fmt *world)
{
  const long np = world->numparam;
  long i, j, pm;
  MYREAL v = 0.0;
  for (i = 0; i < np; i++)
    if (!shortcut (i, world, &j) && splitcv_is_s (world, j, &pm))
      {
        const MYREAL lp = splitcv_logprior (world, j, world->param0[j], world->param0[pm]);
        if (!(lp > (double) -HUGE))
          return (double) -HUGE;
        v += lp;
      }
  return v;
}

/* start values: an S outside [cmin D, cmax D] starts at cmean D */
boolean splitcv_start_repair (world_fmt *world)
{
  long k, t;
  boolean changed = FALSE;
  if (!world->options->splitstd_cv || splitcv_cf == NULL)
    return FALSE;
  for (k = 0; k < world->species_model_size; k++)
    {
      species_fmt *s = &world->species_model[k];
      const long ps = s->paramindex_sigma, pm = s->paramindex_mu;
      MYREAL cmin, cmax, cmean;
      const MYREAL D = world->param0[pm], S = world->param0[ps];
      splitcv_cbounds (ps, &cmin, &cmax, &cmean);
      if (D > 0.0 && S >= cmin * D && S <= cmax * D)
        continue;
      world->param0[ps] = cmean * (D > 0.0 ? D : world->bayes->maxparam[pm] * 0.5);
      s->sigma = world->param0[ps];
      if (s->type == 't')
        for (t = 0; t < world->species_model_size; t++)
          {
            species_fmt *o = &world->species_model[t];
            if (o != s && o->type == 't' && o->from == s->from)
              {
                o->sigma = s->sigma;
                world->param0[o->paramindex_sigma] = s->sigma;
              }
          }
      changed = TRUE;
    }
  return changed;
}

//
// the prior of one parameter as the joint multi-locus combination needs it:
// a split mean D under divergence-order with its own prior density (the
// joint applies the order constraint itself; the ordered marginal of
// scaling_prior() times that constraint was not the ordered prior,
// 7.0.132 / 6.1.108)
MYREAL scaling_prior_joint(world_fmt *world, long numparam, MYREAL val)
{
    long pm;
    if (splitcv_is_s (world, numparam, &pm))
      return splitcv_marginal (world, numparam, pm, val);
    return (*log_prior_1[numparam])(world,numparam,val);
}

//
// scaling prior used for multiple loci posterior
MYREAL scaling_prior(world_fmt *world, long numparam, MYREAL val)
{
    long pm;
    if (splitcv_is_s (world, numparam, &pm))
      return splitcv_marginal (world, numparam, pm, val);
    return order_marginal_logprior (world, numparam, val);
}


MYREAL calculate_prior(world_fmt *world)
{
  const long np = world->numparam;//world->numpop2 + world->bayes->mu + world->species_model_size * 2 + world->grownum;
    long i;
    long j;
    long pm;
    MYREAL retval=0.0;
    
    for (i=0;i<np;i++)
    {
      //if (world->bayes->map[i][1] != INVALID)
      if(!shortcut(i,world,&j))
        {
          if (splitcv_is_s (world, j, &pm))   /* splitstd-cv: p(S|D) */
            retval += splitcv_logprior (world, j, world->param0[j], world->param0[pm]);
          else
            retval += (*log_prior_1[j])(world,j,world->param0[j]);
        }
    }
    return retval;
}

void calculate_plotter_priors(world_fmt *world)
{
    bayes_fmt *bayes = world->bayes;
    long np = world->numparam;//world->numpop2 + world->bayes->mu + world->species_model_size * 2 + world->grownum;
    MYREAL *priors;
    MYREAL *maxpriors;
    MYREAL *totalspriors;
    boolean *visited;
    long *bins = world->bayes->histogram[0].bins;
    //MYREAL allpriortotal;
    long targetsumbin;
    long pa0, pa, bin;
    MYREAL h,v,w, logw;
    visited = (boolean *) mycalloc(np,sizeof(boolean));
#ifdef DEBUG
    // float * sums = (float *) mycalloc(np,sizeof(float));
#endif
    priors = (MYREAL *) mycalloc(bayes->histogram[0].binsum, sizeof(MYREAL));
    doublevec1d(&maxpriors, np);
    doublevec1d(&totalspriors, np);
    targetsumbin = 0;
    memset(visited,0,sizeof(boolean)*(size_t) np);
    for(pa0 = 0; pa0 < np; pa0++)
    {
        if(shortcut(pa0,world,&pa))
            continue;
        //1229if(world->options->custm2[pa] == 'd')
        //1229    continue;
        if(visited[pa]==TRUE)
            continue;
        visited[pa] = TRUE;
        (void) w; (void) h; (void) logw;
        maxpriors[pa] = (double) -HUGE;
        for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
        {
            v = bayes_hist_mid(world->bayes, pa, world->bayes->histogram[0].minima[pa], bin-targetsumbin);
            priors[bin] = scaling_prior(world,pa,v);
            if(priors[bin] > maxpriors[pa])
                maxpriors[pa] = (MYREAL) priors[bin];
        }
        totalspriors[pa]=0.0;
        for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
        {   /* prior mass of the bin: density times its width (log bins vary) */
            totalspriors[pa] += exp(priors[bin] - maxpriors[pa])
              * bayes_hist_width(world->bayes, pa, world->bayes->histogram[0].minima[pa], bin-targetsumbin);
        }
        if(totalspriors[pa]>=0.0)
            totalspriors[pa] = log(totalspriors[pa]) + maxpriors[pa];
        else
            totalspriors[pa]= (double) -HUGE;
        for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
        {
            priors[bin] = exp(priors[bin]);
#ifdef DEBUG
            //sums[pa] += priors[bin];
#endif
        }
        targetsumbin += bins[pa];
    }
#ifdef DEBUG
    //for(pa0 = 0; pa0 < np; pa0++)
    //    printf("sums[%li]=%f ==?== 1.0??\n",pa0,sums[pa0]);
    //myfree(sums);
#endif
    world->bayes->priors = priors;
    myfree(maxpriors);
    myfree(totalspriors);
    myfree(visited);
}


//
// verbose log to stdout: report all changes [too much output, this will slow down run a lot]
void print_bayes_verbose(long which, world_fmt *world, MYREAL newparam, boolean success)
{
    long i;
    //  long frompop;
    //long topop;
    //MYREAL theta;
    
    if(world->options->verbose)
    {
        fprintf(stdout,"%i> <%li> ", myID, which);
        for(i=0;i<world->numpop;i++)
            fprintf(stdout,"%f ", which==i ? newparam : world->param0[i]);
        //@@if(world->options->usem)
        //@@{
        for(i=world->numpop;i<world->numpop2;i++)
            fprintf(stdout,"%f ", which==i ? newparam : world->param0[i]);
        //@@}
        //@@else
        //@@	{
        //@@ for(i=world->numpop;i<world->numpop2;i++)
        //@@   {
        //@@m2mm(i,world->numpop,&frompop,&topop);
        //@@theta = world->param0[topop];
        //@@fprintf(stdout,"%f ", which==i ? newparam * theta :
        //@@      world->param0[i] * theta);
        //@@	  }
        //@@}
        if(world->bayes->mu)
            fprintf(stdout,"%f ", which==world->numpop2 ? newparam : world->options->mu_rates[world->locus]);
        fprintf(stdout,"%f %c\n",world->param_like,success ? '*': ' ');
    }
}

/* Divergence slide (2026-11-19). A proposal of a split-time mean D changes D
   at a fixed genealogy, but every crossing of that split ('d' event) lies
   within a few S of D, so with a small S the D move is pinned by the
   crossings and the crossings by D: the chain creeps in steps of about S
   (per-locus D coverage 0.78 for S < 1e-4). With probability 1/2 the D
   proposal D -> D' = D + delta also shifts every crossing of that split (and
   of the splits tied to it, 't') by delta. The shift is deterministic given
   D', Jacobian 1, its reverse is the shift by -delta, so the Hastings ratio
   of the D proposal is unchanged; a crossing that would pass a neighbouring
   node is a zero-probability proposal (rejected). Crossing nodes do not
   enter the branch lengths (set_v crawls past them), so the data likelihood
   is unchanged and only p(G) is recomputed. On by default (narrow-S
   coverage: per-locus D 0.80 -> 0.95; exact under NODATA, 24 seeds);
   MIGRATE_DSLIDE=0 turns it off, MIGRATE_DSLIDE_CHECK=1 checks that the
   data likelihood is unchanged and prints acceptance counts. */
static node **dslide_node = NULL;
static MYREAL *dslide_old = NULL;
static long dslide_n = 0;
static long dslide_alloc = 0;
static long dslide_stat[5] = {0, 0, 0, 0, 0}; /* D moves, slides, valid, accepted; plain accepted */

static boolean dslide_on (void)
{
  static int on = -1;
  if (on < 0)
    {
      const char *e = getenv ("MIGRATE_DSLIDE");
      on = (e != NULL && atoi (e) <= 0) ? 0 : 1;
    }
  return on == 1;
}

/* probability that a D move slides its crossings: 1 for a sharp split
   (splitstd=0, or an S prior bound below 1e-6 of the D bound): a D move
   that leaves the crossings at the old D is never accepted there, and
   auto-tune then shrank the D window to its floor (11b: D stuck where
   burn-in left it, Joint D_1->2 7% low). The value depends only on the
   priors, so each kernel stays reversible. */
static MYREAL dslide_prob (world_fmt *world, long specid)
{
  const species_fmt *s = &world->species_model[specid];
  /* the exponential split model has no spread: its crossings do not sit at D */
  if (world->species_model_dist == NORMAL_DIST
      && (world->options->splitstd_zero || s->sigmamax <= 1e-6 * s->max))
    return 1.0;
  return 0.5;
}

static boolean dslide_check (void)
{
  static int chk = -1;
  if (chk < 0)
    chk = getenv ("MIGRATE_DSLIDE_CHECK") != NULL ? 1 : 0;
  return chk == 1;
}

static boolean dslide_in_set (node *p)
{
  long j;
  for (j = 0; j < dslide_n; j++)
    if (dslide_node[j] == p)
      return TRUE;
  return FALSE;
}

/* shifts the crossings of split specid (and its 't' group) by delta; FALSE
   (nothing changed) when a crossing would leave its branch segment */
static boolean dslide_apply (world_fmt *world, long specid, MYREAL delta)
{
  species_fmt *s = &world->species_model[specid];
  timelist_fmt *tv = &world->treetimes[0];
  long i, j;
  dslide_n = 0;
  for (i = 0; i < tv->T; i++)
    {
      node *E = tv->tl[i].eventnode;
      species_fmt *m;
      if (E == NULL || E->type != 'd')
        continue;
      m = get_fixed_species_model (E->pop, E->actualpop, world->species_model, world->species_model_size);
      if (m == NULL || !(m == s || (s->type == 't' && m->type == 't' && m->from == s->from)))
        continue;
      if (dslide_n == dslide_alloc)
        {
          dslide_alloc = dslide_alloc * 2 + 16;
          dslide_node = (node **) myrealloc (dslide_node, (size_t) dslide_alloc * sizeof (node *));
          dslide_old = (MYREAL *) myrealloc (dslide_old, (size_t) dslide_alloc * sizeof (MYREAL));
        }
      dslide_node[dslide_n] = showtop (E);
      dslide_old[dslide_n] = showtop (E)->tyme;
      dslide_n++;
    }
  if (dslide_n == 0)
    return TRUE;
  /* the neighbours that do not move bound each crossing (a neighbour that
     moves with it keeps its order, so the check is symmetric) */
  for (j = 0; j < dslide_n; j++)
    {
      /* parent and child from the structure: only the top nodelet of a
         node carries a reliable time (a crossing above another crossing
         read 0 through its lower nodelet, 2026-11-19) */
      node *top = showtop (dslide_node[j]);
      node *up = top->back != NULL ? showtop (top->back) : NULL;
      node *dn = top->next->back != NULL ? showtop (top->next->back) : NULL;
      const MYREAL t = top->tyme + delta;
      if (dn == NULL || top->next->next != top)
        {
          dslide_n = 0;
          return FALSE;
        }
      if (!(t > 0.0)
          || (!dslide_in_set (dn) && !(t > dn->tyme))
          || (up != NULL && !dslide_in_set (up) && up->type != 'r' && !(t < up->tyme)))
        {
          dslide_n = 0;
          return FALSE;
        }
    }
  for (j = 0; j < dslide_n; j++)
    adjust_time_all (dslide_node[j], dslide_old[j] + delta);
  construct_tymelist (world, tv);
  if (dslide_check ())
    {   /* the data likelihood must not change */
      const MYREAL old = world->likelihood[world->G];
      MYREAL nl;
      first_smooth (world, world->locus);
      nl = treelikelihood (world);
      if (fabs (nl - old) > 1e-6 * (1.0 + fabs (old)))
        fprintf (stderr, "DSLIDECHECK locus %li: data likelihood %.10g -> %.10g (n %li, delta %g)\n",
                 world->locus, old, nl, dslide_n, delta);
      world->likelihood[world->G] = old;
      for (j = 0; j < dslide_n; j++)
        {
          node *E = dslide_node[j], *top = showtop (E), *r;
          long nl = 1;
          for (r = top->next; r != top; r = r->next)
            nl++;
          for (r = top->next; !r->top; r = r->next)
            if (r->back != NULL && showtop (r->back)->tyme > top->tyme)
              fprintf (stderr, "DSLIDEBAD node %li type %c E-is-top %d nodelets %li old %g new %g child type %c t %g; "
                       "E->back %c %g E->next->back %c %g\n", top->id, top->type, E->top, nl, dslide_old[j], top->tyme,
                       showtop (r->back)->type, showtop (r->back)->tyme,
                       E->back ? E->back->type : '-', E->back ? E->back->tyme : -1.0,
                       E->next->back ? E->next->back->type : '-', E->next->back ? E->next->back->tyme : -1.0);
        }
      traverse_check (crawlback (world->root->next));
    }
  return TRUE;
}

static void dslide_undo (world_fmt *world)
{
  long j;
  if (dslide_n == 0)
    return;
  for (j = 0; j < dslide_n; j++)
    adjust_time_all (dslide_node[j], dslide_old[j]);
  construct_tymelist (world, &world->treetimes[0]);
  dslide_n = 0;
}

//
// standard metropolis proposal
MYREAL uniform_proposal(long which, world_fmt * world, MYREAL *oldparam, boolean *success)
{
  const long  numpop2 = world->numpop2;
  const long  npx = world->numparamcumvec[SPLITSTDPRIOR];//numpop2 + world->species_model_size * 2;
  const long  npg = world->numparamcumvec[GROWTHPRIOR];
  const long  npx2 = world->numparam;
  const MYREAL themin = world->bayes->minparam[which];
  const MYREAL themax = world->bayes->maxparam[which];
  //  MYREAL      mean;
  MYREAL      delta;
  MYREAL      newparam= -999;
  MYREAL      oldval;
  MYREAL      r;
  MYREAL      newval = -HUGE;
  MYREAL      hastingsratio;
  MYREAL      accept_heat = 1.0; // newval/oldval are p(G|params) except for the rate move
  MYREAL      acc_new = 0.0, acc_old = 0.0; // what bayes_accept compares in the rate move
  boolean     rate_move = FALSE;
  long specid = -1;
  const MYREAL      murate = world->options->mu_rates[world->locus];
  MYREAL    * param0 = world->param0;
  bayes_fmt * bayes = world->bayes;
  boolean is_mu=FALSE;//this is the mean of the speciation time mu
  boolean slid = FALSE; // divergence slide: the crossings moved with D
  const boolean verbose = (world->heat > (1.0  - SMALLEPSILON)) && myID==MASTER && world->options->verbose;
  
  // calculate the probability for the old parameter set
  // this is done from scratch because the tree might have changed in the last step
  delta  = bayes->delta[which];
  oldval = probg_treetimes(world);
  r = UNIF_RANDUM();
  // draw a new parameter from the prior distribution
  // for migration parameters we need to distinguish whether the
  // prior is in terms of M or xNm
  if(which < world->numpop) //Theta
    {
      newparam = (*propose_new[which]) (param0[which],which, world, &r);
      check_min_max_param(&newparam,themin,themax);
      hastingsratio = (*hastings_ratio[which])(newparam, oldparam[which], delta, r, bayes, which);
      // add the prior ratio to the log of the hastings ratios
      hastingsratio += (*log_prior_ratio[which])(newparam,oldparam[which], bayes, which);
      bayes_set_param(world->param0,newparam,which,world->options->custm2, world->numpop);
      reprecalc_world(world, which);
      // calculate prob(G|params)prob(D|G)
      newval = probg_treetimes(world);
    }
  else if(which < numpop2) //migration
    {
      newparam = (*propose_new[which]) (param0[which], which, world, &r);
      check_min_max_param(&newparam,themin,themax);
      hastingsratio = (*hastings_ratio[which])(newparam, oldparam[which], delta, r, bayes, which);
      // add the prior ratio to the log of the hastings ratios
      hastingsratio += (*log_prior_ratio[which])(newparam,oldparam[which], bayes, which);
      bayes_set_param(world->param0,newparam,which,world->options->custm2, world->numpop);
      reprecalc_world(world, which);
      // calculate prob(G|params)
      newval = probg_treetimes(world);
    }
  else if(bayes->mu && which == numpop2) //rate
    {
      newparam = -1000.0;
      newparam = (*propose_new[which]) (murate, which, world, &r);
      check_min_max_param(&newparam,themin,themax);
      hastingsratio = (*hastings_ratio[which])(newparam, murate, delta, r, bayes, which);
      // add the prior ratio to the log of the hastings ratios
      hastingsratio += (*log_prior_ratio[which])(newparam, murate, bayes, which);
      // The genealogy is kept in reference time: setting the rate rescales
      // every node time by r'/r and changes the data likelihood. The move is
      // the bijection (t, r) -> (t r'/r, r'), so the acceptance needs the
      // heated data-likelihood ratio, the exact p(G) ratio and the Jacobian
      // (r'/r)^K of the K event times (for the plain model the last two
      // cancel analytically). It used to accept on the p(G) ratio alone, which
      // pulled r to the lower prior bound (NODATA: mean 0.12 for U(0.1,10)).
      {
        const MYREAL oldlike = world->likelihood[world->G];
        const long nev = mlh_count_events(world);
        world->options->mu_rates[world->locus] = newparam;
        world->options->lmu_rates[world->locus] = log(newparam);
        // change the tree length because of the rate
        reprecalc_world(world, which);
        recalc_timelist(world, world->options->mu_rates[world->locus] , oldparam[which]);
        // calculate prob(G|params)
        newval = probg_treetimes(world);
        hastingsratio += (newval - oldval) + nev * log(newparam / murate);
        rate_move = TRUE;
        accept_heat = world->heat;
        if (world->options->prioralone)
          acc_new = acc_old = 0.0;
        else
          {
            acc_new = world->likelihood[world->G];
            acc_old = oldlike;
          }
      }
    }
  else if (which < npx)// speciation
    {
      //warning("GROWTH has issues with speciation");
      /* divergence-order: propose D only inside the interval its child and
         parent splits leave (proposal and Hastings ratio on the narrowed
         bounds; the prior ratio on the real ones). Proposals outside the
         order were rejected before, about 44% of the D moves in 11b */
      MYREAL olo = 0.0, ohi = 0.0, savemin = 0.0, savemax = 0.0, ssmin = 0.0, ssmax = 0.0;
      species_fmt *ospec = NULL;
      /* splitstd-cv: an S move runs in c = S/D (D fixed during it, so the
         Jacobian cancels): propose c with the c prior swapped in, then S = c D;
         a D move adds the ratio p(S|D')/p(S|D) of every S it carries */
      long cvpm = -1;
      const boolean cvS = splitcv_is_s (world, which, &cvpm);
      const MYREAL cvold = (world->options->splitstd_cv && !cvS) ? splitcv_sum (world) : 0.0;
      MYREAL cvkeep[16], cvD = 1.0, cvsmin = 0.0, cvsmax = 0.0, oldp = oldparam[which];
      species_fmt *cvspec = NULL;
      const boolean narrowed = species_order_bounds(world, which, &olo, &ohi);
      if (narrowed)
        {
          ospec = get_which_species_model(which, world->species_model, world->species_model_size);
          savemin = bayes->minparam[which]; savemax = bayes->maxparam[which];
          ssmin = ospec->min; ssmax = ospec->max;
          bayes->minparam[which] = olo; bayes->maxparam[which] = ohi;
          ospec->min = olo; ospec->max = ohi;
        }
      if (cvS)
        {
          cvspec = get_which_species_model(which, world->species_model, world->species_model_size);
          cvD = world->param0[cvpm];
          splitcv_swap (bayes, which, cvkeep, TRUE);
          cvsmin = cvspec->sigmamin; cvsmax = cvspec->sigmamax;
          cvspec->sigmamin = bayes->minparam[which]; cvspec->sigmamax = bayes->maxparam[which];
          oldp = oldparam[which] / cvD;
          world->param0[which] = oldp;
        }
      specid = propose_new_spec_mu(world, which, &is_mu, &newparam);
      hastingsratio = (*hastings_ratio[which])(newparam, oldp, delta, r, bayes, which);
      if (narrowed)
        {
          bayes->minparam[which] = savemin; bayes->maxparam[which] = savemax;
          ospec->min = ssmin; ospec->max = ssmax;
        }
      hastingsratio += (*log_prior_ratio[which])(newparam, oldp, bayes, which);
      if (cvS)
        {   /* back to S units */
          long t;
          splitcv_swap (bayes, which, cvkeep, FALSE);
          cvspec->sigmamin = cvsmin; cvspec->sigmamax = cvsmax;
          newparam *= cvD;
          cvspec->sigma = newparam;
          if (cvspec->type == 't')
            for (t = 0; t < world->species_model_size; t++)
              {
                species_fmt *o = &world->species_model[t];
                if (o != cvspec && o->type == 't' && o->from == cvspec->from)
                  {
                    o->sigma = newparam;
                    world->param0[o->paramindex_sigma] = newparam;
                  }
              }
        }
      bayes_set_param(world->param0,newparam,which,world->options->custm2, world->numpop);
      if (world->options->splitstd_cv && !cvS && hastingsratio > (double) -HUGE)
        {
          const MYREAL cvnew = splitcv_sum (world);
          hastingsratio = (cvnew > (double) -HUGE && cvold > (double) -HUGE)
            ? hastingsratio + cvnew - cvold : (double) -HUGE;
        }
      /* divergence-order TREE/RANK: the prior is zero where a split is older than
         the split that created its ancestor */
      if (is_mu && !species_order_ok(world, world->param0))
        hastingsratio = -HUGE;
      else if (is_mu && dslide_on() && UNIF_RANDUM() < dslide_prob(world, specid))
        {
          slid = TRUE;
          if (!dslide_apply(world, specid, newparam - oldparam[which]))
            hastingsratio = -HUGE;
        }
      reprecalc_world(world, which);
      // calculate prob(G|params)
      newval = probg_treetimes(world);
    }
  else if (world->has_growth && which < npg) //Growth
    {
      long gw = world->options->growpops[which-npx]-1;// was which-npx
      if (gw<0)
	{
	  return oldval; // this should not be a choice for 'which' because it should be mapped out.
	  //error("proposal for new growth value tried to use a no-growth population\n");
	}
      else
	{
	  //growthprop = TRUE;
	  world->savegrowth[gw] = world->growth[gw];
	  world->growth[gw] = (*propose_new[which]) (world->growth[gw],which, world, &r);
	  //fprintf(stdout,"%i> new growth[%li]=%f trial\n",myID, gw,newparam);
	  check_min_max_param(&world->growth[gw],themin,themax);
	  newparam = world->growth[gw];
	  hastingsratio = (*hastings_ratio[which])(world->growth[gw], world->savegrowth[gw], delta, r, bayes, which);
	  // add the prior ratio to the log of the hastings ratios
	  hastingsratio += (*log_prior_ratio[which])(world->growth[gw], world->savegrowth[gw], bayes, which);
	  bayes_set_param(world->param0,newparam,which,world->options->custm2, world->numpop);
	  //reprecalc_world(world, which);
	}
      // calculate prob(G|params)
      newval = probg_treetimes(world);
      //printf("%c Growth which=%li newval=%f oldval=%f diff=%f\n", newval-oldval>0 ? '+' : '-', which,newval,oldval,newval-oldval);
    }
  else if (which < npx2 && world->has_mlalpha && world->tri_mlalpha != FIXED)
    {
      long gw = world->options->mlalphapops[which-npg]-1;// was which-npx
      if (gw<0)
	{
	  return oldval; // this should not be a choice for 'which' because it should be mapped out.	 
	}
      else
	{
	  world->savemlalpha[gw] = world->mlalpha[gw];
	  world->mlalpha[gw] = (*propose_new[which]) (world->mlalpha[gw],which, world, &r);
	  //fprintf(stdout,"%i> new growth[%li]=%f trial\n",myID, gw,newparam);
	  check_min_max_param(&world->mlalpha[gw],themin,themax);
	  newparam = world->mlalpha[gw];
	  hastingsratio = (*hastings_ratio[which])(world->mlalpha[gw], world->savemlalpha[gw], delta, r, bayes, which);
	  // add the prior ratio to the log of the hastings ratios
	  hastingsratio += (*log_prior_ratio[which])(world->mlalpha[gw], world->savemlalpha[gw], bayes, which);
	  bayes_set_param(world->param0,newparam,which,world->options->custm2, world->numpop);
	  //reprecalc_world(world, which);
	}
      // calculate prob(G|params)
      newval = probg_treetimes(world);
      //printf("%c ML-alpha which=%li newval=%f oldval=%f diff=%f\n", newval-oldval>0 ? '+' : '-', which,newval,oldval,newval-oldval);      
    }
  else
    {
      hastingsratio = -HUGE;
      newval = -HUGE;
    }
    //Acceptance or rejection of the new value
  /* newval/oldval are p(G|params): not heated (power posterior) */
  if (rate_move)
    *success = bayes_accept(acc_new, acc_old, accept_heat, hastingsratio);
  else
    *success = bayes_accept(newval, oldval, 1.0, hastingsratio);
  if (is_mu && world->cold && dslide_check ())
    {
      dslide_stat[0]++;
      if (slid)
        {
          dslide_stat[1]++;
          dslide_stat[2] += hastingsratio > -HUGE;
          dslide_stat[3] += *success;
        }
      else
        dslide_stat[4] += *success;
      if (dslide_stat[0] % 20000 == 0)
        fprintf (stderr, "DSLIDESTAT locus %li: D moves %li, slides %li (valid %li, accepted %li), plain accepted %li\n",
                 world->locus, dslide_stat[0], dslide_stat[1], dslide_stat[2], dslide_stat[3], dslide_stat[4]);
    }
  if(*success)
    {
      if(verbose)
	print_bayes_verbose(which,world, newparam, *success);
      return newval;
    }
  else //undo all the changes because change was not accepted
    {
#ifdef DEBUG
      if(verbose)
	print_bayes_verbose(which,world, newparam, *success);
#endif
      if(which<numpop2)
	{
	  bayes_set_param(world->param0,oldparam[which],which,world->options->custm2, world->numpop);
	  reprecalc_world(world, which);
	}
      // mutation rate undo
      else if(bayes->mu && which==numpop2)
	{
	  recalc_timelist(world, oldparam[which], world->options->mu_rates[world->locus]);
	  world->options->mu_rates[world->locus] = oldparam[which];
	  world->options->lmu_rates[world->locus] = log(oldparam[which]);
	  world->param0[which] = oldparam[which];
	  reprecalc_world(world, which);
	}
      // speciation stuff undo
      else if(which < npx)
	{
	  if (slid)
	    dslide_undo(world);
	  world->param0[which] = oldparam[which];
	  if(is_mu)
	    world->species_model[specid].mu = (double) oldparam[which];
	  else
	    world->species_model[specid].sigma = (double) oldparam[which];
	  if(world->species_model[specid].type == 't')
	    {
	      long t;
	      for (t=0;t<world->species_model_size;t++)
		{
		  species_fmt *s     = &world->species_model[specid];
		  species_fmt *other = &world->species_model[t];
		  if(s->from == other->from && other->type == 't')
		    {
		      other->mu = s->mu;
		      other->sigma = s->sigma;
		      long y = t*2 + world->bayes->mu + world->numpop2;
		      world->param0[y] = (MYREAL) s->mu;
		      world->param0[y+1] = (MYREAL) s->sigma;
		    }
		}
	    }
	}
      else if  (world->has_growth && which < npg) //Growth
	{
	  if (world->options->growpops[which-npx]!=0)
	    {
	      long gw = world->options->growpops[which-npx] - 1;
	      world->growth[gw] = world->savegrowth[gw];
	      world->param0[which] = world->growth[gw];
	      //printf(".");fflush(stdout);
	    }
	}
      else if (which < npx2 && world->has_mlalpha && world->tri_mlalpha != FIXED)
	{
	  if (world->options->mlalphapops[which-npg]!=0)
	    {
	      long gw = world->options->mlalphapops[which-npg] - 1;
	      world->mlalpha[gw] = world->savemlalpha[gw];
	      world->param0[which] = world->mlalpha[gw];
	      //printf(".");fflush(stdout);
	    }
	}
      //printf("  %li %f %f\n",which,newval, oldval);
      //printf(".");fflush(stdout);
      return oldval;
    }
}

void traverse_adjust(node *theNode, MYREAL new_old_ratio)
{
    MYREAL age = 0.;
    node * right=NULL;
    if(theNode == NULL)
        return;
    
    if(theNode->type != 't')
    {
        //fprintf(stdout,"@traverse_adjust@(%i%c-%f/%f)\n",myID,theNode->type,theNode->tyme,theNode->tyme*new_old_ratio);
      right = theNode->next;
      while(!right->top)
	{
	  traverse_adjust(right->back, new_old_ratio);
	  right = right->next;
	}
      //if(right->top)
      //	    break;
      //	  if (theNode->type != 'm' && theNode->type != 'd' && right->back != NULL)
	  //traverse_adjust(theNode->next->back, new_old_ratio);
        //        if(theNode->type != 'm' || theNode->type != 'd')
        //if (theNode->type != 'm' && theNode->type != 'd' && theNode->next->next->back != NULL)
        //{
        //    traverse_adjust(theNode->next->next->back, new_old_ratio);
        //}
    }
#ifdef DEBUG
    //else
    //{
    //  fprintf(stdout,"(#traverse_adjust@%i%c-%f/%f)\n",myID,theNode->type,theNode->tyme,theNode->tyme*new_old_ratio);
    //}
#endif
    age = theNode->tyme * new_old_ratio;
    /* the children were rescaled first: keep the node strictly above them.
       Two times one ulp apart (the tie-break of time_above()) can round to
       the same value when both are multiplied by the ratio, and a tie
       between a node and its child breaks the lineage counts of the
       timelist ("extracting lineages from timelist failed") */
    if (theNode->type != 't')
      {
        right = theNode->next;
        while (!right->top)
          {
            if (right->back != NULL)
              age = time_above(age, right->back->tyme);
            right = right->next;
          }
      }
    adjust_time_all (theNode, age);
}


/* tip dates: t -> t0 + c (t - t0) for the nodes older than the oldest tip
   t0; the tips and everything younger than t0 stay where they are */
static void traverse_adjust_above(node *theNode, MYREAL c, MYREAL t0)
{
    MYREAL age;
    node *right;
    if (theNode == NULL || theNode->type == 't' || theNode->tyme <= t0)
        return;
    right = theNode->next;
    while (!right->top)
      {
        traverse_adjust_above(right->back, c, t0);
        right = right->next;
      }
    age = t0 + c * (theNode->tyme - t0);
    right = theNode->next;
    while (!right->top)
      {
        if (right->back != NULL)
          age = time_above(age, right->back->tyme);
        right = right->next;
      }
    adjust_time_all (theNode, age);
}

static void recalc_timelist_above (world_fmt * world, MYREAL new_old_ratio, MYREAL t0);

/* node times of the interior nodes, so that a rejected scaler move restores
   them exactly (scaling back by 1/c is exact only up to rounding) */
typedef struct
{
  node **p;
  MYREAL *t;
  long n, alloc;
} scaler_times;

static void scaler_save_times(node *theNode, scaler_times *S)
{
  node *right;
  if (theNode == NULL || theNode->type == 't')
    return;
  right = theNode->next;
  while (!right->top)
    {
      scaler_save_times(right->back, S);
      right = right->next;
    }
  if (S->n >= S->alloc)
    {
      S->alloc = 2 * S->alloc + 64;
      S->p = (node **) myrealloc(S->p, sizeof(node *) * (size_t) S->alloc);
      S->t = (MYREAL *) myrealloc(S->t, sizeof(MYREAL) * (size_t) S->alloc);
    }
  S->p[S->n] = theNode;
  S->t[S->n] = theNode->tyme;
  S->n++;
}

static void scaler_restore_times(world_fmt *world, const scaler_times *S)
{
  long i;
  for (i = 0; i < S->n; i++)
    adjust_time_all(S->p[i], S->t[i]);
  first_smooth(world, world->locus);
  set_v(world->root->next->back);
  first_smooth(world, world->locus);
  construct_tymelist(world, &world->treetimes[0]);
  world->likelihood[world->G] = treelikelihood(world);
}

//
// changes branchlength of all branches and the likelihood needs to be calculated completely
void
recalc_timelist (world_fmt * world, MYREAL new_ratio, MYREAL old_ratio)
{
    recalc_timelist_above (world, new_ratio / old_ratio, -1.0);
}

/* rescales the node times by new_old_ratio (above t0 when t0 > 0) and
   recomputes the tree likelihood */
static void
recalc_timelist_above (world_fmt * world, MYREAL new_old_ratio, MYREAL t0)
{
    first_smooth(world,world->locus);
    if (t0 > 0.0)
      traverse_adjust_above(world->root->next->back, new_old_ratio, t0);
    else
      traverse_adjust(world->root->next->back, new_old_ratio);
    set_v (world->root->next->back);
    first_smooth(world,world->locus);
    construct_tymelist (world, &world->treetimes[0]);
#ifdef RATE_DEBUG
    //if(world->cold)
    printf("%i> HEAT: %f, RATE: ratio=%f oldlike=%f ",myID, world->heat, new_old_ratio, world->likelihood[world->G]);
#endif
    world->likelihood[world->G] = treelikelihood(world);
#ifdef RATE_DEBUG
    //  if(world->cold)
    printf("newlike=%f\n",world->likelihood[world->G]);
#endif
}

void recalc_timelist_1 (world_fmt * world, MYREAL new_old_ratio)
{
    long k;
    MYREAL age;
    
    node *theNode;
    if(new_old_ratio < SMALLEPSILON)
    {
        new_old_ratio = SMALLEPSILON;
    }
    printf("\n\n+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++\n");
    for (k = 0; k < world->treetimes[0].T; k++)
    {
        world->treetimes[0].tl[k].age *= new_old_ratio;
        age = world->treetimes[0].tl[k].age;
        theNode = world->treetimes[0].tl[k].eventnode;
        adjust_time_all (theNode, age);
    }
    for (k = 0; k < world->treetimes[0].T; k++)
    {
        theNode = world->treetimes[0].tl[k].eventnode;
        if (theNode->top == 0 )
            error("Node is not top\n");
        if(theNode->type=='i')
            printf("**p(%li):%f l(%li):%f r(%li):%f |||| %li %li\n",theNode->id, theNode->tyme, theNode->next->back->id, theNode->next->back->tyme,  theNode->next->next->back->id, theNode->next->next->back->tyme, world->treetimes[0].tl[k].lineages[0],world->treetimes[0].tl[k].lineages[1]);
        if(theNode->type=='m')
            printf("**p(%li):%f l(%li):%f r: ---- |||| %li %li\n",theNode->id, theNode->tyme,  theNode->next->back->id, theNode->next->back->tyme, world->treetimes[0].tl[k].lineages[0],world->treetimes[0].tl[k].lineages[1]);
        if(theNode->type=='t')
            printf("**p(%li):%f l:---- r: ---- |||| %li %li\n",theNode->id, theNode->tyme, world->treetimes[0].tl[k].lineages[0],world->treetimes[0].tl[k].lineages[1]);
        if(theNode->type !='t' && (theNode->next->back->tyme > theNode->tyme))
        {
            warning("***********************Time mess: above=%f this=%f\n,",theNode->next->back->tyme , theNode->tyme);
        }
    }
    treelikelihood(world);
    //    first_smooth(world,world->locus);
    //construct_tymelist (world, &world->treetimes[0]);
}

//
// Joint tree+parameter rescaling move ("up-down" / scaler).
//
// Proposes c = exp(lambda*(u-0.5)), symmetric in log(c), and applies
//
//     every event time   t      ->  c * t
//     every Theta_i             ->  c * Theta_i
//     every M_ij                ->  M_ij / c
//
// p(G|Theta,M) is EXACTLY invariant under this map. Each of the (n-1)
// coalescent factors carries a 1/Theta and each of the k_m migration factors
// carries an M, so the density picks up c^-K for K scaled times, while the
// Jacobian of the whole transformation is c^(K+P-Q). The c^K parts cancel and
// what survives is
//
//     log(alpha) = (P-Q)*log(c) + [log prior' - log prior] + [log L' - log L]
//
// for P thetas scaled up and Q migration rates scaled down. In a symmetric
// two-population model P == Q and the Jacobian term vanishes outright, so the
// move is governed by the priors (and the data) alone.
//
// Why this move exists: tree_update() changes G at fixed (Theta,M) and
// bayes_update() changes (Theta,M) at fixed G, so the sampler is a Gibbs
// alternation. Given a fixed tree, p(Theta|G) has a relative width of about
// 1/sqrt(n-1), which pins Theta to ~15% moves at n=44 no matter how it is
// proposed -- a slice sampler included, since that draws exactly from that
// same conditional. Only a move that rescales G and the parameters TOGETHER
// can travel along the Theta*M = 4Nm ridge in one step.
//
// The invariance assumes the plain structured coalescent: any second time
// scale breaks it. All other models take the explicit p(G) path (see the
// guards), so the move runs in every model the density covers.
long scaler_update(world_fmt *world)
{
  const long numpop  = world->numpop;
  const long numpop2 = world->numpop2;
  const long np      = world->numparam;
  long i;
  long P = 0;   // number of Theta scaled up
  long Q = 0;   // number of M scaled down
  MYREAL c;
  MYREAL logc;
  MYREAL r;
  MYREAL *oldparam;
  MYREAL oldlike;
  MYREAL oldlogprior;
  MYREAL newlogprior;
  MYREAL newval;
  MYREAL oldval;
  MYREAL hastings;
  MYREAL t0;            // oldest tip age (tip dates), else -1
  boolean constrained;
  boolean explicit_pg;
  boolean success;
  static scaler_times saved = {NULL, NULL, 0, 0};

  // ---- guards ----
  // Mittag-Leffler and skyline=PARAM need the per-population density.
  // Every other model takes the explicit p(G) path below, which does not
  // rely on the invariance:
  //  - growth: each estimated growth rate g -> g/c (exp((g/c)(c t)) = exp(g t));
  //  - Mittag-Leffler: population p's clock sees Lambda_p * dt^alpha_p, so
  //    Theta_p -> c^alpha_p Theta_p and the immigration rates into p scale
  //    by c^-alpha_p;
  //  - skyline=PARAM: the segment boundaries are fixed, so events move
  //    across them; p(G) is evaluated, not assumed;
  //  - tip dates: only the node times older than the oldest tip t0 move,
  //    t -> t0 + c (t - t0), so the dated tips stay fixed;
  //  - divergence: the split-time mean and standard deviation scale by c;
  //  - constrained matrices: free entries scale, tied entries (symmetric,
  //    mean, letter groups) copy them, constants and zeros stay; only the
  //    free coordinates enter the Jacobian;
  //  - an estimated rate modifier is left unchanged.
  if ((world->has_mlalpha || world->timeelements > 2) && !mlh_supported(world))
    return 0;
  {
    long t;
    constrained = FALSE;
    for (i = 0; i < numpop2; i++)
      if (world->options->custm2[i] != '*')
        constrained = TRUE;
    t0 = -1.0;
    if (world->options->has_datefile)
      for (t = 0; t < world->sumtips; t++)
        if (world->nodep[t] != NULL && world->nodep[t]->type == 't' && world->nodep[t]->tyme > t0)
          t0 = world->nodep[t]->tyme;
    explicit_pg = world->has_mlalpha || world->timeelements > 2 || world->has_growth
      || t0 > 0.0 || world->species_model_size > 0 || world->bayes->mu || constrained;
  }

  world->scaler_trials += 1;

  // symmetric in log(c): log(c) ~ U(-lambda/2, lambda/2), lambda = 2 ln(b)
  r = UNIF_RANDUM();
  logc = 2.0 * LOG(1.0 + world->options->scaler_delta) * (r - 0.5);
  c = EXP(logc);

  oldparam = (MYREAL *) mycalloc(np, sizeof(MYREAL));
  memcpy(oldparam, world->param0, sizeof(MYREAL) * (size_t) np);
  MYREAL *oldgrowth = NULL;
  if (world->has_growth)
    {
      oldgrowth = (MYREAL *) mycalloc(world->grownum + 1, sizeof(MYREAL));
      memcpy(oldgrowth, world->growth, sizeof(MYREAL) * (size_t) world->grownum);
    }
  oldlike     = world->likelihood[world->G];
  oldlogprior = calculate_prior(world);

  if (explicit_pg)
    {
      long nev = mlh_count_events_above(world, t0);
      MYREAL oldpg = probg_treetimes(world);
      saved.n = 0;
      scaler_save_times(world->root->next->back, &saved);
      MYREAL logj = 0.0;
      long to, from;
      // free Theta and M; with use-M=NO param0 holds xNm = Theta*M, which
      // the move leaves unchanged
      for (i = 0; i < numpop2; i++)
        {
          MYREAL a;
          if (world->bayes->map[i][1] != i)
            continue;
          if (i < numpop)
            a = mlh_alpha(world, i);
          else
            {
              if (!migration_is_M(world, i))
                continue;   /* xNm = Theta*M (use-M=NO, S/M entries) stays */
              m2mm(i, numpop, &from, &to);
              a = -mlh_alpha(world, to);
            }
          world->param0[i] *= EXP(a * logc);
          logj += a * logc;
        }
      // tied entries copy their free entry
      for (i = 0; i < numpop2; i++)
        {
          const long j = world->bayes->map[i][1];
          if (j >= 0 && j != i && j < numpop2)
            world->param0[i] = world->param0[j];
        }
      // divergence: mean and standard deviation of every split time; the
      // splits of a 't' group share theirs
      for (i = 0; i < world->species_model_size; i++)
        {
          species_fmt *sp = &world->species_model[i];
          const long idx[2] = {sp->paramindex_mu, sp->paramindex_sigma};
          boolean tied = FALSE;
          long t, k;
          for (t = 0; t < i; t++)
            if (sp->type == 't' && world->species_model[t].type == 't'
                && world->species_model[t].from == sp->from)
              tied = TRUE;
          for (k = 0; k < 2; k++)
            {
              if (world->bayes->map[idx[k]][1] == INVALID)
                continue;
              world->param0[idx[k]] *= c;
              if (!tied)
                logj += logc;
            }
          sp->mu = world->param0[sp->paramindex_mu];
          sp->sigma = world->param0[sp->paramindex_sigma];
        }
      // growth groups with an estimated rate: g -> g/c
      if (world->has_growth)
        {
          const long npx = world->numparamcumvec[SPLITSTDPRIOR];
          const long npg = world->numparamcumvec[GROWTHPRIOR];
          boolean *done = (boolean *) mycalloc(world->grownum + 1, sizeof(boolean));
          long p0, pp, pop;
          for (p0 = npx; p0 < npg; p0++)
            {
              long gw;
              if (shortcut(p0, world, &pp) || pp < npx || pp >= npg)
                continue;
              gw = world->options->growpops[pp - npx] - 1;
              if (gw < 0 || gw >= world->grownum || done[gw]
                  || world->bayes->maxparam[pp] <= world->bayes->minparam[pp])
                continue;
              done[gw] = TRUE;
              world->growth[gw] /= c;
              logj -= logc;
            }
          for (pop = 0; pop < numpop; pop++)
            if (world->options->growpops[pop] != 0)
              world->param0[npx + pop] = world->growth[world->options->growpops[pop] - 1];
          myfree(done);
        }
      precalc_world(world);
      recalc_timelist_above(world, c, t0);
      newlogprior = calculate_prior(world);
      if (nev != mlh_count_events_above(world, t0))
        success = FALSE;   /* an event left (t0, inf) in rounding: density 0 */
      else if (newlogprior <= (double) -HUGE / 2.0)
        success = FALSE;   /* a parameter left its prior support; checked on
                              its own, because an old p(G) at its floor
                              (-HUGE) would cancel the prior's -HUGE in the
                              ratio below */
      else
      {
        MYREAL dlogpg = probg_treetimes(world) - oldpg;
#ifdef MIGRATE_MLH_VERIFY
        static MYREAL worst = 0.0;
        if (fabs(dlogpg + nev * logc) > worst)
          {
            worst = fabs(dlogpg + nev * logc);
            fprintf(stderr, "MLHVERIFY scaler |dlogp(G) + n log c| = %g (n %li, log c %g)\n",
                    worst, nev, logc);
          }
#endif
        if (world->options->prioralone)
          {
            newval = 0.0;
            oldval = 0.0;
          }
        else
          {
            newval = world->likelihood[world->G];
            oldval = oldlike;
          }
        hastings = logj + nev * logc + dlogpg + (newlogprior - oldlogprior);
        success = bayes_accept(newval, oldval, world->heat, hastings);
      }
    }
  else
    {
  // ---- scale the parameters ----
  for (i = 0; i < numpop; i++)
    {
      world->param0[i] *= c;
      P++;
    }
  // an xNm parameter (use-M=NO, S/M entries) = Theta*M is left unchanged
  for (i = numpop; i < numpop2; i++)
    if (migration_is_M(world, i))
      {
        world->param0[i] /= c;
        Q++;
      }
  precalc_world(world);   // rebuild the rate tables derived from param0

  // ---- scale every event time by c; this also recomputes the tree likelihood ----
  recalc_timelist(world, c, 1.0);

  newlogprior = calculate_prior(world);

  // p(G|Theta,M) cancels analytically (see above), so it is not evaluated here.
  // Under NODATA the data term is dropped, exactly as in acceptlike().
  if (world->options->prioralone)
    {
      newval = 0.0;
      oldval = 0.0;
    }
  else
    {
      newval = world->likelihood[world->G];
      oldval = oldlike;
    }
  hastings = ((MYREAL) (P - Q)) * logc + (newlogprior - oldlogprior);

  success = bayes_accept(newval, oldval, world->heat, hastings);
    }

  if (success)
    {
      world->scaler_accept += 1;
      world->logprior      = newlogprior;
      world->bayes->oldval = probg_treetimes(world);
      world->param_like    = world->bayes->oldval;
      myfree(oldparam);
      myfree(oldgrowth);
      return 1;
    }
  // ---- reject: undo the time scaling and restore the parameters ----
  memcpy(world->param0, oldparam, sizeof(MYREAL) * (size_t) np);
  if (oldgrowth != NULL)
    memcpy(world->growth, oldgrowth, sizeof(MYREAL) * (size_t) world->grownum);
  myfree(oldgrowth);
  for (i = 0; i < world->species_model_size; i++)
    {
      species_fmt *sp = &world->species_model[i];
      sp->mu = world->param0[sp->paramindex_mu];
      sp->sigma = world->param0[sp->paramindex_sigma];
    }
  precalc_world(world);
  if (explicit_pg)
    scaler_restore_times(world, &saved);     // the exact previous times
  else
    recalc_timelist_above(world, 1.0 / c, t0); // scale times back by 1/c
  world->likelihood[world->G] = oldlike;     // restore the exact previous value
  world->logprior             = oldlogprior;
  world->bayes->oldval        = probg_treetimes(world);
  world->param_like           = world->bayes->oldval;
  myfree(oldparam);
  return 0;
}

// windowed_joint_update() (joint local-M + windowed migration-history move)
// lives in windowupdate.c/.h, not here -- see that file for the design
// rationale. It is substantial new numerical code (a CTMC bridge sampler, a
// mean-field forward pass, windowed FFBS) with no existing counterpart
// elsewhere in migrate, not an extension of anything in this file.

//
// Update for parameters using Bayesian inference
long
bayes_update (world_fmt * world)
{
    const boolean     mu = world->bayes->mu;
    const long        numpop = world->numpop;
    const long        numpop2 = world->numpop2;
    //const long        numpop2rate = world->numpop2 + mu;
    const long        npx2 = world->numparam;
    const long        npx = world->numparamcumvec[SPLITSTDPRIOR];
    const long        npg = world->numparamcumvec[GROWTHPRIOR];
    const MYREAL      murate = world->options->mu_rates[world->locus];
    const boolean     writelog = (myID==MASTER &&
                                  world->options->progress &&
                                  world->cold);
    const long tt = world->options->lsteps * world->increment;
    const long ten = ((tt > 100000) ? (tt/10) : (tt/3));
    boolean           success=FALSE;
    long              ba=0;
    long              which;
    long              w; // w is a function of bayes->map[which]
    long              type;
    MYREAL            *oldparam=NULL;
    MYREAL            newval = (double) -HUGE;
    bayes_fmt         *bayes = world->bayes;
    MYREAL            paramval;
#ifdef DEBUG
    //double oldval = bayes->oldval;
#endif
    
    // progress reporter nested here so that we do need to ask whether we run in Bayes mode or not
    if(!world->in_burnin && writelog)
    {
        world->treesdone += 1;
        if(writelog && (world->treesdone % ten == 0))
        {
            bayes_progress(world, ten);
        }
    }
    // select parameter
    which /*= world->bayes->paramnum*/ = RANDINT(0L,npx2-1);
    //printf("select which: %li ",which);
    //    while(bayes->map[which][1] == INVALID)
    if (shortcut(which,world,&w))
      {
        // every parameter constant (e.g. custom-migration={ccc ccc ccc}): nothing to
        // update; without this check the loop below never ends
        long k, wk;
        for (k = 0; k < npx2; k++)
          if (!shortcut(k,world,&wk))
            break;
        if (k == npx2)
          return 0;
      }
    while(shortcut(which,world,&w))
      {
        which = RANDINT(0L,npx2-1);
        //    printf("%li ",which);
      }
    //  printf("\nselect which (chosen): %li\n",which);
    // savecopy the old parameters
    // we use a memcopy because the custom migration matrix can be filled with m and M and s and S
    // this will change multiple parameters at the same time
    doublevec1d(&oldparam,npx2);
    memcpy(oldparam, world->param0,sizeof(MYREAL) * (size_t) npx2);
    if(mu)
        oldparam[numpop2] = murate;
    //if(which<npx)
    //  w = world->bayes->map[which][1];
    //else
    //  w = which;   ## the while loop above should do the trick
#ifdef DEBUG
    //  printf("%i> which which: %li --> %li\n",myID,which,w);
#endif
    paramval = world->param0[w];
    if(which <numpop)
        type = THETAPRIOR;
    else  if (which < numpop2)
            type = MIGPRIOR;
    else if (mu && which==numpop2)
            {
                type = RATEPRIOR;
                paramval = world->options->mu_rates[world->locus];
            }
    else if (which<npx)
      type = is_divergence_sigma(world, which) ? SPECIESSTDPRIOR : SPECIESTIMEPRIOR;
    else if (which<npg)
      type = GROWTHPRIOR;
    else //if (which<npx2)
      type = MLFPRIOR;
    
    /* the rate modifier rescales the genealogy, which the slice sampler's
       target (log p(G|x) + log prior) does not account for; it always uses
       the Metropolis-Hastings step with the full ratio */
    /* the slice sampler sets only param0: growth, Mittag-Leffler alpha and
       divergence values live elsewhere, and the rate modifier rescales the
       genealogy; those always use the Metropolis-Hastings step */
    const boolean slice_ok = (type == THETAPRIOR || type == MIGPRIOR);
    if(world->options->slice_sampling[type] && !slice_ok)
      {
        static boolean warned = FALSE;
        if (!warned && world->cold)
          {
            warning("SLICE sampling is used only for Theta and M; other parameters use Metropolis-Hastings\n");
            warned = TRUE;
          }
      }
    if(world->options->slice_sampling[type] && slice_ok)
    {
      //warning("SLICE sampler does not work with MLF and GROWTH\n");
        /* the slice sampler needs the prior density itself; the ratio
           functions of the independence-draw priors are 0 */
        newval = expslice(&paramval, which, world, log_prior_1[w]);
        success = TRUE;
    }
    else
    {
        newval = uniform_proposal(w, world, oldparam, &success);
    }
    world->logprior = calculate_prior(world);
    //if(which==0)
    //printf("%i> which=%li (%li) param=%f oldparam=%f\n", myID, which, w, world->param0[w],oldparam[w])
    /* the stepping-stone terms are collected per sample in calculate_BF()
       (marginallike.c) */
    //printf("[%li] @Steppingstone[%li]: %f %f\n",world->heatid,ii,world->steppingstones[ii], world->steppingstone_scalars[ii]);
    if(success)
      {
        bayes->oldval = newval;
        world->param_like = newval;
        ba = 1;
        bayes->accept[which] += ba;
	//if(which>=npx && world->cold)
	//  printf("%li/%li/%li ",which,bayes->accept[which],bayes->trials[which]);fflush(stdout);
	if(world->in_burnin && world->cold && !world->options->prioralone)
	  autotune_proposal(world,which,w);
      }
    else
      {
	if(world->in_burnin && world->cold && !world->options->prioralone)
	  autotune_proposal(world,which,w);
	memcpy(world->param0, oldparam, sizeof(MYREAL) * (size_t) npx2);
	if(type==RATEPRIOR)
	  {
            recalc_timelist(world, oldparam[which], world->options->mu_rates[world->locus]);
            //reprecalc_world(world, which);
	  }
        else
	  {
            reprecalc_world(world, which);
	  }
        if(mu && which==numpop2)
	  {
            world->options->mu_rates[world->locus] = oldparam[numpop2];
            world->options->lmu_rates[world->locus] = log(oldparam[numpop2]);
	  }
        bayes->oldval = newval; // uniform_proposal delivers either old or new value see success
        ba = 0;
	//if(which>=npx && world->cold)
	//  printf("%li/%li/%li ",which, bayes->accept[which],bayes->trials[which]);fflush(stdout);
      }
    bayes->trials[which] += 1;
#ifdef DEBUG
    // print a lot, left in here for other times
    //if (world->cold && which==3)//check migration
    //    printf("%i> which=%li param=%f oldval=%f logP=%f success=%c\n", myID, w, world->param0[w], oldval, bayes->oldval, success ? 'T' : 'F');
#endif
    myfree(oldparam);
    return ba;
}



//
// fill bayes record in array for histograms and bayesfile
// set parameter meaning according to option settings
/* The recorded samples (bayes->params) keep only the parameters that
   bayes->map marks valid (the free and tied matrix entries, rate, growth,
   ...): a full row has numparam = numpop^2 + ... entries, 2500 for 50
   populations of which a stepping-stone model estimates 150. The columns
   are fixed for a run. MPI already sends only these values. */
void bayes_store_setup(world_fmt *world)
{
  bayes_fmt *bayes = world->bayes;
  const long n = world->numparam;
  long i;
  if (bayes->scol != NULL && bayes->nstore > 0)
    return;
  bayes->scol = (long *) myrealloc(bayes->scol, sizeof(long) * (size_t) (n > 0 ? n : 1));
  bayes->sparam = (long *) myrealloc(bayes->sparam, sizeof(long) * (size_t) (n > 0 ? n : 1));
  bayes->nstore = 0;
  for (i = 0; i < n; i++)
    {
      if (bayes->map[i][1] != INVALID)
        {
          bayes->scol[i] = bayes->nstore;
          bayes->sparam[bayes->nstore++] = i;
        }
      else
        bayes->scol[i] = -1;
    }
}

/* length of a recorded row */
long bayes_rowlen(world_fmt *world)
{
  bayes_store_setup(world);
  return 2 + world->bayes->nstore;
}

void bayes_save_parameter(world_fmt *world, long pnum, long step)
{
  skyline_param_sample(world);
  //needs addition of world->mlalpha
    long i;//,i0;
    //long frompop      = 0;
    //long topop        = 0;
    //ADAPT to mlalpha!!
    long ns           = world->numparamcumvec[SPLITSTDPRIOR];
    long ng           = world->numparamcumvec[GROWTHPRIOR];
    long n            = world->numparam;
    long nn           = 2 + n;
    long numpop       = world->numpop;
    long numpop2      = world->numpop2;
    static MYREAL *full = NULL;   /* the full row: printed to the bayes-allfile */
    static long fullalloc = 0;
    if (fullalloc < nn)
      {
        full = (MYREAL *) myrealloc(full, sizeof(MYREAL) * (size_t) nn);
        fullalloc = nn;
      }
    const long rowlen = bayes_rowlen(world);
    long k;
    boolean mu        = world->bayes->mu;
    //  MYREAL murate     = world->options->meanmu[world->locus] * world->options->mu_rates[world->locus];
    MYREAL murate     = world->options->mu_rates[world->locus];
    MYREAL * param0   = world->param0;
    worldoption_fmt *wopt = world->options;
    bayes_fmt * bayes = world->bayes;
    //MYREAL nm;
    full[0] = bayes->oldval;
    full[1] = world->likelihood[world->G];

    //assums that all parameter vallues are consistentin the param0 vector
    //growth and mlalpha may be problematic with this
    /* Theta is recorded on the reference-locus scale (param0) for every
       locus, whatever its inheritance scalar, so that loci combine */
    memcpy(full+2, param0,sizeof(MYREAL) * (size_t) n);
    if(mu)
    {
        // we only write one rate per record because the locus is known
        (full+2)[numpop2] = murate;
    }
    if(world->has_growth)
      {
	// check whether this is needed
	memcpy(full+2+ns, world->growth, sizeof(double)* (size_t) world->grownum);
      }
    if(world->has_mlalpha && world->tri_mlalpha != FIXED)
      {
	// check whether this is needed
	memcpy(full+2+ng, world->mlalpha, sizeof(double)* (size_t) world->mlalphanum);
      }
    /* the recorded row: the two log values and the stored columns */
    {
      MYREAL *row = bayes->params + rowlen * pnum;
      row[0] = full[0];
      row[1] = full[1];
      for (k = 0; k < bayes->nstore; k++)
        row[2 + k] = full[2 + bayes->sparam[k]];
    }
    if(wopt->has_bayesmdimfile)
    {
      print_bayes_tofile(world->bayesmdimfile, full, bayes, world, numpop2, bayes->mdiminterval, world->locus, world->replicate, step);
    }
}

//
// print all parameters continously to a file. This may produce HUGE files
// and overrun your disk quota
#ifdef ZNZ
void	  print_bayes_tofile(znzFile mdimfile, MYREAL *params, bayes_fmt *bayes, world_fmt *world, long numpop2, long mdiminterval, long locus, long replicate, long step)
#else
void	  print_bayes_tofile(FILE *mdimfile, MYREAL *params, bayes_fmt *bayes, world_fmt *world, long numpop2, long mdiminterval, long locus, long replicate, long step)
#endif
{
#ifdef MPI
  (void) mdimfile;
#endif
  (void) numpop2;
    //  long i;
    long j, j0;

    //long grownum      = world->options->growpops_numalloc;
    long interval = mdiminterval > 0 ? mdiminterval : 1;
    boolean *visited;
    long nn = world->numparam;//world->numpop2 + (world->bayes->mu) + world->species_model_size * 2 + world->grownum;
    // the recorder is dealing with the addition of species parameters and growth and mlalpha
    //#ifdef MPI
#if defined(MPI) && !defined(PARALIO)
    long addition = world->species_model_size*2 + world->grownum + world->mlalphanum;
    float *temp;
    long z=0;
#else
#ifdef PARALIO
    MPI_Status status;
#endif
    int fmt = 5;
    long digits;
    long c=0;
    char *temp;
    double value = 0.0;
#endif
    bayes->mdimfilecount[locus] += 1;
    if (bayes->mdimfilecount[locus] % interval == 0)
    {
        visited = (boolean*) mycalloc(nn+2,sizeof(boolean));
        //#ifdef MPI
#if defined(MPI) && !defined(PARALIO)
        temp = (float*) mycalloc((size_t)(nn+9+3*world->options->heated_chains+2+ world->timeelements + world->timeelements * world->numparam), sizeof(float));
	temp[0] = (float) step;
        temp[1] = (float) locus;
        temp[2] = (float) replicate;
        temp[3] = (float) params[0];
        temp[4] = (float) params[1];
        temp[5] = (float) (params[0] - params[1]);
        temp[6] = (float) world->logprior;
        temp[7] = (float) (world->treetimes->T-1.0);
        temp[8] = (float) world->treelen;
        z=9;
#else
        {
          /* every field is one %f (at most ~320 characters for any
             double); the buffer must hold the widest possible record, not
             twice the first one: a huge tree length or prior later
             overflowed it */
          long nfields = 12 + nn + 3 * world->options->heated_chains
            + (world->options->skyline_param
               ? world->timeelements * (1 + world->numpop2) : 0);
          long need = nfields * 330 + LINESIZE;
          temp = (char*) mycalloc((size_t) MAX(bayes->linesize, need), sizeof(char));
        }
        c = mysnprintf(temp, LINESIZE, "%li\t%li\t%li\t%f\t%f\t%f\t%f\t%li\t%f",
		       step, locus+1, replicate+1, params[0], params[1],
		       params[0] - params[1],
		       world->logprior, world->treetimes->T-1, world->treelen);
#endif
        for (j0=0; j0 < nn; j0++)// the first value is the posterior Log(P(D|G)P(G|p)
            // second is log(P(D|G)
        {
	  if(shortcut(j0, world, &j))
	    continue;
	  else
            {
                j = j + 2;
                if(visited[j]==TRUE)
                    continue;
                else
                    visited[j]=TRUE;
            }
            //#ifdef MPI
#if defined(MPI) && !defined(PARALIO)
            temp[z] = (float) params[j];
            z++;
            //  fprintf (stdout, "%f (%li) ",temp[j+6],z);
#else
            if(fabs(params[j]) < SMALLEPSILON)
            {
	      c += mysnprintf(temp+c,LINESIZE,"\t0");
            }
            else
            {
	      if (params[j] >= 0.0)
		{
		  value = params[j];
		}
	      else
		{
		  value = -params[j];
		}
	      digits = (long) (floor(log10(value)));
	      switch(digits)
                {
		case -8:
		case -6:
		case -5:
		  fmt = 10;
		  break;
		case -4:
		case -3:
		  fmt = 8;
		  break;
		case -2:
		case -1:
		  fmt= 5;
		  break;
		case 0:
		case 1:
		  fmt = 4;
		  break;
		case 2:
		  fmt = 2;
		  break;
		case 3:
		  fmt = 1;
		  break;
		case 4:
		case 5:
		case 6:
		case 7:
		case 8:
		  fmt = 0;
		  break;
		default:
		  if(digits<-8)
		    fmt=20;
		  else
		    fmt = 5;
		  break;
                }
	      c += mysnprintf(temp+c,LINESIZE, "\t%.*f",fmt, params[j]);
            }
#endif
        }
#if defined(MPI) && !defined(PARALIO)
	//print_growth_record(temp, &z, world);
	print_marginal_like(temp, &z, world);
	if (world->options->skyline_param)
	  skyline_param_record(temp, &z, world);
#else
        //print_growth_record(temp, &c, world);
	print_marginal_like(temp, &c, world);
	if (world->options->skyline_param)
	  skyline_param_record(temp, &c, world);
#endif
#if defined(MPI) && !defined(PARALIO)
        //#ifdef MPI
        mpi_mdim_send(temp,z);
#else
        c += mysnprintf(temp+c,LINESIZE, "\n");
        if(!bayes->has_linesize)
        {
            bayes->linesize = TWO * c;
            bayes->has_linesize = TRUE;
#ifdef ZNZ
	    long bytes = bayes->linesize > ONEMEGABYTE ? bayes->linesize : ONEMEGABYTE;
            znzbuffer(mdimfile,(size_t) bytes);
#endif
        }
#ifdef PARALIO
        //wrapper function,
        //      fprintf(stdout,"%i>%li %li\n@@%s@@\n\n",myID,c, strlen(temp),temp);
        if(c!=strlen(temp))
        {
            printf("%i> %li %li\n%s\n",myID,c,strlen(temp),temp);
            error("failed in bayes.c:2017");
        }
        mpi_mdim_send(&world->mpi_bayesmdimfile,temp,c);
#else
#ifdef ZNZ
        //znzprintf(mdimfile,"%s", temp);
        znzwrite(temp, (size_t) c, (size_t) sizeof(char), mdimfile);
#else
        /* this should do the trick, windows was printing an empty line*/
        FPRINTF(mdimfile,"%s", temp);
#endif /*znz*/
#endif /*paralio*/
#endif /*defined(mpi) and !defined(paralio)*/
        myfree(temp);
        myfree(visited);
    }
}



//
// Save the Bayesian results for printout into bayesfile
void bayes_save(world_fmt *world, long step)
{
  long np           = bayes_rowlen(world);   /* 2 + the stored columns */
  long pnum         = world->bayes->numparams;
  long allocparams  = world->bayes->allocparams;
    
  if(world->options->has_bayesmdimfile)
    {
      bayes_save_parameter(world, 0L, step);
    }
  else
    {
      bayes_save_parameter(world, pnum, step);
      pnum++;
      if(pnum >= allocparams)
        {
	  allocparams += 1000;
	  world->bayes->params = (MYREAL *) myrealloc(world->bayes->params,sizeof(MYREAL)* (size_t) allocparams* (size_t) np);
        }
      world->bayes->numparams = pnum;
      world->bayes->allocparams = allocparams;
    }
}

 
void  set_map_groups(long numpop, long t, long size, longpair *map, long lastold)
{
  (void) size;
  long i;
  long j;
  long first = 0;

  for (j= -2; j >= lastold; j--)
    {
      for (i=0; i < numpop; i++)
	{      
	  if(map[i][1] == j)
	    {
	      first = map[i][0];
	      break;
	    }
	}
      for (i=0; i < numpop; i++)
	{      
	  if(map[i][1] == j)
	    {
	      map[i][1] = first;
	    }
	}
      for (i=numpop; i < t; i++)
	{      
	  if(map[i][1] == j)
	    {
	      first = map[i][0];
	      break;
	    }
	}
      for (i=numpop; i < t; i++)
	{      
	  if(map[i][1] == j)
	    {
	      map[i][1] = first;
	    }
	}
    }
  // do not adjust splits -- they do not work with the flexible
  // grouping used for migration parameters
  //for (i=t; i < size; i++)
  //  {
  //    map[i][0] = i;
  //    map[i][1] = i;
  //  }
}



long setup_bayes_map(longpair *map, world_fmt *world, long size)
{
  long specdistrib = world->species_model_dist;
  char *custm2 = world->options->custm2;
  const long numpop = world->numpop;
  const long numpop2 = world->numpop2;
  long invalid_count = 0;
  long j1, j2;
  long n = (long) strlen(custm2);
  long s = MIN(n,numpop2);
  long t = MIN(s,size);
  long i;
  long frompop;
  long topop;
  //long first = 0;
  boolean mu = world->bayes->mu;
  long species_start = mu + numpop2;
  long old = -2;
#ifdef DEBUG
    fprintf(stdout,"%i> @@@@@@@ heatid=%li custm=%s custm2=%s  (species: %li)\n",
	    myID, world->heatid, world->options->custm, world->options->custm2, specdistrib);
    
#endif
    for (i=0; i < t; i++)
    {
        map[i][0] = i;
        switch(custm2[i])
        {
	case 'D':
	case 'T':
	  //WARNING WARNING
	  //warning("This fractional coalescent version does not support DIVERGENCE ESTIMATION yet\n");
	  map[i][1] = i;
	  map[species_start][0]=species_start;
	  map[species_start][1]=species_start;
	  species_start++;
	  if(specdistrib == EXP_DIST)
	    {	      
	      map[species_start][0]= species_start;
	      map[species_start][1]= INVALID;
	    }
	  else
	    {
	      map[species_start][0]=species_start;
	      map[species_start][1]=species_start;
	    }
	  species_start++;
	  //custm2[i]='*';
	  break;
	case 't':
	case 'd':
	  //usererror("This fractional coalescent version does not support DIVERGENCE ESTIMATION yet");
	  map[i][1] = INVALID;
	  map[species_start][0]=species_start;
	  map[species_start][1]=species_start;
	  species_start++;
	  if(specdistrib == EXP_DIST)
	    {	      
	      map[species_start][0]=species_start;
	      map[species_start][1]= INVALID;
	    }
	  else
	    {
	      map[species_start][0]=species_start;
	      map[species_start][1]=species_start;
	    }
	  species_start++;
	  //custm2[i]='0';
	  break;
	case '*':
	  map[i][1] = i;
	  break;
	case '0':
	case 'c':
	  map[i][1] = INVALID;
	  invalid_count++;
	  break;
	case 's':
	case 'S':
	  m2mm(i,numpop,&frompop,&topop);
	  if(frompop != topop)
	    {
	      j1 = numpop + topop * (numpop-1) + ((frompop < topop) ? frompop : frompop-1);
	      j2 = numpop + frompop * (numpop-1) + ((topop < frompop) ? topop : topop-1);
	      //printf("j1=%li, j2=%li\n",j1,j2);
	      map[i][1] = j1 < j2 ? j1 : j2;
	    }
	  else
	    map[i][1] = -2; //solves miscoding of sizes with "symmetric" to "mean"
	  break;
	case 'm':
	case 'M':
	  map[i][1] = -2;
	  break;
	default:
	  if (i<numpop)
	    {
	      map[i][1] = ((int) 'a') - ((int) custm2[i]) - 3;
	      if (old > map[i][1])
		old = map[i][1];
	    }
	  else if (i<numpop*numpop)
	    {
	      map[i][1] = ((int) 'a') - ((int) custm2[i]) - 3;
	      if (old > map[i][1])
		old = map[i][1];
	    }
	  break;
        }
    }
    if (size>t) // includes growth and mlalpha cases
      {
	// growth
	long npx2 = world->numparamcumvec[SPLITSTDPRIOR];
	  // numpop2 + mu + 2 * world->species_model_size;
	for (i=npx2;i<npx2+world->options->growpops_numalloc;i++)
	  {
	    map[i][0] = i;
	    if (world->options->growpops[i-npx2] == 0)
	      {
		map[i][1] = INVALID;
		invalid_count++;
	      }
	    else
	      map[i][1] = i;
	  }
	// mlalpha
	long npx3 = world->numparamcumvec[GROWTHPRIOR];
	  // numpop2 + mu + 2 * world->species_model_size;
	for (i=npx3;i<world->options->mlalphapops_numalloc+npx3;i++)
	  {	    
	    map[i][0] = i;
	    if (world->tri_mlalpha == FIXED || world->options->mlalphapops[i-npx3] == 0)
	      map[i][1] = INVALID;
	    else
	      map[i][1] = i;
	  }
      }
  set_map_groups(numpop, t, size, map, old);
  /* the estimated rate modifier (index numpop2, before the split
     parameters) was never mapped: mycalloc's {0,0} aliased it onto
     Theta_1, so shortcut() skipped it and mutation=ESTIMATE never moved */
  if (world->bayes->mu && numpop2 < size)
    {
      map[numpop2][0] = numpop2;
      map[numpop2][1] = numpop2;
    }
#ifdef DEBUG
  fprintf(stdout,"%i> bayes map\n",myID);
  for (i=0;i<size;i++)
    {
      fprintf(stdout,"%i> %li map[0]=%li map[1]=%li ",myID,i, map[i][0],map[i][1]);
      if (i<t)
	{
	  fprintf(stdout,"%c\n",custm2[i]);
	}
      else
	  fprintf(stdout,"\n");
    }
#endif
    return invalid_count;
}

//
// Initialize the Bayesian framwork
void bayes_init(bayes_fmt *bayes, world_fmt *world, option_fmt *options)
{
  long sizeg = world->numparam;
  long size =  world->numparamcumvec[SPLITSTDPRIOR];
    long invalids;
    bayes->numpop2 = world->numpop2;
    bayes->mu = options->bayesmurates;
    bayes->linesize = MAXBUFSIZE;
    bayes->has_linesize=FALSE;
    bayes->progresslinesize = sizeg * HUNDRED + 5 * HUNDRED;
    bayes->map = (longpair *) mycalloc(sizeg, sizeof(longpair));
    bayes->mapsize = sizeg;
    //printf("BAYES map size=%li\n",size);
    
    /* bayes-hyperpriors redrew the prior mean and shape without a
       Metropolis-Hastings step, so the chain did not sample a hierarchical
       posterior; switched off until a proper version exists (2026-10-06) */
    if (options->hyperprior)
      {
        static boolean warned = FALSE;
        if (!warned)
          {
            warning("bayes-hyperpriors is switched off: the hyperparameters were redrawn without a Metropolis-Hastings step; the plain priors are used\n");
            warned = TRUE;
          }
      }
    bayes->hyperprior = FALSE;
    if (bayes->hyperprior)
    {
        bayes->hyperinterval=options->hyperinterval;
	bayes->hyperfactormean = options->hyperfactormean;
	bayes->hyperfactoralpha = options->hyperfactoralpha;
        init_hyperpriorrecord(&bayes->hyperp,size);
    }
    invalids = setup_bayes_map(bayes->map, world, sizeg);
    if(invalids == size)
    {
        // reset the choices for the updating to exlcude parameter changes
        //
        options->updateratio = 1.0;
        //world->options->updateratio = 1.0;
        set_updating_choices(world->options->choices, options, NOPARAMETER, world->numpop);
    }
    bayes->oldval = -MYREAL_MAX;
    bayes->allocparams = 1;
    bayes->numparams = 0;
    bayes->paramnum = 0;
    // datastore for several variables
    bayes->datastore = (MYREAL *) mycalloc((8 * sizeg + 2),sizeof(MYREAL));
    // pointers into datastore
    bayes->priormean = bayes->datastore;
    bayes->delta = bayes->priormean + sizeg;
    bayes->minparam = bayes->delta + sizeg;
    bayes->maxparam = bayes->minparam + sizeg;
    bayes->meanparam = bayes->maxparam + sizeg;
    bayes->deltahist = bayes->meanparam + sizeg;
    bayes->logbin = bayes->deltahist + sizeg;
    bayes->alphaparam = (MYREAL *) mycalloc((3*sizeg),sizeof(MYREAL));
    bayes->alphaorigparam = bayes->alphaparam + sizeg;
    bayes->betaparam =  bayes->alphaorigparam + sizeg;
    //old  bayes->deltahist = (MYREAL *) mycalloc(npp, sizeof(MYREAL));
    bayes->datastore2 = (long *) mycalloc((2 * (sizeg + 2)),sizeof(long));
    bayes->accept = bayes->datastore2;
    bayes->trials = bayes->accept + sizeg + 2;
    
    // records for all bayes derived values
    bayes->params = (MYREAL *) mycalloc((bayes->allocparams * (sizeg+2)),sizeof(MYREAL));
    //  bayes->params[0] = (MYREAL *) mycalloc(size+1,sizeof(MYREAL));
    
    // set counter for mdim file (typically called bayesallfile)
    if(world->cold && options->has_bayesmdimfile)
    {
        bayes->mdimfilecount = (long *) mycalloc(world->loci,sizeof(long));
    }
}


// initialize the Bayes histogram structure, adds an additional element for the
// summary over loci.
void bayes_init_histogram(world_fmt * world, option_fmt * options)
{
    long sumloc = world->loci > 1 ? 1 : 0;
    bayes_fmt *bayes = world->bayes;
    long loc;
    //long i;
    long np = world->numparamcumvec[RATEPRIOR];
    long npp = world->numparam; 
    //long npp = np + (bayes->mu) + 2 * world->species_model_size;
    //long nppt = np + (bayes->mu)  + 2 * world->species_model_size;
    long pa;
    long pa0;
    long bins;
    //long pa2;
    bayeshistogram_fmt *hist;
    bayes->scaling_factors = (MYREAL *) mycalloc(npp,sizeof(MYREAL));
    bayes->histtotal = (MYREAL *) mycalloc((world->loci * npp), sizeof(MYREAL));
    bayes->prettyhist = options->bayespretty;
    bayes->mdiminterval = options->bayesmdiminterval;
    /* loci + 1: the product of the per-locus marginals ("All") when the
       joint combination fills histogram[loci] ("Joint"); loci + 2: the
       joint values as printed in the Joint row (histogram[loci] takes the
       "All" values back for parameters flagged Joint*) */
    bayes->histogram = (bayeshistogram_fmt *) mycalloc(world->loci + 3,sizeof(bayeshistogram_fmt));
    
    for(loc=0; loc < world->loci + 3 * sumloc; loc++)
    {
        hist = &(bayes->histogram[loc]);
        hist->bins = (long *) mycalloc(npp, sizeof(long));
        hist->binsum = 0; //DEBUG
        hist->results = NULL; //calloc(hist->binsum, sizeof(MYREAL));   // contains histogram, size is bins*numparam
        // on a per parameter basis
        // structure has a data storage vectors and the following are all pointers into it
        hist->numparam = npp;    // number of parameters: thetas + migrates + murate + growth + speciesnum + mlalpha
        hist->datastore = (MYREAL *) mycalloc((11*npp), sizeof(MYREAL)); // data storage, size is numparam*11
        // pointers into data storage
        hist->minima = hist->datastore;    // contains minimal values for each parameter
        hist->maxima = hist->datastore + npp;    // contains maximal values for each parameter
        hist->adjmaxima = hist->datastore + 2*npp;// holds maxima values used in histogram [are smaller than maxima]
        hist->cred50l  = hist->datastore + 3*npp;    // holds 50%-credibility margins (<all lower values>,
        hist->cred50u = hist->datastore + 4*npp;   //  <all high values>)
        hist->cred95l = hist->datastore + 5*npp;    // holds 95%-credibility margins (<all lower values>)
        hist->cred95u = hist->datastore + 6*npp;   //  <all high values>)
        hist->modes = hist->datastore + 7*npp;    // holds 95%-credibility margins (<all lower values>, <all high values>)
        hist->medians = hist->datastore + 8*npp;
        hist->means = hist->datastore + 9*npp;
        hist->stds = hist->datastore + 10*npp;
        //pa2 = 0;
        for(pa0=0; pa0 < npp; pa0++)
	  {
	    if(shortcut(pa0, world, &pa))
	      continue;
	    else
	      {
		if (pa>=npp)
		  bins = options->bayes_priors[0].bins;
		else
		  bins = options->bayes_priors[pa].bins;
                hist->bins[pa] = bins;
                hist->binsum += bins;
                hist->minima[pa] = (double) HUGE;
	      }
	  }
	//fprintf(stderr,"%i> @BINSUM@ locus=%li binsum=%li\n",myID,loc,hist->binsum);
    }
}

//
// selects the specific set of prior parameters according to the prior options setting
// for each parameter with array_count i
MYINLINE  void select_prior_param(int selector, long i, bayes_fmt *bayes, prior_fmt *prior)
{
  double a,m;
    bayes->minparam[i] = prior->min;
    bayes->maxparam[i] = prior->max;
    bayes->meanparam[i] = prior->mean;
    bayes->deltahist[i] = (prior->max - prior->min)/ (prior->bins);//bins-1
    bayes->logbin[i] = 0.0;
    if (selector == LOGUNIFORMPRIOR && prior->min > 0.0)
      {   /* bins uniform in log(param): a log-uniform prior spans decades */
        bayes->logbin[i] = 1.0;
        bayes->deltahist[i] = log (prior->max / prior->min) / (prior->bins);
      }
    switch(selector)
    {
        case MULTPRIOR:
        case WEXPPRIOR:
        case EXPPRIOR:
            bayes->priormean[i] = prior->mean; // fill mean for the call to bayes_epxb_newparam
            bayes->delta[i] =  prior->delta; //(prior->min + prior->max)/(20.); // 1/10 of the max span
            bayes->alphaparam[i] = 1.0;
            bayes->alphaorigparam[i] = 1.0;
            bayes->betaparam[i] = find_beta_truncgamma(prior->mean, 1.0, bayes->minparam[i],bayes->maxparam[i]);
            break;
        case UNIFORMPRIOR:
            bayes->priormean[i] = prior->mean; // fill mean for the call to bayes_epxb_newparam
            bayes->delta[i] =  prior->delta; //(prior->max - prior->min)/(10.); // 1/10 of the max span
            break;
        case LOGUNIFORMPRIOR:   // delta is the window width on log(param)
            bayes->priormean[i] = prior->mean;
            bayes->delta[i] = prior->delta;
            break;
        case BETAPRIOR:
        case WBETAPRIOR:
            bayes->priormean[i] = prior->mean;
            bayes->alphaparam[i] = prior->alpha;
            bayes->alphaorigparam[i] = prior->alpha;
            bayes->delta[i] =  prior->delta; //(prior->min + prior->max)/(20.); // 1/10 of the max span
	    /* Beta(a, b) rescaled to [min, max], with the prior mean */
	    a = prior->alpha;
	    m = (prior->mean - prior->min) / (prior->max - prior->min);
	    if (m <= 0.0 || m >= 1.0)
	      error("BETAPRIOR: the mean must lie strictly between min and max");
	    bayes->betaparam[i] = (a - a*m)/m;
	    break;
        case GAMMAPRIOR:
        case WGAMMAPRIOR:
            bayes->priormean[i] = prior->mean;
            bayes->alphaparam[i] = prior->alpha;
            bayes->alphaorigparam[i] = prior->alpha;
            bayes->delta[i] =  prior->delta; //(prior->min + prior->max)/(20.); // 1/10 of the max span
            bayes->betaparam[i] = find_beta_truncgamma(prior->mean, prior->alpha, bayes->minparam[i],bayes->maxparam[i]);
	    break;
        case NORMALPRIOR:
        case WNORMALPRIOR:
            bayes->priormean[i] = prior->mean;
            bayes->alphaparam[i] = prior->alpha; //check why wrote this: prior->std;
            bayes->alphaorigparam[i] = prior->alpha;
            bayes->delta[i] =  prior->delta; //(prior->min + prior->max)/(20.); // 1/10 of the max span
	    //bayes->betaparam[i] = find_beta_truncgamma(prior->mean, prior->alpha, bayes->minparam[i],bayes->maxparam[i]);
            break;
        default:
            error("Problems with the specification of the prior distribution");
            //break;
    }
    /* a prior line without a delta leaves the proposal window at 0: no
       move at all unless auto-tune widens it, and auto-tune is off without
       data (NODATA=YES), where the chain then never left its start value;
       default to a tenth of the prior range (of log(param) for LOGUNIFORM) */
    if (bayes->delta[i] <= 0.0)
      {
        if (selector == LOGUNIFORMPRIOR && prior->min > 0.0)
          bayes->delta[i] = log (prior->max / prior->min) / 10.0;
        else
          bayes->delta[i] = (prior->max - prior->min) / 10.0;
      }
}

// fill the Bayesian framework with values
void bayes_fill(world_fmt *world, option_fmt *options)
{
    long i;
    long locus;
    bayes_fmt * bayes = world->bayes;
    long numpop2 = world->numpop2;
    long np = world->numparam;//numpop2 + world->bayes->mu + world->species_model_size * 2 + world->grownum;
    if (world->cold)
    which_prior(options->bayes_priors,world);
    
    for(i=0; i< np;i++)
    {
        select_prior_param(options->bayes_priors[i].kind, i, bayes, &options->bayes_priors[i]);
    }
    if(bayes->mu)
    {
        for(locus=0; locus < options->muloci;locus++)
        {
            world->options->mu_rates[locus] = options->bayes_priors[numpop2].mean;
            world->options->lmu_rates[locus] = log(options->bayes_priors[numpop2].mean);
        }
        for(locus=options->muloci;locus < world->loci; locus++)
        {
            world->options->mu_rates[locus] = world->options->mu_rates[options->muloci-1];
            world->options->lmu_rates[locus] = world->options->lmu_rates[options->muloci-1];
        }
        
    }
    /* a split time D or spread S whose prior has min >= max is fixed at
       min: no proposals (the proposal loops in propose_new_spec_mu() never
       ended for min == max); the joint combination then keeps one S cell, and
       a fixed D is not a coordinate of its sampler */
    for (i = 0; i < world->species_model_size; i++)
      {
        species_fmt *sp = &world->species_model[i];
        const long pm = sp->paramindex_mu;
        const long ps = sp->paramindex_sigma;
        /* param0 does not exist yet: the start values are clamped to [min,max] later */
        if (pm >= 0 && pm < np && bayes->map[pm][1] == pm && !(bayes->maxparam[pm] > bayes->minparam[pm]))
          {
            bayes->map[pm][1] = INVALID;
            sp->mu = bayes->minparam[pm];
          }
        if (ps >= 0 && ps < np && bayes->map[ps][1] == ps && !(bayes->maxparam[ps] > bayes->minparam[ps]))
          {
            bayes->map[ps][1] = INVALID;
            sp->sigma = bayes->minparam[ps];
          }
      }
    splitcv_setup (world);   /* splitstd-cv: c priors of the S parameters */
    // attach to the custm migration matrix
    bayes->custm2 = world->options->custm2;

    set_speciate_functions(world);
}

// resetting the bayes storage machinery
void bayes_reset(world_fmt * world)
{
    bayes_fmt *bayes = world->bayes;
    if(world->options->bayes_infer)
    {
        //bayes->allocparams = 1;
        //bayes->params = (MYREAL *) myrealloc(bayes->params, bayes->allocparams * size * sizeof(MYREAL));
        bayes->numparams = 0; // each locus start a new set overwriting the old, allocparam is not reset
    }
}

// free the Bayesian framework
void bayes_free(world_fmt *world)
{
    long i;
    long sumloc = world->loci > 1 ? 1 : 0;
    if(world->bayes->histogram != NULL)
    {
        for(i=0;i < world->loci + sumloc; i++)
        {
            myfree(world->bayes->histogram[i].bins);
            myfree(world->bayes->histogram[i].datastore);
            myfree(world->bayes->histogram[i].covariance);
            if(myID==MASTER && !world->data->skiploci[i])
            {
                myfree(world->bayes->histogram[i].results);
		if (world->bayes->histogram[i].results2 != NULL)
		  myfree(world->bayes->histogram[i].results2);
                //	      printf("bayes results freed for locus %li\n",i);
                myfree(world->bayes->histogram[i].set95);
                //printf("bayes set95 freed for locus %li\n",i);
                
            }
        }
        if (sumloc)
          {   /* the copy of the marginal product ("All" next to "Joint")
                 and the printed joint values */
            long extra;
            for (extra = 1; extra <= 2; extra++)
              {
                bayeshistogram_fmt *h = &world->bayes->histogram[world->loci + extra];
                myfree(h->bins);
                myfree(h->datastore);
                myfree(h->smoothed);
                myfree(h->results);
                myfree(h->results2);
                myfree(h->set95);
              }
          }
        myfree(world->bayes->histogram);
    }
    myfree(world->bayes->datastore);
    myfree(world->bayes->datastore2);
    myfree(world->bayes->alphaparam);
    //betaparam and alpharorigparam are freed with alphaparam
    myfree(world->bayes->params);
    myfree(world->bayes->map);
    if(world->bayes->priors != NULL)
      myfree(world->bayes->priors);
    myfree(world->bayes);
}


// calculate the Bayesian statistics and prints the statistics
void bayes_stat(world_fmt *world, data_fmt *data)
{
  (void) data;
    MYREAL threshold;
    MYREAL mutot=0;
    long n=0;
    double mu;
    long lmu;
    double meanmu;
    bayes_fmt * bayes = world->bayes;
    bayeshistogram_fmt *hist;
    long locus;
    long l;
    long frompop=0;
    long topop=0;
    long j=0, j0, j1;
    long numpop2 = world->numpop2;
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    //numpop2 + bayes->mu+ world->species_model_size * 2;
    long npg = world->numparamcumvec[GROWTHPRIOR];
    long numparam = world->numparam; //nps + world->grownum;
    //long np = numparam - world->grownum;
    int fmt;
#ifdef DEBUG
    //print_bf_values(world);
#endif
    // for single locus data one is not calculating the overall values
    long lozi = world->loci > 1 ? world->loci : 0;
#ifdef LONGSUM
    long addon = (world->options->fluctuate ? (world->numpop * 3) : 0);
#else
    //xcode  long addon = 0;
#endif
    char st[7];
    char *stemp;
    
    //MYREAL ***cov;
    //long nsamp=0;
    //long n1=0;
    long z;
    stemp = (char *) mycalloc(LINESIZE,sizeof(char));
    // if hyperpriors were used then adjust the priors so that we
    // use the averaged parameters
    if(world->bayes->hyperprior)
    {
        for (z=0;z<numparam;z++)
        {
            if(bayes->hyperp[z].alphan > 1)
            {
                bayes->alphaparam[z] = bayes->hyperp[z].alpha;
                bayes->meanparam[z] = bayes->hyperp[z].mean;
                bayes->betaparam[z] = find_beta_truncgamma(bayes->meanparam[z],
                                                           bayes->alphaparam[z],
                                                           bayes->minparam[z],
                                                           bayes->maxparam[z]);
#ifdef DEBUG
                fprintf(stdout,"new prior parameter: %f %f %f\n",bayes->meanparam[z],bayes->alphaparam[z],bayes->betaparam[z]);
#endif
            }
        }
    }
    if(world->loci>1)
    {
        bayes_combine_loci(world);
    }
    else
    {
        calculate_plotter_priors(world);
    }
    // print raw histogram data into the bayesfile
    if(world->options->has_bayesfile)
    {
        print_locus_histogram_header(world->bayesfile, bayes->deltahist, bayes->custm2, world->numpop,
                                     world->numparam, world->options->usem, bayes->mu, world);
        for(locus=0; locus < world->loci; locus++)
        {
            if(world->data->skiploci[locus])
                continue;
            
            print_locus_histogram(world->bayesfile, world, locus, world->numparam);
        }
        if(world->loci>1)
        {
            print_loci_histogram(world->bayesfile, world, world->loci, world->numparam);
        }
    }
#ifdef PRETTY
    pdf_print_bayestable(world);
    pdf_joint_mcerr_table(world); /* no-op without the joint multi-locus combination */
    if(world->options->allposteriors==TRUE)
    {
        for(locus=0;locus<world->loci;locus++)
            page_height = pdf_locus_histogram(world,locus);
    }
    page_height = pdf_loci_histogram(world);
#endif
    FPRINTF(world->outfile,"\n\n\nBayesian estimates\n");
    FPRINTF(world->outfile,"==================\n\n");
    {
      char line[LINESIZE];
      if (conv_summary(world, line, sizeof(line)))
        FPRINTF(world->outfile,"%s\n\n", line);
    }
    // These columns are HPD (highest posterior density) interval bounds from
    // calc_hpd_credibility(), NOT percentiles: they are found by thresholding
    // the density and walking outward from the mode. For skewed or multimodal
    // posteriors the median can legitimately fall outside them, so labelling
    // them 2.5%/25%/75%/97.5% was misleading.
    FPRINTF(world->outfile,"Locus Parameter       HPD95lo  HPD50lo     mode  HPD50hi  HPD95hi   median     mean\n");
    FPRINTF(world->outfile,"-----------------------------------------------------------------------------------\n");
    for(locus=0; locus <= lozi + (bayes->jointrow && lozi > 0 ? 1 : 0); locus++)
    {
        if(locus<world->loci)
        {
            if(world->data->skiploci[locus])
                continue;
        }
        hist = &bayes->histogram[locus];
        if(locus == world->loci)
          {   /* the product of the per-locus marginals */
            strcpy(st,"  All ");
            if (bayes->jointrow)
              hist = &bayes->histogram[world->loci + 1];
          }
        else if(locus == world->loci + 1)
          {   /* the joint multi-locus combination */
            strcpy(st,"Joint ");
            hist = &bayes->histogram[world->loci + 2];   /* the joint values, flagged ones too */
          }
        else
	  mysnprintf(st,7, "%5li ", locus + 1);
        
        for(j0=0; j0< numparam; j0++)
        {
	  if(shortcut(j0,world,&j))
	    {
                continue;
	    }
          else if(j < world->numpop)
            {
	      //FPRINTF(world->outfile,"%5s ", st);
	      mysnprintf(stemp,LINESIZE,"Theta_%-3li      ",j0+1);
	      //FPRINTF(world->outfile,"Theta_%-3li      ",j0+1);
	      //FPRINTF(world->outfile, "%8.5f %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f\n",
	      //	      hist->cred95l[j], hist->cred50l[j], hist->modes[j],
	      //      hist->cred50u[j], hist->cred95u[j],hist->medians[j], hist->means[j]);
            }
	  else if (j < numpop2)
	    {
	      //1229if(world->options->custm2[j]!='d')
	      //1229  {
	      m2mm(j0,world->numpop,&frompop, &topop);
	      if(migration_is_M(world, j0))
		mysnprintf(stemp,LINESIZE, "M_%li->%li", frompop+1, topop+1);
	      else
		mysnprintf(stemp,LINESIZE,"Theta_%li*M_%li->%li", topop+1, frompop+1, topop+1);
	      //1229 }
	    }
	  else if(j0==numpop2 && bayes->mu)
	    {
	      continue;
	    }
	  else if(world->has_speciation && j0 < nps)
	    {
	      j1 = (j0 - world->numpop2 - bayes->mu);
	      z = j1 % 2;
	      j1 = j1/2;
	      species_fmt *s = &world->species_model[j1];
	      if (z==0)
		{
		  mysnprintf(stemp,LINESIZE, "D_%li->%li", s->from+1, s->to+1);
		}
	      else
		{
		  mysnprintf(stemp,LINESIZE, "S_%li->%li", s->from+1, s->to+1);
		  //j1 = j1 + 1;
		}
	    }
	  else if(world->has_growth && j0 < npg)
	    {
	      long d=j0-nps;
	      while (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		d++;
	      
	      mysnprintf(stemp,LINESIZE, "Growth_%-3li",d+1);
	    }
	  else if(world->has_mlalpha && world->tri_mlalpha != FIXED && j0 < numparam)
	    {
	      long d=j0-npg;
	      while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		d++;
	      
	      mysnprintf(stemp,LINESIZE, "ML-alpha_%-3li",d+1);
	    }
	  //fmt = 2;
	  int dig = finddigits((long) hist->modes[j0]);
	  switch (dig)
	    {
	    case 1:
	    case 2:
	      fmt= 5;
	      break;
	    case 3:
	      fmt = 4;
	      break;
	    default:
	      fmt = 2;
	      break;
	    }
	  /* Joint* : large genealogy-sampling error (joint_combine.c bootstrap guard) */
	  FPRINTF(world->outfile,"%5s ", (locus == world->loci + 1 && jc_param_flagged(world, j)) ? "Joint*" : st);
	  FPRINTF(world->outfile, "%-15.15s",stemp);
	  FPRINTF(world->outfile,"%8.*f %8.*f %8.*f %8.*f %8.*f %8.*f %8.*f\n",
		  fmt, hist->cred95l[j], fmt, hist->cred50l[j], fmt, hist->modes[j],
		  fmt, hist->cred50u[j], fmt, hist->cred95u[j], fmt, hist->medians[j], fmt,
		  hist->means[j]);
	  // warning block: issuing a warning when the 75% and the95% percentiles are within 10% of the
	  // upper prior boundary
	  if (j0 < npg) //do not warn for close ml-alpha=1 values
	    {
	      threshold =  0.9 * bayes->maxparam[j];
	      if(hist->cred95u[j] > threshold && hist->cred50u[j] > threshold)
		{
		  if(locus >= lozi && locus>0)
		    record_warnings(world,"Param %li (all loci): Upper prior boundary seems too low! ",j+1);
		  else
		    record_warnings(world,"Param %li (Locus %i): Upper prior boundary seems too low! ", j+1,locus+1);
		}
	    }
	  /* a split-time spread whose posterior sits against S = 0 on the final
	     multi-locus row (Joint, else All, else the single locus): the sharp
	     split model (splitstd=0) is the S = 0 limit and may describe the
	     data; only a separate run and its marginal likelihood can say */
	  if (world->has_speciation && !world->options->splitstd_zero && is_divergence_sigma (world, j)
	      && locus == lozi + (bayes->jointrow && lozi > 0 ? 1 : 0))
	    {
	      const MYREAL lo = bayes->minparam[j], hi = bayes->maxparam[j];
	      const MYREAL ref = bayes->meanparam[j] > lo ? bayes->meanparam[j] : 0.5 * (lo + hi);
	      if (hi > lo && lo <= 0.0 && hist->cred95l[j] <= lo + 1e-3 * (hi - lo)
		  && hist->medians[j] < 0.25 * ref)
		record_warnings (world, "%s: the posterior sits against 0 (median %g, prior mean %g). "
				 "A sharp split (splitstd=0) is the S = 0 limit of this model; run it and "
				 "compare the marginal likelihoods of the two runs (cookbook 05-model-selection)",
				 stemp, hist->medians[j], ref);
	    }
	}
	if(bayes->mu)
	  {
	    FPRINTF(world->outfile,"%5.5s ", st);
	    j0=world->numpop2;
	    if(locus>=lozi && lozi>1)   /* All and Joint */
	      {
                meanmu = 0.;
                for(l=0;l<world->loci;l++)
		  {
                    meanmu += world->options->meanmu[l];
		  }
                meanmu /= world->loci;
                if (meanmu < SMALL_VALUE)
		  meanmu = 10e-8;
                lmu = (long) (floor( log10(hist->modes[j0] * meanmu)));
                mu = meanmu * pow(10. , -lmu);
	      }
            else
	      {
		lmu = (long) (floor( log10(hist->modes[j0] * world->options->meanmu[locus])));
                mu = world->options->meanmu[locus] * pow(10., -lmu);
	      }
            FPRINTF(world->outfile," mu [10^%li]     ",lmu);
            FPRINTF(world->outfile, "%8.5f %8.5f %8.5f %8.5f %8.5f %8.5f %8.5f\n",
                    mu*hist->cred95l[j0], mu*hist->cred50l[j0] , mu*hist->modes[j0],
                    mu*hist->cred50u[j0], mu*hist->cred95u[j0] , mu*hist->medians[j0],
                    mu*hist->means[j0]);
	  }
    } // over all +1 loci
    FPRINTF(world->outfile,"-----------------------------------------------------------------------------------\n");
    jc_print_note(world, world->outfile);
    if(bayes->mu)
      {
        mutot = 0;
        n = 1;
        for(locus=0; locus < world->loci; locus++)
	  {
            if(world->data->skiploci[locus])
	      continue; //invariantloci: not resolved yet
            mu = (double) world->options->meanmu[locus];
            mutot += (mu - mutot) / n;
            n++;
            FPRINTF(world->outfile,"(*) Mutation rate for locus %li was set to %8.5e\n", locus + 1, mu);
	  }
        if(world->loci>1)
	  {
            FPRINTF(world->outfile,"(*) Average mutation rate for all loci is  %8.5e\n", mutot);
	  }
      }
    //if (world->bayes->histogram[0].covariance != NULL)
    //{
    //    cov = (MYREAL ***) mycalloc(world->loci+1,sizeof(MYREAL **));
    //    for (locus=0;locus<world->loci;locus++)
    //    {
    //        cov[locus] = world->bayes->histogram[locus].covariance;
    //        n1 = world->bayes->histogram[locus].n;
    //       nsamp += n1/world->loci;
    //adjust_covariance(cov[locus],world->numpop2, n1);
    //    }
    //if(world->loci>1)
    //{
    //    cov[locus] = world->bayes->histogram[locus].covariance;
    //    //adjust_covariance(cov[locus],world->numpop2, nsamp);
    // }
    //print_cov2 (world, world->numpop, world->loci, cov);
    //myfree(cov);
    // print out the acceptance ratios for every parameter and the tree
    //}
    if(world->options->progress)
      {
        // final acceptance ratios for the Bayesian run
        bayes_print_accept(stdout,world);
      }
    myfree(stemp);
}


//
// print out the acceptance ratios for all the different Bayesian updates
void
bayes_print_accept(FILE * file,  world_fmt *world)
{
  long j0, j;          
    long topop    = 0;  
    long frompop  = 0;  
    char *stemp;       
    long trials   = 0;
    long accept   = 0;
    long numpop = world->numparamcumvec[THETAPRIOR];
    long numpop2 = world->numparamcumvec[MIGPRIOR];
    long npr = world->numparamcumvec[RATEPRIOR];
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    long npa = world->numparam;
    bayes_fmt *bayes = world->bayes;
    stemp = (char *) mycalloc(LINESIZE,sizeof(char));
    //long estimated_trials=0;
    //species_fmt *s = NULL;
    //long z=0;
    FPRINTF(file,"\n\n\nAcceptance ratios for all parameters and the genealogies\n");
    FPRINTF(file,"---------------------------------------------------------------------\n\n");
    // This needs more attention but will need more stuff to safe
    //if(world->options->checkpointing)
    //{
    //    FPRINTF(file,"\n\nMay not work correctly\n\n");
    //}
    
    FPRINTF(file,"Parameter           Accepted changes               Ratio\n");
    // population sizes
    for(j0=0; j0 < npa; j0++)
    {
      //        if(!strchr("0c", bayes->custm2[j]))
      if(shortcut(j0,world,&j))
        {
	  continue;
	}
      else
	{
	  accept = world->accept_archive[j];
	  trials = world->trials_archive[j];
	  assert(trials>0);
	  if(j<numpop) //theta
	    {
	      FPRINTF(file,"Theta_%-3li             %8li/%-8li         %8.5f\n", j+1,
		      accept, trials, (MYREAL) accept/trials);
            }
	  else if (j < numpop2) // migration rates
	    {
	      m2mm (j, world->numpop, &frompop, &topop);
	      if(migration_is_M(world, j))
                {
		  mysnprintf(stemp, LINESIZE, "M_%li->%li", frompop+1, topop+1);
                }
	      else
                {
		  mysnprintf(stemp, LINESIZE, "xN_%lim_%li->%li", topop+1, frompop+1, topop+1);
                }
	      FPRINTF(file, "%-12.12s          %8li/%-8li         %8.5f\n", stemp,
		      accept, trials, (MYREAL) accept/trials);
            }
	  else if(bayes->mu)
	    {
	      FPRINTF(file, "Rate of mutation rate (%li) %8li/%-8li         %8.5f\n",
		      j+1, accept, trials, (double) accept/trials);
	    }
	  else if (world->has_speciation && j < nps)
	    {
	      species_fmt * s = get_which_species_model(j, world->species_model, world->species_model_size);
	      long from = s->from;
	      long to = s->to;
	      mysnprintf(stemp, LINESIZE, "%c_%li->%li",j==s->paramindex_mu ? 'D' : 'S',1+from,1+to);
	      FPRINTF(file, "D%-12.12s          %8li/%-8li         %8.5f\n", stemp, accept,
		      trials, (MYREAL) accept/trials);
	    }
	  else if(world->has_growth && j < npg)
	    {
	      long d=j-nps;
	      if (d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		d++;
	      FPRINTF(file, "Growth_%li                %8li/%-8li         %8.5f\n", d+1,
		      accept, trials, (double) accept/trials);
	    }
	  else if(world->has_mlalpha && world->tri_mlalpha != FIXED && j < npa)
	    {
	      long d=j-npg;
	      while (d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		d++;
	      FPRINTF(file, "ML-alpha_%li            %8li/%-8li         %8.5f\n", d+1,
		      accept, trials, (double) accept/trials);
	    }
	}
    }
    // accepted trees
    trials=world->trials_archive[npa];
    accept=world->accept_archive[npa];
    FPRINTF(file, "Genealogies           %8li/%-8li         %8.5f\n",
	    accept, trials, (double) accept/trials);
    // joint tree+parameter rescaling move; only printed when it was actually
    // used, since it is off by default and is skipped for several models
    if(world->scaler_trials > 0)
      {
	FPRINTF(file, "Scaler (Theta*c,M/c)  %8li/%-8li         %8.5f\n",
		world->scaler_accept, world->scaler_trials,
		(double) world->scaler_accept/world->scaler_trials);
      }
    // joint local-M + windowed migration-history move, same rule
    if(world->window_trials > 0)
      {
	FPRINTF(file, "Window (local M)      %8li/%-8li         %8.5f\n",
		world->window_accept, world->window_trials,
		(double) world->window_accept/world->window_trials);
      }
    myfree(stemp);
}


//
// print out the hyperprior information if any
void
bayes_print_hyperprior(FILE * file,  world_fmt *world)
{
  //WARNING not adapted to growth yet
  long j, j0;             //used to loop over all parameters
    long topop    =0;   // indicator into the parameter vector, specifying originating population
    long frompop  =0;   // receiving population
    char *stemp;       // string variable holding print-string
    long trials   =0;   //
    long numparam = world->numparam;
    long numpop = world->numpop;
    long numpop2 = world->numpop2;
    long npr = world->numparamcumvec[RATEPRIOR];
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    bayes_fmt *bayes = world->bayes;
    hyper_fmt *hyperp = bayes->hyperp;
    //long estimated_trials=0;
    long z=0;
    
    if (!world->bayes->hyperprior)
        return; //no hyperprior used
    
#ifndef MPI
    for (j=0;j<world->bayes->mapsize;j++)
    {
        if(hyperp[j].meann > 1)
        {
            onepass_mean_std_end(&hyperp[j].mean,&hyperp[j].meanstd,&hyperp[j].meann);
            onepass_mean_std_end(&hyperp[j].alpha,&hyperp[j].alphastd,&hyperp[j].alphan);
        }
    }
#endif
    
    FPRINTF(file,"\n\n\nHyperprior information for all parameters\n");
    FPRINTF(file,"---------------------------------------------------------------------\n\n");
    
    FPRINTF(file,"Parameter        Priormean/std     PriorAlpha/std       N\n");
    stemp = (char *) mycalloc(LINESIZE,sizeof(char));
    for(j0=0; j0 < numparam; j0++)
    {
      if (shortcut(j0,world,&j))
	{
	  continue;
	}
      else
	{
	  if (j<numpop)
	    {
	      trials=hyperp[j].meann;
	      if(trials>1)
		{
		  FPRINTF(file,"Theta_%-3li       %8.5f/%-8.5f    %8.5f/%-8.5f     %li\n", j+1, hyperp[j].mean,hyperp[j].meanstd,hyperp[j].alpha,hyperp[j].alphastd,trials);
		}
	    }
	  else if (j<numpop2)
	    {
	      // migration rates
	      trials=hyperp[j].meann;
	      if(trials>1)
		{
		  m2mm (j, numpop, &frompop, &topop);
		  if(migration_is_M(world, j))
		    {
		      mysnprintf(stemp, LINESIZE, "M_%li->%li", frompop+1, topop+1);
		    }
		  else
		    {
		      mysnprintf(stemp, LINESIZE, "xN_%lim_%li->%li", topop+1, frompop+1, topop+1);
		    }
		  FPRINTF(file,"%s          %8.5f/%-8.5f %8.5f/%-8.5f     %li\n", stemp, hyperp[j].mean,hyperp[j].meanstd,hyperp[j].alpha,hyperp[j].alphastd,trials);
		}
	    }    // accepted rate of mutation rate changes for each locus mutation rate
	  else if(bayes->mu && j == numpop2)
	    {
	      trials=hyperp[numpop2].meann;
	      //      for (j=world->numpop2;j<world->numpop2 + bayes->mu*world->loci;j++)
	      FPRINTF(file,"Rate of mutation rate (%li)  %8.5f/%-8.5f         %8.5f/%-8.5f     %li\n", j+1, hyperp[j].mean,hyperp[j].meanstd,hyperp[j].alpha,hyperp[j].alphastd,trials);
	    }
	  else if (world->has_speciation && j < nps) // speciation
	    {
	      z=0;
	      //	for(j=world->numpop2+world->loci * bayes->mu;j <= tc;j+=2)
	      for(j=npr;j < nps;j+=2)
		{
		  trials=hyperp[j].meann;
		  long from = world->species_model[z].from;
		  long to = world->species_model[z].to;
		  z++;
		  if(trials>1)
		    {
		      mysnprintf(stemp,LINESIZE, "_%li->%li",1+from,1+to);
		      FPRINTF(file,"D%s          %8.5f/%8.5f %8.5f/%8.5f     %li\n",
			      stemp, hyperp[j].mean, hyperp[j].meanstd,
			      hyperp[j].alpha, hyperp[j].alphastd, trials);
		      
		    }
		  if (world->species_model_dist != EXP_DIST)
		    {
		      trials=hyperp[j+1].meann;
		      if(trials>1)
			{
			  FPRINTF(file,"S%s          %8.5f/%8.5f %8.5f/%8.5f     %li\n",
				  stemp, hyperp[j].mean,hyperp[j].meanstd,
				  hyperp[j].alpha,hyperp[j].alphastd,trials);
			}
		    }
		}
	    }
	  else if (world->has_growth && j < npg)
	    {
	      long d = j;
	      while ( d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		d++;			
	      trials=hyperp[j].meann;
	      if(trials>1)
		{
		  FPRINTF(file,"Growth_%-3li       %8.5f/%-8.5f    %8.5f/%-8.5f     %li\n", d+1, hyperp[j].mean,hyperp[j].meanstd,hyperp[j].alpha,hyperp[j].alphastd,trials);
		}		  
	    }
	  else if (world->has_mlalpha && world->tri_mlalpha != FIXED && j < numparam)
	    {
	      long d = j;
	      while ( d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		d++;			
	      trials=hyperp[j].meann;
	      if(trials>1)
		{
		  FPRINTF(file,"ML-alpha_%-3li       %8.5f/%-8.5f    %8.5f/%-8.5f     %li\n", d+1, hyperp[j].mean,hyperp[j].meanstd,hyperp[j].alpha,hyperp[j].alphastd,trials);
		}		  
	    }
	}
    }
    myfree(stemp);
}


//
// print out the acceptance ratios for all the different Bayesian updates
void
bayes_progress(world_fmt *world, long ten)
{
  (void) ten;
  const boolean writelog = world->options->writelog; 
    const boolean progress = world->options->progress;
    long np = world->numparamcumvec[SPLITSTDPRIOR];//world->numpop2 + world->bayes->mu + 2 * world->species_model_size;// growth is dealt independently
    long npg = world->numparamcumvec[GROWTHPRIOR];//world->numpop2 + world->bayes->mu + 2 * world->species_model_size;// growth is dealt independently
    char *buffer;
    long bufsize=0;
    char spacer[]="";
    //
    char nowstr[STRSIZE]; // will hold time of day
    //    char temp[LINESIZE];  // for locus printing with rates
    long j0;              // used to loop over all parameters
    long j;
    char *paramstr;       // string variable holding print-string
    bayes_fmt *bayes = world->bayes;
    MYREAL * autocorr = world->autocorrelation;
    MYREAL * effsample = world->effective_sample;
    MYREAL param0;
    MYREAL accrat=0.0;
    buffer = (char *) mycalloc(bayes->progresslinesize,sizeof(char));
    paramstr = (char *) mycalloc(LINESIZE,sizeof(char));
    
    get_time (nowstr, "%H:%M:%S");
    
    //if(world->options->heating)
    //{
    //    bufsize += mysnprintf(buffer+bufsize,LINESIZE,
    //                       "\n%s   [NODE:%i, Locus: %li, Heating:ON (Swaps: %li)] ",
    //                       nowstr,myID, world->locus + 1, world->swapped);
    //}
    //else
    //{
    //    bufsize += mysnprintf(buffer+bufsize,LINESIZE,"\n%s   [NODE:%i, Locus: %li] ", nowstr,myID, world->locus + 1);
    //}
    bufsize += mysnprintf(buffer+bufsize,LINESIZE, "%s   ",nowstr);
    prognose_time (nowstr, world, 1, world->treesdone, spacer, TRUE);
    bufsize += mysnprintf(buffer+bufsize, LINESIZE, "Sampling: prognosed end of run is %s [%f done])\n", nowstr,
                       ((MYREAL) world->treesdone / (MYREAL) world->treestotal));
    
    if(world->options->has_autotune)
    {
        bufsize += mysnprintf(buffer+bufsize,LINESIZE,"           Parameter     Acceptance Current      PropWindow AutoCorr ESS\n");
        bufsize += mysnprintf(buffer+bufsize,LINESIZE,"           ------------  ---------- ------------ ---------- -------- --------\n");
        //                                            123456789012  1234567890 123456789012 1234567890 12345678 12345678
    }
    else
    {
        bufsize += mysnprintf(buffer+bufsize,LINESIZE,"           Parameter     Acceptance Current      AutoCorr ESS\n");
        bufsize += mysnprintf(buffer+bufsize,LINESIZE,"           ------------  ---------- ------------ -------- --------\n");
    }
    for(j0=0; j0 < np; j0++)
    {
        if(shortcut(j0,world,&j))
        {
            continue;
        }
        else
        {
            set_paramstr(paramstr, j,world);
            param0 = world->param0[j];
            
            //if(world->options->has_autotune)
            //{
            if(bayes->trials[j]>0)
                accrat = (MYREAL) bayes->accept[j]/bayes->trials[j];
            else
                accrat = 0.0;
            double propwindow = bayes->delta[j0];
	    if(world->options->has_autotune)
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 5.3f    % 10.5f  %9.3f % 8.3f % 8.2f\n",
                               paramstr, accrat, param0, propwindow, autocorr[j],effsample[j]);
	      }
	    else
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 3.2f % 10.5f % 8.3f % 8.2f\n",
				   paramstr, accrat, param0, autocorr[j],effsample[j]);
	      }
        }
    }
    if (world->has_growth)
      {
	long g;
	for(g=0;g<world->grownum;g++)
	  {
	    double propwindow;
	    long d=0;   /* the first population of group g+1 holds its counters */
	    while ( d < world->options->growpops_numalloc && world->options->growpops[d]!=g+1)
	      d++;
	    if (d >= world->options->growpops_numalloc)
	      continue;
	    mysnprintf(paramstr,LINESIZE,"Growth_%li",d+1);
	    j = np + d;
	    propwindow = bayes->delta[j];
	    if(bayes->trials[j]>0)
	      accrat = (MYREAL) bayes->accept[j]/bayes->trials[j];
            else
	      accrat = 0.0;
	    if(world->options->has_autotune)
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 5.3f    % 10.5f  %9.3f % 8.3f % 8.2f\n",
				   paramstr, accrat, world->growth[g], propwindow, autocorr[j],effsample[j]);
	      }
	    else
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 3.2f % 10.5f % 8.3f % 8.2f\n",
				   paramstr, accrat, world->growth[g], autocorr[j], effsample[j]);
	      }
	  }
      }
    if (world->has_mlalpha && world->tri_mlalpha != FIXED)
      {
	long g;
	for(g=0;g<world->mlalphanum;g++)
	  {
	    double propwindow;
	    long d=0;   /* the first population of group g+1 holds its counters */
	    while ( d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]!=g+1)
	      d++;
	    if (d >= world->options->mlalphapops_numalloc)
	      continue;
	    mysnprintf(paramstr,LINESIZE,"ML-alpha_%li  ",d+1);
	    j = npg + d;
	    propwindow = bayes->delta[j];
	    if(bayes->trials[j]>0)
	      accrat = (MYREAL) bayes->accept[j]/bayes->trials[j];
            else
	      accrat = 0.0;
	    if(world->options->has_autotune)
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 5.3f    % 10.5f  %9.3f % 8.3f % 8.2f\n",
				   paramstr, accrat, world->mlalpha[g], propwindow, autocorr[j],effsample[j]);
	      }
	    else
	      {
		bufsize += mysnprintf(buffer+bufsize,LINESIZE, "           %-12.12s     % 3.2f % 10.5f % 8.3f % 8.2f\n",
				      paramstr, accrat, world->mlalpha[g], autocorr[j], effsample[j]);
	      }
	  }
      }
    /* the genealogy comes after all parameters, one place per population for
       growth and alpha also where they are fixed (counting only the estimated
       ones read an empty place: nan) */
    j0 = world->numparam;
    accrat = bayes->trials[j0] > 0 ? (MYREAL) bayes->accept[j0] / (MYREAL) bayes->trials[j0] : 0.0;
    if(world->options->has_autotune)
    {
        mysnprintf(buffer+bufsize,LINESIZE, "           Genealogies      % 5.3f % 13.5f      ---   % 8.3f % 8.2f\n",
                accrat,world->likelihood[world->numlike-1], autocorr[j0],effsample[j0]);
    }
    else
    {
        mysnprintf(buffer+bufsize,LINESIZE, "           Genealogies      % 5.3f % 13.5f % 8.3f % 8.2f\n",
                accrat,world->likelihood[world->numlike-1], autocorr[j0],effsample[j0]);
    }
    if(progress)
    {
        FPRINTF(stdout,"%s",buffer);
    }
    
    if(writelog)
    {
        FPRINTF(world->options->logfile,"%s",buffer);
    }
    myfree(buffer);
    myfree(paramstr);
    //print_bayes_ess(stdout, world, world->autocorrelation, world->effective_sample); //offset was 11
}




// adjusts the allocations for the histogram bins for the current locus
void adjust_bayes_bins(world_fmt * world, long locus)
{
    bayeshistogram_fmt *hist = &(world->bayes->histogram[locus]);
    if(world->bayes->histogram[locus].results == NULL)
    {
#ifdef DEBUG
      printf("DEBUG: %i> locus=%li hist->binsum=%li\n",myID,locus,hist->binsum);
#endif
        world->bayes->histogram[locus].results = (double *) mycalloc(hist->binsum, sizeof(double));
        world->bayes->histogram[locus].set95 = (char *) mycalloc(hist->binsum * 2, sizeof(char));
        world->bayes->histogram[locus].set50 = world->bayes->histogram[locus].set95 + hist->binsum;
    }
}


// assembles the histogram from the sampled parameter values in params
// there is a similar function that reads from the bayesallfile mdimfile
// synonym: construct_locus_histogram
void construct_param_hist(world_fmt *world, long locus, long npa, long pa, long numbin, MYREAL *mini,
                          MYREAL *maxi, double **results,
                          long *total, MYREAL *themean, MYREAL *thestd)
{
  (void) numbin;
    bayes_fmt *bayes = world->bayes;
    long      j, j0;
    long      i;
    long      npx = bayes_rowlen(world);   /* 2 + stored columns */
    const long col = 2 + bayes->scol[pa];
    long      bin;
    long      nb;
    
    MYREAL    delta; 
    MYREAL    value;
    MYREAL    *params = bayes->params;
    long    floorindex;
    float *p = (float *) mycalloc(bayes->numparams,sizeof(float));
    //float *q = (float *) mycalloc(bayes->numparams,sizeof(float));
    for(i=0;i < bayes->numparams; i++)
    {
        floorindex = npx * i;
        value = params[floorindex+col];
        p[i] = (float) value;
    }
    qsort(p, (size_t) bayes->numparams, sizeof(float), floatcmp);
    delta = bayes->deltahist[pa];
    for(i=0;i < bayes->numparams; i++)
    {
      value = (MYREAL) p[i]; //params[floorindex+pa];
      *themean += value;
      *thestd += value * value;
      if(value >= maxi[pa])
        {
            bin = bayes->histogram[locus].bins[pa] - 1;
        }
        else
        {
            bin = bayes_hist_bin(bayes, pa, mini[pa], value);
            if(bin<0)
                bin=0;
        }
        if((bin) > bayes->histogram[locus].bins[pa])
        {
            warning("%i> value not counted for histogram: bin=%li > histbins=%li\n", myID,bin, bayes->histogram[locus].bins[pa]);
            continue;
        }
        nb = 0;
        for(j0=0;j0<pa;j0++)
        {
	  if(shortcut(j0,world,&j))
            {
                continue;
            }
            nb += bayes->histogram[locus].bins[j];
        }
        (*results)[nb + bin] += 1.;
        *total += 1;
    }
    //
    // adjusting the integral =1
    nb=0;
    for(j0=0;j0<pa;j0++)
      {
	if(shortcut(j0,world,&j))
	  {
	    continue;
	  }
	nb += bayes->histogram[locus].bins[j];
      }    
    for(bin=0;bin < bayes->histogram[locus].bins[pa]; bin++)
    {
        (*results)[nb + bin] /= (double)(*total)  * delta;
    }
    myfree(p);
    //myfree(q);
}

// construct bayes histogram: make a at least BAYESNUMBIN slices through the min-max range for each locus
// while calculating the histogram calculate also the mean and standard deviation.
// This is done in the same loop, but is somehwat opaque. This is used from bayesallfile!
// Synonym:  construct_param_hist() for ram based parameters
void construct_locus_histogram(world_fmt *world, long locus, MYREAL *mini, MYREAL *maxi, double **results)
{
    long pa;
    long pa0;
    long rpa;
    long total=0;
    long numbin=0;
    boolean *visited;
    bayes_fmt *bayes = world->bayes;
    long npa = world->numpop2 + bayes->mu;
    long np = npa + 2 * world->species_model_size;
    long npg = world->numparam; //np + world->grownum;
    MYREAL themean=0.0;
    MYREAL thestd=0.0;
    visited = (boolean *) mycalloc(npg, sizeof(boolean));
    for(pa0=0; pa0 < npg; pa0++)
    {
      if(shortcut(pa0,world,&pa))
        {
            continue;
        }
      rpa = pa;
        // handles cases with symmetric migration rates and mean of migration rates
        // TODO needs revision for new scheme that allows more freedom in setting migration rate groups
      if(!visited[rpa])
        {
            themean = 0.0;
            thestd = 0.0;
            total = 0;
#ifdef DEBUG
	    printf("DEBUG %i> construct_locus_histogram() locus=%li, pa=%li, hist->binsum=%li\n",myID,locus,rpa,world->bayes->histogram[locus].binsum);
#endif
            construct_param_hist(world,locus,npg, rpa,numbin, mini, maxi, results, &total,&themean,&thestd);
            world->bayes->histogram[locus].means[pa] = themean/total;
            world->bayes->histogram[locus].stds[pa]  = thestd / total;
            world->bayes->histtotal[locus*npg+pa] = (MYREAL) total;
            //printf("total=%li\n",total);
	    //printf("@@1@@@ locus=%li parameter=%li total=%li mean=%f \"std\"=%f\n",locus, rpa, total,themean/total,thestd/total);
            //	  printf("histtotal=%li locus=%li pa=%li\n", total, locus, pa);
            visited[rpa] = TRUE;
        }
    }
    //if (world->has_growth) // dealth with above?
    //  {
    //    construct_locusgrowth_histogram(world, locus, mini, maxi, results);
    //  }
    /* the parameter covariance was computed here but never reported or used
       (npp^2 per locus: 50 MB at 50 populations); switched off 2026-10-06 */
    myfree(visited);
}

//
// find the largest interval for all loci looking at the stored minima and maxima of the histogram
// and reports these into adjmini and adjmaxi
// this allows combination of different histograms without storing all raw data
void adjust_bayes_min_max(world_fmt* world, MYREAL **mini, MYREAL **maxi, MYREAL **adjmini, MYREAL **adjmaxi)
{
    //MYREAL delta;
    long pa0, pa;
    const long numpop2 = world->numpop2;
    const long np = world->numparam;//numpop2 + (world->bayes->mu) + 2 * world->species_model_size + world->grownum;
    
    for(pa0=0; pa0 < np; pa0++)
    {
      // if custom migration matrix is set to zero
      // continue
      if(shortcut(pa0,world,&pa))
        {
            continue;
        }
        
        if((*mini)[pa] < (*adjmini)[pa0])
        {
            (*adjmini)[pa0] = (*mini)[pa];
        }
        if((*maxi)[pa] > (*adjmaxi)[pa0])
        {
            (*adjmaxi)[pa0] = (*maxi)[pa];
        }
    }
}


// find minimum and maximum values for each parameters
void find_bayes_min_max(world_fmt* world, MYREAL **mini, MYREAL **maxi, MYREAL **adjmaxi)
{
  (void) adjmaxi;
    long pa0, pa;
    long np = world->numparam; //world->numpop2 + (world->bayes->mu) + 2 * world->species_model_size + world->grownum;
    
    for(pa0=0; pa0 < np; pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
        (*mini)[pa0] =  world->bayes->minparam[pa];
        (*maxi)[pa0] =  world->bayes->maxparam[pa];
    }
}

//
// prints order of parameters for header files in bayesfile and bayesallfile
void print_param_order(char **buf, long *bufsize, long *allocbufsize, world_fmt *world)
{
  long i;
    long pa;
    long mypa;
    long pa0;
    long numparam = world->numparam;
    long numpop = world->numpop;
    long numpop2 = world->numpop2;
    long npr = world->numparamcumvec[RATEPRIOR];
    long nps = world->numparamcumvec[SPLITSTDPRIOR];
    long npg = world->numparamcumvec[GROWTHPRIOR];
    long frompop, topop;
    long frompop2, topop2;
    char *custm2 = world->options->custm2;
    bayes_fmt *bayes = world->bayes;
    *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"# Order of the parameters:\n");
    *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"# Parameter-number Parameter\n");
    for(pa0=0;pa0<numparam;pa0++)
      {
        if(*bufsize > (*allocbufsize - 150))
	  {
            *allocbufsize += LINESIZE;
            *buf = (char *) realloc(*buf, sizeof(char) * (size_t) (*allocbufsize));
	  }
        if(shortcut(pa0,world,&pa))
	  {
            continue;
	  }
        if(pa0 < numpop) //theta
	  {
            if((pa0 == pa) && (custm2[pa0] == '*'))
	      *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"#@ %6li    %s_%li\n", pa0+1, "Theta",pa0+1);
            else
	      *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"#@ %6li    %s_%li = %s_%li   [%c]\n",
				     pa0+1, "Theta",pa0+1, "Theta",pa+1, custm2[pa0]);
	  }
        else if(bayes->mu && pa0 == numpop2) //rate
	  {
	    *bufsize += mysnprintf( *buf + *bufsize,LINESIZE,"#@ %6li    %s\n", pa0+1, "Rate");
	  }
	else if(pa0<numpop2) //migration
	  {
	    m2mm(pa0,numpop,&frompop,&topop);
	    if((pa0==pa) && (custm2[pa0]=='*'))
	      {
		if(migration_is_M(world, pa0))
		  *bufsize += mysnprintf( *buf + *bufsize,LINESIZE,"#@ %6li    %s_(%li,%li)\n", pa+1, "M", frompop+1, topop+1);
		else
		  *bufsize += mysnprintf( *buf + *bufsize,LINESIZE,"#@ %6li    %s_(%li,%li) = %s_(%li,%li)*%s_%li\n", pa+1, "xNm", frompop+1, topop+1, "M", frompop+1, topop+1, "Theta", topop+1);
	      }
	    else
	      {
		m2mm(pa,numpop,&frompop2,&topop2);
		if(migration_is_M(world, pa0))
		  *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"#@ %6li    %s_(%li,%li) =  %s_(%li,%li) [%c]\n", pa+1, "M", frompop+1, topop+1, "M", frompop2+1, topop2+1, custm2[pa0]);
		else
		  *bufsize += mysnprintf(*buf + *bufsize,LINESIZE,"#@ %6li    %s_(%li,%li) = %s_(%li,%li)*%s_%li  = %s_(%li,%li) = %s_(%li,%li)*%s_%li [%c]\n",
					 pa+1, "xNm", frompop+1, topop+1, "M", frompop+1, topop+1, "Theta", topop+1,
					 "xNm", frompop2+1, topop2+1, "M", frompop2+1, topop2+1, "Theta", topop2+1,
					 custm2[pa0]);
	      }
	  }
	else if (world->has_speciation && pa0 < nps)
	  {   /* one label per divergence parameter (the test was pa0 < npr, the
		 end of the rate block, so D and S were labelled UEP-mu) */
	    species_fmt * s = get_which_species_model(pa0,world->species_model,world->species_model_size);
	    if (s == NULL)
	      continue;
	    frompop = s->from;
	    topop = s->to;
	    *bufsize += mysnprintf( *buf + *bufsize,LINESIZE,"#@ %6li    %s_(%li,%li)\n", pa0+1,
				   pa0 == s->paramindex_mu ? "D" : "S", frompop+1, topop+1);
	  }
	else if (world->has_growth && pa0 < npg)
	  {
	    //*bufsize += mysnprintf(*buf+ *bufsize,LINESIZE,"#@ Growpopulations:%li: ",world->options->growpops_numalloc);
	    for(i=0;i<world->grownum;i++)
	      {
		long d = i;
		while ( d < world->options->growpops_numalloc && world->options->growpops[d]==0)
		  d++;			
		*bufsize += mysnprintf(*buf+ *bufsize,LINESIZE,"#@ %6li    %s_%li\n",i+nps,"Growth", d+1);
	      }
	  }
	else if (world->has_mlalpha && world->tri_mlalpha != FIXED && pa0 < numparam)
	  {
	    //*bufsize += mysnprintf(*buf+ *bufsize,LINESIZE,"#@ ML-alphapopulations:%li: ",world->options->mlalphapops_numalloc);
	    for(i=0;i<world->mlalphanum;i++)
	      {
		long d = i;
		while ( d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
		  d++;			
		*bufsize += mysnprintf(*buf+ *bufsize,LINESIZE,"#@ %6li    %s_%li\n",i+npg,"ML-alpha", d+1);
	      }
	  }
      }
}
//
// prints a comment header, using shell script comments for the output of the raw histogram data for bayesdata
//
// # Raw data for the histogram of the posterior probabilities for all parameters and loci\n
// # produced by the program migrate-n VERSIONNUMBER (popgen.csit.fsu.edu/migrate.hml)\n
// # written by Peter Beerli 2004, Tallahassee, if you have problems email to beerli@fsu.edu\n
// #
// # The HPC values are indicators whether the parametervalue is in the highest-posterior credibility set,\n
// # a 0 means it is outside and a 1 means the value is inside the credibility set.\n
// #
// # --------------------------------------------------------------\n
// # Locus Parameter 50%HPC  95%HPC parameter-value count frequency\n
// # --------------------------------------------------------------\n
// #
void print_locus_histogram_header(FILE *bayesfile, MYREAL *deltas, char *custm2, long numpop, long numparam, boolean usem, boolean mu, world_fmt *world)
{
  (void) numpop;
  (void) usem;
    long pa;
    long bufsize = 0;
    long allocbufsize = LONGLINESIZE;
    char *buf = (char *) mycalloc(allocbufsize, sizeof(char));
    fprintf(bayesfile, "# Raw data for the histogram of the posterior probabilities for all parameters and loci\n");
    fprintf(bayesfile, "# produced by the program migrate-n %s (http://popgen.sc.fsu.edu/migrate.hml)\n",MIGRATEVERSION);
    fprintf(bayesfile, "# written by Peter Beerli 2004-2025, Tallahassee, if you have problems email to beerli@fsu.edu\n");
    fprintf(bayesfile, "#\n");
    fprintf(bayesfile, "# The HPC values are indicators whether the parametervalue is in the highest-posterior credibility set,\n");
    fprintf(bayesfile, "# a 0 means it is outside and a 1 means the value is inside the credibility set.\n");
    fprintf(bayesfile, "#\n");
    print_param_order(&buf, &bufsize,&allocbufsize, world);
    fprintf(bayesfile, "#%s\n",buf);
    fprintf(bayesfile, "# Delta for Theta and M ");
    //    for(pa=0;pa<numparam-1; pa++)
    for(pa=0;pa<world->numpop2; pa++)
    {
      fprintf(bayesfile,"%f ", custm2[pa]!='0' ? deltas[pa] : -99);
    }
    if(mu)
        fprintf(bayesfile,"%f ", custm2[pa]!='0' ? deltas[pa] : -99);
    
    fprintf(bayesfile, "\n# -----------------------------------------------------------------------------------------\n");
    fprintf(bayesfile, "# Locus Parameter 50%%HPC  95%%HPC parameter-value count frequency cummulative_freq priorfreq\n");
    fprintf(bayesfile, "# -------------------------------------------------------------------------------------------\n");
    myfree(buf);
}

//
// print the locus data for a histogram to the file bayesfile the data has a header starting with # so that
// other programs easiliy can remove ot for processing. the function calculates the total of all bins and
// then is printing locusnumber parameternumber 95%HPC 50%HPC bincounts frequency for all bins and parameters
// the HPC columns are 0 and 1, where 0 means no in the credibiliity set.
// The header is printed in print_locus_histogram_header(bayesfile)
void print_locus_histogram(FILE *bayesfile, world_fmt *world, long locus, long numparam)
{
    //  char indicator;
    bayes_fmt *bayes = world->bayes;
    long bin;
    long pa0, pa;
    long numbins = 0;
    long numbinsall = 0;
    long counterup;
    long counterlow=0;
    //long j;
    MYREAL delta;
    MYREAL value;
    //MYREAL total=0.;
    MYREAL freq=0.;
    MYREAL sumfreq=0.;
    long *bins = bayes->histogram[locus].bins;
    double *results = bayes->histogram[locus].results;
    MYREAL *mini = bayes->histogram[locus].minima;
    char *set50 = bayes->histogram[locus].set50;
    char *set95 = bayes->histogram[locus].set95;
    if(results == NULL)
        return;
    for(pa0=0; pa0 < numparam; pa0++)
    {
        if(shortcut(pa0,world,&pa))
	  {
            continue;
	  }
        delta = bayes->deltahist[pa];
        //(maxi[pa] - mini[pa])/bins[pa]@@@@;
        value = mini[pa] + delta/2.;
        //total = 0.;
        counterup=0;
        counterlow = 0;
        //	numbins = 0;
        //for(j=0; j < pa; j++)
        //  numbins += bins[j];
        if(pa<pa0)
            continue;
        numbinsall += bins[pa];
        numbins = numbinsall - bins[pa];
        for(bin=0;bin<bins[pa];bin++)
        {
	  //total += results[numbins + bin];
            
            if(set95[numbins+bin]=='1')
            {
                counterlow++;
                break;
            }
        }
        for(bin=counterlow;bin<bins[pa];bin++)
        {
	  //total += results[numbins + bin];
            if(set95[numbins+bin]=='1')
                counterup++; //upper 97.5
        }
        sumfreq = 0.;
        for(bin=0;bin<bins[pa];bin++)
        {
            freq = results[numbins + bin];// /total;
            sumfreq += freq;
            value = bayes_hist_mid(bayes, pa, mini[pa], bin);
            fprintf(bayesfile,"%li %li %c %c %f %f %f %f %f\n", locus+1, pa+1, set50[numbins+bin], set95[numbins+bin], value,
                    results[numbins + bin],freq,sumfreq,
                    bayes_hist_width(bayes, pa, mini[pa], bin) * exp(scaling_prior(world,pa,value)));
        }
        fprintf(bayesfile,"\n");
    }
}


//
// print the loci data for a histogram to the file bayesfile the data has a header starting with # so that
// other programs easiliy can remove ot for processing. the function calculates the total of all bins and
// then is printing locusnumber parameternumber 95%HPC 50%HPC bincounts frequency for all bins and parameters
// the HPC columns are 0 and 1, where 0 means no in the credibiliity set.
// The header is printed in print_locus_histogram_header(bayesfile)
void print_loci_histogram(FILE *bayesfile, world_fmt * world, long locus, long numparam)
{
    bayes_fmt *bayes=world->bayes;
    long bin;
    //long j;
    long pa0, pa;
    long numbins = 0;
    long numbinsall = 0;
    MYREAL delta;
    MYREAL value;
    //MYREAL total=0.;
    MYREAL freq=0.;
    MYREAL sumfreq=0.;
    long *bins = bayes->histogram[locus].bins;
    double *results = bayes->histogram[locus].results;
    MYREAL *mini = bayes->histogram[locus].minima;
    //MYREAL *maxi = bayes->histogram[locus].maxima;
    char *set50 = bayes->histogram[locus].set50;
    char *set95 = bayes->histogram[locus].set95;
    
    for(pa0=0; pa0 < numparam; pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
        
        delta = bayes->deltahist[pa];//(maxi[pa] - mini[pa])/bins[pa];
        value = mini[pa] + delta/2.;
        sumfreq =0.;
        
        //numbins = 0;
        //for(j=0; j < pa; j++)
        //	numbins += bins[j];
        if(pa<pa0)
            continue;
        numbinsall += bins[pa];
        numbins = numbinsall - bins[pa];
        
        for(bin=0;bin<bins[pa];bin++)
        {
            freq = (MYREAL) results[numbins + bin];
            sumfreq += freq;
            //total = (MYREAL) bayes->trials[pa];
            value = bayes_hist_mid(bayes, pa, mini[pa], bin);
            fprintf(bayesfile,"%li %li %c %c %f %f %f %f %f\n", locus+1, pa+1, set50[numbins+bin], set95[numbins+bin], value,
                    results[numbins+bin] , freq, sumfreq, bayes->priors[numbins+bin]);
        }
        fprintf(bayesfile,"\n");
    }
}


void print_bayes_credibility(FILE *file, MYREAL *cred, long numpop)
{
    long pa;
    long numpop2 = numpop * numpop;
    for(pa=0; pa < numpop; pa++)
        fprintf(file,"#Theta lower=%f upper=%f\n",cred[pa], cred[pa+ numpop2]);
    for(pa=numpop; pa < numpop2; pa++)
        fprintf(file,"#Migration lower=%f upper=%f\n",cred[pa], cred[pa+ numpop2]);
}

long number_replicates(world_fmt *world)
{
    long repmax = 1;
    if (world->options->replicate)
    {
        if (world->options->replicatenum == 0)
            repmax = world->options->lchains;
        else
            repmax = world->options->replicatenum;
    }
    else
        repmax = 1;
    return repmax;
}
long number_replicates2(option_fmt *options)
{
    long repmax = 1;
    if (options->replicate)
    {
        if (options->replicatenum == 0)
            repmax = options->lchains;
        else
            repmax = options->replicatenum;
    }
    else
        repmax = 1;
    return repmax;
}

//
// print header for complete (raw) parameter outfile (options->bayesmdimfilename)
// Header uses shell script escapes
// # Migrate MIGRATEVERSION (Peter Beerli, (c) 2008)
// # Raw results from Bayesian inference: these values can be used to generate
// # joint posterior distribution of any parameter combination
// # and also used for TRACER results [splitting utility may be needed]
#ifdef ZNZ
void print_bayes_mdimfileheader(znzFile file, long interval, world_fmt* world, data_fmt *data)
#else
void print_bayes_mdimfileheader(FILE *file, long interval, world_fmt* world, data_fmt *data)
#endif
{
#ifdef MPI
#ifdef PARALIO
    MPI_Status status;
#endif
#endif
    long i;
    long pa;
    long pa0;
    long pop;
    long frompop;
    long topop;
    long repmax;
    long numpop = world->numpop;
    long numpop2 = world->numpop2;
    long specstart = numpop2 + world->bayes->mu;
    long numparam = world->numparam; //specstart + 2 * world->species_model_size;
    boolean *visited;
    bayes_fmt *bayes = world->bayes;
    long bufsize = 0;
    long allocbufsize = LONGLINESIZE;
    char *buf = (char *) mycalloc(allocbufsize,sizeof(char)); //this should be plenty for the header (currently 10^4 characters)
    bufsize = mysnprintf(buf,LINESIZE,"# Migrate %s (Peter Beerli, (c) 2025)\n", MIGRATEVERSION);
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# Raw results from Bayesian inference: these values can be used to generate\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# joint posterior distribution of any parameter combination\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# Writing information on parameters (Thetas, M or xNm, growth, ml-alpha)\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# every %li recorded sample(s) = every %li steps\n", interval, interval * world->options->lincr);
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# \n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "Steps");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "Locus");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "Replicates");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "log(Posterior)");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "log(prob(D|G))");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "log(prob(G|Model))");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "log(prob(Model))");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "Sum of time intervals on G");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# --  %s\n", "Total tree length of G");
    print_param_order(&buf, &bufsize, &allocbufsize, world);
    
    //if(world->bayes->mu)
    //    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# %li  %s\n",  world->numpop2+1, "Rate");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# \n");
    print_marginal_order(buf, &bufsize, world);
    repmax = number_replicates(world);
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# \n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ ------------------------------------------------------------------ \n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ begin  [do not change this content]\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ Model=%s\n",world->options->custm);
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ Mode2=%s\n",world->options->custm2);
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ %li %li %li %li %li %i\n",world->loci, world->numpop,
                       world->numpop2, (long) world->options->replicate, repmax, (int) world->options->usem);
    for (pop = 0; pop < numpop; pop++)
    {
        bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ %s\n",data->popnames[pop]);
    }
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ end\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"#$ ------------------------------------------------------------------ \n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# \n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# remove the lines above and including @@@@@, this allows to use\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# Tracer (http://tree.bio.ed.ac.uk/software/tracer/) to inspect\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# this file. But be aware that the Tracer program (October 2006)\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# only works with single-locus, single-replicate files\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# The migrate contribution folder contains a command line utility written\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# in PERL to split the file for Tracer, its name is mba\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"# @@@@@@@@\n");
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"Steps\tLocus\tReplicate\tlnPost\tlnDataL\tlnPrbGParam\tlnPrior\ttreeintervals\ttreelength");
    
    visited = (boolean*) mycalloc(numpop2,sizeof(boolean));
    for(pa0=0;pa0<numpop2;pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
        else
        {
            if(visited[pa]==TRUE)
                continue;
            else
                visited[pa]=TRUE;
        }
        if(pa < numpop)
        {
            bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li", "Theta",pa+1);
        }
        else
        {
            m2mm(pa,numpop,&frompop,&topop);
            bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li_%li",
                               (migration_is_M(world, pa) ? "M" : "xNm"), frompop+1, topop+1);
        }
    }
    if(bayes->mu)
    {
        bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s", "murate");
    }
    for(pa0=specstart; pa0 < world->numparamcumvec[SPLITSTDPRIOR]; pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
	species_fmt * s = get_which_species_model(pa,world->species_model,world->species_model_size);
        frompop = s->from;
        topop = s->to;
	if (pa == s->paramindex_mu)
	  bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li_%li","D", frompop+1, topop+1);
	else
	  bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li_%li","S", frompop+1, topop+1);
    }
    if (world->has_growth)
      {
	for(i=0;i<world->grownum;i++)
	  {
	    long d = i;
	    while ( d < world->options->growpops_numalloc && world->options->growpops[d]==0)
	      d++;			
	    bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li","Growth", d+1);
	  }
    }
    if (world->has_mlalpha && world->tri_mlalpha != FIXED)
      {
	for(i=0;i<world->mlalphanum;i++)
	  {
	    long d = i;
	    while ( d < world->options->mlalphapops_numalloc && world->options->mlalphapops[d]==0)
	      d++;			
	    bufsize += mysnprintf(buf+bufsize,LINESIZE,"\t%s_%li","ML-alpha", i+1);
	  }
    }
    /* same columns as print_marginal_like(): the heated chains' values and
       the thermodynamic estimate only with heating (without heating the
       header named one column too many, so every later column was
       labelled one to the left) */
    if(world->options->heating)
      {
        for(i=0;i<world->options->heated_chains;i++)
          bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tmL_%f", world->options->heat[i]);
        bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tmL_thermo");
      }
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tmL_harmonic");
#ifdef STEPPINGSTONE
    for(i=0;i<world->options->heated_chains;i++)
        bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tss_%f", world->options->heat[i]);
    if(world->options->heated_chains>1)
        bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tss_t");
#endif
    if (world->options->skyline_param)
      {   /* skyline_param_record(): segment boundaries, then the multipliers */
        long s, k, from, to;
        const long te = world->timeelements;
        if (bufsize + (te + te * world->numpop2) * 40 + 64 > allocbufsize)
          {
            allocbufsize = bufsize + (te + te * world->numpop2) * 40 + 64;
            buf = (char *) myrealloc(buf, (size_t) allocbufsize * sizeof(char));
          }
        for (s = 0; s < te; s++)
          bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tSkyTime_%li", s);
        for (s = 0; s < te; s++)
          for (k = 0; k < world->numpop2; k++)
            {
              if (k < world->numpop)
                bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tSky_Theta_%li[%li]", k+1, s+1);
              else
                {
                  m2mm(k, world->numpop, &from, &to);
                  bufsize += mysnprintf(buf+bufsize,LINESIZE,"\tSky_M_%li_%li[%li]", from+1, to+1, s+1);
                }
            }
      }
    bufsize += mysnprintf(buf+bufsize,LINESIZE,"\n");
    
#ifdef MPI
#ifdef PARALIO
    //wrapper function [see migrate_mpi.c]
    //fprintf(stdout,"%i>%li %li\n@@%s@@\n\n",myID,bufsize, strlen(buf),buf);
    mpi_mdim_send(&world->mpi_bayesmdimfile,buf,bufsize);
#else
#ifdef ZNZ
    znzprintf(file,"%s",buf);
#else
    fprintf(file,"%s",buf);
#endif
#endif
#else
#ifdef ZNZ
    znzprintf(file,"%s",buf);
#else
    fprintf(file,"%s",buf);
#endif
#endif
    
    myfree(visited);
    myfree(buf);
}

//
// finds the mode of the results histogram
// fills the bayes->histogram[locus].modes
void     find_bayes_mode(world_fmt *world, long locus, long numparam)
{
  bayes_fmt *bayes = world->bayes;
    long bin;
    long j;
    long jj;
    long numbin=0;
    long pa0, pa;
    long *bins = bayes->histogram[locus].bins;
    
    MYREAL tmp;
    MYREAL *modes = bayes->histogram[locus].modes;
    MYREAL *mini = bayes->histogram[locus].minima;
    double *results = bayes->histogram[locus].results;
    
    for(pa0=0; pa0 < numparam; pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
	numbin = 0;// DEBUG/CHECK  THIS
        for(j=0; j < pa; j++)
        {
            if(shortcut(j,world,&jj))
            {
                continue;
            }
            numbin += bins[jj];
        }
        tmp = 0.;
        for(bin=0;bin<bins[pa]; bin++)
        {
            if (tmp < (double) results[numbin + bin])
            {
                tmp = (double) results[numbin+bin];
                modes[pa] = bayes_hist_lower(bayes, pa, mini[pa], bin);
            }
        }
        //      numbin += bins[pa];
    }
}


//
// moving average smoothing
// a window of size 2*el + 1 is averaged and replaces the central value
// the array with the values is prepended with el zeros and also appended with el zeros,
// and the output replaces the input array,
// this methods uses an Epanechnikov kernel [k(x) = 3/4 (1-x^2) for -1<=x<=1
// my method assumes a boundary with boolean 'boundary' on the left,
// if this is set to TRUE then the data will be duplicated, reversed and attached to the
// left before run, return will be only the second half
void bayes_smooth(double *x, long xelem, long el, boolean lastfirst, boolean boundary)
{
    double d;
    double dd;
    double xsum;
    double *xn;
    double *xx;
    double *weight;
    double total;
    double totalx=0.;
    double totalxsum = 0.;
    long nxelem;
    long i, j, jj, w;
    long el2 = 2 * el + 1;
    // boundary code
    if (boundary)
      {
	nxelem = 2 * xelem;
	xn =  (double *) mycalloc(nxelem, sizeof(double));
	memcpy(xn+xelem, x, sizeof(double) * (size_t) xelem);
	for(i=1;i<xelem;i++)
	  {
	    xn[xelem-i] = x[i];
	  }
      }
    else
      {
	nxelem = xelem;
	xn = x;
      }
    // end boundary preparation
    weight = (double *) mycalloc(el2, sizeof(double));
    if(xelem==0)
        return;
    xx = (double *) mycalloc((1 + el2 + nxelem),sizeof(double));
    
    memcpy(xx+el, xn, sizeof(double) * (size_t) nxelem);
    if(lastfirst)
    {
        for(i=0; i < el; i++)
        {
            xx[i] = xx[el];
            xx[i+nxelem] = xx[nxelem-1];
        }
    }
    weight[el] = 0.75;
    total = 1.;
    d =  (2.0/(el2-1.));
    for(j = el+1; j < el2; j++)
    {
        dd = (-1.0 + d*j);
        dd *= dd;
        weight[j] =  0.75 * (1.0 - dd);
        total += 2 * weight[j];
    }
    //    printf("weight=%f\n",total);
    weight[el] /= total;
    
    for(j=el+1, jj = el-1; j < el2; j++, jj--)
    {
        weight[j] /= total;
        weight[jj] = weight[j];
    }
    
    for(i=el; i < nxelem + el; i++)
    {
        xsum = 0.;
        for(j=i - el, w=0; j < i + el + 1; j++, w++)
            xsum += xx[j] * weight[w];
        totalxsum += xsum;
        totalx += xn[i-el];
        //fprintf(stdout,"%20.20f %20.20f\n",x[i-el], xsum);
        xn[i-el] = xsum;
        //nx[i-el] = xsum/el2;
    }
    //    fprintf(stdout,"%20.20f %20.20f\n",totalx, totalxsum);
    if(totalxsum>0.0)
        totalx /= totalxsum;
    else
    {
        myfree(xx);
        myfree(weight);
        return;
    }
    for(i=0; i < nxelem; i++)
    {
        xn[i] *= totalx;
        //fprintf(stdout,"%20.20f\n",x[i]);
    }
    if(boundary)
      {
	memcpy(x, xn+xelem, sizeof(double) * (size_t) xelem);
	myfree(xn);
      }
    myfree(xx);
    myfree(weight);
}

//
// find the credibility set by using the Highest Posterior Probability Density(HPD) and the standard point
// descriptors. the statistics are filled into the statistics part of the bayes structure (datastore)
/// shortest run of contiguous bins [*lo, *hi] of x[0..n-1] whose mass is at
/// least target (two pointers; the first one wins ties)
/* shortest run of contiguous bins with mass >= target; with bin edges
   (n+1 values, log bins) "shortest" is measured in parameter units */
static void shortest_interval(const double *x, long n, double target, const double *edge,
                              long *lo, long *hi)
{
  long i = 0, j;
  double sum = 0.0;
  *lo = 0;
  *hi = n > 0 ? n - 1 : 0;
  for (j = 0; j < n; j++)
    {
      sum += x[j];
      while (i < j && sum - x[i] >= target)
        sum -= x[i++];
      if (sum >= target
          && (edge == NULL ? (j - i < *hi - *lo) : (edge[j + 1] - edge[i] < edge[*hi + 1] - edge[*lo])))
        {
          *lo = i;
          *hi = j;
        }
    }
}

/* half-width (in bins) of the smoothing kernel of calc_hpd_credibility():
   Silverman's rule for the Epanechnikov kernel (2.34 sigma n^-1/5, sigma the
   smaller of sd and IQR/1.34 of the histogram, in bins), at least 2 and at
   most the former fixed width max(5, sqrt(bins)). The fixed width alone was
   wider than narrow posteriors (38 bins = Theta 0.13 for a prior up to 5);
   mirrored at the lower bound, it put the mode in the first bin and the HPD
   lower limits at 0. */
static long smooth_halfwidth(const double *x, long n, long nsamples)
{
  long i;
  long el;
  long cap = (long) MAX(5.0, sqrt((double) n));
  double sum = 0.0, mean = 0.0, var = 0.0, cum = 0.0;
  double q25 = -1.0, q75 = -1.0, sigma, h;
  for (i = 0; i < n; i++)
    {
      sum += x[i];
      mean += x[i] * (double) i;
    }
  if (sum <= 0.0 || nsamples < 2)
    return cap;
  mean /= sum;
  for (i = 0; i < n; i++)
    {
      var += x[i] * ((double) i - mean) * ((double) i - mean);
      cum += x[i] / sum;
      if (q25 < 0.0 && cum >= 0.25)
        q25 = (double) i;
      if (q75 < 0.0 && cum >= 0.75)
        q75 = (double) i;
    }
  sigma = sqrt(var / sum);
  if (q75 > q25 && (q75 - q25) / 1.34 < sigma)
    sigma = (q75 - q25) / 1.34;
  h = 2.34 * sigma * pow((double) nsamples, -0.2);
  el = (long) ceil(h);
  if (el < 2)
    el = 2;
  return el < cap ? el : cap;
}

void calc_hpd_credibility(world_fmt *world,long locus, long numpop2, long numparam)
{
  (void) numpop2;
    const MYREAL alpha95 = 0.95;
    const MYREAL alpha50 = 0.50;
    bayes_fmt *bayes = world->bayes;
    //long j;
    long li;
    long pa0, pa;
    long rpa; // the many locus-rates are using only a single rate prior and recording (per locus)
    // and we need to distinguish here
    
    long numbins=0;
    long numbinsall = 0;
    long locmedian;
    
    pair *parts; // pairs of doubles
    long csum = 0;
    boolean *smoothy=NULL;
    
    MYREAL biggestcolumn;
    MYREAL total;
    MYREAL total1;
    MYREAL total2;
    MYREAL cdf;
    MYREAL cutoff95;
    MYREAL cutoff50;
    long lo50, hi50, lo95, hi95;
    MYREAL delta;
    MYREAL tmp;
    
    MYREAL * mini;
    MYREAL * maxi;
    double *results;
    double *results2;
    long *bins;
    MYREAL *modes;
    MYREAL *medians;
    MYREAL *cred50;
    MYREAL *cred95;
    char *set50;
    char *set95;
    //double xvals[3];
    bins = bayes->histogram[locus].bins;
    modes = bayes->histogram[locus].modes;
    medians = bayes->histogram[locus].medians;
    mini =  bayes->histogram[locus].minima;
    maxi =  bayes->histogram[locus].maxima;
    cred50 =  bayes->histogram[locus].cred50l;
    cred95 =  bayes->histogram[locus].cred95l;
    set50 =  bayes->histogram[locus].set50;
    set95 =  bayes->histogram[locus].set95;
    results =  bayes->histogram[locus].results;
    if (bayes->histogram[locus].results2 == NULL)
    {
      bayes->histogram[locus].results2 = (double *) mymalloc(sizeof(double) * (size_t) bayes->histogram[locus].binsum);
      memcpy(bayes->histogram[locus].results2,bayes->histogram[locus].results,sizeof(double)* (size_t) bayes->histogram[locus].binsum);
    }
    else
    {
      myfree(bayes->histogram[locus].results2);
      bayes->histogram[locus].results2 = (double *) mymalloc(sizeof(double) * (size_t) bayes->histogram[locus].binsum);
      memcpy(bayes->histogram[locus].results2,bayes->histogram[locus].results,sizeof(double)* (size_t) bayes->histogram[locus].binsum);
    }
    results2 =  bayes->histogram[locus].results2;
    //smoothy = (boolean *) mycalloc(numparam, sizeof(boolean));
    if(bayes->histogram[locus].smoothed == NULL)
        bayes->histogram[locus].smoothed = (boolean *) mycalloc(numparam, sizeof(boolean));
    smoothy = bayes->histogram[locus].smoothed;
    for(pa0=0; pa0 < numparam; pa0++)
    {
        if(shortcut(pa0,world,&pa))
        {
            continue;
        }
        
        // so that we can check whether the bins got smoothed already or not
        smoothy[pa0] = FALSE;
        
        rpa = pa;
        
        if(csum<bins[rpa])
            csum = bins[rpa];
    }
    parts = (pair *) mycalloc(csum, sizeof(pair));
    
    for(pa0=0; pa0 < numparam; pa0++)
    {
        if(shortcut(pa0,world,&pa)) //1229|| (pa0<numpop2 && bayes->custm2[pa0]=='d'))
        {
            continue;
        }
        if(pa<pa0)
            continue;
        
        rpa = pa;
        
        numbinsall += bins[rpa];
        numbins = numbinsall - bins[rpa];
        
        delta = bayes->deltahist[rpa];//(maxi[rpa] - mini[rpa]) / bins[rpa];
        //printf("%i> pa=%li delta = %f",myID, pa, delta);
        parts = (pair *) memset(parts,0,(size_t) csum * sizeof(pair));
        
        //
        // calculate the total and then the average
        //total = 0.;
        biggestcolumn = 0.;
        locmedian = 0;
        //
        // smooth the results before we calculate means etc
        if(!smoothy[rpa])
        {
            //	  bayes_smooth(results+numbins,bins[pa], bins[pa]/50);
            //bayes_smooth(results+numbins,bins[rpa], MAX(5.0,bins[rpa]/50.0),FALSE);
	    //if(locus!=world->loci)
	    //kernel_smooth(results+numbins, bins[rpa], results+numbins, bins[rpa], (long) (sqrt(world->options->lsteps)), mini[rpa], maxi[rpa]);
	    // boundary=TRUE mirrors the histogram at the lower prior bound before
	    // smoothing. With boundary=FALSE the pad region of the work array is
	    // left at zero (mycalloc), so the moving average blended real density
	    // with zeros and dragged the histogram down over the first ~el bins --
	    // an artificial ramp exactly where priors with mass at the lower bound
	    // (uniform from 0, exponential) carry their density.
	    bayes_smooth(results+numbins,bins[rpa],
			 smooth_halfwidth(results+numbins, bins[rpa], world->options->lsteps),FALSE,TRUE);
#ifdef DEBUG
	  printf("%i> after bayes_smooth: bins[%li]=%li (%li)\n",myID, rpa,bins[rpa], (long) (sqrt(world->options->lsteps)));
#endif
            smoothy[rpa] = TRUE;
        }
        total1 = 0.0;
	total2 = 0.0;
        for(li=0;li<bins[rpa]; li++)
        {
            tmp = (double) results[numbins + li];
            total1 += tmp;//* delta;
            total2 += (double) results2[numbins + li];//* delta;
        }
        total=0.0;
	double tmp2=0.0;
	double total22=0.0;
        for(li=0;li<bins[rpa]; li++)
        {
            //@@@@@@@@@@
            results[numbins + li] /= (double) total1;
            results2[numbins + li] /= (double) total2;
            tmp = (double) results[numbins + li];
            tmp2 = (double) results2[numbins + li];
            /* sort by density (mass / bin width): with log bins the widths differ */
            parts[li][1] = tmp / bayes_hist_width(bayes, rpa, mini[rpa], li);
            total += tmp;
	    total22 += tmp2;
            parts[li][0] = (double) li;
            // NOTE: locmedian holds the MODE bin, not the median bin.
            // The former "&& li>1" excluded bins 0 and 1 from ever being the
            // mode, which misplaces the mode for any posterior that peaks at
            // its lower boundary (e.g. an exponential prior on M, whose mode
            // is 0) and then anchors the HPD walk below at the wrong bin.
            if(parts[li][1] > biggestcolumn)
            {
                biggestcolumn = parts[li][1];
                locmedian = li;
            }
        }
#ifdef DEBUG 
	printf("%i> locus=%li pa=%li sum(result,result2)=%f,%f\n",myID, locus, rpa, total, total22);
#endif
        //
        // mode is the value with largest column
        modes[pa] = bayes_hist_mid(bayes, rpa, mini[rpa], locmedian);
        //
        // median is at 0.5 of the cumulative probability distribution
        li = 0;
        tmp = 0;
        /* from the unsmoothed histogram: smoothing near a bound moves mass;
           li ends one past the bin where the cumulative mass reaches 0.5 */
        while(tmp < total22/2  && li < bins[rpa]-1)
        {
            tmp += results2[numbins + li];
            li++;
        }
        medians[pa] = bayes_hist_mid(bayes, rpa, mini[rpa], li > 0 && tmp >= total22/2 ? li - 1 : li);
        //
        // sort parts using the histogram y-axis for easy finding of quantiles
        paired_qsort2(parts, bins[rpa]);
        
        // find HPD crediblity intervals for 50% and 95% credibility intervals
        // for 50% intervals, starting from the highest value (mode) and moving down
        // until the cumulative sum / total is >=0.5
        cdf = 0.;
        li = bins[rpa];
        while(cdf < alpha50 && li>0)
        {
            li--;
            cdf += results[numbins + (long) parts[li][0]] /total;
        }
        cutoff50 = parts[li][1]; // a lower density is outside the 50% credibility set
#ifdef DEBUG
	printf("pa=%li c50=%f\n",rpa,cutoff50);
#endif
        // or 95% interval
        while(cdf < alpha95 && li>0)
        {
            li--;
            cdf += results[numbins + (long) parts[li][0]] /total;
        }
        cutoff95 = parts[li][1]; // a lower density is outside the 95% credibility set
#ifdef DEBUG
	printf("pa=%li c95=%f\n",rpa,cutoff95);
#endif
        
        // fill the credibility sets (are printed into Bayesfile
        for(li=numbins;li<numbins + bins[rpa]; li++)
        {
            const double dens = results[li] / bayes_hist_width(bayes, rpa, mini[rpa], li - numbins);
            if(dens < cutoff95)
            {
                set50[li] = '0';
                set95[li] = '0';
            }
            else
            {
                set95[li] = '1';
                if(dens < cutoff50)
                    set50[li] = '0';
                else
                    set50[li] = '1';
            }
        }
        // fill the innermost 50% levels, smooth over adjacent bins
        //
        // Reported bounds: the shortest run of contiguous bins holding at least
        // 50% / 95% of the mass (fixed 2026-10-02). These used to be the run
        // of set50/set95 bins around the mode; for broad, flat or noisy
        // posteriors the HPD set breaks into pieces and that run held far
        // less than the nominal mass (a uniform posterior on [0,200] got
        // "95%" intervals 55-148 wide, and growth undercovered in calibration
        // tests). For a unimodal posterior both agree. The set itself
        // (set50/set95, used for plotting) is unchanged.
        /* the unsmoothed histogram: the interval is a mass criterion and
           needs no smoothing, which smears mass down to the prior bound */
        {
          double *edge = NULL;
          if (bayes->logbin[rpa] > 0.0)
            {
              edge = (double *) mycalloc ((size_t) (bins[rpa] + 1), sizeof (double));
              for (li = 0; li <= bins[rpa]; li++)
                edge[li] = bayes_hist_lower(bayes, rpa, mini[rpa], li);
            }
          shortest_interval(results2 + numbins, bins[rpa], total22 * alpha50, edge, &lo50, &hi50);
          shortest_interval(results2 + numbins, bins[rpa], total22 * alpha95, edge, &lo95, &hi95);
          myfree (edge);
        }
        (void) delta;
        cred50[pa] = bayes_hist_lower(bayes, rpa, mini[rpa], lo50);
        cred50[pa + numparam] = bayes_hist_lower(bayes, rpa, mini[rpa], hi50 + 1);
        cred95[pa] = bayes_hist_lower(bayes, rpa, mini[rpa], lo95);
        cred95[pa + numparam] = bayes_hist_lower(bayes, rpa, mini[rpa], hi95 + 1);
#ifdef DEBUG
	printf("pa=%li cred50=%f..%f [%li]\n",rpa,cred50[pa],cred50[pa+numparam],numparam);
	printf("pa=%li cred95=%f..%f [%li]\n",rpa,cred95[pa],cred95[pa+numparam],numparam);
#endif

    }
    myfree(parts);
    myfree(smoothy);
    /* smoothy is bayes->histogram[locus].smoothed: clear it, else a later
       call (or bayes_free()) uses or frees the released block again */
    bayes->histogram[locus].smoothed = NULL;
}
//
// combines over loci
/* log kernel density of one locus histogram (masses per bin, n bins) on its
   own bins, for the All row (product of the per-locus marginals): Gaussian
   kernel in bin units (log x for log bins), reflected at both bounds,
   Silverman bandwidth from nsamples. Log-sum-exp keeps the tails finite, so
   a bin a locus left empty still gets that locus' (small) density instead of
   being skipped. Beyond 8 bandwidths only the nearest filled bins count. */
static void all_log_kde(const double *m, long n, long nsamples, double *out)
{
  long i, j, first = -1, last = -1;
  double sum = 0.0, mean = 0.0, var = 0.0, cum = 0.0, q25 = -1.0, q75 = -1.0, sigma, h;
  for (i = 0; i < n; i++)
    if (m[i] > 0.0)
      {
        sum += m[i];
        mean += m[i] * (double) i;
        if (first < 0)
          first = i;
        last = i;
      }
  if (sum <= 0.0)
    {
      for (i = 0; i < n; i++)
        out[i] = (double) -HUGE;
      return;
    }
  mean /= sum;
  for (i = 0; i < n; i++)
    {
      var += m[i] * ((double) i - mean) * ((double) i - mean);
      cum += m[i] / sum;
      if (q25 < 0.0 && cum >= 0.25)
        q25 = (double) i;
      if (q75 < 0.0 && cum >= 0.75)
        q75 = (double) i;
    }
  sigma = sqrt(var / sum);
  if (q75 > q25 && (q75 - q25) / 1.34 < sigma)
    sigma = (q75 - q25) / 1.34;
  h = 1.06 * sigma * pow((double) (nsamples > 1 ? nsamples : 2), -0.2);
  if (h < 1.0)
    h = 1.0;
  const double win = 8.0 * h, c = -log(h * sqrt(2.0 * PI) * sum);
  for (i = 0; i < n; i++)
    {
      const double x = (double) i;
      double mx = (double) -HUGE, acc = 0.0;
      long lo = (long) floor(x - win), hi = (long) ceil(x + win);
      int pass;
      for (pass = 0; pass < 2; pass++)   /* pass 0: max of the log terms, pass 1: sum */
        for (j = first; j <= last; j++)
          {
            if (m[j] <= 0.0)
              continue;
            const double cj[3] = { (double) j, -1.0 - (double) j, 2.0 * (double) n - 1.0 - (double) j };
            int r;
            for (r = 0; r < 3; r++)
              {
                const double d = (x - cj[r]) / h;
                if (cj[r] < (double) lo || cj[r] > (double) hi)
                  continue;
                const double t = log(m[j]) - 0.5 * d * d;
                if (pass == 0)
                  {
                    if (t > mx)
                      mx = t;
                  }
                else
                  acc += exp(t - mx);
              }
          }
      if (mx > (double) -HUGE)
        out[i] = mx + log(acc) + c;
      else
        {   /* far from every filled bin: the nearest filled bins dominate */
          long jn = x < (double) first ? first : last, k;
          for (k = first; k <= last; k++)
            if (m[k] > 0.0 && fabs(x - (double) k) < fabs(x - (double) jn))
              jn = k;
          const double d = (x - (double) jn) / h;
          out[i] = log(m[jn]) - 0.5 * d * d + c;
        }
    }
}

void bayes_combine_loci(world_fmt * world)
{
  const long loci    = world->loci;
  const long numpop2 = world->numpop2;
  //const long np      = numpop2 + world->bayes->mu + 2 * world->species_model_size;
  const long np2     = world->numparam;
  long    targetstartbin;
  long    locus;
  long    pa0;
  long    pa=0;
  long    sourcebin;
  long sourcesumbin;
  long targetsumbin;
  long    bin;
  long    *bins;
  MYREAL  v;
  MYREAL  count;
  MYREAL  sumprob;
  MYREAL  *maxvala;
  MYREAL  *maxvalaloc;
  MYREAL  total;
  MYREAL  *priors;
  bayes_fmt * bayes = world->bayes;
  // records whether a cell in the all-loci histogram was filled or not
  char    *touched;
  
  // source is the locus histogram, already filled in by the locus workers or then by the locus loop
  bayeshistogram_fmt * source = NULL;
  // target is the summary over all loci
  bayeshistogram_fmt *target = &bayes->histogram[world->loci];
  //@Dec16/15 float    *results;
  double    *results;
  MYREAL   *minima;
  boolean  *visited;
  MYREAL   *mini;
  MYREAL   *maxi;
  MYREAL   *adjmaxi;
  MYREAL   w;// width of bin
  MYREAL   logw; //log width of bins
  long tts;
  //MYREAL   countsum;
  long     *counts;
  MYREAL   *locusweight = world->data->locusweight;
  MYREAL   allpriortotal;
  // allocation of space for maximal values for parameters
  doublevec1d(&maxvala, np2);
  doublevec1d(&maxvalaloc, np2);
  visited = (boolean *) mycalloc(np2,sizeof(boolean));
  // Not every locus is filling all bins in the posterior
  // counts keeps track of the number of loci that are used per bin
  counts = (long *) mycalloc(bayes->histogram[world->loci].binsum,sizeof(long));
  //
  // set the target ('sum' over all loci) minima and maxima
  for(pa0=0;pa0<np2; pa0++)
    {
      bayes->histogram[loci].minima[pa0] = MYREAL_MAX;
      bayes->histogram[loci].maxima[pa0] = -MYREAL_MAX;
    }
  //
  // calculate the number of used loci (under some option invariants are skipped)
  // and adjust the min/max for the working loci
  for(locus=0;locus<world->loci; locus++)
    {
      if(world->data->skiploci[locus])
        {
	  continue;
        }
      mini =  world->bayes->histogram[locus].minima;
      maxi =  world->bayes->histogram[locus].maxima;
      adjmaxi =  world->bayes->histogram[locus].adjmaxima;
      
      find_bayes_min_max(world, &mini, &maxi, &adjmaxi);
      adjust_bayes_min_max(world,&mini,
			   &maxi,
			   &bayes->histogram[loci].minima,
			   &bayes->histogram[loci].maxima);
    }
  // allocation of all-loci-histogram table into results, and for the 50% and 95% credibility sets
  adjust_bayes_bins(world, world->loci);
  bins = target->bins;
  results = (double *) mycalloc((size_t) (1+bayes->histogram[loci].binsum), sizeof(double));
  minima = target->minima;
  // records whether a cell in the all-loci histogram was filled or not
  touched = (char *) mycalloc((size_t) (1 + bayes->histogram[loci].binsum), sizeof(char));
  // record prior
  priors = (MYREAL *) mycalloc((size_t) (1+bayes->histogram[loci].binsum), sizeof(MYREAL));
  /* log prior mass per bin for the per-locus likelihoods (per parameter, recomputed if a locus has other minima) */
  double *lpc = (double *) mycalloc((size_t) (1+bayes->histogram[loci].binsum), sizeof(double));
  boolean *lpc_set = (boolean *) mycalloc((size_t) (np2 + 1), sizeof(boolean));
  double *lpc_min = (double *) mycalloc((size_t) (np2 + 1), sizeof(double));
  memset(touched,' ', (size_t) bayes->histogram[world->loci].binsum * sizeof(char));
  // combine previous results into target->results
  // over all loci
  // ln mL = ln K * Sum ln mL_i
  // ln K = Prod_param Sum_bins Exp[ln(dx) + ln p(param,bin)*(1-loci) + Sum_loci ln posterior(param,bin, locus)]
  //             1.         2.   3.    7.        4.                          5.             6.
  // Kahan sum error compensation
  // [wikipedia 01-05-2016]
  // sum is results[i]
  // temp variables: y,t
  // compensation for lost low-order bits
  //@ double * kahan_c = (double *) mycalloc(bayes->histogram[world->loci].binsum, sizeof(double));
  //FILE * gugu = fopen("gugus","w");
  for(locus=0;locus<loci; locus++)
    {
      if(world->data->skiploci[locus])
	continue;
      sourcesumbin = 0;
      targetsumbin = 0; //records the already worked on samples
      source = &bayes->histogram[locus];
      memset(visited,0,sizeof(boolean)*(size_t) np2);
      // over all parameters
      for(pa0=0;pa0<np2;pa0++)
	{
	  if(shortcut(pa0,world,&pa))
	    {
	    continue;
	    }
	  if(visited[pa]==TRUE)
	    continue;
	  visited[pa] = TRUE;
	  //w = world->bayes->deltahist[pa];
	  maxvala[pa] = (double) -HUGE;
	  // set the start bin for the target
	  // this is safeguarding against different min max per locus
	  targetstartbin = 0;//(long) ((source->minima[pa] - minima[pa]) / w);
	  if(source->results2 != NULL)
            {
	      //      countsum=0.0;
	      tts = targetsumbin + targetstartbin;
	      //const long otts = tts;
	      const long sourcebins = source->bins[pa] + sourcesumbin;
#ifdef DEBUG
	      printf("@#$ %li $$ %li %li $$ ",locus, source->bins[pa], tts);
#endif
	      {
		/* each locus enters with its likelihood, smoothed: the kernel
		   density of the counts divided by the prior mass of their bin,
		   times the prior again, normalized to a posterior mass. A kernel
		   density of the counts themselves stays finite at a bound where
		   the prior vanishes (Gamma with alpha > 1), and the division by
		   prior^(loci-1) below then piled All up at that bound */
		const long nb = source->bins[pa];
		const long t0 = tts;
		double *lk = (double *) mycalloc((size_t) (nb + 1), sizeof(double));
		double *mw = (double *) mycalloc((size_t) (nb + 1), sizeof(double));
		double lpmax = (double) -HUGE, norm = (double) -HUGE;
		long j;
		if (!lpc_set[pa] || lpc_min[pa] != source->minima[pa])
		  {
		    for (j = 0; j < nb; j++)
		      {
			const double v = bayes_hist_mid(world->bayes, pa, source->minima[pa], j);
			const double lp = log(bayes_hist_width(world->bayes, pa, source->minima[pa], j)) + scaling_prior(world, pa, v);
			lpc[t0 + j] = (lp > (double) -HUGE && isfinite(lp)) ? lp : (double) -HUGE;
		      }
		    lpc_set[pa] = TRUE;
		    lpc_min[pa] = source->minima[pa];
		  }
		for (j = 0; j < nb; j++)
		  if (lpc[t0 + j] > lpmax)
		    lpmax = lpc[t0 + j];
		for (j = 0; j < nb; j++)
		  mw[j] = (lpc[t0 + j] > (double) -HUGE && source->results2[sourcesumbin + j] > 0.0)
		    ? source->results2[sourcesumbin + j] * exp(lpmax - lpc[t0 + j]) : 0.0;
		all_log_kde(mw, nb, world->options->lsteps, lk);
		for (j = 0; j < nb; j++)
		  {
		    lk[j] = (lk[j] > (double) -HUGE && lpc[t0 + j] > (double) -HUGE) ? lk[j] + lpc[t0 + j] : (double) -HUGE;
		    if (lk[j] > (double) -HUGE)
		      norm = (norm > lk[j]) ? norm + log1p(exp(lk[j] - norm)) : lk[j] + log1p(exp(norm - lk[j]));
		  }
		for(sourcebin=sourcesumbin; sourcebin < sourcebins; tts++, sourcebin++)
		  {
		    const double logcount = lk[sourcebin - sourcesumbin];
		    if (logcount <= (double) -HUGE || norm <= (double) -HUGE)
		      continue;   /* a locus without samples for this parameter */
		    touched[tts] = '1';
		    results[tts] += logcount - norm;
		    counts[tts] += 1;
		  }
		myfree(lk);
		myfree(mw);
	      }
                sourcesumbin += source->bins[pa];
                targetsumbin += target->bins[pa];
            }/**source!=null**/
        }/**parameter**/
    }/**loci**/
    // then
    // adjust the total and use the overflow safeguard
    targetsumbin = 0;
  memset(visited,0,sizeof(boolean)* (size_t) np2);
  for(pa0 = 0; pa0 < np2; pa0++)
    {
      if(shortcut(pa0,world,&pa))
	{
	  continue;
	}
        if(visited[pa]==TRUE)
	  continue;
        visited[pa] = TRUE;
        w = world->bayes->deltahist[pa];
      logw = log(w); //7. ln(dx)
      if (world->bayes->logbin[pa] > 0.0)   /* the same constant as linear bins */
        logw = log((world->bayes->maxparam[pa] - world->bayes->minparam[pa]) / bins[pa]);
      for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
	{
	  v = bayes_hist_mid(world->bayes, pa, source->minima[pa], bin-targetsumbin);
	  //priors: log prior mass of the bin (density times its width)
	  priors[bin] = log(bayes_hist_width(world->bayes, pa, source->minima[pa], bin-targetsumbin))
	    + scaling_prior(world,pa,v); //calculate log prior for parameter
            if(touched[bin] == '1')
	      {
                // posteriors
	      if(counts[bin]==0)
		  {
		    results[bin] = (double) -HUGE;
		  }
	      if(results[bin] > maxvala[pa])
		maxvala[pa] = (MYREAL) results[bin];
	    }
	}
      allpriortotal=0.0;
	maxvala[pa]= (double) -HUGE;
	for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
	  {
	    if(touched[bin]=='1')
	    {
	      if (priors[bin] > (double) -HUGE && isfinite(priors[bin]))   /* outside the prior support: no mass */
		{
		  //if (counts[bin] != loci)
		  ///if (counts[bin] < loci/10)
		  ///  {
		  ///    touched[bin] = ' ';
		  ///  }
		  ///else
	      {
		    results[bin] += priors[bin] * (1.0 - counts[bin]);
		if(results[bin] > maxvala[pa])
		  maxvala[pa] = (MYREAL) results[bin];
		  }
	      }
	    else
	      {
		  touched[bin] = ' ';
		}
	    }
	  priors[bin] = exp(priors[bin]); //@Dec9/15//non-log the priors for print/plotting later
	  allpriortotal += priors[bin]; //@Dec9/15  checksum must total to 1.0
	}
	target->means[pa] = 0.;
	sumprob = 0.;
	for(bin=targetsumbin; bin < targetsumbin + bins[pa]; bin++)
	  {
	    if(touched[bin]=='1')
	      {
		double x = exp(results[bin] - maxvala[pa]);
	      results[bin] = /*(float)*/ x;
		sumprob += x;
	      }
	    else
	      {
		results[bin] = 0.;
	      }
	  }
	if(sumprob > 0.0)
	  {
	    //log the integral(SUMPROB) and adjust with the biggest value
	  /* results2 and the prior are masses per bin, so the sum is
	     already the integral; no log(bin width) */
	  bayes->scaling_factors[pa] = log(sumprob) + maxvala[pa];
	    
#ifdef DEBUG
	    printf("%i> scalingfactor[%li]=%f\n",myID, pa, bayes->scaling_factors[pa]);
#endif
	  }
	else
	  bayes->scaling_factors[pa] = (double) -HUGE;
	total = 0.0;
	for(bin=targetsumbin; bin < targetsumbin + target->bins[pa]; bin++)
	  {
	    if(touched[bin]=='1')
	      {
	      results[bin] /= /*(float)*/ (sumprob);//this takes care of the maxvala scaling
		total +=  results[bin];
	      target->means[pa] += results[bin] * bayes_hist_mid(world->bayes, pa, minima[pa], bin-targetsumbin);
	      }
	  }
	target->means[pa] /= total;
#ifdef DEBUG
	fprintf(stdout,"allpriortotal=%f total=%f sumprob=%f w=%f\n== end summary \n",allpriortotal,total, sumprob, w);
#endif
	targetsumbin += bins[pa];
    }
  long i;
  for (i=0; i<bayes->histogram[loci].binsum;i++)
    target->results[i] = results[i];
  // the joint multi-locus combination (joint_combine.c) replaces this
  // product of per-locus marginals for every model it handles; the product
  // is kept in histogram[loci + 1] and reported next to it ("All", "Joint")
  bayes->jointrow = FALSE;
  boolean jc_ok = jc_combine(world);
  jc_remove_files(world);   /* file mode: the rows are no longer needed */
  if (jc_ok)
    {
      bayeshistogram_fmt *old = &bayes->histogram[loci + 1];
      old->binsum = target->binsum;
      memcpy(old->bins, target->bins, sizeof(long) * (size_t) old->numparam);
      memcpy(old->datastore, target->datastore, sizeof(MYREAL) * (size_t) (11 * old->numparam));
      myfree(old->results);
      myfree(old->set95);
      old->results = (double *) mycalloc((size_t) (target->binsum + 1), sizeof(double));
      memcpy(old->results, target->results, sizeof(double) * (size_t) target->binsum);
      old->set95 = (char *) mycalloc((size_t) (target->binsum * 2 + 2), sizeof(char));
      old->set50 = old->set95 + target->binsum + 1;
      calc_hpd_credibility(world, loci + 1, world->numpop2, np2);
      bayes->jointrow = TRUE;
      jc_fill_histogram(world, target);
    }
    //covariance_summary(world);
    /// calculate the credibility intervals, histograms, means etc
  calc_hpd_credibility(world, loci, world->numpop2, np2);
  if (bayes->jointrow)
    joint_keep_flagged_all(world, loci);
    bayes->priors = priors; //save the priors
    myfree(lpc);
    myfree(lpc_set);
    myfree(lpc_min);
    myfree(touched);
  //myfree(kahan_c);
    myfree(maxvala);
    myfree(visited);
    myfree(counts);
}
////////////////////////////////////////////////////////////////////////////////

/* The Joint row reports the joint values of every parameter (kept in
   histogram[loci + 2]); a parameter the bootstrap guard flags (Joint*) is
   not to be trusted, so histogram[loci], which the figures and the other
   tables use, takes back the product of the per-locus marginals ("All",
   histogram[loci + 1]) for it. */
static void joint_keep_flagged_all(world_fmt *world, long loci)
{
  bayes_fmt *bayes = world->bayes;
  bayeshistogram_fmt *target = &bayes->histogram[loci];
  bayeshistogram_fmt *all = &bayes->histogram[loci + 1];
  bayeshistogram_fmt *jrow = &bayes->histogram[loci + 2];
  const long np = target->numparam;
  long p, b, nb = 0;
  memcpy(jrow->datastore, target->datastore, sizeof(MYREAL) * (size_t) (11 * np));
  for (p = 0; p < np; p++)
    {
      if (bayes->map[p][1] != INVALID && jc_param_flagged(world, p))
        {
          const size_t n = (size_t) target->bins[p];
          for (b = 0; b < 11; b++)
            target->datastore[b * np + p] = all->datastore[b * np + p];
          if (target->results != NULL && all->results != NULL)
            memcpy(target->results + nb, all->results + nb, sizeof(double) * n);
          if (target->results2 != NULL && all->results2 != NULL)
            memcpy(target->results2 + nb, all->results2 + nb, sizeof(double) * n);
          if (target->smoothed != NULL && all->smoothed != NULL)
            target->smoothed[p] = all->smoothed[p];
          if (target->set95 != NULL && all->set95 != NULL)
            {
              memcpy(target->set95 + nb, all->set95 + nb, n);
              memcpy(target->set50 + nb, all->set50 + nb, n);
            }
        }
      nb += target->bins[p];
    }
}

// calculates the HPC credibility set and also calculates the posterior singlelocus-histogram
void calculate_credibility_interval(world_fmt * world, long locus)
{
    MYREAL *mini;
    MYREAL *maxi;
    MYREAL *adjmaxi;
    //    long i;
    long np = world->numparam; //world->numpop2 + world->bayes->mu + 2 * world->species_model_size + world->grownum;
    
    mini =  world->bayes->histogram[locus].minima;
    maxi =  world->bayes->histogram[locus].maxima;
    adjmaxi =  world->bayes->histogram[locus].adjmaxima;
    
    find_bayes_min_max(world, &mini, &maxi, &adjmaxi);
    adjust_bayes_bins(world, locus);
    
    // construct histogram
    construct_locus_histogram(world, locus, mini, maxi, &world->bayes->histogram[locus].results);
    
    // calc_credibility
    calc_hpd_credibility(world, locus, world->numpop2, np);
}


/// 
/// sets parameters so that they represent an average, this allows to have multiple groups
/// with different 'averages'
void handle_averages(char representant, MYREAL newparam, long which, long numpop, char *custm2,  MYREAL * param)
{
  long i;
  if(which<numpop)
    {
      for(i=0;i<numpop; ++i)
	{
	  if(custm2[i]==representant)
	    param[i] = newparam;
	}
    }
  else
    {
      for(i=numpop;i<numpop*numpop; ++i)
	{
	  if(custm2[i]==representant)
	    param[i] = newparam;
	}
    }
}
//
// adjust the parameters so that the new set is consistent with the custom migration matrix
void
bayes_set_param (MYREAL *param, MYREAL newparam, long which, char *custm2, long numpop)
{
    char    migtype;
    
    long    frompop = 0;
    long    topop   = 0;
    long    i;
    
    MYREAL  nmig;
    
    if (which >= numpop*numpop)
    {
        param[which] = newparam;
        return;
    }
    migtype = custm2[which];
    //  check custm matrix and then decide
    switch(migtype)
      {
      case 'C':
      case 'c':
	break;
      case 's':
	m2mm (which, numpop, &frompop, &topop);
	param[mm2m(frompop,topop,numpop)] = newparam; // makes the
	param[mm2m(topop,frompop,numpop)] = newparam; // two parameter equal
	break;
      case 'S':
	/* the parameter is the number of migrants xNm (see migration_is_M()):
	   symmetric migrants = the same xNm in both directions; M_ij = xNm/Theta_j
	   then holds at every Theta */
	m2mm (which, numpop, &frompop, &topop);
	param[mm2m(frompop,topop,numpop)] = newparam;
	param[mm2m(topop,frompop,numpop)] = newparam;
	break;
      case 'm':
	handle_averages('m', newparam, which, numpop, custm2,  param);
	break;
      case 'M':
	if(which<numpop)
	  {
	    for(i=0;i<numpop; ++i)
	      {
		if(strchr("Mm",custm2[i]))
		  param[i] = newparam;
	      }
	  }
	else
	  {   /* mean migrants: every M entry has the same xNm (see 'S') */
	    (void) nmig;
	    for(i=numpop;i<numpop*numpop; ++i)
	      if(custm2[i]=='M')
		param[i] = newparam;
	  }
	break;
      case 'd':
      case 't':
	param[which] = 0.0;
	warning("custm2 should be set to migration things already!");
	break;
      case 'x':
      case '*':
	param[which] = newparam;
	break;
      default:
	// case allows to specify different groups beyond mM	
	handle_averages(custm2[which], newparam, which, numpop, custm2,  param);	
	break;
    }
}
