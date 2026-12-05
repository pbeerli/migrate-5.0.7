// Tables printing in migrate
// MIT opensource license
// consolidation from other files to simplify future changes
// (c) Peter Beerli 2021
//

#include "migration.h"
#include "bayes.h"
#include "marginallike.h"
#include "joint_combine.h"
#include "pretty.h"
#include "reporter.h"
#include "migrate_mpi.h"

/* the stepping-stone value for the table: n/a without fixed temperatures
   (adaptive heating) */
static const char *
ss_str (double v, char *buf)
{
  if (isnan (v))
    snprintf (buf, 32, "n/a");
  else
    snprintf (buf, 32, "%.2f", v);
  return buf;
}

void print_bayesfactor(world_fmt **universe, option_fmt * options);
void print_burnin_autostop(world_fmt * world);
void print_heatingreport(world_fmt **universe, option_fmt* options);
void print_mcmc_run_character(world_fmt * world);
void print_finaltree(world_fmt *world, option_fmt *options);

void print_bayesfactor(world_fmt **universe, option_fmt * options)
{
  world_fmt * world = universe[0];//EARTH
  FILE * file = world->outfile;
  long t;
  const long hc = world->options->heated_chains;
  long locus;
  MYREAL heat0 = 1.;
  MYREAL heat1 = 1.;
  MYREAL heat2 = 1.0;
  MYREAL val0  = 0.;
  MYREAL val1  = 0.;
  MYREAL val2  = 0.;
  MYREAL bfsum = 0.;
  MYREAL bfsum2 = 0.;
  MYREAL approxlsum = 0.;
  MYREAL hsum = 0.;
  MYREAL lsum;
  MYREAL lsum0;
  MYREAL ratio = 0.0;
  MYREAL sratio = 0.0;
  char ssb[32];
  MYREAL allratio = 0.0;
  MYREAL sallratio = 0.0;
  MYREAL scaling_factor = 0.0;
  MYREAL *locusweight = world->data->locusweight;//invariant loci treatment
  /* minimum trackers start at +HUGE (with -HUGE they never updated) */
  double min_bf = HUGE;
  double min_bfb = HUGE;
  double min_ss = HUGE;
  double min_hs = HUGE;
  double max_bf = -HUGE;
  double max_bfb = -HUGE;
  double max_ss = -HUGE;
  double max_hs = -HUGE;
    
  // calculate the harmonic mean score
  for(locus=0;locus < world->loci; locus++)
    {
      if(world->data->skiploci[locus])
	continue;
      hsum +=  locusweight[locus] * (world->hmscale[locus] - log (world->hm[locus]));//invariant loci treatment
    }

  fprintf(file,"\n\n\nLog-Probability of the data given the model (marginal likelihood = log(P(D|thisModel))\n");
  fprintf(file,"--------------------------------------------------------------------\n[Use this value for Bayes factor calculations:\nBF = Exp[log(P(D|thisModel) - log(P(D|otherModel)]\nshows the support for thisModel]\n\n");
  /* The ladder belongs with these numbers: TI, BTI and SS are all integrals
     over the temperature path, so how many rungs there were and how far
     apart they sat decides how much the values can be trusted. It is
     printed in its own section further down, but by then the reader has
     already compared two models. */
  if (options->heating)
    {
      long hci;
      fprintf (file, "Heating: %s, %ld chains, swap attempted every %ld step%s\n",
	       (options->adaptiveheat != NOTADAPTIVE) ? "adaptive"
	       : (options->heat_tune ? "tuned in burn-in, then fixed" : "static"),
	       options->heated_chains, options->heating_interval,
	       options->heating_interval == 1 ? "" : "s");
      if (options->heat_tune)
	{
#ifdef MPI
	  /* the master runs no MCMC and holds the ladder the run started
	     from; every worker tuned its own on its own first locus. The
	     marginal likelihoods use the betas the workers actually ran,
	     carried per locus in the beta bins. */
	  fprintf (file, "  each worker tuned its own ladder; these are the temperatures\n");
	  fprintf (file, "  the run started from:");
#else
	  fprintf (file, "  tuned temperatures:");
#endif
	}
      else
	fprintf (file, "  temperature%s:",
		 (options->adaptiveheat != NOTADAPTIVE) ? "s at the start" : "s");
      for (hci = 0; hci < options->heated_chains; hci++)
	{
	  /* 6 per line keeps a 32-rung ladder readable and never splits a
	     number across lines */
	  if (hci > 0 && (hci % 6) == 0)
	    fprintf (file, "\n              ");
	  fprintf (file, " %.4g", (double) options->heat[hci]);
	}
      fprintf (file, "\n");
    }
  else
    {
      fprintf (file, "Heating: none (1 chain). TI, BTI and SS need heated chains;\n");
      fprintf (file, "         only the harmonic mean HS(3) is available, and it is poor.\n");
    }
  /* adaptive heating changes the chain temperatures during the run: TI and
     BTI integrate over the samples binned by their temperature
     (ti_binned(), marginallike.c); one mean per chain at its average
     temperature had favoured overparameterized models by 30-45 log units,
     the binned integral left a few log units in tests (codex-7 7.0.66);
     stepping stones need fixed temperatures */
  if (options->heating && options->adaptiveheat != NOTADAPTIVE)
    {
      fprintf(file,"NOTE: these marginal likelihoods come from ADAPTIVE heating: TI and BTI integrate\n");
      fprintf(file,"      over the samples binned by their temperature, SS is not available. In\n");
      fprintf(file,"      tests a bias of a few log units remained; for close model comparisons use\n");
      fprintf(file,"      static heating, e.g. heating=YES:1:{1.0,1.5,3.0,1000000.0}\n\n");
    }
  /* growth with negative rates: the genealogy prior has mass Z_l(0) < 1
     (growth_prior_logmass()); TI, BTI, SS and HS assume 1 and get log Z_l(0) */
  double *gz = NULL, gzsum = 0.0, gzerr = 0.0;
  boolean gz_na = FALSE;
  if (options->heating && world->has_growth)
    {
      gz = (double *) mycalloc ((size_t) world->loci, sizeof (double));
      for (locus = 0; locus < world->loci; locus++)
	{
	  double e;
	  if (world->data->skiploci[locus])
	    continue;
	  gz[locus] = growth_prior_logmass (world, options, locus, &e);
	  if (isnan (gz[locus]))
	    {
	      gz_na = TRUE;
	      gz[locus] = 0.0;
	      continue;
	    }
	  gzsum += locusweight[locus] * gz[locus];
	  gzerr += locusweight[locus] * e * e;   /* independent draws per locus */
	  hsum += locusweight[locus] * gz[locus];
	}
    }
  if(options->heating)
    {
      pdf_bayes_factor_header(world,options);
      fprintf(file,"\n\nLocus          TI(1a)       BTI(1b)         SS(2)         HS(3)\n");
      fprintf(file,"---------------------------------------------------------------\n");
      pdf_bayes_factor_rawscores_header(world,options);
      allratio = 0.0;
      for(locus=0;locus<world->loci;locus++)
	{
	  if(world->data->skiploci[locus])
	    continue;
	  ratio = 0.0;
	  sratio = 0.0;
	  lsum = 0.;
	  lsum0 = 0.;
	  for(t=1; t < hc; t++)
	    {
	      heat2 = heat0;
	      val2 = val0;
#ifdef MPI
	      heat0 = 1./options->heat[t-1];
	      heat1 = 1./options->heat[t];
#else
	      if(options->checkpointing)
		{
		  if(options->adaptiveheat!=NOTADAPTIVE)
		    {
		      heat0 = 1./ universe[t-1]->averageheat;
		      heat1 = 1./ universe[t]->averageheat;
		    }
		  else
		    {
		      heat0 = 1./options->heat[t-1];
		      heat1 = 1./options->heat[t];
		    }
		}
	      else
		{
		  heat0 = 1./options->heat[t-1];
		  heat1 = 1./options->heat[t];
		}
#endif
	      //Simpson's rule and trapezoidal are the same when I only have function values at a and b
	      val0 = locusweight[locus] * world->bf[locus * hc + t-1];
	      val1 = locusweight[locus] * world->bf[locus * hc + t];
	      //printf("\"log mL:\", %i, %f, %f, %f, %f\n", myID, heat0, heat1, val0, val1); 
	      ratio += val0 - val1;


	      //if(isnan(sratio))
	      //{
	      //  fprintf(stderr,"Steppingstone calculation failed:\n");
	      //  fprintf(stderr,"[%li,%li] sratio= (log(%f)+%f)-(log(%f)+%f=NaN\n",locus,t,
	      //	  world->steppingstones[locus * hc + t-1],
	      //	  world->steppingstone_scalars[locus * hc + t-1],
	      //	  world->steppingstones[locus * hc + t],
	      //	  world->steppingstone_scalars[locus * hc + t]);
	      //}
	      //we keep last element to adjust for Bezier approximation
	      lsum0 = (heat0 - heat1) * (val0 + val1) * 0.5;
	      lsum += lsum0; 
	    }
	  //	  (x2 y1 - x1 y2)/(x1 - x2)
	  // BTI replaces the last trapezoid (between the two hottest chains)
	  // by a Bezier curve; the strip from the hottest chain to beta = 0 is
	  // added below for TI and BTI alike.
	  // using Bezier to approximate nice curve between the last two points to mimick the curve that
	  // can be found with 16 or 32 heated chains, handle points are calculated using adhoc decisions
	  // (comparison with 32 heated chains) using 0.8 of the interval for handle_y1 and the intercept
	  // between the first and the second last point to calculate the handle_y2 see sumbezier()
	  // for implementation. Currently this is not tunable.
	  //	  approxlsum = sumbezier(100, heat1, world->bf[locus * hc + t-1], 
	  //			 heat0, world->bf[locus * hc + t-2], 
	  //			 1.0, world->bf[locus * hc]);
	  MYREAL ratio2=0.0;
	  approxlsum = sumbezier(100L, heat1, val1, 
				 heat0, val0, 
				 heat2, val2, &ratio2);
	  if (hc < 3)   /* the Bezier handles need three chains: BTI = TI */
	    approxlsum = lsum0;
	  ratio += val1;
	  /* the strip from the hottest chain to beta = 0, as the stepping
	     stones take it: beta_min times its mean log L */
	  lsum += heat1 * val1;
	  {   /* adaptive heating: integrate over the samples binned by beta */
	    double ti_b, bti_b;
	    if ((options->adaptiveheat != NOTADAPTIVE || options->heat_tune)
		&& ti_binned (world, locus, &ti_b, &bti_b))
	      {
		lsum = locusweight[locus] * ti_b;
		lsum0 = 0.0;
		approxlsum = locusweight[locus] * (bti_b - ti_b);
	      }
	  }
	  /* stepping stones (Xie et al. 2011), see ss_locus_logml() */
	  sratio = locusweight[locus] * ss_locus_logml (world, locus);
	  if (gz != NULL)
	    {   /* prior mass of the genealogy prior with growth */
	      lsum += locusweight[locus] * gz[locus];
	      sratio += locusweight[locus] * gz[locus];
	    }
	  if (options->adaptiveheat != NOTADAPTIVE)
	    sratio = NAN;   /* stepping stones need fixed temperatures */

	  /* the per-locus harmonic mean (this column used to print a raw
	     single-chain value under the HS label) */
	  const MYREAL hs = world->hmscale[locus] - log (world->hm[locus]) + (gz != NULL ? gz[locus] : 0.0);
	  if (options->tersepdf)
	    {
	      if (min_bf > (lsum - lsum0+approxlsum))
		{
		  min_bf  = lsum;
		  min_bfb = lsum - lsum0+approxlsum;
		  min_ss  = sratio;
		  min_hs  = hs;
		}
	      if (max_bf < (lsum - lsum0+approxlsum))
		{
		  max_bf  = lsum;
		  max_bfb = lsum - lsum0+approxlsum;
		  max_ss  = sratio;
		  max_hs  = hs;
		}
	    }
	  else
	    {
	      fprintf(file,"  %5li  %12.2f  %12.2f  %12s  %12.2f\n", locus + 1, lsum, lsum-lsum0+approxlsum,
		      ss_str (sratio, ssb), hs);
	      pdf_bayes_factor_rawscores(locus, lsum, lsum-lsum0+approxlsum, sratio, hs);
	    }
	  bfsum2 += approxlsum + lsum - lsum0;  	  
	  bfsum += lsum; //+ world->bfscale[locus];
	  allratio += ratio;
	  sallratio += sratio;
	}

      if (options->tersepdf)
	{
	  fprintf(file,"  %s %12.2f  %12.2f  %12s  %12.2f\n", "Lowest", min_bf, min_bfb, ss_str (min_ss, ssb), min_hs);
	  fprintf(file,"  %s %12.2f  %12.2f  %12s  %12.2f\n", "Highest", max_bf, max_bfb, ss_str (max_ss, ssb), max_hs);
	  pdf_bayes_factor_rawscores_minmax(BFMIN, min_bf, min_bfb, min_ss, min_hs);
	  pdf_bayes_factor_rawscores_minmax(BFMAX, max_bf, max_bfb, max_ss, max_hs);
	}
      // print out "ALL" row for both multiloci and single loci run (the single locus run has the same
      // form as the multilocus run so that I can grep the results more easily for model comparison
      scaling_factor = combine_scaling_factor(world);
      bfsum  += scaling_factor;
      bfsum2 += scaling_factor;
      hsum   += scaling_factor;
      allratio += scaling_factor;
      sallratio += scaling_factor;
      if(world->loci>1)
	{
	  double jlogc, jerr;
	  fprintf(file,"---------------------------------------------------------------\n");
	  if (jc_joint_scaling (world, &jlogc, &jerr))
	    {
	      /* the joint multi-locus combination: the same per-locus sums with
		 the joint scaling factor instead of the one that treats every
		 parameter as independent of the others */
	      const double dj = jlogc - scaling_factor;
	      fprintf(file,"  All    %12.2f  %12.2f  %12s  %12.2f   (independent parameters)\n",
		      bfsum, bfsum2, ss_str (sallratio, ssb), hsum);
	      fprintf(file,"  All    %12.2f  %12.2f  %12s  %12.2f   (joint)\n",
		      bfsum + dj, bfsum2 + dj, ss_str (sallratio + dj, ssb), hsum + dj);
	      fprintf(file,"[Scaling factor: independent parameters = %f, joint = %f (MC error %f)]\n",
		      scaling_factor, jlogc, jerr);
	      {
		double cess;
		if (jc_collapsed (world, &cess))
		  fprintf(file,"[The joint row is NOT reliable: the joint combination collapsed (median\n"
			  " reweighting ESS %.0f); compare models with the independent-parameters row]\n", cess);
	      }
	    }
	  else
	    fprintf(file,"  All    %12.2f  %12.2f  %12s  %12.2f\n[Scaling factor = %f]\n",
		    bfsum, bfsum2, ss_str (sallratio, ssb), hsum, scaling_factor);
	}
      if(world->loci>1)
	{
	  double jlogc, jerr;
	  pdf_bayes_factor_rawscores(-1L, bfsum, bfsum2, sallratio,hsum);
	  if (jc_joint_scaling (world, &jlogc, &jerr))
	    {
	      const double dj = jlogc - scaling_factor;
	      pdf_bayes_factor_rawscores(-2L, bfsum + dj, bfsum2 + dj, sallratio + dj, hsum + dj);
	    }
	}
    if (gz != NULL && (gzsum < 0.0 || gz_na))
      {
        if (gzsum < 0.0)
  	fprintf(file,"[Growth: with negative growth rates in the prior a genealogy may never reach\n"
  		" its MRCA, and the genealogy prior has a total mass below 1. All values include\n"
  		" the log of that mass, %.2f in total (%.3f per locus, Monte Carlo error %.2f).]\n",
  		gzsum, gzsum / (double) world->loci, sqrt (gzerr));
        if (gz_na)
  	fprintf(file,"[Growth: the growth prior allows negative rates, so the genealogy prior has a\n"
  		" total mass below 1, which these marginal likelihoods do not include for this\n"
  		" model (divergence, skyline segments or Mittag-Leffler): they are too high, by\n"
  		" about 0.6 per locus with a growth prior from -1000 to 1000. For model comparison\n"
  		" use a growth prior with a lower bound of 0.]\n");
      }
    }
  else   // -----------------------------------------not heating
    {
      fprintf(file,"No model selection evaluation is possible without heating\n");
    }
  myfree (gz);
  fprintf(file,"\n\n(1a) TI: Thermodynamic integration: log(Prob(D|Model)): Good approximation with many temperatures\n");
  fprintf(file,"(1b) BTI: Bezier-approximated Thermodynamic integration: when using few temperatures USE THIS!\n");
  fprintf(file,"(2)  SS: Steppingstone Sampling (Xie et al. 2011)\n");
  fprintf(file,"(3)  HS: Harmonic mean approximation: Overestimates the marginal likelihood, poor variance\n\n");
  
  pdf_bayes_factor_comment(world, scaling_factor);
}

void print_burnin_autostop(world_fmt * world)
{
  long z;
  FILE * file = world->outfile;
  worldoption_fmt * options = world->options;
  long maxreplicate = (options->replicate
		       && options->replicatenum >
		       0) ? options->replicatenum : 1;
  fprintf(file,"\n\n\nStop of burn-in phase due to convergence\n");
  fprintf(file,"----------------------------------------\n");
  switch(options->burnin_autostop)
    {
    case 'a':
      fprintf(file,"[Stopping criteria was: Variance ratio between the last two groups of 1000 steps < %f]\n\n",world->varheat); 
      break;
    case 't':
      fprintf(file,"[Stopping criteria was: reached prescribed acceptance ratio of %f]\n\n",world->options->autotune); 
      break;
    case 'e':
      fprintf(file,"[Stopping criteria was: All effective MCMC sample sizes > %f]\n\n",world->essminimum); 
      break;
    case ' ':
      fprintf(file,"\n\n");
      break;
    }
  
  fprintf(file,"Locus  Replicate  Steps  ESS*    Accept* Variance ratio (new/old variance)\n");
  fprintf(file,"-----  ---------  ------ ------- ------- ---------------------------------\n");
  for(z=0; z < world->loci * maxreplicate; z++)
    {
      burnin_record_fmt * bz = &world->burnin_stops[z];
      if(bz->oldvariance > 0.0)
	{
	  fprintf(file,"%5li  %5li  %10li   %6.1f %6.4f %10.4f (%f/%f)\n",1 + bz->locus,
		  bz->replicate,
		  bz->stopstep,
		  bz->ess,
		  bz->accept,
		  bz->variance/world->burnin_stops[z].oldvariance,
		  bz->variance,
		  bz->oldvariance);
	}
      //	  bz->worker = myID;
    }
  fprintf(file,"(*=worst)\n\n");
  pdf_burnin_stops(world, maxreplicate);
}

void print_heatingreport(world_fmt **universe, option_fmt * options)
{
  long locus;
  // if (adaptive) heating print a table with the average temperatures
  if(options->heating)
    {
      long t;
      world_fmt * world = universe[0];
      const long hc = world->options->heated_chains;
      if(options->adaptiveheat!=NOTADAPTIVE)
	{
	  fprintf(world->outfile,"\n\n\nAverage temperatures during the run using %s\n",
		  (options->adaptiveheat==STANDARD) ? "standard adaptive heating scheme" : "bounded adaptive heating scheme" );
	  fprintf(world->outfile,"===========================================================================\n\n");
	  fprintf(world->outfile,"Chain Temperature               mean log likelihood       log stepping-stone ratio\n");
	  for(t = 0; t < options->heated_chains; t++)
	    {
	      double nloc=0.0;
	      double bfsum = 0.0;
	      double ssum = 0.0;
	      for(locus = 0; locus < world->loci; locus++)
		{
		  if(world->data->skiploci[locus])
		    {
		      continue;
		    }
		  else
		    {
		      nloc += world->data->locusweight[locus];
		    }
		  bfsum += world->data->locusweight[locus] * world->bf[locus * hc + t];
		  ssum += world->data->locusweight[locus] * (log(world->steppingstones[locus * hc + t]) + world->steppingstone_scalars[locus * hc + t]);
		}
	      fprintf(world->outfile,"%5li %10.5f          %10.5f  %10.5f\n",t+1,world->averageheat_collected[t], bfsum/nloc, ssum/nloc);
	    }
	  fprintf(world->outfile,"Adaptive heating often fails, if the average temperatures are very close together\n");
	  fprintf(world->outfile,"try to rerun using static heating! If you want to compare models using marginal\n");
	  fprintf(world->outfile,"likelihoods then you MUST use static heating\n");
	  pdf_print_averageheat(universe,options);
	}
      else
	{
	  // print heating table for static heating
	  fprintf(world->outfile,"\n\n\nTemperatures during the run using the standard heating scheme\n" );
	  fprintf(world->outfile,"===========================================================================\n\n");
	  fprintf(world->outfile,"Chain Temperature               mean log likelihood       log stepping-stone ratio\n");
	  // locus means indicator for chain
	  for(t = 0; t < options->heated_chains; t++)
	    {
	      double nloc=0.0;
	      double bfsum = 0.0;
	      double ssum = 0.0;
	      for(locus = 0; locus < world->loci; locus++)
		{
		  if(world->data->skiploci[locus])
		    {
		      continue;
		    }
		  else
		    {
		      nloc += world->data->locusweight[locus];
		    }
		  bfsum += world->data->locusweight[locus] * world->bf[locus * hc + t];
		  ssum += world->data->locusweight[locus] * (log(world->steppingstones[locus * hc + t]) + world->steppingstone_scalars[locus * hc + t]);
		}
	      // universe[t]->heat is the inverse temperature (beta=1/T); the
	      // collected averageheat is in true-temperature units
	      fprintf(world->outfile,"%5li %10.5f          %10.5f  %10.5f\n",t+1,world->averageheat_collected[t], bfsum/nloc, ssum/nloc);
	    }
	  pdf_print_averageheat(universe,options);
	}
    }
}


void print_mcmc_run_character(world_fmt * world)
{
  // printing of MCMC run characteristics
  fprintf(world->outfile,"\n\nMCMC run characteristics\n");
  fprintf(world->outfile,"========================\n\n");
  bayes_print_hyperprior(world->outfile,world);
  bayes_print_accept(world->outfile,world);
  pdf_bayes_print_hyperpriors(world);
  pdf_bayes_print_accept(world);
  print_bayes_ess(world->outfile, world, world->auto_archive, world->ess_archive);
  if(world->options->progress)
    {
      print_bayes_ess(stdout,world, world->auto_archive, world->ess_archive);
    }
  pdf_bayes_print_ess(world);
  if(strchr("aet",world->options->burnin_autostop))
    {
      print_burnin_autostop(world);
    }
}


void print_finaltree(world_fmt *world, option_fmt *options)
{
  long locus;
  long i;
  if(options->treeprint)// && options->checkpointing)
    {
      if(world->options->treeinmemory)
	{
	  for(locus=0;locus<world->loci; locus++)
	    {
	      fprintf(world->treefile,"%s", world->treespace[locus]);
	    }
	}
#ifdef NEXUSTREE
	    FPRINTF(world->treefile,"\nend;\n");
	    //FPRINTF(world->treefile,"begin paup;\n");
	    //FPRINTF(world->treefile,"gsi /taxsets=(");
	    //for (i=0;i<world->numpop-1;i++)
	    //  FPRINTF(world->treefile,"deme%ld ",i);
	    //FPRINTF(world->treefile,"deme%ld",i);
	    //FPRINTF(world->treefile,") nperms=100000\n");
	    //FPRINTF(world->treefile,"end;\n\n");
#endif
    }
}

