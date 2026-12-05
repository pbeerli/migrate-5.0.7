/* heating scheme with threads if available
 
 
part of migrate 
Peter Beerli 2000
 
Copyright 1996-2002 Peter Beerli and Joseph Felsenstein, Seattle WA
Copyright 2003-2008 Peter Beerli, Tallahassee FL
 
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
 
$Id: heating.c 2067 2012-07-27 20:59:32Z beerli $
 
*/
/*! \file heating.c 

Heating handler for threaded heating

*/

#include "migration.h"
#include "mcmc.h"
#include "sighandler.h"
#include "random.h"
#include "tools.h"    /* mysnprintf */
#ifdef MPI
#include "migrate_mpi.h"   /* FPRINTF is mpi_fprintf under MPI */
#endif
#ifdef mPI
#include "migrate_mpi.h"
#endif

extern int myID; //identifier for nodes in MPI context

// functions 
void adjust_temperatures(world_fmt ** universe, long hchains, long step, long steps);
void adjust_temperatures_bounded(world_fmt ** universe, long hchains, long step, long steps);
void reset_weight(world_fmt *world);

#ifdef PTHREADS   /* ==================threaded version======== */

#include <pthread.h>
#include "heating.h"
#include "bayes.h"

void fill_tpool (tpool_t tpool, world_fmt ** universe, int universe_size);
void tpool_init (tpool_t * tpoolp, int num_worker_threads, int max_queue_size,
                 int do_not_block_when_full);
void thread_tree_update (void *thisworld);
int tpool_destroy (tpool_t tpool, int finish);
void tpool_thread (tpool_t tpool);
int tpool_synchronize (tpool_t tpool, int finish);
void allocate_thread_workp(long n, tpool_work_t ** workpointers);

extern void run_one_update(world_fmt *world); //defined in main.c

tpool_work_t **thread_work_pointers;

void
tpool_init (tpool_t * tpoolp, int num_worker_threads, int max_queue_size,
            int do_not_block_when_full)
{
    int i, rtn;
    tpool_t tpool;

    tpool = (tpool_t) mymalloc (sizeof (struct _tpool_t));

    tpool->num_threads = num_worker_threads;
    tpool->max_queue_size = max_queue_size;
    tpool->do_not_block_when_full = do_not_block_when_full;
    tpool->threads =
        (pthread_t *) mymalloc (sizeof (pthread_t) * num_worker_threads);

    tpool->cur_queue_size = 0;
    tpool->queue_head = NULL;
    tpool->queue_tail = NULL;
    tpool->queue_closed = 0;
    tpool->shutdown = 0;
    tpool->done = 0;
    if ((rtn = pthread_mutex_init (&(tpool->random_lock), NULL)) != 0)
        error ("pthread_mutex_init for tpool->random_lock failed");
    if ((rtn = pthread_mutex_init (&(tpool->queue_lock), NULL)) != 0)
        error ("pthread_mutex_init for tpool->queue_lock failed");
    if ((rtn = pthread_cond_init (&(tpool->queue_done), NULL)) != 0)
        error ("pthread_cond_init for tpool->queue_done failed");
    if ((rtn = pthread_cond_init (&(tpool->queue_not_empty), NULL)) != 0)
        error ("pthread_cond_init for tpool->queue_not_empty failed");
    if ((rtn = pthread_cond_init (&(tpool->queue_not_full), NULL)) != 0)
        error ("pthread_cond_init for tpool->queue_not_full failed");
    if ((rtn = pthread_cond_init (&(tpool->queue_empty), NULL)) != 0)
        error ("pthread_cond_init for tpool->queue_empty failed");

    for (i = 0; i < tpool->num_threads; i++)
    {
        if ((rtn =
                    pthread_create (&(tpool->threads[i]), NULL, (void *) tpool_thread,
                                    (void *) tpool)) != 0)
            error ("Thread pool creation failed with pthread_create");
    }
    *tpoolp = tpool;
    thread_work_pointers = (tpool_work_t **) mycalloc(num_worker_threads, sizeof(tpool_work_t *));
    allocate_thread_workp(num_worker_threads, thread_work_pointers);
}


void allocate_thread_workp(long n, tpool_work_t ** workpointers)
{
    // memory savings?
  long i;
  for(i=0;i<n;i++)
    (workpointers)[i] = (tpool_work_t *) mymalloc (sizeof (tpool_work_t));
}

int
tpool_add_work (tpool_t tpool, void *routine, void *arg, long z)
{
    tpool_work_t *workp;
    pthread_mutex_lock (&tpool->queue_lock);

    if ((tpool->cur_queue_size == tpool->max_queue_size)
            && tpool->do_not_block_when_full)
    {
        pthread_mutex_unlock (&tpool->queue_lock);
        return -1;
    }
    while ((tpool->cur_queue_size == tpool->max_queue_size)
            && (!tpool->shutdown || tpool->queue_closed))
    {
        pthread_cond_wait (&tpool->queue_not_full, &tpool->queue_lock);
    }

    if (tpool->shutdown || tpool->queue_closed)
    {
        pthread_mutex_unlock (&tpool->queue_lock);
        return -1;
    }

    //    workp = (tpool_work_t *) mymalloc (sizeof (tpool_work_t));
    workp = thread_work_pointers[z];
    workp->routine = routine;
    workp->arg = arg;
    workp->next = NULL;
    if (tpool->cur_queue_size == 0)
    {
        tpool->queue_tail = tpool->queue_head = workp;
        pthread_cond_broadcast (&tpool->queue_not_empty);
    }
    else
    {
        (tpool->queue_tail)->next = workp;
        tpool->queue_tail = workp;
    }
    tpool->cur_queue_size++;
    pthread_mutex_unlock (&tpool->queue_lock);
    return 1;
}

/// \brief put work for heated chains on to the heated-chain-stack
///
/// queue the work needed to be done into the stack of heated chains
/// if there is an error the routien will abort with an 
/// error "filling heating queue failed"
void fill_tpool (tpool_t tpool, world_fmt ** universe, int universe_size)
{
    int i;
    for (i = 0; i < universe_size; i++)
    {
      if (!tpool_add_work (tpool, thread_tree_update, (void *) universe[i], i))
            error ("Filling heating queue failed");
    }
}

void
tpool_thread (tpool_t tpool)
{
    tpool_work_t *myworkp;

    for (;;)
    {
        pthread_mutex_lock (&(tpool->queue_lock));
        while ((tpool->cur_queue_size == 0) && (!tpool->shutdown))
        {
            pthread_cond_wait (&(tpool->queue_not_empty), &(tpool->queue_lock));
        }
        if (tpool->shutdown)
        {
            pthread_mutex_unlock (&tpool->queue_lock);
            pthread_exit (NULL);
        }
        myworkp = tpool->queue_head;
        tpool->cur_queue_size--;
        if (tpool->cur_queue_size == 0)
            tpool->queue_head = tpool->queue_tail = NULL;
        else
            tpool->queue_head = myworkp->next;

        if ((!tpool->do_not_block_when_full)
                && (tpool->cur_queue_size == (tpool->max_queue_size - 1)))
            pthread_cond_broadcast (&(tpool->queue_not_full));

        if (tpool->cur_queue_size == 0)
            pthread_cond_signal (&(tpool->queue_empty));

        pthread_mutex_unlock (&tpool->queue_lock);
        (*(myworkp->routine)) (myworkp->arg);
        pthread_mutex_lock (&tpool->queue_lock);
        tpool->done++;
        //      printf("-%i",tpool->done);
        pthread_cond_signal (&tpool->queue_done);
        pthread_mutex_unlock (&tpool->queue_lock);
        //myfree(myworkp);
    }
}

/// \brief updates the heated tree and records acceptance
///
/// updates the tree during threaded heating scheme 
void thread_tree_update (void *thisworld)
{
    long i;
    world_fmt * world = (world_fmt *) thisworld;
    // the version commented out would increase the runtime by the interval
    // using the heating interval in heated_swap() is not as efficient in thread but would
    // do the right thing, but just not checking that often.
    //    for (i = 0; i < world->options->heating_interval; i++)
    //{
		run_one_update(thisworld);
		//  }
}

///
/// synchronizes the heated chains and controls the locking of chains
int
tpool_synchronize (tpool_t tpool, int fullnumber)
{
    int rtn;
    //  printf("\nSync ");
    if ((rtn = pthread_mutex_lock (&(tpool->queue_lock))) != 0)
        error ("pthread_mutex_lock failed in tpool_synchronize()");
    //  printf("{%i} ",tpool->done);
    while (tpool->done < fullnumber)
    {
        //      printf("(%i [%i]) ",tpool->done,   tpool->cur_queue_size);
        if ((rtn =
                    pthread_cond_wait (&(tpool->queue_done),
                                       &(tpool->queue_lock))) != 0)
            error ("pthread_cond_wait failed in tpool_synchronize()");
    }
    tpool->done = 0;

    if ((rtn = pthread_mutex_unlock (&(tpool->queue_lock))) != 0)
        error ("pthread_mutex_unlock failed in tpool_destroy()");
    return 0;
}

int
tpool_destroy (tpool_t tpool, int finish)
{
    int i, rtn;
    tpool_work_t *cur_nodep;

    if ((rtn = pthread_mutex_lock (&(tpool->queue_lock))) != 0)
        error ("pthread_mutex_lock failed in tpool_destroy()");

    if (tpool->queue_closed || tpool->shutdown)
    {
        if ((rtn = pthread_mutex_unlock (&(tpool->queue_lock))) != 0)
            error ("pthread_mutex_unlock failed in tpool_destroy()");
        return 0;
    }

    tpool->queue_closed = 1;

    if (finish == 1)
    {
        while (tpool->cur_queue_size != 0)
        {
            if ((rtn =
                        pthread_cond_wait (&(tpool->queue_empty),
                                           &(tpool->queue_lock))) != 0)
                error ("pthread_cond_wait failed in tpool_destroy()");
        }
    }
    tpool->shutdown = 1;

    if ((rtn = pthread_mutex_unlock (&(tpool->queue_lock))) != 0)
        error ("pthread_mutex_unlock failed in tpool_destroy()");

    if ((rtn = pthread_cond_broadcast (&(tpool->queue_not_empty))) != 0)
        error ("pthread_cond_broadcast failed for queue_not_empty()");
    if ((rtn = pthread_cond_broadcast (&(tpool->queue_not_full))) != 0)
        error ("pthread_cond_broadcast failed for queue_not_full");

    for (i = 0; i < tpool->num_threads; i++)
    {
        if ((rtn = pthread_join (tpool->threads[i], NULL)) != 0)
            error ("pthread_join failed in tpool_destroy()");
    }

    myfree(tpool->threads);
    while (tpool->queue_head != NULL)
    {
        cur_nodep = tpool->queue_head->next;
        tpool->queue_head = tpool->queue_head->next;
        myfree(cur_nodep);
    }
    myfree(tpool);
    return 0;
}

#else /* ==================NOT threaded version======== */



#endif

#define HEATCHECKINTERVAL 1000
#define HEATSWAPLOW 0
#define HEATSWAPHIGH 10
/* the average temperature of every chain over all temperature checks of
   the run (all loci), taken before the temperatures are adjusted; a
   check happens only when adjust_temperatures*() is called at a multiple
   of HEATCHECKINTERVAL */
static void record_heat (world_fmt ** universe, long hchains)
{
  long i;
  for (i = 0; i < hchains; i++)
    {
      universe[i]->heatsum += 1. / universe[i]->heat;
      universe[i]->heatn++;
      universe[i]->averageheat = universe[i]->heatsum / (MYREAL) universe[i]->heatn;
    }
}

void adjust_temperatures(world_fmt ** universe, long hchains, long step, long steps)
{
    (void) steps;
    long i;
    const MYREAL bigger = 1.1;
    const MYREAL smaller = 0.9;
    MYREAL *delta;
    if(step == 0)
    {
        for(i=0; i< hchains; i++)
        {
            universe[i]->treeswapcount=0;
        }
    }
    else
    {
        if ( (step % HEATCHECKINTERVAL ) == 0)
        {
            record_heat (universe, hchains);
            delta = (MYREAL *) mycalloc(hchains,sizeof(MYREAL));
	    // FPRINTF(stdout,"\n%f %li\n",1./universe[0]->heat,universe[0]->treeswapcount);
            for(i=1; i< hchains; i++)
            {
		//FPRINTF(stdout,"%f %li\n",1./universe[i]->heat,universe[i]->treeswapcount);
                delta[i-1] = 1./universe[i]->heat - 1./universe[i-1]->heat;
		if(delta[i-1] < EPSILON)
		  delta[i-1] = EPSILON;
            }
            for(i=1; i< hchains; i++)
            {
                if(universe[i-1]->treeswapcount <= HEATSWAPLOW)
                    delta[i-1] *= smaller;
                else
                {
                    if(delta[i-1]<1000 && universe[i-1]->treeswapcount >= HEATSWAPHIGH)
			  delta[i-1] *= bigger;
                }
            }
            universe[0]->heat = 1.;
            universe[0]->treeswapcount=0;
	    for(i=1; i< hchains; i++)
	      {
		universe[i]->heat = 1./(1./universe[i-1]->heat + delta[i-1]);
		universe[i]->treeswapcount=0;
	      }
            myfree(delta);
        }
    }
}
///
/// adjust temperatures using a lower and upper bound (temperature=1 and temperature=highest)
void adjust_temperatures_bounded(world_fmt ** universe, long hchains, long step, long steps)
{
  (void) steps;
  //const MYREAL corrsum = steps / HEATCHECKINTERVAL;
    long i;
    long deltasum;
    MYREAL negheat = 0.0;
    MYREAL *delta;
    if(step == 0)
    {
        for(i=0; i< hchains; i++)
        {
            universe[i]->treeswapcount=0;
        }
    }
    else
    {
        if ( (step % HEATCHECKINTERVAL ) == 0)
        {
            record_heat (universe, hchains);
            delta = (MYREAL *) mycalloc(hchains,sizeof(MYREAL));
#ifdef DEBUG
	    fprintf(stdout,"\n%i> chain 1: %f %f %li\n",myID, 1./universe[0]->heat,universe[0]->averageheat, universe[0]->treeswapcount);
#endif
	    deltasum = 0;
            for(i=1; i< hchains; i++)
            {
#ifdef DEBUG
	      fprintf(stdout,"%i> chain %li: %f %f %li (step=%li (%f))\n", myID, i+1, 1./universe[i]->heat,universe[i]->averageheat, universe[i]->treeswapcount, step, (MYREAL) HEATCHECKINTERVAL/step);
#endif
                /* swaps of pair (i-1,i) are counted on the colder chain i-1
                   (chance_swap_tree), as in adjust_temperatures(); this
                   used to read universe[i], the count of pair (i,i+1) */
                delta[i-1] = (MYREAL) universe[i-1]->treeswapcount;
		if(delta[i-1] < 1.0)
		  delta[i-1] = 1.0;
		deltasum += (long) delta[i-1];
            }
	    
            universe[0]->heat = 1.;
	    universe[0]->treeswapcount=0;
            for(i=1; i < hchains-1; i++)
            {
	      negheat += delta[i-1]/deltasum;
	      universe[i]->heat = 1. - negheat;
	      universe[i]->treeswapcount=0;
	    }
            myfree(delta);
        }
    }
}


/* ---- heating=TUNE: tune the ladder in burn-in, then freeze it ---------
   The formula ladders space beta as x^(1/shape) with x linear in the chain
   index. At shape 0.3 (POWER) that leaves one huge gap at the cold end --
   POWER:8 jumps beta 1 -> 0.598 -- and on data with a wide log-likelihood
   spread the cold chain then never swaps, which is what makes TI/BTI/SS
   disagree. LINEAR survived at 4 chains only because its gaps are even.

   Tuning runs after burn-in and before sampling, so by the time any
   marginal likelihood is accumulated the ladder is fixed and known. That
   is the difference from heating=ADAPTIVE, which keeps moving beta (and
   beta_min, the lower limit of the TI/SS integral) during sampling.

   The gap of pair (i-1,i) grows when that pair swaps more often than
   TUNE_TARGET and shrinks when it swaps less, then all gaps are rescaled
   so that beta stays 1 at the cold end and pinned at the hot end. */
#define TUNE_TARGET   0.30  /* wanted swap acceptance per adjacent pair */
#define TUNE_KAPPA    1.00  /* step size of the multiplicative update */
#define TUNE_MINGAP   1e-12 /* keep chains from collapsing onto each other */
#define TUNE_MINACCEPT 0.01 /* below this a pair is effectively never swapping */
#define TUNE_MEASURE_STEPS 5000 /* swap attempts per pair used to measure the frozen ladder */

extern void run_one_update (world_fmt * world);
extern long chance_swap_tree (world_fmt * tthis, world_fmt * that);

/* one adjustment round: universe[i]->heat is beta, treeswapcount on the
   colder chain of each pair counts that pair's accepted swaps */
/* returns the lowest swap acceptance seen over this round, and sets
   *worstpair to that pair's colder chain (1-based); the counters are
   zeroed here, so the caller cannot read them afterwards */
static MYREAL tune_temperatures (world_fmt ** universe, long hchains,
                                 long attempts, long *worstpair)
{
  long i;
  MYREAL *d;
  MYREAL sum = 0.;
  MYREAL worst = 1.0;
  const MYREAL beta_cold = 1.0;
  const MYREAL beta_hot = universe[hchains - 1]->heat; /* pinned */
  const MYREAL span = beta_cold - beta_hot;
  if (hchains < 3 || attempts <= 0 || span <= 0.)
    return worst;
  d = (MYREAL *) mycalloc (hchains, sizeof (MYREAL));
  for (i = 1; i < hchains; i++)
    {
      MYREAL acc = (MYREAL) universe[i - 1]->treeswapcount / (MYREAL) attempts;
      if (acc < worst)
        {
          worst = acc;
          if (worstpair != NULL)
            *worstpair = i;
        }
      d[i - 1] = universe[i - 1]->heat - universe[i]->heat;
      if (d[i - 1] < TUNE_MINGAP)
        d[i - 1] = TUNE_MINGAP;
      d[i - 1] *= EXP (TUNE_KAPPA * (acc - TUNE_TARGET));
      sum += d[i - 1];
    }
  if (sum <= 0.)
    {
      myfree (d);
      return worst;
    }
  universe[0]->heat = beta_cold;
  universe[0]->treeswapcount = 0;
  for (i = 1; i < hchains; i++)
    {
      d[i - 1] *= span / sum;
      universe[i]->heat = universe[i - 1]->heat - d[i - 1];
      universe[i]->treeswapcount = 0;
    }
  /* the hot end is pinned exactly, so rounding cannot move the lower
     limit of the TI/SS integral */
  universe[hchains - 1]->heat = beta_hot;
  myfree (d);
  return worst;
}

/// Run every chain in lockstep with a swap attempt on every adjacent pair,
/// adjusting the ladder every HEATCHECKINTERVAL steps; then write the tuned
/// ladder back into options->heat[] (temperatures) and leave it fixed.
/// Called once, after burn-in of the first locus, when heating=TUNE.
void tune_heating_ladder (world_fmt ** universe, long hchains,
                          option_fmt * options)
{
  long step, i;
  long worstpair = 0;
  MYREAL worst = 1.0;
  const long steps = options->heat_tune_steps;
  if (!options->heating || !options->heat_tune || hchains < 3 || steps <= 0)
    return;
  for (i = 0; i < hchains; i++)
    universe[i]->treeswapcount = 0;
  for (step = 1; step <= steps; step++)
    {
      for (i = 0; i < hchains; i++)
        run_one_update (universe[i]);
      /* every pair every step: the samples are discarded anyway, and it
         makes the acceptance estimate exact instead of a random subset */
      for (i = 1; i < hchains; i++)
        universe[i - 1]->swapped += chance_swap_tree (universe[i], universe[i - 1]);
      if ((step % HEATCHECKINTERVAL) == 0)
        (void) tune_temperatures (universe, hchains, HEATCHECKINTERVAL,
                                  &worstpair);
    }
  /* One measuring pass over the ladder that will actually be used. The
     acceptance seen during tuning belongs to the ladder as it was then,
     and a single 1000-attempt round is noisy enough that the worst pair
     jumps around; this measures the frozen ladder, which is the number
     worth reporting. No adjustment here. */
  for (i = 0; i < hchains; i++)
    universe[i]->treeswapcount = 0;
  for (step = 0; step < TUNE_MEASURE_STEPS; step++)
    {
      for (i = 0; i < hchains; i++)
        run_one_update (universe[i]);
      for (i = 1; i < hchains; i++)
        universe[i - 1]->swapped += chance_swap_tree (universe[i], universe[i - 1]);
    }
  worst = 1.0;
  worstpair = 1;
  for (i = 1; i < hchains; i++)
    {
      MYREAL acc = (MYREAL) universe[i - 1]->treeswapcount / (MYREAL) TUNE_MEASURE_STEPS;
      if (acc < worst)
        {
          worst = acc;
          worstpair = i;
        }
    }
  /* what the tuned ladder actually achieved over the last round: tuning
     can only move resolution between pairs, it cannot create it. If the
     ladder has too few chains for the spread of log L in these data,
     every pair stays near zero, every gap is scaled by nearly the same
     factor, and the rescaling that keeps both ends pinned cancels it.
     Say so, instead of leaving a silent Swap(0,0,0,...) in the run. */
  /* freeze: options->heat[] is in temperature units, universe[]->heat is beta */
  for (i = 0; i < hchains; i++)
    {
      options->heat[i] = 1. / universe[i]->heat;
      universe[i]->treeswapcount = 0;
      universe[i]->swapped = 0;
      universe[i]->heatsum = 0.;
      universe[i]->heatn = 0;
    }
  if (universe[0]->cold)
    {
      /* one call per line: under MPI FPRINTF is mpi_fprintf, and feeding it
         the ladder one number at a time truncated the line */
      {
        char line[LINESIZE];
        long used = 0;
        for (i = 0; i < hchains; i++)
          {
            if (used > (long) sizeof (line) - 24)
              break;
            used += mysnprintf (line + used, (size_t) (sizeof (line) - (size_t) used),
                                "%s%.4g", i > 0 ? " " : "", (double) options->heat[i]);
          }
        FPRINTF (stdout, "[%3i]            heating ladder tuned over %li steps, temperatures: %s\n",
                 myID, steps, line);
      }
      FPRINTF (stdout, "[%3i]            lowest swap acceptance of any neighbouring pair: %.1f%% (chains %li and %li)\n",
               myID, (double) (100. * worst), worstpair, worstpair + 1);
#ifdef MPI
      /* options->heat[] is never exchanged between ranks (only averageheat[]
         is, see migrate_mpi.c mpi_collect_heat_master()), so every worker
         tunes on its own first locus and the master -- which writes the
         tables and runs no MCMC itself -- still holds the starting ladder.
         The sampling is correct on each worker; only the reported ladder
         is the one the run started from. */
      warning ("[%i] heating=TUNE under MPI: each worker tunes its own ladder on its own\n", myID);
      warning ("[%i]   first locus, and the temperatures printed in the outfile are the\n", myID);
      warning ("[%i]   ones the run started from, not the tuned ones. The per-locus\n", myID);
      warning ("[%i]   marginal likelihoods themselves use the tuned ladder above.\n", myID);
#endif
      if (worst < TUNE_MINACCEPT)
        {
          /* Say what is actually wrong: the beta grid, not the exchanging.
             TI/BTI and SS never require the chains to swap states -- each
             chain samples its own power posterior. What they require is a
             path in beta fine enough that neighbouring power posteriors
             overlap. Swap acceptance is the natural diagnostic because the
             exchange probability min(1,exp((b_i-b_j)(lnL_j-lnL_i))) is a
             function of exactly that overlap, not because swapping is a
             precondition of either estimator. */
          warning ("[%i] the %li-chain ladder is too coarsely spaced in beta for these data:\n",
                   myID, hchains);
          warning ("[%i]   neighbouring chains %li and %li overlap so little that %.1f%% of\n",
                   myID, worstpair, worstpair + 1, (double) (100. * worst));
          warning ("[%i]   their swap proposals are accepted. TI, BTI and SS do not need the\n", myID);
          warning ("[%i]   chains to exchange states, they need a smooth path from cold to\n", myID);
          warning ("[%i]   hot; swap acceptance measures the overlap that path is made of.\n", myID);
          warning ("[%i]   Near zero, TI and BTI resolve E_beta[lnL] poorly between those two\n", myID);
          warning ("[%i]   rungs and the SS ratio across them is a high-variance importance\n", myID);
          warning ("[%i]   ratio, which is how the estimators come to disagree.\n", myID);
          warning ("[%i]   Tuning only redistributes resolution -- the span from beta=1 to the\n", myID);
          warning ("[%i]   hottest chain is fixed -- so add chains: heating=TUNE:%li:POWER:%li.\n",
                   myID, options->heating_interval, 2 * hchains);
        }
    }
}

void reset_weight(world_fmt *world)
{
  long i;
  seqmodel_fmt *seq = world->data->seq[0]; 
  long endsite = seq->endsite;
  long heated_end = (long) (endsite - endsite * 1./world->heat);
  //MYREAL v;
  memcpy(seq->aliasweight, seq->savealiasweight, sizeof(long)* (size_t) endsite);
  for(i=0;i<heated_end; i++)
    {
    //xcode   v = RANDINT(0,endsite); 
      seq->aliasweight[0] = 0;
    }
}
