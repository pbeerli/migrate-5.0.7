/*------------------------------------------------------
Bayesian inference 
of migration rate  and effectice population size
using a Metropolis-Hastings Monte Carlo algorithm
-------------------------------------------------------
    Prior distributions   R O U T I N E S

send questions concerning this software to:
Peter Beerli
beerli@fsu.edu

Copyright 2013 Peter Beerli 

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

 $Id$
    */
/*! \file priors.c 

priors.c supplies prior distributions
*/
#include "migration.h"
#include "random.h"
#include "definitions.h"
#include "tools.h" 
#include "sighandler.h"
#include "options.h"

#ifdef HAVE_LGAMMA
#define LGAMMA lgamma
#else
#define LGAMMA mylgamma
#endif

extern int myID;
void is_priorkind(prior_fmt *p, char *priorkind);
MYREAL cdf_gamma(MYREAL a, MYREAL b, MYREAL x);
double beta_cdf(double a, double b, double x);
MYREAL trunc_gamma_rand(MYREAL alpha, MYREAL beta, MYREAL lower, MYREAL upper);
MYREAL normal_rand(MYREAL mean, MYREAL std);
double trunc_random_normal2(double mi, double ma, double mean, double std);
double incompletebeta(double x, double a, double b, int n) ;

MYREAL propose_uni_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_exp_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_expb_newparam (MYREAL param,long which, world_fmt *world, MYREAL *r);
MYREAL propose_mult_newparam (MYREAL param,long which, world_fmt *world, MYREAL *r);
MYREAL propose_normal_newparam (MYREAL param,long which, world_fmt *world, MYREAL *r);
MYREAL propose_gamma_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_beta_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_wgamma_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_wbeta_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_wnormal_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r);
MYREAL propose_reflect_window(MYREAL param, MYREAL minparam, MYREAL maxparam, MYREAL *r, MYREAL delta);

MYREAL log_prior_ratio_uni  (MYREAL newparam, MYREAL oldparam, bayes_fmt *bayes, long which);
MYREAL log_prior_ratio_exp  (MYREAL newparam, MYREAL oldparam, bayes_fmt *bayes, long which);
MYREAL log_prior_ratio_wexp (MYREAL newparam, MYREAL oldparam, bayes_fmt *bayes, long which);
MYREAL log_prior_ratio_mult (MYREAL newparam, MYREAL oldparam, bayes_fmt *bayes, long which);
MYREAL log_prior_ratio_normal (MYREAL newparam, MYREAL oldparam, bayes_fmt *bayes, long which);
MYREAL log_prior_ratio_gamma(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which);
MYREAL log_prior_ratio_beta(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which);


MYREAL log_prior_uni  (world_fmt * world, long numparam);//for heating
MYREAL log_prior_exp  (world_fmt * world, long numparam);//for heating
MYREAL log_prior_wexp (world_fmt * world, long numparam);//for heating
MYREAL log_prior_mult (world_fmt * world, long numparam);//for heating
MYREAL log_prior_normal (world_fmt * world, long numparam);//for heating
MYREAL log_prior_gamma(world_fmt *world, long numparam);
MYREAL log_prior_beta(world_fmt *world, long numparam);

MYREAL log_prior_uni1  (world_fmt * world, long numparam, MYREAL);
MYREAL log_prior_exp1  (world_fmt * world, long numparam, MYREAL);
MYREAL log_prior_wexp1 (world_fmt * world, long numparam, MYREAL);
MYREAL log_prior_mult1 (world_fmt * world, long numparam, MYREAL);
MYREAL log_prior_normal1 (world_fmt * world, long numparam, MYREAL);
MYREAL log_prior_gamma1(world_fmt *world, long numparam, MYREAL val);
MYREAL log_prior_beta1(world_fmt *world, long numparam, MYREAL val);

MYREAL logpdf_beta(MYREAL a, MYREAL b, MYREAL x);
MYREAL logpdf_scaledbeta(MYREAL a, MYREAL b, MYREAL  xmin, MYREAL xmax, MYREAL x);
MYREAL logpdf_truncgamma(MYREAL a, MYREAL b, MYREAL  xmin, MYREAL xmax, MYREAL x);

MYREAL hastings_ratio_uni(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_exp(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_expb(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_mult(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_normal(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_gamma(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_wbeta(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_wnormal(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);
MYREAL hastings_ratio_beta(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam);

void init_hyperpriorrecord(hyper_fmt ** hyperp,long numparam);
void hyper_gamma_record(MYREAL alpha, MYREAL beta, hyper_fmt * hg);
void hyper_report(world_fmt *world, bayes_fmt *bayes);
MYREAL propose_uniform(MYREAL param, MYREAL minparam, MYREAL maxparam, MYREAL *r, MYREAL delta);
void set_option_prior(prior_fmt **p, int type, MYREAL mini, MYREAL maxi, MYREAL mean, long bins);
prior_fmt * copy_option_prior(prior_fmt *pmodel, option_fmt *options, MYREAL ratemin);
void copy_prior(prior_fmt *target, prior_fmt *source);
prior_fmt * find_prior_menu(long from, long to, long priortype, option_fmt * options);
long find_prior(long from, long to, long priortype, option_fmt * options, prior_fmt *result);
prior_fmt * insert_prior(prior_fmt *p, prior_fmt **plist,long *z,option_fmt * options);
prior_fmt * insert_prior_old(option_fmt *options, long index, prior_fmt *p, long type);
void check_bayes_priors(option_fmt *options, data_fmt *data, world_fmt *world);
prior_fmt * get_prior_list(prior_fmt **list, int type);
MYREAL find_beta_truncgamma(MYREAL mean, MYREAL alpha, MYREAL lower, MYREAL upper);
long * which_type(long which, world_fmt * world, long *mainindex);
/*
void setup_type_matrix(world_fmt *world)
{
  long typecounts = 2 + world->species_model_size * 2 + world->bayes->mu;
  world->bayes->rules->indicesnum = (long *) mycalloc(typecounts,sizeof(long));
  world->bayes->rules->indices = (long **) mycalloc(typecounts,sizeof(long * ));
  long i;
  world->bayes->rules->indices[0] = (long *) mycalloc(world->numpop,sizeof(long));
  world->bayes->rules->indicesnum[0] = world->numpop;
  for (i=0;i<world->numpop;i++)
    {
      if (world->options->custm2[i]=='*')
	world->bayes->rules->indices[0][i] = i;
      else
	world->bayes->rules->indices[0][i] = -1;
    }
  if (world->numpop>1)
    {
      world->bayes->rules->indicesnum[1] = world->numpop2 - world->numpop;
      for (i=world->numpop; i < world->numpop2;i++)
	{
	  if (world->options->custm2[i]=='*')
	    world->bayes->rules->indices[1][i] = i;
	  else
	    world->bayes->rules->indices[1][i] = -1;
	}
      long start = world->numpop2+world->bayes->mu;
      world->bayes->rules->indicesnum[3] = world->species_model_size;
      world->bayes->rules->indicesnum[4] = world->species_model_size;
      for (i=start;i < start + world->species_model_size*2; i+=2)
	{
	  world->bayes->rules->indices[3][i] = i;
	  world->bayes->rules->indices[4][i+1] = i+1;
	}
    }
  if (world->bayes->mu)
    {
      world->bayes->rules->indicesnum[2] = 1;
      world->bayes->rules->indices[2][i] = world->numpop2;
    }
  else
    {
      world->bayes->rules->indicesnum[2] = 1;
      world->bayes->rules->indices[2][i] = -1;
    }
}
*/

long * which_type(long which, world_fmt * world, long *mainindex)
{
  long ** indices = world->bayes->rules->indices;
  if (which < world->numpop)
    {
      *mainindex = 0;
      return indices[0]; //world->bayes->rules->indices[0];
    }
  else if (which < world->numpop2)
    {
      *mainindex = 1;
      return indices[1];
    }
  else if (which == world->numpop2 && world->bayes->mu)
    {
      *mainindex = 2;
      return indices[2];
    }
  else if (which >= world->numpop2 && which % 2 == 0)
    {
      *mainindex = 3;
      return indices[3];
    }
  else
    {
      *mainindex = 4;
      return indices[4];
    }
}

// check whether the value drawn from the prior fits into the rule set
// specified in bayes->rules->custm2rules[i] with i=0 .. bayes->rules->rulesnum
// currently accepts only a single rule
/* not used currently
static boolean rule_check(MYREAL value, long which, world_fmt *world)
{
  char alfabet[] = "abcdefghijklmnopqrstuvwz";
  if (world->bayes->rules == NULL)
    return TRUE;
  char ** rules = world->bayes->rules->custm2rules;
  //long numrules = world->bayes->rules->rulesnum;
  char myrule = rules[0][which];
  long i=0;
  if(strchr("SsMm0c", myrule))
    return TRUE;
  
  long *indices;
  long mainindex;
  indices = which_type(which, world,&mainindex);
  for (i=0; i< world->bayes->rules->indicesnum[mainindex]; i++)
    {
      long ind = indices[i];
      if (myrule < alfabet[ind] && value >= world->param0[ind])
	{
	  myfree(indices);
	  return FALSE;
	}
    }
  return TRUE;
}
*/


///
/// Normal distribution
/// this generates only one random number, but could be easily changed to supply two numbers
MYREAL normal_rand(MYREAL mean, MYREAL std)
{
  MYREAL u = UNIF_RANDUM();
  MYREAL v = UNIF_RANDUM();
  return (sqrt(-2 * log(u)) * cos(TWOPI*v)) * std + mean;
  //return sqrt(-2 * log(u)) * sin(TWOPI*v);
}

// for prior_fmt
static float trunc_random_normal(float *p)
{
  float r = (float) normal_rand((double) p[2],(double) p[3]);
  while (r < p[0] || r > p[1])
    r = (float) normal_rand((double) p[2], (double) p[3]);
  return r;
}

double trunc_random_normal2(double mi, double ma, double mean, double std)
{
  (void) ma;
  long count=0;
  double r = normal_rand(mean,std);
  while (count++ < 100 && (r < mi)) // was || r > ma
    r = normal_rand(mean, std);
  if(count>=100)
    {
      //warning("random normal failed: %f, %f, %f\n",mi,r, ma);
      return (double) -1.0;
    }
  else
    return r;
}

// for prior_fmt
static float cdf_normal(float x, float *p)
{
  return (float) (0.5 * (1.0 + erf(((double) (x-p[2]))/(sqrt(2.0) * (double) p[3]))));
}

static float trunc_cdf_normal(float x, float *p)
{
  float aa =  cdf_normal((p[0]-p[2])/p[3],p);
  float Z = cdf_normal((p[1]-p[2])/p[3],p) - aa;
  return (cdf_normal(x,p) - aa)/ Z;
}

// uniform for prior_fmt
static float trunc_random_uni(float *p)
{
  MYREAL u = UNIF_RANDUM();
  return (float) ((double) p[0] + (double) (p[1]-p[0]) * u);
}

// uniform for prior_fmt
static float trunc_cdf_uni(float x, float *p)
{
  //x==(y-p[0])/(p[1]-p[0])
  return x * (p[1] - p[0]) + p[0];
}

// log-uniform for prior_fmt: a draw and the quantile x (start values);
// they fell to the uniform ones, so a log-uniform prior started at the
// arithmetic middle of [min, max]
static float trunc_random_logunif(float *p)
{
  MYREAL u = UNIF_RANDUM();
  if (p[0] <= 0.0f)
    return trunc_random_uni(p);
  return (float) exp(log((double) p[0]) + (log((double) p[1]) - log((double) p[0])) * u);
}

static float trunc_cdf_logunif(float x, float *p)
{
  if (p[0] <= 0.0f)
    return trunc_cdf_uni(x, p);
  return (float) exp(log((double) p[0]) + (log((double) p[1]) - log((double) p[0])) * (double) x);
}

// uniform for prior_fmt
static float trunc_random_exp(float *p)
{
  MYREAL u = UNIF_RANDUM();
  float r = (float) (-log(u) * (double) p[2]);
    while(r < p[0] || r > p[1])
      {
	u = UNIF_RANDUM();
	r = (float) (-log(u) * (double) p[2]);
      }
    return r;
}

// uniform for prior_fmt
static float trunc_cdf_exp(float x, float *p)
{
  double lambda = 1.0/ (double) p[2];
  //float cdfx = 1.0 - exp(-lambda * x);
  double cdfa =  (1.0 - exp(-lambda * (double) p[0]));
  double cdfb =  (1.0 - exp(-lambda * (double) p[1]));
  //return cdfx/(cdfb-cdfa);
  return (float) (-log((double) -x * (cdfb-cdfa) + 1.0)/lambda);
}

static float trunc_random_gamma(float *p)
{
  MYREAL alpha = (double) p[2];
  MYREAL beta = (double) p[3];
  return  (float) trunc_gamma_rand(alpha,beta,(double) p[0],(double) p[1]);
}

static float trunc_random_beta(float *p)
{
  MYREAL alpha = (double) p[2];
  MYREAL beta = (double) p[3];
  return  (float) ((double) p[0] + ((double) p[1] - (double) p[0]) * random_beta(alpha,beta));
}

static double bisection(int n, double a, double b, double tol, float p[], float x) {
  MYREAL alpha = (double) p[2];
  MYREAL beta = (double) p[3];
  if (beta < SMALLEPSILON)
    {
      beta = SMALLEPSILON;
    }
  MYREAL Z = cdf_gamma(alpha, beta, (double) p[1]) -cdf_gamma(alpha, beta, (double) p[0]);
  float fa = (float) (cdf_gamma(alpha, beta, a)/Z - (double) x);
  //float fb = (float) cdf_gamma(alpha, beta, b)/Z - x;
  double     c = (a + b) / 2.0;
  float fc;
  int count = 0;
  
  while (((b - a) > tol) && (count++ < n)) 
    {
      c = (a + b) / 2.0;
      fc = (float) (cdf_gamma(alpha, beta, c)/Z - (double) x);
      if (fc < 0.0f) 
	{
	  if (fa < 0.0f) 
	    {
	      a = c;
	      fa = fc;
	    } 
	  else 
	    {
	      b = c;
	      //fb = fc;
	    }
	} 
      else 
	{
	  if (fa >= 0.0f) 
	    {
	      a = c;
	      fa = fc;
	    } 
	  else 
	    {
	      b = c;
	      //fb = fc;
	    }
	}
    }
  return c;
}

// pdf_beta(x, a, b) = (x**(a-1) * (1-x)**(b-1)) / beta(a, b)
// logpdf_beta: log(x) * (a-1) + log(1-x) * (b-1) - logbeta(a,b)
// logbeta: logbeta(a, b) = lngamma(a) +  lngamma(b) -  lngamma(a+b)
MYREAL logpdf_beta(MYREAL a, MYREAL b, MYREAL x)
{
  if (a>0.0 && b> 0.0 && x>0.0)
    {
      double logx = LOG(x);
      double logx1 = LOG(1.0-x);
      double val = logx * (a-1.0) + logx1 * (b-1.0) - (LGAMMA(a) + LGAMMA(b) - LGAMMA(a+b));
      //printf("logpdf_beta %f %f\n",val,LGAMMA(a+b));
      return val;
    }
  else 
    return (double) -HUGE;
}

// beta prior rescaled to [xmin, xmax]: Beta(a, b) of y = (x - xmin)/(xmax - xmin)
MYREAL logpdf_scaledbeta(MYREAL a, MYREAL b, MYREAL  xmin, MYREAL xmax, MYREAL x)
{
  const double span = xmax - xmin;
  if (x < xmin || x > xmax || span <= 0.0)
    return (double) -HUGE;
  double y = (x - xmin) / span;
  /* the end points have measure zero; keep the logs finite there */
  if (y < 1e-12)
    y = 1e-12;
  if (y > 1.0 - 1e-12)
    y = 1.0 - 1e-12;
  return logpdf_beta(a, b, y) - log(span);
}


/* quantile x of the rescaled beta (used for start values) */
static float trunc_cdf_beta(float x, float *p)
{
  double lo = 0.0, hi = 1.0;
  int i;
  for (i = 0; i < 60; i++)
    {
      const double y = 0.5 * (lo + hi);
      if (beta_cdf((double) p[2], (double) p[3], y) < (double) x)
        lo = y;
      else
        hi = y;
    }
  return (float) ((double) p[0] + ((double) p[1] - (double) p[0]) * 0.5 * (lo + hi));
}

static float trunc_cdf_gamma(float x, float *p)
{
  return  (float) (bisection(100, (double) p[0], (double) p[1], 0.0001, p, x)); 
}



static MYREAL logpdf_gamma(MYREAL a, MYREAL b, MYREAL x)
{
  if (a>0.0 && b> 0.0)
    return -(x/b) - a*log(b) + (-1 + a)*log(x) - LGAMMA(a);
  else 
    return (double) -HUGE;
}

MYREAL cdf_gamma(MYREAL a, MYREAL b, MYREAL x)
{
  //Gamma[a, 0, xmax/b]/Gamma[a]
  return incompletegamma(x/b,a);
}

double beta_cdf(double a, double b, double x)
{
  int n=1000;
  double beta_ab = exp(logpdf_beta(a, b, x)); 
  double beta_x = incompletebeta(x,a,b,n);
  double betacdf = beta_x / beta_ab;
  return betacdf;
}


//incomplete beta using chatgpt testing with mathematica
// this uses a simple simpson rule to approx the integral
// and chatgpt o1 deems this a naive approach
double incompletebeta(double x, double a, double b, int n) {
    double sum = 0.0;
    //double h = x / n;
    double h = x / n;
    for (int i = 0; i < n; i++) {
      double t = (i+0.5) * h;
        double logterm = log(t)*(a - 1) + log(1 - t) * (b - 1);
	double term = exp(logterm);
        //if (i == 0 || i == n-1) {
	sum += term * h;
        //} else if (i % 2 == 0) {
        //    sum += 2. * term;
        //} else {
        //    sum += 4. * term;
	//}
    }
    //return (h / 3.) * sum;
    //printf("INCOMPLETEBETA: %f %f %f %f\n",h * sum, x ,a,b);
    return sum;
}

MYREAL logpdf_truncgamma(MYREAL a, MYREAL b, MYREAL  xmin, MYREAL xmax, MYREAL x)
{
  if((x > xmin) && (x <= xmax))
    return logpdf_gamma(a,b,x)-log(cdf_gamma(a,b,xmax)-cdf_gamma(a,b,xmin));
  else 
    return (double) -HUGE;
}


static MYREAL mean_truncgamma(MYREAL alpha, MYREAL beta, MYREAL lower, MYREAL upper)
{
  MYREAL n1, n2, d1, d2;
  MYREAL m=0;
  MYREAL nom;
  MYREAL denom;
  //1>  beta*(Gamma(1+alpha,lower/beta,upper/beta)/Gamma(alpha,lower/beta,upper/beta)
  //2> (beta*(Gamma(1 + alpha,upper/beta) - Gamma(1 + alpha,lower/beta)))/
  //   (Gamma(alpha,upper/beta) - Gamma(alpha,lower/beta));
  // 1 and 2 should be the same
  // 
  n1 = logincompletegamma(upper/beta,1+alpha);
  n2 =  logincompletegamma(lower/beta,1+alpha);
  d1 = logincompletegamma(upper/beta,alpha);
  d2 =  logincompletegamma(lower/beta,alpha);
  nom = (1.0 - exp(n2-n1));
  denom = exp(d1-n1) - exp(d2-n1);
  if ((denom == 0.0) && (nom == 0.0))
    return beta * alpha;
  else
    m = beta * alpha * nom / denom;
  return m;
}


MYREAL find_beta_truncgamma(MYREAL mean, MYREAL alpha, MYREAL lower, MYREAL upper)
{
  /* from wikipedia:
     INPUT: Function f, endpoint values a, b, tolerance TOL, maximum iterations NMAX
     CONDITIONS: a < b, either f(a) < 0 and f(b) > 0 or f(a) > 0 and f(b) < 0
     OUTPUT: value which differs from a root of f(x)=0 by less than TOL
     N ← 1
     While N ≤ NMAX { limit iterations to prevent infinite loop
     c ← (a + b)/2 new midpoint
     If (f(c) = 0 or (b – a)/2 < TOL then { solution found
     Output(c)
     Stop
     }
     N ← N + 1 increment step counter
     If sign(f(c)) = sign(f(a)) then a ← c else b ← c new interval
     }
     Output("Method failed.") max number of steps exceeded  
  */
  MYREAL tolerance = EPSILON;
  MYREAL nmax = 1000;
  long n=1;
  MYREAL beta = (upper+lower)* 0.5; /*=c in readme*/
  MYREAL fbeta;
  MYREAL fa;
  MYREAL a = 0.0;  //was lower
  MYREAL b = upper*2.0; // was upper
  //return mean/alpha;
  if (a==0.0)
    a += SMALLEPSILON;
  while (n<= nmax)
    {
      beta = (a+b)/2.0;
      fbeta = mean_truncgamma(alpha,beta,0.0, (double) HUGE) - mean; // see fa   
      if(fbeta  == 0.0 || (b-a)/2. < tolerance)
	{
	  //printf("beta=%f\n",beta);
	  return beta;
	}
      n += 1;
      fa = mean_truncgamma(alpha,a,0.0,(double) HUGE) - mean; //lower,upper replaced 
      // with 0 and large value to allow better mean recovery with tight lower,upper bounds    
      if(((fbeta > 0.0) && (fa < 0.0)) || ((fbeta<0.0) && (fa>0.0)))
	b = beta;
      else
	a = beta;
    }
  warning("limit reached without achieving necessary accuracy");
  //printf("beta=%f --------------\n",beta);
  return beta;
}


/*void use_hyperprior_mean(world_fmt * world)
{
  long numpop2 = world->numpop2;
  long numparam = numpop2 + bayes->mu+ world->species_model_size * 2;
  bayes_fmt * bayes = world->bayes;
  double hyperp = bayes->hyperp;
  for (i=0; i < numparam; i++)
    {
      
    }
    }*/



void init_hyperpriorrecord(hyper_fmt ** hyperp,long numparam)
{
  long i;
  (*hyperp) = (hyper_fmt *) mycalloc(numparam, sizeof(hyper_fmt));
  for(i=0;i<numparam;i++)
    {
      onepass_mean_std_start(&(*hyperp)[i].alpha, &(*hyperp)[i].alphastd, &(*hyperp)[i].alphan);
      onepass_mean_std_start(&(*hyperp)[i].mean, &(*hyperp)[i].meanstd, &(*hyperp)[i].meann);
    }
}

static void hyper_normal(MYREAL *mean, MYREAL *std, MYREAL origmean, MYREAL origstd, MYREAL lower, MYREAL upper, MYREAL factor)
{
  // use a normal to draw new means, alpha, and then recalculate beta
  // using the original prior mean as the mean and std of the normal
  MYREAL nmean = normal_rand(origmean,factor*origmean);
  MYREAL nstd = normal_rand(origstd,factor*origstd);
  while (nstd <= EPSILON)
    {
      nstd = normal_rand(origstd,origstd);
    }
  while ((nmean <= lower) || (nmean > upper))
    {
      nmean = normal_rand(origmean,origmean);
    }
  *mean = nmean;
  *std = nstd;
}

static void hyper_gamma(MYREAL *alpha, MYREAL *beta, MYREAL origmean, MYREAL origalpha, MYREAL lower, MYREAL upper, MYREAL factormean, MYREAL factoralpha)
{
  // use a normal to draw new means, alpha, and then recalculate beta
  // using the original prior mean as the mean and std of the normal
  MYREAL nmean = normal_rand(origmean,factormean*origmean);
  MYREAL nalpha = origalpha;
  if(factoralpha>0.0)
    {
      nalpha = normal_rand(origalpha,factoralpha*origalpha);
      while (nalpha < lower || nalpha > upper)
	{
	  nalpha = normal_rand(origalpha, factoralpha*origalpha);
	    }
    }
  while (nmean < lower || nmean > upper)
    {
      nmean = normal_rand(origmean,factormean*origmean);
    }
  MYREAL nbeta = find_beta_truncgamma(nmean,nalpha,lower,upper);
  //printf("%i> %c nmean=%f origmean=%f alpha=%f, beta=%f\n", myID, nmean < origmean ? '-' : '+', nmean, origmean, nalpha, nbeta);
  *alpha = nalpha;
  *beta = nbeta;

}

void hyper_gamma_record(MYREAL alpha, MYREAL beta, hyper_fmt * hg)
{
  onepass_mean_std_calc(&hg->alpha,&hg->alphastd,&hg->alphan,alpha);
  onepass_mean_std_calc(&hg->mean,&hg->meanstd,&hg->meann,alpha*beta);
}

void hyper_report(world_fmt *world, bayes_fmt *bayes)
{
  hyper_fmt *hyperp = bayes->hyperp;
  long i;
  fprintf(world->outfile, "Hyperpriors are active\n");
  fprintf(world->outfile, "----------------------\n");
  fprintf(world->outfile, "Hyper prior is distributed: Normal(priormean,%f*std)\n",bayes->hyperfactormean);  
  fprintf(world->outfile, "                            Normal(prioralpha,%f*std)\n",bayes->hyperfactoralpha);
  fprintf(world->outfile, "Parameter     PriorMean Std  PriorAlpha   Std     N\n");
  for (i=0;i<bayes->numparams;i++)
    {
      fprintf(world->outfile,"%li        %f  %f  %f %f %li\n", 
	      i+1, hyperp->mean, hyperp->meanstd, 
	      hyperp->alpha, hyperp->alphastd, 
	      hyperp->alphan);
    }
}

///
/// Gamma prior retrieve a new value from a truncated gamma between lower and upper
/// currently does not use the old parameter, but this 
MYREAL propose_gamma_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  (void) param;
  (void) r;
  MYREAL rr;
  bayes_fmt *bayes = world->bayes;
  // test with delta
  // const MYREAL delta = bayes->delta[which];
  // const MYREAL l = param - delta;
  // const MYREAL u = param + delta;
  // const MYREAL lower = l < bayes->minparam[which] ? bayes->minparam[which] : l;
  // const MYREAL upper = u > bayes->maxparam[which] ? bayes->maxparam[which] : u;
  const MYREAL lower = bayes->minparam[which];
  const MYREAL upper = bayes->maxparam[which]; 
  MYREAL alpha = bayes->alphaparam[which];
  MYREAL beta = bayes->betaparam[which];
  if (bayes->hyperprior && bayes->hyperp[which].count++ % bayes->hyperinterval == 0)
    {
      const MYREAL mean = bayes->meanparam[which];
      hyper_gamma(&alpha, &beta, mean, bayes->alphaorigparam[which], lower, upper,bayes->hyperfactormean,bayes->hyperfactoralpha);
      bayes->alphaparam[which] = alpha;
      bayes->betaparam[which] = beta;
      hyper_gamma_record(alpha,beta, &bayes->hyperp[which]);
    }
  //rr = trunc_gamma_rand(alpha, beta, param-delta, param+delta);
  rr = trunc_gamma_rand(alpha, beta, lower, upper);
  //while (!rule_check(rr,which, world))
  //    rr = trunc_gamma_rand(alpha, beta, lower, upper);
  return rr;
}

///
/// Windowed counterpart of propose_gamma_newparam(): instead of an independence
/// draw over the whole [min,max] range, propose a local reflected-window
/// Metropolis move (see propose_reflect_window()). Because the proposal is no
/// longer the target distribution itself, log_prior_ratio_wexp()/
/// log_prior_ratio_wgamma() must (and do) compute the real truncated-gamma
/// density ratio between old and new instead of relying on the
/// independence-sampler cancellation that EXPPRIOR/GAMMAPRIOR use.
/// Still runs the hyperprior alpha/beta update so hyperpriors keep working
/// for the windowed (W-prefixed) prior kinds too.
static MYREAL propose_windowed_gamma_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
  const MYREAL lower = bayes->minparam[which];
  const MYREAL upper = bayes->maxparam[which];
  if (bayes->hyperprior && bayes->hyperp[which].count++ % bayes->hyperinterval == 0)
    {
      MYREAL alpha = bayes->alphaparam[which];
      MYREAL beta = bayes->betaparam[which];
      const MYREAL mean = bayes->meanparam[which];
      hyper_gamma(&alpha, &beta, mean, bayes->alphaorigparam[which], lower, upper,bayes->hyperfactormean,bayes->hyperfactoralpha);
      bayes->alphaparam[which] = alpha;
      bayes->betaparam[which] = beta;
      hyper_gamma_record(alpha,beta, &bayes->hyperp[which]);
    }
  return propose_reflect_window(param, lower, upper, r, bayes->delta[which]);
}

///
/// Beta prior retrieve a new value from a truncated beta between lower and upper
/// currently does not use the old parameter 
MYREAL
propose_beta_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  (void) param;
  (void) r;
  bayes_fmt *bayes = world->bayes;
  MYREAL minparam = bayes->minparam[which];
  //MYREAL delta = bayes->delta[which];
  MYREAL maxparam = bayes->maxparam[which];
  MYREAL alpha = bayes->alphaparam[which];
  MYREAL beta = bayes->betaparam[which];
  MYREAL np = minparam + (maxparam - minparam) * random_beta(alpha,beta);
  //printf("betaprior: %f %f - %f %f %f\n",np,minparam,maxparam,alpha, beta);
  return np;
}

///
/// Windowed beta prior: local reflected-window move instead of an
/// independence draw from the truncated beta (see propose_beta_newparam()
/// and propose_reflect_window()). log_prior_ratio_wbeta() supplies the real
/// beta density ratio needed because the proposal is no longer the target.
MYREAL
propose_wbeta_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
  const MYREAL lower = bayes->minparam[which];
  const MYREAL upper = bayes->maxparam[which];
  return propose_reflect_window(param, lower, upper, r, bayes->delta[which]);
}

///
/// Windowed normal prior: local reflected-window move instead of an
/// independence draw from normal_rand() (see propose_normal_newparam()).
MYREAL
propose_wnormal_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
  const MYREAL lower = bayes->minparam[which];
  const MYREAL upper = bayes->maxparam[which];
  return propose_reflect_window(param, lower, upper, r, bayes->delta[which]);
}

///
/// Hastings ratio calculator for gamma distribution
/// P(new -> old)    P(old)
/// ------------- = -------
/// P(old -> new)    P(new)
/// cancels with log_prior_gamma -> 0.0
MYREAL hastings_ratio_gamma(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) oldparam;
  (void) delta;
  (void) r;
  if((newparam > bayes->maxparam[whichparam]) || (newparam < bayes->minparam[whichparam]))
    return (double) -HUGE;
  else
      return 0.;
    }

///
/// Hastings ratio calculator for beta distribution
/// P(new -> old)    P(old)
/// ------------- = -------
/// P(old -> new)    P(new)
/// propose_beta_newparam() is an independence sampler that draws directly
/// from the truncated Beta(alpha,beta) target, so this must return the real
/// P(old)/P(new) ratio -- it needs to cancel log_prior_ratio_beta()'s real
/// P(new)/P(old) ratio so the combined acceptance-ratio contribution is 1
/// (log 0), same as any independence sampler. This was previously hardcoded
/// to 0 (leaving the dead code below uncommented as a "test"), which left
/// log_prior_ratio_beta()'s density ratio uncancelled: BETAPRIOR's
/// acceptance step was effectively counting the prior ratio an extra time.
MYREAL hastings_ratio_beta(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) delta;
  (void) r;
  long i = whichparam;
  if((newparam > bayes->maxparam[whichparam]) || (newparam < bayes->minparam[whichparam]))
    return (double) -HUGE;
  else
    {
      double a = bayes->alphaparam[i];
      double b = bayes->betaparam[i];
      return logpdf_scaledbeta(a,b,bayes->minparam[i],bayes->maxparam[i],oldparam) -
      	logpdf_scaledbeta(a,b,bayes->minparam[i],bayes->maxparam[i],newparam);
    }
}

///
/// Hastings ratio calculator for the windowed beta/normal proposals: the
/// reflected-window move is symmetric (q(old|new) == q(new|old)), so the
/// Hastings term is 0 -- the target shape is accounted for separately in
/// log_prior_ratio_wbeta()/log_prior_ratio_wnormal().
MYREAL hastings_ratio_wbeta(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
    return 0.;
}

MYREAL hastings_ratio_wnormal(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
    return 0.;
}

/// Log Prior gamma distribution ratios between old and new parameter:
// cancels with hastings ratio
MYREAL log_prior_ratio_beta(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
  (void) oldparam;
  long i = which;
  if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
    return (double) -HUGE;
  else
    {
      double a = bayes->alphaparam[i];
      double b = bayes->betaparam[i];
      /* the same density as hastings_ratio_beta(), so an independence
         draw from the prior is always accepted */
      return logpdf_scaledbeta(a,b,bayes->minparam[i],bayes->maxparam[i],newparam) -
        logpdf_scaledbeta(a,b,bayes->minparam[i],bayes->maxparam[i],oldparam);
    }
}


///
/// Log Prior gamma distribution ratios between old and new parameter:
/// cancels with hastings ratio
MYREAL log_prior_ratio_gamma(MYREAL newparam, MYREAL oldparam, bayes_fmt * bayes, long which)
{
  (void) oldparam;
  if((newparam > bayes->maxparam[which]) || (newparam < bayes->minparam[which]))
    return (double) -HUGE;
  else
    return 0.;
}

///
/// Gamma prior distribution for theta or migration rate used in heating acceptance
/// uses pdf_truncgamma(a,b,min,max,x)
MYREAL log_prior_gamma(world_fmt *world, long numparam)
{
  //  long frompop;
  //long topop;
  MYREAL p0;
  long numpop = world->numpop;
  long start = ((numparam <= numpop || numpop==1) ? 0 : numpop);
  long stop = ((start == numpop) ? world->numpop2 : numpop);
  long i;
  MYREAL * param0 = world->param0;
  bayes_fmt * bayes = world->bayes;
  MYREAL a;
  MYREAL b;
  MYREAL val=0.0;
  for(i = start; i < stop; i++)
    {
      if(!strchr("0c", world->options->custm2[i]))
	{
	  //@@if(i>=numpop)//@@ && !world->options->usem)
	  //@@  {
#ifndef PRIORTEST 
	      //@@     m2mm(i,numpop,&frompop,&topop);
#endif
	      //@@p0 = param0[i] * param0[topop];
	  //@@ }
	  //@@else
	  //@@{
	      p0 = param0[i];
	      //@@  }

	  if((p0 > bayes->maxparam[i]) || (p0 < bayes->minparam[i]))
	    return (double) -HUGE;
	  else
	    {
	      a = bayes->alphaparam[i];
	      b = bayes->betaparam[i];
	      val += logpdf_truncgamma(a,b,bayes->minparam[i],bayes->maxparam[i],p0);
	      //old!! val += -p0 * ib + a * log(ib) + (a - 1.) * log(p0) - LGAMMA(a);
	    }
	}
    }
  return val;
}

///
/// 
MYREAL log_prior_gamma1(world_fmt *world, long numparam, MYREAL val)
{
  bayes_fmt * bayes = world->bayes;
  MYREAL retval;
  MYREAL a = bayes->alphaparam[numparam];
  MYREAL b = bayes->betaparam[numparam]; 
  retval =  logpdf_truncgamma(a,b,bayes->minparam[numparam],bayes->maxparam[numparam],val);
  return retval;
}

///
/// Beta prior distribution for theta or migration rate used in heating acceptance
/// uses logpdf_scaledbeta(a,b,min,max,x)
MYREAL log_prior_beta(world_fmt *world, long numparam)
{
  //  long frompop;
  //long topop;
  MYREAL p0;
  long numpop = world->numpop;
  long start = ((numparam <= numpop || numpop==1) ? 0 : numpop);
  long stop = ((start == numpop) ? world->numpop2 : numpop);
  long i;
  MYREAL * param0 = world->param0;
  bayes_fmt * bayes = world->bayes;
  MYREAL a;
  MYREAL b;
  MYREAL val=0.0;
  //warning("log_prior_beta needs fixing because we do not want to use it in this context");
  for(i = start; i < stop; i++)
    {
      if(!strchr("0c", world->options->custm2[i]))
	{
	  p0 = param0[i];
	  if((p0 > bayes->maxparam[i]) || (p0 < bayes->minparam[i]))
	    return (double) -HUGE;
	  else
	    {
	      a = bayes->alphaparam[i];
	      b = bayes->betaparam[i];
	      val += logpdf_scaledbeta(a,b,bayes->minparam[i],bayes->maxparam[i],p0);
	      //old!! val += -p0 * ib + a * log(ib) + (a - 1.) * log(p0) - LGAMMA(a);
	    }
	}
    }
  return val;
}

///
/// 
MYREAL log_prior_beta1(world_fmt *world, long numparam, MYREAL val)
{
  bayes_fmt * bayes = world->bayes;
  MYREAL retval;
  MYREAL a = bayes->alphaparam[numparam];
  MYREAL b = bayes->betaparam[numparam]; 
  retval =  logpdf_scaledbeta(a,b,bayes->minparam[numparam],bayes->maxparam[numparam],val);
  return retval;
}


///////////////////////////////////////////////////////////////////////
// generic reflected-window move
///
/// Symmetric local Metropolis step: new = param + (U-0.5)*delta, reflected
/// back into [minparam,maxparam] if it overshoots. This is purely a
/// PROPOSAL mechanic -- it says nothing about the target distribution's
/// shape, so it is valid as the proposal for any prior kind as long as the
/// acceptance step (log_prior_ratio_*) supplies the correct target-density
/// ratio. Coding based on Rasmus Nielsen, verified with mathematica.
MYREAL propose_reflect_window(MYREAL param, MYREAL minparam, MYREAL maxparam, MYREAL *r, MYREAL delta)
{
  MYREAL thisdelta;
  MYREAL rr;
  MYREAL np=0.0;
  *r = UNIF_RANDUM();
  rr = (*r) - 0.5;
  thisdelta = rr * delta;
  np = param + thisdelta;
  /* reflect until inside: a window wider than the interval (divergence
     moves inside the order bounds) can cross both bounds, and the caller
     clamps what is left outside, a point mass on the bound */
  if (maxparam > minparam)
    {
      long bounce = 0;
      while ((np > maxparam || np < minparam) && bounce++ < 1000)
        {
          if (np > maxparam)
            np = 2. * maxparam - np;
          else
            np = 2. * minparam - np;
        }
    }
  return np;
}

///
/// Uniform flat prior: the reflected-window move IS the correct proposal
/// here because the target is flat, so no separate density-ratio
/// correction is needed (see log_prior_ratio_uni()).
/// the correlation among values is dependent on delta
MYREAL propose_uniform(MYREAL param, MYREAL minparam, MYREAL maxparam, MYREAL *r, MYREAL delta)
{
  return propose_reflect_window(param, minparam, maxparam, r, delta);
}

MYREAL
propose_uni_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
  MYREAL minparam = bayes->minparam[which];
  MYREAL delta = bayes->delta[which];
  MYREAL maxparam = bayes->maxparam[which];
  MYREAL np = propose_uniform(param, minparam, maxparam, r, delta);
  //while (!rule_check(np,which, world))
  //  {
  //    np = propose_uniform(param, minparam, maxparam, r, delta);
  //  }
  return np;
}

///
/// log-uniform prior: window of width delta on log(param), reflected at the
/// bounds; symmetric in log(param)
MYREAL propose_logunif_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
  return EXP(propose_reflect_window(LOG(param), LOG(bayes->minparam[which]),
                                    LOG(bayes->maxparam[which]), r, bayes->delta[which]));
}

///
/// Hastings ratio of the log-scale window: q(old|new)/q(new|old) = new/old,
/// which cancels the prior ratio old/new
MYREAL hastings_ratio_logunif(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
  return LOG(newparam / oldparam);
}

///
/// multiplier move for a LOGUNIFORMPRIOR: there delta is the window width
/// on log(param) already, so it is the multiplier's lambda; reflected in
/// log space as in propose_mult_newparam()
MYREAL
propose_mult_log_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  const MYREAL minparam = world->bayes->minparam[which];
  const MYREAL maxparam = world->bayes->maxparam[which];
  const MYREAL multiplier = EXP(world->bayes->delta[which] * ((*r) - 0.5));
  MYREAL np = multiplier * param;
  long bounce = 0;
  (*r) = multiplier;
  while((np > maxparam || (minparam > 0.0 && np < minparam)) && bounce++ < 100)
    {
      if (np > maxparam)
        np = maxparam * maxparam / np;
      else
        np = minparam * minparam / np;
    }
  return np;
}

///
/// Hastings ratio calculator for uniform distribution
MYREAL hastings_ratio_uni(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;

    //  return  (newparam - oldparam)/bayes->priormean[whichparam];
    return 0.;
}


///////////////////////////////////////////////////////////////////////
// exponential prior
/// \brief Exponential prior distribution
/// exponential prior distribution using the gamma prior with alpha=1
///
MYREAL
propose_exp_newparam (MYREAL param, long which, world_fmt *world,  MYREAL * r)
{
  MYREAL rr = propose_gamma_newparam (param, which, world, r);
  //while (!rule_check(rr,which, world))
  //  {
  //    *r = UNIF_RANDUM();
  //    rr = propose_gamma_newparam (param, which, world, r);
  //  }
  return rr;
}

///
/// Hastings ratio calculator for exponential distribution
MYREAL hastings_ratio_exp(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
    return 0.;
}


///
/// Windowed exponential prior: proposes a local reflected-window move around
/// the old parameter (see propose_windowed_gamma_newparam()), instead of
/// redrawing from the whole [min,max] range like propose_exp_newparam() does.
MYREAL
propose_expb_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  return propose_windowed_gamma_newparam (param, which, world, r);
}

///
/// Hastings ratio calculator for the windowed exponential proposal: the
/// reflected-window move is symmetric (q(old|new) == q(new|old)), so the
/// Hastings term is 0 regardless of the (now non-flat) target -- the target
/// shape is accounted for separately in log_prior_ratio_wexp().
MYREAL hastings_ratio_expb(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;

    return 0.;
}

///
/// Windowed gamma prior: same reflected-window proposal as propose_expb_newparam()
/// but for an arbitrary (not fixed alpha=1) truncated gamma target.
MYREAL
propose_wgamma_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  return propose_windowed_gamma_newparam (param, which, world, r);
}

///
/// Hastings ratio calculator for the windowed gamma proposal: symmetric
/// reflected-window move, so 0 as with hastings_ratio_expb() -- see there.
MYREAL hastings_ratio_wgamma(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;

    return 0.;
}

///////////////////////////////////////////////////////////////////////
// Multiplier prior (not working?)
///
/// Multiplier move, the parameter is multiplied with the rate 1/(lambda*m)
///
/// Requirements:
///     a < m < b
///     a = 1/b
///
///
MYREAL
propose_mult_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
    const MYREAL delta = world->bayes->delta[which];
    const MYREAL minparam = world->bayes->minparam[which];
    const MYREAL maxparam = world->bayes->maxparam[which];
    MYREAL multiplier;  // minmult < multiplier < maxmult
    // delta is a WINDOW WIDTH in the units of the parameter, but a multiplier
    // bound has to be DIMENSIONLESS. Using b = 1 + delta directly conflated the
    // two and produced b = 1.05 for Theta (uniform 0..0.1, delta 0.05) but
    // b = 2001 for M (exponential, default delta = (max+min)/10 = 2000) -- far
    // too timid and far too wild respectively. Multipliers of ~2000 drive the
    // migration rate in time_to_coalmig() so high that migration events pile up
    // at indistinguishable times and collide with internal node times.
    // Expressing delta as a FRACTION of the prior range makes it dimensionless
    // while keeping the tuning direction (larger delta == larger moves):
    //     b = 1 + delta/(max-min),  so b in (1,2] for delta within the range.
    MYREAL span = maxparam - minparam;
    MYREAL relative = (span > 0.0) ? (delta / span) : 0.5;
    MYREAL maxmult;
    if (relative > 1.0)
      relative = 1.0;
    if (relative < 0.0001)
      relative = 0.0001;   // b == 1 would freeze the parameter
    maxmult = 1.0 + relative;
    //MYREAL minmult = 1/maxmult;
    MYREAL lambda = 2. * log(maxmult); // tuning parameter \lambda = 2 ln(b)
    MYREAL np;
    multiplier = EXP(lambda * ((*r) - 0.5));	
    np = multiplier * param;
    (*r) = multiplier;
    
    /* reflect at both bounds in log space (symmetric in u = log x): a
       value below the minimum was clamped to it by the caller, a point
       mass there */
    long bounce = 0;
    while((np > maxparam || (minparam > 0.0 && np < minparam)) && bounce++ < 100)
      {
	if (np > maxparam)
	  np = maxparam * maxparam / np;
	else
	  np = minparam * minparam / np;
      }
    //while (!rule_check(np,which, world))
    //{
    //	*r = UNIF_RANDUM();
    //	multiplier = EXP(lambda * ((*r) - 0.5));	
    //	np = multiplier * param;
    //	(*r) = multiplier;
    //	
    //	while(np > maxparam)
    //	  {
    //	    np = maxparam * maxparam / np;
    //	  }
    //}
    return np;
}

///
/// Hastings ratio calculator for exponential distribution with multiplicator
/// using the old parameter as mean value
/// simply the jacobian from x->param, matrix if derivatives [should be seocnd right?]
/// [check this with the green paper]
/// first derivatives
MYREAL hastings_ratio_mult(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
    // The multiplier move is a symmetric random walk in u=log(x): propose
    // u' = u + log(m) with log(m) ~ U(-lambda/2,lambda/2). Reflection off the
    // upper bound in propose_mult_newparam() (np = maxparam^2/np) is also
    // symmetric in u, so the proposal ratio in u-space is 1 and the whole
    // correction is the Jacobian of x=exp(u), i.e. dx/du = x:
    //
    //     log(hastings) = log(x_new) - log(x_old)
    //
    // This equals log(m) ONLY when no reflection occurred; after a reflection
    // x_new = maxparam^2/(m*x_old), so returning log(m) (the old behaviour)
    // used the wrong Jacobian for every reflected proposal. Using the
    // parameters directly is correct in both cases.
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
  return log(newparam) - log(oldparam);
}


///////////////////////////////////////////////////////////////////////
// ratio normal prior

MYREAL log_prior_ratio_normal(MYREAL newparam,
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

MYREAL log_prior_normal(world_fmt *world, long numparam)
{
    MYREAL val = world->param0[numparam];
    return log_prior_normal1(world,numparam,val);
}
///
/// normal prior distribution truncated to [min, max]: the log density of
/// Normal(mean, std) divided by its mass in [min, max]
MYREAL log_prior_normal1(world_fmt *world, long numparam, MYREAL val)
{
    bayes_fmt * bayes = world->bayes;
    long i = numparam;
    const MYREAL mean = bayes->meanparam[i];
    const MYREAL std = bayes->alphaparam[i];
    if((val > bayes->maxparam[i]) || (val < bayes->minparam[i]) || std <= 0.0)
      return (double) -HUGE;
    const MYREAL x = (val - mean) / std;
    const MYREAL q = 1.0 / (std * SQRT2);
    const MYREAL mass = 0.5 * (erf((bayes->maxparam[i] - mean) * q) - erf((bayes->minparam[i] - mean) * q));
    return LOG2PIHALF - log(std) - x*x/2.0 - log(mass);
}

MYREAL hastings_ratio_normal(MYREAL newparam, MYREAL oldparam, MYREAL delta, MYREAL r, bayes_fmt * bayes, long whichparam)
{
  (void) newparam;
  (void) oldparam;
  (void) delta;
  (void) r;
  (void) bayes;
  (void) whichparam;
    return 0.;
}

MYREAL
propose_normal_newparam (MYREAL param, long which, world_fmt *world, MYREAL *r)
{
  bayes_fmt *bayes = world->bayes;
    MYREAL rr = (*r) - 0.5;
    MYREAL lower = bayes->minparam[which];
    //MYREAL meanparam = bayes->meanparam[which];
    MYREAL upper = bayes->maxparam[which];
    MYREAL std = bayes->alphaparam[which]; /* the prior's std (parser stores it in alpha) */
  MYREAL mean = bayes->meanparam[which];
  if (bayes->hyperprior && bayes->hypercount++ % bayes->hyperinterval == 0)
    {
      hyper_normal(&mean, &std, mean, bayes->alphaorigparam[which], lower, upper, 1.0);
    }
    /* an independence draw from the truncated normal: an out-of-range draw
       would be clamped to the bound by the caller (a point mass there) */
    long tries = 0;
    do
      rr = normal_rand(mean,std);
    while ((rr < lower || rr > upper) && ++tries < 100000);
    if (rr < lower || rr > upper)
      rr = param; /* [min, max] holds almost no prior mass: stay */
  return rr;
}


///////////////////////////////////////////////////////////////////////

void set_option_prior(prior_fmt **p, int type, MYREAL mini, MYREAL maxi, MYREAL mean, long bins)
{
  MYREAL b = 10.;
  //(*p) = calloc(1,sizeof(prior_fmt));
  (*p)->next = NULL;
  (*p)->number = -1;
  (*p)->type = type;
  switch(type)
    {
    case THETAPRIOR:
      strcpy((*p)->ptypename,"THETA"); break;
    case MIGPRIOR:
      strcpy((*p)->ptypename,"MIG"); break;
    case SPECIESTIMEPRIOR:
      strcpy((*p)->ptypename,"SPLIT"); break;
    case SPECIESSTDPRIOR:
      strcpy((*p)->ptypename,"SPLITSTD"); break;
    case RATEPRIOR:
      strcpy((*p)->ptypename,"RATE"); break;
    case GROWTHPRIOR:
      strcpy((*p)->ptypename,"GROWTH"); break;
    case MLFPRIOR:
      /* BUG FIX: this case was missing entirely -- find_prior()'s own
         default-fill switch (below in this file) DOES call
         set_option_prior(&result, MLFPRIOR, ...) whenever ML-alpha
         Bayesian estimation is on and no explicit bayes-priors= override
         for MLF exists, which fell through to the "default: error(...)"
         case here and aborted the run. */
      strcpy((*p)->ptypename,"MLF"); break;
    default:
      error("unknown prior in check_bayes_priors()");
      //break;
    }
  (*p)->delta = (maxi-mini)/b;
  (*p)->min = mini;
  (*p)->mean = mean;
  (*p)->max = maxi;
  (*p)->bins = bins;

  //  p->delta = (p->max - p->min)/b;
  (*p)->alpha = -1.0;
}

void is_priorkind(prior_fmt *p, char *priorkind)
{
  // index must track the prior kind values in definitions.h: 0..6 are the
  // direct kinds, 7 (SLICE) intentionally falls back to TOTHER, 8..10 are
  // WGAMMAPRIOR/WBETAPRIOR/WNORMALPRIOR's own text, 11 is unused, 12 is
  // LOGUNIFORMPRIOR.
  const char text[NUMPRIORKIND][PRIORKINDLENGTH] = {TUNIFORMPRIOR, TEXPPRIOR, TWEXPPRIOR, TMULTPRIOR, TGAMMAPRIOR, TNORMALPRIOR, TBETAPRIOR, TOTHER, TWGAMMAPRIOR, TWBETAPRIOR, TWNORMALPRIOR, TOTHER, TLOGUNIFORMPRIOR};
  //const int numkind = NUMPRIORKIND;
  if (p->kind < NUMPRIORKIND)
    strncpy(priorkind,text[p->kind],PRIORKINDLENGTH);
  else
    strncpy(priorkind,TOTHER,PRIORKINDLENGTH);
  return;
}
  

prior_fmt * copy_option_prior(prior_fmt *pmodel, option_fmt *options, MYREAL ratemin)
{
  (void) options;
  prior_fmt * p = (prior_fmt *) calloc(1,sizeof(prior_fmt));
  p->next = NULL;
  p->kind = pmodel->kind;
  p->type = pmodel->type;
  strcpy(p->ptypename, pmodel->ptypename);
  p->number = pmodel->number;
  p->min = pmodel->min+ratemin;
  p->mean = pmodel->mean;
  if (p->mean < p->min)
    p->mean = p->min;
  p->std = pmodel->std;
  p->max = pmodel->max;
  p->delta = pmodel->delta;
  p->alpha = pmodel->alpha;
  p->beta = pmodel->beta;
  p->bins = pmodel->bins;
  return p;
}


prior_fmt * insert_prior(prior_fmt *p, prior_fmt **plist,long *z,option_fmt * options)
{
  prior_fmt *q;
  if (plist[*z]->type == p->type)
    {
      q = copy_option_prior(plist[*z],options,0.0);
      p->next = q;
      p = q;
      (*z)++;
    }
  else
    {
      q = copy_option_prior(p,options,0.0);
      p->next = q;
      p = q;
    }
  return p;
}

prior_fmt * insert_prior_old(option_fmt *options, long index, prior_fmt *p, long type)
{
  (void) index;
  prior_fmt *q, *tmp;
  if (p==NULL)
    return NULL;
  if ((p->next==NULL) || (p->next != NULL &&  p->next->type != type))
    {
      q = copy_option_prior(p, options,0.0);
      tmp = p->next;
      p->next = q;
      q->next = tmp;
      p = q;
    }
  else
    return p->next;
  return p;
}
/*
long count_d(char *s)
{
  long count=0;
  char *t = s;
  while (*t != '\0')
    {
      if (*t == 'd' || *t == 'D')
	count++;
      t++;
    }
  return count;
  }*/


void copy_prior(prior_fmt *target, prior_fmt *source)
{
      target->next = source->next;
      target->kind = source->kind;
      target->type = source->type;
      strcpy(target->ptypename,source->ptypename);
      target->number = source->number;
      target->min = source->min;
      target->mean = source->mean;
      target->std = source->std;
      target->max = source->max;
      target->delta = source->delta;
      target->alpha = source->alpha;
      target->beta = source->beta;
      target->bins = source->bins;
      target->from = source->from;
      target->to = source->to;
      memcpy(target->v,source->v,sizeof(float)*4);
      target->random = source->random;
      target->cdf = source->cdf;
    }

 // find_prior returns an available prior with type this version returns a pointer to bayes_priors
/* the user's prior line for parameter (from, to) of a type: an exact
   "from to" line wins over one with a single "*", which wins over "* *",
   whatever their order in the parmfile (the first matching line used to
   win, so a "* *" line before "THETA 2 2" silently hid it); -1: none */
static long
prior_match (long from, long to, long priortype, option_fmt * options)
{
  prior_fmt * p = options->bayes_priors;
  long i, best = -1, bestscore = 0;
  for (i = 0; i < options->bayes_priors_num; i++)
    {
      long score;
      if (priortype != p[i].type)
        continue;
      if ((p[i].from != -1 && p[i].from != from) || (p[i].to != -1 && p[i].to != to))
        continue;
      score = 1 + (p[i].from != -1) + (p[i].to != -1);
      if (score > bestscore)
        {
          best = i;
          bestscore = score;
        }
    }
  return best;
}

prior_fmt * find_prior_menu(long from, long to, long priortype, option_fmt * options)
{
  prior_fmt * r = NULL;
  long i = prior_match (from, to, priortype, options);
  if (i >= 0)
    return &options->bayes_priors[i];
  // default if no prior found add default:
  //
  options->bayes_priors_num +=1;
  options->bayes_priors = (prior_fmt *) myrealloc(options->bayes_priors, options->bayes_priors_num * sizeof(prior_fmt));
  r = &options->bayes_priors[options->bayes_priors_num-1];
  r->from = from;
  r->to = to;
  r->kind = UNIFORMPRIOR; /* the new entry came from realloc: its kind was unset */
  switch(priortype)
    {
    case THETAPRIOR:
	set_option_prior(&r, THETAPRIOR, SMALLEST_THETA, DNA_GUESS_THETA*10.0, DNA_GUESS_THETA, BAYESNUMBIN);
      break;
    case MIGPRIOR:
	set_option_prior(&r,MIGPRIOR, SMALLEST_MIGRATION, DNA_GUESS_MIG*10.0, DNA_GUESS_MIG, BAYESNUMBIN);
      break;
    case RATEPRIOR:
      set_option_prior(&r,RATEPRIOR, 0.0, RATE_PRIOR_MAX, 1.0, BAYESNUMBIN);
      r->kind = GAMMAPRIOR;
      r->alpha = RATE_PRIOR_SHAPE;
      break;
    case SPECIESTIMEPRIOR:
      set_option_prior(&r,SPECIESTIMEPRIOR, SMALLEST_DNASPECIES, BIGGEST_DNASPECIES, DNA_GUESS_THETA , BAYESNUMBIN);
      break;
    case SPECIESSTDPRIOR:
      set_option_prior(&r,SPECIESSTDPRIOR, SMALLEST_DNASPECIES, BIGGEST_DNASPECIES, DNA_GUESS_THETA , BAYESNUMBIN);
      break;
    case GROWTHPRIOR:
      set_option_prior(&r, GROWTHPRIOR, LOWERGROWTH, 0.0, UPPERGROWTH, BAYESNUMBIN);	   
      break;
    default:
      error("no default prior found");
    }
  return r;
}

/// the built-in default prior of a parameter type (no bayes-priors= line)
void default_prior(long priortype, option_fmt * options, prior_fmt *result)
{
  const boolean seq = strchr(SEQUENCETYPES, (int) options->datatype) != NULL;
  switch(priortype)
    {
    case THETAPRIOR:
      if (seq)
        set_option_prior(&result, THETAPRIOR, SMALLEST_THETA, DNA_GUESS_THETA*10.0, DNA_GUESS_THETA, BAYESNUMBIN);
      else
        set_option_prior(&result, THETAPRIOR, SMALLEST_THETA, ALLELE_GUESS_THETA*10.0, ALLELE_GUESS_THETA, BAYESNUMBIN);
      break;
    case MIGPRIOR:
      if (seq)
        set_option_prior(&result,MIGPRIOR, SMALLEST_MIGRATION, DNA_GUESS_MIG*10.0, DNA_GUESS_MIG, BAYESNUMBIN);
      else
        set_option_prior(&result,MIGPRIOR, SMALLEST_MIGRATION, ALLELE_GUESS_MIG*10.0, ALLELE_GUESS_MIG, BAYESNUMBIN);
      break;
    case RATEPRIOR:
      set_option_prior(&result,RATEPRIOR, 0.0, RATE_PRIOR_MAX, 1.0, BAYESNUMBIN);
      break;
    case SPECIESTIMEPRIOR:  /* replaced in check_bayes_priors() by the largest Theta prior */
      set_option_prior(&result,SPECIESTIMEPRIOR, SMALLEST_DNASPECIES, BIGGEST_DNASPECIES, DNA_GUESS_THETA , BAYESNUMBIN);
      break;
    case SPECIESSTDPRIOR:   /* replaced in check_bayes_priors(), see split_default_prior() */
      set_option_prior(&result,SPECIESSTDPRIOR, SMALLEST_DNASPECIES, BIGGEST_DNASPECIES, DNA_GUESS_THETA , BAYESNUMBIN);
      break;
    case GROWTHPRIOR:
      set_option_prior(&result, GROWTHPRIOR, LOWERGROWTH, UPPERGROWTH, 0.0, BAYESNUMBIN);  
      break;
    case MLFPRIOR:
      set_option_prior(&result, MLFPRIOR, SMALLEST_MLALPHA, BIGGEST_MLALPHA, 1.0, BAYESNUMBIN);
      break;
    default:
      error("no default prior found");
    }
  result->kind = UNIFORMPRIOR;
  if (priortype == RATEPRIOR)
    {
      /* locus rate modifiers are relative rates: a gamma prior centred
         on 1 (the old Uniform(1e-10, 1e10) did not tie them to 1) */
      result->kind = GAMMAPRIOR;
      result->alpha = RATE_PRIOR_SHAPE;
    }
}

 // find_prior copies the prior for parameter (from, to) into result and
 // returns the index of the user's line it came from (-1: the default)
long find_prior(long from, long to, long priortype, option_fmt * options, prior_fmt *result)
{
  long i = prior_match (from, to, priortype, options);
  if (i >= 0)
    {
      copy_prior(result, &options->bayes_priors[i]);
      return i;
    }
  default_prior (priortype, options, result);
  result->from = from;
  result->to = to;
  return -1;
}

/* a user's prior line found no parameter (a population that does not
   exist, a diagonal MIG entry, a matrix entry the model does not have):
   stop instead of running with the default prior */
static void
prior_check_used (option_fmt *options, const long *used, const boolean *looked)
{
  prior_fmt *p = options->bayes_priors;
  long i;
  for (i = 0; i < options->bayes_priors_num; i++)
    {
      if (p[i].from == -1 && p[i].to == -1)
        continue;
      if (p[i].type < 0 || p[i].type >= PRIOR_SIZE || !looked[p[i].type])
        {   /* the model has no parameter of this kind (e.g. MIG with one
               population): the line is kept for other models */
          warning ("bayes-priors= %s %li %li ... ignored: this model has no %s parameters\n",
                   p[i].ptypename, p[i].from + 1, p[i].to + 1, p[i].ptypename);
          continue;
        }
      if (used[i] == 0)
        {
          char msg[LINESIZE];
          snprintf (msg, LINESIZE, "bayes-priors= %s %li %li ... matches no parameter of this model\n"
                    "(population numbers start at 1; MIG <from> <to> needs from != to and\n"
                    "an entry of the custom-migration matrix)",
                    p[i].ptypename, p[i].from + 1, p[i].to + 1);
          usererror (msg);
        }
    }
}

/* default divergence priors (no user line, idx < 0 or a default line):
   SPLIT gets the Theta prior with the largest maximum, SPLITSTD an
   exponential with mean = that maximum and maximum = 10 x that maximum
   (a too narrow spread prior distorted the marginal likelihoods) */
static long
split_default_prior (long idx, prior_fmt *p, const prior_fmt *theta, option_fmt *options)
{
  const long from = p->from;
  const long to = p->to;
  const int type = p->type;
  if (idx >= 0 && options->bayes_priors[idx].number >= 0)
    return idx;
  if (type == SPECIESTIMEPRIOR)
    {
      copy_prior (p, (prior_fmt *) theta);
      p->type = SPECIESTIMEPRIOR;
      strcpy (p->ptypename, "SPLIT");
      p->number = -1;
    }
  else
    {
      set_option_prior (&p, SPECIESSTDPRIOR, 0.0, 10.0 * theta->max, theta->max, BAYESNUMBIN);
      p->kind = EXPPRIOR;
      p->std = p->mean;
    }
  p->from = from;
  p->to = to;
  return idx;
}

/* splitstd-cv: the SPLITSTD prior lines are priors on c = S/D. Keep them in
   options->splitcv_prior (the first call; later calls reuse them, since
   options->bayes_priors then already holds S units) and give S the S-unit
   range [cmin Dmin, cmax Dmax] (bounds, histogram bins, plots). A split
   without its own SPLITSTD line gets c ~ Exp(mean 0.1) on [0, 0.5]. */
static void
splitcv_convert (option_fmt *options, prior_fmt *plist, long np, long z0, long nspecies)
{
  long k;
  const boolean first = (options->splitcv_prior == NULL);
  if (first)
    options->splitcv_prior = (prior_fmt *) mycalloc ((size_t) (np + 1), sizeof (prior_fmt));
  for (k = 0; k < nspecies; k++)
    {
      const long zd = z0 + 2 * k, zs = zd + 1;
      prior_fmt *c = &options->splitcv_prior[zs];
      const prior_fmt *d = &plist[zd];
      prior_fmt *s = &plist[zs];
      if (first)
        {
          copy_prior (c, s);
          if (s->number < 0)
            {   /* no SPLITSTD line: the default c prior */
              c->kind = EXPPRIOR;
              c->min = 0.0;
              c->mean = 0.1;
              c->max = 0.5;
              c->std = c->mean;
              c->delta = 0.05;
              c->alpha = 1.0;
            }
          if (!(c->max > c->min) || c->min < 0.0)
            usererror ("splitstd-cv=YES: the SPLITSTD prior is a prior on c = S/D and needs 0 <= min < max (min %g, max %g)\n",
                       c->min, c->max);
        }
      s->kind = c->kind;
      s->min = c->min * d->min;
      s->max = c->max * d->max;
      s->mean = c->mean * d->mean;
      s->std = c->std * d->mean;
      s->delta = c->delta * d->mean;
      s->alpha = c->alpha;
      if (s->mean <= s->min || s->mean >= s->max)
        s->mean = 0.5 * (s->min + s->max);
    }
}

/* forces whose parameters got the default prior: note it once for the
   "Potential problems" section (Theta and M are not forces) */
static void
note_default_priors (const long *defcount, const long *kindcount, const prior_fmt *defprior)
{
  static boolean done = FALSE;
  const int kinds[] = {RATEPRIOR, SPECIESTIMEPRIOR, SPECIESSTDPRIOR, GROWTHPRIOR, MLFPRIOR};
  const char *names[] = {"Rate among loci", "Divergence time (D)", "Divergence time spread (S)",
                         "Growth", "Mittag-Leffler alpha"};
  size_t k;
  if (done)
    return;
  done = TRUE;
  for (k = 0; k < sizeof (kinds) / sizeof (kinds[0]); k++)
    {
      const prior_fmt *d = &defprior[kinds[k]];
      if (defcount[kinds[k]] == 0)
        continue;
      option_note ("%s: no bayes-priors= line, %li of %li parameters use the default prior %s min=%g mean=%g max=%g",
                   names[k], defcount[kinds[k]], kindcount[kinds[k]], getpriortype (d->kind),
                   (double) d->min, (double) d->mean, (double) d->max);
    }
}

/* joint-priors= (target priors of the joint multi-locus combination): the
   per-locus chains sample under bayes-priors=, the joint combination
   reweights to these; per parameter (the order of check_bayes_priors()),
   kind < 0 = none (the joint uses the parameter's bayes-priors= prior) */
static prior_fmt *jt_prior = NULL;
static long jt_num = 0;
static long *jt_used = NULL;

static long
find_prior_jt (long w, long from, long to, long priortype, option_fmt *options, prior_fmt *result)
{
  const long r = find_prior (from, to, priortype, options, result);
  if (options->joint_priors_num > 0)
    {
      prior_fmt *keep = options->bayes_priors;
      const long keepnum = options->bayes_priors_num;
      long idx;
      if (jt_used == NULL)
        jt_used = (long *) mycalloc ((size_t) options->joint_priors_num, sizeof (long));
      if (w >= jt_num)
        {
          jt_prior = (prior_fmt *) myrealloc (jt_prior, (size_t) (w + 1) * sizeof (prior_fmt));
          for (; jt_num <= w; jt_num++)
            {
              memset (&jt_prior[jt_num], 0, sizeof (prior_fmt));
              jt_prior[jt_num].kind = -1;
            }
        }
      options->bayes_priors = options->joint_priors;
      options->bayes_priors_num = options->joint_priors_num;
      idx = prior_match (from, to, priortype, options);
      if (idx >= 0)
        {
          copy_prior (&jt_prior[w], &options->joint_priors[idx]);
          jt_used[idx] = 1;
        }
      options->bayes_priors = keep;
      options->bayes_priors_num = keepnum;
    }
  return r;
}

/// the joint-priors= target prior of parameter p, NULL when it has none
const prior_fmt *
joint_target_prior (long p)
{
  if (jt_prior == NULL || p < 0 || p >= jt_num || jt_prior[p].kind < 0)
    return NULL;
  return &jt_prior[p];
}

/* joint-priors= lines that match no parameter, or a prior kind the joint
   combination cannot evaluate: stop before the run */
static void
joint_priors_check (option_fmt *options)
{
  long i;
  for (i = 0; i < options->joint_priors_num; i++)
    {
      const prior_fmt *q = &options->joint_priors[i];
      if (jt_used == NULL || !jt_used[i])
        usererror ("joint-priors= %s ... matches no parameter of this model\n", q->ptypename);
      if (q->kind != UNIFORMPRIOR && q->kind != EXPPRIOR && q->kind != GAMMAPRIOR
          && q->kind != NORMALPRIOR && q->kind != LOGUNIFORMPRIOR)
        usererror ("joint-priors= %s: only UNIFORMPRIOR, EXPPRIOR, GAMMAPRIOR, NORMALPRIOR and\n"
                   "LOGUNIFORMPRIOR are possible\n", q->ptypename);
    }
}


/// checks the settings of the number of long an short chain for bayes options and resets useless settings
void check_bayes_priors(option_fmt *options, data_fmt *data, world_fmt *world)
{
  (void) data;
  double m,a1;
  const long numpop = world->numpop;
  const long numpop2 = numpop * numpop;
  const int  has_mu = (int) options->bayesmurates;
  const long a = world->species_model_size * 2;
  const long np = numpop2 + has_mu + a + world->options->growpops_numalloc + world->options->mlalphapops_numalloc;
  //MYREAL ratemin = 0.0;
  long       i;
  long       j=0;
  //long       pos;
  double      beta=0.0;
  //longpair   *typelist; 
  //long oldnp;
  long z;
  long w=0;
  long from;
  long to;
  long plist_numalloc = np;
  prior_fmt  *plist = (prior_fmt *) mycalloc(plist_numalloc, sizeof(prior_fmt));
  /* per user prior line: did it match a parameter? */
  long *used = (long *) mycalloc(options->bayes_priors_num + 1, sizeof(long));
  long thetamax = 0;  /* plist index of the Theta prior with the largest maximum */
  boolean looked[PRIOR_SIZE];   /* parameter kinds this model has */
  long u;
  memset (looked, 0, sizeof (looked));
  /* parameters of each kind that got a default prior (no user line) */
  long defcount[PRIOR_SIZE];
  long kindcount[PRIOR_SIZE];
  prior_fmt defprior[PRIOR_SIZE];
  memset (defcount, 0, sizeof (defcount));
  memset (kindcount, 0, sizeof (kindcount));
#define PRIOR_USE(idx) do { u = (idx); if (u >= 0) used[u] = 1;                  \
    kindcount[plist[w].type]++;                                                    \
    if (u < 0 || options->bayes_priors[u].number < 0)                              \
      { if (defcount[plist[w].type]++ == 0) defprior[plist[w].type] = plist[w]; }  \
  } while (0)
  for (i=0; i<numpop;i++)
    {
      looked[THETAPRIOR] = TRUE;
      PRIOR_USE (find_prior_jt(w, i, i, THETAPRIOR, options, &plist[w]));
      plist[w++].bins = options->bayes_posterior_bins[THETAPRIOR];
    }
  for (z=numpop; z<numpop2;z++)
    {
      m2mm(z,numpop,&from,&to);
      looked[MIGPRIOR] = TRUE;
      PRIOR_USE (find_prior_jt(w, from, to, MIGPRIOR, options, &plist[w]));
      plist[w++].bins = options->bayes_posterior_bins[MIGPRIOR];
    }
  if(has_mu)
    {
      /* BUG FIX: was THETAPRIOR -- the mean/min/max looked up here fed
         the rate-modifier (RATE) prior slot, whose .bins is already
         set from bayes_posterior_bins[RATEPRIOR] two lines below. */
      looked[RATEPRIOR] = TRUE;
      PRIOR_USE (find_prior_jt(w, numpop2, numpop2, RATEPRIOR, options, &plist[w]));
      plist[w++].bins = options->bayes_posterior_bins[RATEPRIOR];
    }
  z = numpop2 + has_mu;
  if (options->has_speciation)
    {
      for (i=1; i<numpop; i++)
	if (plist[i].max > plist[thetamax].max)
	  thetamax = i;
      for (i=0; i < numpop2; i++)
	{
	  if (strchr("tdDT", options->custm2[i]))
	    {
	      m2mm(i,numpop,&from,&to);
	      looked[SPECIESTIMEPRIOR] = looked[SPECIESSTDPRIOR] = TRUE;
	      PRIOR_USE (split_default_prior (find_prior_jt(w, from, to, SPECIESTIMEPRIOR, options, &plist[w]),
					      &plist[w], &plist[thetamax], options));
	      plist[w++].bins = options->bayes_posterior_bins[SPECIESTIMEPRIOR];
	      PRIOR_USE (split_default_prior (find_prior_jt(w, from, to, SPECIESSTDPRIOR, options, &plist[w]),
					      &plist[w], &plist[thetamax], options));
	      plist[w++].bins = options->bayes_posterior_bins[SPECIESSTDPRIOR];
	    }
	}
    }
  if (world->has_growth)
    {
      for (i=0; i<numpop;i++)
	{
	  //printf("@w %li %li\n",i, w);
	  looked[GROWTHPRIOR] = TRUE;
	  PRIOR_USE (find_prior_jt(w, i, i, GROWTHPRIOR, options, &plist[w]));
	  plist[w++].bins = options->bayes_posterior_bins[GROWTHPRIOR];
	  if (w >= plist_numalloc)
	    {
	      plist_numalloc = w+1;
	      plist = realloc(plist, plist_numalloc * sizeof(prior_fmt));
	    }
	}
    }
  if (world->has_mlalpha && world->tri_mlalpha != FIXED)
    {
      for (i=0; i<numpop;i++)
	{
	  //printf("@w %li %li\n",i, w);
	  looked[MLFPRIOR] = TRUE;
	  PRIOR_USE (find_prior_jt(w, i, i, MLFPRIOR, options, &plist[w]));
	  plist[w++].bins = options->bayes_posterior_bins[MLFPRIOR];
	  if (w >= plist_numalloc)
	    {
	      plist_numalloc = w+1;
	      plist = realloc(plist, plist_numalloc * sizeof(prior_fmt));
	    }

	}
    }
#undef PRIOR_USE
  prior_check_used (options, used, looked);
  if (options->joint_priors_num > 0)
    joint_priors_check (options);
  note_default_priors (defcount, kindcount, defprior);
  if (options->splitstd_zero && options->has_speciation)
    {   /* splitstd=0: sharp splits. S keeps a tiny uniform range (the sampler
           needs S > 0; the joint treats it as S = 0, joint_combine.c) */
      long k;
      if (options->splitstd_cv)
        usererror ("splitstd=0 (sharp splits) and splitstd-cv=YES exclude each other\n");
      for (k = 0; k < world->species_model_size; k++)
        {
          const long zd = numpop2 + has_mu + 2 * k, zs = zd + 1;
          prior_fmt *s = &plist[zs];
          const double smax = 1e-7 * plist[zd].max;
          s->kind = UNIFORMPRIOR;
          s->min = 0.0;
          s->max = smax;
          s->mean = 0.5 * smax;
          s->std = 0.25 * smax;
          s->delta = 0.25 * smax;
        }
      option_note ("splitstd=0: sharp splits, every lineage crosses at its split time D (S kept within [0, 1e-7 x the D maximum])");
    }
  if (options->splitstd_cv && options->has_speciation)
    {
      splitcv_convert (options, plist, np, numpop2 + has_mu, world->species_model_size);
      world->options->splitcv_prior = options->splitcv_prior;   /* world->options was copied before */
    }
  myfree (used);
  myfree(options->bayes_priors);
  options->bayes_priors = plist;
  options->bayes_priors_num = np;
  long j0;
  for(j0=0;j0<np;j0++)
    {
      if(shortcut(j0, world, &j))
	{
	  /* a constant (custom-migration c) is not estimated, but its start
	     value comes from its prior (set_mystartparams); without the
	     functions it called NULL when no start value was given */
	  if (j0 < world->numpop2 && options->custm2 != NULL
	      && strchr ("cC", options->custm2[j0]) != NULL)
	    j = j0;
	  else
	    continue;
	}
      
      options->bayes_priors[j0].v[0]= (float) options->bayes_priors[j].min;
      options->bayes_priors[j0].v[1]= (float) options->bayes_priors[j].max;
      //options->bayes_priors[j].v[2]= (float) options->bayes_priors[j].mean;
      //options->bayes_priors[j].v[3]= (float) options->bayes_priors[j].std;
      switch(options->bayes_priors[j0].kind)
	{
	case EXPPRIOR:
	case WEXPPRIOR:
	  options->bayes_priors[j0].v[2]= (float) options->bayes_priors[j].mean;
	  options->bayes_priors[j0].v[3]= (float) options->bayes_priors[j].std;
	  options->bayes_priors[j0].random = trunc_random_exp; 
	  options->bayes_priors[j0].cdf = trunc_cdf_exp;
	  break;
	case BETAPRIOR:
	  /* the beta is rescaled to [min, max] */
	  m = (options->bayes_priors[j].mean - options->bayes_priors[j].min)
	    / (options->bayes_priors[j].max - options->bayes_priors[j].min);
	  a1 = options->bayes_priors[j].alpha;
	  beta = (a1 - a1*m)/m;
	  options->bayes_priors[j0].beta = beta;
	  options->bayes_priors[j0].v[2]= (double) a1;
	  options->bayes_priors[j0].v[3]= (double) beta;
	  options->bayes_priors[j0].random = trunc_random_beta; 
	  options->bayes_priors[j0].cdf = trunc_cdf_beta;
	  break;
	case GAMMAPRIOR:
	  beta = (find_beta_truncgamma(options->bayes_priors[j].mean, options->bayes_priors[j].alpha, 
				       options->bayes_priors[j].min, options->bayes_priors[j].max));
	  options->bayes_priors[j0].beta = beta;
	  options->bayes_priors[j0].v[2]= (float) options->bayes_priors[j].alpha;
	  options->bayes_priors[j0].v[3]= (float) options->bayes_priors[j].beta;
	  options->bayes_priors[j0].random = trunc_random_gamma; 
	  options->bayes_priors[j0].cdf = trunc_cdf_gamma;
	  break;
	case NORMALPRIOR:
	  options->bayes_priors[j0].v[2]= (float) options->bayes_priors[j].mean;
	  options->bayes_priors[j0].v[3]= (float) options->bayes_priors[j].std;
	  options->bayes_priors[j0].random = trunc_random_normal; 
	  options->bayes_priors[j0].cdf = trunc_cdf_normal;
	  break;
	case LOGUNIFORMPRIOR:
	  options->bayes_priors[j0].v[2]= (float) options->bayes_priors[j].mean;
	  options->bayes_priors[j0].v[3]= (float) options->bayes_priors[j].std;
	  options->bayes_priors[j0].random = trunc_random_logunif;
	  options->bayes_priors[j0].cdf = trunc_cdf_logunif;
	  break;
	case UNIFORMPRIOR:
	default:
	  options->bayes_priors[j0].v[2]= (float) options->bayes_priors[j].mean;
	  options->bayes_priors[j0].v[3]= (float) options->bayes_priors[j].std;
	  options->bayes_priors[j0].random = trunc_random_uni; 
	  options->bayes_priors[j0].cdf = trunc_cdf_uni;
	  break;
	}
    }
}


prior_fmt * get_prior_list(prior_fmt **list, int type)
{
  prior_fmt * p = list[0];
  prior_fmt *oldp = p;
  
  while(p->type != type)
    {
      p = p->next;
      if (p==NULL)
	return NULL;
    }
  while(p->type == type)
    {
      oldp = p;
      p = p->next;
      if (p==NULL)
	break;
    }
  return oldp;
}

// test section
// compile using this:
// gcc -o priortest -g priors.c random.c sighandler.c tools.c -DPRIORTEST -DMERSENNE_TWISTER -DNOJPEGLIB -DMEXP=19937
// then call by  
// priortest alpha beta
// it will print 10000 numbers
// the mean and standard deviation
//
#ifdef PRIORTEST
#include <stdio.h>
#include "sighandler.h"

char * generator;
int myID;
long *seed;

 int main(long argc, char **argv)
 {
   long i;
   MYREAL xx;
   MYREAL pxx;
   MYREAL a;
   MYREAL b;
   MYREAL mean=0.0;
   MYREAL var=0.0;
   
   world_fmt *world;
   world = (world_fmt*) calloc(1,sizeof(world_fmt));
   world->bayes = (bayes_fmt*) calloc(1,sizeof(bayes_fmt));
   world->bayes->maxparam = calloc(1,sizeof(MYREAL));
   world->bayes->minparam = calloc(1,sizeof(MYREAL));
   world->bayes->alphaparam = calloc(1,sizeof(MYREAL));
   world->bayes->betaparam = calloc(1,sizeof(MYREAL));
   world->bayes->meanparam = calloc(1,sizeof(MYREAL));
   world->numpop=1;

   generator = (char *) mycalloc (1,sizeof(char) * 80);

   init_gen_rand(123789);

   a = atof(argv[1]);
   b = atof(argv[2]);
   world->bayes->alphaparam[0] = a;
   world->bayes->meanparam[0] = a*b; 
   world->bayes->minparam[0] = 1.0; 
   world->bayes->maxparam[0] = 50.0; 
   world->bayes->betaparam[0] = find_beta_truncgamma(a*b, a, world->bayes->minparam[0],world->bayes->maxparam[0]);
   printf("Truncated gamma distribution with alpha=%f, beta=%f, lower=%f, upper=%f\n",
	  a,world->bayes->betaparam[0],world->bayes->minparam[0],world->bayes->maxparam[0]);
   b = world->bayes->betaparam[0];
   for (i=0;i<10000;i++)
     {
       xx=trunc_gamma_rand(a,b,world->bayes->minparam[0], world->bayes->maxparam[0]);
       pxx = log_prior_gamma1(world, 0, xx);
       mean += (xx - mean)/(i+1);
       var  += (xx - mean) * (xx-mean);
       printf("%f %f\n",xx, pxx);
     }
   printf("results of random gamma truncated 0 and 500, using a=%f, b=%f\n",a,b);
   printf("Mean=%f Standard deviation = %f\n",mean, sqrt(var/10000));
   printf("Expected=%f expected standard deviation = %f\n",a*b, sqrt(a)*b);
   MYREAL v = (world->bayes->maxparam[0]-world->bayes->minparam[0]) * 0.2;
   MYREAL fx = cdf_gamma(a,b,0.5);
   MYREAL fx2 = logpdf_gamma(a,b,v);
   MYREAL fx3 = logpdf_truncgamma(a,b,world->bayes->minparam[0],world->bayes->maxparam[0],v);
   printf("v=%f CDF(%f,%f,%f)=%f PDF(%f,%f,%f)=%f TPDF(%f,%f,%f,%f,%f)=%f\n",v,a,b,0.5,fx,a,b,v,fx2,a,b,
	  world->bayes->minparam[0],world->bayes->maxparam[0],v,fx3);
 }


float CDF(prior_fmt *prior, float p)
{
  float x = prior->cdf(prior->values);
  return x;
}

float random_prior(prior_fmt *prior)
{
  float x = prior->random(prior->values);
  return x;
}

#endif
