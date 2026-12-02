#ifndef JOINT_ML_H
#define JOINT_ML_H
/*------------------------------------------------------------------------
  Mittag-Leffler alpha in the joint multi-locus combination: function
  table, spell densities and per-genealogy normalizers (joint_ml.c,
  docs/joint_mlalpha_design.md sections 6-7)
------------------------------------------------------------------------*/

/* the table collapsed to one alpha: cubic splines in log u */
typedef struct
{
  double alpha;
  int one;          /* alpha treated as 1: exponential waiting times */
  double *S, *S2;   /* log S and its spline second derivatives */
  double *F, *F2;   /* log f */
  double *cS, *cF;  /* per interval: cubic coefficients in t = (lu - lu_j) / h */
  double lga, lg1a; /* lgamma(alpha), lgamma(1 + alpha) (small-u branches) */
} jml_alpha;

extern void jml_table_init (double amin, double amax);
extern void jml_alpha_set (jml_alpha *A, double alpha);
extern void jml_alpha_free (jml_alpha *A);
extern double jml_logS (const jml_alpha *A, double lu);
extern double jml_logf (const jml_alpha *A, double lu);

/* inner integral: dimensions at most, and up to how many tensor
   Gauss-Hermite is used (above: the Laplace approximation) */
#define JML_DMAX 16
#define JML_GHMAXD 3

/* doubles per spell: code, dt (log dt once prepared), start age */
#define JML_SPW 3

/* spell code ((k * numpop + pop) * (numpop + 2) + kind), see mlh_spells() */
#define JML_KIND(code, numpop) ((long) (code) % ((numpop) + 2))
#define JML_POP(code, numpop) (((long) (code) / ((numpop) + 2)) % (numpop))
#define JML_K(code, numpop) (((long) (code) / ((numpop) + 2)) / (numpop))

/* prepared spells (jml_spells_prepare()): code k * 8 + kind, log dt, start */
#define JML_PK(code) (((long) (code)) >> 3)
#define JML_PKIND(code) (((long) (code)) & 7)

/* spells as stored -> as evaluated: log dt, sorted by (population, k) */
extern void jml_spells_prepare (double *sp, long n, long numpop);

/* log p(spells of one population | theta, M[j] (a lineage moving to j),
   alpha, growth g), the prepared spells sp[0..JML_SPW n) of that
   population; scale, lc: the clock's time scale (mittag-leffler-scale; lc
   log sites of the locus). With growth (g != 0) only the INVARIANT scale:
   the clock runs u = int lambda(s) ds, lambda(s) = k(k-1)/(mu inh Theta)
   e^{g s} + k M_tot / mu (mlh_u_scaled()). dg (6.1.120, INVARIANT scale,
   HUGE_VAL: none): the population's routes are gated, their part of the
   clock runs only below dg, a migration above it has density 0. pre
   (6.1.122, or NULL): jml_grow_pre() of the spells at this g and dg */
extern double jml_pop_logp (const double *sp, long n, long numpop, double mu, double inh,
                            double theta, const double *M, const jml_alpha *A, int scale, double lc,
                            double g, double dg, const double *pre);
#define JML_PREW 4
extern void jml_grow_pre (const double *sp, long n, double g, double dg, double *pre);

/* one population's inner integral at fixed alpha over Theta (prior given by
   logprior on [tlo, thi]) and its r free immigration rates, each U(0, mmax)
   (reduced to M_tot); mig_to[q] the target population of route q */
typedef struct
{
  double tlo, thi;
  double (*logprior) (void *ctx, double theta);
  void *ctx;
  long r;
  long mig_to[8];
  double mmax;
  double y[JML_DMAX];   /* warm start (logit coordinates) */
  int started;
  /* growth (INVARIANT scale): the rate g of the population, integrated over
     [glo, ghi] with glogprior when grow, else fixed at gfix */
  int grow;
  double glo, ghi, gfix;
  double (*glogprior) (void *ctx, double g);
  void *gctx;
  /* skyline=PARAM (7.0.141): free multipliers tau_1..tau_{nseg-1} of the
     population's Theta (tau_0 = 1), integrated in w = log tau under the
     log random walk (sd skya) or log-uniform on [log skya, log skyb]
     prior; segment starts segt[0..nseg], segt[nseg] = infinity */
  long nseg;
  const double *segt;
  int skytype;
  double skya, skyb;
  /* gated routes (6.1.120): the migration part only below dgate */
  int gated;
  double dgate;
} jml_inner;

/* the same with skyline segments: tau[s] multiplies Theta in segment s
   (segment starts segt[0..ns]); migration rates have no multipliers; with
   growth (g != 0, INVARIANT scale) the growth restarts at every segment
   start */
extern double jml_pop_logp_sky (const double *sp, long n, long numpop, double mu, double inh,
                                double theta, const double *M, const jml_alpha *A, int scale, double lc,
                                long ns, const double *segt, const double *tau, double g);

extern double jml_inner_log (const double *sp, long n, long numpop, long pop, double mu,
                             double inh, const jml_alpha *A, int scale, double lc, jml_inner *inner);

/* Gauss-Legendre nodes for the alpha integral */
#define JML_NALPHA 24
extern void jml_alpha_nodes (double amin, double amax, double *x, double *w);

/* test (MIGRATE_JML_SKYTEST): Laplace against Gauss-Hermite with skyline
   multipliers on one population's Theta */
extern void jml_skytest (const double *sp, long n, double mu, double inh, double tlo, double thi,
                         const jml_alpha *A, long ns, double sig, double *out);

#endif /*JOINT_ML_H*/
