#ifndef MLF_HASTINGS_H
#define MLF_HASTINGS_H
/*------------------------------------------------------------------------
Mittag-Leffler Hastings correction for genealogy moves, see mlf_hastings.c
------------------------------------------------------------------------*/
#include "migration.h"

extern boolean mlh_supported(world_fmt *world);
extern boolean mlh_density_applies(world_fmt *world);
extern void mlh_set_assignment(long oldpop);
extern double mlh_probg_treetimes(world_fmt *world);
extern void mlh_parts_free(world_fmt *world);
extern double mlh_alpha(world_fmt *world, long pop);
extern double mlh_locus_sites(world_fmt *world, long locus);
extern double mlh_rate(world_fmt *world, double lambda, double alpha);
extern double mlh_logu_exp(double A, double B, double g, double a0, double dt);
extern void mlh_rate_growth(world_fmt *world, double *lam0, double *g, double alpha);
extern double mlh_gstart(world_fmt *world, long pop, long seg);
extern long mlh_count_events(world_fmt *world);
extern long mlh_spells(world_fmt *world, double **buf, long *alloc);
extern long mlh_events(world_fmt *world, double **buf, long *alloc, long at);
extern double mlh_spells_logp(world_fmt *world, const double *sp, long n);
extern long mlh_count_events_above(world_fmt *world, double t0);
extern double mlh_log_correction(world_fmt *world, proposal_fmt *proposal,
                                 timelist_fmt *R, boolean assign);
#ifdef MIGRATE_MLH_VERIFY
extern void mlh_verify_record(world_fmt *world, double dlogp, double dlogq);
extern void mlh_verify_before(world_fmt *world, double s);
extern void mlh_verify_after(world_fmt *world, proposal_fmt *R2prop,
                             timelist_fmt *R2, double s);
#endif

#endif /*MLF_HASTINGS_H*/
