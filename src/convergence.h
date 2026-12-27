#ifndef CONVERGENCE_H
#define CONVERGENCE_H
/*! \file convergence.h
Did the chains of a locus converge? The replicates of each locus compared
on the parameters and on the trees (design: docs/convergence_design.md of migrate 7). */
#include "migration.h"

#define CONV_COLS 6
#define CONV_CELL 48

/* sampling */
extern void conv_locus_begin (world_fmt *world, long maxreplicate);
extern void conv_replicate_begin (world_fmt *world);
extern void conv_burnin (world_fmt *world, long updates);
extern void conv_record_sample (world_fmt *world);
extern void conv_replicate_end (world_fmt *world, long replicate);
extern void conv_locus_end (world_fmt *world, long locus);
/* MPI: the samples of a replicate, the results of this rank's loci */
extern long conv_pack_replicate (MYREAL **buffer);
extern void conv_unpack_replicate (const MYREAL *buffer);
extern long conv_pack_results (world_fmt *world, MYREAL **buffer);
extern void conv_unpack_results (world_fmt *world, const MYREAL *buffer);
/* report */
extern long conv_rows (world_fmt *world);
extern const char *conv_column (long col);
extern boolean conv_row (world_fmt *world, long row, char cell[CONV_COLS][CONV_CELL]);
extern boolean conv_summary (world_fmt *world, char *line, size_t size);
extern const char *conv_note (long i);
extern void conv_print (FILE *file, world_fmt *world);
extern void conv_warn (world_fmt *world);
#endif
