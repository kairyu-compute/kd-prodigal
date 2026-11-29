/*******************************************************************************
    TervurenCDS 0.1.0rc1 (2026) - Parallel Multi-Contig Worker Pool
    Derived from PRODIGAL v2.6.3 (GPL-3.0).

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <http://www.gnu.org/licenses/>.
*******************************************************************************/

#ifndef TERV_PARALLEL_H_
#define TERV_PARALLEL_H_

#include <pthread.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include "sequence.h"
#include "metagenomic.h"
#include "node.h"
#include "dprog.h"
#include "gene.h"

typedef struct terv_config {
  int is_meta;
  int closed;
  int output_fmt;
  int want_trans;
  int want_nuc;
  int want_start;
  const char *prodigal_version;
  struct _training *single_tinf;
  struct _metagenomic_bin *meta_bins;
} terv_config;

typedef struct terv_contig {
  int num_seq;
  int slen;
  double gc;
  unsigned char *seq;
  unsigned char *rseq;
  unsigned char *useq;
  int nmask;
  mask *mlist;
  char *cur_header;
  char *short_header;

  char *out_buf;
  size_t out_len;
  char *trans_buf;
  size_t trans_len;
  char *nuc_buf;
  size_t nuc_len;
  char *start_buf;
  size_t start_len;
  int error_code;
} terv_contig;

typedef struct terv_worker_scratch {
  struct _node *nodes;
  int nodes_cap;
  struct _gene *genes;
  int genes_cap;
} terv_worker_scratch;

typedef struct terv_pool {
  const terv_config *cfg;
  int n_total_threads;
  int n_bg_workers;
  pthread_t *threads;
  terv_worker_scratch *scratches;

  pthread_mutex_t mu;
  pthread_cond_t work_cv;
  pthread_cond_t done_cv;

  terv_contig *batch;
  int batch_count;
  int next_idx;
  int done_count;
  uint64_t batch_gen;
  int shutdown;
} terv_pool;

void terv_scratch_init(terv_worker_scratch *sc);
void terv_scratch_free(terv_worker_scratch *sc);

/* Process one contig directly to output FILE * streams (single-thread fast path). */
void terv_process_contig_direct(const terv_config *cfg, terv_contig *c,
                                terv_worker_scratch *sc,
                                FILE *out_fp, FILE *trans_fp,
                                FILE *nuc_fp, FILE *start_fp);

/* Free all memory owned by a contig task. */
void terv_contig_free(terv_contig *c);

/* Create persistent worker pool (n_threads >= 1). Returns 0 on success. */
int terv_pool_create(terv_pool *pool, int n_threads, const terv_config *cfg);

/* Execute a batch of contigs in parallel; returns 0 if all succeeded. */
int terv_pool_run_batch(terv_pool *pool, terv_contig *batch, int count);

/* Join workers and release pool resources. */
void terv_pool_destroy(terv_pool *pool);

/* Estimate working bytes for one contig in batch budgeting. */
uint64_t terv_estimate_contig_bytes(int slen);

#endif
