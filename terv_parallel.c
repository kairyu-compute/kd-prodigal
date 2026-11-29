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

#include "terv_parallel.h"

#include <stdlib.h>
#include <string.h>

void terv_scratch_init(terv_worker_scratch *sc) {
  memset(sc, 0, sizeof(*sc));
}

void terv_scratch_free(terv_worker_scratch *sc) {
  free(sc->nodes);
  free(sc->genes);
  memset(sc, 0, sizeof(*sc));
}

static void scratch_prepare(terv_worker_scratch *sc, int slen) {
  int want_nodes = slen / 10 + 4096;
  int want_genes = 2048;

  if(want_nodes < 4096) want_nodes = 4096;
  if(sc->nodes_cap < want_nodes) {
    struct _node *tmp = (struct _node *)realloc(
        sc->nodes, (size_t)want_nodes * sizeof(struct _node));
    if(tmp == NULL) {
      fprintf(stderr, "Malloc failed on worker nodes\n\n");
      exit(11);
    }
    memset(tmp + sc->nodes_cap, 0,
           (size_t)(want_nodes - sc->nodes_cap) * sizeof(struct _node));
    sc->nodes = tmp;
    sc->nodes_cap = want_nodes;
  }

  if(sc->genes_cap < want_genes) {
    struct _gene *tmp = (struct _gene *)realloc(
        sc->genes, (size_t)want_genes * sizeof(struct _gene));
    if(tmp == NULL) {
      fprintf(stderr, "Malloc failed on worker genes\n\n");
      exit(11);
    }
    memset(tmp + sc->genes_cap, 0,
           (size_t)(want_genes - sc->genes_cap) * sizeof(struct _gene));
    sc->genes = tmp;
    sc->genes_cap = want_genes;
  }
}

void terv_process_contig_direct(const terv_config *cfg, terv_contig *c,
                                terv_worker_scratch *sc,
                                FILE *out_fp, FILE *trans_fp,
                                FILE *nuc_fp, FILE *start_fp) {
  int nn = 0, ng = 0, ipath = -1, i;

  scratch_prepare(sc, c->slen);
  rcom_seq(c->seq, c->rseq, c->useq, c->slen);

  if(cfg->is_meta == 0) {
    nn = add_nodes_grow(c->seq, c->rseq, c->slen, &sc->nodes, &sc->nodes_cap,
                        cfg->closed, c->mlist, c->nmask, cfg->single_tinf);
    qsort(sc->nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);

    score_nodes(c->seq, c->rseq, c->slen, sc->nodes, nn, cfg->single_tinf,
                cfg->closed, 0);
    if(start_fp != NULL) {
      write_start_file(start_fp, sc->nodes, nn, cfg->single_tinf, c->num_seq,
                       c->slen, 0, NULL, (char *)cfg->prodigal_version,
                       c->cur_header);
    }
    record_overlapping_starts(sc->nodes, nn, cfg->single_tinf, 1);
    ipath = dprog(sc->nodes, nn, cfg->single_tinf, 1);
    eliminate_bad_genes(sc->nodes, ipath, cfg->single_tinf);
    ng = add_genes_grow(&sc->genes, &sc->genes_cap, sc->nodes, ipath);
    tweak_final_starts(sc->genes, ng, sc->nodes, nn, cfg->single_tinf);
    record_gene_data(sc->genes, ng, sc->nodes, cfg->single_tinf, c->num_seq);

    print_genes(out_fp, sc->genes, ng, sc->nodes, c->slen, cfg->output_fmt,
                c->num_seq, 0, NULL, cfg->single_tinf, c->cur_header,
                c->short_header, (char *)cfg->prodigal_version);
    if(trans_fp != NULL) {
      write_translations(trans_fp, sc->genes, ng, sc->nodes, c->seq, c->rseq,
                         c->useq, c->slen, cfg->single_tinf, c->num_seq,
                         c->short_header);
    }
    if(nuc_fp != NULL) {
      write_nucleotide_seqs(nuc_fp, sc->genes, ng, sc->nodes, c->seq, c->rseq,
                            c->useq, c->slen, cfg->single_tinf, c->num_seq,
                            c->short_header);
    }
  }
  else {
    double low = 0.88495 * c->gc - 0.0102337;
    double high = 0.86596 * c->gc + .1131991;
    double max_score = -100.0;
    int max_phase = 0;
    int cur_tt = -1;

    if(low > 0.65) low = 0.65;
    if(high < 0.35) high = 0.35;

    for(i = 0; i < NUM_META; i++) {
      struct _training *mt = cfg->meta_bins[i].tinf;
      if(mt->gc < low || mt->gc > high) continue;
      if(cur_tt != mt->trans_table) {
        if(nn > 0) memset(sc->nodes, 0, (size_t)nn * sizeof(struct _node));
        nn = add_nodes_grow(c->seq, c->rseq, c->slen, &sc->nodes, &sc->nodes_cap,
                            cfg->closed, c->mlist, c->nmask, mt);
        qsort(sc->nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);
        calc_orf_gc(c->seq, c->rseq, c->slen, sc->nodes, nn, mt);
        cur_tt = mt->trans_table;
      }
      reset_node_scores(sc->nodes, nn);
      score_nodes_ex(c->seq, c->rseq, c->slen, sc->nodes, nn, mt, cfg->closed,
                     1, 1);
      record_overlapping_starts(sc->nodes, nn, mt, 1);
      ipath = dprog(sc->nodes, nn, mt, 1);
      if(ipath >= 0 && sc->nodes[ipath].score > max_score) {
        max_phase = i;
        max_score = sc->nodes[ipath].score;
        eliminate_bad_genes(sc->nodes, ipath, mt);
        ng = add_genes_grow(&sc->genes, &sc->genes_cap, sc->nodes, ipath);
        tweak_final_starts(sc->genes, ng, sc->nodes, nn, mt);
        record_gene_data(sc->genes, ng, sc->nodes, mt, c->num_seq);
      }
    }

    /* Recover the nodes for the winning metagenomic model */
    if(nn > 0) memset(sc->nodes, 0, (size_t)nn * sizeof(struct _node));
    nn = add_nodes_grow(c->seq, c->rseq, c->slen, &sc->nodes, &sc->nodes_cap,
                        cfg->closed, c->mlist, c->nmask,
                        cfg->meta_bins[max_phase].tinf);
    qsort(sc->nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);
    score_nodes(c->seq, c->rseq, c->slen, sc->nodes, nn,
                cfg->meta_bins[max_phase].tinf, cfg->closed, 1);

    if(start_fp != NULL) {
      write_start_file(start_fp, sc->nodes, nn, cfg->meta_bins[max_phase].tinf,
                       c->num_seq, c->slen, 1, cfg->meta_bins[max_phase].desc,
                       (char *)cfg->prodigal_version, c->cur_header);
    }

    print_genes(out_fp, sc->genes, ng, sc->nodes, c->slen, cfg->output_fmt,
                c->num_seq, 1, cfg->meta_bins[max_phase].desc,
                cfg->meta_bins[max_phase].tinf, c->cur_header, c->short_header,
                (char *)cfg->prodigal_version);
    if(trans_fp != NULL) {
      write_translations(trans_fp, sc->genes, ng, sc->nodes, c->seq, c->rseq,
                         c->useq, c->slen, cfg->meta_bins[max_phase].tinf,
                         c->num_seq, c->short_header);
    }
    if(nuc_fp != NULL) {
      write_nucleotide_seqs(nuc_fp, sc->genes, ng, sc->nodes, c->seq, c->rseq,
                            c->useq, c->slen, cfg->meta_bins[max_phase].tinf,
                            c->num_seq, c->short_header);
    }
  }

  if(nn > 0) {
    memset(sc->nodes, 0, (size_t)nn * sizeof(struct _node));
  }
}

static void process_contig_buffered(const terv_config *cfg, terv_contig *c,
                                    terv_worker_scratch *sc) {
  FILE *out_fp = NULL, *trans_fp = NULL, *nuc_fp = NULL, *start_fp = NULL;

  c->error_code = 0;
  out_fp = open_memstream(&c->out_buf, &c->out_len);
  if(out_fp == NULL) {
    c->error_code = 1;
    return;
  }
  if(cfg->want_trans) {
    trans_fp = open_memstream(&c->trans_buf, &c->trans_len);
    if(trans_fp == NULL) {
      fclose(out_fp);
      c->error_code = 1;
      return;
    }
  }
  if(cfg->want_nuc) {
    nuc_fp = open_memstream(&c->nuc_buf, &c->nuc_len);
    if(nuc_fp == NULL) {
      fclose(out_fp);
      if(trans_fp != NULL) fclose(trans_fp);
      c->error_code = 1;
      return;
    }
  }
  if(cfg->want_start) {
    start_fp = open_memstream(&c->start_buf, &c->start_len);
    if(start_fp == NULL) {
      fclose(out_fp);
      if(trans_fp != NULL) fclose(trans_fp);
      if(nuc_fp != NULL) fclose(nuc_fp);
      c->error_code = 1;
      return;
    }
  }

  terv_process_contig_direct(cfg, c, sc, out_fp, trans_fp, nuc_fp, start_fp);

  if(fclose(out_fp) != 0) c->error_code = 1;
  if(trans_fp != NULL && fclose(trans_fp) != 0) c->error_code = 1;
  if(nuc_fp != NULL && fclose(nuc_fp) != 0) c->error_code = 1;
  if(start_fp != NULL && fclose(start_fp) != 0) c->error_code = 1;
}

void terv_contig_free(terv_contig *c) {
  free(c->seq);
  free(c->rseq);
  free(c->useq);
  free(c->mlist);
  free(c->cur_header);
  free(c->short_header);
  free(c->out_buf);
  free(c->trans_buf);
  free(c->nuc_buf);
  free(c->start_buf);
  memset(c, 0, sizeof(*c));
}

typedef struct worker_arg {
  terv_pool *pool;
  int scratch_id;
} worker_arg;

static void drain_batch_work(terv_pool *pool, int scratch_id) {
  terv_worker_scratch *sc = &pool->scratches[scratch_id];
  for(;;) {
    int idx;
    pthread_mutex_lock(&pool->mu);
    if(pool->next_idx >= pool->batch_count) {
      pthread_mutex_unlock(&pool->mu);
      break;
    }
    idx = pool->next_idx++;
    pthread_mutex_unlock(&pool->mu);

    process_contig_buffered(pool->cfg, &pool->batch[idx], sc);

    pthread_mutex_lock(&pool->mu);
    pool->done_count++;
    if(pool->done_count == pool->batch_count) {
      pthread_cond_signal(&pool->done_cv);
    }
    pthread_mutex_unlock(&pool->mu);
  }
}

static void *worker_main(void *arg_ptr) {
  worker_arg *wa = (worker_arg *)arg_ptr;
  terv_pool *pool = wa->pool;
  int scratch_id = wa->scratch_id;
  uint64_t seen_gen = 0;
  free(wa);

  for(;;) {
    pthread_mutex_lock(&pool->mu);
    while(!pool->shutdown && pool->batch_gen == seen_gen) {
      pthread_cond_wait(&pool->work_cv, &pool->mu);
    }
    if(pool->shutdown) {
      pthread_mutex_unlock(&pool->mu);
      break;
    }
    seen_gen = pool->batch_gen;
    pthread_mutex_unlock(&pool->mu);

    drain_batch_work(pool, scratch_id);
  }
  return NULL;
}

int terv_pool_create(terv_pool *pool, int n_threads, const terv_config *cfg) {
  int i;
  pthread_attr_t attr;

  memset(pool, 0, sizeof(*pool));
  if(n_threads < 1) n_threads = 1;
  pool->cfg = cfg;
  pool->n_total_threads = n_threads;
  pool->n_bg_workers = n_threads - 1;

  pool->scratches = (terv_worker_scratch *)calloc(
      (size_t)n_threads, sizeof(terv_worker_scratch));
  if(pool->scratches == NULL) return -1;
  for(i = 0; i < n_threads; i++) terv_scratch_init(&pool->scratches[i]);

  if(pool->n_bg_workers == 0) return 0;

  if(pthread_mutex_init(&pool->mu, NULL) != 0) return -1;
  if(pthread_cond_init(&pool->work_cv, NULL) != 0) return -1;
  if(pthread_cond_init(&pool->done_cv, NULL) != 0) return -1;

  pool->threads = (pthread_t *)calloc((size_t)pool->n_bg_workers, sizeof(pthread_t));
  if(pool->threads == NULL) return -1;

  pthread_attr_init(&attr);
  /* 2 MiB stack ensures portable safety on macOS (512 KiB default) and Linux */
  pthread_attr_setstacksize(&attr, 2u * 1024u * 1024u);

  for(i = 0; i < pool->n_bg_workers; i++) {
    worker_arg *wa = (worker_arg *)malloc(sizeof(worker_arg));
    if(wa == NULL) {
      pthread_attr_destroy(&attr);
      return -1;
    }
    wa->pool = pool;
    wa->scratch_id = i + 1;
    if(pthread_create(&pool->threads[i], &attr, worker_main, wa) != 0) {
      free(wa);
      pthread_attr_destroy(&attr);
      return -1;
    }
  }
  pthread_attr_destroy(&attr);
  return 0;
}

int terv_pool_run_batch(terv_pool *pool, terv_contig *batch, int count) {
  int i, err = 0;
  if(count <= 0) return 0;

  if(pool->n_bg_workers == 0) {
    for(i = 0; i < count; i++) {
      process_contig_buffered(pool->cfg, &batch[i], &pool->scratches[0]);
      if(batch[i].error_code != 0) err = -1;
    }
    return err;
  }

  pthread_mutex_lock(&pool->mu);
  pool->batch = batch;
  pool->batch_count = count;
  pool->next_idx = 0;
  pool->done_count = 0;
  pool->batch_gen++;
  pthread_cond_broadcast(&pool->work_cv);
  pthread_mutex_unlock(&pool->mu);

  /* Main thread participates using scratch slot 0 */
  drain_batch_work(pool, 0);

  pthread_mutex_lock(&pool->mu);
  while(pool->done_count < pool->batch_count) {
    pthread_cond_wait(&pool->done_cv, &pool->mu);
  }
  pthread_mutex_unlock(&pool->mu);

  for(i = 0; i < count; i++) {
    if(batch[i].error_code != 0) err = -1;
  }
  return err;
}

void terv_pool_destroy(terv_pool *pool) {
  int i;
  if(pool->n_bg_workers > 0) {
    pthread_mutex_lock(&pool->mu);
    pool->shutdown = 1;
    pthread_cond_broadcast(&pool->work_cv);
    pthread_mutex_unlock(&pool->mu);

    for(i = 0; i < pool->n_bg_workers; i++) {
      pthread_join(pool->threads[i], NULL);
    }
    free(pool->threads);
    pthread_cond_destroy(&pool->done_cv);
    pthread_cond_destroy(&pool->work_cv);
    pthread_mutex_destroy(&pool->mu);
  }
  if(pool->scratches != NULL) {
    for(i = 0; i < pool->n_total_threads; i++) {
      terv_scratch_free(&pool->scratches[i]);
    }
    free(pool->scratches);
  }
  memset(pool, 0, sizeof(*pool));
}

uint64_t terv_estimate_contig_bytes(int slen) {
  /* Packed seq + rseq + useq (~5/8*slen) + estimated formatted outputs (~2*slen) */
  uint64_t ulen = (slen > 0) ? (uint64_t)slen : 0ULL;
  return (ulen * 3ULL) + 65536ULL;
}
