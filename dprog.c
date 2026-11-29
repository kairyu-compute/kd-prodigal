/*******************************************************************************
    PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm)
    Copyright (C) 2007-2016 University of Tennessee / UT-Battelle

    Code Author:  Doug Hyatt

    Modified in TervurenCDS 0.1.0rc1 (2026): pruned exact DP predecessor
    indexing and O(1) monotonic deque for 5'rev->5'fwd transitions, preserving
    100% bit-exact scores and tie-breaking.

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

#include "dprog.h"

#include <stdlib.h>

typedef struct int_vec {
  int *data;
  int len;
  int cap;
} int_vec;

static void iv_init(int_vec *v, int cap) {
  v->data = (int *)malloc((size_t)cap * sizeof(int));
  if(v->data == NULL) {
    fprintf(stderr, "Malloc failed in dprog index\n\n");
    exit(11);
  }
  v->len = 0;
  v->cap = cap;
}

static inline void iv_push(int_vec *v, int val) {
  if(v->len == v->cap) {
    int new_cap = v->cap * 2;
    int *tmp = (int *)realloc(v->data, (size_t)new_cap * sizeof(int));
    if(tmp == NULL) {
      fprintf(stderr, "Realloc failed in dprog index\n\n");
      exit(11);
    }
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}

static void iv_free(int_vec *v) {
  free(v->data);
  v->data = NULL;
  v->len = 0;
  v->cap = 0;
}

/* Exact order-independent update matching ascending j loop with >= tie-break */
static inline void dp_try_update(double cand, int j, int ov_mark,
                                 double *best_score, int *best_j,
                                 int *best_ov) {
  if(cand > *best_score || (cand == *best_score && j > *best_j)) {
    *best_score = cand;
    *best_j = j;
    *best_ov = ov_mark;
  }
}

/*******************************************************************************
  Basic dynamic programming routine for predicting genes.  The 'flag' variable
  is set to 0 for the initial dynamic programming routine based solely on GC
  frame plot (used to construct a training set).  If the flag is set to 1, the
  routine does the final dynamic programming based on coding, RBS scores, etc.
*******************************************************************************/

int dprog(struct _node *nod, int nn, struct _training *tinf, int flag) {
  int i, j, k, min, max_ndx = -1, path, nxt, tmp;
  double max_sc = -1.0;
  int_vec fwd_start[3], rev_stop[3], fwd_stop_valid, rev_stop_all, rev_start_valid;
  int *rs_dq;
  int rs_head = 0, rs_tail = 0;
  double neg_intergenic = -0.15 * tinf->st_wt;
  double b0 = tinf->bias[0], b1 = tinf->bias[1], b2 = tinf->bias[2];

  if(nn == 0) return -1;
  for(i = 0; i < nn; i++) {
    nod[i].score = 0;
    nod[i].traceb = -1;
    nod[i].tracef = -1;
  }

  {
    int init_small = (nn / 16) + 64;
    int init_med = (nn / 6) + 64;
    for(k = 0; k < 3; k++) {
      iv_init(&fwd_start[k], init_med);
      iv_init(&rev_stop[k], init_small);
    }
    iv_init(&fwd_stop_valid, init_small);
    iv_init(&rev_stop_all, init_small);
    iv_init(&rev_start_valid, (nn / 2) + 64);
    rs_dq = (int *)malloc((size_t)(nn + 1) * sizeof(int));
    if(rs_dq == NULL) {
      fprintf(stderr, "Malloc failed in dprog deque\n\n");
      exit(11);
    }
  }

  for(i = 0; i < nn; i++) {
    struct _node *n2 = &nod[i];
    double best_score = 0.0;
    int best_j = -1;
    int best_ov = -1;

    /* Preserve exact upstream distance constraints (including giant ORF rule) */
    if(i < MAX_NODE_DIST) min = 0; else min = i - MAX_NODE_DIST;
    if(n2->strand == -1 && n2->type != STOP && nod[min].ndx >= n2->stop_val)
      while(min >= 0 && n2->ndx != n2->stop_val) min--;
    if(n2->strand == 1 && n2->type == STOP && nod[min].ndx >= n2->stop_val)
      while(min >= 0 && n2->ndx != n2->stop_val) min--;
    if(min < MAX_NODE_DIST) min = 0;
    else min = min - MAX_NODE_DIST;

    if(n2->strand == 1 && n2->type != STOP) {
      /* Case 1: 5'fwd. Valid predecessors: 3'fwd(traceb!=-1) and 5'rev(traceb!=-1). */
      int right = n2->ndx;
      /* 1a. O(1) winning 5'rev->5'fwd from monotonic deque */
      while(rs_head < rs_tail && rs_dq[rs_head] < min) rs_head++;
      if(rs_head < rs_tail) {
        int rj = rs_dq[rs_head];
        double cand = nod[rj].score + ((flag == 1) ? neg_intergenic : 0.0);
        dp_try_update(cand, rj, -1, &best_score, &best_j, &best_ov);
      }
      /* 1b. 3'fwd->5'fwd */
      for(k = fwd_stop_valid.len - 1; k >= 0; k--) {
        struct _node *n1;
        double sc;
        j = fwd_stop_valid.data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n1->ndx + 2 >= right) continue;
        sc = (flag == 1) ? intergenic_mod(n1, n2, tinf) : 0.0;
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
    }
    else if(n2->strand == -1 && n2->type != STOP) {
      /* Case 2: 5'rev. Valid predecessors: 3'rev (same frame) and 3'fwd (opp overlap). */
      int fr = n2->ndx % 3;
      double n2_gene_sc = (flag == 1)
          ? (n2->cscore + n2->sscore)
          : (b0 * n2->gc_score[0] + b1 * n2->gc_score[1] + b2 * n2->gc_score[2]);
      /* 2a. 3'rev->5'rev */
      for(k = rev_stop[fr].len - 1; k >= 0; k--) {
        struct _node *n1;
        double sc;
        j = rev_stop[fr].data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n1->ndx < n2->stop_val) break;
        if(n1->stop_val <= n2->ndx) continue;
        if(flag == 0) {
          sc = ((double)(n2->ndx - (n1->ndx - 2) + 1)) * n2_gene_sc;
        } else {
          sc = n2_gene_sc;
        }
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
      /* 2b. 3'fwd->5'rev (overlapping opposite strand 3' ends) */
      for(k = fwd_stop_valid.len - 1; k >= 0; k--) {
        struct _node *n1;
        int ovlp, bnd;
        double sc;
        j = fwd_stop_valid.data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n2->stop_val - 2 >= n1->ndx + 2) break;
        ovlp = (n1->ndx + 2) - (n2->stop_val - 2) + 1;
        if(ovlp >= MAX_OPP_OVLP) continue;
        if((n1->ndx + 2 - n2->stop_val - 2 + 1) >= (n2->ndx - n1->ndx + 3 + 1))
          continue;
        bnd = (n1->traceb == -1) ? 0 : nod[n1->traceb].ndx;
        if((n1->ndx + 2 - n2->stop_val - 2 + 1) >= (n2->stop_val - 3 - bnd + 1))
          continue;
        if(flag == 0) {
          int left = n2->stop_val - 2;
          sc = ((double)(n2->ndx - left + 1 - (ovlp * 2))) * n2_gene_sc;
        } else {
          sc = n2_gene_sc - 0.15 * tinf->st_wt;
        }
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
    }
    else if(n2->strand == 1 && n2->type == STOP) {
      /* Case 3: 3'fwd. Valid predecessors: 5'fwd (same frame) and 3'fwd (operon). */
      int fr = n2->ndx % 3;
      int right = n2->ndx + 2;
      /* 3a. 5'fwd->3'fwd */
      for(k = fwd_start[fr].len - 1; k >= 0; k--) {
        struct _node *n1;
        double sc;
        j = fwd_start[fr].data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n2->stop_val >= n1->ndx) break;
        if(flag == 0) {
          double scr_mod = b0 * n1->gc_score[0] + b1 * n1->gc_score[1] +
                           b2 * n1->gc_score[2];
          sc = ((double)(right - n1->ndx + 1)) * scr_mod;
        } else {
          sc = n1->cscore + n1->sscore;
        }
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
      /* 3b. 3'fwd->3'fwd (possible operon) */
      for(k = fwd_stop_valid.len - 1; k >= 0; k--) {
        struct _node *n1, *n3;
        double sc;
        j = fwd_stop_valid.data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n2->stop_val >= n1->ndx) break;
        if(n1->star_ptr[fr] == -1) continue;
        n3 = &nod[n1->star_ptr[fr]];
        if(flag == 0) {
          double scr_mod = b0 * n3->gc_score[0] + b1 * n3->gc_score[1] +
                           b2 * n3->gc_score[2];
          sc = ((double)(right - n3->ndx + 1)) * scr_mod;
        } else {
          sc = n3->cscore + n3->sscore + intergenic_mod(n1, n3, tinf);
        }
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
    }
    else {
      /* Case 4: 3'rev. Valid predecessors: 3'fwd(valid), 5'rev(valid), 3'rev. */
      int right = n2->ndx - 2;
      /* 4a. 3'fwd->3'rev (intergenic or triple overlap f-r-r) */
      for(k = fwd_stop_valid.len - 1; k >= 0; k--) {
        struct _node *n1, *n3;
        int left, m, maxfr = -1, ovlp = 0;
        double maxval = 0.0, sc = 0.0, scr_mod = 0.0;
        j = fwd_stop_valid.data[k];
        if(j < min) break;
        n1 = &nod[j];
        left = n1->ndx + 2;
        if(left >= right) continue;
        for(m = 0; m < 3; m++) {
          int cur_ov;
          if(n2->star_ptr[m] == -1) continue;
          n3 = &nod[n2->star_ptr[m]];
          cur_ov = left - n3->stop_val + 3;
          ovlp = cur_ov;
          if(cur_ov <= 0 || cur_ov >= MAX_OPP_OVLP) continue;
          if(cur_ov >= n3->ndx - left) continue;
          if(n1->traceb == -1) continue;
          if(cur_ov >= n3->stop_val - nod[n1->traceb].ndx - 2) continue;
          if((flag == 1 && n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf) >
              maxval) || (flag == 0 && b0 * n3->gc_score[0] +
              b1 * n3->gc_score[1] + b2 * n3->gc_score[2] > maxval)) {
            maxfr = m;
            maxval = n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf);
          }
        }
        if(maxfr != -1) {
          n3 = &nod[n2->star_ptr[maxfr]];
          if(flag == 0) {
            scr_mod = b0 * n3->gc_score[0] + b1 * n3->gc_score[1] +
                      b2 * n3->gc_score[2];
            sc = ((double)(right - left + 1 - (ovlp * 2))) * scr_mod;
          } else {
            sc = n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf);
          }
        } else if(flag == 1) {
          sc = intergenic_mod(n1, n2, tinf);
        }
        dp_try_update(n1->score + sc, j, maxfr, &best_score, &best_j, &best_ov);
      }
      /* 4b. 5'rev->3'rev */
      for(k = rev_start_valid.len - 1; k >= 0; k--) {
        struct _node *n1;
        double sc;
        j = rev_start_valid.data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n1->ndx >= right) continue;
        sc = (flag == 1) ? intergenic_mod(n1, n2, tinf) : 0.0;
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
      /* 4c. 3'rev->3'rev (possible reverse operon) */
      for(k = rev_stop_all.len - 1; k >= 0; k--) {
        struct _node *n1, *n3;
        int n1_fr;
        double sc;
        j = rev_stop_all.data[k];
        if(j < min) break;
        n1 = &nod[j];
        if(n1->stop_val <= n2->ndx) continue;
        n1_fr = n1->ndx % 3;
        if(n2->star_ptr[n1_fr] == -1) continue;
        n3 = &nod[n2->star_ptr[n1_fr]];
        if(flag == 0) {
          double scr_mod = b0 * n3->gc_score[0] + b1 * n3->gc_score[1] +
                           b2 * n3->gc_score[2];
          sc = ((double)(n3->ndx - (n1->ndx - 2) + 1)) * scr_mod;
        } else {
          sc = n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf);
        }
        dp_try_update(n1->score + sc, j, -1, &best_score, &best_j, &best_ov);
      }
    }

    if(best_j != -1) {
      n2->score = best_score;
      n2->traceb = best_j;
      n2->ov_mark = best_ov;
    }

    /* Record node i into predecessor indices for subsequent nodes */
    if(n2->strand == 1 && n2->type != STOP) {
      iv_push(&fwd_start[n2->ndx % 3], i);
    }
    else if(n2->strand == 1 && n2->type == STOP) {
      if(n2->traceb != -1) iv_push(&fwd_stop_valid, i);
    }
    else if(n2->strand == -1 && n2->type == STOP) {
      iv_push(&rev_stop[n2->ndx % 3], i);
      iv_push(&rev_stop_all, i);
    }
    else {
      if(n2->traceb != -1) {
        iv_push(&rev_start_valid, i);
        while(rs_tail > rs_head && nod[rs_dq[rs_tail - 1]].score <= n2->score) {
          rs_tail--;
        }
        rs_dq[rs_tail++] = i;
      }
    }
  }

  for(k = 0; k < 3; k++) {
    iv_free(&fwd_start[k]);
    iv_free(&rev_stop[k]);
  }
  iv_free(&fwd_stop_valid);
  iv_free(&rev_stop_all);
  iv_free(&rev_start_valid);
  free(rs_dq);

  for(i = nn - 1; i >= 0; i--) {
    if(nod[i].strand == 1 && nod[i].type != STOP) continue;
    if(nod[i].strand == -1 && nod[i].type == STOP) continue;
    if(nod[i].score > max_sc) { max_sc = nod[i].score; max_ndx = i; }
  }
  if(max_ndx == -1) return -1;

  /* First Pass: untangle the triple overlaps */
  path = max_ndx;
  while(nod[path].traceb != -1) {
    nxt = nod[path].traceb;
    if(nod[path].strand == -1 && nod[path].type == STOP &&
      nod[nxt].strand == 1 && nod[nxt].type == STOP &&
      nod[path].ov_mark != -1 && nod[path].ndx > nod[nxt].ndx) {
      tmp = nod[path].star_ptr[nod[path].ov_mark];
      for(i = tmp; nod[i].ndx != nod[tmp].stop_val; i--);
      nod[path].traceb = tmp;
      nod[tmp].traceb = i;
      nod[i].ov_mark = -1;
      nod[i].traceb = nxt;
    }
    path = nod[path].traceb;
  }

  /* Second Pass: Untangle the simple overlaps */
  path = max_ndx;
  while(nod[path].traceb != -1) {
    nxt = nod[path].traceb;
    if(nod[path].strand == -1 && nod[path].type != STOP && nod[nxt].strand == 1
       && nod[nxt].type == STOP) {
      for(i = path; nod[i].ndx != nod[path].stop_val; i--);
      nod[path].traceb = i; nod[i].traceb = nxt;
    }
    if(nod[path].strand == 1 && nod[path].type == STOP && nod[nxt].strand == 1
       && nod[nxt].type == STOP) {
      nod[path].traceb = nod[nxt].star_ptr[(nod[path].ndx) % 3];
      nod[nod[path].traceb].traceb = nxt;
    }
    if(nod[path].strand == -1 && nod[path].type == STOP && nod[nxt].strand == -1
       && nod[nxt].type == STOP) {
      nod[path].traceb = nod[path].star_ptr[(nod[nxt].ndx) % 3];
      nod[nod[path].traceb].traceb = nxt;
    }
    path = nod[path].traceb;
  }

  /* Mark forward pointers */
  path = max_ndx;
  while(nod[path].traceb != -1) {
    nod[nod[path].traceb].tracef = path;
    path = nod[path].traceb;
  }

  if(nod[max_ndx].traceb == -1) return -1;
  else return max_ndx;
}

/* Kept for upstream symbol compatibility */
void score_connection(struct _node *nod, int p1, int p2, struct _training *tinf,
                      int flag) {
  struct _node *n1 = &(nod[p1]), *n2 = &(nod[p2]), *n3;
  int i, left = n1->ndx, right = n2->ndx, bnd, ovlp = 0, maxfr = -1;
  double score = 0.0, scr_mod = 0.0, maxval;

  if(n1->type != STOP && n2->type != STOP && n1->strand == n2->strand) return;
  else if(n1->strand == 1 && n1->type != STOP && n2->strand == -1) return;
  else if(n1->strand == -1 && n1->type == STOP && n2->strand == 1) return;
  else if(n1->strand == -1 && n1->type != STOP && n2->strand == 1 && n2->type ==
          STOP) return;

  if(n1->traceb == -1 && n1->strand == 1 && n1->type == STOP) return;
  if(n1->traceb == -1 && n1->strand == -1 && n1->type != STOP) return;

  else if(n1->strand == n2->strand && n1->strand == 1 && n1->type != STOP &&
          n2->type == STOP) {
    if(n2->stop_val >= n1->ndx) return;
    if(n1->ndx % 3 != n2->ndx % 3) return;
    right += 2;
    if(flag == 0) scr_mod = tinf->bias[0]*n1->gc_score[0] +
                  tinf->bias[1]*n1->gc_score[1] + tinf->bias[2]*n1->gc_score[2];
    else if(flag == 1) score = n1->cscore + n1->sscore;
  }
  else if(n1->strand == n2->strand && n1->strand == -1 && n1->type == STOP &&
          n2->type != STOP) {
    if(n1->stop_val <= n2->ndx) return;
    if(n1->ndx % 3 != n2->ndx % 3) return;
    left -= 2;
    if(flag == 0) scr_mod = tinf->bias[0]*n2->gc_score[0] +
                  tinf->bias[1]*n2->gc_score[1] + tinf->bias[2]*n2->gc_score[2];
    else if(flag == 1) score = n2->cscore + n2->sscore;
  }
  else if(n1->strand == 1 && n1->type == STOP && n2->strand == 1 && n2->type !=
          STOP) {
    left += 2;
    if(left >= right) return;
    if(flag == 1) score = intergenic_mod(n1, n2, tinf);
  }
  else if(n1->strand == 1 && n1->type == STOP && n2->strand == -1 && n2->type ==
          STOP) {
    left += 2; right -= 2;
    if(left >= right) return;
    maxfr = -1; maxval = 0.0;
    for(i = 0; i < 3; i++) {
      if(n2->star_ptr[i] == -1) continue;
      n3 = &(nod[n2->star_ptr[i]]);
      ovlp = left - n3->stop_val + 3;
      if(ovlp <= 0 || ovlp >= MAX_OPP_OVLP) continue;
      if(ovlp >= n3->ndx - left) continue;
      if(n1->traceb == -1) continue;
      if(ovlp >= n3->stop_val - nod[n1->traceb].ndx - 2) continue;
      if((flag == 1 && n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf) >
          maxval) || (flag == 0 && tinf->bias[0]*n3->gc_score[0] +
          tinf->bias[1]*n3->gc_score[1] + tinf->bias[2]*n3->gc_score[2] >
          maxval)) {
        maxfr = i;
        maxval = n3->cscore + n3->sscore + intergenic_mod(n3, n2, tinf);
      }
    }
    if(maxfr != -1) {
      n3 = &(nod[n2->star_ptr[maxfr]]);
      if(flag == 0) scr_mod = tinf->bias[0]*n3->gc_score[0] +
                    tinf->bias[1]*n3->gc_score[1] +
                    tinf->bias[2]*n3->gc_score[2];
      else if(flag == 1) score = n3->cscore + n3->sscore +
              intergenic_mod(n3, n2, tinf);
    }
    else if(flag == 1) score = intergenic_mod(n1, n2, tinf);
  }
  else if(n1->strand == -1 && n1->type != STOP && n2->strand == -1 && n2->type
          == STOP) {
    right -= 2;
    if(left >= right) return;
    if(flag == 1) score = intergenic_mod(n1, n2, tinf);
  }
  else if(n1->strand == -1 && n1->type != STOP && n2->strand == 1 && n2->type
          != STOP) {
    if(left >= right) return;
    if(flag == 1) score = intergenic_mod(n1, n2, tinf);
  }
  else if(n1->strand == 1 && n2->strand == 1 && n1->type == STOP && n2->type ==
          STOP) {
    if(n2->stop_val >= n1->ndx) return;
    if(n1->star_ptr[n2->ndx%3] == -1) return;
    n3 = &(nod[n1->star_ptr[n2->ndx%3]]);
    left = n3->ndx; right += 2;
    if(flag == 0) scr_mod = tinf->bias[0]*n3->gc_score[0] +
                  tinf->bias[1]*n3->gc_score[1] + tinf->bias[2]*n3->gc_score[2];
    else if(flag == 1) score = n3->cscore + n3->sscore +
                       intergenic_mod(n1, n3, tinf);
  }
  else if(n1->strand == -1 && n1->type == STOP && n2->strand == -1 && n2->type
          == STOP) {
    if(n1->stop_val <= n2->ndx) return;
    if(n2->star_ptr[n1->ndx%3] == -1) return;
    n3 = &(nod[n2->star_ptr[n1->ndx%3]]);
    left -= 2; right = n3->ndx;
    if(flag == 0) scr_mod = tinf->bias[0]*n3->gc_score[0] +
                  tinf->bias[1]*n3->gc_score[1] + tinf->bias[2]*n3->gc_score[2];
    else if(flag == 1) score = n3->cscore + n3->sscore +
                       intergenic_mod(n3, n2, tinf);
  }
  else if(n1->strand == 1 && n1->type == STOP && n2->strand == -1 && n2->type
          != STOP) {
    if(n2->stop_val-2 >= n1->ndx+2) return;
    ovlp = (n1->ndx+2) - (n2->stop_val-2) + 1;
    if(ovlp >= MAX_OPP_OVLP) return;
    if((n1->ndx+2 - n2->stop_val-2 + 1) >= (n2->ndx -n1->ndx+3 + 1)) return;
    if(n1->traceb == -1) bnd = 0;
    else bnd = nod[n1->traceb].ndx;
    if((n1->ndx+2 - n2->stop_val-2 + 1) >= (n2->stop_val-3 - bnd + 1)) return;
    left = n2->stop_val-2;
    if(flag == 0) scr_mod = tinf->bias[0]*n2->gc_score[0] +
                  tinf->bias[1]*n2->gc_score[1] + tinf->bias[2]*n2->gc_score[2];
    else if(flag == 1) score = n2->cscore + n2->sscore - 0.15*tinf->st_wt;
  }

  if(flag == 0) score = ((double)(right-left+1-(ovlp*2)))*scr_mod;

  if(n1->score + score >= n2->score) {
    n2->score = n1->score + score;
    n2->traceb = p1;
    n2->ov_mark = maxfr;
  }
}

/*******************************************************************************
  Sometimes bad genes creep into the model due to the node distance constraint
  in the dynamic programming routine.  This routine just does a sweep through
  the genes and eliminates ones with negative scores.
*******************************************************************************/

void eliminate_bad_genes(struct _node *nod, int dbeg, struct _training *tinf) {
  int path;

  if(dbeg == -1) return;
  path = dbeg;
  while(nod[path].traceb != -1) path = nod[path].traceb;
  while(nod[path].tracef != -1) {
    if(nod[path].strand == 1 && nod[path].type == STOP)
      nod[nod[path].tracef].sscore += intergenic_mod(&nod[path],
                                      &nod[nod[path].tracef], tinf);
    if(nod[path].strand == -1 && nod[path].type != STOP)
      nod[path].sscore += intergenic_mod(&nod[path], &nod[nod[path].tracef],
                          tinf);
    path = nod[path].tracef;
  }

  path = dbeg;
  while(nod[path].traceb != -1) path = nod[path].traceb;
  while(nod[path].tracef != -1) {
    if(nod[path].strand == 1 && nod[path].type != STOP &&
       nod[path].cscore + nod[path].sscore < 0) {
      nod[path].elim = 1; nod[nod[path].tracef].elim = 1;
    }
    if(nod[path].strand == -1 && nod[path].type == STOP &&
       nod[nod[path].tracef].cscore + nod[nod[path].tracef].sscore < 0) {
      nod[path].elim = 1; nod[nod[path].tracef].elim = 1;
    }
    path = nod[path].tracef;
  }
}
