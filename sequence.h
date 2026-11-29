/*******************************************************************************
    PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm)
    Copyright (C) 2007-2016 University of Tennessee / UT-Battelle

    Code Author:  Doug Hyatt

    Modified in TervurenCDS 0.1.0rc1 (2026): inline 2-bit base/codon/k-mer
    helpers, dynamic sequence buffers, and gzip/buffered terv_input support.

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

#ifndef _SEQ_H
#define _SEQ_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include "bitmap.h"
#include "training.h"
#include "terv_io.h"

#define MAX_SEQ 32000000
#define MAX_LINE 10000
#define WINDOW 120
#define MASK_SIZE 50
#define MAX_MASKS 5000
#define ATG 0
#define GTG 1
#define TTG 2
#define STOP 3
#define ACCEPT "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789.:^*$@!+_?-|"

/* Tail padding in bytes on seq/rseq/useq allocations for safe wide k-mer loads */
#define TERV_SEQ_PAD 16

typedef struct _mask {
  int begin;
  int end;
} mask;

/* Dynamically growable packed sequence buffer (avoids 20 MiB static allocation) */
typedef struct terv_seqbuf {
  unsigned char *seq;
  unsigned char *useq;
  int cap_bp;
} terv_seqbuf;

int terv_seqbuf_init(terv_seqbuf *sb, int initial_bp);
int terv_seqbuf_ensure(terv_seqbuf *sb, int needed_bp);
void terv_seqbuf_clear_prefix(terv_seqbuf *sb, int len_bp);
void terv_seqbuf_free(terv_seqbuf *sb);

int read_seq_training(FILE *, unsigned char *, unsigned char *, double *, int,
                      mask *, int *);
int read_seq_training_io(terv_input *, terv_seqbuf *, double *, int,
                         mask *, int *);

int next_seq_multi(FILE *, unsigned char *, unsigned char *, int *, double *,
                   int, mask *, int *, char *, char *);
int next_seq_multi_io(terv_input *, terv_seqbuf *, int *, double *,
                      int, mask *, int *, char *, char *);

void rcom_seq(unsigned char *, unsigned char *, unsigned char *, int);

void calc_short_header(char *header, char *short_header, int);

/* Fast inline 2-bit base extraction: A=0, G=1, C/N=2, T=3 */
static inline unsigned int terv_base2(const unsigned char *seq, int n) {
  unsigned int u = (unsigned int)n;
  return (unsigned int)((seq[u >> 2] >> ((u & 3u) << 1)) & 3u);
}

static inline int is_a(const unsigned char *seq, int n) {
  return terv_base2(seq, n) == 0u;
}

static inline int is_g(const unsigned char *seq, int n) {
  return terv_base2(seq, n) == 1u;
}

static inline int is_c(const unsigned char *seq, int n) {
  return terv_base2(seq, n) == 2u;
}

static inline int is_t(const unsigned char *seq, int n) {
  return terv_base2(seq, n) == 3u;
}

static inline int is_n(const unsigned char *useq, int n) {
  return (int)test(useq, n);
}

static inline int is_gc(const unsigned char *seq, int n) {
  unsigned int b = terv_base2(seq, n);
  return (int)((b ^ (b >> 1)) & 1u);
}

/* Fast inline k-mer extraction (exact match to bit-loop mer_ndx) */
static inline int mer_ndx(int len, const unsigned char *seq, int pos) {
  if(len <= 6) {
    unsigned int u = (unsigned int)pos;
    unsigned int b = u >> 2;
    unsigned int shift = (u & 3u) << 1;
    unsigned int w = (unsigned int)seq[b]
                   | ((unsigned int)seq[b + 1] << 8)
                   | ((unsigned int)seq[b + 2] << 16);
    return (int)((w >> shift) & ((1u << (2 * len)) - 1u));
  } else {
    int i, ndx = 0;
    for(i = 0; i < 2 * len; i++) ndx |= ((int)test(seq, pos * 2 + i) << i);
    return ndx;
  }
}

/* Fast 6-bit codon extraction: c = b0 | (b1 << 2) | (b2 << 4) */
static inline unsigned int terv_codon6(const unsigned char *seq, int n) {
  unsigned int u = (unsigned int)n;
  unsigned int b = u >> 2;
  unsigned int shift = (u & 3u) << 1;
  unsigned int w = (unsigned int)seq[b] | ((unsigned int)seq[b + 1] << 8);
  return (w >> shift) & 0x3fu;
}

static inline int is_atg(const unsigned char *seq, int n) {
  return terv_codon6(seq, n) == 28u;
}

static inline int is_gtg(const unsigned char *seq, int n) {
  return terv_codon6(seq, n) == 29u;
}

static inline int is_ttg(const unsigned char *seq, int n) {
  return terv_codon6(seq, n) == 31u;
}

static inline int is_stop(const unsigned char *seq, int n,
                          const struct _training *tinf) {
  unsigned int c = terv_codon6(seq, n);
  int tt = tinf->trans_table;

  if(tt == 11) {
    return (c == 3u || c == 7u || c == 19u);
  }
  /* TAG (19) */
  if(c == 19u) {
    if(tt == 6 || tt == 15 || tt == 16 || tt == 22) return 0;
    return 1;
  }
  /* TGA (7) */
  if(c == 7u) {
    if((tt >= 2 && tt <= 5) || tt == 9 || tt == 10 || tt == 13 ||
       tt == 14 || tt == 21 || tt == 25) return 0;
    return 1;
  }
  /* TAA (3) */
  if(c == 3u) {
    if(tt == 6 || tt == 14) return 0;
    return 1;
  }
  /* Code 2: AGA (4), AGG (20) */
  if(tt == 2 && (c == 4u || c == 20u)) return 1;
  /* Code 22: TCA (11) */
  if(tt == 22 && c == 11u) return 1;
  /* Code 23: TTA (15) */
  if(tt == 23 && c == 15u) return 1;
  return 0;
}

static inline int is_start(const unsigned char *seq, int n,
                           const struct _training *tinf) {
  unsigned int c = terv_codon6(seq, n);
  int tt = tinf->trans_table;

  /* ATG (28) */
  if(c == 28u) return 1;
  if(tt == 11) return (c == 29u || c == 31u);

  /* Codes that only use ATG */
  if(tt == 6 || tt == 10 || tt == 14 || tt == 15 || tt == 16 || tt == 22)
    return 0;

  /* GTG (29) */
  if(c == 29u) {
    if(tt == 1 || tt == 3 || tt == 12 || tt == 22) return 0;
    return 1;
  }

  /* TTG (31) */
  if(c == 31u) {
    if(tt < 4 || tt == 9 || (tt >= 21 && tt < 25)) return 0;
    return 1;
  }

  return 0;
}

double gc_content(unsigned char *, int, int);

char amino(unsigned char *, int, struct _training *, int);
int amino_num(char);
char amino_letter(int);

int rframe(int, int);
int max_fr(int, int, int);

int *calc_most_gc_frame(unsigned char *, int);

void start_text(char *, int);
void mer_text(char *, int, int);
void calc_mer_bg(int, unsigned char *, unsigned char *, int, double *);

int shine_dalgarno_exact(unsigned char *, int, int, double *);
int shine_dalgarno_mm(unsigned char *, int, int, double *);

static inline int imin(int x, int y) {
  return (x < y) ? x : y;
}

#endif
