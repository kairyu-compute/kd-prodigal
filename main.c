/*******************************************************************************
    PRODIGAL (PROkaryotic DynamIc Programming Genefinding ALgorithm)
    Copyright (C) 2007-2016 University of Tennessee / UT-Battelle

    Code Author:  Doug Hyatt

    Modified in TervurenCDS 0.1.0rc1 (2026): multi-threaded pthreads contig
    execution (-T/--threads), advisory --memory-budget batching, native
    libdeflate .fa.gz input support, dynamic sequence/node/gene allocation,
    and strict C11 prototypes.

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

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "sequence.h"
#include "metagenomic.h"
#include "node.h"
#include "dprog.h"
#include "gene.h"
#include "terv_io.h"
#include "terv_parallel.h"

#define VERSION "2.6.3"
#define DATE "February, 2016"
#define TERVURENCDS_VERSION "0.1.0rc1"

#define MIN_SINGLE_GENOME 20000
#define IDEAL_SINGLE_GENOME 100000

void version(void);
void usage(const char *);
void help(void);

static int parse_positive_int(const char *s, int *out_val) {
  char *endp = NULL;
  long v;
  if(s == NULL || s[0] == '\0') return -1;
  v = strtol(s, &endp, 10);
  if(endp == s || *endp != '\0' || v < 1 || v > 1024) return -1;
  *out_val = (int)v;
  return 0;
}

static char *terv_strdup(const char *s) {
  size_t len = strlen(s) + 1u;
  char *copy = (char *)malloc(len);
  if(copy != NULL) memcpy(copy, s, len);
  return copy;
}

static void write_checked(const char *buf, size_t len, FILE *fp,
                          const char *label) {
  if(len > 0u && fwrite(buf, 1u, len, fp) != len) {
    fprintf(stderr, "\nError: failed writing %s output.\n\n", label);
    exit(17);
  }
}

int main(int argc, char *argv[]) {

  int rv, slen, nn, i, ipath, *gc_frame, do_training, output;
  int closed, do_mask, nmask, force_nonsd, user_tt, is_meta, num_seq, quiet;
  int req_threads, effective_threads, fnum;
  uint64_t memory_budget = 0ULL;
  uint64_t batch_byte_cap = 64ULL * 1024ULL * 1024ULL;
  double gc;
  char *train_file, *start_file, *trans_file, *nuc_file;
  char *input_file, *output_file;
  char cur_header[MAX_LINE], new_header[MAX_LINE], short_header[MAX_LINE];
  FILE *output_ptr, *start_ptr, *trans_ptr, *nuc_ptr;
  struct stat fbuf;
  struct _training tinf;
  struct _metagenomic_bin meta[NUM_META];
  mask mlist[MAX_MASKS];
  terv_input input_reader;
  terv_seqbuf sb;

  memset(&tinf, 0, sizeof(struct _training));
  for(i = 0; i < NUM_META; i++) {
    memset(&meta[i], 0, sizeof(struct _metagenomic_bin));
    strcpy(meta[i].desc, "None");
    meta[i].tinf = NULL;
  }

  nn = 0; slen = 0; ipath = 0; nmask = 0;
  user_tt = 0; is_meta = 0; num_seq = 0; quiet = 0;
  req_threads = 1;
  train_file = NULL; do_training = 0;
  start_file = NULL; trans_file = NULL; nuc_file = NULL;
  start_ptr = stdout; trans_ptr = stdout; nuc_ptr = stdout;
  input_file = NULL; output_file = NULL;
  output_ptr = stdout;
  output = 0; closed = 0; do_mask = 0; force_nonsd = 0;

  /***************************************************************************
    Set the start score weight (preserved verbatim from Prodigal v2.6.3).
  ***************************************************************************/
  tinf.st_wt = 4.35;
  tinf.trans_table = 11;

  /* Parse the command line arguments */
  for(i = 1; i < argc; i++) {
    if(strncmp(argv[i], "--threads=", 10) == 0) {
      if(parse_positive_int(argv[i] + 10, &req_threads) != 0)
        usage("Invalid thread count specified for --threads.");
    }
    else if(strncmp(argv[i], "--memory-budget=", 16) == 0) {
      if(terv_parse_memory_budget(argv[i] + 16, &memory_budget) != 0)
        usage("Invalid size specified for --memory-budget.");
    }
    else if(strcmp(argv[i], "--help") == 0) help();
    else if(strcmp(argv[i], "--version") == 0) version();
    else if(i == argc - 1 && (strcmp(argv[i], "-t") == 0
       || strcmp(argv[i], "-T") == 0 || strcmp(argv[i], "--threads") == 0
       || strcmp(argv[i], "--memory-budget") == 0
       || strcmp(argv[i], "-a") == 0 || strcmp(argv[i], "-A") == 0
       || strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "-D") == 0
       || strcmp(argv[i], "-g") == 0 || strcmp(argv[i], "-G") == 0
       || strcmp(argv[i], "-f") == 0 || strcmp(argv[i], "-F") == 0
       || strcmp(argv[i], "-s") == 0 || strcmp(argv[i], "-S") == 0
       || strcmp(argv[i], "-i") == 0 || strcmp(argv[i], "-I") == 0
       || strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "-O") == 0
       || strcmp(argv[i], "-p") == 0 || strcmp(argv[i], "-P") == 0))
      usage("-a/-d/-f/-g/-i/-o/-p/-s/-t/-T/--threads/--memory-budget options require parameters.");
    else if(strcmp(argv[i], "-c") == 0 || strcmp(argv[i], "-C") == 0)
      closed = 1;
    else if(strcmp(argv[i], "-q") == 0 || strcmp(argv[i], "-Q") == 0)
      quiet = 1;
    else if(strcmp(argv[i], "-m") == 0 || strcmp(argv[i], "-M") == 0)
      do_mask = 1;
    else if(strcmp(argv[i], "-n") == 0 || strcmp(argv[i], "-N") == 0)
      force_nonsd = 1;
    else if(strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "-H") == 0) help();
    else if(strcmp(argv[i], "-v") == 0 || strcmp(argv[i], "-V") == 0) version();
    else if(strcmp(argv[i], "-a") == 0 || strcmp(argv[i], "-A") == 0) {
      trans_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-d") == 0 || strcmp(argv[i], "-D") == 0) {
      nuc_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-i") == 0 || strcmp(argv[i], "-I") == 0) {
      input_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-o") == 0 || strcmp(argv[i], "-O") == 0) {
      output_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-s") == 0 || strcmp(argv[i], "-S") == 0) {
      start_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-t") == 0) {
      train_file = argv[i + 1];
      i++;
    }
    else if(strcmp(argv[i], "-T") == 0 || strcmp(argv[i], "--threads") == 0) {
      if(parse_positive_int(argv[i + 1], &req_threads) != 0)
        usage("Invalid thread count specified for -T/--threads.");
      i++;
    }
    else if(strcmp(argv[i], "--memory-budget") == 0) {
      if(terv_parse_memory_budget(argv[i + 1], &memory_budget) != 0)
        usage("Invalid size specified for --memory-budget.");
      i++;
    }
    else if(strcmp(argv[i], "-g") == 0 || strcmp(argv[i], "-G") == 0) {
      tinf.trans_table = atoi(argv[i + 1]);
      if(tinf.trans_table < 1 || tinf.trans_table > 25 || tinf.trans_table == 7
         || tinf.trans_table == 8 || (tinf.trans_table >= 17 && tinf.trans_table
         <= 20))
        usage("Invalid translation table specified.");
      user_tt = tinf.trans_table;
      i++;
    }
    else if(strcmp(argv[i], "-p") == 0 || strcmp(argv[i], "-P") == 0) {
      if(argv[i + 1][0] == '0' || argv[i + 1][0] == 's' || argv[i + 1][0] == 'S')
        is_meta = 0;
      else if(argv[i + 1][0] == '1' || argv[i + 1][0] == 'm' || argv[i + 1][0] == 'M')
        is_meta = 1;
      else usage("Invalid meta/single genome type specified.");
      i++;
    }
    else if(strcmp(argv[i], "-f") == 0 || strcmp(argv[i], "-F") == 0) {
      if(strncmp(argv[i + 1], "0", 1) == 0 || strcmp(argv[i + 1], "gbk") == 0 ||
         strcmp(argv[i + 1], "GBK") == 0)
        output = 0;
      else if(strncmp(argv[i + 1], "1", 1) == 0 || strcmp(argv[i + 1], "gca") == 0
              || strcmp(argv[i + 1], "GCA") == 0)
        output = 1;
      else if(strncmp(argv[i + 1], "2", 1) == 0 || strcmp(argv[i + 1], "sco") == 0
              || strcmp(argv[i + 1], "SCO") == 0)
        output = 2;
      else if(strncmp(argv[i + 1], "3", 1) == 0 || strcmp(argv[i + 1], "gff") == 0
              || strcmp(argv[i + 1], "GFF") == 0)
        output = 3;
      else usage("Invalid output format specified.");
      i++;
    }
    else usage("Unknown option.");
  }

  /* Print header (with prominent GPL-3.0 Section 5(a) modification notice) */
  if(quiet == 0) {
    fprintf(stderr, "-------------------------------------\n");
    fprintf(stderr, "TervurenCDS v%s (Prodigal v%s flavor)\n",
            TERVURENCDS_VERSION, VERSION);
    fprintf(stderr, "Modified from PRODIGAL v%s [%s] (GPL-3.0)\n", VERSION, DATE);
    fprintf(stderr, "Original: Univ of Tenn / ORNL (Doug Hyatt et al.)\n");
    fprintf(stderr, "Threads: %d | Gzip backend: %s\n",
            req_threads, terv_gzip_backend_name());
    fprintf(stderr, "-------------------------------------\n");
  }

  /* Read in the training file (if specified) */
  if(train_file != NULL) {
    if(is_meta == 1) {
      fprintf(stderr, "\nError: cannot specify metagenomic sequence with a");
      fprintf(stderr, " training file.\n");
      exit(2);
    }
    rv = read_training_file(train_file, &tinf);
    if(rv == 1) do_training = 1;
    else {
      if(force_nonsd == 1) {
        fprintf(stderr, "\nError: cannot force non-SD finder with a training");
        fprintf(stderr, " file already created!\n"); exit(3);
      }
      if(quiet == 0)
        fprintf(stderr, "Reading in training data from file %s...", train_file);
      if(user_tt > 0 && user_tt != tinf.trans_table) {
        fprintf(stderr, "\n\nWarning: user-specified translation table does");
        fprintf(stderr, "not match the one in the specified training file! \n\n");
      }
      if(rv == -1) {
        fprintf(stderr, "\n\nError: training file did not read correctly!\n");
        exit(4);
      }
      if(quiet == 0) {
        fprintf(stderr, "done!\n");
        fprintf(stderr, "-------------------------------------\n");
      }
    }
  }

  /* If reading from interactive terminal stdin with no -i, print help */
  if(is_meta == 0 && train_file == NULL && input_file == NULL) {
    fnum = fileno(stdin);
    if(fstat(fnum, &fbuf) == -1) {
      fprintf(stderr, "\nError: can't fstat standard input.\n\n");
      exit(5);
    }
    if(S_ISCHR(fbuf.st_mode)) help();
  }

  /* Open input stream (plain or gzip via libdeflate/zlib fallback) */
  {
    int need_rewind = (is_meta == 0 && do_training == 0 && train_file == NULL) ? 1 : 0;
    if(terv_input_open(&input_reader, input_file, need_rewind, quiet) != 0) {
      exit(5);
    }
  }

  if(output_file != NULL) {
    output_ptr = fopen(output_file, "w");
    if(output_ptr == NULL) {
      fprintf(stderr, "\nError: can't open output file %s.\n\n", output_file);
      terv_input_close(&input_reader);
      exit(6);
    }
  }
  if(start_file != NULL) {
    start_ptr = fopen(start_file, "w");
    if(start_ptr == NULL) {
      fprintf(stderr, "\nError: can't open start file %s.\n\n", start_file);
      terv_input_close(&input_reader);
      exit(7);
    }
  }
  if(trans_file != NULL) {
    trans_ptr = fopen(trans_file, "w");
    if(trans_ptr == NULL) {
      fprintf(stderr, "\nError: can't open translation file %s.\n\n", trans_file);
      terv_input_close(&input_reader);
      exit(8);
    }
  }
  if(nuc_file != NULL) {
    nuc_ptr = fopen(nuc_file, "w");
    if(nuc_ptr == NULL) {
      fprintf(stderr, "\nError: can't open gene nucleotide file %s.\n\n", nuc_file);
      terv_input_close(&input_reader);
      exit(16);
    }
  }

  if(terv_seqbuf_init(&sb, 262144) != 0) {
    fprintf(stderr, "\nError: Malloc failed on sequence buffer\n\n");
    exit(1);
  }

  /***************************************************************************
    Single Genome Training: Read in the sequence(s) and perform training.
  ***************************************************************************/
  if(is_meta == 0 && (do_training == 1 || (do_training == 0 && train_file == NULL))) {
    unsigned char *rseq = NULL;
    struct _node *nodes = NULL;
    int nodes_cap = 0;

    if(quiet == 0) {
      fprintf(stderr, "Request:  Single Genome, Phase:  Training\n");
      fprintf(stderr, "Reading in the sequence(s) to train...");
    }
    slen = read_seq_training_io(&input_reader, &sb, &(tinf.gc), do_mask, mlist, &nmask);
    if(slen == 0) {
      fprintf(stderr, "\n\nSequence read failed (file must be Fasta, ");
      fprintf(stderr, "Genbank, or EMBL format).\n\n");
      exit(9);
    }
    if(slen < MIN_SINGLE_GENOME) {
      fprintf(stderr, "\n\nError:  Sequence must be %d", MIN_SINGLE_GENOME);
      fprintf(stderr, " characters (only %d read).\n(Consider", slen);
      fprintf(stderr, " running with the -p meta option or finding");
      fprintf(stderr, " more contigs from the same genome.)\n\n");
      exit(10);
    }
    if(slen < IDEAL_SINGLE_GENOME) {
      fprintf(stderr, "\n\nWarning:  ideally Prodigal should be given at");
      fprintf(stderr, " least %d bases for ", IDEAL_SINGLE_GENOME);
      fprintf(stderr, "training.\nYou may get better results with the ");
      fprintf(stderr, "-p meta option.\n\n");
    }

    rseq = (unsigned char *)calloc((size_t)(slen / 4) + TERV_SEQ_PAD, 1u);
    if(rseq == NULL) {
      fprintf(stderr, "\nError: Malloc failed on reverse complement buffer\n\n");
      exit(1);
    }
    rcom_seq(sb.seq, rseq, sb.useq, slen);
    if(quiet == 0) {
      fprintf(stderr, "%d bp seq created, %.2f pct GC\n", slen, tinf.gc * 100.0);
    }

    if(quiet == 0) {
      fprintf(stderr, "Locating all potential starts and stops...");
    }
    nodes_cap = slen / 10 + 4096;
    if(nodes_cap < 4096) nodes_cap = 4096;
    nodes = (struct _node *)calloc((size_t)nodes_cap, sizeof(struct _node));
    if(nodes == NULL) {
      fprintf(stderr, "\nError: Malloc failed on nodes\n\n");
      exit(1);
    }
    nn = add_nodes_grow(sb.seq, rseq, slen, &nodes, &nodes_cap, closed, mlist,
                        nmask, &tinf);
    qsort(nodes, (size_t)nn, sizeof(struct _node), &compare_nodes);
    if(quiet == 0) {
      fprintf(stderr, "%d nodes\n", nn);
    }

    if(quiet == 0) {
      fprintf(stderr, "Looking for GC bias in different frames...");
    }
    gc_frame = calc_most_gc_frame(sb.seq, slen);
    if(gc_frame == NULL) {
      fprintf(stderr, "Malloc failed on gc frame plot\n\n");
      exit(11);
    }
    record_gc_bias(gc_frame, nodes, nn, &tinf);
    if(quiet == 0) {
      fprintf(stderr, "frame bias scores: %.2f %.2f %.2f\n", tinf.bias[0],
              tinf.bias[1], tinf.bias[2]);
    }
    free(gc_frame);

    if(quiet == 0) {
      fprintf(stderr, "Building initial set of genes to train from...");
    }
    record_overlapping_starts(nodes, nn, &tinf, 0);
    ipath = dprog(nodes, nn, &tinf, 0);
    if(quiet == 0) {
      fprintf(stderr, "done!\n");
    }

    if(quiet == 0) {
      fprintf(stderr, "Creating coding model and scoring nodes...");
    }
    calc_dicodon_gene(&tinf, sb.seq, rseq, slen, nodes, ipath);
    raw_coding_score(sb.seq, rseq, slen, nodes, nn, &tinf);
    if(quiet == 0) {
      fprintf(stderr, "done!\n");
    }

    if(quiet == 0) {
      fprintf(stderr, "Examining upstream regions and training starts...");
    }
    rbs_score(sb.seq, rseq, slen, nodes, nn, &tinf);
    train_starts_sd(sb.seq, rseq, slen, nodes, nn, &tinf);
    determine_sd_usage(&tinf);
    if(force_nonsd == 1) tinf.uses_sd = 0;
    if(tinf.uses_sd == 0) train_starts_nonsd(sb.seq, rseq, slen, nodes, nn, &tinf);
    if(quiet == 0) {
      fprintf(stderr, "done!\n");
    }

    free(nodes);
    free(rseq);

    /* If training file creation was requested, write it and exit. */
    if(do_training == 1) {
      if(quiet == 0) {
        fprintf(stderr, "Writing data to training file %s...", train_file);
      }
      rv = write_training_file(train_file, &tinf);
      if(rv != 0) {
        fprintf(stderr, "\nError: could not write training file!\n");
        exit(12);
      }
      else {
        if(quiet == 0) fprintf(stderr, "done!\n");
        terv_seqbuf_free(&sb);
        terv_input_close(&input_reader);
        exit(0);
      }
    }

    /* Rewind input stream for gene finding pass */
    if(quiet == 0) fprintf(stderr, "-------------------------------------\n");
    if(terv_input_rewind(&input_reader) != 0) {
      fprintf(stderr, "\nError: could not rewind input file.\n");
      exit(13);
    }

    terv_seqbuf_clear_prefix(&sb, slen);
    nn = 0; slen = 0; ipath = 0; nmask = 0;
  }

  /* Initialize metagenomic models only in -p meta mode */
  else if(is_meta == 1) {
    if(quiet == 0) {
      fprintf(stderr, "Request:  Metagenomic, Phase:  Training\n");
      fprintf(stderr, "Initializing training files...");
    }
    for(i = 0; i < NUM_META; i++) {
      meta[i].tinf = (struct _training *)calloc(1u, sizeof(struct _training));
      if(meta[i].tinf == NULL) {
        fprintf(stderr, "\nError: Malloc failed on training structure.\n\n");
        exit(1);
      }
    }
    initialize_metagenomic_bins(meta);
    if(quiet == 0) {
      fprintf(stderr, "done!\n");
      fprintf(stderr, "-------------------------------------\n");
    }
  }

  /* Apply Advisory --memory-budget cap on worker concurrency and batch size */
  effective_threads = req_threads;
  if(memory_budget > 0ULL) {
    uint64_t static_overhead = (is_meta == 1)
        ? (32ULL * 1024ULL * 1024ULL)
        : (4ULL * 1024ULL * 1024ULL);
    uint64_t avail = (memory_budget > static_overhead)
        ? (memory_budget - static_overhead)
        : 0ULL;
    int max_workers = (int)(avail / (8ULL * 1024ULL * 1024ULL));
    if(max_workers < 1) max_workers = 1;
    if(effective_threads > max_workers) {
      if(quiet == 0) {
        fprintf(stderr, "Advisory --memory-budget: capping workers from %d to %d\n",
                effective_threads, max_workers);
      }
      effective_threads = max_workers;
    }
    batch_byte_cap = avail / 2ULL;
    if(batch_byte_cap < 2ULL * 1024ULL * 1024ULL)
      batch_byte_cap = 2ULL * 1024ULL * 1024ULL;
    if(batch_byte_cap > 64ULL * 1024ULL * 1024ULL)
      batch_byte_cap = 64ULL * 1024ULL * 1024ULL;
  }

  /* Print out header for gene finding phase */
  if(quiet == 0) {
    if(is_meta == 1)
      fprintf(stderr, "Request:  Metagenomic, Phase:  Gene Finding\n");
    else fprintf(stderr, "Request:  Single Genome, Phase:  Gene Finding\n");
  }

  /* Prepare shared read-only job config */
  {
    terv_config cfg;
    cfg.is_meta = is_meta;
    cfg.closed = closed;
    cfg.output_fmt = output;
    cfg.want_trans = (trans_file != NULL) ? 1 : 0;
    cfg.want_nuc = (nuc_file != NULL) ? 1 : 0;
    cfg.want_start = (start_file != NULL) ? 1 : 0;
    cfg.prodigal_version = VERSION;
    cfg.single_tinf = &tinf;
    cfg.meta_bins = meta;

    sprintf(cur_header, "Prodigal_Seq_1");
    sprintf(new_header, "Prodigal_Seq_2");

    if(effective_threads == 1) {
      /* Low-memory direct streaming path for single-threaded execution */
      terv_worker_scratch sc;
      unsigned char *rseq_buf = NULL;
      int rseq_cap_bp = 0;

      terv_scratch_init(&sc);
      while((slen = next_seq_multi_io(&input_reader, &sb, &num_seq, &gc,
             do_mask, mlist, &nmask, cur_header, new_header)) != -1) {
        terv_contig c;
        if(slen == 0) {
          fprintf(stderr, "\nSequence read failed (file must be Fasta, ");
          fprintf(stderr, "Genbank, or EMBL format).\n\n");
          exit(14);
        }
        if(quiet == 0) {
          fprintf(stderr, "Finding genes in sequence #%d (%d bp)...",
                  num_seq, slen);
        }
        if(rseq_cap_bp < slen) {
          free(rseq_buf);
          rseq_cap_bp = slen;
          rseq_buf = (unsigned char *)calloc((size_t)(slen / 4) + TERV_SEQ_PAD, 1u);
          if(rseq_buf == NULL) {
            fprintf(stderr, "\nError: Malloc failed on rseq\n\n");
            exit(1);
          }
        }
        calc_short_header(cur_header, short_header, num_seq);

        memset(&c, 0, sizeof(c));
        c.num_seq = num_seq;
        c.slen = slen;
        c.gc = gc;
        c.seq = sb.seq;
        c.rseq = rseq_buf;
        c.useq = sb.useq;
        c.nmask = nmask;
        c.mlist = mlist;
        c.cur_header = cur_header;
        c.short_header = short_header;

        terv_process_contig_direct(
            &cfg, &c, &sc, output_ptr,
            cfg.want_trans ? trans_ptr : NULL,
            cfg.want_nuc ? nuc_ptr : NULL,
            cfg.want_start ? start_ptr : NULL);
        fflush(output_ptr);
        if(quiet == 0) fprintf(stderr, "done!\n");

        terv_seqbuf_clear_prefix(&sb, slen);
        memset(rseq_buf, 0, (size_t)(slen / 4) + TERV_SEQ_PAD);
        nmask = 0;
        strcpy(cur_header, new_header);
        sprintf(new_header, "Prodigal_Seq_%d\n", num_seq + 1);
      }
      free(rseq_buf);
      terv_scratch_free(&sc);
    }
    else {
      /* Multi-threaded batched parallel execution with deterministic ordered merge */
      terv_pool pool;
      int max_batch_contigs = effective_threads * 4;
      terv_contig *batch;
      int eof_reached = 0;

      if(max_batch_contigs < 32) max_batch_contigs = 32;
      if(max_batch_contigs > 256) max_batch_contigs = 256;

      batch = (terv_contig *)calloc((size_t)max_batch_contigs, sizeof(terv_contig));
      if(batch == NULL) {
        fprintf(stderr, "\nError: Malloc failed on contig batch\n\n");
        exit(1);
      }
      if(terv_pool_create(&pool, effective_threads, &cfg) != 0) {
        fprintf(stderr, "\nError: failed initializing worker thread pool\n\n");
        exit(1);
      }

      while(!eof_reached) {
        int batch_n = 0;
        uint64_t batch_bytes = 0ULL;

        while(batch_n < max_batch_contigs) {
          slen = next_seq_multi_io(&input_reader, &sb, &num_seq, &gc,
                                   do_mask, mlist, &nmask, cur_header, new_header);
          if(slen == -1) {
            eof_reached = 1;
            break;
          }
          if(slen == 0) {
            fprintf(stderr, "\nSequence read failed (file must be Fasta, ");
            fprintf(stderr, "Genbank, or EMBL format).\n\n");
            exit(14);
          }

          calc_short_header(cur_header, short_header, num_seq);
          {
            terv_contig *c = &batch[batch_n];
            size_t seq_bytes = (size_t)(slen / 4) + TERV_SEQ_PAD;
            size_t useq_bytes = (size_t)(slen / 8) + TERV_SEQ_PAD;
            memset(c, 0, sizeof(*c));
            c->num_seq = num_seq;
            c->slen = slen;
            c->gc = gc;
            c->seq = (unsigned char *)calloc(seq_bytes, 1u);
            c->rseq = (unsigned char *)calloc(seq_bytes, 1u);
            c->useq = (unsigned char *)calloc(useq_bytes, 1u);
            c->cur_header = terv_strdup(cur_header);
            c->short_header = terv_strdup(short_header);
            if(c->seq == NULL || c->rseq == NULL || c->useq == NULL ||
               c->cur_header == NULL || c->short_header == NULL) {
              fprintf(stderr, "\nError: Malloc failed on contig copy\n\n");
              exit(1);
            }
            memcpy(c->seq, sb.seq, (size_t)(slen / 4) + 1u);
            memcpy(c->useq, sb.useq, (size_t)(slen / 8) + 1u);
            c->nmask = nmask;
            if(nmask > 0) {
              c->mlist = (mask *)malloc((size_t)nmask * sizeof(mask));
              if(c->mlist == NULL) {
                fprintf(stderr, "\nError: Malloc failed on mask list\n\n");
                exit(1);
              }
              memcpy(c->mlist, mlist, (size_t)nmask * sizeof(mask));
            }
          }

          terv_seqbuf_clear_prefix(&sb, slen);
          nmask = 0;
          strcpy(cur_header, new_header);
          sprintf(new_header, "Prodigal_Seq_%d\n", num_seq + 1);

          batch_n++;
          batch_bytes += terv_estimate_contig_bytes(slen);
          if(batch_bytes >= batch_byte_cap) break;
        }

        if(batch_n == 0) break;

        if(terv_pool_run_batch(&pool, batch, batch_n) != 0) {
          fprintf(stderr, "\nError: parallel worker failed during gene finding.\n\n");
          exit(17);
        }

        /* Merge outputs in strict input contig order */
        for(i = 0; i < batch_n; i++) {
          terv_contig *c = &batch[i];
          if(quiet == 0) {
            fprintf(stderr, "Finding genes in sequence #%d (%d bp)...done!\n",
                    c->num_seq, c->slen);
          }
          write_checked(c->out_buf, c->out_len, output_ptr, "main");
          if(cfg.want_trans)
            write_checked(c->trans_buf, c->trans_len, trans_ptr, "protein");
          if(cfg.want_nuc)
            write_checked(c->nuc_buf, c->nuc_len, nuc_ptr, "nucleotide");
          if(cfg.want_start)
            write_checked(c->start_buf, c->start_len, start_ptr, "start");
          terv_contig_free(c);
        }
        fflush(output_ptr);
      }

      terv_pool_destroy(&pool);
      free(batch);
    }
  }

  if(num_seq == 0) {
    fprintf(stderr, "\nError:  no input sequences to analyze.\n\n");
    exit(18);
  }

  /* Free all memory */
  terv_seqbuf_free(&sb);
  for(i = 0; i < NUM_META; i++) {
    if(meta[i].tinf != NULL) free(meta[i].tinf);
  }

  /* Close all filehandles and exit */
  terv_input_close(&input_reader);
  if(output_ptr != stdout) fclose(output_ptr);
  if(start_ptr != stdout) fclose(start_ptr);
  if(trans_ptr != stdout) fclose(trans_ptr);
  if(nuc_ptr != stdout) fclose(nuc_ptr);

  return 0;
}

void version(void) {
  fprintf(stderr, "\nTervurenCDS v%s (Prodigal V%s: %s, GPL-3.0, gzip=%s)\n\n",
          TERVURENCDS_VERSION, VERSION, DATE, terv_gzip_backend_name());
  exit(0);
}

void usage(const char *msg) {
  fprintf(stderr, "\n%s\n", msg);
  fprintf(stderr, "\nUsage:  tervurencds [-a trans_file] [-c] [-d nuc_file]");
  fprintf(stderr, " [-f output_type]\n");
  fprintf(stderr, "                    [-g tr_table] [-h] [-i input_file] [-m]");
  fprintf(stderr, " [-n] [-o output_file]\n");
  fprintf(stderr, "                    [-p mode] [-q] [-s start_file]");
  fprintf(stderr, " [-t training_file] [-T threads]\n");
  fprintf(stderr, "                    [--threads threads] [--memory-budget size] [-v]\n");
  fprintf(stderr, "\nDo 'tervurencds -h' for more information.\n\n");
  exit(15);
}

void help(void) {
  fprintf(stderr, "\nUsage:  tervurencds [-a trans_file] [-c] [-d nuc_file]");
  fprintf(stderr, " [-f output_type]\n");
  fprintf(stderr, "                    [-g tr_table] [-h] [-i input_file] [-m]");
  fprintf(stderr, " [-n] [-o output_file]\n");
  fprintf(stderr, "                    [-p mode] [-q] [-s start_file]");
  fprintf(stderr, " [-t training_file] [-T threads]\n");
  fprintf(stderr, "                    [--threads threads] [--memory-budget size] [-v]\n");
  fprintf(stderr, "\n         -a:  Write protein translations to the selected ");
  fprintf(stderr, "file.\n");
  fprintf(stderr, "         -c:  Closed ends.  Do not allow genes to run off ");
  fprintf(stderr, "edges.\n");
  fprintf(stderr, "         -d:  Write nucleotide sequences of genes to the ");
  fprintf(stderr, "selected file.\n");
  fprintf(stderr, "         -f:  Select output format (gbk, gff, or sco).  ");
  fprintf(stderr, "Default is gbk.\n");
  fprintf(stderr, "         -g:  Specify a translation table to use (default");
  fprintf(stderr, " 11).\n");
  fprintf(stderr, "         -h:  Print help menu and exit.\n");
  fprintf(stderr, "         -i:  Specify FASTA/Genbank input file (plain or .gz; ");
  fprintf(stderr, "default reads stdin).\n");
  fprintf(stderr, "         -m:  Treat runs of N as masked sequence; don't");
  fprintf(stderr, " build genes across them.\n");
  fprintf(stderr, "         -n:  Bypass Shine-Dalgarno trainer and force");
  fprintf(stderr, " a full motif scan.\n");
  fprintf(stderr, "         -o:  Specify output file (default writes to ");
  fprintf(stderr, "stdout).\n");
  fprintf(stderr, "         -p:  Select procedure (single or meta).  Default");
  fprintf(stderr, " is single.\n");
  fprintf(stderr, "         -q:  Run quietly (suppress normal stderr output).\n");
  fprintf(stderr, "         -s:  Write all potential genes (with scores) to");
  fprintf(stderr, " the selected file.\n");
  fprintf(stderr, "         -t:  Write a training file (if none exists); ");
  fprintf(stderr, "otherwise, read and use\n");
  fprintf(stderr, "              the specified training file.\n");
  fprintf(stderr, "         -T, --threads:  Worker threads for multi-contig gene ");
  fprintf(stderr, "finding (default 1).\n");
  fprintf(stderr, "         --memory-budget:  Advisory memory cap on concurrent ");
  fprintf(stderr, "contig batches (e.g. 128M, 1G).\n");
  fprintf(stderr, "         -v:  Print version number and exit.\n\n");
  exit(0);
}
