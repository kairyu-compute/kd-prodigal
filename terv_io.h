/*******************************************************************************
    TervurenCDS 0.1.0rc1 (2026) - Gzip/Plain Input & Budget Utilities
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

#ifndef TERV_IO_H_
#define TERV_IO_H_

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

typedef struct terv_input {
  FILE *fp;
  int owns_fp;
  char *io_buf;
  unsigned char *mem_buf;
  size_t mem_len;
  size_t mem_pos;
  int is_mem;
  int is_gzip;
} terv_input;

/* Open a file path (or stdin if path == NULL) with transparent gzip support.
 * need_rewind != 0 guarantees terv_input_rewind() works (e.g. single-genome
 * training followed by gene finding, even when reading from piped stdin).
 * Returns 0 on success, non-zero on error (message printed to stderr).
 */
int terv_input_open(terv_input *in, const char *path, int need_rewind, int quiet);

/* Wrap an already-open FILE * (non-owning). */
void terv_input_wrap_file(terv_input *in, FILE *fp);

/* Exact fgets()-compatible line reader. */
char *terv_input_gets(char *dst, int size, terv_input *in);

/* Rewind input to byte 0. Returns 0 on success, -1 on failure. */
int terv_input_rewind(terv_input *in);

/* Close and release resources. */
void terv_input_close(terv_input *in);

/* Parse human-readable memory budget string (e.g., "256M", "1G", "512K").
 * Returns 0 on success and writes bytes to *out_bytes; -1 on invalid syntax.
 */
int terv_parse_memory_budget(const char *arg, uint64_t *out_bytes);

/* Return static string naming the compiled gzip backend. */
const char *terv_gzip_backend_name(void);

#endif
