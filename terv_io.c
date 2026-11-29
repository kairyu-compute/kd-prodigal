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

#include "terv_io.h"

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif

#ifdef HAVE_ZLIB
#include <zlib.h>
#endif

#define TERV_IO_BUFSIZE (256u * 1024u)

const char *terv_gzip_backend_name(void) {
#ifdef HAVE_LIBDEFLATE
  return "libdeflate";
#elif defined(HAVE_ZLIB)
  return "zlib";
#else
  return "none";
#endif
}

static int read_entire_stream(FILE *fp, unsigned char **out_buf, size_t *out_len) {
  size_t cap = 65536u;
  size_t len = 0u;
  unsigned char *buf = (unsigned char *)malloc(cap);
  if(buf == NULL) return -1;

  for(;;) {
    if(len == cap) {
      size_t new_cap = cap * 2u;
      unsigned char *tmp;
      if(new_cap < cap) {
        free(buf);
        return -1;
      }
      tmp = (unsigned char *)realloc(buf, new_cap);
      if(tmp == NULL) {
        free(buf);
        return -1;
      }
      buf = tmp;
      cap = new_cap;
    }
    size_t n = fread(buf + len, 1u, cap - len, fp);
    len += n;
    if(n == 0u) {
      if(ferror(fp)) {
        free(buf);
        return -1;
      }
      break;
    }
  }

  *out_buf = buf;
  *out_len = len;
  return 0;
}

static int read_entire_file(FILE *fp, unsigned char **out_buf, size_t *out_len) {
  struct stat st;
  if(fstat(fileno(fp), &st) == 0 && S_ISREG(st.st_mode) && st.st_size > 0) {
    size_t sz = (size_t)st.st_size;
    unsigned char *buf = (unsigned char *)malloc(sz);
    size_t total = 0u;
    if(buf == NULL) return -1;
    while(total < sz) {
      size_t n = fread(buf + total, 1u, sz - total, fp);
      if(n == 0u) break;
      total += n;
    }
    if(ferror(fp)) {
      free(buf);
      return -1;
    }
    *out_buf = buf;
    *out_len = total;
    return 0;
  }
  return read_entire_stream(fp, out_buf, out_len);
}

#ifdef HAVE_LIBDEFLATE
static uint32_t read_le32(const unsigned char *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
         ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

/* Decompress single-member or multi-member gzip (including BGZF) using libdeflate. */
static int decompress_gzip_libdeflate(const unsigned char *in_buf, size_t in_len,
                                      unsigned char **out_buf, size_t *out_len) {
  struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
  size_t in_pos = 0u;
  size_t out_pos = 0u;
  size_t out_cap;
  unsigned char *buf;

  if(d == NULL) return -1;

  /* Initial capacity hint: ISIZE trailer if plausible, else 4x input size */
  out_cap = (in_len >= 18u) ? (size_t)read_le32(in_buf + in_len - 4u) : 0u;
  if(out_cap < in_len * 4u) out_cap = in_len * 4u;
  if(out_cap < 65536u) out_cap = 65536u;
  if(out_cap > (size_t)1024u * 1024u * 1024u && out_cap > in_len * 16u) {
    out_cap = in_len * 6u;
  }

  buf = (unsigned char *)malloc(out_cap);
  if(buf == NULL) {
    libdeflate_free_decompressor(d);
    return -1;
  }

  while(in_pos < in_len) {
    size_t consumed = 0u;
    size_t produced = 0u;
    enum libdeflate_result res;

    if(out_cap - out_pos < 4096u) {
      size_t new_cap = out_cap * 2u;
      unsigned char *tmp;
      if(new_cap < out_cap) {
        free(buf);
        libdeflate_free_decompressor(d);
        return -1;
      }
      tmp = (unsigned char *)realloc(buf, new_cap);
      if(tmp == NULL) {
        free(buf);
        libdeflate_free_decompressor(d);
        return -1;
      }
      buf = tmp;
      out_cap = new_cap;
    }

    res = libdeflate_gzip_decompress_ex(
        d, in_buf + in_pos, in_len - in_pos,
        buf + out_pos, out_cap - out_pos,
        &consumed, &produced);

    if(res == LIBDEFLATE_SUCCESS) {
      if(consumed == 0u) {
        free(buf);
        libdeflate_free_decompressor(d);
        return -1;
      }
      in_pos += consumed;
      out_pos += produced;
    } else if(res == LIBDEFLATE_INSUFFICIENT_SPACE) {
      size_t new_cap = out_cap * 2u;
      unsigned char *tmp;
      if(new_cap < out_cap) {
        free(buf);
        libdeflate_free_decompressor(d);
        return -1;
      }
      tmp = (unsigned char *)realloc(buf, new_cap);
      if(tmp == NULL) {
        free(buf);
        libdeflate_free_decompressor(d);
        return -1;
      }
      buf = tmp;
      out_cap = new_cap;
    } else {
      free(buf);
      libdeflate_free_decompressor(d);
      return -1;
    }
  }

  libdeflate_free_decompressor(d);
  *out_buf = buf;
  *out_len = out_pos;
  return 0;
}
#endif

#if !defined(HAVE_LIBDEFLATE) && defined(HAVE_ZLIB)
/* Fallback multi-member gzip decompression using zlib inflateInit2(+31). */
static int decompress_gzip_zlib(const unsigned char *in_buf, size_t in_len,
                                unsigned char **out_buf, size_t *out_len) {
  z_stream zs;
  size_t out_cap = in_len * 4u;
  size_t out_pos = 0u;
  unsigned char *buf;
  int ret;

  if(out_cap < 65536u) out_cap = 65536u;
  buf = (unsigned char *)malloc(out_cap);
  if(buf == NULL) return -1;

  memset(&zs, 0, sizeof(zs));
  zs.next_in = (Bytef *)in_buf;
  zs.avail_in = (uInt)(in_len > UINT_MAX ? UINT_MAX : in_len);
  size_t in_remaining = in_len - (size_t)zs.avail_in;

  if(inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
    free(buf);
    return -1;
  }

  for(;;) {
    if(out_cap - out_pos < 16384u) {
      size_t new_cap = out_cap * 2u;
      unsigned char *tmp;
      if(new_cap < out_cap) {
        inflateEnd(&zs);
        free(buf);
        return -1;
      }
      tmp = (unsigned char *)realloc(buf, new_cap);
      if(tmp == NULL) {
        inflateEnd(&zs);
        free(buf);
        return -1;
      }
      buf = tmp;
      out_cap = new_cap;
    }

    zs.next_out = (Bytef *)(buf + out_pos);
    size_t avail = out_cap - out_pos;
    zs.avail_out = (uInt)(avail > UINT_MAX ? UINT_MAX : avail);
    uInt before_out = zs.avail_out;

    ret = inflate(&zs, Z_NO_FLUSH);
    out_pos += (size_t)(before_out - zs.avail_out);

    if(zs.avail_in == 0u && in_remaining > 0u) {
      uInt chunk = (uInt)(in_remaining > UINT_MAX ? UINT_MAX : in_remaining);
      zs.avail_in = chunk;
      in_remaining -= (size_t)chunk;
    }

    if(ret == Z_STREAM_END) {
      if(zs.avail_in == 0u && in_remaining == 0u) {
        break;
      }
      if(inflateReset2(&zs, 16 + MAX_WBITS) != Z_OK) {
        inflateEnd(&zs);
        free(buf);
        return -1;
      }
    } else if(ret != Z_OK && ret != Z_BUF_ERROR) {
      inflateEnd(&zs);
      free(buf);
      return -1;
    }
  }

  inflateEnd(&zs);
  *out_buf = buf;
  *out_len = out_pos;
  return 0;
}
#endif

static int decompress_gzip_buffer(const unsigned char *in_buf, size_t in_len,
                                  unsigned char **out_buf, size_t *out_len) {
#ifdef HAVE_LIBDEFLATE
  return decompress_gzip_libdeflate(in_buf, in_len, out_buf, out_len);
#elif defined(HAVE_ZLIB)
  return decompress_gzip_zlib(in_buf, in_len, out_buf, out_len);
#else
  (void)in_buf;
  (void)in_len;
  (void)out_buf;
  (void)out_len;
  fprintf(stderr, "\nError: gzip input detected, but this binary was built without libdeflate or zlib.\n\n");
  return -1;
#endif
}

void terv_input_wrap_file(terv_input *in, FILE *fp) {
  memset(in, 0, sizeof(*in));
  in->fp = fp;
  in->owns_fp = 0;
  in->is_mem = 0;
  in->is_gzip = 0;
}

int terv_input_open(terv_input *in, const char *path, int need_rewind, int quiet) {
  unsigned char magic[2] = {0, 0};
  size_t nread;
  int is_gz = 0;

  memset(in, 0, sizeof(*in));

  if(path != NULL) {
    FILE *fp = fopen(path, "rb");
    if(fp == NULL) {
      fprintf(stderr, "\nError: can't open input file %s.\n\n", path);
      return -1;
    }
    nread = fread(magic, 1u, 2u, fp);
    if(nread == 2u && magic[0] == 0x1fu && magic[1] == 0x8bu) {
      is_gz = 1;
    }
    if(fseek(fp, 0, SEEK_SET) != 0) {
      fclose(fp);
      fprintf(stderr, "\nError: could not seek input file %s.\n\n", path);
      return -1;
    }

    if(is_gz) {
      unsigned char *comp = NULL;
      size_t comp_len = 0u;
      unsigned char *decomp = NULL;
      size_t decomp_len = 0u;

      if(read_entire_file(fp, &comp, &comp_len) != 0) {
        fclose(fp);
        fprintf(stderr, "\nError: failed reading gzip input file %s.\n\n", path);
        return -1;
      }
      fclose(fp);

      if(decompress_gzip_buffer(comp, comp_len, &decomp, &decomp_len) != 0) {
        free(comp);
        fprintf(stderr, "\nError: failed decompressing gzip input file %s.\n\n", path);
        return -1;
      }
      free(comp);

      in->mem_buf = decomp;
      in->mem_len = decomp_len;
      in->mem_pos = 0u;
      in->is_mem = 1;
      in->is_gzip = 1;
      return 0;
    }

    in->io_buf = (char *)malloc(TERV_IO_BUFSIZE);
    if(in->io_buf != NULL) {
      setvbuf(fp, in->io_buf, _IOFBF, TERV_IO_BUFSIZE);
    }
    in->fp = fp;
    in->owns_fp = 1;
    in->is_mem = 0;
    in->is_gzip = 0;
    return 0;
  }

  /* Reading from stdin */
  {
    struct stat fbuf;
    int fnum = fileno(stdin);
    int is_fifo = 0;
    if(fstat(fnum, &fbuf) == -1) {
      fprintf(stderr, "\nError: can't fstat standard input.\n\n");
      return -1;
    }
    is_fifo = S_ISFIFO(fbuf.st_mode) ? 1 : 0;

    if(S_ISREG(fbuf.st_mode)) {
      nread = fread(magic, 1u, 2u, stdin);
      if(nread == 2u && magic[0] == 0x1fu && magic[1] == 0x8bu) {
        is_gz = 1;
      }
      if(fseek(stdin, 0, SEEK_SET) != 0) {
        fprintf(stderr, "\nError: could not rewind standard input.\n\n");
        return -1;
      }
      if(!is_gz) {
        in->fp = stdin;
        in->owns_fp = 0;
        in->is_mem = 0;
        in->is_gzip = 0;
        return 0;
      }
    }

    /* Either gzipped regular stdin, or piped stdin needing buffering/magic check */
    if(is_gz || is_fifo || need_rewind) {
      unsigned char *raw = NULL;
      size_t raw_len = 0u;
      if(is_fifo && need_rewind && quiet == 0) {
        fprintf(stderr, "Piped input detected, buffering stdin in memory...");
      }
      if(read_entire_stream(stdin, &raw, &raw_len) != 0) {
        fprintf(stderr, "\nError: failed reading standard input.\n\n");
        return -1;
      }
      if(is_fifo && need_rewind && quiet == 0) {
        fprintf(stderr, "done!\n");
        fprintf(stderr, "-------------------------------------\n");
      }
      if(raw_len >= 2u && raw[0] == 0x1fu && raw[1] == 0x8bu) {
        unsigned char *decomp = NULL;
        size_t decomp_len = 0u;
        if(decompress_gzip_buffer(raw, raw_len, &decomp, &decomp_len) != 0) {
          free(raw);
          fprintf(stderr, "\nError: failed decompressing gzip stdin.\n\n");
          return -1;
        }
        free(raw);
        in->mem_buf = decomp;
        in->mem_len = decomp_len;
        in->mem_pos = 0u;
        in->is_mem = 1;
        in->is_gzip = 1;
      } else {
        in->mem_buf = raw;
        in->mem_len = raw_len;
        in->mem_pos = 0u;
        in->is_mem = 1;
        in->is_gzip = 0;
      }
      return 0;
    }

    in->fp = stdin;
    in->owns_fp = 0;
    in->is_mem = 0;
    in->is_gzip = 0;
    return 0;
  }
}

char *terv_input_gets(char *dst, int size, terv_input *in) {
  if(size <= 0) return NULL;
  if(!in->is_mem) {
    return fgets(dst, size, in->fp);
  }
  if(in->mem_pos >= in->mem_len) {
    return NULL;
  }
  {
    size_t avail = in->mem_len - in->mem_pos;
    size_t max_copy = (size_t)(size - 1);
    size_t lim = avail < max_copy ? avail : max_copy;
    const unsigned char *start = in->mem_buf + in->mem_pos;
    const unsigned char *nl = (const unsigned char *)memchr(start, '\n', lim);
    size_t n = (nl != NULL) ? (size_t)(nl - start) + 1u : lim;
    memcpy(dst, start, n);
    dst[n] = '\0';
    in->mem_pos += n;
    return dst;
  }
}

int terv_input_rewind(terv_input *in) {
  if(in->is_mem) {
    in->mem_pos = 0u;
    return 0;
  }
  if(in->fp == NULL) return -1;
  return fseek(in->fp, 0, SEEK_SET) == 0 ? 0 : -1;
}

void terv_input_close(terv_input *in) {
  if(in->owns_fp && in->fp != NULL) {
    fclose(in->fp);
  }
  free(in->io_buf);
  free(in->mem_buf);
  memset(in, 0, sizeof(*in));
}

int terv_parse_memory_budget(const char *arg, uint64_t *out_bytes) {
  const char *p = arg;
  char *endp = NULL;
  double val;
  uint64_t mult = 1ULL;

  if(arg == NULL || arg[0] == '\0') return -1;
  while(isspace((unsigned char)*p)) p++;
  if(*p == '-' || *p == '+') return -1;

  errno = 0;
  val = strtod(p, &endp);
  if(errno != 0 || endp == p || val <= 0.0) return -1;

  while(isspace((unsigned char)*endp)) endp++;
  if(*endp != '\0') {
    char c = (char)toupper((unsigned char)*endp);
    const char *rest = endp + 1;
    if(c == 'B' && *rest == '\0') {
      mult = 1ULL;
    } else if(c == 'K') {
      mult = 1024ULL;
      if(*rest != '\0' && strcmp(rest, "B") != 0 && strcmp(rest, "b") != 0 &&
         strcmp(rest, "iB") != 0 && strcmp(rest, "ib") != 0)
        return -1;
    } else if(c == 'M') {
      mult = 1024ULL * 1024ULL;
      if(*rest != '\0' && strcmp(rest, "B") != 0 && strcmp(rest, "b") != 0 &&
         strcmp(rest, "iB") != 0 && strcmp(rest, "ib") != 0)
        return -1;
    } else if(c == 'G') {
      mult = 1024ULL * 1024ULL * 1024ULL;
      if(*rest != '\0' && strcmp(rest, "B") != 0 && strcmp(rest, "b") != 0 &&
         strcmp(rest, "iB") != 0 && strcmp(rest, "ib") != 0)
        return -1;
    } else if(c == 'T') {
      mult = 1024ULL * 1024ULL * 1024ULL * 1024ULL;
      if(*rest != '\0' && strcmp(rest, "B") != 0 && strcmp(rest, "b") != 0 &&
         strcmp(rest, "iB") != 0 && strcmp(rest, "ib") != 0)
        return -1;
    } else {
      return -1;
    }
  }

  if(val * (double)mult > (double)UINT64_MAX) return -1;
  *out_bytes = (uint64_t)(val * (double)mult);
  if(*out_bytes == 0ULL) return -1;
  return 0;
}
