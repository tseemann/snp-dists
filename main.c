#include "kseq.h"
#include <ctype.h>
#include <errno.h>
#include <getopt.h>
#include <limits.h>
#include <omp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <zlib.h>

#define VERSION "2.3.1"
#define EXENAME "snp-dists"
#define GITHUB_URL "https://github.com/tseemann/snp-dists"

const int MAX_SEQ = 1000000;
const char IGNORE_CHAR = '.';

int cpus = 1;

KSEQ_INIT(gzFile, gzread)

//------------------------------------------------------------------------
static void* xmalloc(size_t size)
{
  void* p = malloc(size);
  if (!p) {
    fprintf(stderr, "ERROR: Out of memory allocating %zu bytes\n", size);
    exit(EXIT_FAILURE);
  }
  return p;
}

static void* xcalloc(size_t nmemb, size_t size)
{
  void* p = calloc(nmemb, size);
  if (!p) {
    fprintf(stderr, "ERROR: Out of memory allocating %zu bytes\n", nmemb * size);
    exit(EXIT_FAILURE);
  }
  return p;
}

static void* xrealloc(void* ptr, size_t size)
{
  void* p = realloc(ptr, size);
  if (!p) {
    fprintf(stderr, "ERROR: Out of memory allocating %zu bytes\n", size);
    exit(EXIT_FAILURE);
  }
  return p;
}

static char* xstrndup(const char* s, size_t len)
{
  char* p = xmalloc(len + 1);
  memcpy(p, s, len);
  p[len] = '\0';
  return p;
}

//------------------------------------------------------------------------
typedef struct {
  char** items;
  size_t n;
  size_t cap;
} idlist_t;

static int cmp_str_ptr(const void* a, const void* b)
{
  return strcmp(*(const char* const*)a, *(const char* const*)b);
}

static void idlist_add(idlist_t* list, const char* s, size_t len)
{
  if (len == 0) return;
  if (list->n == list->cap) {
    list->cap = list->cap ? list->cap * 2 : 16;
    list->items = xrealloc(list->items, list->cap * sizeof(char*));
  }
  list->items[list->n++] = xstrndup(s, len);
}

static void idlist_add_spec(idlist_t* list, const char* spec, const char* optname)
{
  if (!spec || *spec == '\0') {
    fprintf(stderr, "ERROR: %s requires an ID, comma-separated IDs, or @file\n", optname);
    exit(EXIT_FAILURE);
  }
  if (spec[0] == '@') {
    const char* path = spec + 1;
    FILE* f = fopen(path, "r");
    if (!f) {
      fprintf(stderr, "ERROR: Could not open ID file '%s' for %s\n", path, optname);
      exit(EXIT_FAILURE);
    }
    char buf[4096];
    while (fgets(buf, sizeof(buf), f)) {
      char* p = buf;
      while (*p && isspace((unsigned char)*p)) p++;
      if (*p == '\0') continue;
      char* end = p;
      while (*end && !isspace((unsigned char)*end)) end++;
      idlist_add(list, p, (size_t)(end - p));
    }
    if (ferror(f)) {
      fprintf(stderr, "ERROR: Failed reading ID file '%s'\n", path);
      fclose(f);
      exit(EXIT_FAILURE);
    }
    fclose(f);
    return;
  }

  const char* p = spec;
  while (*p) {
    const char* comma = strchr(p, ',');
    size_t len = comma ? (size_t)(comma - p) : strlen(p);
    idlist_add(list, p, len);
    if (!comma) break;
    p = comma + 1;
  }
}

static void idlist_sort_unique(idlist_t* list)
{
  if (list->n <= 1) return;
  qsort(list->items, list->n, sizeof(char*), cmp_str_ptr);
  size_t w = 1;
  for (size_t r = 1; r < list->n; r++) {
    if (strcmp(list->items[r], list->items[w - 1]) != 0) {
      list->items[w++] = list->items[r];
    } else {
      free(list->items[r]);
    }
  }
  list->n = w;
}

static ssize_t idlist_find(const idlist_t* list, const char* id)
{
  if (list->n == 0) return -1;
  char** match = bsearch(&id, list->items, list->n, sizeof(char*), cmp_str_ptr);
  return match ? (ssize_t)(match - list->items) : -1;
}

static void idlist_free(idlist_t* list)
{
  for (size_t i = 0; i < list->n; i++) {
    free(list->items[i]);
  }
  free(list->items);
  list->items = NULL;
  list->n = 0;
  list->cap = 0;
}

//------------------------------------------------------------------------
static int parse_positive_int(const char* s, const char* optname)
{
  if (!s || *s == '\0') {
    fprintf(stderr, "ERROR: %s requires a positive integer\n", optname);
    exit(EXIT_FAILURE);
  }
  errno = 0;
  char* end = NULL;
  long val = strtol(s, &end, 10);
  if (errno != 0 || *end != '\0' || val < 1 || val > INT_MAX) {
    fprintf(stderr, "ERROR: %s must be a positive integer (got '%s')\n", optname, s);
    exit(EXIT_FAILURE);
  }
  return (int)val;
}

static size_t parse_nonneg_size(const char* s, const char* optname)
{
  if (!s || *s == '\0' || *s == '-') {
    fprintf(stderr, "ERROR: %s must be a non-negative integer (got '%s')\n",
            optname, s ? s : "");
    exit(EXIT_FAILURE);
  }
  errno = 0;
  char* end = NULL;
  unsigned long long val = strtoull(s, &end, 10);
  if (errno != 0 || *end != '\0' || val > SIZE_MAX) {
    fprintf(stderr, "ERROR: %s must be a non-negative integer (got '%s')\n", optname, s);
    exit(EXIT_FAILURE);
  }
  return (size_t)val;
}

//------------------------------------------------------------------------
size_t distance(const char* restrict a, const char* restrict b, size_t L,
                size_t maxdiff, int allchars)
{
  if (maxdiff == 0) return 0;

  size_t diff = 0;
  if (allchars) {
    for (size_t i = 0; i < L; i++) {
      if (a[i] != b[i]) {
        diff++;
        if (diff >= maxdiff) return maxdiff;
      }
    }
  } else {
    for (size_t i = 0; i < L; i++) {
      if (a[i] != b[i] && a[i] != IGNORE_CHAR && b[i] != IGNORE_CHAR) {
        diff++;
        if (diff >= maxdiff) return maxdiff;
      }
    }
  }
  return diff;
}

//------------------------------------------------------------------------
static void print_row(const char* row_name, char** name, const size_t* row,
                      ssize_t start, ssize_t end, char sep, int molten, int phylip)
{
  if (molten) {
    for (ssize_t i = start; i < end; i++) {
      printf("%s%c%s%c%zu\n", row_name, sep, name[i], sep, row[i]);
    }
  } else if (phylip) {
    if (end > 0) {
      printf("%-10s", row_name);
      for (ssize_t i = 0; i < end; i++) {
        printf(" %zu", row[i]);
      }
    } else {
      printf("%s", row_name);
    }
    printf("\n");
  } else {
    printf("%s", row_name);
    for (ssize_t i = 0; i < end; i++) {
      printf("%c%zu", sep, row[i]);
    }
    printf("\n");
  }
}

static void print_row_u32(const char* row_name, char** name, const uint32_t* row,
                          ssize_t start, ssize_t end, char sep, int molten, int phylip)
{
  if (molten) {
    for (ssize_t i = start; i < end; i++) {
      printf("%s%c%s%c%u\n", row_name, sep, name[i], sep, row[i]);
    }
  } else if (phylip) {
    if (end > 0) {
      printf("%-10s", row_name);
      for (ssize_t i = 0; i < end; i++) {
        printf(" %u", row[i]);
      }
    } else {
      printf("%s", row_name);
    }
    printf("\n");
  } else {
    printf("%s", row_name);
    for (ssize_t i = 0; i < end; i++) {
      printf("%c%u", sep, row[i]);
    }
    printf("\n");
  }
}

//------------------------------------------------------------------------
void show_help(int retcode)
{
  FILE* out = (retcode == EXIT_SUCCESS ? stdout : stderr);

  static const char str[] = {
      "SYNOPSIS\n  Pairwise SNP distance matrix from a FASTA alignment\n"
      "USAGE\n  %s [opts] aligned.fasta[.gz] > matrix.tsv\n"
      "OPTIONS\n"
      "  -h       Show this help\n"
      "  -v       Print version and exit\n"
      "  -j INT   Threads to use [%d]\n"
      "  -q       Quiet mode; no progress messages\n"
      "  -a       Count all differences not just [AGTC]\n"
      "  -k       Keep case, don't uppercase all letters\n"
      "  -g       Complete deletion: ignore any column with a gap/ignored base\n"
      "  -m       Output MOLTEN instead of TSV\n"
      "  -p       Output PHYLIP distance matrix\n"
      "  -L       Output lower-triangle only (unique pairs)\n"
      "  -t       Add header to MOLTEN output\n"
      "  -c       Use comma instead of tab in output\n"
      "  -b       Blank top left corner cell\n"
      "  -x INT   Stop counting distance beyond this [9999999]\n"
      "  -r STR   Only compare these reference ID(s) vs all (ID,ID2 or @file)\n"
      "  -e STR   Exclude these sequence ID(s) (ID,ID2 or @file)\n"
      "URL\n  %s\n"
  };
  fprintf(out, str, EXENAME, cpus, GITHUB_URL);
  exit(retcode);
}

//------------------------------------------------------------------------
int main(int argc, char* argv[])
{
  // parse command line parameters
  int opt, quiet = 0, csv = 0, corner = 1, allchars = 0, keepcase = 0;
  int moltenheader = 0, molten = 0, phylip = 0, lower = 0, complete_del = 0;
  size_t maxdiff = 9999999;
  idlist_t ref_ids = {0};
  idlist_t exclude_ids = {0};

  while ((opt = getopt(argc, argv, "hj:qcakgmtbx:vLpe:r:")) != -1) {
    switch (opt) {
      case 'h': show_help(EXIT_SUCCESS); break;
      case 'j': cpus = parse_positive_int(optarg, "-j"); break;
      case 'q': quiet = 1; break;
      case 'c': csv = 1; break;
      case 'a': allchars = 1; break;
      case 'k': keepcase = 1; break;
      case 'g': complete_del = 1; break;
      case 'm': molten = 1; break;
      case 'p': phylip = 1; break;
      case 't': moltenheader = 1; break;
      case 'b': corner = 0; break;
      case 'L': lower = 1; break;
      case 'x': maxdiff = parse_nonneg_size(optarg, "-x"); break;
      case 'e': idlist_add_spec(&exclude_ids, optarg, "-e"); break;
      case 'r': idlist_add_spec(&ref_ids, optarg, "-r"); break;
      case 'v': printf("%s %s\n", EXENAME, VERSION); exit(EXIT_SUCCESS);
      default: show_help(EXIT_FAILURE);
    }
  }

  idlist_sort_unique(&exclude_ids);
  idlist_sort_unique(&ref_ids);

  if (molten && phylip) {
    fprintf(stderr, "ERROR: -m (molten) and -p (PHYLIP) cannot be used together\n");
    exit(EXIT_FAILURE);
  }
  if (phylip && ref_ids.n > 0) {
    fprintf(stderr, "ERROR: -r and -p (PHYLIP) cannot be used together\n");
    exit(EXIT_FAILURE);
  }
  if (lower && ref_ids.n > 0) {
    fprintf(stderr, "ERROR: -r and -L cannot be used together\n");
    exit(EXIT_FAILURE);
  }

  // require a filename argument
  if (optind >= argc) {
    show_help(EXIT_FAILURE);
    return 0;
  }
  const char* fasta = argv[optind];

  // say hello
  if (!quiet)
    fprintf(stderr, "This is %s %s\n", EXENAME, VERSION);

  // override $OMP_NUM_THREADS
  if (!quiet)
    fprintf(stderr, "Will use %d threads.\n", cpus);
  omp_set_num_threads(cpus);

  // open filename (or '-' for stdin) via libz
  gzFile fp = (strcmp(fasta, "-") == 0) ? gzdopen(STDIN_FILENO, "r") : gzopen(fasta, "r");
  if (!fp) {
    fprintf(stderr, "ERROR: Could not open filename '%s'\n", fasta);
    exit(EXIT_FAILURE);
  }

  // load all the sequences
  char** seq = xcalloc(MAX_SEQ, sizeof(char*));
  char** name = xcalloc(MAX_SEQ, sizeof(char*));
  ssize_t l, N = 0, L = -1, excluded = 0;
  kseq_t* kseq = kseq_init(fp);

  while ((l = kseq_read(kseq)) >= 0) {
    if (idlist_find(&exclude_ids, kseq->name.s) >= 0) {
      excluded++;
      continue;
    }
    // first sequence
    if (L < 0) {
      L = l;
    }
    // not first sequence - so ensure length matches first one
    if (l != L) {
      fprintf(stderr,
              "ERROR: sequence #%zd '%s' has length %zd but expected %zd\n",
              N + 1, kseq->name.s, l, L);
      exit(EXIT_FAILURE);
    }
    // have we exceeded the number of sequences we can handle?
    if (N >= MAX_SEQ) {
      fprintf(stderr,
              "ERROR: %s can only handle %d sequences at most. Please change MAX_SEQ "
              "and recompile.\n",
              EXENAME, MAX_SEQ);
      exit(EXIT_FAILURE);
    }
    // save the sequence and name
    seq[N] = xcalloc(kseq->seq.l + 1, sizeof(char));
    strcpy(seq[N], kseq->seq.s);
    name[N] = xcalloc(kseq->name.l + 1, sizeof(char));
    strcpy(name[N], kseq->name.s);

    // uppercase all sequences
    if (!keepcase) {
      for (char* s = seq[N]; *s; s++) {
        *s = (char)toupper((unsigned char)*s);
      }
    }

    // clean the sequence depending on -a option
    if (!allchars) {
      for (char* s = seq[N]; *s; s++) {
        if (*s != 'A' && *s != 'T' && *s != 'C' && *s != 'G') {
          *s = IGNORE_CHAR;
        }
      }
    }

    // keep track of how many we have
    N++;
  }
  kseq_destroy(kseq);
  gzclose(fp);

  if (l < -1) {
    fprintf(stderr, "ERROR: Failed to read sequences from '%s' (error code %zd)\n",
            fasta, l);
    exit(EXIT_FAILURE);
  }

  if (N < 1) {
    fprintf(stderr, "ERROR: file contained no sequences\n");
    exit(EXIT_FAILURE);
  }

  if (!quiet) {
    if (excluded > 0)
      fprintf(stderr, "Excluded %zd sequences.\n", excluded);
    fprintf(stderr, "Read %zd sequences of length %zd\n", N, L);
  }

  // complete deletion (-g): remove any column containing a gap/ignored base
  if (complete_del && L > 0) {
    unsigned char* drop = xcalloc((size_t)L, 1);
    const char mask_char = allchars ? '-' : IGNORE_CHAR;
    for (ssize_t j = 0; j < N; j++) {
      const char* s = seq[j];
      for (ssize_t i = 0; i < L; i++) {
        if (s[i] == mask_char) drop[i] = 1;
      }
    }
    ssize_t newL = 0;
    for (ssize_t i = 0; i < L; i++) {
      if (!drop[i]) newL++;
    }
    if (newL < L) {
      for (ssize_t j = 0; j < N; j++) {
        char* s = seq[j];
        ssize_t w = 0;
        for (ssize_t i = 0; i < L; i++) {
          if (!drop[i]) s[w++] = s[i];
        }
        s[w] = '\0';
      }
      if (!quiet)
        fprintf(stderr, "Complete deletion (-g): kept %zd of %zd sites.\n", newL, L);
      L = newL;
    }
    free(drop);
  }

  // determine which rows to compute (all sequences, or -r subset)
  ssize_t* row_idx = xmalloc((size_t)N * sizeof(ssize_t));
  ssize_t n_rows = 0;
  if (ref_ids.n > 0) {
    unsigned char* found = xcalloc(ref_ids.n, sizeof(unsigned char));
    for (ssize_t j = 0; j < N; j++) {
      ssize_t pos = idlist_find(&ref_ids, name[j]);
      if (pos >= 0) {
        found[pos] = 1;
        row_idx[n_rows++] = j;
      }
    }
    for (size_t k = 0; k < ref_ids.n; k++) {
      if (!found[k]) {
        fprintf(stderr, "ERROR: reference sequence '%s' not found in alignment\n",
                ref_ids.items[k]);
        exit(EXIT_FAILURE);
      }
    }
    free(found);
  } else {
    for (ssize_t j = 0; j < N; j++) {
      row_idx[n_rows++] = j;
    }
  }

  // output TSV, CSV, MOLTEN, or PHYLIP
  char sep = phylip ? ' ' : (csv ? ',' : '\t');

  if (phylip) {
    printf("    %zd\n", N);
  } else if (molten) {
    if (moltenheader) {
      printf("sequence_1%csequence_2%cdistance\n", sep, sep);
    }
  } else {
    // header seq
    if (corner)
      printf("%s %s", EXENAME, VERSION);
    for (ssize_t j = 0; j < N; j++) {
      printf("%c%s", sep, name[j]);
    }
    printf("\n");
  }

  // Exploit matrix symmetry (2x fewer comparisons, no ordered-print stalls)
  // when computing full symmetric N*N and matrix fits within 512 MB.
  const size_t max_sym_bytes = 512ULL << 20;
  int use_sym_mat = (ref_ids.n == 0 && !lower && (size_t)L <= UINT32_MAX &&
                     (size_t)N <= 11585 &&
                     (size_t)N * (size_t)N * sizeof(uint32_t) <= max_sym_bytes);

  if (use_sym_mat) {
    uint32_t* mat = xmalloc((size_t)N * (size_t)N * sizeof(uint32_t));
#pragma omp parallel for schedule(guided)
    for (ssize_t j = 0; j < N; j++) {
      mat[(size_t)j * (size_t)N + (size_t)j] = 0;
      for (ssize_t i = 0; i < j; i++) {
        size_t d = distance(seq[j], seq[i], (size_t)L, maxdiff, allchars);
        mat[(size_t)j * (size_t)N + (size_t)i] = (uint32_t)d;
        mat[(size_t)i * (size_t)N + (size_t)j] = (uint32_t)d;
      }
    }
    for (ssize_t j = 0; j < N; j++) {
      print_row_u32(name[j], name, mat + (size_t)j * (size_t)N, 0, N, sep, molten, phylip);
    }
    free(mat);
  } else if (n_rows < cpus) {
    // Few rows (e.g. -r single reference): parallelize across columns
    size_t* row = xmalloc((size_t)N * sizeof(size_t));
    for (ssize_t r = 0; r < n_rows; r++) {
      ssize_t j = row_idx[r];
      ssize_t start = (molten && lower) ? j : 0;
      ssize_t end = phylip ? (lower ? j : N) : ((!molten && lower) ? j + 1 : N);
#pragma omp parallel for schedule(static)
      for (ssize_t i = start; i < end; i++) {
        row[i] = (i == j) ? 0 : distance(seq[j], seq[i], (size_t)L, maxdiff, allchars);
      }
      print_row(name[j], name, row, start, end, sep, molten, phylip);
    }
    free(row);
  } else {
    // Many rows: parallelize across rows with ordered output
#pragma omp parallel
    {
      size_t* row = xmalloc((size_t)N * sizeof(size_t));
#pragma omp for ordered schedule(dynamic)
      for (ssize_t r = 0; r < n_rows; r++) {
        ssize_t j = row_idx[r];
        ssize_t start = (molten && lower) ? j : 0;
        ssize_t end = phylip ? (lower ? j : N) : ((!molten && lower) ? j + 1 : N);
        for (ssize_t i = start; i < end; i++) {
          row[i] = (i == j) ? 0 : distance(seq[j], seq[i], (size_t)L, maxdiff, allchars);
        }
#pragma omp ordered
        {
          print_row(name[j], name, row, start, end, sep, molten, phylip);
        }
      }
      free(row);
    }
  }

  // free memory
  free(row_idx);
  idlist_free(&ref_ids);
  idlist_free(&exclude_ids);
  for (ssize_t k = 0; k < N; k++) {
    free(seq[k]);
    free(name[k]);
  }
  free(seq);
  free(name);

  return 0;
}

//------------------------------------------------------------------------
