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

#define VERSION "2.1.0"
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
      "  -m       Output MOLTEN instead of TSV\n"
      "  -p       Output PHYLIP distance matrix\n"
      "  -L       Output lower-triangle only (unique pairs)\n"
      "  -t       Add header to MOLTEN output\n"
      "  -c       Use comma instead of tab in output\n"
      "  -b       Blank top left corner cell\n"
      "  -x INT   Stop counting distance beyond this [9999999]\n"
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
  int moltenheader = 0, molten = 0, phylip = 0, lower = 0;
  size_t maxdiff = 9999999;

  while ((opt = getopt(argc, argv, "hj:qcakmtbx:vLp")) != -1) {
    switch (opt) {
      case 'h': show_help(EXIT_SUCCESS); break;
      case 'j': cpus = parse_positive_int(optarg, "-j"); break;
      case 'q': quiet = 1; break;
      case 'c': csv = 1; break;
      case 'a': allchars = 1; break;
      case 'k': keepcase = 1; break;
      case 'm': molten = 1; break;
      case 'p': phylip = 1; break;
      case 't': moltenheader = 1; break;
      case 'b': corner = 0; break;
      case 'L': lower = 1; break;
      case 'x': maxdiff = parse_nonneg_size(optarg, "-x"); break;
      case 'v': printf("%s %s\n", EXENAME, VERSION); exit(EXIT_SUCCESS);
      default: show_help(EXIT_FAILURE);
    }
  }

  if (molten && phylip) {
    fprintf(stderr, "ERROR: -m (molten) and -p (PHYLIP) cannot be used together\n");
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

  // open filename via libz
  gzFile fp = gzopen(fasta, "r");
  if (!fp) {
    fprintf(stderr, "ERROR: Could not open filename '%s'\n", fasta);
    exit(EXIT_FAILURE);
  }

  // load all the sequences
  char** seq = xcalloc(MAX_SEQ, sizeof(char*));
  char** name = xcalloc(MAX_SEQ, sizeof(char*));
  ssize_t l, N = 0, L = -1;
  kseq_t* kseq = kseq_init(fp);

  while ((l = kseq_read(kseq)) >= 0) {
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

  if (!quiet)
    fprintf(stderr, "Read %zd sequences of length %zd\n", N, L);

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

  // Compute rows in parallel and print in deterministic row order
#pragma omp parallel
  {
    size_t* row = xmalloc((size_t)N * sizeof(size_t));
#pragma omp for ordered schedule(dynamic)
    for (ssize_t j = 0; j < N; j++) {
      ssize_t start = (molten && lower) ? j : 0;
      ssize_t end = phylip ? (lower ? j : N) : ((!molten && lower) ? j + 1 : N);
      for (ssize_t i = start; i < end; i++) {
        row[i] = (i == j) ? 0 : distance(seq[j], seq[i], (size_t)L, maxdiff, allchars);
      }
#pragma omp ordered
      {
        if (molten) {
          for (ssize_t i = start; i < end; i++) {
            printf("%s%c%s%c%zu\n", name[j], sep, name[i], sep, row[i]);
          }
        } else if (phylip) {
          if (end > 0) {
            printf("%-10s", name[j]);
            for (ssize_t i = 0; i < end; i++) {
              printf(" %zu", row[i]);
            }
          } else {
            printf("%s", name[j]);
          }
          printf("\n");
        } else {
          printf("%s", name[j]);
          for (ssize_t i = 0; i < end; i++) {
            printf("%c%zu", sep, row[i]);
          }
          printf("\n");
        }
      }
    }
    free(row);
  }

  // free memory
  for (ssize_t k = 0; k < N; k++) {
    free(seq[k]);
    free(name[k]);
  }
  free(seq);
  free(name);

  return 0;
}

//------------------------------------------------------------------------
