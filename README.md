[![CI](https://github.com/tseemann/snp-dists/workflows/CI/badge.svg)](https://github.com/tseemann/snp-dists/actions)
[![GitHub release (latest by date)](https://img.shields.io/github/v/release/tseemann/snp-dists)](https://github.com/tseemann/snp-dists/releases)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/snp-dists)](https://bioconda.github.io/recipes/snp-dists/README.html)
[![License: GPLv3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
[![Language: C99](https://img.shields.io/badge/Language-C99-orangered.svg)](https://en.wikipedia.org/wiki/C99)
<!-- ![Zenodo](https://zenodo.org/badge/DOI/10.5281/zenodo.1411986.svg) -->

# snp-dists

Convert a FASTA alignment
into SNP distance matrix file
or MOLTEN distance file.
Can handle huge matrices due to
full multi-threading and
short-circuiting for very distant samples.

## Quick Start

<img src="snp-dists-logo.jpg" width="192" align="right" />

```
% cat test/good.aln

>seq1
AGTCAGTC
>seq2
AGGCAGTC
>seq3
AGTGAGTA
>seq4
TGTTAGAC

% snp-dists test/good.aln > distances.tab

Read 4 sequences of length 8

% cat distances.tab

snp-dists 2.3.1 seq1    seq2    seq3    seq4
seq1            0       1       2       3
seq2            1       0       3       4
seq3            2       3       0       4
seq4            3       4       4       0
```

## Installation

`snp-dists` is written in C to the C99 standard and depends on `zlib` and OpenMP.

### Bioconda
```
conda install -c bioconda snp-dists
```

### Containers

Docker images are available on
[dockerhub](https://hub.docker.com/r/staphb/snp-dists) and [quay.io](https://quay.io/repository/staphb/snp-dists).
These are maintained by the StaPH-B workgroup. [Dockerfiles can be found here.](https://github.com/StaPH-B/docker-builds)

```
# Docker
docker pull staphb/snp-dists:latest
docker run staphb/snp-dists:latest snp-dists -h

# Singularity
singularity build snp-dists.sif docker://staphb/snp-dists:latest
singularity exec snp-dists.sif snp-dists -h
```


### Source

```
git clone https://github.com/tseemann/snp-dists.git
cd snp-dists
make

# run tests
make check
bats test/test.sh # if you have BATS installed

# install into $HOME/.local/bin
make install
```

## Options

### `snp-dists -h` (help)

```
SYNOPSIS
  Pairwise SNP distance matrix from a FASTA alignment
USAGE
  snp-dists [opts] aligned.fasta[.gz] > matrix.tsv
OPTIONS
  -h       Show this help
  -v       Print version and exit
  -j INT   Threads to use [1]
  -q       Quiet mode; no progress messages
  -a       Count all differences not just [AGTC]
  -k       Keep case, don't uppercase all letters
  -g       Complete deletion: ignore any column with a gap/ignored base
  -m       Output MOLTEN instead of TSV
  -p       Output PHYLIP distance matrix
  -L       Output lower-triangle only (unique pairs)
  -t       Add header to MOLTEN output
  -c       Use comma instead of tab in output
  -b       Blank top left corner cell
  -x INT   Stop counting distance beyond this [9999999]
  -r STR   Only compare these reference ID(s) vs all (ID,ID2 or @file)
  -e STR   Exclude these sequence ID(s) (ID,ID2 or @file)
URL
  https://github.com/tseemann/snp-dists
```

### `snp-dists -v` (version)

Prints the name and version separated by a space in standard Unix fashion.

```
snp-dists 2.3.1
```

### `snp-dists -j INT` (multi-threading)

Use `INT` OpenMP threads to compute the distance matrix in parallel (default `1`).

```
snp-dists -j 4 test/good.aln > distances.tab
```

### `snp-dists -q` (quiet mode)

Don't print informational messages, only errors.

### `snp-dists -c` (CSV instead of TSV)

```
snp-dists 2.3.1,seq1,seq2,seq3,seq4
seq1,0,1,2,3
seq2,1,0,3,4
seq3,2,3,0,4
seq4,3,4,4,0
```

### `snp-dists -b` (omit the toolname/version)

```
        seq1    seq2    seq3    seq4
seq1    0       1       2       3
seq2    1       0       3       4
seq3    2       3       0       4
seq4    3       4       4       0
```

### `snp-dists -L` (lower-triangle only)
```
	seq1	seq2	seq3	seq4
seq1	0
seq2	1	0
seq3	2	3	0
seq4	3	4	4	0
```
Can also be combined with `-m` (`snp-dists -m -L`) to output unique pairs only in molten format.

## Advanced options

By default, all letters are (1) uppercased and (2) ignored if not A,G,T or C.

### `snp-dists -a` (don't just count AGTC)

Normally one would not want to count ambiguous letters and gaps as a "difference"
but if you desire, you can enable this option.

```
>seq1
NGTCAGTC
>seq2
AG-CAGTC
>seq3
AGTGNGTA
```

### `snp-dists -k` (don't uppercase any letters)

You may wish to preserve case, as you may wish lower-case characters
to be masked in the comparison.
```
>seq1
AgTCAgTC
>seq2
AggCAgTC
>seq3
AgTgAgTA
```

### `snp-dists -m` ("molten" output format)
```
seq1    seq1    0
seq1    seq2    1
seq1    seq3    2
seq1    seq4    3
seq2    seq1    1
seq2    seq2    0
seq2    seq3    3
seq2    seq4    4
seq3    seq1    2
seq3    seq2    3
seq3    seq3    0
seq3    seq4    4
seq4    seq1    3
seq4    seq2    4
seq4    seq3    4
seq4    seq4    0
```
### `snp-dists -m -t ` ("molten" output format with column headers; requires -m "molten" format enabled)
```
sequence_1  sequence_2  distance
seq1        seq1        0
seq1        seq2        1
seq1        seq3        2
<snip>
```

### `snp-dists -p` (PHYLIP distance matrix)

Outputs a relaxed PHYLIP distance matrix suitable for tree-building tools such as `quicktree` and `rapidnj`:
```
    4
seq1       0 1 2 3
seq2       1 0 3 4
seq3       2 3 0 4
seq4       3 4 4 0
```
Combine with `-L` (`snp-dists -p -L`) for lower-triangular PHYLIP format:
```
    4
seq1
seq2       1
seq3       2 3
seq4       3 4 4
```
For example:
```
snp-dists -p test/good.aln | quicktree -in m /dev/stdin
snp-dists -p test/good.aln > dists.phylip && rapidnj -i pd dists.phylip
```

### `snp-dists -x INT` (stop counting after `INT` SNPs)

Once a distance between two samples becomes
very large there is often not much point 
keeping on counting. The `-x` option allows you
to "short-circuit" the counting. This can reduce
computation time significantly on large
alignments if you only care about small distances.

### `snp-dists -r STR` (compare reference/query IDs vs all)

Only compute rows for the specified sequence ID(s) against all sequences in
the alignment (`O(K·N)` instead of `O(N²)`). Accepts a single ID,
comma-separated IDs, `@file` (one ID per line), or repeated `-r` flags.
Works with TSV, CSV, and molten (`-m`) output (cannot be combined with `-p` or `-L`).

```
snp-dists -m -r seq2 test/good.aln
snp-dists -r seq1,seq4 test/good.aln
snp-dists -r @queries.txt test/good.aln
```

### `snp-dists -e STR` (exclude sequence IDs)

Exclude the specified sequence ID(s) when loading the alignment. Accepts a
single ID, comma-separated IDs, `@file` (one ID per line), or repeated `-e`
flags. Works with all output formats and can be combined with `-r`.

```
snp-dists -e Reference test/good.aln
snp-dists -e @exclude.txt test/good.aln
snp-dists -m -r seq2 -e seq4 test/good.aln
```

### `snp-dists -g` (complete deletion of gapped/ignored columns)

By default, gaps and non-`[AGTC]` bases are ignored *pairwise*. With `-g`,
any alignment column containing an ignored base (or `-` when combined with `-a`)
in **any** sequence is removed before calculating distances.

```
snp-dists -g test/ambig.aln
```

## FAQ

* **Reading from stdin**: Pass `-` as the filename to read a FASTA (or gzipped FASTA) stream from standard input, e.g. `cat test/good.aln | snp-dists -`.
* **Which `snippy-core` file should I use?** Use `core.aln` for clean core SNP distances (it contains only the core variant sites, so it is much smaller and faster). Use `core.full.aln` if you want the full-length alignment including invariant sites and `N`/`-` masked regions (e.g. with `-a` or `-g`).

## Issues

Report bugs and give suggestions on the
[Issues page](https://github.com/tseemann/snp-dists/issues)

## Related software

* [Distle](https://github.com/KHajji/distle)
* [pairsnp](https://github.com/gtonkinhill/pairsnp)
* [Disty](https://github.com/c2-d2/disty)
* [Panito](https://github.com/sanger-pathogens/panito)
* [pairwise_snp_differences](https://github.com/MDU-PHL/pairwise_snp_differences/blob/master/pairwise_snp_differences.Rmd)
* [plot_distance_matrix.py](https://github.com/mbhall88/bioscripts/tree/master/python#plot-distance-matrix) (interactive heatmap visualisation of `snp-dists` output)

## Licence

[GPL Version 3](https://raw.githubusercontent.com/tseemann/snp-dists/master/LICENSE)

## Authors

* [Torsten Seemann](https://github.com/tseemann)
* [Fabian Klötzl](https://github.com/kloetzl)
* [Andrew J Page](https://github.com/andrewjpage)
