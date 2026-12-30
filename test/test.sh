#!/usr/bin/env bats

setup() {
  name="snp-dists"
  bats_require_minimum_version 1.5.0
  dir=$(dirname "$BATS_TEST_FILENAME")
  cd "$dir"
  cpus=$(nproc)
  bin="$dir/../$name"
  exe="$bin -q -b"
  compare="diff -bB"
}

@test "Binary exists" {
  [[ -x "$bin" ]]
}
@test "Version" {
  run -0 $bin -v
  [[ "${lines[0]}" =~ "$name" ]]
}
@test "Help" {
  run -0 $bin -h
  [[ "$output" =~ "USAGE" ]]
}
@test "No parameters" {
  run ! $bin
}
@test "Bad option" {
  run ! $bin -Y
  [[ "$output" =~ "invalid option" ]]
}
@test "Passing a folder" {
  run ! $bin $dir
  [[ "$output" =~ "ERROR" ]]
}
@test "Empty input (/dev/null)" {
  run ! $bin /dev/null
  [[ "$output" =~ "ERROR" ]]
}
@test "Empty file (empty.aln)" {
  run ! $bin empty.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Nonexistent file" {
  run ! $bin does_not_exist.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Unequal sequence lengths (bad.aln)" {
  run ! $bin bad.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Corrupt gzip input" {
  printf '\x1f\x8b\x08\x00corruptdata' > "$BATS_TEST_TMPDIR/corrupt.aln.gz"
  run ! $bin "$BATS_TEST_TMPDIR/corrupt.aln.gz"
  [[ "$output" =~ "ERROR" ]]
}
@test "Invalid -j 0" {
  run ! $bin -j 0 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Invalid -j -1" {
  run ! $bin -j -1 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Invalid -j non-numeric" {
  run ! $bin -j abc good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Invalid -x -1" {
  run ! $bin -x -1 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Invalid -x non-numeric" {
  run ! $bin -x abc good.aln
  [[ "$output" =~ "ERROR" ]]
}

@test "Singleton" {
  run -0 bats_pipe $exe singleton.aln \| $compare - singleton.res
}
@test "Good" {
  run -0 bats_pipe $exe good.aln \| $compare - good.res
}
@test "Good -L lower triangle" {
  run -0 bats_pipe $bin -qcbL good.aln \| $compare - good-qcbL.res
}
@test "Good CSV -c" {
  run -0 bats_pipe $exe -c good.aln \| $compare - good-c.res
}
@test "Good CSV -c MOLTEN -m" {
  run -0 bats_pipe $exe -c -m good.aln \| $compare - good-c-m.res
}
@test "MOLTEN with header -t" {
  run -0 $exe -m -t -c good.aln
  [[ "${lines[0]}" =~ ",distance" ]]
}
@test "MOLTEN -L unique pairs only" {
  run -0 $exe -mcL good.aln
  [[ ! "${output}" =~ "seq2,seq1" ]]
  [[ ! "${output}" =~ "seq3,seq2" ]]
  [[ ! "${output}" =~ "seq4,seq3" ]]
}
@test "Maxdist -x 1" {
  run -0 $exe -bcx 1 good.aln
  [[ "${lines[4]}" =~ "seq4,1,1,1,0" ]]
}
@test "Maxdist -x 0" {
  run -0 $exe -cx 0 good.aln
  [[ "${lines[4]}" =~ "seq4,0,0,0,0" ]]
}
@test "Gzipped" {
  run -0 bats_pipe $exe gzip.aln.gz \| $compare - gzip.res
}
@test "Lowercase -k" {
  run -0 bats_pipe $exe -k lowercase.aln \| $compare - lowercase-k.res
}
@test "Lowercase" {
  run -0 bats_pipe $exe lowercase.aln \| $compare - lowercase.res
}
@test "Ambiguous" {
  run -0 bats_pipe $exe ambig.aln \| $compare - ambig.res
}
@test "Ambiguous -a" {
  run -0 bats_pipe $exe -a ambig.aln \| $compare - ambig-a.res
}
@test "Ambiguous -c -m" {
  run -0 bats_pipe $exe -c -m ambig.aln \| $compare - ambig-c-m.res
}
@test "Literal dot ignored by default, counted with -a" {
  printf '>s1\nA.TC\n>s2\nAGTC\n' > "$BATS_TEST_TMPDIR/dot.aln"
  run -0 $exe -c "$BATS_TEST_TMPDIR/dot.aln"
  [[ "${lines[1]}" == "s1,0,0" ]]
  run -0 $exe -ca "$BATS_TEST_TMPDIR/dot.aln"
  [[ "${lines[1]}" == "s1,0,1" ]]
}
@test "Threading matches single-threaded (matrix)" {
  run -0 bats_pipe $exe -j 4 good.aln \| $compare - good.res
}
@test "Threading matches single-threaded (-L)" {
  run -0 bats_pipe $bin -qcbL -j 4 good.aln \| $compare - good-qcbL.res
}
@test "Threading matches single-threaded (MOLTEN)" {
  run -0 bats_pipe $exe -c -m -j 4 good.aln \| $compare - good-c-m.res
}
@test "PHYLIP -p" {
  run -0 bats_pipe $bin -qp good.aln \| diff -u - good-p.res
}
@test "PHYLIP -p -L lower-triangle" {
  run -0 bats_pipe $bin -qpL good.aln \| diff -u - good-pL.res
}
@test "PHYLIP -p with threading (-j 4)" {
  run -0 bats_pipe $bin -qp -j 4 good.aln \| diff -u - good-p.res
}
@test "PHYLIP -p preserves long sequence names" {
  printf '>very_long_sample_name_1\nAGTC\n>very_long_sample_name_2\nAGTA\n' > "$BATS_TEST_TMPDIR/long.aln"
  run -0 $bin -qp "$BATS_TEST_TMPDIR/long.aln"
  [[ "${lines[0]}" == "    2" ]]
  [[ "${lines[1]}" == "very_long_sample_name_1 0 1" ]]
  [[ "${lines[2]}" == "very_long_sample_name_2 1 0" ]]
}
@test "Conflicting -m and -p fails" {
  run ! $bin -mp good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Exclude -e single ID" {
  run -0 $exe -c -e seq4 good.aln
  [[ "${#lines[@]}" -eq 4 ]]
  [[ "${lines[0]}" == ",seq1,seq2,seq3" ]]
  [[ "${lines[3]}" == "seq3,2,3,0" ]]
}
@test "Exclude -e comma-separated and repeatable" {
  run -0 $exe -c -e seq2,seq4 good.aln
  [[ "${#lines[@]}" -eq 3 ]]
  [[ "${lines[0]}" == ",seq1,seq3" ]]
  [[ "${lines[2]}" == "seq3,2,0" ]]
  run -0 $exe -c -e seq2 -e seq4 good.aln
  [[ "${#lines[@]}" -eq 3 ]]
  [[ "${lines[0]}" == ",seq1,seq3" ]]
}
@test "Exclude -e @file" {
  printf 'seq2\n\nseq4\n' > "$BATS_TEST_TMPDIR/excl.txt"
  run -0 $exe -c -e "@$BATS_TEST_TMPDIR/excl.txt" good.aln
  [[ "${#lines[@]}" -eq 3 ]]
  [[ "${lines[0]}" == ",seq1,seq3" ]]
}
@test "Exclude -e with PHYLIP -p" {
  run -0 $bin -qp -e seq4 good.aln
  [[ "${lines[0]}" == "    3" ]]
  [[ "${lines[1]}" == "seq1       0 1 2" ]]
  [[ "${lines[3]}" == "seq3       2 3 0" ]]
}
@test "Exclude -e all sequences fails" {
  run ! $bin -e seq1,seq2,seq3,seq4 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Exclude -e nonexistent @file fails" {
  run ! $bin -e "@$BATS_TEST_TMPDIR/missing.txt" good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Reference -r single ID (matrix)" {
  run -0 $exe -c -r seq2 good.aln
  [[ "${#lines[@]}" -eq 2 ]]
  [[ "${lines[0]}" == ",seq1,seq2,seq3,seq4" ]]
  [[ "${lines[1]}" == "seq2,1,0,3,4" ]]
}
@test "Reference -r single ID (MOLTEN)" {
  run -0 $exe -cm -r seq2 good.aln
  [[ "${#lines[@]}" -eq 4 ]]
  [[ "${lines[0]}" == "seq2,seq1,1" ]]
  [[ "${lines[1]}" == "seq2,seq2,0" ]]
  [[ "${lines[2]}" == "seq2,seq3,3" ]]
  [[ "${lines[3]}" == "seq2,seq4,4" ]]
}
@test "Reference -r multiple IDs via @file" {
  printf 'seq4\nseq1\n' > "$BATS_TEST_TMPDIR/refs.txt"
  run -0 $exe -c -r "@$BATS_TEST_TMPDIR/refs.txt" good.aln
  [[ "${#lines[@]}" -eq 3 ]]
  [[ "${lines[1]}" == "seq1,0,1,2,3" ]]
  [[ "${lines[2]}" == "seq4,3,4,4,0" ]]
}
@test "Reference -r combined with -e" {
  run -0 $exe -cm -r seq2 -e seq4 good.aln
  [[ "${#lines[@]}" -eq 3 ]]
  [[ "${lines[0]}" == "seq2,seq1,1" ]]
  [[ "${lines[1]}" == "seq2,seq2,0" ]]
  [[ "${lines[2]}" == "seq2,seq3,3" ]]
}
@test "Reference -r with threading (-j 4)" {
  $exe -cm -r seq2 -j 1 good.aln > "$BATS_TEST_TMPDIR/ref_j1.csv"
  $exe -cm -r seq2 -j 4 good.aln > "$BATS_TEST_TMPDIR/ref_j4.csv"
  run -0 diff -u "$BATS_TEST_TMPDIR/ref_j1.csv" "$BATS_TEST_TMPDIR/ref_j4.csv"
}
@test "Reference -r unknown ID fails" {
  run ! $bin -r seq99 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Conflicting -r with -p or -L fails" {
  run ! $bin -p -r seq1 good.aln
  [[ "$output" =~ "ERROR" ]]
  run ! $bin -L -r seq1 good.aln
  [[ "$output" =~ "ERROR" ]]
}
@test "Complete deletion -g on ambig.aln" {
  run -0 $exe -cg ambig.aln
  [[ "${lines[1]}" == "seq1,0,0,2,1,1" ]]
  [[ "${lines[2]}" == "seq2,0,0,2,1,1" ]]
  [[ "${lines[3]}" == "seq3,2,2,0,2,2" ]]
  [[ "${lines[4]}" == "seq4,1,1,2,0,0" ]]
}
@test "Complete deletion -g -a drops only gap columns" {
  run -0 $exe -cga ambig.aln
  [[ "${lines[1]}" == "seq1,0,1,4,2,2" ]]
  [[ "${lines[2]}" == "seq2,1,0,3,2,2" ]]
}
@test "Complete deletion -g when all columns have gaps" {
  printf '>s1\n-A\n>s2\nT-\n' > "$BATS_TEST_TMPDIR/allgap.aln"
  run -0 $exe -cg "$BATS_TEST_TMPDIR/allgap.aln"
  [[ "${lines[1]}" == "s1,0,0" ]]
  [[ "${lines[2]}" == "s2,0,0" ]]
}
@test "Read from stdin with '-'" {
  run -0 bats_pipe cat good.aln \| $exe - \| $compare - good.res
}

@test "Huge 50 seq x 5,000,000 sites" {
  run -0 $bin -c huge.afa.gz
  [[ "${lines[3]}" =~ "seq3," ]]
}
@test "Huge + threading matches single-threaded" {
  $exe -c -j 1 huge.afa.gz > "$BATS_TEST_TMPDIR/huge_j1.csv"
  $exe -c -j "$cpus" huge.afa.gz > "$BATS_TEST_TMPDIR/huge_jn.csv"
  run -0 diff -u "$BATS_TEST_TMPDIR/huge_j1.csv" "$BATS_TEST_TMPDIR/huge_jn.csv"
}
@test "Huge + threading + maxdiff 20" {
  $exe -c -m -L -x 20 -j 1 huge.afa.gz > "$BATS_TEST_TMPDIR/huge_x20_j1.csv"
  $exe -c -m -L -x 20 -j "$cpus" huge.afa.gz > "$BATS_TEST_TMPDIR/huge_x20_jn.csv"
  run -0 diff -u "$BATS_TEST_TMPDIR/huge_x20_j1.csv" "$BATS_TEST_TMPDIR/huge_x20_jn.csv"
}
