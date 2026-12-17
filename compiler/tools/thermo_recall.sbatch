#!/bin/bash
#SBATCH -J uprobe-thermo
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# Thermodynamic recall (spec/thermo.md 12) on hg38: the completeness test at a larger size,
# the native transcriptome and genome indexes, the brute-force check on the human
# transcriptome at a larger sample than the laptop's (12.7: 200 probes x 2,000 records, floors
# 12 and 10), and recall timing for 2,000 probes of 30 nt (RNA targets on the transcriptome's
# forward strands) and 500 (DNA targets on both genome strands), at the four conditions of
# recall-bench, seed floors 12 and 16; then exact against one-mismatch seeds (12.4, 12.7): the
# brute force once more with seeds exact:12, mm:12, mm:14, mm:16 at 46 C / 30 % and 37 C / 10 %
# formamide, theta_min 1 % and 50 %, and the timing of one-mismatch seeds on both indexes.
# Results go into spec/thermo.md 12.6-12.7.
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src
ml purge >/dev/null 2>&1
ml devel rust/1.90.0
echo "== host $(hostname) $(date)"
export CARGO_HOME=$L_SCRATCH_JOB/cargo CARGO_TARGET_DIR=$L_SCRATCH_JOB/target RUSTFLAGS="-C target-cpu=x86-64-v3"
echo "== build"
# Two builds: `--example` alone limits the targets to the example, so the binary is built first.
(cd $SRC/compiler && cargo build --release -p uprobe-cli --bins -j 8 2>&1 | tail -2 && cargo build --release -p upl-exec --example recall-bench -j 8 2>&1 | tail -2) || { echo BUILD-FAILED; exit 1; }
cp $CARGO_TARGET_DIR/release/uprobe-upl $W/bin/uprobe-upl || { echo NO-BINARY; exit 1; }
B=$W/bin/uprobe-upl; X=$CARGO_TARGET_DIR/release/examples/recall-bench
echo "== completeness against brute force (random references)"
(cd $SRC/compiler && UPL_RECALL_CASES=60 /usr/bin/time -f "test: %e s" cargo test --release -p upl-exec --test offtarget_recall -j 8 -- --nocapture 2>&1 | grep -E "recall:|test result|panicked|test:" | head -10)
echo "== native indexes (existing ones are kept)"
/usr/bin/time -f "native transcriptome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native -t 8 2>&1 | tail -3
/usr/bin/time -f "native:genome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native:genome -t 8 2>&1 | tail -3
TX=$(find $W/index -path '*upl_transcript*/*.fmi' | head -1)
GN=$(find $W/index -path '*upl_genome/*.fmi' | head -1)
echo "transcriptome $TX; genome $GN"; ls -la $TX $GN || exit 1
for FLOOR in 12 10; do
  echo "== brute force, transcriptome, floor $FLOOR (200 probes, 2,000 random records)"
  /usr/bin/time -f "%e s wall, %M KB max" $X $TX 200 30 11 -p 8 --floor $FLOOR --brute 2000 > $W/logs/brute_$FLOOR.txt 2>&1
  echo "violations: $(grep -c VIOLATION $W/logs/brute_$FLOOR.txt)"
  grep -v VIOLATION $W/logs/brute_$FLOOR.txt | cut -c1-600
done
for FLOOR in 12 16; do
  echo "== transcriptome, RNA targets, floor $FLOOR"
  /usr/bin/time -f "%e s wall, %M KB max" $X $TX 2000 30 7 -p 8 --floor $FLOOR
  echo "== genome, DNA targets (both strands), floor $FLOOR"
  /usr/bin/time -f "%e s wall, %M KB max" $X $GN 500 30 7 --both -p 8 --floor $FLOOR
done
echo "== brute force, transcriptome, exact and one-mismatch seeds (200 probes, 2,000 random records)"
/usr/bin/time -f "%e s wall, %M KB max" $X $TX 200 30 11 -p 8 --brute 2000 --conditions 46:30,37:10 --min-bound 0.01,0.5 --seeds exact:12,mm:12,mm:14,mm:16 > $W/logs/brute_mm.txt 2>&1
echo "violations: $(grep -c VIOLATION $W/logs/brute_mm.txt)"
grep -v VIOLATION $W/logs/brute_mm.txt | cut -c1-700
echo "== transcriptome, RNA targets, one-mismatch seeds"
/usr/bin/time -f "%e s wall, %M KB max" $X $TX 2000 30 7 -p 8 --conditions 46:30,37:10 --seeds exact:12,mm:14,mm:16
echo "== genome, DNA targets (both strands), one-mismatch seeds"
/usr/bin/time -f "%e s wall, %M KB max" $X $GN 500 30 7 --both -p 8 --conditions 46:30,37:10 --seeds exact:12,mm:14,mm:16
echo "== done $(date)"
