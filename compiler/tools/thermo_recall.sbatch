#!/bin/bash
#SBATCH -J uprobe-thermo
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# Thermodynamic recall (spec/thermo.md 12) on hg38: the completeness test at a larger size,
# the native transcriptome and genome indexes, and recall timing for 2,000 probes of 30 nt
# (RNA targets on the transcriptome's forward strands; DNA targets on both genome strands),
# at the four conditions of recall-bench, seed floors 12 and 16. Not run yet: results go
# into spec/thermo.md 12.6.
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src
ml purge >/dev/null 2>&1
ml devel rust/1.90.0
echo "== host $(hostname) $(date)"
export CARGO_HOME=$L_SCRATCH_JOB/cargo CARGO_TARGET_DIR=$L_SCRATCH_JOB/target RUSTFLAGS="-C target-cpu=x86-64-v3"
echo "== build"
(cd $SRC/compiler && cargo build --release -p uprobe-cli -p upl-exec --example recall-bench -j 8 2>&1 | tail -3) || { echo BUILD-FAILED; exit 1; }
cp $CARGO_TARGET_DIR/release/uprobe-upl $W/bin/uprobe-upl
B=$W/bin/uprobe-upl; X=$CARGO_TARGET_DIR/release/examples/recall-bench
echo "== completeness against brute force (random references)"
(cd $SRC/compiler && UPL_RECALL_CASES=60 /usr/bin/time -f "test: %e s" cargo test --release -p upl-exec --test offtarget_recall -j 8 -- --nocapture 2>&1 | grep -E "recall:|test result|panicked|test:" | head -10)
echo "== native indexes (existing ones are kept)"
/usr/bin/time -f "native transcriptome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native -t 8 2>&1 | tail -3
/usr/bin/time -f "native:genome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native:genome -t 8 2>&1 | tail -3
TX=$(find $W/index -path '*upl_transcript*/*.fmi' | head -1)
GN=$(find $W/index -path '*upl_genome/*.fmi' | head -1)
echo "transcriptome $TX; genome $GN"; ls -la $TX $GN || exit 1
for FLOOR in 12 16; do
  echo "== transcriptome, RNA targets, floor $FLOOR"
  /usr/bin/time -f "%e s wall, %M KB max" $X $TX 2000 30 7 -p 8 --floor $FLOOR
  echo "== genome, DNA targets (both strands), floor $FLOOR"
  /usr/bin/time -f "%e s wall, %M KB max" $X $GN 500 30 7 --both -p 8 --floor $FLOOR
done
echo "== done $(date)"
