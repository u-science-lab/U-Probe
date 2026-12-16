#!/bin/bash
#SBATCH -J uprobe-native
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# Native back ends (FM-index, k-mer scan) against the Python tables of job 55978173 / 55980909.
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src; VENV=$HOME/uprobe-parity-venv; P=$W/protocols
ml purge >/dev/null 2>&1
ml devel rust/1.90.0
ml biology bowtie/1.2.2 bowtie2/2.5.4 jellyfish/2.2.10 ncbi-blast+/2.16.0 viennarna/2.5.1
unset PYTHONPATH PYTHONHOME
echo "== host $(hostname) $(date)"; gcc --version | head -1; cc --version | head -1
export CARGO_HOME=$L_SCRATCH_JOB/cargo CARGO_TARGET_DIR=$L_SCRATCH_JOB/target RUSTFLAGS="-C target-cpu=x86-64-v3"
echo "== build"; (cd $SRC/compiler && cargo build --release -p uprobe-cli -j 8 2>&1 | tail -4) && cp $CARGO_TARGET_DIR/release/uprobe-upl $W/bin/uprobe-upl || { echo BUILD-FAILED; exit 1; }
B=$W/bin/uprobe-upl; $B --version
echo "== equality tests of upl-index against this cluster's bowtie and jellyfish"
export UPL_TOOLS_DIR=$(dirname $(which bowtie))
(cd $SRC/compiler && UPL_INDEX_CASES=100 /usr/bin/time -f "index tests: %e s" cargo test --release -p upl-index -j 8 2>&1 | grep -E "test result|FAILED|SKIPPED|panicked|index tests" | head -20)
echo "== native index build"
/usr/bin/time -f "native index build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native -t 8 2>&1 | tail -4
du -sh $W/index/* 2>/dev/null
cmp_py() { # name outdir
  $VENV/bin/python $W/compare.py $W/out/py/$1 $2
}
for n in smfish_stellaris hcr_v3 merfish mipseq padlock_iss starmap work_seqfish_plus work_double_hyb_rca smfish_panel20 zz_oligopaint; do
  echo "---- $n"
  for be in external native; do
    o=$W/out/rs_$be/$n; rm -rf $o; mkdir -p $o
    /usr/bin/time -f "$be: %e s wall, %M KB max" $B run -p $P/$n.yaml -g $W/genomes.yaml -o $o -t 8 --backend $be --timings > $o/log.txt 2>&1; echo "$be exit $?"
    grep -E "^warning|^error" $o/log.txt | cut -c1-220 | head -3
    grep -E "measure .*(mapped|kmer)" $o/log.txt | cut -c1-150
    cmp_py $n $o
  done
done
echo "== done $(date)"
