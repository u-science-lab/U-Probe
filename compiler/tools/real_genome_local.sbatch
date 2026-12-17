#!/bin/bash
#SBATCH -J uprobe-local
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# In-process local alignment (spec/native-local.md) against this cluster's bowtie2 on hg38:
# property tests, native and Bowtie 2 genome indexes, 2,000 sampled probes of 30-120 nt,
# timing with and without the cap, and the subset check (every Bowtie 2 alignment found).
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src
ml purge >/dev/null 2>&1
ml devel rust/1.90.0
ml biology bowtie/1.2.2 bowtie2/2.5.4 jellyfish/2.2.10 viennarna/2.5.1
echo "== host $(hostname) $(date)"; bowtie2 --version | head -1; RNAfold --version
export CARGO_HOME=$L_SCRATCH_JOB/cargo CARGO_TARGET_DIR=$L_SCRATCH_JOB/target RUSTFLAGS="-C target-cpu=x86-64-v3"
echo "== build"
# Two builds: `--example` alone limits the targets to the example, so the binary is built first.
(cd $SRC/compiler && cargo build --release -p uprobe-cli --bins -j 8 2>&1 | tail -2 && cargo build --release -p upl-index --example upl-index-bench -j 8 2>&1 | tail -2) || { echo BUILD-FAILED; exit 1; }
cp $CARGO_TARGET_DIR/release/uprobe-upl $W/bin/uprobe-upl || { echo NO-BINARY; exit 1; }
$W/bin/uprobe-upl --version
B=$W/bin/uprobe-upl; X=$CARGO_TARGET_DIR/release/examples/upl-index-bench
echo "== upl-fold against this cluster's RNAfold (spec/native-fold.md was checked on 2.8.0)"
(cd $SRC/compiler && UPL_TOOLS_DIR=$(dirname $(which RNAfold)) UPL_FOLD_CASES=3000 /usr/bin/time -f "fold tests: %e s" cargo test --release -p upl-fold -j 8 2>&1 | grep -E "test result|FAILED|SKIPPED|panicked|mismatch|fold tests:" | head -20)
echo "== local-alignment tests against this cluster's bowtie2"
export UPL_TOOLS_DIR=$(dirname $(which bowtie2))
(cd $SRC/compiler && UPL_INDEX_CASES=100 /usr/bin/time -f "tests: %e s" cargo test --release -p upl-index --test bowtie2 -j 8 2>&1 | grep -E "test result|FAILED|SKIPPED|panicked|vs bowtie2|equals the scan|tests:" | head -20)
echo "== genome indexes (native:genome, bowtie2-genome; existing ones are kept)"
/usr/bin/time -f "native:genome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index native:genome -t 8 2>&1 | tail -3
/usr/bin/time -f "bowtie2-genome build: %e s wall, %M KB max" $B reference build hg38 --genomes $W/genomes.yaml --index bowtie2-genome -t 8 2>&1 | tail -3
FMI=$(find $W/index -path '*upl_genome/*.fmi' | head -1)
BT2=$(find $W/index -path '*bowtie2_genome/*.1.bt2' | head -1); BT2=${BT2%.1.bt2}
echo "native $FMI; bowtie2 $BT2"; ls -la $FMI ${BT2}.1.bt2 || exit 1
O=$W/out/local; mkdir -p $O
echo "== the genome index again in an 8 GB budget (suffixes sorted in parts): same bytes?"
# (The bench records no FASTA checksum in the header: the sections after it are compared.)
/usr/bin/time -f "native:genome build --memory 8G: %e s wall, %U s user, %M KB max" $X build $W/ref/hg38.fa $O/parts.fmi -p 8 --memory 8G 2>&1 | tail -2
cmp -i 384 $O/parts.fmi $FMI && echo "parts build: sections byte-identical"; rm -f $O/parts.fmi
echo "== 2,000 probes of 30-120 nt sampled from the genome"
$X sample $FMI 2000 30 120 7 $O/reads.fa $O/reads.fq
/usr/bin/time -f "bowtie2 -p 8: %e s wall, %M KB max" bowtie2 -x $BT2 -U $O/reads.fq --no-hd -k 100 --very-sensitive-local -p 8 > $O/bt2.sam 2> $O/bt2.err
tail -4 $O/bt2.err
/usr/bin/time -f "native -p 8, cap 100: %e s wall, %U s user, %M KB max" $X local $FMI $O/reads.fa -p 8 --cap 100
/usr/bin/time -f "native -p 8, no cap, compared: %e s wall, %M KB max" $X local $FMI $O/reads.fa -p 8 --compare $O/bt2.sam > $O/compare.txt 2>&1
grep -v '^MISS' $O/compare.txt | tail -3; grep -c '^MISS' $O/compare.txt; grep '^MISS' $O/compare.txt | head -20
echo "== search: budgeted (spec/native-local.md 6)"
/usr/bin/time -f "native budgeted -p 8, cap 100: %e s wall, %U s user, %M KB max" $X local $FMI $O/reads.fa -p 8 --cap 100 --budgeted
# The SAM and bowtie2's own messages are not kept; the timing goes to a file (-o), shown here.
/usr/bin/time -o $O/bt2_again.time -f "bowtie2 -p 8 again: %e s wall, %U s user, %M KB max" bowtie2 -x $BT2 -U $O/reads.fq --no-hd -k 100 --very-sensitive-local -p 8 > /dev/null 2> $O/bt2_again.err
cat $O/bt2_again.time
/usr/bin/time -f "native budgeted -p 8, cap 100, compared: %e s wall, %U s user" $X local $FMI $O/reads.fa -p 8 --cap 100 --budgeted --compare $O/bt2.sam > $O/compare_budgeted.txt 2>&1
grep -v '^MISS' $O/compare_budgeted.txt | tail -3; echo "budgeted misses: $(grep -c '^MISS' $O/compare_budgeted.txt)"
echo "== done $(date)"
