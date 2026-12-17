#!/bin/bash
#SBATCH -J uprobe-parity2
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 01:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# seqfish_plus and double_hyb_rca on genes without pseudogene copies, Python against the compiler.
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src; VENV=$HOME/uprobe-parity-venv; T=$SRC/uprobe/templates; P=$W/protocols
ml purge >/dev/null 2>&1
ml biology bowtie/1.2.2 bowtie2/2.5.4 jellyfish/2.2.10 ncbi-blast+/2.16.0 viennarna/2.5.1
unset PYTHONPATH PYTHONHOME
$VENV/bin/python - <<PY || exit 1
import re, random
genes = "LMNB1 TOP2A MKI67 EGFR".split()
rnd = random.Random(20261215)
def seq(n):
    while True:
        s = "".join(rnd.choice("ACGT") for _ in range(n))
        if 0.4 <= (s.count("G") + s.count("C")) / n <= 0.6 and not re.search(r"A{4}|C{4}|G{4}|T{4}", s):
            return s
s = open("$T/seqfish_plus.yaml").read()
a, b = s.index("targets:\n"), s.index("extracts:\n")
enc = "targets:\n" + "".join(f"  - {g}\n" for g in genes) + "\nencoding:\n" + "".join(
    f"  {g}:\n    readouts:\n" + "".join(f"      - {seq(15)}\n" for _ in range(4)) for g in genes) + "\n"
open("$P/work_seqfish_plus.yaml", "w").write((s[:a] + enc + s[b:]).replace("name: seqfish_plus", "name: work_seqfish_plus"))
s = open("$T/double_hyb_rca.yaml").read()
a, b = s.index("targets:\n"), s.index("extracts:\n")
enc = "targets:\n" + "".join(f"  - {g}\n" for g in genes) + "\nencoding:\n" + "".join(
    f"  {g}:\n    barcode1: {seq(17)}\n    barcode2: {seq(17)}\n" for g in genes) + "\n"
open("$P/work_double_hyb_rca.yaml", "w").write((s[:a] + enc + s[b:]).replace("name: double_hyb_rca", "name: work_double_hyb_rca"))
PY
export PATH=$VENV/bin:$PATH
echo "RNAfold on PATH: $(RNAfold --version); python RNA: $($VENV/bin/python -c 'import RNA;print(RNA.__version__)')"
for n in work_seqfish_plus work_double_hyb_rca; do
  echo "---- $n"; y=$P/$n.yaml
  rm -rf $W/out/py/$n $W/out/rs/$n; mkdir -p $W/out/py/$n $W/out/rs/$n
  /usr/bin/time -f "python: %e s wall, %M KB max" $VENV/bin/uprobe run -p $y -g $W/genomes.yaml -o $W/out/py/$n -t 8 > $W/out/py/$n/log.txt 2>&1; echo "python exit $?"; tail -1 $W/out/py/$n/log.txt | cut -c1-200
  /usr/bin/time -f "rust:   %e s wall, %M KB max" $W/bin/uprobe-upl run -p $y -g $W/genomes.yaml -o $W/out/rs/$n -t 8 --timings > $W/out/rs/$n/log.txt 2>&1; echo "rust exit $?"; tail -1 $W/out/rs/$n/log.txt | cut -c1-200
  $VENV/bin/python $W/compare.py $W/out/py/$n $W/out/rs/$n
done
echo "== done $(date)"
