#!/bin/bash
#SBATCH -J uprobe-parity
#SBATCH -p normal,xiaojie
#SBATCH -c 8
#SBATCH --mem=48G
#SBATCH -t 02:00:00
#SBATCH -o /scratch/users/wzxu/uprobe-parity/logs/%j.out
# Compares Python U-Probe with the Rust compiler on the human genome (GENCODE v47).
set -uo pipefail
W=$SCRATCH/uprobe-parity; SRC=$W/src; VENV=$HOME/uprobe-parity-venv
mkdir -p $W/{bin,ref,index,out,cache,protocols}
ml purge >/dev/null 2>&1
echo "== python env"; export UV_CACHE_DIR=$W/cache/uv PIP_CACHE_DIR=$W/cache/pip
if [ ! -x $VENV/bin/uprobe ]; then
  rm -rf $VENV
  $HOME/miniconda3/bin/uv venv $VENV --python $HOME/miniconda3/bin/python3 || exit 1
  grep -vE "granian|uvloop|pysam|python-jose|passlib|python-multipart|bcrypt|fastapi|uvicorn|python-dotenv" $SRC/requirements.txt > $W/req.txt
  VIRTUAL_ENV=$VENV $HOME/miniconda3/bin/uv pip install -q --only-binary pillow --only-binary numpy --only-binary pandas --only-binary matplotlib --only-binary primer3-py --only-binary viennarna --only-binary contourpy --only-binary kiwisolver --only-binary fonttools --only-binary pyyaml --only-binary dill --only-binary multiprocess -r $W/req.txt openpyxl || exit 1
  VIRTUAL_ENV=$VENV $HOME/miniconda3/bin/uv pip install -q --no-deps -e $SRC || exit 1
fi
if ! $VENV/bin/python -c "import pysam" 2>/dev/null; then
  # pysam has no prebuilt package for this system (glibc 2.17): try a source build, else a conda environment
  VIRTUAL_ENV=$VENV $HOME/miniconda3/bin/uv pip install -q pysam > $W/logs/pysam-build.log 2>&1 || {
    echo "pysam source build failed (see logs/pysam-build.log); creating a conda environment instead"
    rm -rf $VENV
    export CONDA_PKGS_DIRS=$SCRATCH/conda_pkgs
    $HOME/miniconda3/bin/conda create -y -q -p $VENV -c conda-forge -c bioconda python=3.12 numpy=1.26 pandas primer3-py viennarna pysam matplotlib-base plotly pyyaml click intervaltree xlsxwriter openpyxl pathos fire pip > $W/logs/conda-create.log 2>&1 || { tail -20 $W/logs/conda-create.log; exit 1; }
    $VENV/bin/pip install -q pyfaidx==0.5.9.5 seqwalk || exit 1
    $VENV/bin/pip install -q --no-deps -e $SRC || exit 1
  }
fi
$VENV/bin/python -c "import uprobe.core.api" || exit 1
$VENV/bin/python -c "import uprobe,primer3,numpy,pandas,RNA,matplotlib;print('uprobe',uprobe.__version__,'primer3',primer3.__version__,'numpy',numpy.__version__,'pandas',pandas.__version__,'RNA',RNA.__version__)" || exit 1

ml devel rust/1.90.0
ml biology bowtie/1.2.2 bowtie2/2.5.4 jellyfish/2.2.10 ncbi-blast+/2.16.0 viennarna/2.5.1
unset PYTHONPATH PYTHONHOME
echo "== host $(hostname) $(date)"; lscpu | grep -E "Model name|Flags" | sed 's/Flags.*\(fma\).*/has fma/' | head -2
for t in "bowtie --version" "bowtie2 --version" "jellyfish --version" "blastn -version" "RNAfold --version" "rustc --version" "$VENV/bin/python --version"; do $t 2>&1 | head -1; done

echo "== build compiler"; export CARGO_HOME=$W/cache/cargo CARGO_TARGET_DIR=$L_SCRATCH_JOB/target
if true; then
  (cd $SRC/compiler && cargo build --release -p uprobe-cli -j 8 2>&1 | tail -3) && cp $CARGO_TARGET_DIR/release/uprobe-upl $W/bin/ || { echo BUILD-FAILED; exit 1; }
fi
$W/bin/uprobe-upl --version

$VENV/bin/python -c "import uprobe,RNA;print('python ok after modules')" || exit 1
echo "== reference"; G=$GROUP_HOME/wzxu/genome/gencode/GRCh38.p14
[ -s $W/ref/hg38.fa ] || zcat $G/GRCh38.p14.genome.fa.gz > $W/ref/hg38.fa
[ -s $W/ref/hg38.gtf ] || zcat $G/gencode.v47.annotation.gtf.gz > $W/ref/hg38.gtf
cat > $W/genomes.yaml <<Y
hg38:
  fasta: $W/ref/hg38.fa
  gtf: $W/ref/hg38.gtf
  align_index: [bowtie, bowtie2]
  jellyfish: true
  index_dir: $W/index
Y

echo "== protocols"; T=$SRC/uprobe/templates; P=$W/protocols
for n in smfish_stellaris hcr_v3 merfish seqfish_plus double_hyb_rca; do cp $T/$n.yaml $P/$n.yaml; done
sed -e 's/^genome: mm10/genome: hg38/' -e 's/\bTh\b/TH/g' $T/mipseq.yaml > $P/mipseq.yaml
sed -e 's/^genome: mm10/genome: hg38/' -e 's/\bPvalb\b/PVALB/g' $T/padlock_iss.yaml > $P/padlock_iss.yaml
sed -e 's/^genome: mm10/genome: hg38/' -e 's/\bAldoc\b/ALDOC/g' $T/starmap.yaml > $P/starmap.yaml
$VENV/bin/python - <<PY
import yaml,re
genes="GAPDH ACTB TP53 MYC EGFR KRAS BRCA1 PTEN VIM CDH1 SOX2 POU5F1 NANOG TUBB3 MKI67 TOP2A LMNB1 HBB ALB INS".split()
s=open("$T/smfish_stellaris.yaml").read()
s=re.sub(r"targets:\n  - GAPDH\n","targets:\n"+"".join(f"  - {g}\n" for g in genes),s)
s=re.sub(r"encoding:\n  GAPDH: \{\}\n","encoding:\n"+"".join(f"  {g}: {{}}\n" for g in genes),s)
s=s.replace("name: smfish_stellaris","name: smfish_panel20")
assert s.count("TOP2A")==2
open("$P/smfish_panel20.yaml","w").write(s)
PY
cp $T/oligopaint.yaml $P/zz_oligopaint.yaml

run() { # name
  local n=$1; local y=$P/$n.yaml
  echo "---- $n"
  rm -rf $W/out/py/$n $W/out/rs/$n; mkdir -p $W/out/py/$n $W/out/rs/$n
  /usr/bin/time -f "python: %e s wall, %M KB max" $VENV/bin/uprobe run -p $y -g $W/genomes.yaml -o $W/out/py/$n -t 8 > $W/out/py/$n/log.txt 2>&1; echo "python exit $?"; tail -1 $W/out/py/$n/log.txt | cut -c1-200
  /usr/bin/time -f "rust:   %e s wall, %M KB max" $W/bin/uprobe-upl run -p $y -g $W/genomes.yaml -o $W/out/rs/$n -t 8 --timings > $W/out/rs/$n/log.txt 2>&1; echo "rust exit $?"; tail -1 $W/out/rs/$n/log.txt | cut -c1-200
  $VENV/bin/python $W/compare.py $W/out/py/$n $W/out/rs/$n
  grep -E "^ *[0-9]+ (measure|select|extract)" $W/out/rs/$n/log.txt | awk '{print "    " $0}' | cut -c1-150 | sort -k1,1n | tail -20
}
export PATH=$VENV/bin:$PATH
for n in smfish_stellaris hcr_v3 merfish seqfish_plus mipseq padlock_iss starmap double_hyb_rca smfish_panel20 zz_oligopaint; do run $n; done
echo "---- hcr_v3 with fused multiply-add forced on"
rm -rf $W/out/rs/hcr_fma1; UPL_TM_FMA=1 $W/bin/uprobe-upl run -p $P/hcr_v3.yaml -g $W/genomes.yaml -o $W/out/rs/hcr_fma1 -t 8 > /dev/null 2>&1; $VENV/bin/python $W/compare.py $W/out/py/hcr_v3 $W/out/rs/hcr_fma1
echo "---- hcr_v3 with fused multiply-add forced off"
rm -rf $W/out/rs/hcr_fma0; UPL_TM_FMA=0 $W/bin/uprobe-upl run -p $P/hcr_v3.yaml -g $W/genomes.yaml -o $W/out/rs/hcr_fma0 -t 8 > /dev/null 2>&1; $VENV/bin/python $W/compare.py $W/out/py/hcr_v3 $W/out/rs/hcr_fma0
echo "== done $(date)"; du -sh $W/index $W/out
