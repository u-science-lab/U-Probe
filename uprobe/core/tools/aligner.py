from functools import lru_cache
from pathlib import Path
import re
import shlex
import subprocess as subp

from uprobe.core.utils import get_logger

log = get_logger(__name__)

def build_bowtie2_index(fasta_path: Path, 
                        index_prefix: Path, 
                        threads: int=10
                        ) -> None:
    cmd = ["bowtie2-build", "--threads", 
           str(threads), 
           str(fasta_path), 
           str(index_prefix)]
    cmd = " ".join(cmd)
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)
    
def build_bowtie_index(fasta_path: Path,
                       index_prefix: Path,
                       threads: int=10
                       ) -> None:
    """Bowtie 1 index, searched by mapped_genes with aligner: bowtie."""
    cmd = ["bowtie-build", "--threads",
           str(threads),
           str(fasta_path),
           str(index_prefix)]
    log.info(f"Call cmd: {' '.join(cmd)}")
    subp.check_call(cmd)

def build_blast_db(fasta_path: Path, 
                   db_prefix: Path, 
                   title: str = "blast_db"
                   ) -> None:
    cmd = [
        "makeblastdb",
        "-in", str(fasta_path),
        "-dbtype", "nucl",
        "-title", title,
        "-parse_seqids",
        "-out", str(db_prefix),
        "-logfile", f"{str(Path(db_prefix).parent)}/make_nt.log",
    ]
    cmd = " ".join(cmd)
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)

def build_mmseqs_db(fa_path, output_path):
    cmd = f"mmseqs createdb {fa_path} {output_path}"
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)
    return output_path

def build_mmseqs_index(fa_path, output_path):
    db_path = build_mmseqs_db(fa_path, f"{output_path}")
    cmd = f"mmseqs createindex {db_path} {output_path}"
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)
    return output_path

@lru_cache(maxsize=None)
def jellyfish_version():
    """The (major, minor) of the `jellyfish` on PATH, or None when it cannot be read."""
    try:
        out = subp.run(['jellyfish', '--version'], capture_output=True, text=True, check=False).stdout
    except OSError:
        return None
    m = re.search(r'(\d+)\.(\d+)', out)
    return (int(m.group(1)), int(m.group(2))) if m else None


def jellyfish_counter_args(version=None):
    """Extra `jellyfish count` options for this version.

    Jellyfish before 2.3 can under-count k-mers whose count overflows the default 7-bit
    counter: on a test genome, 2.2.10 reported 99 for a 2-mer that occurs 227 times, and
    the right value with ``-c 16`` (U-Probe compiler, ``spec/native-index.md``, section 8).
    2.3 and later count correctly with the default. The wider counter costs memory, so it
    is used only where needed.
    """
    version = jellyfish_version() if version is None else version
    return ['-c', '16'] if version is not None and version < (2, 3) else []


def build_jf_index(fasta, k, out_jf, threads=10, size='64G', canonical=True, only_kmers_in=None):
    """
    Args:
        fasta (str): input FASTA
        k (int): k-mer length
        out_jf (str): output .jf
        threads (int): threads
        size (str): hash size
        canonical (bool): count canonical k-mers (-C: a k-mer and its
            reverse complement together, i.e. both strands); False counts
            the k-mers as written on the FASTA's forward strand, as
            OligoMiner's and PaintSHOP's dictionaries do
        only_kmers_in (str): a FASTA whose k-mers are the only ones counted
            (``jellyfish count --if``: one pass over ``fasta``, an index of
            the size of that file; k-mers of the file that ``fasta`` lacks
            get 0, and k-mers outside it are not counted, so they query as 0)
    """
    cmd = [
        'jellyfish', 'count',
        '-m', str(k),
        '-s', size,
        '-t', str(threads),
    ] + jellyfish_counter_args() + (['-C'] if canonical else []) + (['--if', shlex.quote(str(only_kmers_in))] if only_kmers_in else []) + [
        '-o', shlex.quote(str(out_jf)),
        shlex.quote(str(fasta))
    ]
    cmd = " ".join(cmd)
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)
    return out_jf


def merge_jf_indices(jf_list, out_jf):
    """
    Merge Jellyfish indices.
    Args:
        jf_list (list[str]): list of .jf files
        out_jf (str): merged .jf
    """
    cmd = ['jellyfish', 'merge', '-o', out_jf] + jf_list
    cmd = " ".join(cmd)
    log.info(f"Call cmd: {cmd}")
    subp.check_call(cmd, shell=True)
    return out_jf
