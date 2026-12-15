import json
import os
import re
from pathlib import Path
from .aligner import (
    build_bowtie2_index, build_bowtie_index, build_blast_db, build_jf_index, build_mmseqs_index
)
from uprobe.core.gen.fun import extract_trans_seqs
from uprobe.core.utils import get_logger

log = get_logger(__name__)

_BOWTIE2_SMALL_SUFFIXES = (
    ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"
)
_BOWTIE2_LARGE_SUFFIXES = tuple(suffix + "l" for suffix in _BOWTIE2_SMALL_SUFFIXES)
_BOWTIE_SMALL_SUFFIXES = (
    ".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt"
)
_BOWTIE_LARGE_SUFFIXES = tuple(suffix + "l" for suffix in _BOWTIE_SMALL_SUFFIXES)
_BLAST_SUFFIXES = (".nin", ".nhr", ".nsq")
# mmseqs createdb writes <prefix>, <prefix>_h and their .dbtype/.index; createindex adds <prefix>.idx*.
_MMSEQS_SUFFIXES = ("", ".dbtype", ".index", "_h", "_h.dbtype", "_h.index", ".idx", ".idx.dbtype", ".idx.index")


def _blast_index_exists(index_prefix: Path) -> bool:
    return all(Path(str(index_prefix) + suffix).is_file()
               and Path(str(index_prefix) + suffix).stat().st_size > 0
               for suffix in _BLAST_SUFFIXES)


def _bowtie2_index_exists(index_prefix: Path) -> bool:
    """Return True for either a complete .bt2 or .bt2l index."""
    prefix = str(index_prefix)
    return (
        all(Path(prefix + suffix).is_file() and Path(prefix + suffix).stat().st_size > 0
            for suffix in _BOWTIE2_SMALL_SUFFIXES)
        or all(Path(prefix + suffix).is_file() and Path(prefix + suffix).stat().st_size > 0
               for suffix in _BOWTIE2_LARGE_SUFFIXES)
    )


def _bowtie_index_exists(index_prefix: Path) -> bool:
    """Return True for either a complete .ebwt or .ebwtl (Bowtie 1) index."""
    prefix = str(index_prefix)
    return any(
        all(Path(prefix + suffix).is_file() and Path(prefix + suffix).stat().st_size > 0
            for suffix in suffixes)
        for suffixes in (_BOWTIE_SMALL_SUFFIXES, _BOWTIE_LARGE_SUFFIXES)
    )


def _mmseqs_index_exists(index_prefix: Path) -> bool:
    return all(Path(str(index_prefix) + suffix).is_file()
               and Path(str(index_prefix) + suffix).stat().st_size > 0
               for suffix in _MMSEQS_SUFFIXES)


_GENOME_INDEX_EXISTS = {
    "bowtie2": _bowtie2_index_exists,
    "blast": _blast_index_exists,
    "mmseqs": _mmseqs_index_exists,
}
_TRANSCRIPT_INDEX_EXISTS = {
    "bowtie2": _bowtie2_index_exists,
    "bowtie": _bowtie_index_exists,
    "blast": _blast_index_exists,
}
# Bowtie 1 only serves mapped_genes (aligner: bowtie), which searches the
# transcriptome, so it gets no genome index.
_TRANSCRIPT_ONLY = ("bowtie",)


_SIZE_UNITS = {'': 1, 'k': 10 ** 3, 'M': 10 ** 6, 'G': 10 ** 9, 'T': 10 ** 12}
JELLYFISH_MIN_HASH = 10 ** 6


def jellyfish_hash_size(size, fasta_bytes: int) -> str:
    """The ``jellyfish count -s`` to use for a FASTA of ``fasta_bytes``: ``size``, at most the size of the file.

    ``-s`` is the initial size of the hash, allocated at once: Jellyfish doubles a hash that
    fills up, so a size too small costs time, not counts, while a size above the number
    of k-mers only costs memory. A FASTA holds fewer k-mers than bytes, so a larger ``size``
    (the default 1G took 7.6 GB for the 35-mers of a 20-kb genome) is cut to the file size,
    with a floor of 1M entries. The counts are the same whatever the size.
    """
    match = re.fullmatch(r'(\d+)([kMGT]?)', str(size).strip())
    if not match:
        return str(size)
    requested = int(match[1]) * _SIZE_UNITS[match[2]]
    limit = max(int(fasta_bytes), JELLYFISH_MIN_HASH)
    return str(size) if requested <= limit else str(limit)


def jellyfish_index(fasta: Path, kmer_len: int, threads: int = 10, size: str = '1G',
                    canonical: bool = True, directory: Path = None) -> Path:
    """The Jellyfish index of the genome's k-mers of length ``kmer_len``, built if missing.

    One index per k, jf_genome/<stem>.k<kmer_len>.jf next to the FASTA, so a
    kmer_count attribute with another kmer_len builds (or reuses) the index of
    its own k. The jf_genome/<stem>.jf of older versions, which was used for
    every k, is reused only when its header records the same k.

    These indexes count canonical k-mers (both strands). ``canonical=False``
    gives the stranded index jf_genome/<stem>.k<kmer_len>.stranded.jf, which
    counts the k-mers as written on the FASTA's forward strand (kmer_count
    with strand: sense or antisense).
    """
    directory = Path(directory) if directory else fasta.parent / 'jf_genome'
    path = directory / f'{fasta.stem}.k{kmer_len}{"" if canonical else ".stranded"}.jf'
    if path.is_file() and path.stat().st_size > 0:
        return path
    legacy = directory / f'{fasta.stem}.jf'
    if canonical and legacy.is_file() and jellyfish_kmer_len(legacy) == kmer_len:
        log.info(f"Using the Jellyfish index {legacy} ({kmer_len}-mers)")
        return legacy
    directory.mkdir(parents=True, exist_ok=True)
    kind = "" if canonical else "forward-strand "
    log.info(f"Building the Jellyfish index of {kind}{kmer_len}-mers: {path}")
    # Build under a temporary name: an interrupted build must not leave an index to reuse.
    temporary = path.with_name(f'.{path.name}.{os.getpid()}.tmp')
    try:
        if fasta.is_file():
            size = jellyfish_hash_size(size, fasta.stat().st_size)
        build_jf_index(str(fasta), kmer_len, str(temporary), threads, size, canonical=canonical)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def jellyfish_kmer_len(path: Path):
    """The k of a Jellyfish file, from the JSON header it starts with (key_len = 2k bits); None if unknown."""
    try:
        with open(path, 'rb') as handle:
            head = handle.read(1 << 20).decode('latin-1')
        header, _ = json.JSONDecoder().raw_decode(head[head.index('{'):])
        return int(header['key_len']) // 2
    except (OSError, ValueError, KeyError, TypeError):
        return None


def transcript_fasta(fasta: Path, outdir: Path, root: Path = None) -> Path:
    """The transcript.fa a transcriptome index in ``outdir`` is built from.

    It lies next to the genome FASTA (in ``root``, the entry's index_dir, when
    given) or in ``outdir``; when neither exists, the path there, where it is
    extracted.
    """
    candidates = ((Path(root) if root else fasta.parent) / "transcript.fa", outdir / "transcript.fa")
    return next((p for p in candidates if p.is_file() and p.stat().st_size > 0), candidates[0])


def build_transcripts_index(gtf: Path,
                             fasta: Path,
                             outdir: Path,
                             threads: int = 10,
                             aligner: str = "bowtie2",
                             root: Path = None
                            ) -> str:
    if aligner not in _TRANSCRIPT_INDEX_EXISTS:
        raise ValueError(f"Unsupported transcript aligner: {aligner}")
    expected_dir = f"{aligner}_transcript"
    if outdir.name in {f"{name}_transcript" for name in _TRANSCRIPT_INDEX_EXISTS} and outdir.name != expected_dir:
        raise ValueError(f"{aligner} transcript index must use {expected_dir}, got {outdir}")
    outdir.mkdir(parents=True, exist_ok=True)
    index_prefix = outdir / fasta.stem
    index_exists = _TRANSCRIPT_INDEX_EXISTS[aligner]
    if index_exists(index_prefix):
        return str(index_prefix)
    trans_fasta_path = transcript_fasta(fasta, outdir, root)
    if not trans_fasta_path.is_file() or trans_fasta_path.stat().st_size == 0:
        extract_trans_seqs(gtf, fasta, trans_fasta_path)
    if not trans_fasta_path.is_file() or trans_fasta_path.stat().st_size == 0:
        raise ValueError(f"Transcript FASTA is empty or missing: {trans_fasta_path}")
    if aligner == "bowtie2":
        build_bowtie2_index(trans_fasta_path, index_prefix, threads)
    elif aligner == "bowtie":
        build_bowtie_index(trans_fasta_path, index_prefix, threads)
    else:
        build_blast_db(trans_fasta_path, index_prefix, title=f"{fasta.stem}_transcript")
    if not index_exists(index_prefix):
        raise RuntimeError(f"Incomplete {aligner} transcript index: {index_prefix}")
    return str(index_prefix)

def indexes_used(protocol: dict) -> dict:
    """The aligner indexes a protocol's attributes search: {'genome': set, 'transcript': set}.

    mapped_genes searches the transcriptome index of its aligner and mapped_sites
    the genome index; kmer_count builds its Jellyfish index itself when first used.
    """
    used = {'genome': set(), 'transcript': set()}
    for attr in (protocol.get('attributes') or {}).values():
        if not isinstance(attr, dict) or not attr.get('aligner'):
            continue
        kind = str(attr.get('type', '')).lower()
        if kind == 'mapped_genes':
            used['transcript'].add(attr['aligner'])
        elif kind == 'mapped_sites':
            used['genome'].add(attr['aligner'])
    return used


def build_genome(genome: dict,
                 threads: int = 10,
                 used: dict = None,
                 ) -> dict:
    """Build the genome's indexes listed in its align_index.

    With ``used`` (see indexes_used), only those the protocol's attributes
    search: an RNA design that aligns to the transcriptome does not build the
    Bowtie2 genome index, which takes far longer. Without it, every index of
    align_index (``uprobe build-index --all``, ``genome fetch --build-index``).
    An index is skipped only when all of its files exist, so a build that was
    interrupted (leaving the <aligner>_genome folder behind) is redone.
    """
    fasta_path = Path(genome['fasta'])
    prefix = fasta_path.stem
    # Where the derived folders live: the entry's index_dir, else next to the FASTA (genome_paths.index_root).
    root = Path(str(genome['index_dir'])) if genome.get('index_dir') else fasta_path.parent
    # No align_index: nothing to build; an attribute that searches an index names what it needs.
    aligner_index: list = genome.get('align_index') or []
    for aligner in aligner_index:
        if aligner in _TRANSCRIPT_ONLY:
            continue
        if aligner not in _GENOME_INDEX_EXISTS:
            raise NotImplementedError(f"aligner {aligner} is not implemented")
        if used is not None and aligner not in used['genome']:
            log.info(f"Not building the {aligner} genome index: no attribute of the protocol searches it "
                     "(uprobe build-index --all builds every index of align_index)")
            continue
        pointed = (genome.get('indexes') or {}).get(f"{aligner}_genome")  # genome_paths.pointed_index
        index_dir = Path(str(pointed)) if pointed else root / f"{aligner}_genome" / prefix
        if _GENOME_INDEX_EXISTS[aligner](index_dir):
            log.info(f"index already exists: {index_dir}")
            continue
        if pointed:
            raise ValueError(f"indexes.{aligner}_genome points to {pointed}, where no complete {aligner} index "
                             "exists; fix the prefix or remove the entry so that U-Probe builds one")
        log.info(f"index does not exist or is incomplete, building {aligner} index for {prefix}: {index_dir}")
        index_dir.parent.mkdir(parents=True, exist_ok=True)
        if aligner == "bowtie2":
            build_bowtie2_index(fasta_path, index_dir, threads)
        elif aligner == "blast":
            build_blast_db(fasta_path, index_dir, title=prefix)
        else:
            build_mmseqs_index(fasta_path, str(index_dir))
    for aligner in aligner_index:
        if aligner not in _TRANSCRIPT_INDEX_EXISTS:
            continue
        if used is not None and aligner not in used['transcript']:
            log.info(f"Not building the {aligner} transcriptome index: no attribute of the protocol searches it "
                     "(uprobe build-index --all builds every index of align_index)")
            continue
        pointed = (genome.get('indexes') or {}).get(f"{aligner}_transcript")
        if pointed:
            pointed = Path(str(pointed))
            if not _TRANSCRIPT_INDEX_EXISTS[aligner](pointed):
                raise ValueError(f"indexes.{aligner}_transcript points to {pointed}, where no complete {aligner} "
                                 "index exists; fix the prefix or remove the entry so that U-Probe builds one")
            # mapped_genes reads each hit's gene from the record name: check the names before any run uses them.
            from uprobe.core.offtarget import transcript_index_problem
            problem, note = transcript_index_problem(genome, aligner, pointed)
            if problem:
                raise ValueError(problem)
            if note:
                log.warning(note)
            log.info(f"Using the existing {aligner} transcriptome index {pointed}")
            continue
        tran_index_dir = root / f"{aligner}_transcript"
        build_transcripts_index(gtf=Path(genome['gtf']),
                                fasta=fasta_path,
                                outdir=tran_index_dir,
                                threads=threads,
                                aligner=aligner,
                                root=root)
    return genome
