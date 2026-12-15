"""Where the indexes of a genomes.yaml entry live.

By default next to the entry's FASTA: <aligner>_genome/<stem>, <aligner>_transcript/<stem>,
jf_genome/ and transcript.fa. Two optional keys of the entry move them::

    index_dir: /fast/disk/indexes/hg38      # the folders above go here instead of next to the FASTA
    indexes:                                # an index that already exists: its prefix, as given to bowtie
      bowtie_transcript: /data/gencode/bowtie/transcripts

``indexes`` keys are <aligner>_<kind>, with kind genome or transcript. An index listed there is
used as it is and never built; a listed index that does not exist is an error.
"""
from pathlib import Path

KINDS = ('genome', 'transcript')
# Attribute types that search the genome or its transcriptome.
GENOME_ATTRIBUTE_TYPES = ('mapped_sites', 'mapped_genes', 'n_mapped_genes', 'kmer_count')


def genome_requirements(protocol: dict) -> list:
    """What in ``protocol`` reads the genome (FASTA, GTF or an index); empty if nothing does.

    Targets given by name or region are extracted from the genome; mapped_sites,
    mapped_genes and kmer_count attributes search it, and so do the attributes
    generated when ``attributes`` is left out. A protocol whose targets are all
    literal sequences and that has none of these runs without a genome entry.
    """
    reasons = []
    targets = protocol.get('targets') if isinstance(protocol, dict) else None
    named = []
    for item in targets if isinstance(targets, list) else [targets] if isinstance(targets, dict) else []:
        for name, sequence in (item.items() if isinstance(item, dict) else [(item, None)]):
            if not (sequence and isinstance(sequence, str)):
                named.append(str(name))
    if named:
        shown = ', '.join(named[:5]) + (f', ... ({len(named)} in all)' if len(named) > 5 else '')
        reasons.append(f'target(s) {shown} are extracted from the genome (a literal sequence, name: SEQUENCE, '
                       'is not)')
    attributes = protocol.get('attributes') if isinstance(protocol, dict) else None
    if not attributes:
        reasons.append('`attributes` is left out, and the generated attributes search the genome for off-targets '
                       '(define attributes that do not, e.g. gc_content and annealing_temperature)')
    for name, attr in (attributes.items() if isinstance(attributes, dict) else []):
        kind = str(attr.get('type', '')).lower() if isinstance(attr, dict) else ''
        if kind in GENOME_ATTRIBUTE_TYPES:
            reasons.append(f'attributes.{name} ({kind}) searches the genome')
    return reasons


def missing_genome_message(protocol: dict, problem: str) -> str:
    """The error for a protocol that needs a genome it does not have; ``problem`` says what is wrong."""
    return (f"{problem}, but the protocol needs a genome: {'; '.join(genome_requirements(protocol))}. "
            "Set `genome` to an entry of the genome configuration (genomes.yaml) with fasta, gtf and align_index.")


def index_root(genome: dict) -> Path:
    """The directory holding the derived folders and transcript.fa of the entry."""
    if genome.get('index_dir'):
        return Path(str(genome['index_dir']))
    return Path(str(genome['fasta'])).parent


def pointed_index(genome: dict, aligner: str, kind: str):
    """The prefix of an existing index listed under ``indexes``, or None."""
    value = (genome.get('indexes') or {}).get(f'{aligner}_{kind}')
    return Path(str(value)) if value else None


def index_prefix(genome: dict, aligner: str, kind: str) -> Path:
    """The prefix of the ``kind`` index of ``aligner`` (genome or transcript)."""
    return pointed_index(genome, aligner, kind) or \
        index_root(genome) / f'{aligner}_{kind}' / Path(str(genome['fasta'])).stem
