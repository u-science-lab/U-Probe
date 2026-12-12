"""Load complete transcript denominators for isoform coverage evaluation."""

import pandas as pd
from pyfaidx import Fasta, FastaIndexingError

from .fun import GTF_RUN_FIELDS, extract_spliced, read_gtf


def load_evaluation_transcripts(
    genome: dict, targets, *, df_gtf: pd.DataFrame = None
) -> tuple[dict, dict]:
    """Return complete sequences and target-specific errors using the reference GTF and FASTA.

    Evaluate every annotated transcript of a gene as full, spliced 5'-to-3'
    RNA. Transcriptome-only references use their installed synthetic GTF and
    FASTA in the same way. A target with an unreadable or unannotated isoform
    is omitted entirely from the sequence mapping.
    """
    targets = list(dict.fromkeys(targets))
    if not targets:
        return {}, {}
    try:
        if df_gtf is None:
            df_gtf = read_gtf(genome['gtf'], extract_fields=GTF_RUN_FIELDS)
        reference_rows = df_gtf.loc[df_gtf['gene_name'].isin(targets)]
        fasta = Fasta(str(genome['fasta']), strict_bounds=True)
    except (KeyError, OSError, ValueError, FastaIndexingError):
        return {}, dict.fromkeys(targets, 'reference FASTA or transcript annotation is unavailable')

    transcripts, errors = {}, {}
    by_target = {target: rows for target, rows in reference_rows.groupby('gene_name', sort=False)}
    with fasta:
        for target in targets:
            rows = by_target.get(target)
            if rows is None:
                errors[target] = 'target has no reference transcript annotation'
                continue
            # Feature rows lacking IDs cannot be assigned to an isoform. Gene
            # records are expected to lack a transcript ID.
            features = rows.loc[rows['type'] != 'gene'].copy()
            ids = features['transcript_id'].astype('string')
            if features.empty or ids.isna().any() or ids.str.strip().isin(['', '.']).any():
                errors[target] = 'reference annotation has missing transcript IDs'
                continue
            sequences = {}
            for transcript, isoform in features.groupby('transcript_id', sort=False):
                exons = isoform.loc[isoform['type'] == 'exon']
                if exons.empty or not exons['strand'].isin(['+', '-']).all():
                    errors[target] = f'transcript {transcript} has missing or invalid exon annotation'
                    break
                if (exons[['start', 'end']].isna().any().any()
                        or (exons['start'] < 1).any() or (exons['end'] < exons['start']).any()):
                    errors[target] = f'transcript {transcript} has invalid exon coordinates'
                    break
                try:
                    _, segments = extract_spliced(isoform, fasta, target, 'mRNA')
                    sequence = ''.join(segment for _, segment in segments)
                except (OSError, LookupError, ValueError, FastaIndexingError):
                    errors[target] = f'transcript {transcript} is inconsistent with the reference FASTA or annotation'
                    break
                if not sequence:
                    errors[target] = f'transcript {transcript} has no reference sequence'
                    break
                sequences[transcript] = sequence
            else:
                transcripts[target] = sequences
    return transcripts, errors
