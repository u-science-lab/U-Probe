import logging
import re
import time
import typing as T
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from .modifications import (ModificationError, check_modification_yaml_duplicates, normalize_modifications,
                            validate_probe_modifications, validate_dna_sequence)
from .sampling import normalize_sampling, iter_target_windows
from .layout import compile_layout, expand_layout_candidates, validate_layout_references
from .attributes import add_attributes
from .hybridization import describe_conditions, legacy_formula_warnings
from .gen.barcodes import quick_generate
from .gen.fun import (GTF_RUN_FIELDS, RNA_SOURCES, duplicate_gene_loci, gene_target_problems,
                      generate_target_seqs, read_gtf, select_transcripts, validate_targets)
from .gen.expression import PROBE_INDEX, probe_index_nodes
from .gen.probe import construct_probes
from .process import (OPTIMIZER_STEPS, STEP_ORDER, normalize_transcript_names, post_process, step_enabled,
                      validate_optimizer_settings)
from .process.equal_space import positions_along_target
from .process.isoform_coverage import isoform_coverage
from .process.provisional import probe_index_attributes, provisional_value_message, provisional_value_uses
from .report import generate_plot_report
from .report.html import save_html_report
from .report.formatting import prepare_result_table
from .report.excel import EXCEL_MAX_CELL_CHARS, EXCEL_MAX_ROWS, exceeds_excel_rows, save_xlsx
from .report.run_summary import SUMMARY_FILENAME, build_run_summary, save_tsv, write_run_summary

from .tools import build_genome, indexes_used
from .genome_paths import genome_requirements, missing_genome_message
from .utils import RepeatMask, fasta_lengths, get_logger, region_problem

log = get_logger(__name__)


def _file_stem(name) -> str:
    """The protocol name as the start of an output file name: anything but word characters,
    dots and hyphens (path separators included) becomes `_`, and leading dots are dropped."""
    return re.sub(r"[^\w.-]", "_", str(name)).lstrip(".") or "probes"


NOT_IN_GTF = 'not a gene_name in the GTF'


class InvalidTargetsError(ValueError):
    """Targets that cannot be extracted from the genome, in a run that does not skip them.

    Gene targets missing from the annotation and, with ``reasons`` ({target: reason}), genes
    and regions the FASTA cannot give: a sequence it lacks, coordinates past its end, a
    region that is not chrom:start-end.
    """

    def __init__(self, targets, reasons=None):
        self.targets = list(targets)
        self.reasons = dict(reasons or {})
        remedy = ("Fix them, or pass --continue-invalid (Python API: continue_on_invalid_targets=True) to skip "
                  "them and design the other targets.")
        if not self.reasons:
            super().__init__(
                f"{len(self.targets)} target(s) not found in the genome annotation: {', '.join(self.targets)}. "
                "Targets are matched against the GTF gene_name, case-sensitively (uprobe validate --check-targets "
                f"suggests the closest names). {remedy}")
        else:
            listed = '; '.join(f"{target} ({self.reasons.get(target, NOT_IN_GTF)})" for target in self.targets)
            super().__init__(f"{len(self.targets)} invalid target(s): {listed}. {remedy}")


class UProbeAPI:
    def __init__(
        self,
        protocol_config: T.Union[Path, dict],
        genomes_config: T.Union[Path, dict],
        output_dir: Path,
        require_genome: bool = True
    ):

        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.protocol = self._load_config(protocol_config)
        validate_probe_modifications(self.protocol.get('probes', {}))
        self.genomes = self._load_config(genomes_config)
        if require_genome:
            self.genome = self._validate_and_get_genome()
        else:
            self.genome = None
        self._generate_html = True 
        self._include_plots = True 
        self._embed_plots = True  
        self._csv_filename = None
        # The GTF parsed once for target validation and extraction (see _gtf_table).
        self._gtf = None

    def _annotate_modifications(self, df: pd.DataFrame) -> pd.DataFrame:
        """Validate built DNA and attach chemistry without changing sequence columns."""
        validate_probe_modifications(self.protocol.get('probes', {}))
        for name, config in self.protocol.get('probes', {}).items():
            declared = bool(config.get('modifications'))
            if name not in df:
                if declared and not df.empty:
                    raise ModificationError(('probes', name, 'modifications'), 'generated probe sequence is missing')
                continue
            records = []
            for sequence in df[name]:
                if declared or isinstance(sequence, str):
                    validate_dna_sequence(sequence, ('probes', name, 'template'))
                if declared:
                    records.append(normalize_modifications(config['modifications'], name, len(sequence)))
            if 'modifications' in config and config['modifications']:
                df[f'{name}.modifications'] = records
        return df

    def _gtf_table(self) -> pd.DataFrame:
        """The genome's GTF, parsed once: target validation and extraction share it.

        Parsing the human Ensembl GTF takes about 23 s; the workflow drops the
        table once the windows are extracted.
        """
        if getattr(self, '_gtf', None) is None:  # also for objects made without __init__
            self._gtf = read_gtf(self.genome['gtf'], extract_fields=GTF_RUN_FIELDS)
        return self._gtf

    def _parse_targets(self) -> T.Tuple[T.List[str], T.Dict[str, str]]:
        """
        Parse targets into genome targets (names only) and direct targets (name: sequence).
        """
        targets = self.protocol.get("targets", [])
        genome_targets = []
        direct_targets = {}

        if isinstance(targets, dict):
            for name, seq in targets.items():
                if seq and isinstance(seq, str):
                    direct_targets[name] = seq
                else:
                    genome_targets.append(name)
        elif isinstance(targets, list):
            for item in targets:
                if isinstance(item, str):
                    genome_targets.append(item)
                elif isinstance(item, dict):
                    for name, seq in item.items():
                        if seq and isinstance(seq, str):
                            direct_targets[name] = seq
                        else:
                            genome_targets.append(name)
        genome_targets = list(dict.fromkeys(genome_targets))
        return genome_targets, direct_targets

    def _load_config(self, config: T.Union[Path, dict]) -> dict:
        if isinstance(config, Path):
            text = config.read_text(encoding="utf-8")
            check_modification_yaml_duplicates(text)
            return yaml.safe_load(text)
        return config

    def _validate_and_get_genome(self) -> dict:
        genome_name = self.protocol.get('genome')
        genomes = self.genomes if isinstance(self.genomes, dict) else {}
        if not genome_requirements(self.protocol):
            # Literal sequences and attributes computed from the sequences alone: nothing reads the
            # genome, so its entry may be missing or incomplete.
            entry = genomes.get(genome_name) if isinstance(genome_name, str) else None
            return entry if isinstance(entry, dict) else {}
        if not genome_name or genome_name not in genomes:
            raise ValueError(missing_genome_message(
                self.protocol, f"Genome '{genome_name}' not found in genomes configuration"))
        genome = genomes[genome_name]
        for key in ['fasta', 'gtf']:
            if key not in genome:
                raise ValueError(missing_genome_message(
                    self.protocol, f"'{key}' not specified for genome '{genome_name}'"))
            path = Path(genome[key])
            if not path.exists():
                raise IOError(f"Genome file not found: {path}")
        log.info(f"Using FASTA: {genome['fasta']} and GTF: {genome['gtf']}")
        return genome

    def build_genome_index(self, threads: int = 10, all_indexes: bool = False):
        """Build the indexes of the genome's align_index that the protocol's attributes search.

        ``all_indexes`` builds every index of align_index instead (``uprobe build-index --all``).
        """
        if not all_indexes and not genome_requirements(self.protocol):
            log.info("No genome index needed: the targets are literal sequences and no attribute searches the genome.")
            return
        if not self.genome:
            raise ValueError(missing_genome_message(self.protocol, "No genome is configured"))
        log.info("Building genome index...")
        if all_indexes:
            build_genome(self.genome, threads=threads)
        else:
            build_genome(self.genome, threads=threads, used=indexes_used(self.protocol))
        log.info("Genome index building completed.")

    def quick_generate_barcodes(self, num_barcodes: int, length: int, **kwargs) -> T.List[str]:
        log.info(f"Quick generating {num_barcodes} barcodes of length {length}...")
        barcodes = quick_generate(num_barcodes, length, **kwargs)
        log.info(f"Generated {len(barcodes)} barcodes.")
        return barcodes

    def validate_targets(self, continue_on_invalid: bool = False) -> bool:
        """Check the targets against the reference; keep only the valid ones in the protocol.

        Gene targets (source mRNA, exon, CDS, UTR) are looked up in the GTF by gene_name; their
        sequences must be in the FASTA and their features within them. Region targets
        (source genome) must read chrom:start-end, on a sequence of the FASTA and within it.
        An invalid target stops the run with InvalidTargetsError, unless
        ``continue_on_invalid`` (``uprobe run --continue-invalid``): then invalid targets are
        skipped and recorded in ``target_validation`` ({'valid', 'invalid', 'reasons'}).
        ``extracts.target_region.transcripts`` is checked against the valid gene targets
        (TranscriptSelectionError: a protocol error, which stops the run either way), and a
        gene_name that the GTF gives to several genes is reported (``duplicate_gene_names``).
        Returns False when no target remains.
        """
        genome_targets, direct_targets = self._parse_targets()

        if not genome_targets and not direct_targets:
            raise ValueError("No targets specified in the protocol.")

        log.info("Validating targets...")
        self._skip_failed_targets = continue_on_invalid
        self.duplicate_gene_names = {}
        region = (self.protocol.get('extracts') or {}).get('target_region') or {}
        source = region.get('source', 'genome')
        fasta = (self.genome or {}).get('fasta')
        valid_genome_targets = []
        invalid_list = []
        reasons = {}
        if genome_targets and not self.genome:
            raise ValueError(missing_genome_message(self.protocol, "No genome is configured"))
        if genome_targets and source == 'genome':
            lengths = fasta_lengths(fasta)
            reasons = {target: problem for target in genome_targets
                       for problem in [region_problem(target, lengths)] if problem}
            valid_genome_targets = [target for target in genome_targets if target not in reasons]
            invalid_list = [target for target in genome_targets if target in reasons]
        elif genome_targets:
            gtf_path = Path(self.genome['gtf'])
            _, valid_list, invalid_list = validate_targets(genome_targets, gtf_path, DTF_NAME_FIX=True,
                                                           df_gtf=self._gtf_table())
            if fasta and source in RNA_SOURCES:
                reasons = gene_target_problems(self._gtf_table(), valid_list, fasta)
            valid_genome_targets = [target for target in valid_list if target not in reasons]
            invalid_list = [target for target in genome_targets if target in invalid_list or target in reasons]
        self.target_validation = {'valid': valid_genome_targets + list(direct_targets), 'invalid': invalid_list,
                                  'reasons': reasons}
        if invalid_list and not continue_on_invalid:
            raise InvalidTargetsError(invalid_list, reasons)
        if invalid_list:
            listed = ', '.join(f"{target} ({reasons[target]})" if target in reasons else target
                               for target in invalid_list)
            what = "invalid target(s)" if reasons else "target(s) not found in the genome annotation"
            log.warning(f"Skipping {len(invalid_list)} {what} (--continue-invalid): {listed}")
        if valid_genome_targets and source in RNA_SOURCES:
            self._check_gene_targets(valid_genome_targets, region.get('transcripts', 'all'))

        # Reconstruct targets for protocol
        new_targets = []
        new_targets.extend(valid_genome_targets)
        for name, seq in direct_targets.items():
            new_targets.append({name: seq})
        self.protocol["targets"] = new_targets
        if not new_targets:
            log.error("No valid targets remaining after validation.")
            return False
        log.info(f"Target validation successful. Valid: {len(valid_genome_targets)} genome targets, {len(direct_targets)} custom sequences.")
        return True

    def _check_gene_targets(self, targets, transcripts) -> None:
        """Warn about gene names shared by several genes; raise TranscriptSelectionError for
        a transcripts option that does not fit the targets, before any index is built."""
        gtf = self._gtf_table()
        self.duplicate_gene_names = duplicate_gene_loci(gtf, targets)
        for target, loci in self.duplicate_gene_names.items():
            log.warning(f"{target}: the GTF gives this gene_name to {len(loci)} genes or loci, which are "
                        f"extracted together as one target: {'; '.join(loci)}")
        if transcripts != 'all' and 'transcript_id' in gtf.columns:
            selection_log = logging.getLogger('uprobe.core.gen.fun')
            level = selection_log.level
            selection_log.setLevel(logging.WARNING)  # the choices are logged when the windows are extracted
            try:
                select_transcripts(gtf, targets, transcripts)
            finally:
                selection_log.setLevel(level)

    def _skip_failed(self, failures: dict) -> None:
        """Record targets that could not be extracted as invalid (--continue-invalid) and drop them."""
        genome_targets, direct_targets = self._parse_targets()
        validation = getattr(self, 'target_validation', None) or {
            'valid': genome_targets + list(direct_targets), 'invalid': [], 'reasons': {}}
        validation['valid'] = [target for target in validation['valid'] if target not in failures]
        validation['invalid'] = list(validation['invalid']) + [t for t in failures if t not in validation['invalid']]
        validation['reasons'] = {**validation.get('reasons', {}), **failures}
        self.target_validation = validation
        self.protocol['targets'] = ([target for target in genome_targets if target not in failures]
                                    + [{name: seq} for name, seq in direct_targets.items()])

    def generate_target_seqs(self) -> pd.DataFrame:
        log.info("Generating target region sequences...")
        extract_params = self.protocol['extracts']['target_region']
        _, _, step = normalize_sampling(extract_params['length'], extract_params.get('step'), extract_params.get('overlap'))
        validate_layout_references(self.protocol)
        compiled = compile_layout(extract_params['layout'], extract_params['length']) if 'layout' in extract_params else None
        extraction_length = [min(compiled[1]), max(compiled[1])] if compiled else extract_params['length']
        genome_targets, direct_targets = self._parse_targets()
        dfs = []
        # Transcripts each gene target's windows came from (gen.fun.select_transcripts).
        self.transcripts_used = {}
        # 1. Process Genome Targets
        if genome_targets:
            log.info(f"Extracting {len(genome_targets)} targets from genome using source '{extract_params['source']}'...")
            # A missing or malformed mask file is a protocol error: it fails the run with its message.
            mask = (RepeatMask(extract_params['mask'])
                    if extract_params.get('mask') and extract_params['source'] == 'genome' else None)
            # A target that cannot be read fails the run with its name and reason
            # (TargetExtractionError); with --continue-invalid it is skipped as an invalid target.
            # Errors used to be logged and swallowed here, which dropped every gene / region target.
            failures = {} if getattr(self, '_skip_failed_targets', False) else None
            df_genome = generate_target_seqs(
                source=extract_params['source'],
                targets=genome_targets,
                fasta_path=self.genome['fasta'],
                gtf_path=self.genome['gtf'],
                min_length=extraction_length,
                step=step,
                transcripts=extract_params.get('transcripts', 'all'),
                masked=extract_params.get('masked', 'keep'),
                mask=mask,
                df_gtf=self._gtf_table() if extract_params['source'] in RNA_SOURCES else None,
                failures=failures,
            )
            if failures:
                self._skip_failed(failures)
            self.transcripts_used = {target: entry for target, entry in
                                     (df_genome.attrs.get('transcripts') or {}).items()
                                     if target not in (failures or {})}
            if not df_genome.empty:
                dfs.append(df_genome)
            else:
                log.warning("No sequences generated for genome targets.")
        # 2. Process Direct Targets
        if direct_targets:
            log.info(f"Processing {len(direct_targets)} custom sequence targets...")
            min_length = extraction_length
            data_list = []
            for target_name, seq in direct_targets.items():
                n = 1
                for i, end, tem in iter_target_windows(seq, min_length, step):
                    start = i + 1
                    probe_id = f"{target_name}_{n}"
                    n += 1
                    sub_region = f"{start}-{end}"
                    data_list.append([probe_id, target_name, sub_region, tem])
            
            df_direct = pd.DataFrame(data_list, columns=['probe_id', 'target', 'sub_region','target_region'])
            if not df_direct.empty:
                 df_direct['start'] = df_direct['sub_region'].apply(lambda x: int(x.split('-')[0]))
                 df_direct['end'] = df_direct['sub_region'].apply(lambda x: int(x.split('-')[1]))
                 # Add placeholders for genome-specific columns
                 df_direct['transcript_names'] = 'custom'
                 df_direct['n_trans'] = 1
                 df_direct['exon_name'] = '.' 
            if not df_direct.empty:
                dfs.append(df_direct)
            else:
                log.warning("No sequences generated from provided custom sequences (check length vs min_length).")

        if not dfs:
            log.error("No target sequences generated from any source.")
            return pd.DataFrame()
            
        df_final = pd.concat(dfs, ignore_index=True)
        if 'sub_region' not in df_final.columns or df_final['sub_region'].isnull().any():
            if 'start' in df_final.columns and 'end' in df_final.columns:
                mask = df_final['sub_region'].isna()
                df_final.loc[mask, 'sub_region'] = df_final.loc[mask].apply(
                    lambda row: f"{int(row['start'])}-{int(row['end'])}" if pd.notnull(row['start']) else None, 
                    axis=1
                )
        if 'target_start' in df_final.columns:
            # Direct sequences mixed with gene targets: positions along the sequence itself.
            for column in ('start', 'end'):
                df_final[f'target_{column}'] = df_final[f'target_{column}'].fillna(df_final[column]).astype(int)
        if compiled:
            df_final = expand_layout_candidates(df_final, compiled)
        log.info(f"Total generated target sequences: {len(df_final)}")
        return df_final

    def _probe_contexts(self, df: pd.DataFrame, probe_index) -> list:
        """The expression context of each row; ``probe_index`` gives each row's number."""
        parts = self.protocol.get('extracts', {}).get('target_region', {}).get('layout', {}).get('parts', {})
        return [
            {
                "target_region": row['target_region'],
                "target": row.get('target') or row.get('gene'),
                "encoding": self.protocol['encoding'],
                "target_parts": {name: row[f'target_parts.{name}'] for name in parts},
                PROBE_INDEX: int(index),
            }
            for index, (_, row) in zip(probe_index, df.iterrows())
        ]

    def construct_probes(self, df_targets: pd.DataFrame) -> pd.DataFrame:
        log.info("Constructing probes...")
        # Candidates are numbered per target in extraction order; the final
        # probes are renumbered along the target after post-processing.
        target = df_targets['target'] if 'target' in df_targets.columns else pd.Series('', index=df_targets.index)
        candidate_index = target.astype(str).groupby(target.astype(str).to_numpy()).cumcount().to_numpy()
        probe_df = construct_probes(self.protocol, self._probe_contexts(df_targets, candidate_index))
        probe_df = self._annotate_modifications(probe_df)
        if probe_df.empty:
            log.error("No probes were constructed. Check probe construction parameters.")
        else:
            log.info(f"Successfully generated {probe_df.shape[0]} initial probes.")
        return probe_df

    def post_process_probes(self, df_probes: pd.DataFrame, raw_csv: bool = False,
                            threads: int = 10, skip_target_validation: bool = False, *,
                            write_summary: bool = False) -> pd.DataFrame:
        """Add the attributes, post-process and save the tables.

        ``threads`` is used by the aligner and Jellyfish steps of attributes that
        set no ``threads`` of their own. Standalone callers can opt into the
        ordinary run summary when optimizer stages are enabled.
        """
        stages = self.protocol.get('post_process') or {}
        if not write_summary or not any(step_enabled(stages, name) for name in OPTIMIZER_STEPS):
            return self._post_process_probes(df_probes, raw_csv, threads)
        genome_targets, direct_targets = self._parse_targets()
        run = {'started': datetime.now().astimezone(), 'step': 'post_process',
               'requested_targets': genome_targets + list(direct_targets), 'combined': df_probes}
        try:
            result = self._post_process_probes(df_probes, raw_csv, threads)
        except Exception as error:
            run['error'] = error
            self._write_run_summary(run)
            raise
        self._add_post_process_results(run, result)
        self._write_run_summary(run)
        return result

    def _post_process_probes(self, df_probes: pd.DataFrame, raw_csv: bool, threads: int) -> pd.DataFrame:
        validate_optimizer_settings(self.protocol)
        df_probes = self._annotate_modifications(df_probes)
        self.no_filtered_probes = False
        self.raw_file = None
        self.output_files = {'xlsx': None, 'raw_xlsx': None, 'tsv': None, 'raw_tsv': None}
        # Tables that did not fit Excel (see _save_table), for summary.json.
        self.excel_limits = []
        log.info("Adding attributes to probes...")
        for line in describe_conditions(self.protocol):
            log.info(f"Hybridization conditions: {line}")
        for message in legacy_formula_warnings(self.protocol):
            log.warning(message)
        # Off-target statistics of mapped_genes attributes, for summary.json.
        self.off_target_report = {}
        if not self.genome and any('attributes.' in reason for reason in genome_requirements(self.protocol)):
            raise ValueError(missing_genome_message(self.protocol, "No genome is configured"))
        df_final = add_attributes(df_probes, self.protocol, self.genome or {}, self.off_target_report, threads)
        self._report_raw_data = df_final.copy(deep=True)
        time_str = time.strftime("%Y%m%d_%H%M%S")
        name = _file_stem(self.protocol.get("name", "probes"))
        self._csv_filename = f"{name}_{time_str}.xlsx"
        # Plain-text copy of the final table for scripts and agents.
        tsv_path = self.output_dir / f"{name}_{time_str}_probes.tsv"
        raw_path = self.output_dir / f"{name}_{time_str}_raw.xlsx"
        raw_tsv_path = self.output_dir / f"{name}_{time_str}_raw.tsv"
        if raw_csv:
            log.info(f"Saving raw results to {raw_path}")
            raw_xlsx, raw_tsv = self._save_table(df_final, raw_path, raw_tsv_path, 'raw')
            self.output_files.update(raw_xlsx=raw_xlsx, raw_tsv=raw_tsv)

        post_process_config = self.protocol.get('post_process') or {}
        provisional = provisional_value_uses(self.protocol)
        if provisional:
            log.warning(provisional_value_message(provisional))
        has_post_processing = any(step_enabled(post_process_config, name)
                                  for name in STEP_ORDER if name != 'isoform_coverage')
        
        if has_post_processing:
            log.info("Post-processing probes...")
            df_processed = post_process(df_final, self.protocol)
            
            if df_processed.empty:
                log.warning("No probes passed post-processing. Raw candidates are available for inspection only.")
                if self.output_files['raw_xlsx'] is None and self.output_files['raw_tsv'] is None:
                    raw_xlsx, raw_tsv = self._save_table(df_final, raw_path, raw_tsv_path, 'raw')
                    self.output_files.update(raw_xlsx=raw_xlsx, raw_tsv=raw_tsv)
                self.no_filtered_probes = True
                self.raw_file = self.output_files['raw_xlsx'] or self.output_files['raw_tsv']
                # Preserve column headers even if post_process returns a bare
                # empty DataFrame. Raw candidates are not passing probes.
                attrs = dict(df_processed.attrs)  # stages and off-target pool report
                df_processed = df_final.iloc[:0].copy()
                df_processed.attrs.update(attrs)
                self._evaluate_isoform_coverage(df_processed)
                # Do not leave a header-only result table (including on reruns).
                (self.output_dir / self._csv_filename).unlink(missing_ok=True)
                tsv_path.unlink(missing_ok=True)
                return df_processed
        else:
            log.info("No post-processing steps configured, using raw data as final result")
            df_processed = normalize_transcript_names(df_final)  # the final table's format, as post_process
        df_processed = self._number_final_probes(df_processed, threads)
        self._evaluate_isoform_coverage(df_processed)
        output_path = self.output_dir / self._csv_filename
        log.info(f"Saving {df_processed.shape[0]} probes to {output_path}")
        xlsx, tsv = self._save_table(df_processed, output_path, tsv_path, 'final')
        self.output_files.update(xlsx=xlsx, tsv=tsv)
        return df_processed

    def _evaluate_isoform_coverage(self, df: pd.DataFrame) -> None:
        post = self.protocol.get('post_process') or {}
        if not step_enabled(post, 'isoform_coverage'):
            return
        genome_targets, direct_targets = self._parse_targets()
        extract = (self.protocol.get('extracts') or {}).get('target_region') or {}
        transcripts, errors = {}, {}
        gtf = getattr(self, '_gtf', None)
        self._gtf = None
        if genome_targets and extract.get('source') in RNA_SOURCES:
            from .gen.evaluation_transcripts import load_evaluation_transcripts

            transcripts, errors = load_evaluation_transcripts(self.genome or {}, genome_targets, df_gtf=gtf)
        # Direct targets are not eligible even if no candidate row survived.
        protocol = {**self.protocol, 'targets': genome_targets + list(direct_targets)}
        report = isoform_coverage(df, post['isoform_coverage'], protocol=protocol,
                                  evaluation_transcripts=transcripts)
        report.update({target: {'status': 'insufficient_data', 'reason': reason}
                       for target, reason in errors.items()})
        report.update({target: {'status': 'not_applicable', 'reason': 'no transcript definition'}
                       for target in direct_targets})
        df.attrs['optimizer'] = {**df.attrs.get('optimizer', {}), 'isoform_coverage': report}

    def _number_final_probes(self, df: pd.DataFrame, threads: int = 10, skip_target_validation: bool = False) -> pd.DataFrame:
        """Rebuild the probes that read probe_index with the final probe numbers.

        The final probes of each target are numbered 0, 1, 2, ... along the
        target (by position, as equal_space orders them), written to the
        ``probe_index`` column, and every probe or part whose expression
        depends on it is rebuilt, so e.g. readouts rotated by
        ``probe_index % 4`` are balanced over the final set. Attributes of
        those probes and parts are recomputed, and with them the ``difference``
        attributes that read them and the automatic ``tm_diff``, which is
        computed from the final values of all the Tm attributes; filters and
        sorts saw the candidates' provisional numbers (process.provisional).
        """
        nodes = probe_index_nodes(self.protocol.get('probes'))
        if not nodes or df.empty:
            return df
        target = df['target'].astype(str) if 'target' in df.columns else pd.Series('', index=df.index)
        work = pd.DataFrame({'target': target.to_numpy(), 'position': positions_along_target(df).to_numpy(),
                             'row': np.arange(len(df))})
        work = work.sort_values(['target', 'position', 'row'], kind='stable')
        work['rank'] = work.groupby('target', sort=False).cumcount()
        ranks = work.sort_values('row', kind='stable')['rank'].to_numpy()
        probes = construct_probes(self.protocol, self._probe_contexts(df, ranks))
        df = df.copy()
        df[PROBE_INDEX] = ranks
        rebuilt = [name for name in probes.columns if name in nodes]
        for name in rebuilt:
            df[name] = probes[name].to_numpy()
        affected = [name for name in probe_index_attributes(self.protocol) if name != 'tm_diff']
        log.info(f"Numbered the final probes of each target along the target ({PROBE_INDEX} 0, 1, ...) and rebuilt "
                 f"{', '.join(rebuilt)}" + (f"; recomputed {', '.join(affected)}" if affected else ""))
        df = self._annotate_modifications(df)
        if affected:
            attrs = dict(df.attrs)
            df = add_attributes(df, self.protocol, self.genome, {}, threads, only=set(affected))
            df.attrs.update(attrs)
        return df

    def _save_table(self, df: pd.DataFrame, xlsx_path: Path, tsv_path: Path, kind: str):
        """Write a result table as .xlsx and, when needed, .tsv; return the names written (or None).

        ``kind`` is 'final' (its TSV is always written) or 'raw'. Excel never
        fails the run or loses data: a table longer than a worksheet is written
        as TSV only, and a cell longer than Excel allows is cut in the .xlsx with
        a marker naming the TSV, which keeps the full value.
        """
        with_tsv = kind == 'final'
        xlsx_name = None
        if exceeds_excel_rows(df):
            log.warning(f"The {kind} table has {len(df):,} rows, more than an Excel worksheet holds "
                        f"({EXCEL_MAX_ROWS - 1:,}); writing {tsv_path.name} instead of {xlsx_path.name}.")
            self.excel_limits.append({'table': kind, 'rows': len(df), 'xlsx': None, 'tsv': tsv_path.name})
            with_tsv = True
        else:
            truncated = save_xlsx(df, self.protocol, xlsx_path, full_table=tsv_path.name)
            xlsx_name = xlsx_path.name
            if truncated:
                log.warning(f"{sum(truncated.values())} cell(s) of {xlsx_name} hold more than Excel's "
                            f"{EXCEL_MAX_CELL_CHARS:,} characters ({', '.join(truncated)}); they are cut there and "
                            f"marked, and {tsv_path.name} keeps the full values.")
                self.excel_limits.append({'table': kind, 'rows': len(df), 'xlsx': xlsx_name, 'tsv': tsv_path.name,
                                          'truncated_cells': truncated})
                with_tsv = True
        if with_tsv:
            save_tsv(df, tsv_path)
        else:
            tsv_path.unlink(missing_ok=True)
        return xlsx_name, tsv_path.name if with_tsv else None

    def run_workflow(self, raw_csv: bool = False, continue_on_invalid_targets: bool = False,
                     threads: int = 10, skip_target_validation: bool = False) -> pd.DataFrame:
        """Run all steps and write summary.json, also after early exits and errors.

        ``threads`` is used to build the indexes and by every attribute that sets
        no ``threads`` of its own (alignments, Jellyfish).
        """
        run = {'started': datetime.now().astimezone(), 'step': 'normalize_protocol'}
        self.summary = None
        self.target_validation = None
        self.duplicate_gene_names = {}
        self._skip_failed_targets = continue_on_invalid_targets
        try:
            result = self._run_workflow(run, raw_csv, continue_on_invalid_targets, threads, skip_target_validation)
        except Exception as error:
            run['error'] = error
            self._write_run_summary(run)
            raise
        finally:
            self._gtf = None
        self._write_run_summary(run)
        return result

    def _run_workflow(self, run: dict, raw_csv: bool, continue_on_invalid_targets: bool, threads: int, skip_target_validation: bool = False) -> pd.DataFrame:
        log.info("--- Starting U-Probe Workflow ---")
        genome_targets, direct_targets = self._parse_targets()
        run['requested_targets'] = genome_targets + list(direct_targets)
        
        # Normalize protocol (inject attributes/post_process/summary defaults if missing)
        # This ensures DNA/RNA-specific attributes are auto-generated
        from uprobe.core.cli import _validate_and_normalize_protocol
        self.protocol = _validate_and_normalize_protocol(self.protocol, self.genome)
    
        # 1. Validate Targets (genes and regions), before the indexes are built: a misspelled
        # target stops the run at once, unless continue_on_invalid_targets skips it.
        run['step'] = 'validate_targets'
        if not skip_target_validation:
            if not self.validate_targets(continue_on_invalid=continue_on_invalid_targets):
                log.error("Workflow halted due to target validation failure.")
                run['status'] = 'no_valid_targets'
                return pd.DataFrame()
        # 2. Build Genome Index (if needed)
        run['step'] = 'build_index'
        self.build_genome_index(threads=threads)
        # 3. Generate Target Region Sequences
        run['step'] = 'extract_target_regions'
        df_targets = self.generate_target_seqs()
        assess_isoforms = step_enabled(self.protocol.get('post_process') or {}, 'isoform_coverage')
        if not assess_isoforms:
            self._gtf = None  # release the annotation before attribute computation
        run['targets'] = df_targets
        run['transcripts'] = self.transcripts_used
        if df_targets.empty:
            run['status'] = 'no_target_sequences'
            return self._empty_probe_result(run, assess_isoforms)
        # 4. Construct Probes
        run['step'] = 'construct_probes'
        df_probes = self.construct_probes(df_targets)
        if df_probes.empty:
            run['status'] = 'no_probes_constructed'
            return self._empty_probe_result(run, assess_isoforms)
        df_combined = pd.concat([df_targets.reset_index(drop=True), df_probes.reset_index(drop=True)], axis=1)
        run['combined'] = df_combined
        # Probes that failed to build are ''; stop if that is every candidate
        # (e.g. a blank encoding) instead of reporting empty probes.
        probe_names = [name for name in (self.protocol.get('probes') or {}) if name in df_probes.columns]
        if probe_names and not df_probes[probe_names].astype(str).ne('').all(axis=1).any():
            log.error("No probe could be built for any candidate. Check the probe expressions and encoding.")
            run['status'] = 'no_probes_constructed'
            return self._empty_probe_result(run, assess_isoforms)
        # 5. Post-process
        run['step'] = 'post_process'
        df_processed = self.post_process_probes(df_combined, raw_csv=raw_csv, threads=threads)
        self._add_post_process_results(run, df_processed)
        # 6. Generate Report (if configured)
        run['step'] = 'report'
        summary_config = self.protocol.get('summary', {})
        if summary_config.get('report_name'):
            log.info("Generating final report with summary statistics...")
            reports = self.generate_report(df_processed, 
                               include_plots=self._include_plots,
                               generate_html=self._generate_html,
                               embed_plots=self._embed_plots)
            # A name in output_dir like the tables; output_dir / name is relative for a relative -o.
            html = next(iter(reports.get('html_reports', [])), None)
            run['files']['html'] = Path(html).name if html else None
        log.info("--- U-Probe Workflow Completed ---")
        return df_processed

    def _empty_probe_result(self, run: dict, assess_isoforms: bool) -> pd.DataFrame:
        result = pd.DataFrame()
        if assess_isoforms:
            self._evaluate_isoform_coverage(result)
            run['final'] = result
        return result

    def _add_post_process_results(self, run: dict, result: pd.DataFrame) -> None:
        run.update(raw=self._report_raw_data, final=result, files=dict(self.output_files),
                   no_filtered_probes=self.no_filtered_probes, raw_file=self.raw_file,
                   off_targets=self.off_target_report, excel_limits=self.excel_limits)

    def _write_run_summary(self, run: dict) -> None:
        """Write summary.json; failing to summarize never fails the run itself."""
        run['finished'] = datetime.now().astimezone()
        run['target_validation'] = getattr(self, 'target_validation', None)
        run['duplicate_gene_names'] = getattr(self, 'duplicate_gene_names', None)
        genome = getattr(self, 'genome', None)
        run['genome_source'] = genome.get('source') if isinstance(genome, dict) else None
        try:
            self.summary = build_run_summary(self.protocol, run, self.output_dir)
            path = write_run_summary(self.summary, self.output_dir / SUMMARY_FILENAME)
            log.info(f"Run summary ({self.summary['status']}) saved to {path}")
        except Exception:
            log.exception("Failed to write run summary")

    def generate_report(self, df_processed: pd.DataFrame, include_plots: bool = True,
                        report_suffix: str = "", generate_html: bool = True,
                        embed_plots: bool = True) -> T.Dict[str, T.List[Path]]:
        """Generate one standalone report, including empty-result diagnostics."""
        if not generate_html:
            return {"html_reports": []}
        name = _file_stem(self.protocol.get("name", "probes"))
        time_str = time.strftime("%Y%m%d_%H%M%S")
        output_path = self.output_dir / f"{name}_report{report_suffix}_{time_str}.html"
        path = save_html_report(
            df_processed, self.protocol, output_path,
            csv_filename=getattr(self, "_csv_filename", None),
            raw_df=getattr(self, "_report_raw_data", None),
            raw_files=[(getattr(self, 'output_files', None) or {}).get(key) for key in ('raw_tsv', 'raw_xlsx')],
        )
        return {"html_reports": [path] if path else []}
