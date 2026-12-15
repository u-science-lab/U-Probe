"""Protocols whose targets are all literal sequences run without a genome unless something reads one."""
import copy
import json
import random

import pytest
import yaml
from click.testing import CliRunner

from uprobe.core.api import UProbeAPI, genome_requirements
from uprobe.core.cli import _validate_and_normalize_protocol, cli
from uprobe.core.validate import validate_protocol

_RNG = random.Random(11)
SEQUENCE = ''.join(_RNG.choice('ACGT') for _ in range(300))


def literal_protocol(**changes):
    protocol = {
        'name': 'literal', 'targets': [{'SEQ1': SEQUENCE}], 'encoding': {},
        'extracts': {'target_region': {'source': 'mRNA', 'length': 30, 'step': 5}},
        'probes': {'probe': {'template': '{binding}', 'parts': {'binding': {'expr': 'rc(target_region)'}}}},
        'attributes': {'target_gc': {'target': 'target_region', 'type': 'gc_content'},
                       'target_tm': {'target': 'target_region', 'type': 'annealing_temperature'}},
        'post_process': {'filters': {'target_gc': {'condition': 'target_gc >= 0.2 & target_gc <= 0.8'}},
                         'remove_overlap': {'location_interval': 0}},
        'summary': {'report_name': '', 'attributes': ['target_gc']},
    }
    protocol.update(changes)
    return protocol


MAPPED = {'target': 'target_region', 'type': 'mapped_genes', 'aligner': 'bowtie2'}


def test_what_needs_a_genome():
    assert genome_requirements(literal_protocol()) == []
    assert 'SEQ2' not in ' '.join(genome_requirements(literal_protocol(targets=[{'SEQ2': SEQUENCE}, 'GAPDH'])))
    assert 'GAPDH' in genome_requirements(literal_protocol(targets=[{'SEQ2': SEQUENCE}, 'GAPDH']))[0]
    attributes = {'off': MAPPED, 'k': {'target': 'target_region', 'type': 'kmer_count', 'aligner': 'jellyfish'},
                  'sites': {'target': 'target_region', 'type': 'mapped_sites', 'aligner': 'bowtie2'}}
    reasons = genome_requirements(literal_protocol(attributes=attributes))
    assert len(reasons) == 3 and all(name in ' '.join(reasons) for name in attributes)
    # Left out, the attributes are generated, with an off-target search.
    assert genome_requirements(literal_protocol(attributes=None))


@pytest.mark.parametrize('genome,genomes', [
    (None, {}),                                   # no genome at all
    ('toy', {}),                                  # named but not configured
    ('toy', {'toy': {}}),                         # configured without fasta, gtf, align_index
    ('toy', {'toy': {'fasta': 'missing.fa', 'gtf': 'missing.gtf'}}),
])
def test_literal_sequences_run_without_a_genome(tmp_path, monkeypatch, genome, genomes):
    monkeypatch.chdir(tmp_path)
    protocol = literal_protocol()
    if genome:
        protocol['genome'] = genome
    api = UProbeAPI(protocol, genomes, tmp_path / 'out')
    final = api.run_workflow()
    assert len(final) > 3 and api.summary['status'] == 'ok'
    assert set(final['target']) == {'SEQ1'}


def test_gene_target_without_genome_is_a_clear_error(tmp_path):
    protocol = literal_protocol(targets=[{'SEQ1': SEQUENCE}, 'GAPDH'])
    with pytest.raises(ValueError, match='GAPDH.*need|need.*GAPDH'):
        UProbeAPI(copy.deepcopy(protocol), {}, tmp_path)
    with pytest.raises(ValueError, match='genome'):
        _validate_and_normalize_protocol(copy.deepcopy(protocol))


def test_genome_attribute_without_genome_is_a_clear_error(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    protocol = literal_protocol()
    protocol['attributes']['off_targets'] = MAPPED
    with pytest.raises(ValueError, match="attributes.off_targets \\(mapped_genes\\)"):
        UProbeAPI(copy.deepcopy(protocol), {}, tmp_path)
    # Objects built without a genome (the web server) fail with the same explanation, not a KeyError.
    api = UProbeAPI(copy.deepcopy(protocol), {}, tmp_path, require_genome=False)
    with pytest.raises(ValueError, match="attributes.off_targets \\(mapped_genes\\)"):
        api.run_workflow()
    assert 'off_targets' in api.summary['error'] and 'genome' in api.summary['error']


def test_generated_attributes_without_genome_are_a_clear_error(tmp_path):
    protocol = literal_protocol()
    del protocol['attributes'], protocol['post_process'], protocol['summary']
    with pytest.raises(ValueError, match='attributes.*genome|genome.*attributes'):
        UProbeAPI(protocol, {}, tmp_path)


def test_validate_accepts_literal_protocol_without_genome():
    protocol = literal_protocol()
    for genomes in (None, {}, {'toy': {}}):
        findings = validate_protocol(copy.deepcopy(protocol), genomes)
        assert not [f for f in findings if f.severity == 'error'], [f.message for f in findings]
    named = literal_protocol(genome='toy')
    findings = validate_protocol(named, {'toy': {}})
    assert not [f for f in findings if f.severity == 'error'], [f.message for f in findings]
    needing = literal_protocol(targets=['GAPDH'])
    assert any(f.path == 'genome' and f.severity == 'error' for f in validate_protocol(needing))


def test_cli_run_without_genomes_option(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    path = tmp_path / 'protocol.yaml'
    path.write_text(yaml.safe_dump(literal_protocol()))
    result = CliRunner().invoke(cli, ['run', '-p', str(path), '-o', str(tmp_path / 'out')])
    assert result.exit_code == 0, result.output
    summary = json.loads((tmp_path / 'out' / 'summary.json').read_text())
    assert summary['status'] == 'ok' and summary['counts']['final_probes'] > 3

    protocol = literal_protocol(targets=['GAPDH'])
    path.write_text(yaml.safe_dump(protocol))
    result = CliRunner().invoke(cli, ['run', '-p', str(path), '-o', str(tmp_path / 'out2')])
    assert result.exit_code != 0
    assert 'genome' in json.loads((tmp_path / 'out2' / 'summary.json').read_text())['error']
