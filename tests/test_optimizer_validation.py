import pytest

from uprobe.core import validate


@pytest.fixture
def protocol(monkeypatch):
    monkeypatch.setattr(validate.shutil, 'which', lambda name: name)
    return {
        'genome': 'hg38',
        'targets': ['Gene'],
        'encoding': {},
        'extracts': {'target_region': {'source': 'mRNA', 'length': 12, 'step': 12}},
        'probes': {
            'primary': {'template': '{binding}{anchor}', 'parts': {
                'binding': {'expr': 'rc(target_region)'}, 'anchor': {'expr': "'ACCT'"},
            }},
            'secondary': {'template': '{tail}', 'parts': {'tail': {'expr': "'AGGT'"}}},
        },
        'attributes': {'custom': {'type': 'length', 'target': 'primary'}},
        'post_process': {},
    }


def _errors(protocol):
    return {finding.path: finding.message for finding in validate.validate_protocol(protocol)
            if finding.severity == 'error'}


def test_optimizer_options_apply_with_named_parts_and_custom_properties(protocol):
    protocol['post_process'] = {
        'cross_hybridization': {
            'enabled': True, 'oligos': ['primary', 'secondary.tail'],
            'allowed_interactions': [{'parts': ['primary.anchor', 'secondary.tail'], 'scope': 'pool'}],
        },
        'homogeneity': {'number_desired': 10, 'Gene': {'number_desired': 8}, 'properties': {'custom': 1}},
        'isoform_coverage': {'enabled': True},
    }
    assert _errors(protocol) == {}


def test_disabled_and_placeholder_optimizers_do_not_require_blastn(protocol, monkeypatch):
    monkeypatch.setattr(validate.shutil, 'which', lambda _: None)
    protocol['post_process'] = {
        'cross_hybridization': {'enabled': False},
        'homogeneity': {},
        'isoform_coverage': {'min_probes_per_isoform': None},
    }
    assert validate.optimizer_config_errors(protocol) == []
    protocol['post_process']['cross_hybridization'] = {'enabled': True}
    findings = validate.optimizer_config_errors(protocol)
    assert findings[0][0] == ('post_process', 'cross_hybridization', 'aligner')
    assert 'BLASTN' in findings[0][1]


def test_wrong_scopes_parts_unknown_options_and_exclusive_selectors(protocol):
    protocol['post_process'] = {
        'cross_hybridization': {'oligos': ['primary.unknown'], 'allowed_interactions': [
            {'parts': ['primary.anchor', 'secondary.tail'], 'scope': 'global', 'also': True},
        ]},
        'homogeneity': {'Gene': {'number_desired': 0, 'spelling': 1}, 'properties': {'custom': 1}},
        'equal_space': {'number_desired': 3},
        'isoform_coverage': {'min_probes_per_isoform': 0, 'unknown': 4},
    }
    paths = _errors(protocol)
    assert set(paths) == {
        'post_process.cross_hybridization.oligos[0]',
        'post_process.cross_hybridization.allowed_interactions[0].scope',
        'post_process.cross_hybridization.allowed_interactions[0].also',
        'post_process.homogeneity',
        'post_process.homogeneity.Gene.spelling',
        'post_process.homogeneity.Gene.number_desired',
        'post_process.isoform_coverage.unknown',
        'post_process.isoform_coverage.min_probes_per_isoform',
    }


def test_homogeneity_columns_are_known_and_numeric(protocol):
    protocol['post_process']['homogeneity'] = {'properties': {'custom': 1, 'primray': 1, 'primary': 1}}
    assert set(_errors(protocol)) == {
        'post_process.homogeneity.properties.primray', 'post_process.homogeneity.properties.primary',
    }


def test_numbered_units_only_allow_the_evaluator(protocol):
    protocol['probes']['numbered'] = {'expr': "encoding[target]['readouts'][probe_index % 2]"}
    protocol['post_process'] = {
        'cross_hybridization': {'enabled': True},
        'homogeneity': {'properties': {'custom': 1}},
        'isoform_coverage': {'enabled': True},
    }
    findings = validate.optimizer_config_errors(protocol)
    assert {path for path, _ in findings} == {
        ('post_process', 'cross_hybridization'), ('post_process', 'homogeneity'),
    }
    assert all('probe_index' in message for _, message in findings)
