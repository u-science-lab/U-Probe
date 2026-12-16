"""Jellyfish before 2.3 gets a wider counter (it under-counts with the default)."""
from uprobe.core.tools import aligner


def test_old_jellyfish_gets_a_16_bit_counter():
    assert aligner.jellyfish_counter_args((2, 2)) == ['-c', '16']
    assert aligner.jellyfish_counter_args((1, 1)) == ['-c', '16']


def test_current_jellyfish_keeps_the_default():
    assert aligner.jellyfish_counter_args((2, 3)) == []
    assert aligner.jellyfish_counter_args((3, 0)) == []


def test_the_option_reaches_the_command(monkeypatch):
    calls = []
    monkeypatch.setattr(aligner, 'jellyfish_version', lambda: (2, 2))
    monkeypatch.setattr(aligner.subp, 'check_call', lambda cmd, shell: calls.append(cmd))
    aligner.build_jf_index('ref.fa', 18, 'out.jf', threads=2, size='1M')
    assert ' -c 16 ' in calls[0]
    monkeypatch.setattr(aligner, 'jellyfish_version', lambda: (2, 3))
    aligner.build_jf_index('ref.fa', 18, 'out.jf', threads=2, size='1M')
    assert ' -c ' not in calls[1]
