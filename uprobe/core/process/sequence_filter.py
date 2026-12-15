"""Configurable exclusions on any generated sequence column.

The patterns are Python regular expressions (``re``, case-insensitive), searched in every
candidate. Python's engine backtracks: a pattern with a repeated group that can match in
many ways, such as ``(A*)*C``, takes time exponential in the length of a run it fails on
(about 1 s on 24 A's, doubling per base), so a protocol with such a pattern appears to
hang. There is no time limit; write runs as ``A{5,}`` or ``A+`` instead of nested repeats.
"""
import re


def apply_sequence_filter(df, config):
    target = config.get('target')
    if not isinstance(target, str) or not target:
        raise ValueError('Sequence filter requires a target column')
    column = target if target in df.columns else target.replace(':', '.')
    if column not in df.columns:
        raise ValueError(f'Sequence filter target column is missing: {target}')
    patterns = config.get('exclude_patterns')
    if not isinstance(patterns, list) or not patterns or any(
        not isinstance(p, str) or not p for p in patterns
    ):
        raise ValueError('Sequence filter requires non-empty exclude_patterns')
    try:
        compiled = [re.compile(p, re.IGNORECASE) for p in patterns]
    except re.error as exc:
        raise ValueError(f'Invalid sequence exclusion pattern: {exc}') from exc
    # Unavailable or empty sequences cannot pass a sequence requirement.
    valid = df[column].map(lambda s: isinstance(s, str) and bool(s.strip()))
    sequences = df[column].where(valid, '').str.strip()
    for pattern in compiled:
        valid &= ~sequences.str.contains(pattern, na=False)
    return df.loc[valid]


def sequence_filter_description(config):
    patterns = ', '.join(config.get('exclude_patterns', []))
    return f"{config.get('target', '')}: exclude {patterns} (case insensitive)"
