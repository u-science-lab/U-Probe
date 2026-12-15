"""Attributes whose value depends on probe_index, and the filters and sorts that read them.

The final probes are numbered after post-processing (api._number_final_probes);
until then a candidate carries a provisional number, its rank among the
candidates of its target in extraction order. An attribute of a probe or part
that reads probe_index therefore has a provisional value while the filters and
sorts run, and its final value only in the final table.
"""
from ..gen.expression import probe_index_nodes
from ..hybridization import comparable_tm_columns

WARNING_CODE = 'provisional_probe_index_values'


def probe_index_attributes(protocol: dict) -> list:
    """Names of the attribute columns that depend on probe_index, in protocol order.

    An attribute whose target is a probe or part that reads probe_index, a
    ``difference`` of such an attribute, and the automatic ``tm_diff`` when one
    of its Tm attributes is one.
    """
    attributes = protocol.get('attributes')
    if not isinstance(attributes, dict):
        return []
    nodes = probe_index_nodes(protocol.get('probes'))
    if not nodes:
        return []
    names = []
    for name, attr in attributes.items():
        if not isinstance(attr, dict):
            continue
        if str(attr.get('type', '')).lower() == 'difference':
            of = attr.get('of')
            if isinstance(of, list) and any(item in names for item in of):
                names.append(name)
        elif str(attr.get('target', '')).replace(':', '.') in nodes:
            names.append(name)
    try:
        tm_columns = comparable_tm_columns(protocol)
    except Exception:  # invalid hybridization settings are reported where they are validated
        tm_columns = []
    if any(name in names for name in tm_columns):
        names.append('tm_diff')
    return names


def provisional_value_uses(protocol: dict) -> dict:
    """The filters and sorts that read an attribute depending on probe_index.

    ``{'filters': {filter name: [columns]}, 'sorts': [columns]}``, with only
    the keys that have entries; empty when no filter or sort reads one.
    """
    from . import parse_condition

    dependent = set(probe_index_attributes(protocol))
    post = protocol.get('post_process')
    if not dependent or not isinstance(post, dict):
        return {}
    uses = {}
    filters = post.get('filters')
    for name, config in (filters.items() if isinstance(filters, dict) else []):
        conditions = config.get('condition') if isinstance(config, dict) else None
        columns = []
        for condition in conditions if isinstance(conditions, list) else [conditions]:
            try:
                parsed = parse_condition(condition) if isinstance(condition, str) else []
            except ValueError:
                continue
            columns += [column for column, _, _ in parsed if column in dependent and column not in columns]
        if columns:
            uses.setdefault('filters', {})[name] = columns
    sorts = post.get('sorts')
    if isinstance(sorts, dict):
        keys = [key for group in ('is_ascending', 'is_descending')
                for key in (sorts.get(group) if isinstance(sorts.get(group), list) else [])]
        columns = list(dict.fromkeys(key for key in keys if isinstance(key, str) and key in dependent))
        if columns:
            uses['sorts'] = columns
    return uses


def provisional_value_message(uses: dict) -> str:
    """One sentence naming the filters and sorts of ``uses`` (provisional_value_uses)."""
    parts = []
    if uses.get('filters'):
        parts.append('filter(s) ' + ', '.join(f"{name} ({', '.join(columns)})"
                                               for name, columns in uses['filters'].items()))
    if uses.get('sorts'):
        parts.append('sort key(s) ' + ', '.join(uses['sorts']))
    return (f"{' and '.join(parts)} read attributes that depend on probe_index: they were applied to provisional "
            "values (each candidate numbered in extraction order within its target); the final table holds the "
            "values recomputed with the final probe numbers, which the filters did not check.")
