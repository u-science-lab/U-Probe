"""Functional candidate identity and metadata shared by pool optimizers."""

import pandas as pd

from .oligo_sites import N_SITES, SITES, _names, _site, sites_by_oligo


def oligo_columns(df, protocol):
    """Get physical oligo columns, or the legacy single-window identity."""
    if protocol is not None:
        probes = protocol.get("probes")
        if not isinstance(probes, dict) or not probes:
            raise ValueError("protocol.probes must name the physical oligos")
        columns = list(probes)
        missing = [column for column in columns if column not in df]
        if missing:
            raise ValueError(f"Missing physical oligo columns: {missing}")
        return columns
    if "target_region" in df:
        return ["target_region", "layout_id"] if "layout_id" in df else ["target_region"]
    if "probe" in df:
        return ["probe"]
    raise ValueError("Provide protocol.probes or a target_region or probe column")


def collapse_units(df, oligo_columns):
    """Keep the first ranked row per target and complete named oligo tuple."""
    work = df.reset_index(drop=True)
    if not oligo_columns or "target" not in work:
        raise ValueError("Functional unit identity requires target and oligo columns")
    keys = ["target", *oligo_columns]
    if work[keys].isna().any().any():
        raise ValueError("Functional unit identity cannot contain missing values")
    ids = work.groupby(keys, sort=False).ngroup()
    representative = ~ids.duplicated()
    result = work.loc[representative].copy()
    repeated = ids.duplicated(keep=False)
    if not repeated.any():
        result.index = df.index
        return result

    duplicates = work.loc[repeated]
    duplicate_ids = ids.loc[repeated]
    starts = pd.Series(float("nan"), index=duplicates.index)
    ends = starts.copy()
    if "sub_region" in duplicates:
        bounds = duplicates["sub_region"].astype(str).str.extract(r"^(\d+)[-_](\d+)$")
        starts, ends = pd.to_numeric(bounds[0]), pd.to_numeric(bounds[1])
    for column, current in (("start", starts), ("end", ends)):
        if column in duplicates:
            current.update(pd.to_numeric(duplicates[column], errors="coerce"))
    if "target_start" in duplicates:
        target_starts = pd.to_numeric(duplicates["target_start"], errors="coerce")
        length = ends - starts + 1
        if "target_region" in duplicates:
            length = length.fillna(duplicates["target_region"].str.len())
        ends = (target_starts + length - 1).fillna(ends)
        starts = target_starts.fillna(starts)
    bounds = pd.DataFrame({"start": starts, "end": ends}).dropna()
    sites = {key: set(value) for key, value in
             sites_by_oligo(duplicate_ids.loc[bounds.index], bounds).items()}
    if SITES in duplicates:
        for key, value in zip(duplicate_ids, duplicates[SITES]):
            if isinstance(value, str) and value:
                sites.setdefault(key, set()).update(map(_site, value.split(";")))

    site_labels = {}
    keep_site_column = SITES in result
    for key, rows in duplicates.groupby(duplicate_ids, sort=False):
        first = rows.index[0]
        positions = sorted(sites.get(key, ()))
        if len(positions) > 1 or (positions and keep_site_column):
            result.at[first, N_SITES] = len(positions)
            site_labels[first] = ";".join(f"{start}-{end}" for start, end in positions)
        for column in ("transcript_name", "transcript_names"):
            if column not in rows:
                continue
            cell = rows[column].iat[0]
            names = list(dict.fromkeys(name for value in rows[column] for name in _names(value)))
            if names:
                result.at[first, column] = names if isinstance(cell, (list, tuple)) else ", ".join(names)
                if "n_trans" in result:
                    result.at[first, "n_trans"] = len(names)
    if site_labels:
        labels = result[SITES].astype(object) if keep_site_column else pd.Series(index=result.index, dtype=object)
        labels.update(pd.Series(site_labels, dtype=object))
        result[SITES] = labels
    result.index = df.index[representative.to_numpy()]
    return result
