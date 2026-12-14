"""Select complete functional units with the smallest property dispersion."""

from collections.abc import Mapping
from numbers import Integral, Real

import numpy as np
import pandas as pd

from ._optimizer_units import collapse_units, oligo_columns
from .equal_space import number_desired


def _property_weights(df: pd.DataFrame, properties) -> tuple:
    if not isinstance(properties, Mapping) or not properties:
        raise ValueError("properties must map attribute columns to weights")
    names = list(properties)
    weights = list(properties.values())
    if any(not isinstance(name, str) or name not in df for name in names):
        raise ValueError("properties contains an unknown attribute column")
    if any(
        isinstance(weight, bool) or not isinstance(weight, Real)
        or not np.isfinite(weight) or weight < 0
        for weight in weights
    ) or not any(weights):
        raise ValueError("property weights must be finite, nonnegative and not all zero")

    for name in names:
        dtype = df[name].dtype
        if not pd.api.types.is_numeric_dtype(dtype) or dtype.kind not in "iuf":
            raise ValueError(f"attribute {name!r} must be numeric")
        if not np.isfinite(df[name].to_numpy(dtype=float, na_value=np.nan)).all():
            raise ValueError(f"attribute {name!r} must contain only finite values")

    normalized = np.asarray(weights, dtype=float) / max(weights)
    return names, normalized / normalized.sum()


def _normalize(values: np.ndarray, method: str) -> np.ndarray:
    if method == "none":
        return values
    # Scaling before centering avoids overflow for large finite values.
    bound = np.max(np.abs(values), axis=0)
    scaled = np.divide(values, bound, out=np.zeros_like(values), where=bound != 0)
    if method == "minmax":
        center = scaled.min(axis=0)
        spread = scaled.max(axis=0) - center
    else:
        center = scaled.mean(axis=0)
        spread = scaled.std(axis=0)
    return np.divide(scaled - center, spread, out=np.zeros_like(values), where=spread != 0)


def _prefix_moments(block: np.ndarray) -> tuple:
    """Mean relative to the first entry and centered sum of squares per prefix."""
    offsets = block - block[0]
    count = np.arange(1, len(block) + 1)
    means = np.cumsum(offsets) / count
    updates = (offsets[1:] - means[:-1]) ** 2 * (count[:-1] / count[1:])
    return means, np.r_[0.0, np.cumsum(updates)]


def _best_window(values: np.ndarray, size: int) -> np.ndarray:
    if size == 1:
        return np.array([0])
    order = np.argsort(values, kind="stable")
    sorted_values = values[order]
    best_index = 0
    best_m2 = np.inf
    for start in range(0, len(values) - size + 1, size):
        block = sorted_values[start:start + size]
        right = sorted_values[start + size:start + 2 * size - 1]
        suffix_mean, suffix_m2 = _prefix_moments(block[::-1])
        scores = np.empty(len(right) + 1)
        scores[0] = suffix_m2[-1]
        if len(right):
            # A crossing window joins one suffix and one prefix. Their
            # within-group moments and between-group mean gap add directly.
            prefix_mean, prefix_m2 = _prefix_moments(right)
            right_count = np.arange(1, len(right) + 1)
            left_count = size - right_count
            gap = (right[0] - block[-1]) + prefix_mean - suffix_mean[left_count - 1]
            scores[1:] = (
                suffix_m2[left_count - 1] + prefix_m2
                + gap ** 2 * (left_count * right_count / size)
            )
        index = int(np.argmin(scores))
        if scores[index] < best_m2:
            best_index, best_m2 = start + index, scores[index]
    return order[best_index:best_index + size]


def _loss(values: np.ndarray) -> float:
    if len(values) < 2:
        return 0.0
    return float(np.var(values - values[:1], axis=0).sum())


def _improve(
    values: np.ndarray, size: int, iterations: int, rng: np.random.Generator
) -> np.ndarray:
    order = rng.permutation(len(values))
    selected = order[:size]
    unselected = order[size:]
    loss = _loss(values[selected])
    for _ in range(iterations):
        if loss == 0:
            break
        mean = values[selected].mean(axis=0)
        outside = values[unselected]
        best_delta = 0.0
        best_swap = None
        for inside_index, row in enumerate(values[selected]):
            change = outside - row
            # Replacing x with y changes variance by
            # (2 (y-x) (x-mean) + (1-1/k) (y-x)^2) / k.
            delta = (
                change * (2 * (row - mean) + (1 - 1 / size) * change)
            ).sum(axis=1) / size
            outside_index = int(np.argmin(delta))
            if delta[outside_index] < best_delta:
                best_delta = delta[outside_index]
                best_swap = inside_index, outside_index
        if best_swap is None:
            break
        inside_index, outside_index = best_swap
        previous = selected[inside_index]
        selected[inside_index] = unselected[outside_index]
        proposed_loss = _loss(values[selected])
        if proposed_loss >= loss:
            selected[inside_index] = previous
            break
        unselected[outside_index] = previous
        loss = proposed_loss
    return selected


def _statistics(values: np.ndarray, *, input_pool=False) -> dict:
    if not len(values):
        return dict.fromkeys(("mean", "std", "variance", "min", "max"))
    scale = float(np.max(np.abs(values))) or 1.0
    scaled = values / scale
    mean = float(scaled.mean()) * scale
    std = float(scaled.std()) * scale
    variance = std * std
    if not np.isfinite(variance):
        if not input_pool:
            raise ValueError("selected attribute variance exceeds the representable range")
        variance = None  # An extreme input must not invalidate a valid selection.
    return dict(mean=mean, std=std, variance=variance,
                min=float(values.min()), max=float(values.max()))


def homogeneity(
    df: pd.DataFrame, config: Mapping, *, protocol: Mapping = None
) -> tuple:
    """Select units per target and return the input columns and per-target reports.

    Protocol probe names identify the physical oligo columns of a complete
    unit. With one effective property the search is exact. Multiple effective
    properties use seeded local exchange and may reach a local minimum.
    """
    if not isinstance(config, Mapping):
        raise ValueError("homogeneity configuration must be a mapping")
    if "target" not in df or df["target"].isna().any():
        raise ValueError("homogeneity requires a populated target column")
    names, weights = _property_weights(df, config.get("properties"))
    normalization = config.get("normalization", "minmax")
    iterations = config.get("n_iterations", 1000)
    seed = config.get("random_seed")
    if normalization not in ("minmax", "zscore", "none"):
        raise ValueError("normalization must be minmax, zscore or none")
    if isinstance(iterations, bool) or not isinstance(iterations, Integral) or iterations < 0:
        raise ValueError("n_iterations must be a nonnegative integer")
    if seed is not None and (isinstance(seed, bool) or not isinstance(seed, Integral) or seed < 0):
        raise ValueError("random_seed must be a nonnegative integer")

    units = collapse_units(df, oligo_columns(df, protocol))
    active = weights > 0
    rng = np.random.default_rng(seed)
    selected_rows = []
    report = {}
    for target, positions in units.groupby("target", sort=False, observed=True).indices.items():
        pool = units.iloc[positions]
        requested = number_desired(dict(config), target)
        if requested is None:
            requested = len(pool)
        if isinstance(requested, bool) or not isinstance(requested, Integral) or requested < 0:
            raise ValueError(f"number_desired for {target!r} must be a nonnegative integer")
        size = min(requested, len(pool))
        raw = pool[names].to_numpy(dtype=float)
        values = _normalize(raw[:, active], normalization) * np.sqrt(weights[active])
        if size == len(pool) or size == 0:
            selection = np.arange(size)
        elif active.sum() == 1:
            selection = _best_window(values[:, 0], size)
        else:
            selection = _improve(values, size, iterations, rng)
        selected_rows.extend(positions[selection])
        loss = _loss(values[selection]) if size else None
        if loss is not None and not np.isfinite(loss):
            raise ValueError("homogeneity loss exceeds the representable range")
        report[str(target)] = {
            "input_units": len(pool),
            "requested_units": int(requested),
            "output_units": int(size),
            "shortfall": int(requested - size),
            "normalization": normalization,
            "properties": names,
            "weights": dict(zip(names, map(float, weights))),
            "loss": loss,
            "input_attribute_statistics": {
                name: _statistics(raw[:, index], input_pool=True) for index, name in enumerate(names)
            },
            "attribute_statistics": {
                name: _statistics(raw[selection, index]) for index, name in enumerate(names)
            },
        }
    return units.iloc[sorted(selected_rows)].copy(), report
