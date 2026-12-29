"""Sampling of heterogeneous gravel at actual bed contacts, in SI units."""

from typing import Self

import numpy as np
import pandas as pd
from pydantic import Field, PositiveFloat, model_validator

from goldflow.core.config import Model


class SurfaceClass(Model):
    """Column of fractional contact weights. Omit both sizes for a closed surface."""

    fraction_column: str = Field(pattern=r"\S")
    lower_m: PositiveFloat | None = None
    upper_m: PositiveFloat | None = None

    @model_validator(mode="after")
    def interval(self) -> Self:
        if (self.lower_m is None) != (self.upper_m is None):
            raise ValueError("Supply both class limits or neither for a closed patch")
        if self.lower_m is not None and self.lower_m > self.upper_m:
            raise ValueError("Lower size exceeds upper size")
        return self


class ContactTexture(Model):
    """Probabilities for independent patches, one row per reach."""

    classes: tuple[SurfaceClass, ...] = Field(min_length=1)
    fractions: tuple[tuple[float, ...], ...] = Field(min_length=1)

    @model_validator(mode="after")
    def valid(self) -> Self:
        names = [c.fraction_column for c in self.classes]
        if len(set(names)) != len(names):
            raise ValueError("Duplicate surface class")
        if any(len(row) != len(names) for row in self.fractions):
            raise ValueError("Provide a fraction per surface class")
        f = np.asarray(self.fractions)
        if np.any(f < 0) or np.any(f > 1) or not np.allclose(f.sum(axis=1), 1, atol=1e-9, rtol=0):
            raise ValueError("Contact fractions must be in [0, 1] and sum to one per reach")
        return self

    @classmethod
    def read(cls, table: pd.DataFrame, classes: tuple[SurfaceClass, ...]) -> Self:
        names = [c.fraction_column for c in classes]
        if not set(names) <= set(table):
            raise ValueError("Missing surface fractions in host profile")
        return cls(classes=classes, fractions=table[names].to_numpy(dtype=float).tolist())


class PatchSampler:
    """Inverse CDF for specified class probabilities and log-uniform within each class."""

    def __init__(self, texture: ContactTexture, size: int, reaches=None):
        self.weights = np.asarray(texture.fractions)
        self.cdf = self.weights.cumsum(axis=1)
        # Normalise tiny rounding errors without giving a zero last class any weight.
        self.weights = self.weights / self.cdf[:, -1:]
        self.cdf = self.cdf / self.cdf[:, -1:]
        self.reach = np.arange(size) if reaches is None else np.asarray(reaches)
        if (
            self.reach.shape != (size,)
            or self.reach.dtype.kind not in "iu"
            or self.reach.min() < 0
            or self.reach.max() >= len(self.weights)
            or (reaches is None and len(self.weights) != size)
        ):
            raise ValueError("Texture must correspond to the ordered reaches")
        self.lower = np.array([k.lower_m or 0.0 for k in texture.classes])
        self.log_span = np.array(
            [
                np.log(k.upper_m / k.lower_m) if k.lower_m is not None else 0.0
                for k in texture.classes
            ]
        )

    def sample(self, cells, u):
        """Return the host diameter at each contact, with zero for a closed patch."""
        u = np.asarray(u)
        cells = np.asarray(cells)
        if u.shape != cells.shape or u.ndim != 1 or not np.all((u >= 0) & (u < 1)):
            raise ValueError("One uniform draw in [0,1) is required per contact")
        if not u.size:
            return np.empty(0, dtype=float)
        if cells.dtype.kind not in "iu" or cells.min() < 0 or cells.max() >= self.reach.size:
            raise ValueError("Expected integer indices on the contact grid")
        r = self.reach[cells]
        j = (u[:, None] >= self.cdf[r]).sum(axis=1)
        # Only positive-weight classes can be selected for u in [0, 1).
        f = 1 - (self.cdf[r, j] - u) / self.weights[r, j]
        return self.lower[j] * np.exp(self.log_span[j] * np.clip(f, 0, 1))
