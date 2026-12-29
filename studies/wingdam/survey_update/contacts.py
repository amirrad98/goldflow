"""Integrate the gap rule over the measured-class proxy, separate from arrival rates."""

from functools import lru_cache

import numpy as np
import pandas as pd
from paired import OUT, ZONES, scenario
from scipy.integrate import quad

from goldflow.particles.storage import pore_fraction


@lru_cache(None)
def integrals(d, lower, upper):
    """Probability of passage and unnormalised first moment of entry depth in one layer."""
    if lower is None:
        return 0.0, 0.0
    threshold = d / (2 / np.sqrt(3) - 1)
    if threshold >= upper:
        return 0.0, 0.0
    if lower == upper:
        p = float(pore_fraction(d, lower))
        return p, p * np.sqrt(2 / 3) * lower
    interval = np.log(upper / lower)

    def integral(moment):
        def kernel(x):
            host = np.exp(x)
            return pore_fraction(d, host) * (np.sqrt(2 / 3) * host) ** moment

        value, error = quad(kernel, np.log(max(lower, threshold)), np.log(upper), epsabs=1e-12)
        if error / interval > 1e-8:
            raise ArithmeticError("Imprecise contact integral")
        return value / interval

    return integral(0), integral(1)


def contact_model(case):
    exp, _ = scenario(case)
    e = exp.stations
    cfg = exp.bed
    assert not cfg.pockets and not cfg.require_stable_gravel and cfg.layers == 1
    for nominal in exp.base.particles.diameters_mm:
        d = nominal * 0.001
        if cfg.texture is None:
            p = pore_fraction(d, np.array(cfg.host_d50_m))
            h = p * np.sqrt(2 / 3) * cfg.host_d50_m
        else:
            matrix = [integrals(d, c.lower_m, c.upper_m) for c in cfg.texture.classes]
            p, h = (np.asarray(cfg.texture.fractions) @ matrix).T
        p = p * cfg.open_fraction
        h = h * cfg.open_fraction
        # The theoretical point-grain ceiling follows from three 60-degree sectors.
        assert np.all(p >= 0) and p.max() <= 1 - np.pi / (2 * np.sqrt(3)) + 1e-13
        for z in ZONES:
            low, high = e[-1] * np.array([z - 1, z]) / 20
            w = np.clip(np.minimum(e[1:], high) - np.maximum(e[:-1], low), 0, None)
            np.testing.assert_allclose(w.sum(), high - low)
            mean = np.average(p, weights=w)
            yield {
                "case": case,
                "zone": z,
                "diameter_mm": nominal,
                "min_host_mm": nominal / (2 / np.sqrt(3) - 1),
                "one_contact_pct": 100 * mean,
                "entry_depth_given_entry_mm": 1000 * np.average(h, weights=w) / mean
                if mean > 0
                else np.nan,
            }


def summary():
    cases = [
        "original",
        "interpolate",
        "mixture4",
        "mixture2",
        "combined",
        "omit_59503",
        "fines",
        "mobile",
        "closed",
    ]
    data = pd.DataFrame(r for case in cases for r in contact_model(case))
    np.testing.assert_allclose(
        data.query("case=='fines'").one_contact_pct, data.query("case=='mobile'").one_contact_pct
    )
    out = OUT / "observations"
    out.mkdir(exist_ok=True, parents=True)
    data.to_csv(out / "contact.csv", index=False, float_format="%.12g")
    print(data.query("case=='combined'").round(3).to_string(index=False))


if __name__ == "__main__":
    summary()
