"""Laboratory geometry check. No study-area input, output or calibration.

Hodge, Buechel & Kenmare (2022), DOI 10.5281/zenodo.6798180, CC BY 4.0.
Read the two original archives as data only. Never execute the MATLAB files.
"""

import argparse
import hashlib
import io
import math
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

from goldflow.particles.storage import RockPocket

HERE = Path(__file__).resolve().parent
SUMMARY = HERE / "rock_pivots.csv"
FIT = HERE / "rock_lift.csv"
ANGLES = "fd21db68024d10083b851b384d1054a43fd6723193eedbb25739e6f8a384f6b5"
MODEL = "63390b75509d202de95a3ccfe314eafd85021cb1525606095d9d42261d5b54bf"
# The labels refer to sieve classes. These measured b axes are from Part 1 §2.2.
AXES_MM = {8: 12.0, 11: 13.8, 16: 16.9, 32: 20.0}


def verified(path, digest):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Unexpected source archive: {path}")
    return ZipFile(io.BytesIO(data))


def model_comparison(calculated):
    """Fit parameterisation 1 along the ribs only, predict its cross-rib output."""
    rows = []
    for size in AXES_MM:
        train = calculated["R1_rot", size]
        test = calculated["R1", size]
        # The lift and drag coefficients are common for this size and case.
        # Regress 1 / tau = a cot(phi) + b with the published, rounded stresses.
        a, b = np.polyfit(1 / np.tan(np.radians(train[:, 0])), 1 / train[:, 2], 1)
        predicted = 1 / (a / np.tan(np.radians(test[:, 0])) + b)
        relative = np.abs(predicted / test[:, 2] - 1)
        rows.append(
            {
                "class_mm": size,
                "train_along_n": len(train),
                "test_across_n": len(test),
                "a_per_pa": a,
                "b_per_pa": b,
                "inferred_lift_drag_ratio": b / a,
                "test_max_relative_error": relative.max(),
            }
        )
    return pd.DataFrame(rows)


def extract(measurements, calculations):
    """Summarize paired orientations of the same ribbed surface with no alluvial cover."""
    rows = []
    calculated = {}
    with verified(measurements, ANGLES) as lab, verified(calculations, MODEL) as model:
        for surface in ("R1", "R1_rot"):
            raw = lab.read(f"pivot angle data/{surface}_pivot_data.m").decode("ascii")
            for size, axis in AXES_MM.items():
                # One numeric matrix per repeat. Exclude missing placements only.
                parts = re.findall(rf"\.s{size}\(:,:,\d\)\s*=\s*\[([^\]]+)\]", raw)
                grid = np.array([np.loadtxt(io.StringIO(part)) for part in parts])
                if grid.shape != (3, 9, 9):
                    raise ValueError("Expected three 9 by 9 measurement matrices")
                x = grid[np.isfinite(grid)]
                name = f"entrainment modelling data/model_output_{surface}_0_{size}mm.txt"
                with model.open(name) as source:
                    table = np.loadtxt(source, delimiter=",")
                # Model rows are in a different order. Check the entire angle multiset.
                np.testing.assert_array_equal(np.sort(x), np.sort(table[:, 0]))
                # The summary retains all finite readings. Restrict the fitted
                # comparison to the domain of the single-pivot approximation.
                calculated[surface, size] = table[(0 < table[:, 0]) & (table[:, 0] < 90)]
                p10, median, p90 = np.percentile(x, [10, 50, 90])
                rows.append(
                    dict(
                        surface=surface,
                        class_mm=size,
                        b_axis_mm=axis,
                        cells_n=np.isfinite(grid).any(axis=0).sum(),
                        readings_n=x.size,
                        readings_at_least_90_deg_n=(x >= 90).sum(),
                        measured_p10_deg=p10,
                        measured_median_deg=median,
                        measured_p90_deg=p90,
                        **{f"model_{k}_median_pa": np.median(table[:, k + 1]) for k in (1, 2, 3)},
                    )
                )
    return pd.DataFrame(rows), model_comparison(calculated)


def check(frame, fit):
    """Verify only the angular multiplier, independently from any slot geometry."""
    pairs = frame.set_index(["surface", "class_mm"])
    if not pairs.index.is_unique or len(pairs) != 8:
        raise ValueError("Require two orientations and four distinct size classes")
    across = pairs.loc["R1"]
    along = pairs.loc["R1_rot"]
    lift = fit.set_index("class_mm")
    np.testing.assert_array_equal(lift.index, list(AXES_MM))
    np.testing.assert_allclose(lift.inferred_lift_drag_ratio, lift.b_per_pa / lift.a_per_pa)
    if not lift.test_max_relative_error.between(0, 6e-5).all():
        raise ValueError("Unexpected mismatch to the archived constant-roughness model")
    for group, count in ((across, lift.test_across_n), (along, lift.train_along_n)):
        np.testing.assert_array_equal(count, group.readings_n - group.readings_at_least_90_deg_n)
    for part in (across, along):
        np.testing.assert_array_equal(part.index, list(AXES_MM))
        np.testing.assert_array_equal(part.b_axis_mm, list(AXES_MM.values()))
        np.testing.assert_array_equal(part.cells_n * 3, part.readings_n)
    ratios = []
    for size in AXES_MM:
        a, b = across.loc[size], along.loc[size]
        # Unit fixtures. The multiplier uses only angle and lift, no slot dimensions.
        fixture = {
            "reach": 0,
            "opening_fraction": 1,
            "aperture_m": 1,
            "depth_m": 1,
            "shear_fraction": 1,
            "mantle_m": 0,
            "pivot_deg": a.measured_median_deg,
            "reference_pivot_deg": b.measured_median_deg,
            "evidence": "Tilt-table comparison only. Unit geometry unused. DOI 10.5281/zenodo.6798180",
        }
        check_slot = RockPocket(**fixture)
        with_lift = RockPocket(
            **fixture, lift_drag_ratio=lift.loc[size, "inferred_lift_drag_ratio"]
        )
        u, v = map(math.radians, (a.measured_median_deg, b.measured_median_deg))
        expected = math.sin(u) * math.cos(v) / (math.cos(u) * math.sin(v))
        np.testing.assert_allclose(check_slot.resistance, expected, rtol=1e-12)
        ratios.append(
            [
                size,
                check_slot.resistance,
                with_lift.resistance,
                *[a[f"model_{k}_median_pa"] / b[f"model_{k}_median_pa"] for k in (1, 2, 3)],
            ]
        )
    columns = ["class_mm", "no_lift", "with_lift", "model_1", "model_2", "model_3"]
    result = pd.DataFrame(ratios, columns=columns)
    np.testing.assert_allclose(result.with_lift, result.model_1, rtol=6e-5)
    if not (result.iloc[:, 1:] > 1).all().all():
        raise ValueError("Recheck the orientation of R1 and the measured data")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archives", type=Path, nargs=2, metavar=("ANGLES_ZIP", "MODEL_ZIP"))
    parser.add_argument("--write", action="store_true", help="Replace the summary after extraction")
    args = parser.parse_args()
    if args.write and not args.archives:
        parser.error("--write requires both original archives")
    if args.archives:
        summary, fit = extract(*args.archives)
        check(summary, fit)
        for path, raw in ((SUMMARY, summary), (FIT, fit)):
            if args.write:
                raw.to_csv(path, index=False, float_format="%.12g", lineterminator="\n")
            pd.testing.assert_frame_equal(raw, pd.read_csv(path), check_dtype=False, atol=1e-10)
    panel, fit = pd.read_csv(SUMMARY), pd.read_csv(FIT)
    print(f"{panel.readings_n.sum()} measured tilt angles, cross-rib / along-rib ratios")
    print(check(panel, fit).round(4).to_string(index=False))
