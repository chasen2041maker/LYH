"""Check reconstructed P2 animal-level intensities against their summary and tests."""
from pathlib import Path
import csv
import math
import numpy as np
from scipy import stats

folder = Path(__file__).resolve().parents[1] / "data" / "P2"


def rows(stem):
    with (folder / ("P2_" + stem + ".csv")).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def close(x, y):
    if not math.isclose(float(x), float(y), rel_tol=1e-7, abs_tol=1e-7):
        raise ValueError((x, y))


animals = rows("animals")
assert len(animals) == len({r["specimen"] for r in animals}) == 23
assert sum(int(r["CD8_difference"]) != 0 for r in animals) == 5
assert min(int(r["CD8"]) for r in animals) == 24
summary = {(r["marker"], r["group"]): r for r in rows("summary")}
tests = {(r["marker"], r["group_A"], r["group_B"]): r for r in rows("tests")}
image = rows("image_check")
assert len(summary) == 18 and len(tests) == 12 and len(image) == 69
for label, field in [("GZMB", "GZMB"), ("IFN-γ", "IFNg"), ("TNF-α", "TNFa")]:
    values = {}
    for group in ["N", "S", "SF", "D", "F", "P"]:
        x = sorted(float(r[field]) for r in animals if r["group"] == group)
        values[group] = x
        r = summary[label, group]
        assert len(x) == int(r["n"]) == (3 if group == "D" else 4)
        close(np.mean(x), r["mean_MdFI_au"])
        close(stats.sem(x), r["SEM_au"])
        points = [p for p in image if p["marker"] == label and p["group"] == group]
        assert sorted(float(p["MdFI_au"]) for p in points) == x
        assert all(abs(float(p["residual_px"])) < 1 for p in points)
    raw = {}
    for a, b in [("N", "D"), ("S", "SF"), ("D", "F"), ("D", "P")]:
        r = tests[label, a, b]
        assert (len(values[a]), len(values[b])) == (int(r["n_A"]), int(r["n_B"]))
        p = stats.ttest_ind(values[a], values[b], equal_var=False).pvalue
        close(p, r["p_Welch"])
        raw[a, b] = p
    adjusted = 0
    for i, ((a, b), p) in enumerate(sorted(raw.items(), key=lambda z: z[1])):
        adjusted = min(1, max(adjusted, p * (4-i)))
        close(adjusted, tests[label, a, b]["p_Holm"])
print("PASS: 23 animals, 69 P2 intensities, 18 summaries and 12 tests.")
