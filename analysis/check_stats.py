"""Read-only checks of the formal cohort tables. Python 3.10+, NumPy, SciPy >= 1.11.

Run python analysis/check_stats.py or supply --data PATH to the CSV directory.
This starts from animal measurements, pathology scores and P1 event counts.
Single-cell checks use the supplied tables, without redoing cell annotation.
"""
import argparse
import csv
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import stats


GROUPS = ("N", "S", "SF", "D", "F", "P")
PAIRS = (("N", "D"), ("S", "SF"), ("D", "F"), ("D", "P"))
SERUM = dict(ALT="U/L", AST="U/L", CXCL10="pg/mL", IFNg="pg/mL",
             IL6="pg/mL", TNFa="pg/mL", MDA="nmol/mL", SOD="ng/mL")
DAYS = (0, 3, 7, 10, 13, 16, 18, 20, 24, 27, 30, 34, 37, 42, 45, 48, 51, 54, 56)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(root, name, keys, size):
    """Index by unique biological or analysis keys, allowing arbitrary row order."""
    rows = {}
    with (root / (name + ".csv")).open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            key = tuple(row[field] for field in keys.split())
            require(key not in rows, f"{name}: duplicate {key}")
            rows[key] = row
    require(len(rows) == size, f"{name}: expected {size} rows, found {len(rows)}")
    return rows


def check(row, **expected):
    for field, value in expected.items():
        actual = row[field]
        if isinstance(value, (str, int)):
            ok = actual == str(value)
        else:
            # Allow rounding in the exported 12-significant-digit tables.
            ok = math.isfinite(value) and math.isclose(float(actual), value,
                                                      rel_tol=1e-8, abs_tol=1e-13)
        require(ok, f"{field}: found {actual!r}, computed {value!r} in {row}")


def animal_data(root):
    hist = table(root, "histology", "mouse", 48)
    specimens = {}
    values, weights = defaultdict(list), defaultdict(list)
    units = dict(SERUM, total="score", inflammation="score")
    for row in hist.values():
        g = row["group"]
        require(g in GROUPS and row["specimen"] not in specimens, row)
        specimens[row["specimen"]] = g
        check(row, total=sum(int(row[k]) for k in ("steatosis", "inflammation", "edema")))
        for k in ("total", "inflammation"):
            values[k, g].append(int(row[k]))

    sex = {}
    for (mouse, day, k), row in table(root, "measurements", "mouse day endpoint", 1296).items():
        g = hist[mouse,]["group"]
        check(row, group=g)
        value = float(row["value"])
        require(math.isfinite(value), row)
        if k == "weight":
            check(row, unit="g")
            col = row["cell"][0]
            require(col in "BCDEFGHI" and int(day) in DAYS, row)
            # The source weight sheet places females in B:E and males in F:I.
            s = "female" if col in "BCDE" else "male"
            require(sex.setdefault(mouse, s) == s, row)
            weights[day, g, s].append(value)
        else:
            check(row, day=56, unit=SERUM[k])
            values[k, g].append(value)

    ws = table(root, "weight_summary", "day group sex", 228)
    for day in DAYS:
        for g in GROUPS:
            for s in ("female", "male"):
                key = str(day), g, s
                x = weights[key]
                require(len(x) == 4, key)
                check(ws[key], count=len(x), mean=np.mean(x), sem=stats.sem(x))

    for (organ, specimen), row in table(root, "flow_P1", "organ specimen", 48).items():
        g = specimens[specimen]
        check(row, group=g)
        require(organ in ("liver", "spleen"), row)
        for num, den in (("CD3", "CD45"), ("CD4", "CD3"), ("CD8", "CD3")):
            a, b = int(row[num]), int(row[den])
            require(0 <= a <= b and b > 0, row)
            k = f"{organ}_{num}_{den}"
            units[k] = "%"
            values[k, g].append(a / b * 100)
    require(len(units) == 16, "Missing endpoints")
    return values, units


def rank_p(x, y):
    # Assign average ranks to ties. Enumerate every choice of 8 of 16 animals.
    ranks = stats.rankdata(x + y)
    center = len(x) * ranks.mean()
    observed = abs(sum(ranks[:len(x)]) - center)
    extreme = sum(abs(sum(subset) - center) >= observed
                  for subset in combinations(ranks, len(x)))
    return extreme / math.comb(len(ranks), len(x))


def day56(root, values, units):
    summary = table(root, "summary", "endpoint group", 96)
    comparisons = table(root, "comparisons", "endpoint A B", 64)
    for k, unit in units.items():
        for g in GROUPS:
            x = values[k, g]
            require(len(x) == (4 if unit == "%" else 8), (k, g))
            q1, median, q3 = np.percentile(x, [25, 50, 75])
            check(summary[k, g], day=56, unit=unit, n=len(x), mean=np.mean(x),
                  SEM=stats.sem(x), Q1=q1, median=median, Q3=q3)
        p_values = {}
        for a, b in PAIRS:
            row = comparisons[k, a, b]
            x, y = values[k, a], values[k, b]
            check(row, day=56, family=k + "_D56", unit=unit, n_A=len(x), n_B=len(y))
            if unit == "score":
                p = rank_p(x, y)
                check(row, method="exact_rank", B_minus_A="", CI_low="", CI_high="")
            else:
                # Group B minus A. The 95% confidence limits are unadjusted.
                test = stats.ttest_ind(y, x, equal_var=False, alternative="two-sided")
                p = test.pvalue
                low, high = test.confidence_interval(confidence_level=0.95)
                check(row, method="Welch", B_minus_A=np.mean(y) - np.mean(x),
                      CI_low=low, CI_high=high)
            check(row, P=p)
            p_values[a, b] = p
        # Holm correction within each endpoint's four comparisons.
        adjusted = 0.0
        for i, (a, b) in enumerate(sorted(PAIRS, key=p_values.get)):
            adjusted = min(1.0, max(adjusted, (len(PAIRS) - i) * p_values[a, b]))
            check(comparisons[k, a, b], P_Holm=adjusted)


def single_cell(root):
    sc = table(root, "single_cell_summary", "feature", 8)
    myeloid = table(root, "myeloid_0804", "group annotation", 27)
    signals = table(root, "cellchat_display", "pathway sender recipient", 18)
    groups = ("N", "D", "F")
    annotations = {label for _, label in myeloid}
    require(len(annotations) == 9, "Expected nine myeloid annotations")
    totals, senders = {}, {}
    for g in groups:
        rows = [myeloid[g, label] for label in annotations]
        totals[g] = sum(int(r["count"]) for r in rows)
        for r in rows:
            require(int(r["count"]) >= 0, r)
            check(r, sample="LC_" + g, panel="myeloid", denominator=totals[g],
                  fraction=int(r["count"]) / totals[g])
        # Empty cells are unreported, not a measured zero.
        senders[g] = sum(r[g + "_prob_x1000"] != "" for (path, _, to), r in signals.items()
                         if path == "Cxcl10-Cxcr3" and to == "T cell")
    check(sc["myeloid",], all=sum(totals.values()), **totals)
    check(sc["Cxcl10_Cxcr3_sender_types_to_T",], **senders)
    au = sc["CD8_Cyto_Tex_AUCell_matched",]
    check(au, all=sum(int(au[g]) for g in groups))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    root = parser.parse_args().data
    day56(root, *animal_data(root))
    single_cell(root)
    print("PASS: 96 day-56 summaries, 64 comparisons, 228 weight summaries, "
          "27 myeloid fractions, reported CXCL10 sender counts and AUCell cell totals.")
