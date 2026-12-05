"""Parse the dataset's Trial Information workbook into one row per throw.

Leer el archivo Trial Information: una fila por lanzamiento.

Status codes (sheet "Key"):
  O ok · F force plate fail (foot lifted) · P noisy force plate signal · M missing marker
  (names after the dash) · S start event not selectable · W warm-up · B ball release not
  identified · L wrong leg-arm combination.
Statics: D = static pose per Gates et al. 2016, N = anatomical position.
Ball speed: radar, km/h (checked against the ball marker on Subject 1).
"""
from __future__ import annotations

import re
import sys

import pandas as pd

CODES = set("OFPMSWBL")

# what each analysis must drop
EXCLUDE_ALL = {"W", "S", "B", "L"}   # warm-up, wrong start/release events, wrong stance
EXCLUDE_GRF = {"F", "P"}             # force-plate metrics only


def parse_status(status: str) -> tuple[set[str], list[str]]:
    status = str(status).strip()
    head, _, tail = status.partition("-")
    codes = {c for c in head.upper() if c in CODES}
    missing = [m.strip() for m in re.split(r"[-,]", tail) if m.strip()] if "M" in codes else []
    return codes, missing


def load(path: str) -> pd.DataFrame:
    rows = []
    book = pd.read_excel(path, sheet_name=None, header=None)
    for subject, sheet in book.items():
        if not re.fullmatch(r"S\d+", subject):
            continue
        for col in range(0, sheet.shape[1] - 2, 3):
            session = None
            for r in range(sheet.shape[0]):
                a, b, c = sheet.iat[r, col], sheet.iat[r, col + 1], sheet.iat[r, col + 2]
                if isinstance(a, str) and re.fullmatch(r"\dw\dd", a.strip()):
                    session = a.strip()
                    continue
                if not (isinstance(a, str) and re.fullmatch(r"N?DP_\d+", a.strip())) or session is None:
                    continue
                hand, num = a.strip().split("_")
                codes, missing = parse_status(b)
                rows.append(dict(subject=subject, session=session, hand=hand, throw=int(num),
                                 status=str(b).strip(), codes="".join(sorted(codes)),
                                 missing_markers=",".join(missing),
                                 ball_speed_kmh=pd.to_numeric(c, errors="coerce")))
    df = pd.DataFrame(rows)
    df["exclude_all"] = df.codes.apply(lambda s: bool(set(s) & EXCLUDE_ALL))
    df["exclude_grf"] = df.codes.apply(lambda s: bool(set(s) & EXCLUDE_GRF))
    return df


if __name__ == "__main__":
    out = load(sys.argv[1])
    out.to_csv("results/trial_info.csv", index=False)
    print(out.groupby("subject").agg(n=("throw", "size"), excluded=("exclude_all", "sum"),
                                     grf_excluded=("exclude_grf", "sum"),
                                     speed_kmh=("ball_speed_kmh", "median")))
