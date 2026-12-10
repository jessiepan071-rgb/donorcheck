"""Sample sheet: what the record states about each sample.

Tab-separated, one row per sample, header required:

  sample        fingerprint name (the npz file name without .npz)
  stated_donor  donor, patient or cell line the record assigns; blank when the record does not say
  stated_sex    M or F (male/female accepted); blank when not stated
  group         optional: series, study or batch; pairs are evaluated within a group
  pool          optional: true for libraries stated to pool several people (e.g. hashtag pools)
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

_TRUE = {"true", "t", "yes", "y", "1"}
_SEX = {"m": "M", "male": "M", "f": "F", "female": "F"}


def read_sheet(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "sample" not in df.columns:
        raise ValueError(f"{path}: needs a 'sample' column")
    if df["sample"].duplicated().any():
        raise ValueError(f"{path}: duplicated sample names: {', '.join(df['sample'][df['sample'].duplicated()].unique()[:5])}")
    out = pd.DataFrame({"sample": df["sample"].str.strip()})
    out["stated_donor"] = df.get("stated_donor", pd.Series("", index=df.index)).str.strip()
    sex = df.get("stated_sex", pd.Series("", index=df.index)).str.strip().str.lower()
    bad = sorted(set(sex) - set(_SEX) - {""})
    if bad:
        raise ValueError(f"{path}: stated_sex must be M, F or blank (found {', '.join(bad)})")
    out["stated_sex"] = sex.map(_SEX).fillna("")
    out["group"] = df.get("group", pd.Series("", index=df.index)).str.strip()
    out["pool"] = df.get("pool", pd.Series("", index=df.index)).str.strip().str.lower().isin(_TRUE)
    return out.set_index("sample", drop=False)


def groups_of(sheet: pd.DataFrame | None) -> dict[str, str] | None:
    """sample -> group, for samples with a non-blank group; None when the sheet has no groups."""
    if sheet is None:
        return None
    g = {s: v for s, v in zip(sheet["sample"], sheet["group"]) if v}
    return g or None
