"""Comparison tables + sample sheet -> flagged pairs, flagged samples and a per-group summary.

Definitions follow the audit's findings step (``07_findings.py``, with the pool exclusion of
``13_geo_findings.py``):

- A pair is evaluated against the record when both samples have a stated donor and are in the same group.
  "stated different, same person": the stated donors differ and identity is "same" (nuclear same; a
  "same (mtDNA only)" pair is not enough). "stated same, different people": the stated donor is the same and
  identity is "different" (either layer different).
- "unstated, same person": same group, at least one donor not stated, identity same.
- "same person in two groups": samples of different groups (or a reference fingerprint) with identity same.
- Pairs that involve a library stated to be a pool are not evaluated.
- Sex conflict: the stated sex is contradicted by a clear call: male = Y fraction >= 0.25 with <= 10 XIST
  reads; female = Y fraction <= 0.03 with >= 20 XIST reads.
- Undeclared mixed library: a mixed library (baseline < 2%) that the sheet does not mark as a pool.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import rules as R
from .sheet import read_sheet

STATED_DIFF_SAME = "stated different, same person"
STATED_SAME_DIFF = "stated same, different people"
UNSTATED_SAME = "unstated, same person"
CROSS_SAME = "same person in two groups"
FINDINGS = [STATED_DIFF_SAME, STATED_SAME_DIFF, UNSTATED_SAME, CROSS_SAME]


def _evidence(r) -> str:
    """Which layers support the call behind a finding."""
    if r.identity == "same":
        return "nuclear and mtDNA" if r.mt == "same" else "nuclear"
    nuc, mt = r.nuclear == "different", r.mt == "different"
    return "nuclear and mtDNA" if nuc and mt else "nuclear" if nuc else "mtDNA"


def evaluate(S: pd.DataFrame, P: pd.DataFrame, sheet: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Returns (pairs with a finding column, samples with flag columns, per-group summary)."""
    one_group = not sheet["group"].astype(bool).any()       # a sheet without groups: every sample in one group
    donor = sheet["stated_donor"].to_dict()
    group = {s: ("all" if one_group else g) for s, g in sheet["group"].items()}
    pool = sheet["pool"].to_dict()

    P = P.copy()
    for c in "ab":
        P[f"group_{c}"] = P[f"sample_{c}"].map(group).replace("", np.nan)
        P[f"stated_donor_{c}"] = P[f"sample_{c}"].map(donor).fillna("")
    stated = (P.stated_donor_a != "") & (P.stated_donor_b != "")
    within = P.group_a.notna() & (P.group_a == P.group_b)
    claimed_same = P.stated_donor_a == P.stated_donor_b
    def is_pool(samples: pd.Series) -> pd.Series:
        return samples.map(pool).fillna(False).astype(bool)

    evaluated = ~(is_pool(P.sample_a) | is_pool(P.sample_b))     # pairs with a stated pool are not evaluated
    same = P.identity == "same"
    P["claimed"] = np.where(within & stated, np.where(claimed_same, "same", "different"),
                            np.where(within, "unstated", "other group"))
    P["finding"] = ""
    P.loc[evaluated & within & stated & ~claimed_same & same, "finding"] = STATED_DIFF_SAME
    P.loc[evaluated & within & stated & claimed_same & (P.identity == "different"), "finding"] = STATED_SAME_DIFF
    P.loc[evaluated & within & ~stated & same, "finding"] = UNSTATED_SAME
    P.loc[evaluated & ~within & same, "finding"] = CROSS_SAME
    P["evidence"] = [(_evidence(r) if f else "") for r, f in zip(P.itertuples(), P.finding)]
    resolved = evaluated & within & stated & P.identity.isin(["same", "different"])

    S = S.copy()
    S["group"] = S["sample"].map(group).replace("", np.nan)
    S["stated_donor"] = S["sample"].map(donor).fillna("")
    S["stated_sex"] = S["sample"].map(sheet["stated_sex"].to_dict()).fillna("")
    S["stated_pool"] = is_pool(S["sample"])
    male = (S.y_frac >= R.CLEAR_MALE_MIN_YFRAC) & (S.xist <= R.CLEAR_MALE_MAX_XIST)
    female = (S.y_frac <= R.CLEAR_FEMALE_MAX_YFRAC) & (S.xist >= R.CLEAR_FEMALE_MIN_XIST)
    S["clear_sex"] = np.where(male, "male", np.where(female, "female", ""))
    S["sex_evaluable"] = S.stated_sex.isin(["M", "F"]) & (male | female)
    S["sex_conflict"] = ((S.stated_sex == "F") & male) | ((S.stated_sex == "M") & female)
    S["undeclared_mix"] = (S.library == "mixed") & ~S.stated_pool
    # Genotype check (added with the paper): a same-person call between libraries of clearly different sex shows that the autosomal
    # signal of those libraries is not their donors' (e.g. reads dominated by another source); such a group is flagged as not interpretable.
    cs = dict(zip(S["sample"], S["clear_sex"]))
    sexclash = P[(P.identity == "same") & P.sample_a.map(cs).isin(["male", "female"]) & P.sample_b.map(cs).isin(["male", "female"])
                 & (P.sample_a.map(cs) != P.sample_b.map(cs))]
    bad_groups = set(sexclash.group_a.dropna()) | set(sexclash.group_b.dropna())

    rows = []
    for g in sorted(set(S.group.dropna())):
        f = P[(P.finding != "") & ((P.group_a == g) | (P.group_b == g))]
        s = S[S.group == g]
        rows.append(dict(group=g, samples=len(s), resolved_stated_pairs=int((resolved & (P.group_a == g)).sum()),
                         sex_evaluable=int(s.sex_evaluable.sum()),
                         stated_diff_same=int((f.finding == STATED_DIFF_SAME).sum()),
                         stated_same_diff=int((f.finding == STATED_SAME_DIFF).sum()),
                         unstated_same=int((f.finding == UNSTATED_SAME).sum()), cross_group=int((f.finding == CROSS_SAME).sum()),
                         sex_conflicts=int(s.sex_conflict.sum()), undeclared_mixed=int(s.undeclared_mix.sum()),
                         genotype_not_interpretable=g in bad_groups))
    G = pd.DataFrame(rows, columns=["group", "samples", "resolved_stated_pairs", "sex_evaluable", "stated_diff_same",
                                    "stated_same_diff", "unstated_same", "cross_group", "sex_conflicts", "undeclared_mixed",
                                    "genotype_not_interpretable"])
    return P, S, G


def _group_label(g) -> str:
    """A sample outside the sheet's groups is a reference fingerprint."""
    return g if isinstance(g, str) and g else "no group / reference"


def _pair_line(r) -> str:
    da = f" [{r.stated_donor_a}]" if r.stated_donor_a else ""
    db = f" [{r.stated_donor_b}]" if r.stated_donor_b else ""
    gb = f" (groups {_group_label(r.group_a)} and {_group_label(r.group_b)})" if r.finding == CROSS_SAME else ""
    rate = f"{100 * r.opp_rate:.2f}%" if r.opp_rate == r.opp_rate else "n/a"
    return (f"  {r.finding}: {r.sample_a}{da} and {r.sample_b}{db}{gb}; evidence {r.evidence}; "
            f"nuclear {r.nuclear} ({r.opposite_hom} opposite homozygotes at {r.nuc_sites} sites, {rate}, P {r.p_same:.2g}); "
            f"mtDNA {r.mt} ({r.mt_discordant} discordant of {r.mt_informative} informative positions)")


def write_report(prefix: str, sheet_path: Path, out: str | None = None) -> list[Path]:
    out = out or prefix
    S = pd.read_csv(f"{prefix}.samples.tsv", sep="\t", dtype={"sample": str, "group": str})
    P = pd.read_csv(f"{prefix}.pairs.tsv", sep="\t", dtype={"sample_a": str, "sample_b": str, "group_a": str, "group_b": str})
    sheet = read_sheet(sheet_path)
    P, S, G = evaluate(S, P, sheet)

    F = P[P.finding != ""]
    flags = S[S.sex_conflict | S.undeclared_mix]
    paths = [Path(f"{out}.findings.tsv"), Path(f"{out}.sample_flags.tsv"), Path(f"{out}.series.tsv"), Path(f"{out}.report.txt")]
    F[["group_a", "sample_a", "stated_donor_a", "group_b", "sample_b", "stated_donor_b", "finding", "evidence", "nuc_sites", "opposite_hom",
       "opp_rate", "p_same", "nuclear", "mt_informative", "mt_discordant", "mt", "identity"]].to_csv(paths[0], sep="\t", index=False)
    flags[["group", "sample", "stated_donor", "stated_sex", "clear_sex", "y_frac", "xist", "library", "base_rate", "stated_pool",
           "sex_conflict", "undeclared_mix"]].to_csv(paths[1], sep="\t", index=False)
    G.to_csv(paths[2], sep="\t", index=False)

    missing = sorted(set(sheet.index) - set(S["sample"]))
    lines = ["donorcheck report",
             f"comparison: {prefix} ({len(S)} samples, {len(P)} pairs); sheet: {sheet_path} ({len(sheet)} rows)"]
    if missing:
        more = " ..." if len(missing) > 10 else ""
        lines.append(f"{len(missing)} sheet samples have no fingerprint: {', '.join(missing[:10])}{more}")
    for g in G.itertuples():
        lines.append("")
        lines.append(f"{g.group}: {g.samples} samples, {g.resolved_stated_pairs} resolved pairs with stated donors, "
                     f"{g.sex_evaluable} samples with a stated sex and a clear sex call")
        f = F[(F.group_a == g.group) | (F.group_b == g.group)]
        if g.genotype_not_interpretable:
            lines.append("  GENOTYPE NOT INTERPRETABLE: libraries with clearly different sex are called the same person, so the autosomal "
                         "signal is not the donors'; do not use the identity findings of this group")
        for r in f.itertuples():
            lines.append(_pair_line(r))
        for r in S[(S.group == g.group) & S.sex_conflict].itertuples():
            lines.append(f"  sex conflict: {r.sample} stated {r.stated_sex}, observed {r.clear_sex} "
                         f"(Y fraction {r.y_frac:.3f}, {r.xist} XIST reads)")
        for r in S[(S.group == g.group) & S.undeclared_mix].itertuples():
            lines.append(f"  undeclared mixed library: {r.sample} (baseline {100 * r.base_rate:.2f}%)")
        if not len(f) and not (S[S.group == g.group].sex_conflict | S[S.group == g.group].undeclared_mix).any():
            lines.append("  no flags")
    ungrouped = S[S.group.isna()]
    if len(ungrouped):
        lines += ["", f"{len(ungrouped)} samples without a group in the sheet were compared only for same-person matches"]
    paths[3].write_text("\n".join(lines) + "\n")
    return paths
