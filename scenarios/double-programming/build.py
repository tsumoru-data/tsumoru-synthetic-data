"""
Build the double-programming scenario from the reference SDTM.

Reads the clean reference data in strule/sdtm and shaun/sdtm, adds patterns
that two programmers often handle differently, and writes:

  scenarios/double-programming/<study>/sdtm/csv/<domain>.csv
  scenarios/double-programming/<study>/sdtm/xpt/<domain>.xpt
  scenarios/double-programming/answer_key.csv

Only the changed domains are written. All other domains are unchanged; use
the reference files for them. The reference data is never modified.

Run from the repository root:

  python scenarios/double-programming/build.py

Needs pandas and pyreadstat. Fixed seed, so every run gives the same output.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat

SEED = 20261206
ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
STUDIES = ["strule", "shaun"]
DOMAINS = ["ae", "cm", "lb", "vs", "sv"]

key_rows = []


def log(study, domain, usubjid, seq, variable, before, after, pattern, note=""):
    key_rows.append(
        dict(
            study=study,
            domain=domain.upper(),
            usubjid=usubjid,
            seq=seq,
            variable=variable,
            original=before,
            new=after,
            pattern=pattern,
            note=note,
        )
    )


def blank(x):
    return x is None or (isinstance(x, float) and np.isnan(x)) or str(x) == ""


def study_day(dtc, rfst):
    """SDTM study day, or '' if either date is not complete."""
    if blank(dtc) or blank(rfst) or len(str(dtc)) < 10 or len(str(rfst)) < 10:
        return ""
    d = (pd.Timestamp(str(dtc)[:10]) - pd.Timestamp(str(rfst)[:10])).days
    return str(d + 1 if d >= 0 else d)


def add_days(dtc, n):
    return (pd.Timestamp(str(dtc)[:10]) + pd.Timedelta(days=int(n))).strftime("%Y-%m-%d")


def next_seq(df, seqvar, usubjid):
    s = pd.to_numeric(df.loc[df.USUBJID == usubjid, seqvar], errors="coerce").max()
    return int(0 if np.isnan(s) else s) + 1


def fmt_num(v, like):
    """Format a number with the same decimals as an example value."""
    like = str(like)
    dec = len(like.split(".")[1]) if "." in like else 0
    return f"{v:.{dec}f}"


def jitter(old, rng, sd=0.12):
    """A new result near the old one, formatted the same way and never equal to it."""
    like = str(old)
    dec = len(like.split(".")[1]) if "." in like else 0
    step = 10 ** -dec
    v = max(float(old) * (1 + rng.normal(0, sd)), 0)
    new = fmt_num(v, like)
    if new == fmt_num(float(old), like):
        new = fmt_num(float(old) + step * (1 if rng.random() < 0.5 or float(old) - step < 0 else -1), like)
    return new


def nrind(v, lo, hi):
    try:
        if not blank(lo) and v < float(lo):
            return "LOW"
        if not blank(hi) and v > float(hi):
            return "HIGH"
        return "NORMAL"
    except ValueError:
        return ""


# ---------------------------------------------------------------- patterns


def partial_dates(study, df, dom, rng, var, dyvar, frac, pattern):
    """Turn some complete dates into partial ISO 8601 dates."""
    pref = dom.upper()
    idx = df.index[df[var].fillna("").str.len() == 10]
    pick = rng.choice(idx, size=max(1, int(len(idx) * frac)), replace=False)
    for i in sorted(pick):
        old = df.at[i, var]
        new = old[:4] if rng.random() < 0.25 else old[:7]
        df.at[i, var] = new
        log(study, dom, df.at[i, "USUBJID"], df.at[i, f"{pref}SEQ"], var, old, new, pattern)
        if dyvar in df.columns and not blank(df.at[i, dyvar]):
            log(study, dom, df.at[i, "USUBJID"], df.at[i, f"{pref}SEQ"], dyvar, df.at[i, dyvar], "", pattern,
                "study day cannot be derived from a partial date")
            df.at[i, dyvar] = ""


def lab_retests(study, lb, rng, dm, frac):
    """Repeat a scheduled post-baseline test a few days later with a new value."""
    sched = lb[(lb.LBLOBXFL != "Y") & (~lb.VISIT.str.contains("UNSCHED", na=False))
               & (~lb.VISIT.str.contains("SCREEN", na=False)) & lb.LBSTRESN.notna()
               & (lb.LBDTC.fillna("").str.len() == 10)]
    pick = rng.choice(sched.index, size=max(1, int(len(sched) * frac)), replace=False)
    new = []
    for i in sorted(pick):
        r = lb.loc[i].copy()
        rfst = dm.at[r.USUBJID, "RFSTDTC"]
        r.LBDTC = add_days(r.LBDTC, rng.integers(1, 4))
        r.LBDY = study_day(r.LBDTC, rfst)
        r.LBORRES = r.LBSTRESC = jitter(r.LBSTRESC, rng)
        r.LBSTRESN = r.LBSTRESC
        r.LBNRIND = nrind(float(r.LBSTRESN), r.LBSTNRLO, r.LBSTNRHI) or r.LBNRIND
        r.LBSEQ = str(next_seq(pd.concat([lb, pd.DataFrame(new)]), "LBSEQ", r.USUBJID))
        new.append(r)
        log(study, "lb", r.USUBJID, r.LBSEQ, "(new record)", "",
            f"{r.LBTESTCD}={r.LBSTRESC} on {r.LBDTC}", "retest at scheduled visit",
            f"same VISIT ({r.VISIT}) as LBSEQ {lb.at[i, 'LBSEQ']}, which has {lb.at[i, 'LBSTRESC']}")
    return pd.concat([lb, pd.DataFrame(new)], ignore_index=True)


def baseline_repeats(study, lb, rng, frac):
    """Repeat a baseline test on the same date, with no time, so it is unclear which one is baseline.

    The SDTM baseline flag stays on the original record.
    """
    base = lb[(lb.LBLOBXFL == "Y") & lb.LBSTRESN.notna() & (lb.LBDTC.fillna("").str.len() == 10)]
    subs = base.USUBJID.unique()
    pick = rng.choice(subs, size=max(1, int(len(subs) * frac)), replace=False)
    new = []
    for s in sorted(pick):
        cand = base[base.USUBJID == s]
        i = cand.index[rng.integers(0, len(cand))]
        r = lb.loc[i].copy()
        r.LBORRES = r.LBSTRESC = jitter(r.LBSTRESC, rng)
        r.LBSTRESN = r.LBSTRESC
        r.LBNRIND = nrind(float(r.LBSTRESN), r.LBSTNRLO, r.LBSTNRHI) or r.LBNRIND
        r.LBLOBXFL = ""
        r.LBSEQ = str(next_seq(pd.concat([lb, pd.DataFrame(new)]), "LBSEQ", s))
        new.append(r)
        log(study, "lb", s, r.LBSEQ, "(new record)", "", f"{r.LBTESTCD}={r.LBSTRESC} on {r.LBDTC}",
            "repeat on baseline date",
            f"same date and VISIT as baseline LBSEQ {lb.at[i, 'LBSEQ']} ({lb.at[i, 'LBSTRESC']}); no time, "
            "LBLOBXFL left on the original")
    return pd.concat([lb, pd.DataFrame(new)], ignore_index=True)


def decimal_unscheduled(study, lb, sv, dm):
    """Renumber unscheduled visits from 9999 to the previous scheduled visit plus .01, .02 and so on.

    A few unscheduled lab dates have no SV record in the reference data. An SV
    record is added for each, so every lab VISITNUM is in SV.
    """
    us = sv[sv.VISIT.str.contains("UNSCHED", na=False)]
    tmpl = us.iloc[0]
    lbu = lb[lb.VISIT.str.contains("UNSCHED", na=False) & lb.LBDTC.notna()][["USUBJID", "LBDTC", "VISITNUM"]]
    lbu = lbu.drop_duplicates(["USUBJID", "LBDTC"])
    have = set(zip(us.USUBJID, us.SVSTDTC))
    add = []
    for r in lbu.itertuples():
        if (r.USUBJID, r.LBDTC) in have:
            continue
        v = tmpl.copy()
        v.USUBJID, v.VISITNUM, v.SVSTDTC, v.SVENDTC = r.USUBJID, r.VISITNUM, r.LBDTC, r.LBDTC
        for c in ("SVSTDY", "SVENDY"):
            if c in v.index:
                v[c] = study_day(r.LBDTC, dm.at[r.USUBJID, "RFSTDTC"])
        add.append(v)
        log(study, "sv", r.USUBJID, "", "(new record)", "", f"UNSCHEDULED on {r.LBDTC}",
            "decimal unscheduled visit number", "lab-only unscheduled visit had no SV record in the reference data")
    sv = pd.concat([sv, pd.DataFrame(add)], ignore_index=True)
    sched = sv[~sv.VISIT.str.contains("UNSCHED", na=False) & sv.SVSTDTC.notna()]
    for dname, df, dvar in (("lb", lb, "LBDTC"), ("sv", sv, "SVSTDTC")):
        rows = df[df.VISIT.str.contains("UNSCHED", na=False) & df[dvar].notna()]
        for (s, d), grp in rows.groupby(["USUBJID", dvar]):
            prev = sched[(sched.USUBJID == s) & (sched.SVSTDTC <= d)]
            if prev.empty:
                continue
            base = prev.sort_values("SVSTDTC").iloc[-1].VISITNUM
            same = sorted(rows[(rows.USUBJID == s) & (rows[dvar] > prev.SVSTDTC.max())][dvar].unique())
            vn = f"{float(base) + 0.01 * (same.index(d) + 1):.2f}"
            for i in grp.index:
                if df.at[i, "VISITNUM"] != vn:
                    seq = df.at[i, "LBSEQ"] if dname == "lb" else ""
                    if dname == "sv" or grp.index[0] == i:
                        log(study, dname, s, seq, "VISITNUM", df.at[i, "VISITNUM"], vn, "decimal unscheduled visit number",
                            f"visit on {d}" + (f"; all {len(grp)} lab records on this date" if dname == "lb" else ""))
                    df.at[i, "VISITNUM"] = vn
    return sv


def new_unscheduled_visits(study, lb, sv, rng, dm, n):
    """Add unscheduled lab visits between two scheduled visits (study with none)."""
    sched = sv[sv.SVSTDTC.notna()].copy()
    sched["VN"] = sched.VISITNUM.astype(float)
    subs = rng.choice(sched.USUBJID.unique(), size=n, replace=False)
    newlb, newsv = [], []
    for s in sorted(subs):
        sv_s = sched[sched.USUBJID == s].sort_values("SVSTDTC")
        pairs = [(a, b) for a, b in zip(sv_s.itertuples(), sv_s.iloc[1:].itertuples())
                 if (pd.Timestamp(b.SVSTDTC) - pd.Timestamp(a.SVSTDTC)).days >= 10 and a.VN >= 5]
        if not pairs:
            continue
        a, b = pairs[rng.integers(0, len(pairs))]
        gap = (pd.Timestamp(b.SVSTDTC) - pd.Timestamp(a.SVSTDTC)).days
        d = add_days(a.SVSTDTC, rng.integers(3, gap - 2))
        vn = f"{a.VN + 0.01:.2f}"
        rfst = dm.at[s, "RFSTDTC"]
        src = lb[(lb.USUBJID == s) & (lb.VISITNUM.astype(float) == a.VN) & lb.LBSTRESN.notna()
                 & lb.LBCAT.isin(["HAEMATOLOGY", "HEMATOLOGY", "CHEMISTRY"])]
        if src.empty:
            continue
        for _, r in src.iterrows():
            r = r.copy()
            r.LBDTC, r.LBDY, r.VISIT, r.VISITNUM = d, study_day(d, rfst), "UNSCHEDULED", vn
            r.LBORRES = r.LBSTRESC = jitter(r.LBSTRESC, rng)
            r.LBSTRESN = r.LBSTRESC
            r.LBNRIND = nrind(float(r.LBSTRESN), r.LBSTNRLO, r.LBSTNRHI) or r.LBNRIND
            r.LBLOBXFL = ""
            r.LBSEQ = str(next_seq(pd.concat([lb, pd.DataFrame(newlb)]), "LBSEQ", s))
            newlb.append(r)
        v = sv[(sv.USUBJID == s) & (sv.VISITNUM.astype(float) == a.VN)].iloc[0].copy()
        v.VISITNUM, v.VISIT, v.SVSTDTC, v.SVENDTC = vn, "UNSCHEDULED", d, d
        for c in ("SVSTDY", "SVENDY"):
            if c in v.index:
                v[c] = study_day(d, rfst)
        for c in ("VISITDY", "SVPRESP", "SVOCCUR"):
            if c in v.index:
                v[c] = ""
        newsv.append(v)
        log(study, "sv", s, "", "(new record)", "", f"VISITNUM {vn} on {d}", "new unscheduled visit",
            f"between {a.VISIT} and {b.VISIT}; {len(src)} lab records added")
    return (pd.concat([lb, pd.DataFrame(newlb)], ignore_index=True),
            pd.concat([sv, pd.DataFrame(newsv)], ignore_index=True))


def below_lloq(study, lb, test, limit):
    """Report low results as '<limit' (character result, no numeric value)."""
    idx = lb.index[(lb.LBTESTCD == test) & (pd.to_numeric(lb.LBSTRESN, errors="coerce") < limit)]
    for i in idx:
        old = lb.at[i, "LBSTRESC"]
        lb.at[i, "LBORRES"] = lb.at[i, "LBSTRESC"] = f"<{limit}"
        lb.at[i, "LBSTRESN"] = ""
        log(study, "lb", lb.at[i, "USUBJID"], lb.at[i, "LBSEQ"], "LBSTRESC/LBSTRESN", old, f"<{limit} / (missing)",
            "result below limit of quantification")


def vs_repeats(study, vs, rng, frac):
    """Add a second blood pressure reading on the same date at the same visit."""
    bp = vs[(vs.VSTESTCD == "SYSBP") & (vs.VSLOBXFL != "Y") & vs.VSSTRESN.notna()]
    pick = rng.choice(bp.index, size=max(1, int(len(bp) * frac)), replace=False)
    new = []
    for i in sorted(pick):
        s, vn, d = vs.at[i, "USUBJID"], vs.at[i, "VISITNUM"], vs.at[i, "VSDTC"]
        pair = vs[(vs.USUBJID == s) & (vs.VISITNUM == vn) & (vs.VSDTC == d) & vs.VSTESTCD.isin(["SYSBP", "DIABP"])]
        for _, r in pair.iterrows():
            r = r.copy()
            v = float(r.VSSTRESN) + rng.choice([-8, -6, -5, -4, -3, -2, 2, 3, 4, 5, 6, 8])
            r.VSORRES = r.VSSTRESC = r.VSSTRESN = fmt_num(v, r.VSSTRESC)
            r.VSSEQ = str(next_seq(pd.concat([vs, pd.DataFrame(new)]), "VSSEQ", s))
            new.append(r)
            log(study, "vs", s, r.VSSEQ, "(new record)", "", f"{r.VSTESTCD}={r.VSSTRESC} on {d}",
                "repeat reading at same visit", f"second reading at {r.VISIT}, no VSREPNUM or VSTPT")
    return pd.concat([vs, pd.DataFrame(new)], ignore_index=True)


def out_of_window(study, lb, rng, dm, frac):
    """Move all lab results for a scheduled visit later, so the nominal visit and the analysis window disagree."""
    sched = lb[(lb.LBLOBXFL != "Y") & (~lb.VISIT.str.contains("UNSCHED|SCREEN", na=False))
               & (lb.LBDTC.fillna("").str.len() == 10)]
    keys = sched[["USUBJID", "VISITNUM"]].drop_duplicates().reset_index(drop=True)
    pick = rng.choice(keys.index, size=max(1, int(len(keys) * frac)), replace=False)
    for k in sorted(pick):
        s, vn = keys.at[k, "USUBJID"], keys.at[k, "VISITNUM"]
        rows = lb.index[(lb.USUBJID == s) & (lb.VISITNUM == vn)]
        shift = int(rng.integers(8, 16))
        old = lb.at[rows[0], "LBDTC"]
        new = add_days(old, shift)
        end = dm.at[s, "DTHDTC"] if not blank(dm.at[s, "DTHDTC"]) else dm.at[s, "RFPENDTC"]
        if not blank(end) and new > str(end)[:10]:
            continue
        rfst = dm.at[s, "RFSTDTC"]
        for i in rows:
            lb.at[i, "LBDTC"] = add_days(lb.at[i, "LBDTC"], shift)
            lb.at[i, "LBDY"] = study_day(lb.at[i, "LBDTC"], rfst)
        log(study, "lb", s, "", "LBDTC", old, new, "lab date outside visit window",
            f"all {len(rows)} lab records at {lb.at[rows[0], 'VISIT']} moved {shift} days later; VISIT unchanged")


# ---------------------------------------------------------------- run


def write(study, dom, df, ref_xpt):
    meta = pyreadstat.read_xport(ref_xpt, metadataonly=True)[1]
    df = df[meta.column_names]
    csv_dir = OUT / study / "sdtm" / "csv"
    xpt_dir = OUT / study / "sdtm" / "xpt"
    csv_dir.mkdir(parents=True, exist_ok=True)
    xpt_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(csv_dir / f"{dom}.csv", index=False)
    x = df.copy()
    for c, t in meta.readstat_variable_types.items():
        x[c] = pd.to_numeric(x[c].replace("", np.nan), errors="coerce") if t == "double" else x[c].fillna("").astype(str)
    pyreadstat.write_xport(x, xpt_dir / f"{dom}.xpt", file_label=meta.file_label, table_name=meta.table_name,
                           column_labels=[meta.column_names_to_labels[c] for c in meta.column_names],
                           file_format_version=5)


def main():
    rng = np.random.default_rng(SEED)
    for study in STUDIES:
        src = ROOT / study / "sdtm"
        d = {k: pd.read_csv(src / "csv" / f"{k}.csv", dtype=str, keep_default_na=False) for k in DOMAINS}
        for k in d:
            d[k] = d[k].replace("", np.nan)
        dm = pd.read_csv(src / "csv" / "dm.csv", dtype=str).set_index("USUBJID")

        partial_dates(study, d["ae"], "ae", rng, "AESTDTC", "AESTDY", 0.05, "partial AE start date")
        partial_dates(study, d["ae"], "ae", rng, "AEENDTC", "AEENDY", 0.05, "partial AE end date")
        partial_dates(study, d["cm"], "cm", rng, "CMSTDTC", "CMSTDY", 0.06, "partial CM start date")

        d["lb"] = lab_retests(study, d["lb"], rng, dm, 0.01)
        d["lb"] = baseline_repeats(study, d["lb"], rng, 0.05)
        out_of_window(study, d["lb"], rng, dm, 0.02)
        if study == "strule":
            d["sv"] = decimal_unscheduled(study, d["lb"], d["sv"], dm)
            below_lloq(study, d["lb"], "BILI", 3)
        else:
            d["lb"], d["sv"] = new_unscheduled_visits(study, d["lb"], d["sv"], rng, dm, 6)
        d["vs"] = vs_repeats(study, d["vs"], rng, 0.03)

        for k, df in d.items():
            seq = f"{k.upper()}SEQ"
            if seq in df.columns:
                df = df.assign(_s=pd.to_numeric(df[seq])).sort_values(["USUBJID", "_s"]).drop(columns="_s")
            else:
                df = df.assign(_v=pd.to_numeric(df.VISITNUM)).sort_values(["USUBJID", "_v", "SVSTDTC"]).drop(columns="_v")
            write(study, k, df.fillna(""), src / "xpt" / f"{k}.xpt")

    key = pd.DataFrame(key_rows)
    key.to_csv(OUT / "answer_key.csv", index=False)
    print(key.groupby(["study", "pattern"]).size().to_string())


if __name__ == "__main__":
    main()
