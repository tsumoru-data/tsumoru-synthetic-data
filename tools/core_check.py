"""Run CDISC CORE on both studies and compare the results with a baseline.

Used by .github/workflows/core-check.yml, and can be run by hand:

  python tools/core_check.py run --core <cdisc-rules-engine folder> --out core_out
  python tools/core_check.py compare docs/core_baseline.json core_out/summary.json --md core_out/diff.md

`run` validates each study's SDTM (SDTMIG 3.4) and USDM (USDM 4.0) and writes the
CORE reports plus summary.json: issue counts per rule, and how many rules ran,
were skipped or failed. `compare` lists what changed against the baseline and
exits with 0 if nothing changed, 10 if something did (other codes are errors).

The counts are not expected to be zero. The MedDRA variables are empty in this
release (see README), and CORE reports them. What matters is a change.
"""
import argparse
import json
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TIMEOUT = 45 * 60  # seconds per CORE run
# Study-level rules that CORE attaches to whichever dataset the filesystem lists
# first (os.listdir order), with that dataset's row count, so the dataset and
# count change between machines. Counted once per study instead.
# Reported upstream: https://github.com/cdisc-org/cdisc-rules-engine/issues/1920
STUDY_LEVEL = {"CORE-002056", "CORE-002084", "CORE-002116", "CORE-002117"}
STUDIES = {
    "strule": "strule_glioma01_usdm.json",
    "shaun": "shaun_h_usdm.json",
}


def core_cmd(core: Path, args: list[str]) -> None:
    cmd = [sys.executable, "core.py", "validate", *args]
    print("+", " ".join(cmd), flush=True)
    try:
        # a worker killed for lack of memory leaves CORE's pool waiting for ever
        res = subprocess.run(cmd, cwd=core, timeout=TIMEOUT)
    except subprocess.TimeoutExpired:
        sys.exit(f"CORE did not finish within {TIMEOUT // 60} minutes; a worker may have "
                 "run out of memory. Try --pool-size 1.")
    if res.returncode != 0:
        sys.exit(f"CORE stopped with exit code {res.returncode}")


def define_for_core(define: Path, tmp: Path) -> Path:
    # Older CORE versions stop with a KeyError when define.xml cites two CT
    # versions and a codelist has no def:StandardOID (CORE issue #1869). MedDRA
    # has none, as it is not CDISC CT, so CORE gets a copy where it borrows
    # STD.CT. The published define.xml is not changed.
    text = define.read_text(encoding="utf-8")
    text = text.replace(
        '<CodeList OID="CL.MEDDRA" Name="MedDRA" DataType="text">',
        '<CodeList OID="CL.MEDDRA" Name="MedDRA" DataType="text" def:StandardOID="STD.CT">',
    )
    out = tmp / f"{define.parent.parent.name}_define.xml"
    out.write_text(text, encoding="utf-8")
    return out


def summarise(report: Path) -> dict:
    rep = json.loads(report.read_text(encoding="utf-8"))
    issues: dict[str, int] = {}
    for row in rep.get("Issue_Summary", []):
        if row["core_id"] in STUDY_LEVEL:
            issues[f"{row['core_id']} (study)"] = 1
            continue
        where = row.get("dataset") or row.get("entity") or ""
        key = f"{row['core_id']} {where}".strip()
        issues[key] = issues.get(key, 0) + int(row.get("issues", 0))
    status: dict[str, int] = {}
    errors = []
    for row in rep.get("Rules_Report", []):
        s = row.get("status", "")
        status[s] = status.get(s, 0) + 1
        if "ERROR" in s.upper():
            errors.append(row["core_id"])
    return {
        "engine": rep.get("Conformance_Details", {}).get("CORE_Engine_Version"),
        "rule_status": dict(sorted(status.items())),
        "execution_errors": sorted(set(errors)),
        "total_issues": sum(issues.values()),
        "issues": dict(sorted(issues.items())),
    }


def run(args: argparse.Namespace) -> None:
    core = Path(args.core).resolve()
    out = Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    runs = {}
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        for study, usdm in STUDIES.items():
            sdtm = REPO / study / "sdtm"
            rep = out / f"{study}_sdtm"
            core_cmd(core, ["-s", "sdtmig", "-v", "3-4",
                            "-d", str(sdtm / "json"),
                            "-dxp", str(define_for_core(sdtm / "define.xml", tmp)),
                            "-ps", str(args.pool_size),
                            "-o", str(rep), "-of", "JSON"])
            runs[f"{study}/sdtm"] = summarise(rep.with_suffix(".json"))

            rep = out / f"{study}_usdm"
            core_cmd(core, ["-s", "usdm", "-v", "4-0",
                            "-dp", str(REPO / study / "usdm" / usdm),
                            "-ps", str(args.pool_size),
                            "-o", str(rep), "-of", "JSON"])
            runs[f"{study}/usdm"] = summarise(rep.with_suffix(".json"))

    engines = {r["engine"] for r in runs.values()}
    summary = {
        "engine": engines.pop() if len(engines) == 1 else sorted(engines),
        "engine_tag": args.tag,
        "checked": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
        "runs": runs,
    }
    (out / "summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    for name, r in runs.items():
        print(f"{name}: {r['total_issues']} issues, rules {r['rule_status']}")


def compare(args: argparse.Namespace) -> None:
    base = json.loads(Path(args.baseline).read_text(encoding="utf-8"))
    new = json.loads(Path(args.summary).read_text(encoding="utf-8"))
    lines = [f"CORE {new.get('engine_tag') or new['engine']} compared with the baseline "
             f"(CORE {base.get('engine_tag') or base['engine']}, checked {base['checked']}).", ""]
    changed = False
    for name in sorted(set(base["runs"]) | set(new["runs"])):
        b = base["runs"].get(name, {"issues": {}, "rule_status": {}, "execution_errors": [], "total_issues": 0})
        n = new["runs"].get(name, {"issues": {}, "rule_status": {}, "execution_errors": [], "total_issues": 0})
        rows = []
        for key in sorted(set(b["issues"]) | set(n["issues"])):
            bi, ni = b["issues"].get(key, 0), n["issues"].get(key, 0)
            if bi != ni:
                what = "new" if bi == 0 else "gone" if ni == 0 else "changed"
                rows.append(f"| {key} | {bi} | {ni} | {what} |")
        status_diff = b["rule_status"] != n["rule_status"]
        err_new = sorted(set(n["execution_errors"]) - set(b["execution_errors"]))
        err_gone = sorted(set(b["execution_errors"]) - set(n["execution_errors"]))
        if not (rows or status_diff or err_new or err_gone):
            lines.append(f"**{name}**: no change ({n['total_issues']} issues).")
            continue
        changed = True
        lines.append(f"**{name}**: {b['total_issues']} issues before, {n['total_issues']} now.")
        if status_diff:
            lines.append(f"- Rules by status: {b['rule_status']} before, {n['rule_status']} now.")
        if err_new:
            lines.append(f"- New execution errors: {', '.join(err_new)}")
        if err_gone:
            lines.append(f"- Execution errors fixed: {', '.join(err_gone)}")
        if rows:
            lines += ["", "| Rule and dataset | Before | Now | |", "|---|---:|---:|---|", *rows]
        lines.append("")
    if changed:
        lines += ["", "Triage each change before accepting it. To accept, run the workflow by hand "
                  "with **accept** ticked and the same CORE version, which writes the new baseline."]
    text = "\n".join(lines) + "\n"
    if args.md:
        Path(args.md).write_text(text, encoding="utf-8")
    print(text)
    sys.exit(10 if changed else 0)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run CORE on both studies")
    r.add_argument("--core", required=True, help="folder of a cdisc-rules-engine checkout")
    r.add_argument("--out", required=True, help="folder for the reports and summary.json")
    r.add_argument("--tag", default=None, help="CORE release tag, recorded in the summary")
    r.add_argument("--pool-size", type=int, default=2, help="CORE worker pool (2 avoids running out of memory)")
    r.set_defaults(func=run)
    c = sub.add_parser("compare", help="compare a summary with the baseline")
    c.add_argument("baseline")
    c.add_argument("summary")
    c.add_argument("--md", help="write the comparison as markdown to this file")
    c.set_defaults(func=compare)
    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
