#!/usr/bin/env python3
"""Run thermal-memory finite certificates against committed reference outputs.

Default runs write only output/ and never replace expected/ certificates.
--extended also repeats the exploratory finite-code scan.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
EXPECTED=HERE/"expected"
OUTPUT=HERE/"output"

# Reuse the repository's numerical/structural comparison convention.
spec=importlib.util.spec_from_file_location("baseline_verification",HERE.parent/"run_all.py")
baseline=importlib.util.module_from_spec(spec)
spec.loader.exec_module(baseline)
compare=baseline.compare

CHECKS=(
    ("channel_algebra.py","stdout","channel_algebra_results.json"),
    ("syndrome_archives.py","stdout","syndrome_archives_results.json"),
    ("thermal_envelopes.py","stdout","thermal_envelopes_results.json"),
    ("stationary_record.py","stdout","stationary_record_results.json"),
    ("stabilizer_compiler.py","stdout","stabilizer_10_1_3_certificate.json"),
    ("repetition_extension.py",None,None),
    ("steane_rate_certificate.py","file","steane_rate_certificate_results.json"),
    ("fixed_memory.py","file","fixed_memory_results.json"),
    ("exact_fixed_memory.py","file","exact_fixed_memory_results.json"),
    ("audit_fixed_memory.py",None,None),
    ("compact_records.py","stdout","compact_records.json"),
    ("rail_masks.py","stdout","rail_masks_results.json"),
    ("rail_benchmark.py","stdout","rail_benchmark_results.json"),
    ("compact_dual_rail.py","stdout","compact_dual_rail_results.json"),
    ("linear_rail_flags.py","stdout","linear_rail_flags_results.json"),
    ("linear_rail_ram.py","stdout","linear_rail_ram_results.json"),
)

def main():
    if not __debug__:
        raise RuntimeError("Certificate assertions require running without Python -O.")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    args=parser.parse_args()
    OUTPUT.mkdir(exist_ok=True)
    checks=list(CHECKS)
    if args.extended:
        checks.append(("finite_inner_code_scan.py","file","finite_inner_code_scan_results.json"))
    rows=[]
    for script,mode,certificate in checks:
        if mode=="file":
            (OUTPUT/certificate).unlink(missing_ok=True)
        child=subprocess.run([sys.executable,str(HERE/script)],cwd=HERE,
                             text=True,capture_output=True)
        (OUTPUT/(Path(script).stem+".log")).write_text(child.stdout+child.stderr)
        if child.returncode:
            raise RuntimeError(script+" failed:\n"+child.stdout[-4000:]+child.stderr[-4000:])
        if mode:
            actual=json.loads(child.stdout if mode=="stdout" else (OUTPUT/certificate).read_text())
            expected=json.loads((EXPECTED/certificate).read_text())
            compare(actual,expected,script)
        rows.append(dict(check=script,status="PASS",
                         reference_output="verification/thermal/expected/"+certificate if certificate else None))
    result=dict(status="PASS",checks=rows,
                scope="Finite channel/record/code identities and exact certificates; general theorems use the written proofs.",
                native_half_diamond_upper_less_than="0.0178685",
                steane_score_interval=["0.000164603598007","0.000164603598019"])
    (OUTPUT/"summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
