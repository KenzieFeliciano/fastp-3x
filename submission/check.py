#!/usr/bin/env python3
"""Run a default fastp comparison and keep the outputs for review."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "experiments"))
from run_contract_benchmark import digest, gzip_evidence, split_report


TIMESTAMP = r"\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2}"


def normalized_html(path, command):
    report = path.read_text(encoding="utf-8")
    if not report.rstrip().endswith("</html>"):
        raise ValueError(f"Incomplete HTML report: {path}")
    footer = "<div id='footer'> <p>"
    start, found, end = report.partition(footer)
    expected = f"{command}</p>"
    if not found or not isinstance(command, str) or not command or not end.startswith(expected):
        raise ValueError(f"Unexpected fastp HTML footer: {path}")
    tail, footer_count = re.subn(r"^fastp 1\.3\.7, at " + TIMESTAMP,
                                 "fastp 1.3.7, at TIMESTAMP", end[len(expected):])
    start, title_count = re.subn(r"(<title>fastp report at )" + TIMESTAMP,
                                r"\1TIMESTAMP", start)
    if footer_count != 1 or title_count != 1:
        raise ValueError(f"Unexpected fastp HTML timestamps: {path}")
    return start + footer + "COMMAND</p>" + tail


def plain_evidence(path):
    lines = 0
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            lines += block.count(b"\n")
    if lines % 4:
        raise ValueError(f"FASTQ output line count is not divisible by four: {path}")
    return {"bytes": path.stat().st_size, "records": lines // 4}


def run(binary, inputs, directory, gzip_output):
    directory.mkdir()
    suffix = ".fastq.gz" if gzip_output else ".fastq"
    names = ["read1" + suffix]
    command = [str(binary), "-i", str(inputs[0]), "-o", names[0], "-w", "1"]
    if gzip_output:
        command.extend(["-z", "4"])
    command.extend(["-j", "report.json", "-h", "report.html"])
    if len(inputs) == 2:
        names.append("read2" + suffix)
        command.extend(["-I", str(inputs[1]), "-O", names[1]])
    (directory / "argv.json").write_text(json.dumps(command, indent=2) + "\n")
    env = {key: value for key, value in os.environ.items() if not key.startswith("FASTP_")}
    with (directory / "stdout.txt").open("wb") as stdout, (directory / "stderr.txt").open("wb") as stderr:
        subprocess.run(command, cwd=directory, env=env, stdout=stdout, stderr=stderr, check=True)
    report, values, duplication = split_report(directory / "report.json")
    html = normalized_html(directory / "report.html", report["command"])
    outputs = {}
    for name in names:
        path = directory / name
        evidence = gzip_evidence(path) if gzip_output else plain_evidence(path)
        outputs[name] = {**evidence, "sha256": digest(path)}
    return dict(binary_sha256=digest(binary), outputs=outputs, duplication=duplication,
                html_sha256=hashlib.sha256(html.encode()).hexdigest()), values, html


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stock", type=Path, required=True, help="Pinned stock fastp executable")
    parser.add_argument("--candidate", type=Path, required=True, help="Candidate fastp executable")
    parser.add_argument("--r1", type=Path, required=True, help="Input FASTQ or FASTQ.gz")
    parser.add_argument("--r2", type=Path, help="Second input for paired-end reads")
    parser.add_argument("--out", type=Path, required=True, help="New directory for reports and comparison results")
    parser.add_argument("--gzip", action="store_true",
                        help="Write gzip output (-z 4) instead of plain FASTQ, and compare the compressed bytes")
    args = parser.parse_args()
    inputs = [p.resolve(strict=True) for p in (args.r1, args.r2) if p is not None]
    stock, candidate = (p.resolve(strict=True) for p in (args.stock, args.candidate))
    if stock.samefile(candidate):
        parser.error("Use separate stock and candidate executables")
    args.out.mkdir()
    try:
        baseline, stock_json, stock_html = run(stock, inputs, args.out / "stock", args.gzip)
        current, candidate_json, candidate_html = run(candidate, inputs, args.out / "candidate", args.gzip)
        checks = dict(output_files=baseline["outputs"] == current["outputs"],
                      json=stock_json == candidate_json,
                      duplication=baseline["duplication"] == current["duplication"],
                      html=stock_html == candidate_html)
        result = dict(passed=all(checks.values()), checks=checks, stock=baseline, candidate=current)
    except (OSError, EOFError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        result = dict(passed=False, error=str(error))
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"{'PASS' if result['passed'] else 'FAIL'} — {args.out / 'comparison.json'}")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
