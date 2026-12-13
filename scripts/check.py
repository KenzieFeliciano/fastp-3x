#!/usr/bin/env python3
"""Run unchanged fastp and fastp-3x on the same input and compare everything they write.

Compares each output file's SHA-256, every JSON report value (with exact numeric types), the duplication
rate, and the HTML report after removing its command line and timestamps. Prints PASS or FAIL and writes
OUT/comparison.json. Both programs' outputs and logs are kept in OUT/stock and OUT/candidate.
"""

import argparse
import copy
from decimal import Decimal
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def gzip_evidence(path):
    """Fingerprint a gzip output by its decompressed content; reading to EOF checks every member's CRC."""
    h = hashlib.sha256()
    size = lines = 0
    with path.open("rb") as header:
        if header.read(3) != b"\x1f\x8b\x08":
            raise ValueError(f"Not a gzip/deflate member: {path}")
    with gzip.open(path, "rb") as f:
        for block in iter(lambda: f.read(4 << 20), b""):
            h.update(block)
            size += len(block)
            lines += block.count(b"\n")
    if lines % 4:
        raise ValueError(f"FASTQ output line count is not divisible by four: {path}")
    compressed = path.stat().st_size
    return {"decompressed_sha256": h.hexdigest(), "decompressed_bytes": size, "compressed_bytes": compressed,
            "records": lines // 4, "gzip_valid": True}


def typed_json(value):
    """Tag every JSON node with its type, so a number can never compare equal to a string or another type."""
    if value is None:
        return ["null"]
    if isinstance(value, bool):
        return ["boolean", value]
    if isinstance(value, Decimal):
        return ["decimal", str(value)]
    if isinstance(value, int):
        return ["integer", str(value)]
    if isinstance(value, str):
        return ["string", value]
    if isinstance(value, list):
        return ["array", [typed_json(x) for x in value]]
    if isinstance(value, dict):
        return ["object", [[k, typed_json(value[k])] for k in sorted(value)]]
    raise TypeError(type(value))


def reject_constant(value):
    raise ValueError(f"Nonfinite JSON constant {value}")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key}")
        result[key] = value
    return result


def split_report(path):
    """Return the parsed report, its typed values without the command line, and the duplication rate."""
    original = json.loads(path.read_text(), parse_float=Decimal, parse_constant=reject_constant,
                          object_pairs_hook=unique_object)
    values = copy.deepcopy(original)
    values.pop("command", None)
    if set(values.get("duplication", {})) != {"rate"}:
        raise ValueError(f"Unexpected duplication report shape: {path}")
    rate = values["duplication"].pop("rate")
    if isinstance(rate, bool) or not isinstance(rate, (Decimal, int)) or not Decimal(rate).is_finite() \
            or not 0 <= rate <= 1:
        raise ValueError(f"Invalid duplication rate: {path}")
    return original, typed_json(values), str(rate)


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
