"""Replay the numerical checks from a fresh checkout. Standard library only."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
TASKS = {
    "interval": [
        ["interval/endpoint.py"],
        ["-I", "interval/prime_audit.py"],
    ],
    "finite": [
        ["-I", "finite/verify.py"],
        ["-I", "finite/compact_audit.py", "finite"],
        ["-I", "finite/export.py"],
        ["finite/regression.py"],
    ],
    "rate": [
        ["-I", "rate/constants.py"],
        ["-I", "rate/cuts.py"],
    ],
    "density": [
        ["density/check.py"],
        ["density/transfer_check.py", "density/rows_final.json", "density/shift.json"],
    ],
}


def check_data(section):
    folder = ROOT / section
    if not (folder / "SHA256SUMS").exists() and section == "rate":
        return
    seen = set()
    for line in (folder / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ")
        path = folder / name
        if name != path.name or name in seen:
            raise ValueError(f"Bad manifest entry {name}")
        with path.open("rb") as f:
            actual = hashlib.file_digest(f, "sha256").hexdigest()
        if actual != digest:
            raise ValueError(f"Digest mismatch for {name}")
        seen.add(name)
    if seen != {p.name for p in folder.iterdir() if p.suffix in {".xz", ".json", ".txt"}}:
        raise ValueError(f"Data list differs in {section}")
    print(f"Matched {len(seen)} data files in {section}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("section", nargs="?", choices=[*TASKS, "all"], default="interval")
    parser.add_argument("--data-only", action="store_true", help="check only the file digests")
    args = parser.parse_args()
    start = time.monotonic()
    for name in (TASKS if args.section == "all" else [args.section]):
        check_data(name)
        if args.data_only:
            continue
        for command in TASKS[name]:
            print("Running", *command, flush=True)
            subprocess.run([sys.executable, "-B", *command], cwd=ROOT, check=True)
    label = "File checks" if args.data_only else "Numerical checks"
    print(f"{label} finished in {time.monotonic() - start:.1f} s")


if __name__ == "__main__":
    main()
