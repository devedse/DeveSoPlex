#!/usr/bin/env python3
"""Runs the C++ drivers (sptest/sptestq) and the C# CrossCheck tool on a set of LP files and settings combinations
and reports every run whose one-line summaries differ.

usage: compare.py [--exact] [--jobs N] [--timeout S] --cpp-dir DIR --cs CMD [--settings "a=1 b=2;c=3"] FILES...

  --cpp-dir   directory containing the compiled sptest and sptestq binaries
  --cs        command to run the C# tool, e.g. "dotnet tools/CrossCheck/bin/Release/net10.0/CrossCheck.dll"
  --settings  ';'-separated list of configurations, each a space-separated list of settings strings
              (e.g. "int:pricer=3;int:simplifier=0 int:scaler=0"); the empty configuration means defaults.
              With --exact, the pseudo-setting "mixed" reads and solves the LP in floating point first and then
              switches to exact solving (tests syncing a solved real LP into the rational LP).
"""
import argparse, os, shlex, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser()
ap.add_argument("--exact", action="store_true")
ap.add_argument("--jobs", type=int, default=os.cpu_count() or 2)
ap.add_argument("--timeout", type=int, default=300)
ap.add_argument("--cpp-dir", required=True)
ap.add_argument("--cs", required=True)
ap.add_argument("--settings", default="")
ap.add_argument("files", nargs="+")
a = ap.parse_args()

configs = [c.split() for c in a.settings.split(";")]
cpp = os.path.join(a.cpp_dir, "sptestq" if a.exact else "sptest")
cs = shlex.split(a.cs) + ["exact" if a.exact else "real"]

def output(cmd):
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=a.timeout).stdout.strip()
        return out if out else "<no output>"
    except subprocess.TimeoutExpired:
        return "TIMEOUT"

def job(task):
    f, c = task
    return f, c, output([cpp, f] + c), output(cs + [f] + c)

tasks = [(f, c) for c in configs for f in a.files]
diffs = 0
with ThreadPoolExecutor(a.jobs) as ex:
    for f, c, x, y in ex.map(job, tasks):
        if x != y:
            diffs += 1
            print("DIFF", os.path.basename(f), " ".join(c), flush=True)
            print("  c++:", x, flush=True)
            print("  c# :", y, flush=True)
print(f"{len(tasks)} runs, {diffs} differences")
sys.exit(1 if diffs else 0)
