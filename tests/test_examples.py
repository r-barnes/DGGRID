#!/usr/bin/env python3
"""
test_examples.py: runs the DGGRID examples that need neither GDAL nor H3, then
validates their output (checkexamples.py) and compares it with
examples/sampleOutput (cmpexamples.py).

The comparison is skipped if dggrid was built without GDAL, since that changes
every log, or if there's no ogrinfo to compare shapefiles with.

The examples are run in a temporary copy, so the source tree stays clean.

usage: test_examples.py path/to/dggrid
"""

import concurrent.futures
import os
import shutil
import subprocess
import sys
import tempfile

SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "examples")
LIST = "examplesNoGDALorH3.lst"
ACCEPTED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "accepted_differences.txt")


def run_example(dggrid, directory):
    """Returns descriptions of the metafiles that dggrid failed on."""
    os.makedirs(os.path.join(directory, "outputfiles"), exist_ok=True)
    problems = []
    for meta in sorted(f for f in os.listdir(directory) if f.endswith(".meta")):
        log = os.path.join(directory, "outputfiles", meta[: -len(".meta")] + ".txt")
        with open(log, "w") as f:
            status = subprocess.call([dggrid, meta], cwd=directory, stdout=f,
                                     stderr=subprocess.STDOUT)
        if status != 0:
            problems.append(f"{os.path.basename(directory)}/{meta}: exit status {status}")
    return problems


def main():
    dggrid = os.path.abspath(sys.argv[1])
    with tempfile.TemporaryDirectory() as tmp:
        examples = os.path.join(tmp, "examples")
        shutil.copytree(SOURCE, examples)
        with open(os.path.join(examples, LIST)) as f:
            names = f.read().split()

        with concurrent.futures.ThreadPoolExecutor(os.cpu_count()) as pool:
            jobs = [pool.submit(run_example, dggrid, os.path.join(examples, n)) for n in names]
            problems = [p for job in jobs for p in job.result()]
        for problem in problems:
            print("FAIL", problem)

        failed = bool(problems)

        def run(checker, *args):
            print(f"==== {checker}", flush=True)
            command = [sys.executable, checker, "--list", LIST, *args]
            return subprocess.call(command, cwd=examples) != 0

        failed |= run("checkexamples.py")

        version = subprocess.run([dggrid, "-v"], stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, universal_newlines=True).stdout
        if "with GDAL" in version and shutil.which("ogrinfo"):
            failed |= run("cmpexamples.py", "--allow", ACCEPTED)
        else:
            print("==== cmpexamples.py skipped: needs a build with GDAL, and ogrinfo")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
