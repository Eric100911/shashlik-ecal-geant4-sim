"""Run the v02 production and reconstruction pipeline locally."""

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]


def reconstruct(manifest, output):
    scripts = REPO / "analysis/reco"
    figures = output / "figures"
    commands = (
        ("v02_inputs.py", "--manifest", manifest, "--output", output),
        ("v02_analysis.py", "--output", output, "--figures", figures),
        ("v02_energy_plots.py", "--input", output / "single.npz", "--output", figures),
        ("v02_position_plots.py", "--input", output / "position_pairs.csv",
         "--output", figures / "position_before_after.png"),
    )
    env = dict(os.environ)
    env.setdefault("OPENBLAS_NUM_THREADS", "1")
    for script, *arguments in commands:
        subprocess.run([sys.executable, scripts / script, *arguments],
                       cwd=REPO, env=env, check=True)


def simulate(directory, production_date, binary, jobs):
    from prepare_polystyrene import prepare, verify

    prepare(directory, production_date, binary)
    env = dict(os.environ, CALO_LOCAL_ENV="1")

    def run(task):
        key, count = task.split()
        log_path = directory / "logs" / f"{key}.local.log"
        with log_path.open("w") as log:
            try:
                subprocess.run([directory / "run.sh", key, count], cwd=directory,
                               stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(f"Simulation failed for {key}; see {log_path} and attempts/") from exc

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for _ in pool.map(run, (directory / "tasks").read_text().splitlines()):
            pass
    verify(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--manifest", type=Path, help="Reconstruct an existing v02 dataset")
    inputs.add_argument("--simulate", type=Path, help="Create a new simulation campaign directory")
    parser.add_argument("--date", default=date.today().strftime("%Y%m%d"))
    parser.add_argument("--binary", type=Path, default=REPO / "build/calo_demo")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--output", type=Path, default=REPO / "output/reco/v02")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    manifest = args.manifest
    if args.simulate is not None:
        if len(args.date) != 8 or not args.date.isascii() or not args.date.isdecimal():
            parser.error("--date must be YYYYMMDD")
        try:
            date.fromisoformat(args.date)
        except ValueError:
            parser.error("--date must be a valid calendar date")
        binary = args.binary.resolve()
        if not binary.is_file() or not os.access(binary, os.X_OK):
            parser.error(f"Missing executable Geant4 binary: {binary}")
        directory = args.simulate.resolve()
        simulate(directory, args.date, binary, args.jobs)
        manifest = directory / "manifest.csv"
    reconstruct(manifest.resolve(), args.output.resolve())


if __name__ == "__main__":
    main()
