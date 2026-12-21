#!/usr/bin/env python3
"""Prepare and verify the fixed-vertex v02 HTCondor campaign."""

import argparse
import csv
import shutil
import math
from datetime import datetime
from pathlib import Path

PARTICLES = {"gamma": "gamma", "electron": "e-", "piplus": "pi+", "pi0": "pi0"}


REPO = Path(__file__).resolve().parents[1]
MATERIAL = "G4_POLYSTYRENE"
VERSION = "v02"
LCG = "/cvmfs/sft.cern.ch/lcg/views/LCG_110a/x86_64-el9-gcc13-opt/setup.sh"


def prepare(base, production_date, binary, uniform_face=False):
    tag = f"{production_date}-{MATERIAL}"
    base.mkdir(parents=True, exist_ok=False)
    for name in ("macros", "logs", "root", "attempts"):
        (base / name).mkdir()
    shutil.copy2(binary, base / "calo_demo")
    shutil.copytree(REPO / "config", base / "config")
    baseline = [("gamma", energy, "directShower", "uniform_cone", 2000)
                for energy in (1, 2, 5, 10, 50, 100, 200, 300)]
    baseline += [(particle, 50, "directShower", "uniform_cone", 2000)
                 for particle in ("electron", "piplus")]
    baseline.append(("pi0", 10, "pi0To2Gamma", "perpendicular", 10000))
    wide = [("gamma", e, "directShower", "wideCone60mrad", 2000) for e in (1, 2, 5)]
    plan = baseline + wide
    if uniform_face:
        plan = [("gamma", e, "directShower", "uniformFace", 50000) for e in (1, 2, 5)]
    with (base / "manifest.csv").open("w", newline="") as manifest, (base / "tasks").open("w") as tasks:
        writer = csv.writer(manifest)
        writer.writerow(("file", "particle", "total_GeV", "channel", "beam", "max_theta_rad",
                         "tag", "active_material", "shard", "events", "seed1", "seed2", "split"))
        job = 0
        for particle, energy, channel, beam, count in plan:
            shard_size = 50 if energy >= 200 else 100 if beam == "wideCone60mrad" else 200
            if uniform_face:
                shard_size = 500
                # This is the corner angle, not a cone sampling parameter.
                theta = math.atan(math.hypot(202, 202) / 5000)
                source = "/control/execute config/beam/uniform_face.mac"
            else:
                theta = {"uniform_cone": .01, "wideCone60mrad": .06, "perpendicular": 0.}[beam]
                source = f"/control/execute config/beam/perpendicular.mac\n/beam/maxTheta {theta} rad"
            beam_tag = "narrowCone10mrad" if beam == "uniform_cone" else beam
            decay = "/control/execute config/beam/pi0_to_2gamma.mac\n" if particle == "pi0" else ""
            for shard, offset in enumerate(range(0, count, shard_size)):
                events = min(shard_size, count - offset)
                seed1, seed2 = int(production_date), (50000 if uniform_face else 20000) + job
                job += 1
                key = f"{particle}_{energy:03d}GeV_{channel}_{beam_tag}_{tag}_part{shard:03d}"
                split = "test" if particle == "pi0" or shard % 2 else "train"
                writer.writerow((key + ".root", particle, energy, channel, beam, theta, tag,
                                 MATERIAL, shard, events, seed1, seed2, split))
                print(key, events, file=tasks)
                (base / "macros" / (key + ".mac")).write_text(f"""/control/verbose 1
/run/verbose 1
/control/execute config/detector/polystyrene.mac
/run/initialize
/production/date {production_date}
/production/seeds {seed1} {seed2}
{source}
{decay}/gun/particle {PARTICLES[particle]}
/beam/totalEnergy {energy} GeV
/analysis/setFileName sample.root
/run/beamOn {events}
""")
    runner = base / "run.sh"
    runner.write_text(f"""#!/bin/bash
set -eo pipefail
base=$PWD
key=$1
events=$2
work=$(mktemp -d "$base/attempts/$key.XXXXXX")
if [[ "${{CALO_LOCAL_ENV:-0}}" != 1 ]]; then
    source {LCG}
fi
if [[ -d "$base/lib" ]]; then
    export LD_LIBRARY_PATH="$base/lib:$LD_LIBRARY_PATH"
fi
cd "$work"
ln -s "$base/config" config
"$base/calo_demo" "$base/macros/$key.mac" > run.log 2>&1
grep -Fq ' active=G4_POLYSTYRENE ' run.log
grep -Eq "Number of events processed : $events$" run.log
grep -q 'close file .*done' run.log
for mapping in cell_geometry.csv layer_geometry.csv; do
    target="$base/root/$mapping"
    if ! ln "$mapping" "$target" 2>/dev/null; then
        cmp "$mapping" "$target"
    fi
done
ln sample.root "$base/root/$key.root"
""")
    runner.chmod(0o755)
    (base / "run.sub").write_text("""universe = vanilla
executable = run.sh
arguments = $(key) $(events)
should_transfer_files = NO
request_cpus = 1
request_memory = 1500MB
request_disk = 200MB
log = logs/cluster.log
output = logs/$(key).out
error = logs/$(key).err
queue key,events from tasks
""")
    print(f"{tag}: {job} shards ready in {base}")


def verify(base):
    import awkward as ak
    import numpy as np
    import uproot

    with (base / "manifest.csv").open(newline="") as manifest:
        rows = list(csv.DictReader(manifest))
    if not rows:
        raise ValueError("Empty manifest")
    count = 0
    for row in rows:
        path = base / "root" / row["file"]
        with path.open("rb") as stream, uproot.open(stream, use_threads=False) as root:
            metadata = root["metadata"].arrays(library="np")
            events = root["events"].arrays(library="ak")
        expected = int(row["events"])
        pdg = {"gamma": 22, "electron": 11, "piplus": 211, "pi0": 111}[row["particle"]]
        checks = {
            "material": list(metadata["active_material"]) == [MATERIAL],
            "version": list(metadata["detector_version"]) == [VERSION],
            "date": list(metadata["production_date"]) == [row["tag"][:8]],
            "world": list(metadata["world_material"]) == ["G4_Galactic"],
            "density": np.allclose(metadata["c8h8_density_g_cm3"], 1.06, rtol=0, atol=1e-6),
            "seeds": all(list(metadata[f"random_seed_{i}"]) == [int(row[f"seed{i}"])] for i in (1, 2)),
            "event keys": ak.all(events.run_id == 0)
                          and np.array_equal(ak.to_numpy(events.event_id), np.arange(expected)),
            "species": ak.all(events.GEN_pdgid == pdg),
            "energy": ak.all(abs(events.GEN_E - 1000 * int(row["total_GeV"])) < 1e-5),
            "vertex": ak.all((events.GEN_x_init == 0) & (events.GEN_y_init == 0) & (events.GEN_z_init == -5000)),
            "cone": ak.all(np.arctan2(np.hypot(events.GEN_px, events.GEN_py), events.GEN_pz)
                           <= float(row["max_theta_rad"]) + 1e-12),
            "decay": ak.all(ak.num(events.GEN_decay_pdgid) == (2 if pdg == 111 else 0))
                     and ak.all(events.GEN_decay_pdgid == 22),
        }
        if row["beam"] == "uniformFace":
            checks["forward"] = ak.all(events.GEN_pz > 0)
            for axis in "xy":
                xy = ak.to_numpy(5000 * events[f"GEN_p{axis}"] / events.GEN_pz)
                checks["face " + axis] = np.all(np.abs(xy) <= 202 + 1e-8)
                # Catch a fixed beam or accidental cone even if it fits in the square.
                if expected >= 100:
                    checks["span " + axis] = np.ptp(xy) > 360
        for field, size in (("SPD", 100), ("PS", 100), ("ECAL", 6600)):
            deposits = events[f"RAW_{field}_Energy"]
            checks[field] = ak.all(ak.num(deposits) == size) and ak.all(np.isfinite(deposits) & (deposits >= 0))
        failed = [name for name, ok in checks.items() if not ok]
        if failed:
            raise ValueError(f"{path}: failed {', '.join(failed)}")
        count += expected
    print(f"Verified {count} events in {len(rows)} ROOT files")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--date", help="YYYYMMDD production date")
    mode.add_argument("--verify", action="store_true")
    parser.add_argument("--binary", type=Path, default=REPO / "build/calo_demo")
    parser.add_argument("--uniform-face", action="store_true", help="Only 1, 2, 5 GeV front-face photons")
    args = parser.parse_args()
    if args.verify:
        verify(args.directory)
    else:
        try:
            if datetime.strptime(args.date, "%Y%m%d").strftime("%Y%m%d") != args.date:
                raise ValueError
        except ValueError:
            parser.error("Expected YYYYMMDD")
        prepare(args.directory.resolve(), args.date, args.binary, args.uniform_face)


if __name__ == "__main__":
    main()
