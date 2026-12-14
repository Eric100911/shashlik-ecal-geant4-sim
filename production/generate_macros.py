#!/usr/bin/env python3
"""Write independent Geant4 jobs. Generating a manifest never starts simulation."""

import argparse
import csv
from datetime import datetime
from decimal import Decimal
from pathlib import Path

PARTICLES = {"gamma": "gamma", "electron": "e-", "piplus": "pi+", "pi0": "pi0"}


def sample_name(particle, energy, channel, date, density):
    rho = format(density, ".3f")
    if Decimal(rho) != density:
        raise ValueError("Density tags support at most three decimal places")
    return (f"{particle}_{energy:03d}GeV_{channel}_{date}-v01_"
            f"scintC8H8Density{rho.replace('.', 'p')}")


def samples(scan, density, two_gamma):
    if scan:
        for rho in ("0.85", "0.9", "0.965", "1.0", "1.1"):
            yield "electron", 5, "directShower", Decimal(rho), "cell55", 200
    else:
        for energy in (1, 2, 5, 10, 50, 100, 200, 300):
            yield "gamma", energy, "directShower", density, "uniform_cone", 2000
        for particle in ("electron", "piplus"):
            yield particle, 50, "directShower", density, "uniform_cone", 2000
        # Native Geant4 decays include non-gamma-gamma channels.
        yield "pi0", 10, "pi0To2Gamma" if two_gamma else "inclusiveDecay", density, "perpendicular", 10000


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--date", required=True, help="YYYYMMDD production tag")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--scan", action="store_true", help="fixed 5 GeV electrons")
    mode.add_argument("--density", type=Decimal, help="draft course sample list at given g/cm3")
    parser.add_argument("--pi0-to-2gamma", action="store_true",
                        help="force the two-photon channel for the pi0 job only")
    args = parser.parse_args()
    if args.scan and args.pi0_to_2gamma:
        parser.error("The density scan contains only electrons")
    if len(args.date) != 8 or datetime.strptime(args.date, "%Y%m%d").strftime("%Y%m%d") != args.date:
        parser.error("Expected YYYYMMDD")
    if not args.scan and (not args.density.is_finite() or args.density <= 0):
        parser.error("Expected positive finite density")
    if any(c.isspace() for c in str(args.directory)):
        parser.error("Use a path without whitespace in Geant4 macros")
    base = args.directory
    base.mkdir(parents=True, exist_ok=False)
    for directory in ("macros", "logs", "root"):
        (base / directory).mkdir()
    with (base / "manifest.csv").open("w", newline="") as manifest:
        writer = csv.writer(manifest)
        writer.writerow(["file", "particle", "total_GeV", "channel", "density_g_cm3", "beam",
                         "events", "seed1", "seed2"])
        for i, sample in enumerate(samples(args.scan, args.density, args.pi0_to_2gamma), 1):
            particle, energy, channel, rho, beam, count = sample
            gun = PARTICLES[particle]
            decay = ("/control/execute config/beam/pi0_to_2gamma.mac\n"
                     if channel == "pi0To2Gamma" else "")
            name = sample_name(particle, energy, channel, args.date, rho)
            number = (500 if args.scan else 0) + i
            seed1, seed2 = int(args.date) + number, 10000 + number
            writer.writerow([name + ".root", *sample, seed1, seed2])
            (base / "macros" / (name + ".mac")).write_text(f"""/control/verbose 1
/run/verbose 1
/control/execute config/detector/v01.mac
/calo/material/c8h8Density {rho:f} g/cm3
/run/initialize
/production/date {args.date}
/production/seeds {seed1} {seed2}
/control/execute config/beam/{beam}.mac
{decay}/gun/particle {gun}
/beam/totalEnergy {energy} GeV
/analysis/setFileName {base}/root/{name}.root
/run/beamOn {count}
""")


if __name__ == "__main__":
    main()
