"""Recreate the supplemental tables from the frozen WP-2026-12 replication files."""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import subprocess
import sys

import pandas as pd

ROOT = Path(__file__).resolve().parent
UPSTREAM = "a75033de2879766387896374bf5d7b936b09733c"
FILES = (
    "models.py", "run.py", "data/cbr_monthly.csv", "data/cpi_monthly.csv", "data/gdp_quarterly.csv",
    "data/ofz_events.csv", "results/ofz_asymmetry.csv", "results/backtest_predictions.csv",
)


def fetch_upstream(target):
    raw = "https://raw.githubusercontent.com/rav11l/del-macro"
    for name in FILES:
        destination = target / name
        destination.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(f"{raw}/{UPSTREAM}/{name}", timeout=25) as response:
            destination.write_bytes(response.read())


def reproduce(upstream, output):
    sys.path.insert(0, str(upstream))
    import models
    import run as original
    sys.path.insert(0, str(ROOT/"code"))
    import followup

    output.mkdir(parents=True,exist_ok=True)
    panel,seasonal,rates,_ = original.load_quarters()
    registration = pd.read_csv(ROOT/"data"/"mp_decisions_events.csv")
    followup.event_estimates(original,registration,rates,output)
    followup.pilot(original,models,panel,seasonal,output)
    subprocess.run([sys.executable,str(ROOT/"code"/"diagnose.py"),"--wp12",str(upstream),"--output",str(output)],check=True)
    print(f"Wrote supplemental tables to {output}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wp12",type=Path,help="Use an existing checkout of the frozen source")
    parser.add_argument("--output",type=Path,default=ROOT/"recomputed")
    args=parser.parse_args()
    if args.wp12:
        reproduce(args.wp12.resolve(),args.output.resolve())
    else:
        with TemporaryDirectory() as folder:
            upstream = Path(folder)
            fetch_upstream(upstream)
            reproduce(upstream,args.output.resolve())


if __name__ == "__main__":
    main()
