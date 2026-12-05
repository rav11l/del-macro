"""Rank one-year forecast errors after omitting each origin in turn."""
import csv
import math
from pathlib import Path

RESULTS = Path(__file__).resolve().parent / "results"


def main():
    by_origin = {}
    with (RESULTS / "backtest_predictions.csv").open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["h"]) != 4:
                continue
            errors = by_origin.setdefault(row["origin"], {})
            model = row["model"]
            if model in errors:
                raise ValueError(f"Duplicate forecast for {row['origin']} and {model}")
            errors[model] = float(row["error"])
    if len(by_origin) < 2:
        raise ValueError("At least two common forecast origins are required.")
    models = sorted(next(iter(by_origin.values())))
    if any(set(errors) != set(models) for errors in by_origin.values()):
        raise ValueError("The set of models varies across origins.")
    with (RESULTS / "forecast_sensitivity_h4.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["omitted_origin", "n_remaining", "lowest_rmse", *models])
        for omitted in sorted(by_origin):
            kept = [errors for origin, errors in by_origin.items() if origin != omitted]
            rmse = {m: math.sqrt(math.fsum(errors[m] ** 2 for errors in kept) / len(kept)) for m in models}
            winners = [m for m in models if rmse[m] == min(rmse.values())]
            writer.writerow([omitted, len(kept), "|".join(winners), *(rmse[m] for m in models)])


if __name__ == "__main__":
    main()
