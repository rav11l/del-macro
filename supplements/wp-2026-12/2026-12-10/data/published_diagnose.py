"""Run one-factor sensitivities and chronological model selection for DEL Macro."""
from dataclasses import dataclass, replace
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Settings:
    neutral: float = 7.0
    inflation_weight: float = .55
    gap_method: str = "carry"


GAMMA = .45
BASE = Settings()
SPECS = {
    "baseline": BASE,
    "neutral_6": replace(BASE, neutral=6.),
    "neutral_7p5": replace(BASE, neutral=7.5),
    "neutral_8": replace(BASE, neutral=8.),
    "neutral_8p5": replace(BASE, neutral=8.5),
    "expectations_0p35": replace(BASE, inflation_weight=.35),
    "expectations_0p75": replace(BASE, inflation_weight=.75),
    "gap_half_trend": replace(BASE, gap_method="half_trend"),
    "gap_zero": replace(BASE, gap_method="zero"),
}
GROUPS = {
    "neutral_selected": ["baseline", *[k for k in SPECS if k.startswith("neutral_")]],
    "expectations_selected": ["baseline", *[k for k in SPECS if k.startswith("expectations_")]],
    "gap_selected": ["baseline", *[k for k in SPECS if k.startswith("gap_")]],
}
HORIZONS = (1, 4, 8)


def initial_state(past, method):
    last_gap = past.gap.iloc[-2]
    gaps = {"carry": last_gap, "zero": 0.,
            "half_trend": last_gap+.5*(last_gap-past.gap.iloc[-3])}
    return (gaps[method],past.inflation_sa.iloc[-1],past.rate.iloc[-1])


def simulate(models, init, spec, h, gamma):
    x, inflation, rate = init
    answer = []
    target = models.TARGET
    for _ in range(h):
        expected = target + spec.inflation_weight * (inflation-target)
        real_gap = (rate-spec.neutral)-(expected-target)
        x = .65*x-.25*real_gap
        inflation = expected+.70*x+gamma*(np.logaddexp(x,-x)-np.log(2))
        desired = spec.neutral+models.PHI_PI*(inflation-target)+models.PHI_X*x
        rate = .75*rate+.25*desired
        answer.append((x,inflation,rate))
    return np.array(answer)


def summary(frame, key_columns):
    return (frame.groupby(key_columns,sort=False)
                 .error.agg(n="count",rmse=lambda x:np.sqrt(np.mean(x*x)),
                            mae=lambda x:x.abs().mean(),bias="mean")
                 .reset_index())


def run(model_path, out):
    sys.path.insert(0,str(model_path))
    from models import qpm_path
    import models
    import run as original

    panel, seasonal, _, _ = original.load_quarters()
    out.mkdir(parents=True,exist_ok=True)
    predicted = []
    for origin in panel.loc["2017Q4":].index:
        past = panel.loc[:origin]
        horizon = 8
        for name,spec in SPECS.items():
            init=initial_state(past,spec.gap_method)
            trajectory=simulate(models,init,spec,horizon,GAMMA)
            if name=="baseline":
                np.testing.assert_allclose(trajectory, qpm_path(init,horizon),atol=1e-12)
            vals=original.as_yoy(past.raw_q_log_ann.to_numpy(),trajectory[:,1],origin,seasonal)
            for h,fc in enumerate(vals,1):
                target=origin+h
                actual=panel.yoy.get(target,np.nan)
                predicted.append((origin,target,name,h,actual,fc,fc-actual,
                                  init[0],trajectory[h-1,2]))
    columns=["origin","target","spec","h","actual","forecast","error","initial_gap","forecast_rate"]
    all_runs=pd.DataFrame(predicted,columns=columns)
    test=all_runs[(all_runs.origin>=pd.Period("2020Q4")) & all_runs.error.notna() & all_runs.h.isin(HORIZONS)].copy()
    published=pd.read_csv(model_path/"results"/"backtest_predictions.csv")
    reference=published.loc[published.model.eq("QPM-A")].drop(columns="model")
    reference["origin"]=pd.PeriodIndex(reference.origin,freq="Q")
    reference["target"]=pd.PeriodIndex(reference.target,freq="Q")
    checked=reference.merge(test.loc[test.spec.eq("baseline")],on=["origin","target","h"],validate="one_to_one")
    assert len(checked)==len(reference)==59
    np.testing.assert_allclose(checked.forecast_x,checked.forecast_y,atol=1e-10)
    assert test.groupby(["spec","h"]).size().unstack().eq([23,20,16]).all().all()
    # Additional check of the functional form with gamma=0.
    init=initial_state(panel,"carry")
    np.testing.assert_allclose(simulate(models,init,BASE,8,0.),qpm_path(init,8,gamma=0.),atol=1e-12)
    latest=all_runs.loc[all_runs.origin==panel.index[-1]].copy()
    metrics=summary(test,["spec","h"])
    metrics.to_csv(out/"qpm_metrics.csv",index=False)
    latest.to_csv(out/"qpm_current_paths.csv",index=False)
    test.to_csv(out/"qpm_historical_predictions.csv",index=False)

    one_year=test[test.h.eq(4)]
    sensitivities={
        "all":one_year,
        "exclude_targets_2021_22":one_year[~one_year.target.dt.year.isin([2021,2022])],
        "exclude_origins_2021_22":one_year[~one_year.origin.dt.year.isin([2021,2022])],
    }
    periods=pd.concat([summary(f,["spec"]).assign(sample=label)
                       for label,f in sensitivities.items()],ignore_index=True)
    periods.to_csv(out/"qpm_period_sensitivity.csv",index=False)

    # At each forecast origin, an editable parameter is chosen by past one-year forecast errors
    # for which inflation at the target quarter is already observed at that origin.
    known=all_runs.loc[all_runs.h.eq(4)&all_runs.error.notna()]
    selections=[]
    for origin in list(test.origin.unique())+[panel.index[-1]]:
        for group, candidates in GROUPS.items():
            train=known.loc[(known.target<=origin)&known.spec.isin(candidates)]
            train_score=summary(train,["spec"]).set_index("spec")
            n=int(train_score.loc[candidates[0],"n"])
            assert train_score.n.eq(n).all() and n>=8
            best=min(candidates,key=lambda n:train_score.loc[n,"rmse"])
            for h in (4,5):
                record=all_runs.loc[(all_runs.origin==origin)&(all_runs.spec==best)&(all_runs.h==h)].iloc[0]
                selections.append({"origin":origin,"target":record.target,"group":group,"selected":best,
                                   "matured_forecasts":n,"h":h,"forecast":record.forecast,"error":record.error})
    decisions=pd.DataFrame(selections)
    decisions.to_csv(out/"qpm_expanding_choices.csv",index=False)
    online=summary(decisions[decisions.h.eq(4)&decisions.error.notna()],["group"])
    assert online.n.eq(20).all()
    online.to_csv(out/"qpm_expanding_metrics.csv",index=False)
    print("FIXED SCENARIOS, H4 / 2027Q4")
    print(metrics[metrics.h.eq(4)].merge(latest[latest.h.eq(5)][["spec","forecast","initial_gap"]],on="spec").round(4).to_string(index=False))
    print("PERIOD SENSITIVITY\n"+periods.round(4).to_string(index=False))
    print("SELECTION\n"+online.round(4).to_string(index=False))
    print(decisions[decisions.origin.eq(panel.index[-1])].round(4).to_string(index=False))
    print("STATE",initial_state(panel,"carry"),initial_state(panel,"half_trend"))
    print("RANGES",all_runs.groupby("spec").forecast.agg(["min","max"]).round(3).to_dict())


if __name__=="__main__":
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument("--wp12",type=Path,required=True,help="Path to the published WP-12 source and data")
    args.add_argument("--output",type=Path,required=True,help="Output directory")
    options=args.parse_args()
    run(options.wp12.resolve(),options.output.resolve())
