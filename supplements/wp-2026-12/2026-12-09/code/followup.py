"""Regenerate the expanded OFZ calendar and the four-variant QPM pilot."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd


def event_estimates(original, events, rates, output):
    recorded = pd.read_csv(original.OUT / "ofz_asymmetry.csv")
    baseline = original.event_regressions(rates)
    np.testing.assert_allclose(baseline, recorded, atol=1e-10, rtol=0)
    expanded = events.rename(columns={"ofz_3m_change_pp": "shock_pp"})
    assert len(expanded) == 50 and expanded.shock_pp.count() == 48
    assert sum(expanded.key_rate_change_pp.eq(0)) == 17
    series = [baseline.assign(sample="WP12")]
    original_input = original.DATA
    try:
        with TemporaryDirectory() as temp:
            original.DATA = Path(temp)
            for label, frame in [
                ("expanded", expanded),
                ("without 2024-12-20", expanded.loc[expanded.decision_date.ne("2024-12-20")]),
                ("without 2023-08", expanded.loc[~expanded.decision_date.str.startswith("2023-08")]),
            ]:
                frame[["decision_date", "shock_pp"]].to_csv(original.DATA / "ofz_events.csv", index=False)
                series.append(original.event_regressions(rates).assign(sample=label))
    finally:
        original.DATA = original_input
    assert list(series[1].event_months) == [44, 42, 38]
    pd.concat(series, ignore_index=True).to_csv(output / "calendar_projections.csv", index=False)


def path(models, init, h, gamma, residual=0., persistence=0., shock=0.):
    gap, inflation, rate = init
    steps = []
    for step in range(h):
        expected = models.TARGET + .55 * (inflation - models.TARGET)
        real_gap = (rate - models.NEUTRAL) - (expected - models.TARGET)
        gap = .65 * gap - .25 * real_gap
        residual *= persistence
        curvature = np.logaddexp(gap, -gap) - np.log(2.)
        inflation = expected + .70*gap + gamma*curvature + residual
        desired = models.NEUTRAL + models.PHI_PI*(inflation-models.TARGET) + models.PHI_X*gap
        rate = .75*rate + .25*desired + (shock if step == 0 else 0.)
        steps.append((gap, inflation, rate))
    return np.array(steps)


def initial(models, past, gamma):
    gap = past.gap.iloc[-2]
    expected = models.TARGET + .55*(past.inflation_sa.iloc[-2]-models.TARGET)
    actual = past.inflation_sa.iloc[-1]
    curvature = np.logaddexp(gap, -gap) - np.log(2.)
    residual = actual - (expected + .70*gap + gamma*curvature)
    return (gap, actual, past.rate.iloc[-1]), residual


def pilot(original, models, panel, seasonal, output):
    orig_preds = pd.read_csv(original.OUT / "backtest_predictions.csv")
    metrics, paths, pair_rows = [], [], []
    entries = [("QPM-L", 0.), ("QPM-A", .45)]
    for name, gamma in entries:
        for rho in (0., .25, .5, .75):
            records = []
            for origin in panel.loc["2020Q4":].index:
                past = panel.loc[:origin]
                state, resid = initial(models, past, gamma)
                pred = path(models, state, 8, gamma, resid, rho)
                if rho == 0:
                    np.testing.assert_allclose(pred, models.qpm_path(state, 8, gamma=gamma), atol=1e-12)
                yoy = original.as_yoy(past.raw_q_log_ann.to_numpy(), pred[:, 1], origin, seasonal)
                if origin == panel.index[-1]:
                    paths.extend((name,gamma,rho,str(origin+h),h,value) for h,value in enumerate(yoy,1))
                for h in (1, 4, 8):
                    if origin+h in panel.index:
                        records.append((str(origin),h,yoy[h-1]-panel.yoy.loc[origin+h]))
            forecast = pd.DataFrame(records, columns=["origin","h","error"])
            if rho == 0:
                known = orig_preds.loc[orig_preds.model.eq(name)]
                merged = forecast.merge(known, on=["origin","h"], validate="one_to_one")
                assert len(merged) == len(known) == len(forecast) == 59
                np.testing.assert_allclose(merged.error_x, merged.error_y, atol=1e-10)
            for h, sample in forecast.groupby("h"):
                err = sample.error
                metrics.append((name,gamma,rho,h,len(err),np.sqrt((err**2).mean()),err.abs().mean(),err.mean()))
            if rho not in (0., .5):
                continue
            state, resid = initial(models, panel, gamma)
            for gap in (-2., 0., 2.):
                start = (gap,*state[1:])
                trajectories = [path(models,start,9,gamma,resid,rho,shock) for shock in (0.,1.,-1.)]
                if not gamma:
                    np.testing.assert_allclose(trajectories[1]+trajectories[2],2*trajectories[0],atol=1e-12)
                yoy = [original.as_yoy(panel.raw_q_log_ann.to_numpy(),p[:,1],panel.index[-1],seasonal) for p in trajectories]
                up, down = yoy[1]-yoy[0], yoy[2]-yoy[0]
                up_peak, down_peak = np.argmax(abs(up)), np.argmax(abs(down))
                pair_rows.extend((gap,name,gamma,rho,h,up[h],down[h],up[h]+down[h],up_peak,down_peak,up[up_peak],down[down_peak])
                                 for h in range(9))

    pd.DataFrame(metrics,columns=["model","gamma","rho","horizon_quarters","forecast_n","rmse_pp","mae_pp","mean_error_pp"]).to_csv(output/"pilot_forecast_metrics.csv",index=False)
    pd.DataFrame(paths,columns=["model","gamma","rho","target","horizon_quarters","inflation_yoy_pct"]).to_csv(output/"pilot_forecast_paths.csv",index=False)
    pair_columns = ["output_gap_pct","model","gamma","rho","quarters_after_shock","up_1pp_yoy_pp","down_1pp_yoy_pp",
                    "sum_yoy_pp","peak_up_q0_q8","peak_down_q0_q8","peak_up_yoy_pp","peak_down_yoy_pp"]
    pd.DataFrame(pair_rows,columns=pair_columns).to_csv(output/"pilot_paired_scenarios.csv",index=False)
