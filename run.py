"""Reproduce the DEL Macro Russia pilot from the frozen input CSV files."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from models import (TARGET, NEUTRAL, QPM_GAMMA, fit_arima, arima_path, fit_var, var_path,
                    variance_shares, nk_solution, dsge_path, qpm_path)

ROOT = Path(__file__).resolve().parent
DATA, OUT = ROOT / "data", ROOT / "results"
ORDER = ["gap", "inflation_sa", "rate"]

def load_quarters():
    prices = pd.read_csv(DATA / "cpi_monthly.csv")
    prices.index = pd.PeriodIndex(prices.month, freq="M")
    rates = pd.read_csv(DATA / "cbr_monthly.csv")
    rates.index = pd.PeriodIndex(rates.month, freq="M")
    for index in [prices.index, rates.index]:
        assert index.equals(pd.period_range(index[0], index[-1], freq="M"))
    monthly = np.log(prices.index_prev_100/100)
    group = monthly.groupby(monthly.index.asfreq("Q"))
    raw = 400*group.sum()
    raw = raw[group.size() == 3]
    ref = raw.loc["2005Q1":"2013Q4"]
    seasonal = ref.groupby(ref.index.quarter).mean() - ref.mean()
    gdp = pd.read_csv(DATA / "gdp_quarterly.csv")
    gdp.index = pd.PeriodIndex(gdp.quarter, freq="Q")
    assert gdp.index.equals(pd.period_range(gdp.index[0],gdp.index[-1],freq="Q"))
    levels = 100*np.log(gdp.real_gdp_sa_bn_rub_2021.values)
    gaps = []
    for t in range(1, len(levels)+1):
        diff2 = np.diff(np.eye(t), n=2, axis=0)
        trend = np.linalg.solve(np.eye(t) + 1600*diff2.T@diff2, levels[:t])
        gaps.append(levels[t-1]-trend[-1])
    end = rates[rates.index.month % 3 == 0].copy()
    end.index = end.index.asfreq("Q")
    panel = pd.DataFrame({"raw_q_log_ann": raw, "inflation_sa": raw-seasonal.loc[raw.index.quarter].values,
                          "gap": pd.Series(gaps, index=gdp.index), "rate":end.key_rate_end, "yoy":end.cpi_yoy})
    comparable = 100*np.expm1(panel.raw_q_log_ann.rolling(4).sum()/400)
    error = (comparable - panel.yoy).abs().max()
    assert error < .12, f"CPI cross-check failed {error:.3f}"
    panel = panel.loc["2014Q1":].copy()
    assert not panel[["rate","yoy","inflation_sa"]].isna().any().any()
    assert panel.gap.iloc[:-1].notna().all() and pd.isna(panel.gap.iloc[-1])
    return panel, seasonal, rates, float(error)

def as_yoy(raw_history, future_sa, origin, seasonal):
    horizon = pd.period_range(origin+1, periods=len(future_sa), freq="Q")
    raw_future = future_sa + seasonal.loc[horizon.quarter].to_numpy()
    window = np.r_[raw_history[-3:], raw_future]
    return 100*np.expm1(np.convolve(window,np.ones(4),mode="valid")/400)

def estimate_at(panel, seasonal, t, h):
    past = panel.iloc[:t+1]
    z = past[ORDER].to_numpy(copy=True)
    # At every origin emulate the missing current-quarter GDP release.
    z[-1,0] = z[-2,0]
    ar, var = fit_arima(z[:,1]), fit_var(z[:-1])
    base = {"ARIMA": arima_path(z[:,1], ar, h), "VAR": var_path(z, var, h)[:,1],
            "DSGE": dsge_path(z[-1], h)[:,1], "QPM-L": qpm_path(z[-1], h, gamma=0)[:,1],
            "QPM-A": qpm_path(z[-1], h)[:,1]}
    forecasts = {k:as_yoy(past.raw_q_log_ann.to_numpy(), v, past.index[-1], seasonal) for k,v in base.items()}
    forecasts["Naive"] = np.repeat(past.yoy.iloc[-1], h)
    return forecasts, z, ar, var

def portmanteau(residuals, lag=6):
    r = residuals - np.mean(residuals)
    acf = [(r[j:]@r[:-j])/(r@r) for j in range(1, lag+1)]
    n = len(r)
    return {"lag":lag, "acf":list(acf),
            "Q":float(n*(n+2)*sum(v*v/(n-i) for i,v in enumerate(acf,1)))}

def event_regressions(rates):
    """Descriptive event-month projections. Bartlett HAC in calendar time."""
    events = pd.read_csv(DATA / "ofz_events.csv", parse_dates=["decision_date"])
    events.index = events.decision_date.dt.to_period("M")
    group = events.shock_pp.groupby(level=0)
    sums = group.sum(min_count=1)
    sums = sums[group.count()==group.size()]
    out = []
    for h in (3,6,12):
        df = pd.DataFrame({"shock":sums, "lhs":rates.cpi_yoy.shift(-h)-rates.cpi_yoy.shift(1),
                           "prev":rates.cpi_yoy.shift(1),"momentum":rates.cpi_yoy.shift(1)-rates.cpi_yoy.shift(4)}).dropna()
        s = df.shock.to_numpy()
        X = np.column_stack([np.ones(len(df)), np.maximum(s,0), np.minimum(s,0), df.prev, df.momentum])
        y = df.lhs.to_numpy()
        co = np.linalg.lstsq(X,y,rcond=None)[0]
        assert np.linalg.matrix_rank(X)==X.shape[1]
        score = X*(y-X@co)[:,None]
        distances = abs(np.subtract.outer(df.index.asi8,df.index.asi8))
        weights = np.maximum(0,1-distances/(h+2))
        bread = np.linalg.inv(X.T@X)
        cov = bread @ (score.T @ weights @ score) @ bread * len(y)/(len(y)-X.shape[1])
        contrast = np.array([0,1,-1,0,0])
        a = float(contrast@co)
        se = float(np.sqrt(max(0,contrast@cov@contrast)))
        out.append(dict(months_ahead=h, event_months=len(y),positive=int(sum(s>0)),negative=int(sum(s<0)),
                        zero=int(sum(s==0)),rise_1pp=co[1],cut_1pp=-co[2],sum_effects=a,
                        approx_low95=a-1.96*se,approx_high95=a+1.96*se))
    return pd.DataFrame(out)

def main():
    OUT.mkdir(exist_ok=True)
    panel, seasonal, rates, cross_error = load_quarters()
    panel.to_csv(OUT/"quarterly_panel.csv",index_label="quarter")
    errors = []
    for t in range(panel.index.get_loc("2020Q4"),len(panel)-1):
        fc, *_ = estimate_at(panel, seasonal, t, 8)
        for h in [1,4,8]:
            if t+h >= len(panel):
                continue
            for name, path in fc.items():
                actual = panel.yoy.iloc[t+h]
                errors.append((panel.index[t],panel.index[t+h],name,h,actual,path[h-1],path[h-1]-actual))
    scores = pd.DataFrame(errors,columns=["origin","target","model","h","actual","forecast","error"])
    scores.to_csv(OUT/"backtest_predictions.csv",index=False)
    metrics = scores.groupby(["h","model"]).error.agg(n="count",mae=lambda s:s.abs().mean(),
                                    rmse=lambda s:np.sqrt((s*s).mean()),bias="mean")
    metrics.to_csv(OUT/"backtest_metrics.csv")
    fc,z,ar,var = estimate_at(panel,seasonal,len(panel)-1,8)
    origin = panel.index[-1]
    forecast = pd.DataFrame(fc,index=pd.period_range(origin+1,periods=8,freq="Q"))
    forecast.to_csv(OUT/"forecast_yoy.csv",index_label="quarter")
    profiles = {"VAR":lambda e:var_path(z,var,12,e),"DSGE":lambda e:dsge_path(z[-1],12,e),
                "QPM-L":lambda e:qpm_path(z[-1],12,e,0),"QPM-A":lambda e:qpm_path(z[-1],12,e),
                "QPM-reverse":lambda e:qpm_path(z[-1],12,e,-QPM_GAMMA)}
    rows = []
    for name,simulate in profiles.items():
        base,up,down = [simulate(shock) for shock in [0.,1.,-1.]]
        yoy = [as_yoy(panel.raw_q_log_ann.to_numpy(),path[:,1],origin,seasonal) for path in [base,up,down]]
        for j in range(12):
            rows.append(dict(model=name,q_after_shock=j,quarter=str(origin+j+1),
                             pi_ann_rise=(up-base)[j,1],pi_ann_cut=(down-base)[j,1],
                             pi_ann_sum=(up+down-2*base)[j,1],yoy_rise=yoy[1][j]-yoy[0][j],
                             yoy_cut=yoy[2][j]-yoy[0][j],gap_rise=(up-base)[j,0],
                             gap_cut=(down-base)[j,0],rate_rise=(up-base)[j,2],rate_cut=(down-base)[j,2]))
        assert np.isclose((up-base)[0,2],1) and np.isclose((down-base)[0,2],-1)
        if name in ["VAR","DSGE","QPM-L"]:
            assert np.max(abs(up+down-2*base)) < 1e-8
    pd.DataFrame(rows).to_csv(OUT/"paired_shocks.csv",index=False)
    fevd = variance_shares(var,12)
    assert np.allclose(fevd.sum(axis=2),1)
    pd.DataFrame([(h+1,ORDER[k],*fevd[h,k]) for h in range(12) for k in range(3)],
                 columns=["h","variable","gap_shock","inflation_shock","rate_shock"]).to_csv(OUT/"var_fevd.csv",index=False)
    event_regressions(rates).to_csv(OUT/"ofz_asymmetry.csv",index=False)
    diagnostics = dict(origin=str(origin), observations=len(panel), last_complete_gdp=str(panel.gap.last_valid_index()),
        last_state=z[-1].tolist(), target_log=TARGET, neutral_nominal=NEUTRAL,
        seasonal_factors=seasonal.to_dict(), crosscheck_max_yoy_diff_pp=cross_error,
        arima={k:v for k,v in ar.items() if k not in ["ar","residuals"]}, ar=ar["ar"].tolist(),
        arima_portmanteau=portmanteau(ar["residuals"]), var_bic=var["bic"], var_lag=var["p"],
        var_radius=var["radius"], var_intercept=var["intercept"].tolist(),var_coefficients=var["mats"].tolist(),
        var_cholesky=var["chol"].tolist(),var_infl_portmanteau=portmanteau(var["residuals"][:,1]),
        bk_root_moduli=nk_solution()[2].tolist())
    (OUT/"diagnostics.json").write_text(json.dumps(diagnostics,ensure_ascii=False,indent=2),encoding="utf-8")
    print(forecast.round(2).to_string()); print(metrics.round(2).to_string())

if __name__=="__main__":
    main()
