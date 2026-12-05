"""Conditional VARX(1) for the external scenario. Model inputs are frozen in data/."""
from pathlib import Path
from urllib.request import urlopen
from xml.etree import ElementTree
from io import BytesIO
import sys
import numpy as np
import pandas as pd
from run import load_quarters, as_yoy, DATA, OUT, ORDER

FRED = "https://fred.stlouisfed.org/graph/fredgraph.csv?id=MCOILBRENTEU"
CBR = "https://www.cbr.ru/scripts/XML_dynamic.asp?date_req1=01/01/2013&date_req2=30/09/2026&VAL_NM_RQ=R01235"

def freeze():
    brent = pd.read_csv(BytesIO(urlopen(FRED, timeout=35).read()), index_col=0, parse_dates=True).iloc[:,0]
    brent = brent.loc["2013-01":"2026-09"].dropna()
    assert len(brent)==165
    brent = brent.groupby(brent.index.to_period("Q")).mean()
    root = ElementTree.fromstring(urlopen(CBR,timeout=40).read())
    records = [(pd.to_datetime(r.attrib["Date"],dayfirst=True),
                float(r.findtext("Value").replace(",","."))/int(r.findtext("Nominal"))) for r in root]
    fx = pd.DataFrame(records,columns=["date","usd_rub"]).set_index("date").sort_index()
    ends = fx.groupby(fx.index.to_period("Q")).last()
    rates = pd.concat([brent.rename("brent_usd_per_bbl"),ends],axis=1)
    assert len(rates) == 55 and rates.notna().all().all()
    rates.to_csv(DATA/"external_quarterly.csv",index_label="quarter")

def main():
    panel, seasonal, _, _ = load_quarters()
    ext = pd.read_csv(DATA/"external_quarterly.csv")
    ext.index = pd.PeriodIndex(ext.quarter,freq="Q")
    changes = 100*np.log(ext[["usd_rub","brent_usd_per_bbl"]]).diff()
    df = panel.join(changes)
    z = df[["usd_rub",*ORDER]].to_numpy(copy=True)
    z[-1,1] = z[-2,1]
    # Exclude origin-quarter GDP proxy from parameter fitting.
    X = np.column_stack([np.ones(len(z)-2),z[:-2],df.brent_usd_per_bbl.iloc[1:-1]])
    co = np.linalg.lstsq(X,z[1:-1],rcond=None)[0]
    radius=max(abs(np.linalg.eigvals(co[1:-1].T)))
    assert radius<1
    baseprice=ext.brent_usd_per_bbl.iloc[-1]
    basefx=ext.usd_rub.iloc[-1]
    origin=panel.index[-1]
    results=[]
    for change in [0.,.10,-.10]:
        state=z[-1].copy()
        fx=basefx
        path=[]
        for h in range(8):
            oil_growth=100*np.log1p(change) if h==0 else 0.
            state=np.r_[1.,state,oil_growth]@co
            fx*=np.exp(state[0]/100)
            path.append([origin+h+1,change,baseprice*(1+change),fx,*state[1:]])
        frame=pd.DataFrame(path,columns=["quarter","oil_shift","brent","usd_rub","gap","inflation_sa","rate"])
        frame["inflation_yoy"]=as_yoy(panel.raw_q_log_ann.to_numpy(),frame.inflation_sa.to_numpy(),origin,seasonal)
        results.append(frame)
    out=pd.concat(results,ignore_index=True)
    out.to_csv(OUT/"oil_fx_scenarios.csv",index=False)
    pd.DataFrame(co, index=["constant","lag_fx_growth","lag_gap","lag_pi","lag_rate","oil_growth"],
                 columns=["fx_growth","gap","pi","rate"]).to_csv(OUT/"oil_fx_coefficients.csv")
    print(f"VARX spectral radius {radius:.4f}",out[out.quarter==origin+4].to_string(index=False, float_format=lambda v:f"{v:.3f}"),sep="\n")

if __name__=="__main__":
    if "--refresh" in sys.argv:
        freeze()
    main()
