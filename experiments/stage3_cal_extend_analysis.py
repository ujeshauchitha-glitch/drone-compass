"""Amendment 4 analysis: benefit of the radical-pair channel versus sigma_rp over {0.03, 0.1, 0.3, 1, 2, 5, 10} deg,
same statistic and criterion as A2.3, baseline B_cal from the Amendment 3 grid."""
from __future__ import annotations

import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from experiments.stage3_analysis import CAPS, EPS_ROWS, M, N_BOOT, n_required, req_table  # noqa: E402

RES = ROOT / "results"
SETTINGS = [(0.1, 45.0), (0.5, 45.0), (2.0, 45.0), (0.5, 15.0), (0.5, 66.0)]


def fnum(x):
    try:
        return float(x)
    except ValueError:
        return float("nan")


def load(sfile, efile):
    rows = list(csv.DictReader(open(RES / sfile)))
    for r in rows:
        for k in list(r):
            if k not in ("setting", "arm", "group"):
                r[k] = fnum(r[k])
        r["id"] = int(r["id"])
    errs = defaultdict(dict)
    with gzip.open(RES / efile, "rt") as fh:
        rd = csv.reader(fh); next(rd)
        for cid, t, run, v in rd:
            errs[int(cid)].setdefault(int(t), []).append(float(v))
    return rows, {k: {t: np.array(v) for t, v in d.items()} for k, d in errs.items()}


def main():
    old, oerr = load("stage3_cal_summary.csv", "stage3_cal_yaw_errors.csv.gz")
    new, nerr = load("stage3_cal_extend_summary.csv", "stage3_cal_extend_yaw_errors.csv.gz")
    rng = np.random.default_rng(np.random.SeedSequence(20261013, spawn_key=(11,)))
    idx = rng.integers(0, M, (N_BOOT, M))
    wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi

    def red(eb, ex):
        eb, ex = wrap(eb), wrap(ex)
        rb, rx = np.sqrt(np.mean(eb**2)), np.sqrt(np.mean(ex**2))
        bb, bx = np.sqrt(np.mean(eb[idx] ** 2, 1)), np.sqrt(np.mean(ex[idx] ** 2, 1))
        return (rb - rx) / rb, float(np.percentile((bb - bx) / bb, 2.5)), np.degrees(rb), np.degrees(rx)

    key = lambda r: (r["sigma_d"], r["dip"], r["sigma_mag"])
    B = {key(r): (r, oerr) for r in old if r["arm"] == "B" and r["bias_dph"] == 10 and r["arw"] == 0.3}
    pool = [(r, oerr) for r in old if r["arm"] in "CD" and r["bias_dph"] == 10 and r["arw"] == 0.3 and (r["sigma_mag"], r["dip"]) in SETTINGS]
    pool += [(r, nerr) for r in new]
    req = req_table()
    out = []
    for r, errs in pool:
        b, berrs = B[key(r)]
        r60, c60, b60, x60 = red(berrs[b["id"]][60], errs[r["id"]][60])
        r600, c600, b600, x600 = red(berrs[b["id"]][600], errs[r["id"]][600])
        row = dict(arm=r["arm"], sigma_mag=r["sigma_mag"], dip=r["dip"], sigma_d=r["sigma_d"], sigma_rp_deg=r["sigma_rp_deg"],
                   rmse_B_60_deg=b60, rmse_X_60_deg=x60, reduction_60=r60, ci_lo_60=c60, rmse_B_600_deg=b600, rmse_X_600_deg=x600,
                   reduction_600=r600, ci_lo_600=c600, criterion_met=bool(r60 >= 0.2 and c60 > 0 and r600 >= 0.2 and c600 > 0),
                   new_value=bool(r["sigma_rp_deg"] <= 0.1), nees_600=r.get("nees_600", float("nan")))
        for en in EPS_ROWS:
            n, _ = n_required(r["sigma_rp_deg"], req[en])
            row[f"N_req_{en}"] = n
        out.append(row)
    out.sort(key=lambda x: (x["sigma_mag"], x["dip"], x["sigma_d"], x["arm"], -x["sigma_rp_deg"]))
    with open(RES / "stage3_cal_extend_decision_map.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

    summ = dict(n_new=sum(o["new_value"] for o in out), n_new_meeting=sum(o["new_value"] and o["criterion_met"] for o in out),
                n_union_meeting=sum(o["criterion_met"] for o in out), n_union=len(out))
    per = []
    for (smag, dip) in SETTINGS:
        for sd in (0.0, 2.0, 10.0):
            for arm in "CD":
                sub = sorted([o for o in out if o["sigma_mag"] == smag and o["dip"] == dip and o["sigma_d"] == sd and o["arm"] == arm],
                             key=lambda o: o["sigma_rp_deg"])
                met = [o["sigma_rp_deg"] for o in sub if o["criterion_met"]]
                per.append(dict(sigma_mag=smag, dip=dip, sigma_d=sd, arm=arm, largest_sigma_rp_meeting=max(met) if met else None,
                                smallest_tested=sub[0]["sigma_rp_deg"],
                                reduction_600_by_sigma_rp={str(o["sigma_rp_deg"]): round(o["reduction_600"], 3) for o in sub},
                                reduction_60_by_sigma_rp={str(o["sigma_rp_deg"]): round(o["reduction_60"], 3) for o in sub}))
    summ["per_setting"] = per
    nreq = {en: {str(s): n_required(s, req[en])[0] for s in (0.03, 0.1, 0.3)} for en in EPS_ROWS}
    summ["photons_per_element_by_contrast_row"] = nreq
    json.dump(summ, open(RES / "stage3_cal_extend_summary.json", "w"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 5, figsize=(14, 5.6), sharey="row")
    cols = {"C": "#0072B2", "D": "#D55E00"}
    for j, (smag, dip) in enumerate(SETTINGS):
        for i, t in enumerate((60, 600)):
            ax = axs[i, j]
            for arm in "CD":
                for sd, ls in ((0.0, "-"), (2.0, "--"), (10.0, ":")):
                    sub = sorted([o for o in out if o["sigma_mag"] == smag and o["dip"] == dip and o["sigma_d"] == sd and o["arm"] == arm], key=lambda o: o["sigma_rp_deg"])
                    ax.semilogx([o["sigma_rp_deg"] for o in sub], [100 * o[f"reduction_{t}"] for o in sub], ls, color=cols[arm], label=f"{arm}, sigma_d={sd:g}" if j == 0 and i == 0 else None)
            ax.axhline(20, color="crimson", lw=.8); ax.axhline(0, color="grey", lw=.6); ax.grid(alpha=.3, which="both")
            ax.set_title(f"{smag:g} uT, dip {dip:g}", fontsize=8)
            if i == 1:
                ax.set_xlabel("sigma_rp per axis (deg)", fontsize=8)
            if j == 0:
                ax.set_ylabel(f"yaw-RMSE reduction at {t} s (%)", fontsize=8)
    axs[0, 0].legend(fontsize=6)
    fig.tight_layout(); fig.savefig(RES / "fig_stage3_cal_extend.png", dpi=150); plt.close(fig)
    print(json.dumps({k: summ[k] for k in ("n_new", "n_new_meeting", "n_union_meeting", "n_union")}))


if __name__ == "__main__":
    main()
