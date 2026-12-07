"""Amendment 4: calibrated study extended to sigma_rp in {0.1, 0.03} deg (arms C, D), 60 configurations, <= 2 workers.
Baseline B_cal comes from the Amendment 3 grid (same scenario, same common random numbers, same 200 runs)."""
from __future__ import annotations

import csv
import gzip
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from nav import attitude as A  # noqa: E402
from nav.attitude_cal import run_filter_cal  # noqa: E402

RES = ROOT / "results"
M = 200
SIG_RP = (0.1, 0.03)
SIG_D = (0.0, 2.0, 10.0)
SETTINGS = [(0.1, 45.0), (0.5, 45.0), (2.0, 45.0), (0.5, 15.0), (0.5, 66.0)]  # (sigma_mag, dip)
_SC = _RND = None


def _init():
    global _SC, _RND
    _SC, _RND = A.Scenario(), A.Randoms(M)


def configs():
    out = []
    for (smag, dip), sd, arm, srp in product(SETTINGS, SIG_D, "CD", SIG_RP):
        out.append(dict(arm=arm, bias_dph=10.0, arw=0.3, sigma_d=sd, dip=dip, sigma_mag=smag, sigma_rp_deg=srp))
    for i, c in enumerate(out):
        c["id"] = i
    return out


def run_one(c):
    cfg = A.default_cfg(bias_dph=c["bias_dph"], arw=c["arw"], sigma_d=c["sigma_d"], dip=c["dip"], sigma_mag=c["sigma_mag"],
                        sigma_rp_deg=c["sigma_rp_deg"], soft_iron=True)
    e = run_filter_cal(c["arm"], cfg, _SC, _RND, nees_steps=(6000,))
    y = e["yaw_err"]
    return dict(id=c["id"], e60=y[:, 600].tolist(), e600=y[:, 6000].tolist(), rmse_60=A.yaw_rmse(y, 60.0), rmse_600=A.yaw_rmse(y, 600.0),
                nees_600=float(e["nees"][6000].mean()))


def main():
    t0 = time.time()
    cfgs = configs()
    print(f"{len(cfgs)} configurations; estimated ~{len(cfgs) * 27 / 2 / 60:.0f} min with 2 workers", flush=True)
    with ProcessPoolExecutor(max_workers=2, initializer=_init) as ex:
        res = {r["id"]: r for r in ex.map(run_one, cfgs, chunksize=1)}
    rows = []
    for c in cfgs:
        row = dict(c); row.update({k: res[c["id"]][k] for k in ("rmse_60", "rmse_600", "nees_600")}); rows.append(row)
    with open(RES / "stage3_cal_extend_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with gzip.open(RES / "stage3_cal_extend_yaw_errors.csv.gz", "wt", newline="") as fh:
        w = csv.writer(fh); w.writerow(["id", "t_s", "run", "yaw_err_rad"])
        for c in cfgs:
            for t_s, key in ((60, "e60"), (600, "e600")):
                for run, v in enumerate(res[c["id"]][key]):
                    w.writerow([c["id"], t_s, run, f"{v:.9g}"])
    print("done", f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
