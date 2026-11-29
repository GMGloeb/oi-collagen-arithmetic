"""Red team step 4b: verification of the reported holdout numbers for the pre-registered models only
(B2, B2+F1, B2+F2; no new feature sets, no new hypotheses). Fit on all development units, score the holdout once
per configuration. Purpose: (i) reproduce the analyst's holdout AUROCs with independent code at the analyst's
selected penalties (B2 C=0.1, B2+F1 C=0.1, B2+F2 C=100, from p3_results.json final_model_coefficients);
(ii) show the sensitivity of the H2 holdout Δ to the penalty (B2+F2 at B2's C); (iii) own inner-CV choice.
Diagnostic only: it cannot change any verdict (H2 already fails the dev criteria).
"""
import json
import os

import numpy as np

import rt_common as R

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    u, FS = R.build()
    dev = R.labelled(u[u.holdout == 0]).reset_index(drop=True)
    ho = R.labelled(u[u.holdout == 1]).reset_index(drop=True)
    yd, yh = dev.y.to_numpy(), ho.y.to_numpy()
    out = {"n_holdout_pos": int(yh.sum()), "n_holdout_pop": int((yh == 0).sum())}
    ph = {}
    for name, C in (("B2", 0.1), ("B2+F1", 0.1), ("B2+F2", 100.0), ("B2+F2", 0.1), ("B2", 100.0)):
        cols = FS[name]
        p, _ = R.fit_predict(dev[cols].to_numpy(float), yd, dev.block_id.to_numpy(), ho[cols].to_numpy(float), C=C)
        ph[f"{name}@C={C:g}"] = p
    for name in ("B2", "B2+F1", "B2+F2"):
        cols = FS[name]
        p, C = R.fit_predict(dev[cols].to_numpy(float), yd, dev.block_id.to_numpy(), ho[cols].to_numpy(float), C=None,
                             seed=12345)
        ph[f"{name}@own_innerCV(C={C:g})"] = p
    out["auroc"] = {k: float(R.auc(yh, v)) for k, v in ph.items()}
    a = out["auroc"]
    out["delta_H2_analyst_C"] = a["B2+F2@C=100"] - a["B2@C=0.1"]
    out["delta_H1_analyst_C"] = a["B2+F1@C=0.1"] - a["B2@C=0.1"]
    out["delta_H2_same_C_0.1"] = a["B2+F2@C=0.1"] - a["B2@C=0.1"]
    out["delta_H2_same_C_100"] = a["B2+F2@C=100"] - a["B2@C=100"]
    own = {k.split("@")[0]: v for k, v in a.items() if "own" in k}
    out["delta_H2_own_innerCV"] = own["B2+F2"] - own["B2"]
    out["delta_H1_own_innerCV"] = own["B2+F1"] - own["B2"]
    p3 = json.load(open(os.path.join(HERE, "..", "tables", "p3_results.json")))
    out["analyst_holdout_auroc"] = p3["holdout_lr"]["auroc"]
    json.dump(out, open(os.path.join(HERE, "rt06_holdout_diag.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
