"""Predict survival with two pretrained models, SurvivalPFN and SurvPFN.

Usage: python survival_foundation_models.py WORKDIR

WORKDIR holds times.csv (column `time`) and, for each job, <job>_train.csv
(columns time, event, then predictors) and <job>_test.csv (predictors only).
The script writes <job>_<model>.csv: one row per test patient, one column per
time, containing the predicted probability of surviving beyond that time.

Everything runs locally. The only download is the model weights, pinned to a
fixed revision. Neither model is trained or tuned on the data: the training
patients are passed as context.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from huggingface_hub import hf_hub_download

warnings.filterwarnings("ignore")
torch.manual_seed(42)

SURVPFN_MAX_FEATURES = 10  # range used in its pretraining


def load_models():
    from SurvPFN import SurvPFN
    from survivalpfn import SurvivalEstimator

    a = hf_hub_download("shi-ang/SurvivalPFN", "survivalpfn_v0.1.pt",
                        revision="a4ccf9950c73723ca20296f624e649f344e2165a")
    b = hf_hub_download("samuelboehm/SurvPFN", "survpfn_nr.pt",
                        revision="6225cc4c8ccbc3c4c0114d29beb45e7ff88230f9")
    return (SurvivalEstimator(device="cpu", model_path=a),
            SurvPFN(model_path=b, device="cpu"))


def main(workdir):
    from sksurv.util import Surv

    survivalpfn, survpfn = load_models()
    times = pd.read_csv(workdir / "times.csv")["time"].to_numpy(dtype=np.float32)
    for train_file in sorted(workdir.glob("*_train.csv")):
        job = train_file.name.removesuffix("_train.csv")
        train = pd.read_csv(train_file)
        test = pd.read_csv(workdir / f"{job}_test.csv")
        predictors = [c for c in train.columns if c not in ("time", "event")]
        assert predictors == list(test.columns), "train and test columns differ"
        # Scale with training values only.
        center, scale = train[predictors].mean(), train[predictors].std().replace(0, 1)
        x = ((train[predictors] - center) / scale).to_numpy(np.float32)
        z = ((test - center) / scale).to_numpy(np.float32)
        time = train["time"].to_numpy(np.float32)
        event = train["event"].to_numpy(np.float32)

        survivalpfn.fit(X=x, delta=event, T=time)
        out = {"SurvivalPFN": survivalpfn.S(z, times)}
        if len(predictors) <= SURVPFN_MAX_FEATURES:
            survpfn.fit(x, Surv.from_arrays(event=event.astype(bool), time=time))
            curves = survpfn.predict_survival_function(z)
            out["SurvPFN"] = np.stack([f(times) for f in curves])
        for name, surv in out.items():
            assert surv.shape == (len(z), len(times)) and np.isfinite(surv).all()
            pd.DataFrame(surv).to_csv(workdir / f"{job}_{name}.csv", index=False)
        print("done", job, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
