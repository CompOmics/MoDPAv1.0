"""Detection-only reference: binary detection matrix of a grid's input and its PTM-pair scores.

    python make_detection_matrix.py GRID [--skip-sdcorr]
    e.g. python make_detection_matrix.py 2026-11-17-CombinedFractions2

GRID is a grid-search folder in 2-VAE-code (or a path to one) that holds original.pkl.gz, the
input matrix its models were trained on. Into GRID-detection-only/ next to it, the script:

1. checks that original.pkl.gz is the training input (its shape and number of missing values
   against the provenance.json of one model folder of the grid);
2. writes detection.pkl.gz, the same matrix with every measured value set to 1 and every missing
   value left as NaN, so only which runs detected each PTM event is kept;
3. runs calculate_cosine_null_baseline.py on it (cosine with a Gaussian null);
4. runs calculate_sdcorr_baseline.py on it (signed distance correlation). With missing values set
   to 0 this takes hours for about 9,000 PTM events; --skip-sdcorr leaves it out.

Both scoring scripts run with their defaults (missing values set to 0, as in the VAE input).
These are the _baseline versions: calculate_cosine_null.py and calculate_sdcorr.py score a VAE
latent space, not a matrix. A step whose output already exists is skipped.

Build the network with build_modpa_network.py; the literature search of the detection-only
reference is in 3-PTM-pairs-annotation/work_noffpe/.
"""
import argparse
import json
import pathlib
import subprocess
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("grid", help="grid-search folder in 2-VAE-code, or a path to one")
    p.add_argument("--skip-sdcorr", action="store_true", help="do not run calculate_sdcorr_baseline.py")
    args = p.parse_args()
    grid = pathlib.Path(args.grid)
    grid = grid if grid.is_dir() else HERE / args.grid
    out = grid.with_name(grid.name + "-detection-only")
    out.mkdir(exist_ok=True)

    # ---- 1. input check against the training provenance
    df = pd.read_pickle(grid / "original.pkl.gz")
    prov = json.loads(next(grid.glob("*/provenance.json")).read_text())
    n_missing = int(df.isna().sum().sum())
    print(f"input {df.shape}, missing {n_missing}; training {tuple(prov['input_shape'])}, "
          f"missing {prov['n_missing']}", flush=True)
    assert tuple(prov["input_shape"]) == df.shape and prov["n_missing"] == n_missing, \
        "original.pkl.gz is not the matrix the grid was trained on"

    # ---- 2. binary detection matrix: 1 = measured, NaN = not measured
    det = out / "detection.pkl.gz"
    if det.exists():
        print(f"{det} exists, kept")
    else:
        obs = df.notna()
        obs.astype(float).where(obs).to_pickle(det)
        print(f"wrote {det}: {int(obs.values.sum())} detections")

    # ---- 3. cosine with Gaussian null
    if list(out.glob("*-baseline-detection-cosine-zero-gaussian.parquet")):
        print("cosine association list exists, skipped")
    else:
        subprocess.run([sys.executable, str(HERE / "calculate_cosine_null_baseline.py"), str(det),
                        "--out-dir", str(out)], check=True)

    # ---- 4. signed distance correlation
    if args.skip_sdcorr:
        print("signed distance correlation skipped (--skip-sdcorr)")
    elif list(out.glob("*-baseline-detection-zero-signed-distances.csv.gz")):
        print("signed distance correlation exists, skipped")
    else:
        subprocess.run([sys.executable, str(HERE / "calculate_sdcorr_baseline.py"), str(det),
                        "--out-dir", str(out)], check=True)
    print("done:", out)


if __name__ == "__main__":
    main()
