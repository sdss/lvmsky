"""Compare smooth hybrid fits and their agreement with the notebook's ML output.

Run from the repository root with PYTHONPATH=skysub. Use the saved
far_pointwise.csv, or run the notebook and pass its model_cv and current_measure
cache paths with --ml-cache and --current-cache. Use the model_cv cache
reported in the same-night comparison, with the five night-grouped folds.
Only load cache files from a trusted run of the notebook.
"""
import argparse
import json
from pathlib import Path
import pickle

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits

import geocoronal_context_model as context
import geocoronal_physical_model as physical
from geocoronal_semi_empirical import feature_blocks, fit_correction, fold_physics


HERE = Path(__file__).resolve().parent
SKYSUB = HERE.parents[1] / "skysub"
MODELS = ("geometry", "geometry_time", "geometry_solar", "coupled")


def load():
    notebook = json.loads((SKYSUB / "geocoronal_model.ipynb").read_text())
    inputs = pd.read_csv(SKYSUB / "geocoronal_flux_far_sky.csv")
    cell = next(c for c in notebook["cells"] if "".join(c["source"]).startswith("# ---- baseline data set"))
    scope = dict(np=np, pd=pd, gcm=context, FLUX_UNIT=1e-16, geocoronal_flux_far_sky=inputs)
    exec(compile("".join(cell["source"]), "notebook far-sky selection", "exec"), scope)
    frame = context.add_context_columns(scope["data"])
    return frame


def load_comparison(d, args, physical_total, physical_geo):
    if args.ml_cache is None:
        scored = pd.read_csv(args.pointwise)
        index = pd.Index(d.row).get_indexer(scored.row)
        if np.any(index < 0):
            raise ValueError("The comparison CSV and the notebook selection disagree.")
        np.testing.assert_array_equal(d.expnum.iloc[index], scored.expnum)
        np.testing.assert_allclose(d.R.iloc[index], scored.R, atol=1e-9, rtol=0)
        np.testing.assert_array_equal(d.fold.iloc[index], scored.fold)
        np.testing.assert_allclose(physical_geo[index], scored.phys_context_geo_R, atol=1e-5, rtol=0)
        return scored, index

    with args.current_cache.open("rb") as file:
        current = pickle.load(file).iloc[d.row].reset_index(drop=True)
    with args.ml_cache.open("rb") as file:
        ml = pickle.load(file)
    conversion = d.R / d.flux
    current_flux = current.c_flux * conversion
    current_err = current.c_flux_err * conversion
    index = np.flatnonzero(current.c_ok & np.isfinite(current_flux) & current_err.gt(0) & current_err.lt(.4))
    if len(ml["G"]) != len(d) or len(ml["background"]) != len(d):
        raise ValueError("Use the ML cache from the notebook's far-sky same-night comparison.")
    ml_total, anchors = physical.leave_field_out(d, ml["G"], ml["background"])
    scored = d.iloc[index].reset_index(drop=True)
    scored["phys_context_geo_R"] = physical_geo[index]
    scored["ml_context_geo_R"] = ml["G"][index]
    scored["phys_resid_R"] = scored.R - physical_total[index]
    scored["ml_resid_R"] = scored.R - ml_total[index]
    scored["anchors"] = anchors[index]
    return scored, index


def mad(r):
    return np.median(np.abs(r - np.median(r)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pointwise", type=Path, default=HERE / "far_pointwise.csv")
    parser.add_argument("--ml-cache", type=Path)
    parser.add_argument("--current-cache", type=Path)
    parser.add_argument("--output-dir", type=Path, default=HERE)
    args = parser.parse_args()
    if (args.ml_cache is None) != (args.current_cache is None):
        parser.error("--ml-cache and --current-cache must be supplied together")
    if args.ml_cache is None and not args.pointwise.is_file():
        parser.error("Provide --pointwise or both notebook cache paths.")
    args.output_dir.mkdir(parents=True, exist_ok=True)
    d = load()
    folds = list(GroupKFold(5).split(d, groups=d.night))
    for fold, (_, test) in enumerate(folds):
        d.loc[test, "fold"] = fold
    rays = physical.Rays.from_frame(d, o2_screen=True)
    scatter = physical.scattered_sky(d, o2_screen=True)
    cascade = physical.cascade_fraction(d.h_km, d.t_mid >= 0)
    designs = physical.best_design(d)
    print("Fitting the reference hydrogen column", flush=True)
    baseline_total, baseline_geo, _, params = physical.column_fit(d, rays, *designs, scatter=scatter, cascade=cascade)
    scored, index = load_comparison(d, args, baseline_total, baseline_geo)
    params = params.set_index("fold")

    teacher_ratio = np.log(scored.ml_context_geo_R / scored.phys_context_geo_R).to_numpy()
    teacher_predictions = {name: np.empty(len(scored)) for name in ("constant", *MODELS)}
    candidates = {name: (np.empty(len(d)), np.empty(len(d))) for name in MODELS}
    field = pd.get_dummies(d.field, dtype=float).to_numpy()
    flux, error = d.R.to_numpy(), np.hypot(d.R_err.to_numpy(), .25)
    for fold, (train, test) in enumerate(folds):
        print(f"Fitting smooth corrections in fold {fold + 1}", flush=True)
        physics = fold_physics(d, train, rays, scatter, cascade, designs, params.loc[fold])
        np.testing.assert_allclose(physics[test], baseline_geo[test], atol=1e-7, rtol=0)
        diagnostic_train = scored.fold.ne(fold)
        diagnostic_test = ~diagnostic_train
        teacher_predictions["constant"][diagnostic_test] = teacher_ratio[diagnostic_train].mean()
        for name, design in feature_blocks(d, train).items():
            features = design[index]
            diagnostic = Ridge(alpha=100).fit(features[diagnostic_train], teacher_ratio[diagnostic_train])
            teacher_predictions[name][diagnostic_test] = diagnostic.predict(features[diagnostic_test])
            geo, background = candidates[name]
            geo[test], background[test] = fit_correction(physics, design, field, flux, error, train, test)

    fidelity = []
    for name, estimate in teacher_predictions.items():
        difference = scored.phys_context_geo_R * np.exp(estimate) - scored.ml_context_geo_R
        fidelity.append({"function": name, "median_abs_difference_R": abs(difference).median(),
                         "log_ratio_rmse": np.sqrt(np.mean((estimate - teacher_ratio)**2))})
    fidelity = pd.DataFrame(fidelity)
    print(fidelity.round(4).to_string(index=False))
    fidelity.to_csv(args.output_dir / "hybrid_teacher_fidelity.csv", index=False)

    results = scored[["row", "expnum", "night", "field", "fold", "h_km", "tgt_alt", "R",
                      "phys_resid_R", "ml_resid_R", "moon_class", "anchors"]].copy()
    for name, (geo, background) in candidates.items():
        anchored, _ = physical.leave_field_out(d, geo, background)
        results[f"{name}_geo_R"] = geo[index]
        results[f"{name}_background_R"] = background[index]
        results[f"{name}_resid_R"] = results.R - anchored[index]
    results.to_csv(args.output_dir / "hybrid_predictions.csv", index=False)

    mid = results.h_km.between(1000, 5000, inclusive="neither")
    dark = results.moon_class.eq("moon down")
    samples = {"all": results.R.notna(), "1,000–5,000 km": mid, "moon down": dark,
               "moon up, FLI<0.5": results.moon_class.eq("moon up, FLI<0.5"),
               "moon up, FLI>=0.5": results.moon_class.eq("moon up, FLI>=0.5"),
               "moon down, 1,000–5,000 km, 30–40°": dark & mid & results.tgt_alt.between(30, 40, inclusive="right"),
               "no other-field anchors": results.anchors.eq(0)}
    rows = []
    for name, use in samples.items():
        for model in ("phys", *MODELS, "ml"):
            residual = results.loc[use, f"{model}_resid_R"]
            rows.append({"sample": name, "model": model, "n": len(residual),
                         "median_residual_R": residual.median(), "mad_R": mad(residual)})
    scores = pd.DataFrame(rows)
    print(scores.pivot(index="sample", columns="model", values="mad_R").round(3).to_string())
    scores.to_csv(args.output_dir / "hybrid_scores.csv", index=False)


if __name__ == "__main__":
    with threadpool_limits(limits=2):
        main()
