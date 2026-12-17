import numpy as np
import pandas as pd
from esda import Geary, G, G_Local, Moran, Moran_Local
from libpysal.weights import Queen
from mgwr.gwr import GWR
from mgwr.sel_bw import Sel_BW
from spreg import OLS, ML_Lag, ML_Error
from statsmodels.stats.multitest import multipletests

def eb(events, denominator, binomial=False):
    """Global method-of-moments empirical Bayes; zero denominators stay missing."""
    y = np.asarray(events, dtype=float)
    n = np.asarray(denominator, dtype=float)
    valid = np.isfinite(y) & np.isfinite(n) & (n > 0)
    out = np.full(len(n), np.nan)
    if not valid.any():
        return out
    y, n = y[valid], n[valid]
    pooled = y.sum() / n.sum()
    rate = y / n
    variance = pooled * (1 - pooled) if binomial else pooled
    between = max(0.0, np.average((rate - pooled) ** 2, weights=n)
                  - variance * len(n) / n.sum())
    sampling = variance / n
    fraction = np.divide(between, between + sampling, out=np.zeros_like(n), where=between + sampling > 0)
    out[valid] = pooled + fraction * (rate - pooled)
    return out

def queen(frame):
    return Queen.from_dataframe(frame, use_index=False, silence_warnings=True)

def clusters(counties, measures, permutations, seed):
    global_rows, local_rows = [], []
    for measure in measures:
        sample = counties.loc[counties[measure].notna()].reset_index(drop=True)
        if len(sample) < 5 or sample[measure].nunique() < 2:
            global_rows.append({"measure": measure, "n": len(sample), "status": "too few counties or constant"})
            continue
        weights = queen(sample)
        islands = list(weights.islands)
        if islands:
            sample = sample.drop(index=islands).reset_index(drop=True)
            weights = queen(sample)
        if len(sample) < 5 or sample[measure].nunique() < 2:
            global_rows.append({"measure": measure, "n": len(sample), "status": "insufficient after island exclusion"})
            continue
        values = sample[measure].to_numpy()
        np.random.seed(seed)
        tests = [(Moran(values, weights, permutations=permutations), "Moran I", "I"),
                 (Geary(values, weights, permutations=permutations), "Geary C", "C"),
                 (G(values, weights, permutations=permutations), "Getis-Ord General G", "G")]
        for test, label, attribute in tests:
            global_rows.append({"measure": measure, "test": label, "n": len(sample),
                                "islands_excluded": len(islands), "components": weights.n_components,
                                "statistic": getattr(test, attribute), "p_perm_two_sided": min(1, 2 * test.p_sim)})
        lisa = Moran_Local(values, queen(sample), permutations=permutations, seed=seed, n_jobs=1)
        gi = G_Local(values, queen(sample), transform="B", star=True,
                     permutations=permutations, seed=seed, n_jobs=1)
        vals = pd.DataFrame({"geoid": sample.geoid, "measure": measure, "rate": values,
                             "local_moran": lisa.Is, "gi_star_z": gi.Zs})
        for p, name in ((lisa.p_sim, "lisa"), (gi.p_sim, "gi_star")):
            vals[f"{name}_p"] = np.minimum(1, 2 * p)
            vals[f"{name}_q"] = multipletests(vals[f"{name}_p"], method="fdr_bh")[1]
        vals["lisa_class"] = np.where(vals.lisa_q < .05,
                                     np.array(["HH", "LH", "LL", "HL"])[lisa.q - 1], "NS")
        vals["gi_class"] = np.where(vals.gi_star_q < .05, np.where(gi.Zs > 0, "Hot", "Cold"), "NS")
        local_rows.append(vals)
    return pd.DataFrame(global_rows), pd.concat(local_rows, ignore_index=True) if local_rows else pd.DataFrame(
        columns=["geoid", "measure", "lisa_class", "gi_class"])

def regress(counties, outcome, predictors, output, label, gwr=False):
    sample = counties.dropna(subset=[outcome, *predictors]).reset_index(drop=True)
    diag = {"model_set": label, "n": len(sample)}
    if len(sample):
        weights = queen(sample)
        sample = sample.drop(index=weights.islands).reset_index(drop=True)
    diag["n_after_islands"] = len(sample)
    if len(sample) < max(20, 5 * (len(predictors) + 1)):
        return {**diag, "status": "insufficient counties"}
    weights = queen(sample)
    weights.transform = "r"
    sd = sample[predictors].std()
    if (sd <= 0).any() or sample[outcome].nunique() < 2:
        return {**diag, "status": "constant outcome or predictor"}
    x = ((sample[predictors] - sample[predictors].mean()) / sd).to_numpy()
    y = sample[[outcome]].to_numpy()
    if np.linalg.matrix_rank(np.column_stack([np.ones(len(x)), x])) < x.shape[1] + 1:
        return {**diag, "status": "collinear predictors"}
    fits = {"ols": lambda: OLS(y, x, w=weights, spat_diag=True, moran=True, name_y=outcome, name_x=predictors),
            "lag": lambda: ML_Lag(y, x, w=weights, name_y=outcome, name_x=predictors),
            "error": lambda: ML_Error(y, x, w=weights, name_y=outcome, name_x=predictors)}
    for name, fit in fits.items():
        try:
            model = fit()
            (output / f"{label}_{name}.txt").write_text(model.summary, encoding="utf-8")
            diag[f"{name}_aic"] = getattr(model, "aic", None)
            if name == "ols":
                for test in ("lm_lag", "lm_error", "rlm_lag", "rlm_error", "moran_res"):
                    value = getattr(model, test, None)
                    if value is not None:
                        diag[f"{test}_p"] = float(value[-1])
        except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
            diag[f"{name}_status"] = str(exc)
    if gwr:
        try:
            centroids = sample.geometry.centroid
            coords = np.column_stack([centroids.x, centroids.y])
            selector = Sel_BW(coords, y, x, kernel="bisquare", fixed=False, n_jobs=1)
            bw = selector.search(bw_min=max(15, 4 * x.shape[1]), bw_max=len(x) - 1)
            model = GWR(coords, y, x, bw, kernel="bisquare", fixed=False, n_jobs=1).fit()
            pd.DataFrame(model.params, columns=["intercept", *predictors]).assign(
                geoid=sample.geoid, local_r2=model.localR2.ravel()).to_csv(output / f"{label}_gwr.csv", index=False)
            diag.update(gwr_bandwidth_neighbors=float(bw), gwr_aicc=float(model.aicc))
        except (ValueError, RuntimeError, np.linalg.LinAlgError, ZeroDivisionError) as exc:
            diag["gwr_status"] = str(exc)
    return diag
