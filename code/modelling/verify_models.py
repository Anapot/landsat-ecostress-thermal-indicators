"""Manuscript §3.5: evaluate archived predictions, coefficients and attributions."""
import json

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline


def weighted_scores(y, prediction, w):
    residual = y-prediction
    mse = np.average(residual**2,weights=w)
    return 1-mse/np.average((y-np.average(y,weights=w))**2,weights=w), np.sqrt(mse), np.average(np.abs(residual),weights=w)


def evaluate(package, groups, output):
    model_data = package/"data/06_environmental_models"
    local = package/"local_only"
    published = pd.read_csv(model_data/"model_performance_check.csv").set_index(["group","model"])
    cells = pd.read_csv(local/"spatial_cv/cell_block_assignment.csv").set_index("cell_id")
    results = []
    for group in groups:
        for family in ("gam","lightgbm"):
            d = pd.read_csv(local/"oof"/family/f"{group}.csv").set_index("cell_id")
            if not d.index.is_unique or set(d.fold_id) != set(range(5)):
                raise ValueError(f"Invalid archived OOF membership: {group}/{family}")
            np.testing.assert_array_equal(d.fold_id,cells.loc[d.index,"fold_id"])
            np.testing.assert_array_equal(d.block_id,cells.loc[d.index,"block_id"])
            metrics = weighted_scores(d.lst_median_cell_c,d.lst_pred_c,d.valid_scene_count)
            names = ["weighted_r2","weighted_rmse_c","weighted_mae_c"]
            label = "GAM" if family=="gam" else "LightGBM"
            ref = published.loc[(group,label)]
            np.testing.assert_allclose(metrics,ref[names].astype(float),atol=1e-10,rtol=0)
            assert len(d)==ref.n
            results.append(dict(model_key=group,model=label,n=len(d),**dict(zip(names,metrics))))
    pd.DataFrame(results).to_csv(output/"table4_verified.csv",index=False)

    validation = []
    for group in groups:
        with np.load(local/"models"/f"{group}_fit_data.npz") as z:
            fit = {key:z[key] for key in z.files}
        features = list(fit["features"])
        assert len(features)==(25 if group=="landsat_morning" else 20)
        if group=="landsat_morning":
            assert features[-5:]==["ndvi_mean_cell","ndmi_mean_cell","mndwi_mean_cell","ndbi_mean_cell","albedo_mean_cell"]
        terms = json.loads((local/"models"/f"{group}_gam_terms.json").read_text())
        with np.load(local/"models"/f"{group}_gam_coefficients.npz") as z:
            coefficients = dict(zip(z["column_names"],z["beta"]))
        for name, file in [("tree_cover_300m_pct","tree_cover"),("impervious_300m_pct","impervious")]:
            term = next(t for t in terms if t["feature_name"]==name)
            assert term["transform"]=="identity"
            curve = BSpline(term["spline_knots"],[0,*[coefficients[k] for k in term["column_names"]]],3)
            training = ~fit["is_test"]
            centre = np.average(curve(fit["x"][training,features.index(name)]),weights=fit["weights"][training])
            ref = pd.read_csv(package/f"data/08_figure_data/figure6/figure6_gam_{file}.csv").query("model_key == @group")
            delta = curve(ref.x_original)-centre-ref.partial_effect_c
            np.testing.assert_allclose(delta,0,atol=1e-10,rtol=0)
            validation.append(dict(model_key=group,feature=name,max_gam_error_c=delta.abs().max()))
    pd.DataFrame(validation).to_csv(output/"gam_curves_verified.csv",index=False)

    a = pd.read_csv(model_data/"shap_importance_all_models.csv")
    shared = a[a.groupby("feature_name").model_name.transform("nunique").eq(5)].copy()
    assert shared.feature_name.nunique()==20
    shared = shared.sort_values(["model_name","mean_abs_shap_c","feature_name"],ascending=[True,False,True])
    shared["rank"] = shared.groupby("model_name").cumcount()+1
    mean = shared.groupby("feature_name")["rank"].mean().sort_index().sort_values(kind="stable")
    ref = pd.read_csv(package/"data/08_figure_data/figure6/figure6_predictor_importance.csv")
    assert ref.feature_name.drop_duplicates().tolist()==mean.index[:10].tolist()
    idx = list(zip(ref.model_key,ref.feature_name))
    np.testing.assert_array_equal(shared.set_index(["model_name","feature_name"]).loc[idx,"rank"],ref.rank_among_shared_20)
    ref.to_csv(output/"figure6a_rank_verified.csv",index=False)
