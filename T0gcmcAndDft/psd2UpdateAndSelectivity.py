##每一个子平台固定开头，用于找到依赖
import os
import sys
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
OUTPUT_DIR = None
from common import *
from path import *
import constantsAndName as const
import T1fileSource.fileOperation as fl
import T1dataProcessSource.dataOperation as dop
import T1plotSource.plotOperation as myPlt
import T1dataProcessSource.modelAndFit as mf

import psdWeightUptakeBasedOnGCMC as psdUpt
import T0isothermsAndIAST.calDecayFactorForPSD as psdSel
def standardizePSDData(psdData):
    if not isinstance(psdData.columns, pd.MultiIndex):
        raise TypeError("PSD data must have MultiIndex columns.")
    rename_map = {
        "孔宽(nm)": "Pore size(nm)",
        "孔体积 (cm3/g·nm)": "dV/dW (cm3/g·nm)",
        "dV/dW 孔体积 (cm3/g·nm)": "dV/dW (cm3/g·nm)"
    }
    psdData = psdData.copy()
    psdData.columns = pd.MultiIndex.from_tuples( [(sample, rename_map.get(variable, variable)) for sample, variable in psdData.columns], 
                                                names=psdData.columns.names )
    return psdData
def getGCMCdata(file_path, pressure_min):
    HeliumFraction, ModelVolumeAcc = psdUpt.readVolumeAndHeliumVoidFraction(file_path,sheet_name="volume")
    simPore,pressures,simData = psdUpt.readSimulationUptake(file_path,pressure_min=pressure_min)
    _,_,simData_density = psdUpt.readSimulationDensity(file_path,HeliumFraction,pressure_min=pressure_min)
    sampleAll = psdUpt.readPSD(file_path)
    expData =psdUpt.readExpUptake(file_path)
    return simPore, pressures, simData, sampleAll, expData, simData_density,ModelVolumeAcc

def getPSDandSelectivityData(file_path):
    psd_sheet = "PSD-GCMC-CO2"
    kinetic_sheet = "thermalkinetic"    
    psdData, out_path, validFile, pdsMeta = fl.readFileBySheetWithMultiLevelHeader(file_path, psd_sheet, expand="correlation_stati2_E VS HENRY")
    kineticdata, kineticMeta = fl.readTableBySheet(file_path, kinetic_sheet)
    psdData = dop.naturalSortData(psdData,axis=1)
    psdData = standardizePSDData(psdData)
    kineticdata = dop.naturalSortData(kineticdata)
    return psdData, kineticdata

def getPSDandSelectivityDataForCheck(file_path):
    psd_sheet = "PSD-GCMC-CO2-CHECK"
    kinetic_sheet = "thermalkinetic-CHECK"    
    psdData, out_path, validFile, pdsMeta = fl.readFileBySheetWithMultiLevelHeader(file_path, psd_sheet, expand="correlation_stati2_E VS HENRY")
    kineticdata, kineticMeta = fl.readTableBySheet(file_path, kinetic_sheet)
    psdData = dop.naturalSortData(psdData,axis=1)
    psdData = standardizePSDData(psdData)
    kineticdata = dop.naturalSortData(kineticdata)
    return psdData, kineticdata

def calCorrelationFor3descriptorsWithSele(psdData, kineticdata, check_flag=False, confiden_flag=False, save_flag=False):
    metrics = psdSel.calculatePSDMetrics(psdData, regions_CompetitionIndex)
    if check_flag:
        return metrics
    X, Y, summary, results = dop.crossCorrelationAnalysis( metrics, kineticdata,xColumns_sel,yColumns_sel )
    # X_metrix, Y_metrix, summary_metrix, results_metrix = dop.matrixCorrelationAnalysis( metrics, kineticdata)

    if confiden_flag:
        statisticAnalysis = psdSel.staristicAnalysisForPSDdecay( psdData, metrics=metrics, kineticdata=kineticdata, 
                metric_names=xColumns_sel, target_names=yColumns_sel, regions = regions_CompetitionIndex, statistic_names=("Pearson_r", "R2"), 
                n_bootstrap=1000, confidence_level=0.95, random_state=42, )
        figName_r = None
        figName_LOOr = None
        psdSel.plotCorrelationBootstrapCI( statisticAnalysis["bootstrap_result"], statistic="Pearson_r", figsize=(6, 4),  
                                          brokenAxis=True, savepath=figName_r )
        psdSel.plotCorrelationBootstrapCI( statisticAnalysis["bootstrap_result"], statistic="R2", figsize=(6, 4),  
                                          savepath=figName_r )
        psdSel.plotCorrelationLOOSensitivity( statisticAnalysis["loo_result"], statistic="Pearson_r", figsize=(6, 4), brokenAxis=True,
                                          savepath=figName_LOOr )
        psdSel.plotCorrelationLOOSensitivity( statisticAnalysis["loo_result"], statistic="R2", figsize=(6, 4), #xlim=(0.94, 1.00), 
                                          savepath=figName_LOOr )
    plt.show(block=False)
    if save_flag:
        savepath=getOutputPath(fileName="Correl_sele2Psd_17samples", type="xlsx", sub_folder="result")
        fl.export_to_excel_auto( kineticdata, filename=savepath, sheet_name="kineticdata",index=True )
        fl.export_to_excel_auto( metrics, filename=savepath, sheet_name="metrics",index=True )
        fl.exportCorrelationExcel( savepath, X, Y, summary)
        # fl.exportCorrelationExcel( savepath, X=X_metrix, Y=Y_metrix, summary=summary_metrix, X_matrix=None, Y_matrix=None, summary_matrix=summary_metrix )
        if confiden_flag:
                psdSel.savePSDAnalysisResults( statisticAnalysis=statisticAnalysis, ci_sensitivity_result=None, kineticdata=kineticdata,
                            metrics=metrics, filename=savepath, correlation_export={ 
                                "X": X, "Y": Y, "summary": summary, "X_matrix": None, "Y_matrix": None, "summary_matrix": None, }, )
    return metrics
def _fitCentroidSelectivityModel(x, y, model_type="linear"):
    model_degrees = {"linear": 1, "quadratic": 2}
    if model_type not in model_degrees:
        raise ValueError(f"Unsupported model_type: {model_type}")

    degree = model_degrees[model_type]
    n = len(x)
    p = degree + 1
    df = n - p

    if df <= 0:
        raise ValueError(f"Insufficient samples for {model_type} model.")

    x_center = np.mean(x)
    x_scale = np.std(x)
    if x_scale <= 0:
        raise ValueError("Centroid has no variation.")

    z = (x - x_center) / x_scale
    X = np.vander(z, N=p, increasing=True)

    if np.linalg.matrix_rank(X) < p:
        raise ValueError(f"Design matrix is rank deficient: {model_type}")

    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    y_fit = X @ beta
    residual = y - y_fit

    SSE = np.sum(residual**2)
    SST = np.sum((y - np.mean(y))**2)
    residual_se = np.sqrt(SSE / df)
    R2 = 1 - SSE / SST if SST > 0 else np.nan

    XtX_inv = np.linalg.pinv(X.T @ X)

    # Convert standardized polynomial coefficients to original Centroid scale
    raw_beta = np.zeros(p)
    for k, b in enumerate(beta):
        for j in range(k + 1):
            raw_beta[j] += ( b * math.comb(k, j) * (-x_center)**(k-j) / x_scale**k )

    model = {
        "model_type": model_type,
        "degree": degree,
        "beta": beta,
        "coefficients_raw": raw_beta,
        "xtx_inv": XtX_inv,
        "residual_se": float(residual_se),
        "SSE": float(SSE),
        "R2": float(R2),
        "n": n,
        "p": p,
        "df": df,
        "x_center": float(x_center),
        "x_scale": float(x_scale),
        "x_min": float(np.min(x)),
        "x_max": float(np.max(x))
    }

    return model, y_fit, residual

def compareCentroidSelectivityOLSModels(model_linear, model_quadratic):
    if model_linear["degree"] != 1:
        raise ValueError("First model must be linear.")
    if model_quadratic["degree"] != 2:
        raise ValueError("Second model must be quadratic.")
    if model_linear["samples"] != model_quadratic["samples"]:
        raise ValueError("Models must use the same samples.")
    result = mf.compareXYOLSModels(model_linear, model_quadratic)
    result = result.rename(index={
        "Reduced_R2": "Linear_R2",
        "Full_R2": "Quadratic_R2",
        "Reduced_SSE": "Linear_SSE",
        "Full_SSE": "Quadratic_SSE"
    })
    return result

def predictCentroidSelectivityPI(model, centroid, sample_names=None, alpha=None):
    if alpha is None:
        alpha = model.get("alpha", 0.05)
    if isinstance(centroid, pd.Series):
        x_new = pd.to_numeric(centroid, errors="coerce").to_numpy(dtype=float)
        if sample_names is None:
            sample_names = centroid.index
    else:
        x_new = np.asarray(centroid, dtype=float).reshape(-1)

    if not np.all(np.isfinite(x_new)):
        raise ValueError("Centroid contains invalid values.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")

    if sample_names is None:
        sample_names = [f"Scenario_{i+1}" for i in range(len(x_new))]
    if isinstance(sample_names, str):
        sample_names = [sample_names]
    if len(sample_names) != len(x_new):
        raise ValueError("sample_names and centroid must have the same length.")

    z = (x_new - model["x_center"]) / model["x_scale"]
    X_new = np.vander(z, N=model["p"], increasing=True)
    y_pred = X_new @ model["beta"]

    leverage = np.einsum("ij,jk,ik->i", X_new, model["xtx_inv"], X_new)
    leverage = np.maximum(leverage, 0)

    t_critical = stats.t.ppf(1 - alpha / 2, model["df"])

    se_mean = model["residual_se"] * np.sqrt(leverage)
    se_prediction = model["residual_se"] * np.sqrt(1 + leverage)

    margin_ci = t_critical * se_mean
    margin_pi = t_critical * se_prediction

    result = pd.DataFrame({
        "Centroid": x_new,
        "Selectivity_estimate": y_pred,
        "CI_lower": y_pred - margin_ci,
        "CI_upper": y_pred + margin_ci,
        "CI_half_width": margin_ci,
        "PI_lower": y_pred - margin_pi,
        "PI_upper": y_pred + margin_pi,
        "PI_half_width": margin_pi,
        "PI_width": 2 * margin_pi,
        "Extrapolation": (x_new < model["x_min"]) | (x_new > model["x_max"])
    }, index=pd.Index(sample_names, name="sample"))

    return result

def plotCentroidSelectivityDiagnostics(prediction, figsize=(10, 4)):
    fitted = prediction["Selectivity_estimate"].to_numpy(dtype=float)
    residual = prediction["Residual"].to_numpy(dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=figsize)

    # Residual vs Fitted
    axes[0].scatter(fitted, residual)
    axes[0].axhline(0, linestyle="--", color="black")
    axes[0].set_xlabel("Fitted selectivity")
    axes[0].set_ylabel("Residual")
    axes[0].set_title("Residual vs. Fitted")

    # Normal Q-Q plot
    stats.probplot(residual, dist="norm", plot=axes[1])
    axes[1].set_title("Normal Q-Q Plot")

    plt.tight_layout()
    return fig, axes
def plotCentroidSelectivityInfluence(influence, figsize=(9, 4), savepath=None):
    n = len(influence)
    threshold = 4 / n

    values = influence["Cooks_Distance"].to_numpy(dtype=float)
    samples = influence.index.astype(str)

    fig, ax = plt.subplots(figsize=figsize)

    x = np.arange(n)
    ax.bar(x, values)
    ax.axhline(
        threshold,
        linestyle="--",
        color="red",
        label=f"Screening threshold = {threshold:.3f}"
    )

    ax.set_xticks(x)
    ax.set_xticklabels(samples, rotation=75, ha="right")
    ax.set_ylabel("Cook's distance")
    ax.set_xlabel("Sample")
    ax.set_title("Influence diagnostics")
    ax.legend(frameon=False)

    fig.tight_layout()

    if savepath is not None:
        fig.savefig(savepath, dpi=300, bbox_inches="tight")

    return fig, ax
def testCentroidSelectivityResiduals(prediction, model):
    residual = prediction["Residual"].to_numpy(dtype=float)
    centroid = prediction["Centroid"].to_numpy(dtype=float)
    return mf.testXYResiduals(residual, centroid, model)

def crossValidateCentroidSelectivityOLS( metrics, kineticdata, degree=1, centroid_col="Centroid", selectivity_col="SELE pyIAST" ):
    centroid = metrics[centroid_col]
    selectivity = kineticdata.loc[centroid.index, selectivity_col]
    result, summary = mf.crossValidateXYOLS( centroid, selectivity, degree=degree )
    result = result.rename(columns={
        "Y_observed": "Selectivity_observed",
        "Y_predicted_LOO": "Selectivity_predicted_LOO"
        })
    return result, summary

def diagnoseCentroidSelectivityInfluence(prediction, model):
    standard_prediction = prediction.rename( columns={"Centroid": "X"} )
    result, summary = mf.diagnoseXYInfluence(standard_prediction, model)
    result = result.rename(columns={ "X": "Centroid" })
    return result, summary

def predictValidationSelectivity(file_path, model_linear, model_quadratic,printFlag=False):
    psdData_sel_check, kineticdata_sel_check = getPSDandSelectivityDataForCheck(file_path)
    metrics_sel_check = calCorrelationFor3descriptorsWithSele( psdData_sel_check, kineticdata_sel_check, check_flag=True )
    centroid = metrics_sel_check["Centroid"]
    observed = kineticdata_sel_check.loc[centroid.index, "SELE pyIAST"]
    prediction_linear = mf.predictXYPI(model_linear, centroid)
    prediction_quadratic = mf.predictXYPI(model_quadratic, centroid)
    result = pd.DataFrame(index=centroid.index)
    result["Centroid"] = centroid
    result["Selectivity_observed"] = observed
    for name, prediction in [ ("Linear", prediction_linear), ("Quadratic", prediction_quadratic) ]:
        result[f"Selectivity_{name}"] = prediction["Y_estimate"]
        result[f"CI_lower_{name}"] = prediction["CI_lower"]
        result[f"CI_upper_{name}"] = prediction["CI_upper"]
        result[f"CI_width_{name}"] = prediction["CI_width"]
        result[f"PI_lower_{name}"] = prediction["PI_lower"]
        result[f"PI_upper_{name}"] = prediction["PI_upper"]
        result[f"PI_width_{name}"] = prediction["PI_width"]
        result[f"Extrapolation_{name}"] = prediction["Extrapolation"]
        result[f"Residual_{name}"] = observed - prediction["Y_estimate"]
    if printFlag:
        with pd.option_context("display.max_columns", None, "display.width", None, "display.max_colwidth", None):
            print(result.round(4))
    return result,psdData_sel_check
def fitCentroidSelectivityOLS(metrics, kineticdata, degree=1, centroid_col="Centroid", selectivity_col="SELE pyIAST", alpha=0.05, print_flag=True):
    centroid = metrics[centroid_col]
    selectivity = kineticdata.loc[centroid.index, selectivity_col]
    model, result, summary = mf.fitXYOLS( centroid, selectivity, x_name=centroid_col, y_name=selectivity_col, degree=degree, 
                                         alpha=alpha, print_flag=print_flag )
    result = result.rename(columns={
        "X": "Centroid",
        "Y_observed": "Selectivity_observed",
        "Y_estimate": "Selectivity_estimate"
    })
    return model, result, summary
def diagnoseCentroidSelectivityModels( metrics, kineticdata, result_linear, model_linear, result_quadratic, model_quadratic, save_flag=False):
    # 1. Residual diagnostics
    residual_test_linear = testCentroidSelectivityResiduals( result_linear, model_linear )
    residual_test_quadratic = testCentroidSelectivityResiduals( result_quadratic, model_quadratic )

    print("\n===== Linear: Residual diagnostics =====")
    print(residual_test_linear)
    print("\n===== Quadratic: Residual diagnostics =====")
    print(residual_test_quadratic)

    # 2. Model comparison
    model_comparison = compareCentroidSelectivityOLSModels( model_linear, model_quadratic )

    print("\n===== Linear vs. Quadratic =====")
    print(model_comparison)

    # 3. LOOCV
    loo_linear, loo_linear_summary = crossValidateCentroidSelectivityOLS( metrics, kineticdata, degree=1 )
    loo_quadratic, loo_quadratic_summary = crossValidateCentroidSelectivityOLS( metrics, kineticdata, degree=2 )

    print("\n===== Linear: LOOCV =====")
    print(loo_linear_summary)
    print("\n===== Quadratic: LOOCV =====")
    print(loo_quadratic_summary)

    # 4. Influence diagnostics
    influence_linear, influence_summary_linear = diagnoseCentroidSelectivityInfluence( result_linear, model_linear )

    influence_quadratic, influence_summary_quadratic = diagnoseCentroidSelectivityInfluence( result_quadratic, model_quadratic )

    print("\n===== Linear: Influence diagnostics summary =====")
    print(influence_summary_linear)
    print("\n===== Linear: Influence diagnostics by sample =====")
    print(influence_linear.sort_values( "Cooks_Distance", ascending=False ))

    print("\n===== Quadratic: Influence diagnostics summary =====")
    print(influence_summary_quadratic)
    print("\n===== Quadratic: Influence diagnostics by sample =====")
    print(influence_quadratic.sort_values( "Cooks_Distance", ascending=False ))

    # 5. Export diagnostic results
    if save_flag:
        savePath=getOutputPath(fileName="compare_2model", type="xlsx", sub_folder="result")
        # Residual diagnostics
        residual_diagnostics = pd.concat( [ residual_test_linear.rename(columns={"Value": "Linear"}), 
                                           residual_test_quadratic.rename(columns={"Value": "Quadratic"}) ], axis=1 )
        fl.export_to_excel_auto( residual_diagnostics, savePath, "Residual_Diagnostics" )
        # Model comparison
        fl.export_to_excel_auto( model_comparison, savePath, "Model_Comparison", index=True )
        # LOOCV predictions
        loo_results = pd.concat( [ loo_linear.add_suffix("_Linear"), loo_quadratic.add_suffix("_Quadratic") ], axis=1 )
        fl.export_to_excel_auto( loo_results, savePath, "LOOCV", index=True )
        # LOOCV summary
        loo_summary = pd.concat( [ loo_linear_summary.rename(columns={"Value": "Linear"}), 
                                  loo_quadratic_summary.rename(columns={"Value": "Quadratic"}) ], axis=1 )
        fl.export_to_excel_auto( loo_summary, savePath, "LOOCV_Summary", index=True )
        # Influence summary
        influence_summary = pd.concat( [ influence_summary_linear.rename(columns={"Value": "Linear"}), 
                                        influence_summary_quadratic.rename(columns={"Value": "Quadratic"}) ], axis=1 )
        fl.export_to_excel_auto( influence_summary, savePath, "Influence_Summary", index=True )
        # Influence diagnostics by sample
        fl.export_to_excel_auto( influence_linear, savePath, "Influence_Linear", index=True )
        fl.export_to_excel_auto( influence_quadratic, savePath, "Influence_Quadratic", index=True )

    # 6. Residual diagnostic plots
    plotCentroidSelectivityDiagnostics( result_linear )
    plotCentroidSelectivityDiagnostics( result_quadratic )
    plotCentroidSelectivityInfluence(influence_linear)
    plotCentroidSelectivityInfluence(influence_quadratic)
    plt.show(block=False)
def plotCentroidSelectivityFit(
    result_linear, model_linear,
    result_quadratic, model_quadratic,
    model_type="both",
    prediction_check=None,
    num_points=300,
    alpha=0.05
):
    if model_type not in ("linear", "quadratic", "both"):
        raise ValueError("model_type must be 'linear', 'quadratic', or 'both'.")

    # 1. Training data
    result = result_linear if model_type != "quadratic" else result_quadratic
    x = result["Centroid"].to_numpy(dtype=float)
    y = result["Selectivity_observed"].to_numpy(dtype=float)

    # 2. Select models
    models = {}
    if model_type in ("linear", "both"):
        models["Linear"] = (model_linear, "tab:blue")
    if model_type in ("quadratic", "both"):
        models["Quadratic"] = (model_quadratic, "tab:red")

    # 3. Prediction grid
    x_min = min(model["x_min"] for model, _ in models.values())
    x_max = max(model["x_max"] for model, _ in models.values())
    x_grid = np.linspace(x_min, x_max, num_points)

    # 4. Plot
    fig, ax = plt.subplots(figsize=(8, 6))

    ax.scatter(
        x, y, color="black", edgecolors="white",
        linewidths=0.6, s=55, zorder=5,
        label="Training data"
    )

    for name, (model, color) in models.items():
        pred = mf.predictXYPI(model, x_grid, alpha=alpha)

        ax.fill_between(
            x_grid, pred["PI_lower"], pred["PI_upper"],
            color=color, alpha=0.10, label=f"{name} 95% PI"
        )
        ax.fill_between(
            x_grid, pred["CI_lower"], pred["CI_upper"],
            color=color, alpha=0.25, label=f"{name} 95% CI"
        )
        ax.plot(
            x_grid, pred["Y_estimate"],
            color=color, linewidth=2, label=f"{name} fit"
        )

    # 5. External validation data
    if prediction_check is not None:
        x_val = prediction_check["Centroid"].to_numpy(dtype=float)
        y_val = prediction_check["Selectivity_observed"].to_numpy(dtype=float)

        ax.scatter(
            x_val, y_val,
            marker="D", color="tab:orange",
            edgecolors="black", linewidths=0.7,
            s=65, zorder=7, label="Validation data"
        )

        for name in models:
            y_pred = prediction_check[f"Selectivity_{name}"].to_numpy(dtype=float)

            ax.scatter(
                x_val, y_pred,
                marker="D", facecolors="none",
                edgecolors=models[name][1],
                linewidths=1.5, s=75, zorder=6,
                label=f"{name} predictions"
            )

    # 6. Formatting
    ax.set_xlabel("Centroid (nm)", fontsize=12)
    ax.set_ylabel(r"CO$_2$/N$_2$ Selectivity", fontsize=12)
    ax.legend(frameon=False, fontsize=9)
    ax.tick_params(direction="in", top=True, right=True)
    ax.grid(False)

    fig.tight_layout()
    return fig, ax
def calculateSinglePSDMetrics(width, psd, regions, sample="Sample"):
    columns = pd.MultiIndex.from_tuples([ (sample, "Pore size(nm)"), (sample, "dV/dW (cm3/g·nm)") ])
    psdData = pd.DataFrame( np.column_stack([width, psd]), columns=columns )
    metrics = psdSel.calculatePSDMetrics( psdData=psdData, regions=regions )
    return metrics.loc[sample].to_dict()
def getPsdDetails(sample, psdData):
    if not isinstance(psdData.columns, pd.MultiIndex):
        raise TypeError("psdData must have MultiIndex columns.")

    sampleNames = psdData.columns.get_level_values(0).unique()

    if sample not in sampleNames:
        raise KeyError(
            f"Sample '{sample}' not found. Available samples: {sampleNames.tolist()}"
        )

    sampleData = psdData[sample]

    width = sampleData["Pore size(nm)"].to_numpy(dtype=float)
    psd = sampleData["dV/dW (cm3/g·nm)"].to_numpy(dtype=float)

    valid = np.isfinite(width) & np.isfinite(psd)
    width = width[valid]
    psd = psd[valid]

    if len(width) < 2:
        raise ValueError(f"Insufficient PSD data for sample '{sample}'.")

    if np.any(np.diff(width) <= 0):
        raise ValueError(
            f"PSD pore sizes must be strictly increasing for sample '{sample}'."
        )

    if np.any(psd < 0):
        raise ValueError(f"PSD contains negative values for sample '{sample}'.")

    return {
        "psdPore": width,
        "psdDV": psd
    }
def definePSDModificationGrid(simPore, mode="gcmc", psdWidth=None):
    simPore = np.asarray(simPore, dtype=float)
    if mode == "gcmc":
        boundary = psdUpt.gcmcBoundary(simPore)
        width = np.sort(simPore)
        lower = boundary["lower"]
        upper = boundary["upper"]
    elif mode == "3flex":
        if psdWidth is None:
            raise ValueError("psdWidth is required for 3flex mode.")
        width = np.asarray(psdWidth, dtype=float)
        if not np.all(np.isfinite(width)) or len(width) < 2:
            raise ValueError("Invalid 3FLEX pore-size grid.")
        if np.any(np.diff(width) <= 0):
            raise ValueError("3FLEX pore sizes must be strictly increasing.")
        edge = (width[:-1] + width[1:]) / 2
        lower = np.empty_like(width)
        upper = np.empty_like(width)
        lower[1:] = edge
        upper[:-1] = edge
        lower[0] = width[0] - (width[1] - width[0]) / 2
        upper[-1] = width[-1] + (width[-1] - width[-2]) / 2
    else:
        raise ValueError("mode must be 'gcmc' or '3flex'.")

    return {
        "mode": mode,
        "width": width,
        "lower": lower,
        "upper": upper
    }
def integratePSDRegion(width, psd, lower, upper):
    width = np.asarray(width, dtype=float)
    psd = np.asarray(psd, dtype=float)

    if len(width) != len(psd):
        raise ValueError("width and psd must have the same length.")
    if np.any(np.diff(width) <= 0):
        raise ValueError("width must be strictly increasing.")
    if lower < width[0] or upper > width[-1] or lower >= upper:
        raise ValueError("Invalid integration region.")

    mask = (width > lower) & (width < upper)
    x = np.concatenate(([lower], width[mask], [upper]))
    y = np.interp(x, width, psd)

    return np.trapezoid(y, x)
def calculateRegionVolume(width, psd, lower, upper):
    return integratePSDRegion(width, psd, lower, upper)
def modifyPSDByRegion(
    width,
    psd,
    region,
    delta_volume,
    distribution="proportional",
    location=None,
    operation="addition"
):
    width = np.asarray(width, dtype=float)
    psd = np.asarray(psd, dtype=float).copy()

    if len(width) != len(psd):
        raise ValueError("width and psd must have the same length.")
    if len(width) < 2:
        raise ValueError("At least two PSD points are required.")
    if not np.all(np.isfinite(width)) or not np.all(np.isfinite(psd)):
        raise ValueError("width and psd must contain finite values.")
    if np.any(np.diff(width) <= 0):
        raise ValueError("width must be strictly increasing.")
    if np.any(psd < 0):
        raise ValueError("PSD must be non-negative.")
    if not np.isfinite(delta_volume) or delta_volume < 0:
        raise ValueError("delta_volume must be finite and non-negative.")
    if operation not in ("addition", "removal"):
        raise ValueError("operation must be 'addition' or 'removal'.")

    if delta_volume == 0:
        return psd
    if region["mode"] == "gcmc":
        index = region["index"]
        if not isinstance(index, (int, np.integer)):
            raise TypeError("GCMC bin index must be an integer.")
        if index < 0 or index >= len(psd):
            raise IndexError("Invalid GCMC bin index.")
        if operation == "addition":
            psd[index] += delta_volume
        else:
            if delta_volume > psd[index]:
                raise ValueError("Removal exceeds the available pore volume.")
            psd[index] -= delta_volume
        return psd
    if region["mode"] != "3flex":
        raise ValueError("Unsupported modification mode.")
    lower = float(region["lower"])
    upper = float(region["upper"])
    if lower < width[0] or upper > width[-1] or lower >= upper:
        raise ValueError("Invalid modification region.")
    original_volume = integratePSDRegion( width, psd, lower, upper )
    if operation == "removal" and delta_volume > original_volume:
        raise ValueError( "Removal exceeds the available pore volume in the region." )
    # ------------------------------------------------------
    # 1. Define modification distribution
    # ------------------------------------------------------
    if distribution == "proportional":
        shape = np.zeros_like(psd)
        mask = (width >= lower) & (width <= upper)
        shape[mask] = psd[mask]
    elif distribution == "localized":
        if location is None:
            location = (lower + upper) / 2
        if not lower < location < upper:
            raise ValueError("location must be inside the selected region.")
        half_width = min(location - lower, upper - location)
        shape = np.maximum( 1 - np.abs(width - location) / half_width, 0 )
    else:
        raise ValueError( "distribution must be 'proportional' or 'localized'." )

    shape_volume = integratePSDRegion( width, shape, lower, upper )
    if shape_volume <= 0:
        raise ValueError( "Modification distribution has zero integrated volume." )
    # ------------------------------------------------------
    # 2. Apply modification
    # ------------------------------------------------------
    if operation == "addition":
        modified_psd = ( psd + delta_volume * shape / shape_volume )
    else:
        if distribution == "proportional":
            modified_psd = ( psd - delta_volume * shape / shape_volume )
        else:
            valid = shape > 0
            max_factor = np.min(psd[valid] / shape[valid])
            max_removal = integratePSDRegion( width, max_factor * shape, lower, upper )
            if delta_volume > max_removal + 1e-12:
                raise ValueError( "Requested localized removal would make PSD negative." )
            modified_psd = ( psd - delta_volume * shape / shape_volume )
    # ------------------------------------------------------
    # 3. Validate modified PSD and integrated volume
    # ------------------------------------------------------
    if np.any(modified_psd < -1e-12):
        raise RuntimeError("Modified PSD contains negative values.")
    modified_psd = np.maximum(modified_psd, 0)
    modified_volume = integratePSDRegion( width, modified_psd, lower, upper )
    actual_delta = ( modified_volume - original_volume if operation == "addition" else original_volume - modified_volume )
    if not np.isclose( actual_delta, delta_volume, rtol=1e-8, atol=1e-12 ):
        raise RuntimeError( f"PSD modification volume mismatch: " f"requested={delta_volume:.12g}, " f"actual={actual_delta:.12g}." )
    return modified_psd
def validatePsdInput(simulation_details, delta_volume, operation, mode):
    """Validate PSD data and perturbation parameters."""
    if not isinstance(simulation_details, dict):
        raise TypeError("simulation_details must be a dictionary.")
    required_keys = {"psdPore", "psdDV"}
    missing_keys = required_keys - simulation_details.keys()
    if missing_keys:
        raise KeyError(f"Missing required keys: {sorted(missing_keys)}")
    width = np.asarray(simulation_details["psdPore"], dtype=float)
    psd = np.asarray(simulation_details["psdDV"], dtype=float)
    if width.ndim != 1 or psd.ndim != 1:
        raise ValueError("width and psd must be one-dimensional.")
    if len(width) != len(psd) or len(width) < 2:
        raise ValueError("width and psd must have the same length (at least 2).")
    if not np.all(np.isfinite(width)) or not np.all(np.isfinite(psd)):
        raise ValueError("width and psd must contain finite values.")
    if np.any(np.diff(width) <= 0):
        raise ValueError("width must be strictly increasing.")
    if np.any(psd < 0):
        raise ValueError("psd must be non-negative.")
    if not np.isfinite(delta_volume) or delta_volume < 0:
        raise ValueError("delta_volume must be finite and non-negative.")
    if operation not in ("addition", "transfer"):
        raise ValueError("operation must be 'addition' or 'transfer'.")
    if mode not in ("bin", "region"):
        raise ValueError("mode must be 'bin' or 'region'.")
    return width, psd
def resolvePsdModificationRegions( width, mode, target_index=None, source_index=None, modification_regions=None ):
    """Resolve source and target PSD modification regions."""
    if mode == "bin":
        edges = np.empty(len(width) + 1, dtype=float)
        edges[1:-1] = (width[:-1] + width[1:]) / 2
        edges[0] = width[0]
        edges[-1] = width[-1]

        if target_index is None:
            raise ValueError("target_index is required in bin mode.")
        if not 0 <= target_index < len(width):
            raise IndexError("Invalid target_index.")

        target_region = { "mode": "3flex", "lower": edges[target_index], "upper": edges[target_index + 1] }
        source_region = None

        if source_index is not None:
            if not 0 <= source_index < len(width):
                raise IndexError("Invalid source_index.")
            source_region = { "mode": "3flex", "lower": edges[source_index], "upper": edges[source_index + 1] }

    elif mode == "region":
        if not isinstance(modification_regions, dict):
            raise TypeError("modification_regions must be a dictionary.")
        if "target" not in modification_regions:
            raise KeyError("modification_regions must contain 'target'.")

        target = modification_regions["target"]
        target_region = { "mode": "3flex", "lower": float(target["lower"]), "upper": float(target["upper"]) }
        source_region = None

        if "source" in modification_regions:
            source = modification_regions["source"]
            source_region = { "mode": "3flex", "lower": float(source["lower"]), "upper": float(source["upper"]) }
    else:
        raise ValueError("Unsupported modification mode.")
    for name, region in (("target", target_region), ("source", source_region)):
        if region is None:
            continue
        lower, upper = region["lower"], region["upper"]
        if lower < width[0] or upper > width[-1] or lower >= upper:
            raise ValueError(f"Invalid {name} modification region.")
    if source_region is not None:
        overlap = ( max(target_region["lower"], source_region["lower"]) < min(target_region["upper"], source_region["upper"]) )
        if overlap:
            raise ValueError("Source and target regions must not overlap.")
    return source_region, target_region
def getPsdModificationShape( width, psd, region, distribution="proportional", location=None ):
    """Generate a PSD modification shape."""
    lower, upper = region["lower"], region["upper"]
    if distribution == "proportional":
        shape = np.zeros_like(psd)
        mask = (width >= lower) & (width <= upper)
        shape[mask] = psd[mask]
    elif distribution == "localized":
        if location is None:
            location = (lower + upper) / 2
        if not lower < location < upper:
            raise ValueError("location must be inside the selected region.")
        half_width = min(location - lower, upper - location)
        shape = np.maximum(1 - np.abs(width - location) / half_width, 0)
    else:
        raise ValueError("distribution must be 'proportional' or 'localized'.")
    shape_volume = integratePSDRegion(width, shape, lower, upper)
    if shape_volume <= 0:
        raise ValueError("Modification distribution has zero integrated volume.")
    return shape, shape_volume
def resolvePerturbationVolume( width, psd, source_region, delta_volume, distribution="proportional", location=None ):
    """Determine the feasible volume for a PSD transfer."""
    if source_region is None:
        return delta_volume
    shape, shape_volume = getPsdModificationShape( width, psd, source_region, distribution, location )
    valid = shape > 0
    if not np.any(valid):
        return 0.0
    max_factor = np.min(psd[valid] / shape[valid])
    max_volume = max_factor * shape_volume
    return min(delta_volume, max_volume)
def applyPsdModification( width, psd, source_region, target_region, delta_volume, operation="addition", 
                         distribution="proportional", location=None ):
    """Apply addition or transfer to the PSD."""
    modified_psd = psd.copy()
    if operation == "transfer":
        if source_region is None:
            raise ValueError("source_region is required for transfer.")
        modified_psd = modifyPSDByRegion( width=width, psd=modified_psd, region=source_region, 
                delta_volume=delta_volume, distribution=distribution, location=location, operation="removal" )

    modified_psd = modifyPSDByRegion( width=width, psd=modified_psd, region=target_region, delta_volume=delta_volume, 
                                     distribution=distribution, location=location, operation="addition" )
    return modified_psd
def calculatePsdModelInput(width, psd, descriptor_regions, x_variable):
    """Calculate the PSD descriptor used as the model input."""
    metrics = calculateSinglePSDMetrics( width=width, psd=psd, regions=descriptor_regions )

    if x_variable not in metrics:
        raise KeyError( f"Descriptor '{x_variable}' was not calculated. Available descriptors: {list(metrics.keys())}" )

    return float(metrics[x_variable]), metrics
def predictPerturbationModel(model, x):
    """Predict the model response and its confidence intervals."""
    prediction = mf.predictXYPI(model, np.asarray([x], dtype=float))
    row = prediction.iloc[0]

    return {
        "Y_estimate": float(row["Y_estimate"]),
        "CI_lower": float(row["CI_lower"]),
        "CI_upper": float(row["CI_upper"]),
        "PI_lower": float(row["PI_lower"]),
        "PI_upper": float(row["PI_upper"])
    }
def calculateModelPerturbation(
    sample,
    simulation_details,
    model,
    descriptor_regions,
    x_variable,
    y_variable = None,
    mode="bin",
    modification_regions=None,
    operation="addition",
    source_index=None,
    target_index=None,
    delta_volume=0.0,
    distribution="proportional",
    location=None,
    debug=False
):
    """
    Evaluate model response to a PSD perturbation.

    Parameters
    ----------
    sample : str
        Sample name.
    simulation_details : dict
        Original PSD data containing psdPore and psdDV.
    model : dict
        Fitted regression model.
    descriptor_regions : dict
        Regions used to calculate PSD descriptors.
    x_variable : str
        Descriptor used as the model input.
    mode : {"bin", "region"}
        PSD modification mode.
    modification_regions : dict, optional
        Source and target regions for region mode. ex:modification_regions={ "target": {"lower": 0.50, "upper": 0.65} },
    operation : {"addition", "transfer"}
        Addition increases total pore volume;
        transfer redistributes existing pore volume.
    source_index : int, optional
        Source bin index in bin mode.
    target_index : int, optional
        Target bin index in bin mode.
    delta_volume : float
        Requested pore volume change (cm3/g).
    distribution : {"proportional", "localized"}
        Distribution of the PSD modification.
    location : float, optional
        Center of localized modification.
    debug : bool
        Print intermediate calculation results.

    Returns
    -------
    dict
        Original and modified PSD descriptors and model predictions.
    """
    width, psd = validatePsdInput( simulation_details, delta_volume, operation, mode )

    source_region, target_region = resolvePsdModificationRegions( width, mode, target_index, source_index, modification_regions )

    if operation == "transfer":
        effective_delta_volume = resolvePerturbationVolume( width, psd, source_region, delta_volume, distribution, location )
        if effective_delta_volume <= 0:
            raise ValueError("No removable pore volume is available in the source region.")
    else:
        effective_delta_volume = delta_volume

    original_x, original_metrics = calculatePsdModelInput( width, psd, descriptor_regions, x_variable )
    original_prediction = predictPerturbationModel(model, original_x)

    modified_psd = applyPsdModification( width, psd, source_region, target_region, effective_delta_volume, 
                                        operation, distribution, location )

    modified_x, modified_metrics = calculatePsdModelInput( width, modified_psd, descriptor_regions, x_variable )
    modified_prediction = predictPerturbationModel(model, modified_x)

    original_total_volume = integratePSDRegion(width, psd, width[0], width[-1])
    modified_total_volume = integratePSDRegion( width, modified_psd, width[0], width[-1] )
    original_source_volume = ( integratePSDRegion(width, psd, source_region["lower"], source_region["upper"]) if source_region is not None else np.nan )
    modified_source_volume = ( integratePSDRegion(width, modified_psd, source_region["lower"], source_region["upper"]) if source_region is not None else np.nan )
    original_target_volume = integratePSDRegion( width, psd, target_region["lower"], target_region["upper"] )
    modified_target_volume = integratePSDRegion( width, modified_psd, target_region["lower"], target_region["upper"] )
    total_volume_change = modified_total_volume - original_total_volume
    volume_conserved = np.isclose(total_volume_change, 0.0, rtol=1e-8, atol=1e-10)
    result = {
        # Perturbation information
        "Sample": sample,
        "Mode": mode,
        "Operation": operation,
        "RequestedVolume": delta_volume,
        "EffectiveVolume": effective_delta_volume,
        "SourceRegion": source_region,
        "TargetRegion": target_region,

        # Volume information
        "OriginalTotalVolume": original_total_volume,
        "ModifiedTotalVolume": modified_total_volume,
        "TotalVolumeChange": total_volume_change,
        "OriginalSourceVolume": original_source_volume,
        "ModifiedSourceVolume": modified_source_volume,
        "SourceVolumeChange": modified_source_volume - original_source_volume,
        "OriginalTargetVolume": original_target_volume,
        "ModifiedTargetVolume": modified_target_volume,
        "TargetVolumeChange": modified_target_volume - original_target_volume,
        "VolumeConserved": volume_conserved,

        # PSD information
        "PSDWidth": width.copy(),
        "OriginalPSD": psd.copy(),
        "ModifiedPSD": modified_psd.copy(),
        "DeltaPSD": modified_psd - psd,

        # Descriptor information
        "X_variable": x_variable,
        "OriginalX": original_x,
        "ModifiedX": modified_x,
        "XChange": modified_x - original_x,
        "OriginalMetrics": original_metrics,
        "ModifiedMetrics": modified_metrics,

        # Model prediction
        "Y_variable": y_variable,
        "OriginalY": original_prediction["Y_estimate"],
        "ModifiedY": modified_prediction["Y_estimate"],
        "YChange": modified_prediction["Y_estimate"] - original_prediction["Y_estimate"],
        "OriginalPrediction": original_prediction,
        "ModifiedPrediction": modified_prediction
    }

    if debug:
        print(f"Sample: {sample}")
        print(f"Operation: {operation}")
        print(f"Requested volume: {delta_volume:.6f} cm3/g")
        print(f"Effective volume: {effective_delta_volume:.6f} cm3/g")
        print(f"Total volume change: {total_volume_change:.8g} cm3/g")
        print(f"{x_variable}: {original_x:.6f} -> {modified_x:.6f}")
        print(f"Model response ({y_variable}): {result['OriginalY']:.6f} -> {result['ModifiedY']:.6f}")
        print(f"Y change: {result['YChange']:.6f}")

    return result
def compareGCMCBinVolume(details):
    width = np.asarray(details["psdPore"], dtype=float)
    psd = np.asarray(details["psdDV"], dtype=float)
    simPore = np.asarray(details["simPore"], dtype=float)
    originalVolume = np.asarray(details["volume"], dtype=float)
    boundary = details["boundary"]

    valid = np.isfinite(width) & np.isfinite(psd)
    width, psd = width[valid], psd[valid]

    uniqueWidth, indices = np.unique(width, return_index=True)
    psd = psd[indices]
    width = uniqueWidth

    result = []
    for i, (lower, upper) in enumerate(
        zip(boundary["lower"], boundary["upper"])
    ):
        if lower < width[0] or upper > width[-1]:
            psdVolume = np.nan
        else:
            mask = (width > lower) & (width < upper)
            x = np.concatenate(([lower], width[mask], [upper]))
            y = np.interp(x, width, psd)
            psdVolume = np.trapezoid(y, x)

        result.append({
            "Pore": simPore[i],
            "PSD_Integrated_Volume": psdVolume,
            "Uptake_Original_Volume": originalVolume[i],
            "Difference": psdVolume - originalVolume[i]
                if np.isfinite(psdVolume) else np.nan
        })

    return pd.DataFrame(result)
def getModelOfGCMC2UptakeByPSD(simPore, pressures, simData, sampleAll, expData, simData_density,ModelVolumeAcc,pressure_min):
    sampleResults, simulationDetails, fitMetrics = psdUpt.calculatePsdWeightedSimulation(file_path=None, sampleAll=sampleAll, 
            expData=expData, simPore=simPore, pressures=pressures, simData=simData, ModelVolumeAcc=ModelVolumeAcc, 
             simData_density=simData_density, debug=False, export=False)
    validation = psdUpt.validationSimAndExp( sampleResults=sampleResults, expData=expData, pressures=pressures)
    modelfixed = None
    modelfit = psdUpt.fitValidationParameters(validation,validation_types=("absolute", ),plotflag=False,slope_models=modelfixed, 
                                       pressure_min=pressure_min, intercept_models=modelfixed)
    return modelfit
def calCheckSampleResult_uptake(modelfit,file_path,simPore,pressures,simData,simData_density,ModelVolumeAcc,plotFlag=False):
    sampleCheck = psdUpt.readPSD(file_path, sheet_name="checkPSD")
    expDataCheck = psdUpt.readExpUptake(file_path, sheet_name="checkExp")
    sampleResultsCheck, simulationDetailsCheck, _ = psdUpt.calculatePsdWeightedSimulation( file_path=None, sampleAll=sampleCheck, 
            expData=expDataCheck, simPore=simPore, pressures=pressures, simData=simData, ModelVolumeAcc=ModelVolumeAcc, 
            simData_density=simData_density, debug=False, export=False, expand="PSD_check" )
    predictionResults = psdUpt.predictExperimentalFromSimulation( sampleResults=sampleResultsCheck, simulationDetails=simulationDetailsCheck,
                        modelfit=modelfit, validation_type="absolute" )
    if plotFlag:
        predictionAnalysis = psdUpt.preparePredictionAnalysisData( predictionResults=predictionResults, 
                            expData=expDataCheck, modelfit=modelfit, validation_type="absolute" )
        psdUpt.plotPredictionAnalysisByPressure( predictionAnalysis, sample=None, pressure_type="sim",plot_residual=False)
    return simulationDetailsCheck, predictionResults
def resolveJointModificationRegion(lower, upper, psd_lower, psd_upper, range_policy="strict"):
    """Resolve the Selectivity modification region."""
    if range_policy not in ("strict", "overlap"):
        raise ValueError("range_policy must be 'strict' or 'overlap'.")
    if range_policy == "strict":
        if lower < psd_lower or upper > psd_upper:
            raise ValueError( f"GCMC bin ({lower:.4f}-{upper:.4f} nm) exceeds " 
                             f"Selectivity PSD range ({psd_lower:.4f}-{psd_upper:.4f} nm)." )
        return {"lower": lower, "upper": upper}
    overlap_lower = max(lower, psd_lower)
    overlap_upper = min(upper, psd_upper)
    if overlap_lower >= overlap_upper:
        raise ValueError( f"GCMC bin ({lower:.4f}-{upper:.4f} nm) does not overlap " 
                         f"with Selectivity PSD range ({psd_lower:.4f}-{psd_upper:.4f} nm)." )
    return {"lower": overlap_lower, "upper": overlap_upper}
def validateJointPerturbationInput(
    sample,
    simulationDetails_upt,
    simulationDetails_sel,
    source_index,
    target_index,
    operation,
    range_policy="strict"
):
    """Validate joint perturbation inputs and resolve Selectivity regions."""
    if operation == "addition":
        if target_index is None:
            raise ValueError("target_index is required for addition.")
    elif operation == "transfer":
        if source_index is None or target_index is None:
            raise ValueError("source_index and target_index are required for transfer.")
        if source_index == target_index:
            raise ValueError("Source and target indices must be different.")
    else:
        raise ValueError("operation must be 'addition' or 'transfer'.")

    if sample not in simulationDetails_upt:
        raise KeyError(f"Sample '{sample}' not found in Uptake simulation details.")

    boundary = simulationDetails_upt[sample]["boundary"]
    lower = np.asarray(boundary["lower"], dtype=float)
    upper = np.asarray(boundary["upper"], dtype=float)

    if len(lower) != len(upper):
        raise ValueError("Uptake GCMC boundary arrays must have the same length.")

    indices = {"target": target_index}
    if operation == "transfer":
        indices["source"] = source_index

    for name, index in indices.items():
        if not isinstance(index, (int, np.integer)):
            raise TypeError(f"{name}_index must be an integer.")
        if not 0 <= index < len(lower):
            raise IndexError(f"Invalid {name}_index: {index}.")

    details_sel = getPsdDetails(sample, simulationDetails_sel)
    width_sel = details_sel["psdPore"]

    modification_regions = {}
    for name, index in indices.items():
        modification_regions[name] = resolveJointModificationRegion(
            lower=lower[index],
            upper=upper[index],
            psd_lower=width_sel[0],
            psd_upper=width_sel[-1],
            range_policy=range_policy
        )

    return modification_regions,details_sel
def calculateJointPerturbation(
    sample,
    simulationDetails_upt,
    simulationDetails_sel,
    predictionResults_upt,
    simData,
    ModelVolumeAcc,
    model_sel,
    descriptor_regions,
    x_variable,
    y_variable=None,
    flagUsingDensity=False,
    simData_density=None,
    model_upt=None,
    validation_type="absolute",
    source_index=None,
    target_index=None,
    delta_volume=0.0,
    operation="addition",
    distribution="proportional",
    location=None,
    range_policy="strict",
    plotIndex=None,
    debug=False
):
    """
    Evaluate the joint effects of PSD perturbation on CO2 uptake
    and CO2/N2 selectivity.
    """

    # 1. Validate inputs and resolve modification regions.
    modification_regions,details_sel = validateJointPerturbationInput(
        sample=sample,
        simulationDetails_upt=simulationDetails_upt,
        simulationDetails_sel=simulationDetails_sel,
        source_index=source_index,
        target_index=target_index,
        operation=operation,
        range_policy=range_policy
    )

    # 2. Calculate Uptake perturbation.
    uptakeResult = psdUpt.calculatePerturbation(
        sample=sample,
        simulationDetails=simulationDetails_upt,
        predictionResults=predictionResults_upt,
        simData=simData,
        ModelVolumeAcc=ModelVolumeAcc,
        flagUsingDensity=flagUsingDensity,
        simData_density=simData_density,
        modelfit=model_upt,
        validation_type=validation_type,
        source_index=source_index,
        # target_index=target_index,
        delta_volume=delta_volume,
        operation=operation,
        plotIndex=plotIndex,
        debug=debug
    )

    # 3. Calculate Selectivity perturbation.
    selectivityResult = calculateModelPerturbation(
        sample=sample,
        simulation_details=details_sel,
        model=model_sel,
        descriptor_regions=descriptor_regions,
        x_variable=x_variable,
        y_variable=y_variable,
        mode="region",
        modification_regions=modification_regions,
        operation=operation,
        delta_volume=delta_volume,
        distribution=distribution,
        location=location,
        debug=debug
    )

    # 4. Combine results.
    jointResult = {
        "Sample": sample,
        "Operation": operation,
        "RangePolicy": range_policy,
        "SourceIndex": source_index,
        "TargetIndex": target_index,
        "SourceRegion": modification_regions.get("source"),
        "TargetRegion": modification_regions["target"],
        "RequestedVolume": delta_volume,
        "UptakeResult": uptakeResult,
        "SelectivityResult": selectivityResult
    }

    if debug:
        print(f"\n[Joint Perturbation] {sample}")
        print(f"Operation: {operation}")
        print(f"Source index: {source_index}")
        print(f"Target index: {target_index}")
        print(f"Requested volume: {delta_volume:.6f} cm3/g")
        print("Uptake result: completed")
        print(f"Selectivity change: {selectivityResult['YChange']:.6f}")

    return jointResult

regions_CompetitionIndex = { "High": (0.3,0.50), "Middle": (0.5,0.65), "Low": (0.65,0.8)}
xColumns_sel=[ "Centroid", "CompetitionIndex", "Skewness" ]
# yColumns_sel=[ "bA-T25", "SELE pyIAST", "E (J/mol)" ]
yColumns_sel=[ "SELE pyIAST", "E (J/mol)" ]
X_INDEX = "Centroid"
Y_INDEX = "SELE pyIAST"
##*****sheet_name****###
#PSD_uptake_GCMC:
# volume / boundary / simulationDensity / simulationUptake / PSD / exp / checkPSD / checkExp
#PSD_selectivity_3 descriptors
# PSD-GCMC-CO2 / thermalkinetic / thermalkinetic-CHECK / PSD-GCMC-CO2-CHECK / porosity

def main(file_path=None):
        # ==== 输入参数 ====
    pressure_min = 0.01 #kPa
    file_path = fl.getFile()
    setOutputDir(file_path)
        # # 选择文件
    
    simPore_upt, pressures_upt, simData_upt, sampleAll_upt, expData_upt, simData_density_upt,ModelVolumeAcc = getGCMCdata(file_path, pressure_min)
    psdData_sele, kineticdata_sele = getPSDandSelectivityData(file_path)

    model_upt = getModelOfGCMC2UptakeByPSD(simPore_upt, pressures_upt, simData_upt, sampleAll_upt, expData_upt,
                                            simData_density_upt, ModelVolumeAcc,pressure_min)
    simulationDetails_upt, prediction_upt = calCheckSampleResult_uptake(model_upt,file_path,simPore_upt,pressures_upt,simData_upt,simData_density_upt,ModelVolumeAcc)
    sample = "CC-20M10-Bi-800-2-1"
    comparison = compareGCMCBinVolume( simulationDetails_upt[sample] )

    print(comparison.round(8).to_string(index=False))

    # 1. Calculate PSD metrics
    metrics_sel = calCorrelationFor3descriptorsWithSele( psdData_sele, kineticdata_sele, confiden_flag=True, save_flag=False )

    # 2. Fit OLS models
    # model_linear, result_linear, summary_linear =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="linear", print_flag=True)
    model_linear, result_linear, summary_linear = fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, degree=1 )
    # model_quadratic, result_quadratic, summary_quadratic =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="quadratic", print_flag=True)
    model_quadratic, result_quadratic, summary_quadratic =  fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, degree=2 )
    prediction_check,psdData_sel_check = predictValidationSelectivity( file_path, model_linear, model_quadratic)

    for sample in prediction_check.index:
        # simulationDetails = getPsdDetails(sample, psdData_sel_check)
        jointResult = calculateJointPerturbation(
            sample=sample,
            simulationDetails_upt=simulationDetails_upt,
            simulationDetails_sel=psdData_sel_check,
            predictionResults_upt=prediction_upt,
            simData=simData_upt,
            ModelVolumeAcc=ModelVolumeAcc,
            model_sel=model_quadratic,
            model_upt=model_upt,
            descriptor_regions=regions_CompetitionIndex,
            x_variable=X_INDEX,
            y_variable=Y_INDEX,
            target_index=3,
            source_index=5,
            delta_volume=0.02,
            operation="transfer",
            range_policy="overlap",
            debug=True
        )
        simulationDetails = getPsdDetails(sample, psdData_sel_check)
        result_addition = calculateModelPerturbation(
            sample=sample,
            simulation_details=simulationDetails,
            model=model_quadratic,
            x_variable="Centroid",
            mode="region",
            modification_regions={ "target": {"lower": 0.40, "upper": 0.5} ,"source": {"lower": 0.60, "upper": 0.7} },
            descriptor_regions=regions_CompetitionIndex,
            operation="transfer",
            delta_volume=0.02,
            debug=True
        )

    diagnostics = diagnoseCentroidSelectivityModels( metrics_sel, kineticdata_sele, result_linear, model_linear, 
                                                    result_quadratic, model_quadratic,save_flag=True )
    plotCentroidSelectivityFit( result_linear, model_linear, result_quadratic, model_quadratic,model_type="quadratic" )
    fig, ax = plotCentroidSelectivityFit( result_linear, model_linear, result_quadratic, model_quadratic,model_type="quadratic",prediction_check=prediction_check )
    plt.show(block=False)
    y=0

if __name__ == "__main__": 
    f = sys.argv[1] if len(sys.argv) > 1 else None
    main(f)