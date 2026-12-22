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

def getGCMCdata(file_path, pressure_min):
    HeliumFraction, ModelVolumeAcc = psdUpt.readVolumeAndHeliumVoidFraction(file_path,sheet_name="volume")
    simPore,pressures,simData = psdUpt.readSimulationUptake(file_path,pressure_min=pressure_min)
    _,_,simData_density = psdUpt.readSimulationDensity(file_path,HeliumFraction,pressure_min=pressure_min)
    sampleAll = psdUpt.readPSD(file_path)
    expData =psdUpt.readExpUptake(file_path)
    return simPore, pressures, simData, sampleAll, expData, simData_density

def getPSDandSelectivityData(file_path):
    psd_sheet = "PSD-GCMC-CO2"
    kinetic_sheet = "thermalkinetic"    
    psdData, out_path, validFile, pdsMeta = fl.readFileBySheetWithMultiLevelHeader(file_path, psd_sheet, expand="correlation_stati2_E VS HENRY")
    kineticdata, kineticMeta = fl.readTableBySheet(file_path, kinetic_sheet)
    psdData = dop.naturalSortData(psdData,axis=1)
    kineticdata = dop.naturalSortData(kineticdata)
    return psdData, kineticdata

def getPSDandSelectivityDataForCheck(file_path):
    psd_sheet = "PSD-GCMC-CO2-CHECK"
    kinetic_sheet = "thermalkinetic-CHECK"    
    psdData, out_path, validFile, pdsMeta = fl.readFileBySheetWithMultiLevelHeader(file_path, psd_sheet, expand="correlation_stati2_E VS HENRY")
    kineticdata, kineticMeta = fl.readTableBySheet(file_path, kinetic_sheet)
    psdData = dop.naturalSortData(psdData,axis=1)
    kineticdata = dop.naturalSortData(kineticdata)
    return psdData, kineticdata

def calCorrelationFor3descriptorsWithSele(psdData, kineticdata, check_flag=False, confiden_flag=False, save_flag=False):
    metrics = psdSel.calculatePSDMetrics(psdData, regions_sel)
    if check_flag:
        return metrics
    X, Y, summary, results = dop.crossCorrelationAnalysis( metrics, kineticdata,xColumns_sel,yColumns_sel )
    # X_metrix, Y_metrix, summary_metrix, results_metrix = dop.matrixCorrelationAnalysis( metrics, kineticdata)

    if confiden_flag:
        statisticAnalysis = psdSel.staristicAnalysisForPSDdecay( psdData, metrics=metrics, kineticdata=kineticdata, 
                metric_names=xColumns_sel, target_names=yColumns_sel, regions = regions_sel, statistic_names=("Pearson_r", "R2"), 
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

def predictValidationSelectivity(file_path, model_linear, model_quadratic):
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
    return result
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

regions_sel = { "High": (0.3,0.50), "Middle": (0.5,0.65), "Low": (0.65,0.8)}
xColumns_sel=[ "Centroid", "CompetitionIndex", "Skewness" ]
# yColumns_sel=[ "bA-T25", "SELE pyIAST", "E (J/mol)" ]
yColumns_sel=[ "SELE pyIAST", "E (J/mol)" ]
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
    
    simPore_upt, pressures_upt, simData_upt, sampleAll_upt, expData_upt, simData_density_upt = getGCMCdata(file_path, pressure_min)
    psdData_sele, kineticdata_sele = getPSDandSelectivityData(file_path)

    # 1. Calculate PSD metrics
    metrics_sel = calCorrelationFor3descriptorsWithSele( psdData_sele, kineticdata_sele, confiden_flag=True, save_flag=False )

    # 2. Fit OLS models
    # model_linear, result_linear, summary_linear =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="linear", print_flag=True)
    model_linear, result_linear, summary_linear = fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, degree=1 )
    # model_quadratic, result_quadratic, summary_quadratic =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="quadratic", print_flag=True)
    model_quadratic, result_quadratic, summary_quadratic =  fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, degree=2 )
    prediction_check = predictValidationSelectivity( file_path, model_linear, model_quadratic)
    with pd.option_context("display.max_columns", None, "display.width", None, "display.max_colwidth", None):
        print(prediction_check.round(4))

    diagnostics = diagnoseCentroidSelectivityModels( metrics_sel, kineticdata_sele, result_linear, model_linear, 
                                                    result_quadratic, model_quadratic,save_flag=True )
    plotCentroidSelectivityFit( result_linear, model_linear, result_quadratic, model_quadratic,model_type="quadratic" )
    fig, ax = plotCentroidSelectivityFit( result_linear, model_linear, result_quadratic, model_quadratic,model_type="quadratic",prediction_check=prediction_check )
    plt.show()
    y=0

if __name__ == "__main__": 
    f = sys.argv[1] if len(sys.argv) > 1 else None
    main(f)