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

def fitCentroidSelectivityOLS( metrics, kineticdata, centroid_col="Centroid", selectivity_col="SELE pyIAST", 
                              model_type="linear", alpha=0.05, print_flag=True):

    if centroid_col not in metrics.columns:
        raise KeyError(f"Centroid column not found: {centroid_col}")
    if selectivity_col not in kineticdata.columns:
        raise KeyError(f"Selectivity column not found: {selectivity_col}")
    if not metrics.index.is_unique or not kineticdata.index.is_unique:
        raise ValueError("Sample index must be unique.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")

    data = pd.concat([ metrics[centroid_col].rename("Centroid"), kineticdata[selectivity_col].rename("Selectivity") ], axis=1, join="inner")

    data = data.apply(pd.to_numeric, errors="coerce")
    data = data.replace([np.inf, -np.inf], np.nan).dropna()

    x = data["Centroid"].to_numpy(dtype=float)
    y = data["Selectivity"].to_numpy(dtype=float)

    # Fit selected model
    model, y_fit, residual = _fitCentroidSelectivityModel( x, y, model_type=model_type )
    model["alpha"] = alpha
    model["centroid_col"] = centroid_col
    model["selectivity_col"] = selectivity_col
    model["samples"] = tuple(data.index)

    # Prediction intervals
    prediction = predictCentroidSelectivityPI( model, data["Centroid"], alpha=alpha )
    prediction.insert(1, "Selectivity_observed", y)
    prediction["Residual"] = residual

    raw_beta = model["coefficients_raw"]
    summary_values = {
        "Model_type": model_type,
        "N": model["n"],
        "Intercept": raw_beta[0],
        "Slope": raw_beta[1],
        "SSE": model["SSE"],
        "R2": model["R2"],
        "Residual_SE": model["residual_se"],
        "Degrees_of_freedom": model["df"],
        "Confidence_level": 1 - alpha,
        "Centroid_min": model["x_min"],
        "Centroid_max": model["x_max"]
    }

    if model["degree"] >= 2:
        summary_values["Quadratic_coefficient"] = raw_beta[2]

    summary = pd.DataFrame({"Value": summary_values})
    summary.index.name = "Parameter"

    if print_flag:
        print(f"\nModel: {model_type}")
        print(prediction)
        print(summary)

    return model, prediction, summary
def compareCentroidSelectivityOLSModels(model_linear, model_quadratic):
    if model_linear["model_type"] != "linear":
        raise ValueError("First model must be linear.")
    if model_quadratic["model_type"] != "quadratic":
        raise ValueError("Second model must be quadratic.")
    if model_linear["samples"] != model_quadratic["samples"]:
        raise ValueError("Models must use the same samples.")

    df_num = model_quadratic["p"] - model_linear["p"]
    df_den = model_quadratic["df"]

    delta_SSE = model_linear["SSE"] - model_quadratic["SSE"]
    if delta_SSE < -1e-10:
        raise ValueError("Quadratic SSE cannot exceed linear SSE.")

    F = (max(delta_SSE, 0) / df_num) / ( model_quadratic["SSE"] / df_den )
    p_value = stats.f.sf(F, df_num, df_den)

    result = pd.DataFrame({
        "Value": {
            "Linear_R2": model_linear["R2"],
            "Quadratic_R2": model_quadratic["R2"],
            "Linear_SSE": model_linear["SSE"],
            "Quadratic_SSE": model_quadratic["SSE"],
            "Delta_SSE": delta_SSE,
            "F_statistic": F,
            "F_p_value": p_value,
            "DF_numerator": df_num,
            "DF_denominator": df_den
        }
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

    shapiro = stats.shapiro(residual)

    z = (centroid - model["x_center"]) / model["x_scale"]
    terms = np.column_stack([ z**k for k in range(1, model["p"]) ])
    X = np.column_stack([np.ones(len(z)), terms])
    y_aux = residual**2

    beta, *_ = np.linalg.lstsq(X, y_aux, rcond=None)
    fitted_aux = X @ beta

    SST = np.sum((y_aux - np.mean(y_aux))**2)
    SSE = np.sum((y_aux - fitted_aux)**2)
    R2_aux = max(0, 1 - SSE / SST) if SST > 0 else np.nan

    n = len(residual)
    k = model["p"] - 1
    df_resid = n - k - 1

    BP_LM = n * R2_aux
    BP_LM_p = stats.chi2.sf(BP_LM, k)

    BP_F = (R2_aux / k) / ((1 - R2_aux) / df_resid)
    BP_F_p = stats.f.sf(BP_F, k, df_resid)

    return pd.DataFrame({
        "Statistic": [
            "Shapiro_W",
            "Shapiro_p",
            "Breusch_Pagan_LM",
            "Breusch_Pagan_p",
            "Breusch_Pagan_F",
            "Breusch_Pagan_F_p"
        ],
        "Value": [
            shapiro.statistic,
            shapiro.pvalue,
            BP_LM,
            BP_LM_p,
            BP_F,
            BP_F_p
        ]
    })
def crossValidateCentroidSelectivityOLS( metrics, kineticdata, model_type="linear", centroid_col="Centroid", selectivity_col="SELE pyIAST"):

    data = pd.concat([ metrics[centroid_col].rename("Centroid"), kineticdata[selectivity_col].rename("Selectivity") ], axis=1, join="inner")

    data = data.apply(pd.to_numeric, errors="coerce")
    data = data.replace([np.inf, -np.inf], np.nan).dropna()

    if not data.index.is_unique:
        raise ValueError("Sample index must be unique.")

    rows = []
    for sample in data.index:
        train = data.drop(index=sample)
        test = data.loc[sample]

        model, _, _ = _fitCentroidSelectivityModel( train["Centroid"].to_numpy(dtype=float), train["Selectivity"].to_numpy(dtype=float), model_type=model_type )

        pred = predictCentroidSelectivityPI( model, [test["Centroid"]], sample_names=[sample] )

        y_pred = pred["Selectivity_estimate"].iloc[0]
        rows.append({
            "sample": sample,
            "Observed": test["Selectivity"],
            "Predicted_LOO": y_pred,
            "Residual_LOO": test["Selectivity"] - y_pred
        })

    result = pd.DataFrame(rows).set_index("sample")
    error = result["Residual_LOO"].to_numpy()

    summary = pd.DataFrame({
        "Value": {
            "LOOCV_RMSE": np.sqrt(np.mean(error**2)),
            "LOOCV_MAE": np.mean(np.abs(error)),
            "LOOCV_Bias": np.mean(error)
        }
    })
    return result, summary

def diagnoseCentroidSelectivityInfluence(prediction, model):
    residual = prediction["Residual"].to_numpy(dtype=float)
    centroid = prediction["Centroid"].to_numpy(dtype=float)

    n = len(residual)
    p = model["p"]
    df = n - p

    if n != model["n"]:
        raise ValueError("Prediction data and model sample size do not match.")
    if df <= 1:
        raise ValueError("Insufficient residual degrees of freedom.")

    z = (centroid - model["x_center"]) / model["x_scale"]
    X = np.vander(z, N=p, increasing=True)

    # Leverage
    leverage = np.einsum(
        "ij,jk,ik->i", X, model["xtx_inv"], X
    )
    leverage = np.clip(leverage, 0, 1 - 1e-12)

    # Residual variance
    SSE = np.sum(residual**2)
    MSE = SSE / df
    residual_se = np.sqrt(MSE)

    # Internally studentized residual
    studentized = residual / (
        residual_se * np.sqrt(1 - leverage)
    )

    # Externally studentized residual
    deleted_SSE = SSE - residual**2 / (1 - leverage)
    deleted_MSE = np.maximum(deleted_SSE, 0) / (df - 1)
    deleted_se = np.sqrt(deleted_MSE)

    studentized_external = np.divide(
        residual,
        deleted_se * np.sqrt(1 - leverage),
        out=np.full(n, np.nan),
        where=deleted_se > 0
    )

    # Cook's distance
    cooks_distance = (
        residual**2 / (p * MSE)
        * leverage / (1 - leverage)**2
    )

    # DFFITS
    dffits = studentized_external * np.sqrt(
        leverage / (1 - leverage)
    )

    # Screening thresholds
    leverage_threshold = 2 * p / n
    cooks_threshold = 4 / n
    dffits_threshold = 2 * np.sqrt(p / n)

    result = pd.DataFrame({
        "Centroid": centroid,
        "Residual": residual,
        "Leverage": leverage,
        "Studentized_Residual": studentized,
        "Externally_Studentized_Residual": studentized_external,
        "Cooks_Distance": cooks_distance,
        "DFFITS": dffits,
        "High_Leverage": leverage > leverage_threshold,
        "Large_Externally_Studentized_Residual": np.abs(studentized_external) > 2,
        "Large_Cooks_Distance": cooks_distance > cooks_threshold,
        "Large_DFFITS": np.abs(dffits) > dffits_threshold
    }, index=pd.Index(prediction.index, name="sample"))

    flag_columns = [
        "High_Leverage",
        "Large_Externally_Studentized_Residual",
        "Large_Cooks_Distance",
        "Large_DFFITS"
    ]
    result["Flag_for_review"] = result[flag_columns].any(axis=1)

    summary = pd.DataFrame({
        "Value": {
            "N": n,
            "Model_parameters": p,
            "Residual_SE": residual_se,
            "Leverage_threshold": leverage_threshold,
            "Cook_Distance_threshold": cooks_threshold,
            "DFFITS_threshold": dffits_threshold,
            "Max_Leverage": np.max(leverage),
            "Max_abs_Externally_Studentized_Residual": np.nanmax(np.abs(studentized_external)),
            "Max_Cooks_Distance": np.max(cooks_distance),
            "Max_abs_DFFITS": np.nanmax(np.abs(dffits)),
            "High_Leverage_count": int(result["High_Leverage"].sum()),
            "Large_Externally_Studentized_Residual_count": int(result["Large_Externally_Studentized_Residual"].sum()),
            "Large_Cooks_Distance_count": int(result["Large_Cooks_Distance"].sum()),
            "Large_DFFITS_count": int(result["Large_DFFITS"].sum()),
            "Flag_for_review_count": int(result["Flag_for_review"].sum())
        }
    })
    summary.index.name = "Parameter"

    return result, summary

def predictValidationSelectivity(file_path, model_linear, model_quadratic):
    psdData_sel_check, kineticdata_sel_check = getPSDandSelectivityDataForCheck(file_path)
    metrics_sel_check = calCorrelationFor3descriptorsWithSele(
        psdData_sel_check, kineticdata_sel_check, check_flag=True)

    centroid = metrics_sel_check["Centroid"]
    observed = kineticdata_sel_check.loc[centroid.index, "SELE pyIAST"]

    prediction_linear = predictCentroidSelectivityPI(model_linear, centroid)
    prediction_quadratic = predictCentroidSelectivityPI(model_quadratic, centroid)

    result = pd.DataFrame(index=centroid.index)
    result["Centroid"] = centroid
    result["Selectivity_observed"] = observed

    for name, prediction in [ ("Linear", prediction_linear), ("Quadratic", prediction_quadratic) ]:
        result[f"Selectivity_{name}"] = prediction["Selectivity_estimate"]

        result[f"CI_lower_{name}"] = prediction["CI_lower"]
        result[f"CI_upper_{name}"] = prediction["CI_upper"]
        result[f"CI_width_{name}"] = ( prediction["CI_upper"] - prediction["CI_lower"])

        result[f"PI_lower_{name}"] = prediction["PI_lower"]
        result[f"PI_upper_{name}"] = prediction["PI_upper"]
        result[f"PI_width_{name}"] = prediction["PI_width"]

        result[f"Extrapolation_{name}"] = prediction["Extrapolation"]

        result[f"Residual_{name}"] = ( result["Selectivity_observed"] - result[f"Selectivity_{name}"])

    return result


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
    model_linear, result_linear, summary_linear =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="linear", print_flag=True)

    model_quadratic, result_quadratic, summary_quadratic =fitCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="quadratic", print_flag=True)

    prediction_check = predictValidationSelectivity( file_path, model_linear, model_quadratic)
    with pd.option_context("display.max_columns", None, "display.width", None, "display.max_colwidth", None):
        print(prediction_check.round(4))

    # 3. Residual diagnostics
    residual_test_linear = testCentroidSelectivityResiduals( result_linear, model_linear )
    residual_test_quadratic = testCentroidSelectivityResiduals( result_quadratic, model_quadratic )
    print("\n===== Linear: Residual diagnostics =====")
    print(residual_test_linear)
    print("\n===== Quadratic: Residual diagnostics =====")
    print(residual_test_quadratic)
    # 4. Model comparison
    model_comparison = compareCentroidSelectivityOLSModels( model_linear, model_quadratic )
    print("\n===== Linear vs. Quadratic =====")
    print(model_comparison)
    # 5. LOOCV
    loo_linear, loo_linear_summary = crossValidateCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="linear" )
    loo_quadratic, loo_quadratic_summary = crossValidateCentroidSelectivityOLS( metrics_sel, kineticdata_sele, model_type="quadratic" )
    print("\n===== Linear: LOOCV =====")
    print(loo_linear_summary)
    print("\n===== Quadratic: LOOCV =====")
    print(loo_quadratic_summary)
        # 6. Influence diagnostics
    influence_linear, influence_summary_linear = \
        diagnoseCentroidSelectivityInfluence(result_linear, model_linear)

    influence_quadratic, influence_summary_quadratic = \
        diagnoseCentroidSelectivityInfluence(result_quadratic, model_quadratic)

    print("\n===== Linear: Influence diagnostics summary =====")
    print(influence_summary_linear)
    print("\n===== Linear: Influence diagnostics by sample =====")
    print(influence_linear.sort_values("Cooks_Distance", ascending=False))

    print("\n===== Quadratic: Influence diagnostics summary =====")
    print(influence_summary_quadratic)
    print("\n===== Quadratic: Influence diagnostics by sample =====")
    print(influence_quadratic.sort_values("Cooks_Distance", ascending=False))
    # 6. Residual diagnostic plots
    fig_linear, axes_linear = plotCentroidSelectivityDiagnostics( result_linear )
    fig_quadratic, axes_quadratic = plotCentroidSelectivityDiagnostics( result_quadratic )
    # 7. Influence diagnostic plots
    fig_influence_linear, ax_influence_linear = \
        plotCentroidSelectivityInfluence(influence_linear)

    fig_influence_quadratic, ax_influence_quadratic = \
        plotCentroidSelectivityInfluence(influence_quadratic)
    plt.show()


    y=0

if __name__ == "__main__": 
    f = sys.argv[1] if len(sys.argv) > 1 else None
    main(f)