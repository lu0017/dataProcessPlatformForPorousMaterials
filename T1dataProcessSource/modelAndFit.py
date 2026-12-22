from common import *
import T1dataProcessSource.dataOperation as dop
def calculateFitMetrics(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    if y_true.shape != y_pred.shape:
        raise ValueError( "y_true and y_pred must have the same shape." )
    residual = y_true - y_pred
    ss_res = np.sum(residual ** 2)
    ss_tot = np.sum( (y_true - np.mean(y_true)) ** 2 )
    if ss_tot > 0:
        r2 = 1 - ss_res / ss_tot
    else:
        r2 = np.nan
    rmse = np.sqrt( np.mean(residual ** 2) )
    y_mean = np.mean(y_true)
    rmse_rel = ( rmse / (np.abs(y_mean) + 1e-12) )
    y_range = ( np.max(y_true) - np.min(y_true) )
    rmse_nrm = ( rmse / (y_range + 1e-12) )
    mae = np.mean( np.abs(residual) )
    with np.errstate( divide="ignore", invalid="ignore" ):
        relative_residual = np.where( y_true != 0, residual / y_true, 0.0 )
    mape = np.mean( np.abs(relative_residual) ) * 100
    return {
        "Residual": residual,
        "RelativeResidual": relative_residual,
        "SSE": ss_res,
        "R2": r2,
        "RMSE": rmse,
        "RMSE_rel": rmse_rel,
        "RMSE_nrm": rmse_nrm,
        "MAE": mae,
        "MAPE": mape,
    }
def calculateModelSelectionMetrics( sse, n, k):
    """
    Calculate model selection metrics.
    Parameters
    ----------
    sse : float
        Sum of squared errors.
    n : int
        Number of observations.
    k : int
        Number of fitted parameters.
    Returns
    -------
    dict
        {
            "AIC": ...,
            "AICc": ...
        }
    """
    # ==========================================================
    # Validate
    # ==========================================================
    if not np.isfinite(sse):
        return { "AIC": np.nan, "AICc": np.nan }
    # ==========================================================
    # AIC
    # ==========================================================
    if sse > 0:
        aic = ( n * np.log(sse / n) + 2 * k )
    elif sse == 0:
        aic = -np.inf
    else:
        aic = np.nan
    # ==========================================================
    # AICc
    # ==========================================================
    if ( np.isfinite(aic) and n - k - 1 > 0 ):
        aicc = ( aic + 2 * k * (k + 1) / (n - k - 1) )
    elif aic == -np.inf:
        aicc = -np.inf
    else:
        aicc = np.inf
    return {
        "AIC": aic,
        "AICc": aicc
    }
def compute_fit_metrics(fit_x, fit_y, exp_x, exp_y, method='linear', use_interp=True,):
    # from sklearn.metrics import r2_score 旧版，新版是computeFitMetrics（）
    """
    计算拟合曲线与实验数据的拟合指标
    包括：
    - 残差 residuals
    - 相对残差 rems
    - R² r2
    自动处理拟合数据和实验数据维度不一致，通过插值对齐。
    参数:
    fit_x, fit_y : 拟合曲线数据
    exp_x, exp_y : 实验数据
    method : 插值方法，默认线性插值
    返回:
    residuals, relative_residuals, r2, rmsd
    """
    # 拟合曲线插值到实验点
    if use_interp:
        interp_func = interp1d(fit_x, fit_y, kind=method, fill_value="extrapolate")
        fit_y_interp = interp_func(exp_x)
    else:   ##计算全局数据时，不能使用插值，必须在调用函数前保证数据点数和顺序的准确性
        fit_y_interp = fit_y
    # 残差
    residuals = exp_y - fit_y_interp
    # 相对残差
    with np.errstate(divide='ignore', invalid='ignore'):
        relative_residuals = np.where(exp_y != 0, residuals / exp_y, 0.0)
    # R²
    r2 = r2_score(exp_y, fit_y_interp)
    rmsd = np.sqrt(np.mean((residuals)**2))
    return residuals, relative_residuals, r2, rmsd
def computeFitMetrics( fit_x, fit_y, exp_x, exp_y, method="linear", use_interp=True, allow_extrapolation=False):
    """
    Compute fit metrics between a fitted/predicted curve
    and experimental data.
    The fitted curve is aligned to the experimental pressure
    points by interpolation.
    Parameters
    ----------
    fit_x, fit_y : array-like
        Pressure and uptake of the fitted/predicted curve.
    exp_x, exp_y : array-like
        Pressure and uptake of the experimental data.
    method : str, default="linear"
        Interpolation method.
    use_interp : bool, default=True
        Whether to interpolate the fitted curve onto the
        experimental x coordinates.
    allow_extrapolation : bool, default=False
        Whether to allow extrapolation outside the overlapping
        x range.
    Returns
    -------
    dict
        Metrics returned by calculateFitMetrics().
    """
    fit_x = np.asarray(fit_x, dtype=float).ravel()
    fit_y = np.asarray(fit_y, dtype=float).ravel()
    exp_x = np.asarray(exp_x, dtype=float).ravel()
    exp_y = np.asarray(exp_y, dtype=float).ravel()
    # ======================================================
    # Basic validation
    # ======================================================
    if fit_x.size != fit_y.size:
        raise ValueError( "fit_x and fit_y must have the same length." )
    if exp_x.size != exp_y.size:
        raise ValueError( "exp_x and exp_y must have the same length." )
    if fit_x.size == 0 or exp_x.size == 0:
        raise ValueError( "Fit and experimental data must not be empty." )
    # ======================================================
    # Sort by x
    # ======================================================
    fit_idx = np.argsort(fit_x)
    fit_x = fit_x[fit_idx]
    fit_y = fit_y[fit_idx]
    exp_idx = np.argsort(exp_x)
    exp_x = exp_x[exp_idx]
    exp_y = exp_y[exp_idx]
    # ======================================================
    # Align x coordinates
    # ======================================================
    if use_interp:
        if allow_extrapolation:
            interp_func = interp1d( fit_x, fit_y, kind=method, fill_value="extrapolate", bounds_error=False )
            exp_x_eval = exp_x
            exp_y_eval = exp_y
            fit_y_aligned = interp_func( exp_x_eval )
        else:
            # --------------------------------------------------
            # Use only overlapping x range
            # --------------------------------------------------
            xmin = max( fit_x.min(), exp_x.min() )
            xmax = min( fit_x.max(), exp_x.max() )
            mask = ( (exp_x >= xmin) & (exp_x <= xmax) )
            exp_x_eval = exp_x[mask]
            exp_y_eval = exp_y[mask]
            if exp_x_eval.size < 2:
                raise ValueError( "Less than two overlapping points between fit and experimental data." )
            interp_func = interp1d( fit_x, fit_y, kind=method, bounds_error=False )
            fit_y_aligned = interp_func( exp_x_eval )
    else:
        if fit_y.shape != exp_y.shape:
            raise ValueError( "fit_y and exp_y must have the same shape when use_interp=False." )
        exp_x_eval = exp_x
        exp_y_eval = exp_y
        fit_y_aligned = fit_y
    # ======================================================
    # Calculate metrics
    # ======================================================
    return calculateFitMetrics( y_true=exp_y_eval, y_pred=fit_y_aligned )
def compute_global_fit_metrics(exp_y, fit_y):
    #旧版，新版是computeGlobalFitMetrics（）
    """
    计算全局拟合评价指标（global metrics）
    Parameters
    ----------
    exp_y : array-like
        所有实验数据（可由多温度、多等温线拼接而成）
    fit_y : array-like
        与 exp_y 一一对应的拟合数据
    Returns
    -------
    metrics : dict
        {
            "residuals": ndarray,
            "relative_residuals": ndarray,
            "R2": float,
            "RMSD": float
        }
    """
    import numpy as np
    from sklearn.metrics import r2_score
    exp_y = np.asarray(exp_y)
    fit_y = np.asarray(fit_y)
    if exp_y.shape != fit_y.shape:
        raise ValueError("exp_y and fit_y must have the same shape.")
    # residuals
    residuals = exp_y - fit_y
    # relative residuals
    with np.errstate(divide='ignore', invalid='ignore'):
        relative_residuals = np.where(exp_y != 0, residuals / exp_y, 0.0)
    # R²
    r2 = r2_score(exp_y, fit_y)
    # RMSD
    rmsd = np.sqrt(np.mean(residuals ** 2))
    return residuals, relative_residuals, r2, rmsd
def computeGlobalFitMetrics( exp_y, fit_y):
    """
        计算全局拟合评价指标（global metrics）
        Parameters
        ----------
        exp_y : array-like
            所有实验数据（可由多温度、多等温线拼接而成）
        fit_y : array-like
            与 exp_y 一一对应的拟合数据
    """
    exp_y = np.asarray( exp_y, dtype=float )
    fit_y = np.asarray( fit_y, dtype=float )
    if exp_y.shape != fit_y.shape:
        raise ValueError( "exp_y and fit_y must have the same shape." )
    return calculateFitMetrics( y_true=exp_y, y_pred=fit_y )
def buildInterpolationFunction( x, y, method="pchip", extrapolate=False):
    """
    Build interpolation function.
    Parameters
    ----------
    x : array-like
    y : array-like
    method : str
        "pchip", "linear", "cubic"
    extrapolate : bool
    """
    if method.lower() == "pchip":
        return PchipInterpolator(x, y, extrapolate=extrapolate)
    elif method.lower() == "linear":
        return interp1d( x, y, kind="linear", bounds_error=False, fill_value=np.nan )
    elif method.lower() == "cubic":
        return CubicSpline( x, y, extrapolate=extrapolate )
    else:
        raise ValueError(f"Unknown interpolation method: {method}")
def interpolateData( x, y, x_interp=None, n_points=50, method="pchip", extrapolate=False):
    """
    Interpolate one dataset.
    Parameters
    ----------
    x : array-like
        Original x values.
    y : array-like
        Original y values.
    x_interp : array-like, optional
        Interpolation x values. If None, uniformly generate
        n_points within the data range.
    n_points : int, default=50
        Number of interpolation points when x_interp is None.
    method : {"pchip", "linear", "cubic"}, default="pchip"
    Returns
    -------
    x_interp : ndarray
        Interpolation x values.
    y_interp : ndarray
        Interpolated y values.
    interp_func : callable
        Interpolation function.
    """
    if x_interp is None:
        x_interp = np.linspace( np.min(x), np.max(x), n_points )
    interp_func = buildInterpolationFunction( x, y, method=method, extrapolate=extrapolate )
    y_interp = interp_func(x_interp)
    return x_interp, y_interp, interp_func
def multiDataInterpolation( x_data, y_data, x_common=None, n_points=50, method="pchip"):
    """
    Interpolate multiple datasets onto a common x grid.
    Parameters
    ----------
    x_data : dict
        Dictionary of x arrays.
    y_data : dict
        Dictionary of y arrays.
    x_common : array-like, optional
        Common interpolation coordinates.
        If None, they are automatically generated.
    n_points : int, default=50
        Number of interpolation points when x_common is None.
    method : {"pchip", "linear", "cubic"}, default="pchip"
    Returns
    -------
    df_interp : pandas.DataFrame
        Interpolated datasets.
        The first column is 'x_common'.
    interp_funcs : dict
        Dictionary of interpolation functions.
    """
    if x_data.keys() != y_data.keys():
        raise ValueError("x_data and y_data must have identical keys.")
    if x_common is None:
        x_common = dop.generateCommonX( x_data, n_points=n_points )
    result = { "x_common": x_common }
    interp_funcs = {}
    for key in x_data:
        _, y_interp, interp_func = interpolateData( x=x_data[key], y=y_data[key], x_interp=x_common, method=method )
        result[key] = y_interp
        interp_funcs[key] = interp_func
    df_interp = pd.DataFrame(result)
    return df_interp, interp_funcs
def fitLinear( x, y, x_name="x", y_name="y", dropna=True):
    """
    Perform simple linear regression.
    Model
    -----
        y = slope * x + intercept
    """
    # ======================================================
    # 1. Convert to numpy arrays
    # ======================================================
    x = np.asarray( x, dtype=float )
    y = np.asarray( y, dtype=float )
    # ======================================================
    # 2. Remove invalid values
    # ======================================================
    if dropna:
        mask = ( np.isfinite(x) & np.isfinite(y) )
        x = x[mask]
        y = y[mask]
    if len(x) < 2:
        raise ValueError( "Not enough valid data." )
    # ======================================================
    # 3. Linear regression
    # ======================================================
    reg = linregress( x, y )
    # ======================================================
    # 4. Parameters
    # ======================================================
    parameters = {
        "slope": reg.slope,
        "intercept": reg.intercept
    }
    parameter_stderr = {
        "slope": reg.stderr,
        "intercept": getattr( reg, "intercept_stderr", np.nan )
    }
    # ======================================================
    # 5. Fitted values
    # ======================================================
    y_fit = linearModel( x, slope=reg.slope, intercept=reg.intercept )
    # ======================================================
    # 6. Common fit metrics
    # ======================================================
    fit_metrics = calculateFitMetrics( y_true=y, y_pred=y_fit )
    # ======================================================
    # 7. Return
    # ======================================================
    return {
        "x_name": x_name,
        "y_name": y_name,
        "N": len(x),
        "X": x,
        "Y": y,
        "Y_fit": y_fit,
        # ==================================================
        # Model
        # ==================================================
        "FitFunc": linearModel,
        # Backward compatibility
        "FitFunction": linearModel,
        # ==================================================
        # Parameters
        # ==================================================
        "ParameterNames": [ "slope",
            "intercept" ],
        "Parameters": parameters,
        "ParameterStdErr": parameter_stderr,
        "ParameterCovariance": None,
        # ==================================================
        # Fit metrics
        # ==================================================
        **fit_metrics,
    }
def fitNonlinear( x, y, func, p0=None, bounds=(-np.inf, np.inf), param_names=None, x_name="x", 
                 y_name="y", dropna=True, maxfev=10000, weights=None):
    """
    Perform nonlinear curve fitting, optionally using weighted least squares.
    Parameters
    ----------
    x, y : array-like
        Input data.
    func : callable
        Nonlinear fitting function.
    p0 : array-like or None
        Initial parameter estimates.
    bounds : 2-tuple
        Lower and upper bounds for parameters.
    param_names : list or None
        Names of fitted parameters.
    x_name, y_name : str
        Variable names.
    dropna : bool
        Remove NaN and Inf values.
    maxfev : int
        Maximum number of function evaluations.
    weights : array-like or None
        Optional positive weights for weighted least squares.
        The objective function is sum(weights * residual**2).
        If None, ordinary nonlinear least squares is performed.
    """
    # ======================================================
    # 1. Convert to numpy arrays
    # ======================================================
    x = np.asarray(x, dtype=float).ravel()
    y = np.asarray(y, dtype=float).ravel()
    if len(x) != len(y):
        raise ValueError("x and y must have the same length.")
    # ======================================================
    # 2. Process weights
    # ======================================================
    if weights is not None:
        weights = np.asarray(weights, dtype=float).ravel()
        if len(weights) != len(x):
            raise ValueError("weights must have the same length as x and y.")
    # ======================================================
    # 3. Remove invalid values
    # ======================================================
    if dropna:
        mask = np.isfinite(x) & np.isfinite(y)
        if weights is not None:
            mask &= np.isfinite(weights) & (weights > 0)
        x = x[mask]
        y = y[mask]
        if weights is not None:
            weights = weights[mask]
    # ======================================================
    # 4. Validate data
    # ======================================================
    if len(x) < 2:
        raise ValueError("Not enough valid data.")
    if weights is not None:
        if not np.all(np.isfinite(weights) & (weights > 0)):
            raise ValueError("All weights must be finite and positive.")
    # ======================================================
    # 5. Nonlinear fitting
    # ======================================================
    if weights is not None:
        sigma = 1.0 / np.sqrt(weights)
    else:
        sigma = None
    popt, pcov = curve_fit( func, x, y, p0=p0, bounds=bounds, sigma=sigma, absolute_sigma=False, maxfev=maxfev )
    # ======================================================
    # 6. Parameter names
    # ======================================================
    n_parameters = len(popt)
    if param_names is None:
        param_names = [ f"param_{i + 1}" for i in range(n_parameters) ]
    if len(param_names) != n_parameters:
        raise ValueError( "Length of param_names must match the number of fitted parameters." )
    # ======================================================
    # 7. Parameters
    # ======================================================
    parameters = dict(zip(param_names, popt))
    # ======================================================
    # 8. Parameter uncertainty
    # ======================================================
    if pcov is not None:
        parameter_stderr = np.sqrt(np.diag(pcov))
    else:
        parameter_stderr = np.full(n_parameters, np.nan)
    parameter_stderr_dict = dict( zip(param_names, parameter_stderr) )
    # ======================================================
    # 9. Fitted values
    # ======================================================
    y_fit = func(x, *popt)
    residual = y - y_fit
    # ======================================================
    # 10. Common fit metrics (unweighted)
    # ======================================================
    fit_metrics = calculateFitMetrics( y_true=y, y_pred=y_fit )
    # ======================================================
    # 11. Weighted SSE
    # ======================================================
    if weights is not None:
        weighted_sse = np.sum(weights * residual**2)
    else:
        weighted_sse = None
    # ======================================================
    # 12. Return
    # ======================================================
    return {
        "x_name": x_name,
        "y_name": y_name,
        "N": len(x),
        "X": x,
        "Y": y,
        "Y_fit": y_fit,
        # Model
        "FitFunc": func,
        "FitFunction": func,
        # Parameters
        "ParameterNames": param_names,
        "Parameters": parameters,
        "ParameterStdErr": parameter_stderr_dict,
        "ParameterCovariance": pcov,
        # Weighting
        "FitWeights": weights,
        "WeightedSSE": weighted_sse,
        # Fit metrics (unweighted)
        **fit_metrics,
    }
def fittingResultToRecord00( result, parameter_name):
    """
    Convert a fitting result dictionary
    into one flat record.
    """
    record = {
        "Parameter": parameter_name,
        "N": result["N"],
        # ==================================================
        # Model
        # ==================================================
        "Model": getattr(
            result["FitFunc"],
            "model_name",
            result["FitFunc"].__name__
        ),
        "Model_Equation": getattr(
            result["FitFunc"],
            "equation",
            ""
        ),
        # ==================================================
        # Correlation
        # ==================================================
        "Pearson_r": result.get( "Pearson_r", np.nan ),
        "Pearson_p": result.get( "Pearson_p", np.nan ),
        "Spearman_r": result.get( "Spearman_r", np.nan ),
        "Spearman_p": result.get( "Spearman_p", np.nan ),
        # ==================================================
        # Goodness of fit
        # ==================================================
        "R2": result.get( "R2", np.nan ),
        "RMSE": result.get( "RMSE", np.nan ),
        "RMSE_rel": result.get( "RMSE_rel", np.nan ),
        "RMSE_nrm": result.get( "RMSE_nrm", np.nan ),
        "MAE": result.get( "MAE", np.nan ),
        "MAPE": result.get( "MAPE", np.nan ),
    }
    # ======================================================
    # Parameters
    # ======================================================
    for name, value in result.get( "Parameters", {} ).items():
        record[f"Fit_{name}"] = value
    # ======================================================
    # Parameter standard errors
    # ======================================================
    for name, value in result.get( "ParameterStdErr", {} ).items():
        record[ f"Fit_{name}_StdErr" ] = value
    return record
def fittingResultToRecord( result, parameter_name=None, extra=None, n_name="N"):
    """
    Convert an analysis/fitting result dictionary
    into one flat record.
    Compatible with:
        - correlationAnalysis()
        - fitLinear()
        - fitNonlinear()
    Parameters
    ----------
    result : dict
        Result dictionary.
    parameter_name : str, optional
        Optional parameter/analysis label.
    extra : dict, optional
        Additional fields to add to the record,
        e.g. pressure.
    n_name : str
        Name used for the sample-size field.
        Default: "N".
        Can be "N_pairs" for differential analysis.
    Returns
    -------
    dict
        Flat record suitable for DataFrame construction.
    """
    record = {}
    # ======================================================
    # Extra information
    # ======================================================
    if extra is not None:
        record.update(extra)
    # ======================================================
    # Parameter / analysis name
    # ======================================================
    if parameter_name is not None:
        record["Parameter"] = parameter_name
    # ======================================================
    # Sample size
    # ======================================================
    if "N" in result:
        record[n_name] = result["N"]
    # ======================================================
    # Correlation
    # ======================================================
    for name in [
        "Pearson_r",
        "Pearson_p",
        "Spearman_r",
        "Spearman_p",
    ]:
        if name in result:
            record[name] = result[name]
    # ======================================================
    # Goodness of fit
    # ======================================================
    for name in [
        "SSE",
        "R2",
        "RMSE",
        "RMSE_rel",
        "RMSE_nrm",
        "MAE",
        "MAPE",
    ]:
        if name in result:
            record[name] = result[name]
    # ======================================================
    # Model information
    # ======================================================
    fit_func = result.get( "FitFunc", result.get("FitFunction", None) )
    if fit_func is not None:
        record["Model"] = getattr(
            fit_func,
            "model_name",
            fit_func.__name__
        )
        record["Model_Equation"] = getattr(
            fit_func,
            "equation",
            ""
        )
    # ======================================================
    # Fitted parameters
    # ======================================================
    parameters = result.get( "Parameters", {} )
    for name, value in parameters.items():
        record[ f"Fit_{name}" ] = value
    # ======================================================
    # Parameter uncertainty
    # ======================================================
    parameter_stderr = result.get( "ParameterStdErr", {} )
    for name, value in parameter_stderr.items():
        record[ f"Fit_{name}_StdErr" ] = value
    return record
def calculatePartialCorrelation(
    x,
    y,
    controls,
    x_name="x",
    y_name="y",
    control_names=None,
    dropna=True,
):
    """
    Calculate the partial Pearson correlation between x and y,
    controlling for one or more variables.
    Parameters
    ----------
    x, y : array-like
        Variables to correlate.
    controls : array-like, shape (n_samples, n_controls)
        Control variables.
    x_name, y_name : str
        Names of x and y.
    control_names : sequence of str, optional
        Names of control variables.
    dropna : bool
        Remove rows containing NaN or infinite values.
    Returns
    -------
    dict
        Partial correlation results.
    """
    import numpy as np
    from scipy.stats import t as student_t
    x = np.asarray(x, dtype=float).reshape(-1)
    y = np.asarray(y, dtype=float).reshape(-1)
    controls = np.asarray(controls, dtype=float)
    if controls.ndim == 1:
        controls = controls.reshape(-1, 1)
    if controls.ndim != 2:
        raise ValueError("controls must be a 1D or 2D array.")
    if not (len(x) == len(y) == controls.shape[0]):
        raise ValueError(
            "x, y, and controls must have the same number of samples."
        )
    n_original = len(x)
    if control_names is None:
        control_names = [
            f"control_{i + 1}"
            for i in range(controls.shape[1])
        ]
    else:
        control_names = list(control_names)
    if len(control_names) != controls.shape[1]:
        raise ValueError(
            "The number of control_names must match "
            "the number of control variables."
        )
    # ------------------------------------------------------
    # Remove invalid rows consistently across all variables
    # ------------------------------------------------------
    valid = (
        np.isfinite(x)
        & np.isfinite(y)
        & np.all(np.isfinite(controls), axis=1)
    )
    if dropna:
        x = x[valid]
        y = y[valid]
        controls = controls[valid]
    elif not np.all(valid):
        raise ValueError(
            "Input contains NaN or infinite values while dropna=False."
        )
    n = len(x)
    if n < 3:
        raise ValueError(
            "Not enough valid samples for partial correlation."
        )
    # ------------------------------------------------------
    # Construct the regression design matrix
    # ------------------------------------------------------
    design = np.column_stack([
        np.ones(n),
        controls,
    ])
    rank = np.linalg.matrix_rank(design)
    df = n - rank - 1
    if df <= 0:
        raise ValueError(
            "Insufficient degrees of freedom for partial correlation."
        )
    # ------------------------------------------------------
    # Residualize x and y against the control variables
    # ------------------------------------------------------
    beta_x = np.linalg.lstsq(design, x, rcond=None)[0]
    beta_y = np.linalg.lstsq(design, y, rcond=None)[0]
    residual_x = x - design @ beta_x
    residual_y = y - design @ beta_y
    if (
        np.std(residual_x) == 0
        or np.std(residual_y) == 0
    ):
        raise ValueError(
            "Partial correlation is undefined because "
            "one residual has zero variance."
        )
    partial_r = np.corrcoef(residual_x, residual_y)[0, 1]
    # ------------------------------------------------------
    # Two-sided significance test
    # ------------------------------------------------------
    if np.isclose(abs(partial_r), 1.0):
        partial_p = 0.0
    else:
        t_stat = partial_r * np.sqrt(
            df / (1.0 - partial_r ** 2)
        )
        partial_p = 2.0 * student_t.sf(
            abs(t_stat), df
        )
    return {
        "x_name": x_name,
        "y_name": y_name,
        "control_names": control_names,
        "N": n,
        "N_original": n_original,
        "DF": df,
        "Partial_r": partial_r,
        "Partial_p": partial_p,
        "X": x,
        "Y": y,
        "Controls": controls,
    }
def calculateCorrelation( x, y, x_name="x", y_name="y", dropna=True):
    """
    Calculate Pearson and Spearman correlations.
    Parameters
    ----------
    x : array-like
        First variable.
    y : array-like
        Second variable.
    x_name : str
        Name of x.
    y_name : str
        Name of y.
    dropna : bool
        Remove NaN and infinite pairs.
    Returns
    -------
    dict
        Correlation results.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    # ======================================================
    # Remove invalid values
    # ======================================================
    if dropna:
        mask = np.isfinite(x) & np.isfinite(y)
        x = x[mask]
        y = y[mask]
    if len(x) < 2:
        raise ValueError("Not enough valid data.")
    # ======================================================
    # Pearson correlation
    # ======================================================
    pearson_r, pearson_p = pearsonr(x, y)
    # ======================================================
    # Spearman correlation
    # ======================================================
    spearman_r, spearman_p = spearmanr(x, y)
    return {
        "x_name": x_name,
        "y_name": y_name,
        "N": len(x),
        "X": x,
        "Y": y,
        "Pearson_r": pearson_r,
        "Pearson_p": pearson_p,
        "Spearman_r": spearman_r,
        "Spearman_p": spearman_p,
    }
def linearModel(x, slope, intercept):
    """
    Linear model.
    Mathematical form
    ------------------
    y = slope * x + intercept
    Parameters
    ----------
    x : array-like
        Independent variable.
    slope : float
        Slope of the linear relationship.
    intercept : float
        Intercept of the linear relationship.
    Returns
    -------
    y : float or np.ndarray
        Predicted value.
    """
    return slope * x + intercept
linearModel.model_name = "Linear"
linearModel.equation = ( "y = slope * x + intercept" )
def exponentialSaturation(x, a_inf, A, k):
    """
    Exponential saturation model.
    Mathematical form
    ------------------
    y = a_inf - A * exp(-k * x)
    Parameters
    ----------
    x : array-like
        Independent variable.
    a_inf : float
        Asymptotic value as x approaches infinity.
    A : float
        Initial deviation from the asymptotic value.
    k : float
        Saturation rate constant.
    Returns
    -------
    y : float or np.ndarray
        Predicted value.
    """
    return a_inf - A * np.exp(-k * x)
exponentialSaturation.model_name = "Exponential Saturation"
exponentialSaturation.equation = ( "y = a_inf - A * exp(-k * x)" )
def stretchedExponential(x, a_inf, A, k, beta):
    """
    Stretched exponential model.
    Mathematical form
    ------------------
    y = a_inf - A * exp(-(k * x)**beta)
    Parameters
    ----------
    x : array-like
        Independent variable.
    a_inf : float
        Asymptotic value as x approaches infinity.
    A : float
        Initial deviation from the asymptotic value.
    k : float
        Characteristic rate constant.
    beta : float
        Stretching exponent controlling the curvature of the
        exponential decay.
    Returns
    -------
    y : float or np.ndarray
        Predicted value.
    """
    return a_inf - A * np.exp(-np.power(k * np.asarray(x), beta))
stretchedExponential.model_name = "Stretched Exponential"
stretchedExponential.equation = ( "y = a_inf - A * exp(-(k * x)**beta)" )
def quadratic(x, a, b, c):
    """
    Quadratic model.
    Mathematical form
    ------------------
    y = a * x**2 + b * x + c
    Parameters
    ----------
    x : array-like
        Independent variable.
    a : float
        Quadratic coefficient.
    b : float
        Linear coefficient.
    c : float
        Intercept.
    Returns
    -------
    y : float or np.ndarray
        Predicted value.
    """
    return a * x**2 + b * x + c
quadratic.model_name = "Quadratic"
quadratic.equation = ( "y = a * x^2 + b * x + c" )
# ==========================================================
# 1. Model library
# ==========================================================
model_library = {
    "Linear": {
        "fit_method": "linear",
        "model": None,
        "p0": None,
        "bounds": (-np.inf, np.inf),
        "param_names": None
    },
    "Quadratic": {
        "fit_method": "nonlinear",
        "model": quadratic,
        "p0": [0.0, 0.0, 0.0],
        "bounds": (-np.inf, np.inf),
        "param_names": [
            "a",
            "b",
            "c"
        ]
    },
    "Exponential Saturation": {
        "fit_method": "nonlinear",
        "model": exponentialSaturation,
        "p0": [0.1, 0.1, 0.01],
        "bounds": (
            [-np.inf, -np.inf, 0.0],
            [np.inf, np.inf, np.inf]
        ),
        "param_names": [
            "a_inf",
            "A",
            "k"
        ]
    },
    "Stretched Exponential": {
    "fit_method": "nonlinear",
    "model": stretchedExponential,
    "p0": [0.1, 0.1, 0.01, 1.0],
    "bounds": (
        [-np.inf, -np.inf, 1e-10, 0.05],
        [np.inf, np.inf, np.inf, 5.0]
    ),
    "param_names": [
        "a_inf",
        "A",
        "k",
        "beta"
        ]
    }
}


##########线性拟合部分##############


def _fitXYModel(x, y, degree=1):

    if not isinstance(degree, (int, np.integer)) or degree < 1:
        raise ValueError("degree must be a positive integer.")

    n = len(x)
    p = degree + 1
    df = n - p

    if df <= 0:
        raise ValueError("Insufficient samples for the selected degree.")

    x_center = np.mean(x)
    x_scale = np.std(x)

    if x_scale <= 0:
        raise ValueError("X has no variation.")

    z = (x - x_center) / x_scale
    X = np.vander(z, N=p, increasing=True)

    if np.linalg.matrix_rank(X) < p:
        raise ValueError("Design matrix is rank deficient.")

    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    y_fit = X @ beta
    residual = y - y_fit

    SSE = np.sum(residual**2)
    SST = np.sum((y - np.mean(y))**2)
    residual_se = np.sqrt(SSE / df)
    R2 = 1 - SSE / SST if SST > 0 else np.nan

    XtX_inv = np.linalg.pinv(X.T @ X)

    raw_beta = np.zeros(p)
    for k, b in enumerate(beta):
        for j in range(k + 1):
            raw_beta[j] += (
                b * math.comb(k, j) *
                (-x_center)**(k-j) / x_scale**k
            )

    model = {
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

def predictXYPI(model, x, sample_names=None, alpha=None):

    if alpha is None:
        alpha = model.get("alpha", 0.05)

    if isinstance(x, pd.Series):
        x_new = pd.to_numeric(x, errors="coerce").to_numpy(dtype=float)
        if sample_names is None:
            sample_names = x.index
    else:
        x_new = np.asarray(x, dtype=float).reshape(-1)

    if not np.all(np.isfinite(x_new)):
        raise ValueError("X contains invalid values.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")

    if sample_names is None:
        sample_names = [f"Scenario_{i+1}" for i in range(len(x_new))]
    if isinstance(sample_names, str):
        sample_names = [sample_names]
    if len(sample_names) != len(x_new):
        raise ValueError("sample_names and X must have the same length.")

    z = (x_new - model["x_center"]) / model["x_scale"]
    X_new = np.vander(z, N=model["p"], increasing=True)
    y_pred = X_new @ model["beta"]

    leverage = np.einsum(
        "ij,jk,ik->i", X_new, model["xtx_inv"], X_new
    )
    leverage = np.maximum(leverage, 0)

    t_critical = stats.t.ppf(1 - alpha / 2, model["df"])

    se_mean = model["residual_se"] * np.sqrt(leverage)
    se_prediction = model["residual_se"] * np.sqrt(1 + leverage)

    margin_ci = t_critical * se_mean
    margin_pi = t_critical * se_prediction

    result = pd.DataFrame({
        "X": x_new,
        "Y_estimate": y_pred,
        "CI_lower": y_pred - margin_ci,
        "CI_upper": y_pred + margin_ci,
        "CI_half_width": margin_ci,
        "CI_width": 2 * margin_ci,
        "PI_lower": y_pred - margin_pi,
        "PI_upper": y_pred + margin_pi,
        "PI_half_width": margin_pi,
        "PI_width": 2 * margin_pi,
        "Extrapolation": (
            (x_new < model["x_min"]) |
            (x_new > model["x_max"])
        )
    }, index=pd.Index(sample_names, name="sample"))

    return result

def fitXYOLS(x, y, x_name="X", y_name="Y",
             degree=1, alpha=0.05, print_flag=True):

    if isinstance(x, pd.Series):
        x_data = x.copy()
    else:
        x_data = pd.Series(np.asarray(x).reshape(-1), name=x_name)

    if isinstance(y, pd.Series):
        y_data = y.copy()
    else:
        y_data = pd.Series(np.asarray(y).reshape(-1), name=y_name)

    if len(x_data) != len(y_data):
        raise ValueError("X and Y must have the same length.")
    if isinstance(x, pd.Series) and isinstance(y, pd.Series):
        if not x.index.equals(y.index):
            raise ValueError("X and Y indices must match.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must be between 0 and 1.")

    data = pd.DataFrame({
        "X": pd.to_numeric(x_data, errors="coerce").to_numpy(),
        "Y": pd.to_numeric(y_data, errors="coerce").to_numpy()
    }, index=x_data.index)

    data = data.replace([np.inf, -np.inf], np.nan).dropna()

    x_values = data["X"].to_numpy(dtype=float)
    y_values = data["Y"].to_numpy(dtype=float)

    model, y_fit, residual = _fitXYModel(
        x_values, y_values, degree=degree
    )

    model["alpha"] = alpha
    model["x_name"] = x_name
    model["y_name"] = y_name
    model["samples"] = tuple(data.index)

    prediction = predictXYPI(model, data["X"], alpha=alpha)
    prediction.insert(1, "Y_observed", y_values)
    prediction["Residual"] = residual

    raw_beta = model["coefficients_raw"]

    summary_values = {
        "Degree": degree,
        "N": model["n"]
    }

    for i, beta_i in enumerate(raw_beta):
        summary_values[f"Beta_{i}"] = beta_i

    summary_values.update({
        "SSE": model["SSE"],
        "R2": model["R2"],
        "Residual_SE": model["residual_se"],
        "Degrees_of_freedom": model["df"],
        "Confidence_level": 1 - alpha,
        "X_min": model["x_min"],
        "X_max": model["x_max"]
    })

    summary = pd.DataFrame({"Value": summary_values})
    summary.index.name = "Parameter"

    if print_flag:
        print(f"\nPolynomial degree: {degree}")
        print(f"X: {x_name}, Y: {y_name}")
        print(prediction)
        print(summary)

    return model, prediction, summary

def testXYResiduals(residual, x, model):

    residual = np.asarray(residual, dtype=float).reshape(-1)
    x = np.asarray(x, dtype=float).reshape(-1)

    if len(residual) != len(x):
        raise ValueError("Residual and X must have the same length.")
    if not np.all(np.isfinite(residual)) or not np.all(np.isfinite(x)):
        raise ValueError("Residual and X must contain only finite values.")

    n = len(residual)
    k = model["p"] - 1
    df_resid = n - k - 1

    if n <= model["p"]:
        raise ValueError("Insufficient samples for residual diagnostics.")

    shapiro = stats.shapiro(residual)

    z = (x - model["x_center"]) / model["x_scale"]
    terms = np.column_stack([z**i for i in range(1, model["p"])])
    X = np.column_stack([np.ones(n), terms])
    y_aux = residual**2

    beta, *_ = np.linalg.lstsq(X, y_aux, rcond=None)
    fitted_aux = X @ beta

    SST = np.sum((y_aux - np.mean(y_aux))**2)
    SSE = np.sum((y_aux - fitted_aux)**2)
    R2_aux = max(0, 1 - SSE / SST) if SST > 0 else np.nan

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
def compareXYOLSModels(model_reduced, model_full):
    if model_reduced["n"] != model_full["n"]:
        raise ValueError("Models must use the same number of samples.")
    if model_reduced["p"] >= model_full["p"]:
        raise ValueError("Full model must have a higher degree than reduced model.")
    df_num = model_full["p"] - model_reduced["p"]
    df_den = model_full["df"]
    delta_SSE = model_reduced["SSE"] - model_full["SSE"]
    if delta_SSE < -1e-10:
        raise ValueError("Full model SSE cannot exceed reduced model SSE.")
    F = ( (max(delta_SSE, 0) / df_num) / (model_full["SSE"] / df_den) )
    p_value = stats.f.sf(F, df_num, df_den)
    result = pd.DataFrame({
        "Value": {
            "Reduced_R2": model_reduced["R2"],
            "Full_R2": model_full["R2"],
            "Reduced_SSE": model_reduced["SSE"],
            "Full_SSE": model_full["SSE"],
            "Delta_SSE": delta_SSE,
            "F_statistic": F,
            "F_p_value": p_value,
            "DF_numerator": df_num,
            "DF_denominator": df_den
        }
    })
    return result
def crossValidateXYOLS(x, y, degree=1):
    if isinstance(x, pd.Series) and isinstance(y, pd.Series):
        if not x.index.equals(y.index):
            raise ValueError("X and Y indices must match.")
        data = pd.DataFrame({"X": x, "Y": y})
    else:
        x = np.asarray(x, dtype=float).reshape(-1)
        y = np.asarray(y, dtype=float).reshape(-1)
        if len(x) != len(y):
            raise ValueError("X and Y must have the same length.")
        data = pd.DataFrame({"X": x, "Y": y})
    data = data.apply(pd.to_numeric, errors="coerce")
    data = data.replace([np.inf, -np.inf], np.nan).dropna()
    if not data.index.is_unique:
        raise ValueError("Sample index must be unique.")
    if len(data) <= degree + 1:
        raise ValueError("Insufficient samples for LOOCV.")
    rows = []
    for sample in data.index:
        train = data.drop(index=sample)
        test = data.loc[sample]
        model, _, _ = _fitXYModel( train["X"].to_numpy(dtype=float), train["Y"].to_numpy(dtype=float), degree=degree )

        prediction = predictXYPI( model, [test["X"]], sample_names=[sample] )
        y_pred = prediction["Y_estimate"].iloc[0]
        rows.append({
            "sample": sample,
            "Y_observed": test["Y"],
            "Y_predicted_LOO": y_pred,
            "Residual_LOO": test["Y"] - y_pred
        })
    result = pd.DataFrame(rows).set_index("sample")
    error = result["Residual_LOO"].to_numpy(dtype=float)
    summary = pd.DataFrame({
        "Value": {
            "LOOCV_RMSE": np.sqrt(np.mean(error**2)),
            "LOOCV_MAE": np.mean(np.abs(error)),
            "LOOCV_Bias": np.mean(error)
        }
    })
    return result, summary
def diagnoseXYInfluence(prediction, model):
    residual = prediction["Residual"].to_numpy(dtype=float)
    x = prediction["X"].to_numpy(dtype=float)
    n = len(residual)
    p = model["p"]
    df = n - p
    if n != model["n"]:
        raise ValueError("Prediction data and model sample size do not match.")
    if len(x) != n:
        raise ValueError("X and residual must have the same length.")
    if df <= 1:
        raise ValueError("Insufficient residual degrees of freedom.")
    z = (x - model["x_center"]) / model["x_scale"]
    X = np.vander(z, N=p, increasing=True)
    leverage = np.einsum( "ij,jk,ik->i", X, model["xtx_inv"], X )
    leverage = np.clip(leverage, 0, 1 - 1e-12)
    SSE = np.sum(residual**2)
    MSE = SSE / df
    residual_se = np.sqrt(MSE)
    studentized = residual / ( residual_se * np.sqrt(1 - leverage) )
    deleted_SSE = SSE - residual**2 / (1 - leverage)
    deleted_MSE = np.maximum(deleted_SSE, 0) / (df - 1)
    deleted_se = np.sqrt(deleted_MSE)
    studentized_external = np.divide( residual, deleted_se * np.sqrt(1 - leverage), out=np.full(n, np.nan), where=deleted_se > 0 )
    cooks_distance = ( residual**2 / (p * MSE) * leverage / (1 - leverage)**2 )
    dffits = studentized_external * np.sqrt( leverage / (1 - leverage) )
    leverage_threshold = 2 * p / n
    cooks_threshold = 4 / n
    dffits_threshold = 2 * np.sqrt(p / n)
    result = pd.DataFrame({
        "X": x,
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