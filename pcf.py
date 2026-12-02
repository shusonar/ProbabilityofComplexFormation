import warnings
import pandas as pd
from sklearn.ensemble import RandomForestRegressor as rfr
from sklearn.inspection import permutation_importance 
from collections import Counter
import numpy as np
import os
import sys
from math import prod
import math
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from itertools import product

def comb_frac(n: float, k: float) -> float:
    """
    Generalized binomial coefficient C(n, k) that supports fractional n
    and very large n safely using log-gamma.
    """
    if k < 0:
        return 0.0
    if n - k + 1 <= 0 and float(n - k + 1).is_integer():
        return 0.0
    # compute in log-space to prevent overflow
    log_val = math.lgamma(n + 1) - (math.lgamma(k + 1) + math.lgamma(n - k + 1))
    return math.exp(log_val)

def pcf(df: pd.DataFrame, gene_input: str) -> pd.Series:
    """
    Computes a gene-based protein or complex abundance value or Probability of Complex Formation (PCF) per sample from the input gene identifiers 
    Parameters:
    - df: pd.DataFrame: DataFrame with Gene Name/Symbol/Ensembl_ID/Other Identifiers as Columns, sample names as Rows
    - gene_input: Comma-separated string of gene symbols, same as provided in input dataframe 

    Returns:
    - results: Pandas DataFrame with sample names and Occurrence values.
    """
    results = pd.DataFrame(index=df.index)
    draw_counts = Counter(gene_input.split(","))
    col_name = "_".join(gene_input.split(","))

    values = []
    for _, row in df.iterrows():
        num = 1.0
        for color, k in draw_counts.items():
            if color not in row.index:
                num = 0.0
                break
            num *= comb_frac(row[color], k)
        values.append(num)

    results[col_name] = values

    return results

def pcf_list(df: pd.DataFrame, gene_file: str) -> pd.DataFrame:
    """
    Computes a gene-based protein or complex occurrence value or Probability of Complex Formation (PCF) per sample from the input gene identifiers 
    Parameters:
    - df: pd.DataFrame: DataFrame with Gene Name/Symbol/Ensembl_ID/Other Identifiers as Columns, sample names as Rows
    - gene_file: text file with a Comma-separated string of gene symbols per line to calculate multiple complexes at a time.

    Returns:
    - result: Pandas DataFrame with sample names and Occurrence values per complex.
    """
    # Read draw list from file
    with open(gene_file, "r") as f:
        draw_list = [line.strip() for line in f if line.strip()]

    results = pd.DataFrame(index=df.index)

    for draw in draw_list:
        draw_counts = Counter(draw.split(","))
        col_name = "_".join(draw.split(","))

        values = []
        for _, row in df.iterrows():
            num = 1.0
            for color, k in draw_counts.items():
                if color not in row.index:
                    num = 0.0
                    break
                num *= comb_frac(row[color], k)
            values.append(num)

        results[col_name] = values

    return results

def proteome2pcf(df: pd.DataFrame, gene_file: str) -> pd.DataFrame:
    feature_groups=pd.read_csv(
        gene_file,
        header=None
    )

    output=pd.DataFrame(index=df.index)
    missing_features={}

    for i,row in feature_groups.iterrows():
        features=[
            str(x).strip()
            for x in row.dropna()
            if str(x).strip()
        ]

        if not features:
            continue

        feature_name="_".join(features)

        missing=[
            feature
            for feature in features
            if feature not in df.columns
        ]

        if missing:
            missing_features[feature_name]=missing
            output[feature_name]=pd.NA
        else:
            output[feature_name]=df[features].sum(axis=1,min_count=len(features))

    if missing_features:
        message=["The following features were not found in df:"]
        for group,features in missing_features.items():
            message.append(
                f"{group}: {', '.join(features)}"
            )
        warnings.warn("\n".join(message))

    return output

def pcf_rfr(exper, gene_input, n_estimators=1000, max_features='sqrt', n_jobs=-1):
    """
    Computes a gene importance corresponding to any particular protein complex using Random Forest Regression analysis 
    Parameters:
    - exper: DataFrame with Gene Name/Symbol/Ensembl_ID/Other Identifiers as Columns, sample names as Rows
    - gene_input: Comma-separated string of gene symbols, same as provided in input dataframe 

    Returns:
    - feature_importance: Pandas DataFrame with Gene_ID/Identiders and importance values.
    """
    exper.columns = exper.columns.astype(str)
    occurrence = pcf(exper,gene_input)
    genes=gene_input.split(",")
    exper = exper.drop(columns=[col for col in genes if col in exper.columns])
    exper = np.log2(exper + 1 / (exper.mean() + 1))
    occurrence = np.log2(occurrence + 1 / (occurrence.mean() + 1))
    X = exper
    y = occurrence.loc[X.index]

    forest = rfr(
        n_estimators=1000,
        random_state=42,
        max_features='sqrt',
        n_jobs=-1
    )
    forest.fit(X, y)

    importances = [e.tree_.compute_feature_importances(normalize=False) 
                   for e in forest.estimators_]
    importances = np.array(importances)
    importances = importances.sum(axis=0) / len(forest.estimators_)
    # --- Step 5: Feature importance ---
    feature_importance = pd.DataFrame({
        "Gene Name": X.columns,
        "Importance": importances
    })
    feature_importance.sort_values("Importance", ascending=False, inplace=True)
    feature_importance.reset_index(drop=True, inplace=True)
    return feature_importance


def genie3(exper, input_file="input.txt", cutoff=0.0, n_estimators=1000, max_features='sqrt', n_jobs=-1):
    """
    Combine results from multiple runs of pcf_rfr() based on strings in input.txt.
    
    Parameters:
        exper : object
            Experimental data or model input required by pcf_rfr()
        input_file : str
            Path to input text file containing one string per line
        cutoff : float
            Minimum value threshold for filtering results
        n_estimators : int
            Number of estimators for the model
        max_features : str or int
            Feature selection parameter for the model
        n_jobs : int
            Number of parallel jobs for computation
    
    Returns:
        pd.DataFrame
            Filtered combined DataFrame
    """
    all_results = []

    with open(input_file, "r") as f:
        for line in f:
            gene_input = line.strip()
            if not gene_input:
                continue

            print(f"Processing: {gene_input}")

            # Call your model or analysis function
            df = pcf_rfr(exper, gene_input, n_estimators=n_estimators, max_features=max_features, n_jobs=n_jobs)

            gene_col = df.columns[0]
            sample_col = df.columns[1]
            df = df.rename(columns={gene_col: "Source", sample_col: "Sample_Value"})
            sample_name = "_".join(gene_input.split(","))
            df["Target"] = sample_name
            df["Value"] = df["Sample_Value"]

            # Keep only needed columns
            df = df[["Source", "Target", "Value"]]

            # Apply cutoff filter
            df = df[df["Value"] >= cutoff]

            all_results.append(df)

    # Combine all results into one long DataFrame
    final_df = pd.concat(all_results, ignore_index=True)

    # Ensure column order (adjust if your pcf_rfr uses different names)
    final_df = final_df[["Source", "Target", "Value"]]

    # Apply cutoff
    filtered_df = final_df[final_df["Value"] >= cutoff]

    return filtered_df

def correlation_pipeline(df1,df2,method="pearson",n_boot=1000,subset_size=None,ci=95,random_state=None):
    """
    Compute full cross-correlation between df1 and df2.
    Returns ALL pairs with:
    - correlation
    - raw p-value
    - FDR-adjusted p-value
    - Bootstrap/subsampling confidence interval test for correlations.

    Parameters
    ----------
    df1, df2 : DataFrame (same index)

    method : "pearson" or "spearman"

    random_state : int or None

    n_boot : int
        Number of bootstrap/subsampling iterations.

    subset_size : int or None
        Number of samples per iteration.
        If None, uses 80% of samples.

    ci : int
        Confidence interval percentage.

    Returns
    -------
    results_df : long-format DataFrame
    corr_matrix : correlation matrix
    """

    if random_state is not None:
        np.random.seed(random_state)

    df1,df2=df1.align(df2,join="inner",axis=0)

    n=len(df1)

    if method=="spearman":
        df1=df1.rank()
        df2=df2.rank()

    df1=df1.loc[:,df1.std(ddof=0)>0]
    df2=df2.loc[:,df2.std(ddof=0)>0]

    X=(df1-df1.mean())/df1.std(ddof=0)
    Y=(df2-df2.mean())/df2.std(ddof=0)

    corr=(X.T@Y)/n

    corr=pd.DataFrame(
        corr,
        index=df1.columns,
        columns=df2.columns
    )

    r=corr.values

    t_stat=r*np.sqrt((n-2)/(1-r**2+1e-12))

    p_raw=2*(1-t.cdf(np.abs(t_stat),df=n-2))

    p_raw_df=pd.DataFrame(
        p_raw,
        index=corr.index,
        columns=corr.columns
    )

    # FDR correction only on valid p-values
    p_fdr=np.full(p_raw.shape,np.nan)

    valid=np.isfinite(p_raw)

    if np.any(valid):
        _,p_fdr_valid,_,_=multipletests(
            p_raw[valid],
            method="fdr_bh"
        )

        p_fdr[valid]=p_fdr_valid

    p_fdr_df=pd.DataFrame(
        p_fdr,
        index=corr.index,
        columns=corr.columns
    )

    if subset_size is None:
        subset_size=int(n*0.8)

    alpha=(100-ci)/2

    corrs=np.memmap(
        "corrs.dat",
        mode="w+",
        shape=(n_boot,X.shape[1],Y.shape[1]),
        dtype=np.float32
    )

    min_size=int(n*0.5)
    max_size=n

    X_np=X.to_numpy(dtype=np.float32)
    Y_np=Y.to_numpy(dtype=np.float32)

    for i in range(n_boot):

        current_size=np.random.randint(
            min_size,
            max_size+1
        )

        # Random samples
        idx=np.random.choice(
            np.arange(n),
            size=current_size,
            replace=False
        )

        X_sub=X_np[idx]
        Y_sub=Y_np[idx]

        Xs_std=X_sub.std(axis=0,ddof=1)
        Ys_std=Y_sub.std(axis=0,ddof=1)

        Xs=np.divide(
            X_sub-X_sub.mean(axis=0),
            Xs_std,
            out=np.full_like(X_sub,np.nan),
            where=Xs_std!=0
        )

        Ys=np.divide(
            Y_sub-Y_sub.mean(axis=0),
            Ys_std,
            out=np.full_like(Y_sub,np.nan),
            where=Ys_std!=0
        )

        boot_corr=(Xs.T@Ys)/(current_size-1)

        # Replace invalid bootstrap correlations with NaN
        boot_corr[~np.isfinite(boot_corr)]=np.nan

        corrs[i]=boot_corr.astype(np.float32)

    corrs.flush()

    lower_ci=np.nanpercentile(
        corrs,
        alpha,
        axis=0
    )

    upper_ci=np.nanpercentile(
        corrs,
        100-alpha,
        axis=0
    )

    significant=((lower_ci>0)|(upper_ci<0))

    # Invalid CI values cannot be classified as significant
    significant[~np.isfinite(lower_ci)|~np.isfinite(upper_ci)]=False

    results=pd.DataFrame({

        "df1_col":np.repeat(
            corr.index.values,
            len(corr.columns)
        ),

        "df2_col":np.tile(
            corr.columns.values,
            len(corr.index)
        ),

        "correlation":r.flatten(),

        "p_val":p_raw.flatten(),

        "p_adj":p_fdr.flatten(),

        "ci_lower":lower_ci.flatten(),

        "ci_upper":upper_ci.flatten(),

        "significant":significant.flatten()

    })

    return results,corr