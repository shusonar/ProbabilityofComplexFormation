
import os
import threading
import pandas as pd
import numpy as np
import streamlit as st
import pcf

BASE_DIR=os.path.dirname(os.path.abspath(__file__))
DATA_DIR=os.path.join(BASE_DIR,"data")

MAX_CONCURRENT_ANALYSES=2
analysis_slots=threading.BoundedSemaphore(MAX_CONCURRENT_ANALYSES)


@st.cache_data(show_spinner="Loading datasets...")
def load_data():

    files={
        "kegg":"kegg_score_matrix.pkl",
        "reactome":"reactome_score_matrix.pkl",
        "hallmark":"hallmark_score_matrix.pkl",
        "combined_genesets":"combined_genesets_score_matrix.pkl"
    }

    matrices={
        name:pd.read_pickle(os.path.join(DATA_DIR,file))
        for name,file in files.items()
    }

    df=pd.read_csv(
        os.path.join(DATA_DIR,"TPM_combined_pseudobulk.csv"),
        index_col=0,
        header=0
    ).T

    return matrices,df


def run_analysis(strings,method,n_boot,geneset):

    matrices,df=load_data()

    with analysis_slots:

        pcf_list=pcf.pcf(df,strings)
        pcf_list = np.log2(pcf_list + 1)
        pcf_list = pcf_list.sort_values(by=pcf_list.columns[0], ascending=False)
        results,corr=pcf.correlation_pipeline(
            matrices[geneset],
            pcf_list,
            method=method,
            n_boot=int(n_boot),
            subset_size=None,
            ci=95,
            random_state=None
        )

    results=results.loc[
        :,["df1_col","correlation","p_adj"]
    ].copy()
    results = results.sort_values(by=results.columns[1], ascending=False)
    results = results.rename(columns={"df1_col": "Genesets"})
    return pcf_list,results,corr