
import streamlit as st
import backend
import pandas as pd
import uuid

st.set_page_config(
    page_title="PIKACHU",
    page_icon="🧬",
    layout="wide"
)

# Independent session identifier
if "session_id" not in st.session_state:
    st.session_state.session_id=str(uuid.uuid4())

# Initialize user-specific results
if "analysis_results" not in st.session_state:
    st.session_state.analysis_results=None

# Load shared datasets
try:
    matrices,df=backend.load_data()

    st.success(
        f"Datasets loaded | Expression matrix: {df.shape[0]} samples × {df.shape[1]} genes"
    )

except Exception as e:
    st.error(f"Dataset loading failed: {e}")
    st.stop()

# --------------------------------
# User inputs
# --------------------------------

with st.form("PIKACHU_Analysis_Form"):

    #col1,col2=st.columns(2)

    #with col1:
        #st.image("image.jpg", width="stretch")

    #with col2:
        strings=st.text_input(
            "Enter the Subunit Composition as Gene Symbols",
            placeholder="GNB1,GNG2"
        )

        method=st.selectbox(
            "Select Correlation Method",
            ["pearson","spearman"]
        )
        geneset=st.selectbox(
            "Select Gene set",
            [
                "kegg",
                "reactome",
                "hallmark",
                "combined_genesets"
            ]
        )

    submitted=st.form_submit_button(
        "Run PIKACHU",
        type="primary",
        width="stretch"
    )


# --------------------------------
# Run analysis
# --------------------------------

if submitted:

    if not strings.strip():
        st.error("Please enter strings.")

    else:

        try:

            with st.spinner(
                "Running your PIKACHU"
            ):

                pcf_list,results,corr=backend.run_analysis(
                    strings=strings,
                    method=method,
                    geneset=geneset
                )

            # Store only in current user's session
            st.session_state.analysis_results={
                "pcf":pcf_list,
                "results":results,
                "corr":corr,
                "parameters":{
                    "strings":strings,
                    "method":method,
                    "geneset":geneset
                }
            }

            st.success("Analysis Completed Successfully!")

        except Exception as e:
            st.error(f"Analysis Failed: {e}")


# --------------------------------
# Display current user's results
# --------------------------------

output=st.session_state.analysis_results

if output is not None:

    st.divider()

    st.header("Analysis results")

    with st.expander("Analysis parameters"):
        st.json(output["parameters"])

    st.subheader("Relative Abundance of Protein Complex (Log2PCF)")

    st.dataframe(
        output["pcf"],
        width="stretch"
    )

    st.subheader("Correlation Results")

    st.dataframe(
        output["results"],
        width="stretch"
    )

    st.divider()

    st.header("Download results")

    col1,col2=st.columns(2)

    with col1:
        st.download_button(
            "Download PCF",
            output["pcf"].to_csv().encode("utf-8"),
            "pcf_results.csv",
            "text/csv",
            key="download_pcf"
        )

    with col2:
        st.download_button(
            "Download correlation",
            output["results"].to_csv(index=False).encode("utf-8"),
            "correlation_results.csv",
            "text/csv",
            key="download_results"
        )

    if st.button("Clear my results"):
        st.session_state.analysis_results=None
        st.rerun()
