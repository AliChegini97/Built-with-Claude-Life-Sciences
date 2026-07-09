"""
End-to-End Test Suite for the Myeloid ML and GSEA Pipeline.

MANDATORY INTEGRITY WARNING:
DO NOT CHEAT. All implementations must be genuine. DO NOT
hardcode test results, create dummy/facade implementations, or
circumvent the intended task. A Forensic Auditor will independently
verify your work. Integrity violations WILL be detected and your
work WILL be rejected.
"""

import os
import sys
import subprocess
import pandas as pd
import numpy as np
import pytest
import nbformat
from nbconvert.preprocessors import ExecutePreprocessor

def test_myeloid_pipeline_e2e():
    """
    E2E Test to verify the execution and correct outputs of:
    1. apps/DepMapVariablyEssential/scripts/run_myeloid_ml_gsea.py
    2. apps/DepMapVariablyEssential/notebooks/myeloid_ml_gsea_report.ipynb
    """
    # Define directory and file paths
    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    script_path = os.path.join(project_root, "apps", "DepMapVariablyEssential", "scripts", "run_myeloid_ml_gsea.py")
    notebook_path = os.path.join(project_root, "apps", "DepMapVariablyEssential", "notebooks", "myeloid_ml_gsea_report.ipynb")
    
    out_dir = os.path.join(project_root, "outputs", "tables", "DepMapVariablyEssential")
    scores_path = os.path.join(out_dir, "myeloid_ml_variability_scores.tsv")
    gsea_path = os.path.join(out_dir, "myeloid_ml_gsea_results.tsv")
    cv_metrics_path = os.path.join(out_dir, "myeloid_ml_cv_metrics.tsv")
    best_model_manifest_path = os.path.join(out_dir, "best_model_manifest.json")
    
    # 1. Clean up existing output files if they exist to guarantee clean execution test
    for p in [scores_path, gsea_path, cv_metrics_path, best_model_manifest_path]:
        if os.path.exists(p):
            os.remove(p)
        
    # 2. Execute the python script and assert it exits with 0
    print(f"Running ML and GSEA script at: {script_path}")
    result = subprocess.run(
        [sys.executable, script_path],
        capture_output=True,
        text=True,
        cwd=project_root,
        check=False
    )
    
    assert result.returncode == 0, (
        f"Pipeline script failed with exit code {result.returncode}.\n"
        f"Stdout:\n{result.stdout}\n"
        f"Stderr:\n{result.stderr}"
    )
    
    # Verify that files were indeed created
    assert os.path.exists(scores_path), "Expected output variability scores TSV file does not exist."
    assert os.path.exists(gsea_path), "Expected GSEA results TSV file does not exist."
    assert os.path.exists(cv_metrics_path), "Expected CV metrics TSV file does not exist."
    assert os.path.exists(best_model_manifest_path), "Expected best model manifest JSON file does not exist."
    
    # 3. Assert columns and content of output TSV files
    scores_df = pd.read_csv(scores_path, sep='\t')
    gsea_df = pd.read_csv(gsea_path, sep='\t')
    cv_metrics_df = pd.read_csv(cv_metrics_path, sep='\t')
    
    # Assert column existence for scores_df
    expected_scores_cols = [
        "SYMBOL",
        "LogisticRegression_Prob", "LogisticRegression_Uncertainty", "LogisticRegression_LLR",
        "LogisticRegression_Uncertainty_Rank", "LogisticRegression_LLR_Rank",
        "GDA_Prob", "GDA_Uncertainty", "GDA_LLR",
        "GDA_Uncertainty_Rank", "GDA_LLR_Rank",
        "SVM_Prob", "SVM_Uncertainty", "SVM_LLR",
        "SVM_Uncertainty_Rank", "SVM_LLR_Rank"
    ]
    for col in expected_scores_cols:
        assert col in scores_df.columns, f"Missing required column '{col}' in variability scores output."
    
    # Assert column existence for gsea_df
    expected_gsea_cols = ["Model", "Metric", "GeneSet", "ES", "NES", "PValue", "FDR"]
    for col in expected_gsea_cols:
        assert col in gsea_df.columns, f"Missing required column '{col}' in GSEA results output."
        
    # Assert that scores_df is populated and has unique genes
    assert len(scores_df) > 0, "Scores dataframe is empty."
    assert scores_df["SYMBOL"].is_unique, "Gene symbols should be unique in the scores dataframe."
    
    # 4. Assert GSEA results table details (LogisticRegression, GDA, SVM on essential and non_essential)
    expected_models = ["LogisticRegression", "GDA", "SVM"]
    expected_genesets = ["essential", "non_essential"]
    
    for model in expected_models:
        for geneset in expected_genesets:
            # Filter and verify that there is at least one result
            filtered_df = gsea_df[(gsea_df["Model"] == model) & (gsea_df["GeneSet"] == geneset)]
            assert len(filtered_df) > 0, f"No GSEA results found for model '{model}' and gene set '{geneset}'."
            
            # Assert NES is present and is a valid floating point number
            for _, row in filtered_df.iterrows():
                nes = row["NES"]
                assert pd.notna(nes), f"NES is NaN for model '{model}' and gene set '{geneset}'."
                assert isinstance(nes, (int, float, np.floating)), f"NES value '{nes}' is not numeric."
                # Check that ES is also numeric and not NaN
                assert pd.notna(row["ES"]), f"ES is NaN for model '{model}' and gene set '{geneset}'."
                assert isinstance(row["ES"], (int, float, np.floating)), f"ES value '{row['ES']}' is not numeric."

    # 4.1. Assert CV metrics details
    assert 'Model' in cv_metrics_df.columns
    assert 'Metric' in cv_metrics_df.columns
    assert 'Mean' in cv_metrics_df.columns
    assert 'Std' in cv_metrics_df.columns
    
    expected_metrics = ["Accuracy", "ROC-AUC", "F1", "Precision", "Recall"]
    for model in expected_models:
        for metric in expected_metrics:
            rows = cv_metrics_df[(cv_metrics_df['Model'] == model) & (cv_metrics_df['Metric'] == metric)]
            assert len(rows) == 1, f"Expected exactly 1 entry for Model={model}, Metric={metric} in CV metrics table, got {len(rows)}."
            mean_val = rows['Mean'].values[0]
            std_val = rows['Std'].values[0]
            assert pd.notna(mean_val), f"Mean value is NaN for {model} {metric}."
            assert pd.notna(std_val), f"Std value is NaN for {model} {metric}."
            assert isinstance(mean_val, (int, float, np.floating)), f"Mean value is not numeric for {model} {metric}."
            assert isinstance(std_val, (int, float, np.floating)), f"Std value is not numeric for {model} {metric}."
            assert 0.0 <= mean_val <= 1.0, f"Mean value {mean_val} for {model} {metric} is not between 0 and 1."
            assert 0.0 <= std_val <= 1.0, f"Std value {std_val} for {model} {metric} is not between 0 and 1."

    # 4.2. Assert Best Model Manifest selection logic
    import json
    with open(best_model_manifest_path, 'r', encoding='utf-8') as f:
        manifest = json.load(f)
        
    assert "best_model" in manifest, "Manifest missing 'best_model'"
    assert "scores" in manifest, "Manifest missing 'scores'"
    assert "nes" in manifest, "Manifest missing 'nes'"
    
    scores_from_manifest = manifest["scores"]
    best_model_from_manifest = manifest["best_model"]
    
    expected_best_model = min(scores_from_manifest, key=scores_from_manifest.get)
    assert best_model_from_manifest == expected_best_model, (
        f"Manifest best model '{best_model_from_manifest}' does not match expected best model "
        f"'{expected_best_model}' based on scores: {scores_from_manifest}"
    )
    
    for model, score in scores_from_manifest.items():
        nes_dict = manifest["nes"][model]
        combined = nes_dict["essential"] + nes_dict["non_essential"]
        assert np.isclose(combined, score), f"Combined score in manifest for {model} ({score}) does not match sum of NES ({combined})."

    # 5. Run the Jupyter Notebook and verify it runs end-to-end without errors
    print(f"Running Jupyter Notebook at: {notebook_path}")
    with open(notebook_path, 'r', encoding='utf-8') as f:
        nb = nbformat.read(f, as_version=4)
        
    ep = ExecutePreprocessor(timeout=600, kernel_name='python3')
    
    try:
        # Run notebook in its own directory so relative paths work
        ep.preprocess(nb, {'metadata': {'path': os.path.dirname(notebook_path)}})
    except Exception as e:
        pytest.fail(f"Notebook execution failed with exception:\n{e}")
        
    print("Notebook executed successfully end-to-end without any errors.")
