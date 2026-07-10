import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.svm import SVC
from sklearn.model_selection import GridSearchCV
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler


def calculate_uncertainty_llr_variability_metrics(probs):
    """
    Calculates uncertainty and LLR variability metrics from essentiality probabilities.
    uncertainty = 1.0 - 2 * |P(y=1|x) - 0.5|
    LLR = -|log(P(y=1|x) / (1 - P(y=1|x)))|
    """
    # Clip probabilities to avoid division by zero or log of zero
    probs_clipped = np.clip(probs, 1e-15, 1.0 - 1e-15)
    
    uncertainty = 1.0 - 2.0 * np.abs(probs - 0.5)
    llr = -np.abs(np.log(probs_clipped / (1.0 - probs_clipped)))
    
    return uncertainty, llr


def calculate_gda_variability(effect_df: pd.DataFrame,
                              target_cell_lines: list,
                              comm_ess: list,
                              comm_non: list) -> tuple:
    """
    Computes variably essential genes using Gaussian Discriminant Analysis (LDA).
    Trains a GDA classifier via GridSearchCV,
    and returns a DataFrame of gene variability metrics and a DataFrame of CV results.
    """
    valid_target_cl = sorted(set(target_cell_lines) & set(effect_df.index))
    
    # 1. Use the injected essential / non-essential gene sets as training labels
    ess_clean, non_ess_clean = comm_ess, comm_non
    
    # 2. Build training data (genes as samples, cell lines as features)
    X = effect_df.loc[valid_target_cl].T
    
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # 3. Define and train the GDA pipeline
    print("\n--- Training Gaussian Discriminant Analysis ---")
    gda_base_pipe = Pipeline([
        ('imputer', SimpleImputer(strategy='median')),
        ('scaler', StandardScaler()),
        ('gda', LinearDiscriminantAnalysis())
    ])
    gda_param_grid = {
        'gda__solver': ['lsqr', 'eigen'],
        'gda__shrinkage': [None, 'auto', 0.1, 0.5, 0.9]
    }
    
    gda_grid = GridSearchCV(gda_base_pipe, param_grid=gda_param_grid, cv=5, scoring='accuracy', n_jobs=-1)
    gda_grid.fit(X_train, y_train)
    print(f"GDA trained. Best params: {gda_grid.best_params_}")
    
    # 4. Extract CV metrics
    cv_metrics_df = pd.DataFrame(gda_grid.cv_results_)
    cv_metrics_df['is_best_model'] = cv_metrics_df['rank_test_score'] == 1
    
    # 5. Predict probabilities on all genes
    probs = gda_grid.best_estimator_.predict_proba(X)[:, 1]
    
    # 6. Calculate variability metrics
    uncertainty, llr = calculate_uncertainty_llr_variability_metrics(probs)
    
    # 7. Compile results
    result_df = pd.DataFrame({
        'SYMBOL': X.index,
        'gda_prob': probs,
        'gda_uncertainty': uncertainty,
        'gda_llr': llr
    })
    
    result_df['gda_uncertainty_rank'] = result_df['gda_uncertainty'].rank(ascending=False, method='min')
    result_df['gda_llr_rank'] = result_df['gda_llr'].rank(ascending=False, method='min')
    
    # Rank the final result based on uncertainty
    result_df = result_df.sort_values(by='gda_uncertainty_rank', ascending=True)
    result_df['gda_final_rank'] = np.arange(1, len(result_df) + 1) / len(result_df)
    
    return result_df, cv_metrics_df


def calculate_lr_variability(effect_df: pd.DataFrame,
                              target_cell_lines: list,
                              comm_ess: list,
                              comm_non: list) -> tuple:
    """
    Computes variably essential genes using Logistic Regression.
    Trains a LR classifier via GridSearchCV,
    and returns a DataFrame of gene variability metrics and a DataFrame of CV results.
    """
    valid_target_cl = sorted(set(target_cell_lines) & set(effect_df.index))
    
    # 1. Use the injected essential / non-essential gene sets as training labels
    ess_clean, non_ess_clean = comm_ess, comm_non
    
    # 2. Build training data (genes as samples, cell lines as features)
    X = effect_df.loc[valid_target_cl].T
    
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # 3. Define and train the Logistic Regression pipeline
    print("\n--- Training Logistic Regression ---")
    lr_base_pipe = Pipeline([
        ('imputer', SimpleImputer(strategy='median')),
        ('scaler', StandardScaler()),
        ('lr', LogisticRegression(class_weight='balanced', max_iter=1000, random_state=42))
    ])
    lr_param_grid = {
        'lr__C': [0.01, 0.1, 1.0, 10.0, 100.0],
        'lr__solver': ['lbfgs', 'liblinear']
    }
    
    lr_grid = GridSearchCV(lr_base_pipe, param_grid=lr_param_grid, cv=5, scoring='accuracy', n_jobs=-1)
    lr_grid.fit(X_train, y_train)
    print(f"Logistic Regression trained. Best params: {lr_grid.best_params_}")
    
    # 4. Extract CV metrics
    cv_metrics_df = pd.DataFrame(lr_grid.cv_results_)
    cv_metrics_df['is_best_model'] = cv_metrics_df['rank_test_score'] == 1
    
    # 5. Predict probabilities on all genes
    probs = lr_grid.best_estimator_.predict_proba(X)[:, 1]
    
    # 6. Calculate variability metrics
    uncertainty, llr = calculate_uncertainty_llr_variability_metrics(probs)
    
    # 7. Compile results
    result_df = pd.DataFrame({
        'SYMBOL': X.index,
        'lr_prob': probs,
        'lr_uncertainty': uncertainty,
        'lr_llr': llr
    })
    
    result_df['lr_uncertainty_rank'] = result_df['lr_uncertainty'].rank(ascending=False, method='min')
    result_df['lr_llr_rank'] = result_df['lr_llr'].rank(ascending=False, method='min')
    
    # Rank the final result based on uncertainty
    result_df = result_df.sort_values(by='lr_uncertainty_rank', ascending=True)
    result_df['lr_final_rank'] = np.arange(1, len(result_df) + 1) / len(result_df)
    
    return result_df, cv_metrics_df


def calculate_svm_variability(effect_df: pd.DataFrame,
                              target_cell_lines: list,
                              comm_ess: list,
                              comm_non: list) -> tuple:
    """
    Computes variably essential genes using Support Vector Machine (SVM).
    Trains a SVM classifier via GridSearchCV,
    and returns a DataFrame of gene variability metrics and a DataFrame of CV results.
    """
    valid_target_cl = sorted(set(target_cell_lines) & set(effect_df.index))
    
    # 1. Use the injected essential / non-essential gene sets as training labels
    ess_clean, non_ess_clean = comm_ess, comm_non
    
    # 2. Build training data (genes as samples, cell lines as features)
    X = effect_df.loc[valid_target_cl].T
    
    train_genes = ess_clean + non_ess_clean
    X_train = X.loc[train_genes]
    y_train = np.array([1] * len(ess_clean) + [0] * len(non_ess_clean))
    
    # 3. Define and train the SVM pipeline
    print("\n--- Training Support Vector Machine ---")
    svm_base_pipe = Pipeline([
        ('imputer', SimpleImputer(strategy='median')),
        ('scaler', StandardScaler()),
        ('svm', SVC(probability=True, class_weight='balanced', random_state=42))
    ])
    svm_param_grid = {
        'svm__C': [0.1, 1.0, 10.0, 100.0],
        'svm__kernel': ['linear', 'rbf']
    }
    
    svm_grid = GridSearchCV(svm_base_pipe, param_grid=svm_param_grid, cv=5, scoring='accuracy', n_jobs=-1)
    svm_grid.fit(X_train, y_train)
    print(f"SVM trained. Best params: {svm_grid.best_params_}")
    
    # 4. Extract CV metrics
    cv_metrics_df = pd.DataFrame(svm_grid.cv_results_)
    cv_metrics_df['is_best_model'] = cv_metrics_df['rank_test_score'] == 1
    
    # 5. Predict probabilities on all genes
    probs = svm_grid.best_estimator_.predict_proba(X)[:, 1]
    
    # 6. Calculate variability metrics
    uncertainty, llr = calculate_uncertainty_llr_variability_metrics(probs)
    
    # 7. Compile results
    result_df = pd.DataFrame({
        'SYMBOL': X.index,
        'svm_prob': probs,
        'svm_uncertainty': uncertainty,
        'svm_llr': llr
    })
    
    result_df['svm_uncertainty_rank'] = result_df['svm_uncertainty'].rank(ascending=False, method='min')
    result_df['svm_llr_rank'] = result_df['svm_llr'].rank(ascending=False, method='min')
    
    # Rank the final result based on uncertainty
    result_df = result_df.sort_values(by='svm_uncertainty_rank', ascending=True)
    result_df['svm_final_rank'] = np.arange(1, len(result_df) + 1) / len(result_df)
    
    return result_df, cv_metrics_df
