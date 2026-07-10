import numpy as np
from sklearn.decomposition import PCA, TruncatedSVD

def custom_pca(X, n_components, centralize=True):
    """
    Custom PCA implementation using TruncatedSVD.
    Optionally centralizes the data before applying SVD.
    """
    if centralize:
        X = X - np.mean(X, axis=0)
    
    svd = TruncatedSVD(n_components=n_components, random_state=42)
    svd.fit(X)
    
    return svd

def test_pca_vs_custom_pca():
    # 1. Generate random data
    np.random.seed(42)
    X = np.random.rand(100, 10)
    n_components = 5
    
    # 2. Run standard sklearn PCA
    pca = PCA(n_components=n_components, random_state=42)
    pca.fit(X)
    
    # 3. Run Custom PCA (with centralization)
    custom = custom_pca(X, n_components=n_components, centralize=True)
    
    # 4. Compare components
    # Using allclose to account for minor floating point differences
    np.testing.assert_allclose(pca.components_, custom.components_, atol=1e-7,
                               err_msg="Components do not match!")
                               
    # 5. Compare explained variance
    np.testing.assert_allclose(pca.explained_variance_ratio_, custom.explained_variance_ratio_, atol=1e-7,
                               err_msg="Explained variance ratios do not match!")
                               
    print("Test passed! Custom PCA (TruncatedSVD + centralization) matches sklearn PCA exactly.")

if __name__ == "__main__":
    test_pca_vs_custom_pca()
