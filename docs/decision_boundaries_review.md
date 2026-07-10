# Mathematical and Statistical Audit of `decision_boundaries.py`

This document presents a mathematically formal and rigorous critique of the density estimation models, prior estimation algorithms, and boundary-crossing solvers implemented in `apps/DepMapVariablyEssential/modules/decision_boundaries.py`.

---

## Critique 1: KDE Support Truncation and the "NaN Pollution" Trap

The non-parametric density estimation path (`approxfun_density`) is designed to capture empirical features of control distributions. However, its numerical implementation introduces support truncation that degrades the algorithm's performance when processing high-quality, well-separated data.

### 1.1 Support Truncation and NaN Propagation
In `approxfun_density`, the kernel density estimate is evaluated on a bounded grid and interpolated:
$$
\tilde{f}_C(x) = \text{interp1d}(\text{grid}_C, \mathbf{y}_C, \text{kind}='linear', \text{bounds\_error}=\text{False}, \text{fill\_value}=\text{NaN})
$$
where $C \in \{E, N\}$ represents the essential and non-essential control classes. The grid is restricted to:
$$
[a_C, b_C] = [\min(\mathbf{x}_C) - 3h_C, \max(\mathbf{x}_C) + 3h_C]
$$
where $h_C$ is the Silverman bandwidth. Evaluating the posterior probability of essentiality:
$$
P(\text{essential} \mid x) = \frac{\pi_E \tilde{f}_E(x)}{\pi_E \tilde{f}_E(x) + (1-\pi_E) \tilde{f}_N(x)}
$$
If $x \notin [a_E, b_E]$ or $x \notin [a_N, b_N]$, the corresponding density evaluates to $\text{NaN}$. Because of the default propagation of floating-point $\text{NaN}$ values, the posterior probability $P(\text{essential} \mid x)$ evaluates to $\text{NaN}$ for any $x$ outside the intersection of the two supports:
$$
x \notin \mathcal{S}_E \cap \mathcal{S}_N \implies P(\text{essential} \mid x) = \text{NaN}
$$
In high-quality screenings, the essential and non-essential control distributions are well-separated (e.g., $\mu_E \approx -1.0$ and $\mu_N \approx 0.0$). Consequently, their supports have minimal or empty overlap:
$$
[a_E, b_E] \cap [a_N, b_N] \approx \emptyset
$$
When `_posterior_crossing_density` searches for roots of the difference function:
$$
g(x) = \pi_E \tilde{f}_E(x)(1-q) - (1-\pi_E)\tilde{f}_N(x)q = 0
$$
the grid points almost entirely fall outside the intersection, resulting in $\text{NaN}$ values for $g(x)$. The loop:
```python
if np.isnan(g_lo) or np.isnan(g_hi):
    continue
```
silently skips these intervals. Since no sign changes can be detected in the absence of valid non-NaN values, the crossing solver fails completely. The algorithm then triggers a silent fallback to the geometric midpoint method:
```python
if not np.isfinite([b1, b2]).all() or b2 >= b1:
    return b1_mid, b2_mid
```
Thus, the density-driven posterior band method is incapable of executing on clean, well-separated data, reverting to a variance-agnostic fallback when the data quality is highest.

### 1.2 Piecewise Linear Interpolation and Root-Finding Discretization Error
Using `kind='linear'` approximates a smooth, infinitely differentiable KDE density $f(x)$ with a piecewise linear function $\tilde{f}(x)$ on a grid of spacing $H$. The local interpolation error is bounded by:
$$
|f(x) - \tilde{f}(x)| \le \frac{H^2}{8} \max_{y \in [x_i, x_{i+1}]} |f''(y)|
$$
In `_posterior_crossing_density`, roots are estimated using linear interpolation between grid points where a sign change occurs:
$$
x_c = x_i + \frac{g(x_i)}{g(x_i) - g(x_{i+1})} (x_{i+1} - x_i)
$$
This assumes local linearity of $g(x)$. Let $x^*$ be the true root of $g(x) = 0$. The compounded error bound for the computed root $x_c$ is:
$$
|x_c - x^*| \le \frac{|g''(x^*)|}{8 |g'(x^*)|} h^2 + \frac{\pi_E (1-q) M_{2,E} H_E^2 + (1-\pi_E) q M_{2,N} H_N^2}{8 |g'(x^*)|}
$$
where $M_{2,E}$ and $M_{2,N}$ are the maximum absolute second derivatives of the true densities, $H_E, H_N$ are density grid spacings, and $h$ is the root-finding grid spacing.
A critical vulnerability occurs in regions of "flat crossings" where the slope $|g'(x^*)| \to 0$. As the slope approaches zero, the error bound diverges:
$$
\lim_{|g'(x^*)| \to 0} |x_c - x^*| = \infty
$$
Under this condition, minor variations in grid resolution or small perturbations in the data cause the computed decision boundary to jump unpredictably.

### 1.3 Proposed Solution / Recommended Test

To resolve both support truncation (NaN pollution) and discretization error near flat crossings, we propose a three-tier algorithmic enhancement:

#### 1.3.1 Log-Likelihood Ratio (LLR) Formulation (Tier 1 - Mathematically Preferred)
Instead of searching for roots of $g_q(x) = \pi_E f_E(x)(1-q) - (1-\pi_E)f_N(x)q = 0$ in the linear density space (which is highly vulnerable to underflow to zero and subsequent $0/0$ division), we solve the root-finding problem in **logarithmic space**.

The equation is equivalent to:
$$
\pi_E f_E(x) (1-q) = (1-\pi_E) f_N(x) q
$$

Taking the natural logarithm of both sides:
$$
\log\pi_E + \log f_E(x) + \log(1-q) = \log(1-\pi_E) + \log f_N(x) + \log q
$$

Let $l_E(x) = \log f_E(x)$ and $l_N(x) = \log f_N(x)$ denote the log-densities, which can be evaluated directly using the numerically stable `logpdf` method of `scipy.stats.gaussian_kde` (using the log-sum-exp trick internally). The equation becomes:
$$
l_E(x) - l_N(x) = \log\left(\frac{1-\pi_E}{\pi_E}\right) + \log\left(\frac{q}{1-q}\right)
$$

Letting the threshold $T = \log\left(\frac{1-\pi_E}{\pi_E}\right) + \text{logit}(q)$, the root-finding objective is:
$$
h_q(x) = l_E(x) - l_N(x) - T = 0
$$

##### Programmatic Implementation of the LLR Objective:
```python
def log_posterior_difference(x: float, kde_ess, kde_noness, pi_e: float, q: float) -> float:
    # Ensure inputs are wrapped properly for gaussian_kde
    x_arr = np.asarray([x], dtype=float)
    log_f_ess = float(kde_ess.logpdf(x_arr)[0])
    log_f_non = float(kde_noness.logpdf(x_arr)[0])
    
    # Compute the threshold
    logit_q = np.log(q / (1.0 - q))
    prior_logodds = np.log(pi_e / (1.0 - pi_e))
    threshold = logit_q - prior_logodds
    
    # LLR - threshold
    return (log_f_ess - log_f_non) - threshold
```

This formulation completely eliminates:
1. **NaN pollution**: Since `logpdf` is defined for all real numbers and does not truncate.
2. **Underflow to 0.0**: Extremely small values like $10^{-800}$ are represented stably as $-1842.06$, preventing $0/0$ division.

#### 1.3.2 Robust KDE Interpolator Fallback (Tier 2)
If linear interpolation via `interp1d` is strictly required for computational efficiency or backward-compatibility, we can replace the standard `interp1d` with a **Robust KDE Interpolator** wrapper. This wrapper performs fast linear interpolation within the grid support, and falls back to evaluating the continuous `gaussian_kde` object directly for out-of-grid queries, rather than returning `NaN` or a flat `0.0`.

##### Programmatic Implementation:
```python
class RobustKDEInterpolator:
    def __init__(self, x_data, bw_method='silverman'):
        self.kde = gaussian_kde(x_data, bw_method=bw_method)
        self.bw = np.sqrt(self.kde.covariance[0, 0])
        self.grid_min = np.min(x_data) - 3 * self.bw
        self.grid_max = np.max(x_data) + 3 * self.bw
        
        # Build grid and evaluate density for interpolation cache
        self.grid = np.linspace(self.grid_min, self.grid_max, _grid_points())
        self.y = self.kde.evaluate(self.grid)
        self.interp = interp1d(
            self.grid, 
            self.y, 
            kind='linear', 
            bounds_error=False, 
            fill_value=np.nan
        )
        
    def __call__(self, x):
        x = np.asarray(x, dtype=float)
        res = self.interp(x)
        nan_mask = np.isnan(res)
        if np.any(nan_mask):
            # For out-of-grid queries, fall back to evaluating the KDE object directly
            # to prevent NaN propagation
            res[nan_mask] = self.kde.evaluate(x[nan_mask])
        return res
```

Alternatively, if we wish to avoid any extra runtime overhead of calling the KDE, we can specify `fill_value=1e-300` (a very small positive epsilon) in `interp1d` to ensure the density is strictly positive and does not result in `NaN`. However, evaluating the KDE directly is the most mathematically rigorous approach.

#### 1.3.3 Continuous Root Refinement using Brent's Method (Tier 3)
To resolve the discretization error near flat crossings, we propose using a **continuous root-refining solver**. Instead of returning the linearly interpolated grid point, the solver uses the grid scan solely to detect sign-change intervals $[grid[i], grid[i+1]]$ where:
$$
h_q(grid[i]) \times h_q(grid[i+1]) < 0
$$

Once a bracket is identified, `scipy.optimize.brentq` is used to find the exact root within that bracket to machine precision.

##### Programmatic Implementation:
```python
from scipy.optimize import brentq

# Identify brackets
crossings = []
for i in range(len(grid) - 1):
    h_lo, h_hi = h[i], h[i + 1]
    if h_lo * h_hi < 0:
        # Refine the root using Brent's method
        try:
            root = brentq(
                lambda x: log_posterior_difference(x, kde_ess, kde_noness, pi_e, q),
                grid[i],
                grid[i + 1],
                xtol=2e-12
            )
            crossings.append(root)
        except ValueError:
            # Fall back to linear interpolation of grid points if solver fails
            t = h_lo / (h_lo - h_hi)
            crossings.append(grid[i] + t * (grid[i + 1] - grid[i]))
```

Brent's method is guaranteed to converge to the true root within the specified `xtol` (e.g., $2 \times 10^{-12}$) as long as the function is continuous and changes sign, regardless of how flat the slope is at the crossing.

#### 1.3.4 Flat Crossing Warning and Diagnostic Logic
To warn downstream workflows about ill-conditioned crossings (where the slope is extremely close to zero, leading to potential instability), we can implement a derivative-validation checkpoint.

At the computed crossing point $x_c$, we estimate the derivative $h'_q(x_c)$ using central finite differences:
$$
h'_q(x_c) \approx \frac{h_q(x_c + \epsilon) - h_q(x_c - \epsilon)}{2\epsilon}
$$
where $\epsilon = 10^{-5}$. 

If $|h'_q(x_c)| < \tau$ (with a recommended threshold $\tau = 10^{-4}$):
1. **Issue a Warning**: Warn the user that the crossing is extremely flat and the decision boundary may be unstable under noise.
2. **Log diagnostic info**: Output the densities and derivatives at the crossover.
3. **Trigger Robust Fallback**: If the slope is below $\tau$ or if no crossing is found, fall back to the analytic Gaussian density crossing or the geometric midpoint.

#### 1.3.5 Recommended Verification Tests
To verify that these solutions resolve NaN pollution and root-finding errors, the following unit tests should be added to the test suite:

##### Test for Well-Separated Supports (NaN Pollution Test)
Create synthetic, well-separated controls:
* $X_E \sim \mathcal{N}(-1.5, 0.1)$ (essential controls)
* $X_N \sim \mathcal{N}(0.5, 0.1)$ (non-essential controls)

Under the current code, the supports of these distributions do not overlap, resulting in `NaN` differences at all points in $[-1.5, 0.5]$ and triggering a silent fallback.
* **Assertion**: Verify that the new crossing solver successfully identifies the exact mathematical crossing point (around $-0.5$) without returning `NaN` or triggering the midpoint fallback.

##### Test for Flat Crossing Sensitivity (Discretization Error Test)
Create a distribution where the crossing is extremely flat, and perturb the grid resolution (e.g., compare `grid_points = 512` vs `grid_points = 1024`).
* **Assertion**: Verify that Brent's method converges to the same crossover point within $10^{-8}$ under different grid sizes, whereas the standard linear grid interpolation exhibits a significant discretization-dependent shift.

---

## Critique 2: Student-t Tail Pathology under Fixed Degrees of Freedom ($\nu = 4.0$)

The module fits the Student-t distribution to the control classes by fixing the degrees of freedom to $\nu = 4.0$. This parameterization introduces severe tail pathologies.

### 2.1 Mathematical Derivation of Asymptotic Posterior Capping
Let $f_N(x)$ and $f_E(x)$ represent the non-essential and essential class densities, respectively. Both are modeled as Student-t distributions with $\nu = 4.0$:
$$
f_C(x) = \frac{\Gamma(2.5)}{\sqrt{4\pi}\Gamma(2)\sigma_C} \left(1 + \frac{(x-\mu_C)^2}{4\sigma_C^2}\right)^{-2.5}, \quad C \in \{E, N\}
$$
The posterior probability of essentiality is:
$$
P(\text{essential} \mid x) = \frac{1}{1 + \left(\frac{1-\pi_E}{\pi_E}\right) \frac{f_N(x)}{f_E(x)}}
$$
We evaluate the limit of the density ratio $\frac{f_N(x)}{f_E(x)}$ as $x \to \pm \infty$:
$$
\frac{f_N(x)}{f_E(x)} = \frac{\sigma_E}{\sigma_N} \left[ \frac{1 + \frac{(x-\mu_N)^2}{4\sigma_N^2}}{1 + \frac{(x-\mu_E)^2}{4\sigma_E^2}} \right]^{-2.5} = \frac{\sigma_E}{\sigma_N} \left[ \frac{4\sigma_N^2 + (x-\mu_N)^2}{4\sigma_E^2 + (x-\mu_E)^2} \cdot \frac{\sigma_E^2}{\sigma_N^2} \right]^{-2.5}
$$
For large $|x|$:
$$
\frac{4\sigma_N^2 + (x-\mu_N)^2}{4\sigma_E^2 + (x-\mu_E)^2} = \frac{x^2 - 2\mu_N x + \mu_N^2 + 4\sigma_N^2}{x^2 - 2\mu_E x + \mu_E^2 + 4\sigma_E^2} = 1 - \frac{2(\mu_N - \mu_E)}{x} + O(x^{-2})
$$
As $x \to \pm \infty$, this term approaches $1$. Therefore:
$$
\lim_{x \to \pm \infty} \frac{f_N(x)}{f_E(x)} = \frac{\sigma_E}{\sigma_N} \left( \frac{\sigma_E^2}{\sigma_N^2} \right)^{-2.5} = \left( \frac{\sigma_N}{\sigma_E} \right)^4
$$
The asymptotic limit of the posterior probability in both tails is:
$$
\lim_{x \to \pm \infty} P(\text{essential} \mid x) = \frac{1}{1 + \left(\frac{1-\pi_E}{\pi_E}\right) \left(\frac{\sigma_N}{\sigma_E}\right)^4}
$$

### 2.2 Numerical Proof of Pathology
In DepMap screens, the essential control distribution has a wider spread than the non-essential distribution ($\sigma_E > \sigma_N$). Using typical parameters ($\pi_E = 0.5$ and $\sigma_E = 1.5\sigma_N$):
$$
\lim_{x \to \pm \infty} P(\text{essential} \mid x) = \frac{1}{1 + (1.5)^{-4}} = \frac{1}{1 + 0.19753} \approx 0.835 \quad (83.5\%)
$$
This results in two major statistical errors:
1. **Under-confidence in the Essential Tail ($x \to -\infty$):** Even for a gene with an extremely negative effect score (indicating absolute essentiality), the posterior probability is asymptotically capped at $83.5\%$, preventing it from approaching $1.0$.
2. **False Essentiality in the Non-Essential Tail ($x \to +\infty$):** For genes with extremely positive scores (e.g., positive selection outliers), the posterior probability also approaches $83.5\%$. The model pathologically classifies positive outliers as essential.

This behavior occurs because both classes share the same power-law tail decay rate ($|x|^{-5}$). The tail ratio is dominated entirely by the ratio of the scales ($\sigma_N/\sigma_E$), rendering the location parameters ($\mu_N, \mu_E$) irrelevant.

### 2.3 Proposed Solution / Recommended Test

We propose two methods to solve this pathology. **Method B** is recommended for implementation as it requires no modification to the underlying EM mixture prior estimations, making it extremely safe and compliant with the project's minimal code change principle.

#### 2.3.1 Method A: Asymmetric Tail-Hybrid Density Fitting (Generative)
In this method, we modify the fitted density functions $f_E(x)$ and $f_N(x)$ in their opposite tails to decay exponentially (like a Gaussian) rather than polynomially (like a Student-t). 
- For the non-essential class $N$, we match the left tail ($x < \mu_N - k_N \sigma_N$) to a Gaussian.
- For the essential class $E$, we match the right tail ($x > \mu_E + k_E \sigma_E$) to a Gaussian.

To ensure $C^1$-continuity (smooth transition of both density and its derivative), we define the transition for class $C$ at cutoff $x_{\text{cut}}$ to a Gaussian density $f_g(x) = A \exp\left( -\frac{(x - \theta)^2}{2 s^2} \right)$:
1. Set the Gaussian scale to match the class standard deviation: $s = \sigma_C$.
2. Compute the derivative of the Student-t log-density $h(x) = \ln f_t(x)$ at $x_{\text{cut}}$:
   $$
   h'(x) = - \frac{(\nu+1)(x-\mu_C)}{\nu\sigma_C^2 + (x-\mu_C)^2}
   $$
3. Match the derivative:
   $$
   - \frac{x_{\text{cut}}-\theta}{s^2} = h'(x_{\text{cut}}) \implies \theta = x_{\text{cut}} + \sigma_C^2 h'(x_{\text{cut}})
   $$
4. Match the value to solve for the normalization constant $A$:
   $$
   \ln A = \ln f_t(x_{\text{cut}}) + \frac{(x_{\text{cut}}-\theta)^2}{2\sigma_C^2}
   $$

#### 2.3.2 Method B: Smooth $C^1$-Continuous Posterior Tail Blending (Recommended Programmatic Fallback)
Instead of modifying the densities, we correct the posterior probability $P(x) = P(\text{essential} \mid x)$ directly in the extreme tails. We define two tail thresholds based on the control distribution locations and scales:
- Left threshold: $x_L = \mu_E - k_L \sigma_E$ (default $k_L = 3.0$)
- Right threshold: $x_R = \mu_N + k_R \sigma_N$ (default $k_R = 3.0$)

The corrected posterior $P_{\text{corrected}}(x)$ is:
$$
P_{\text{corrected}}(x) = \begin{cases}
1.0 - (1.0 - P(x_L)) \exp( \lambda_L (x - x_L) ) & \text{for } x < x_L \\
P(x) & \text{for } x_L \le x \le x_R \\
P(x_R) \exp( -\lambda_R (x - x_R) ) & \text{for } x > x_R
\end{cases}
$$
To make the transition $C^1$-continuous, we compute the decay constants $\lambda_L$ and $\lambda_R$ using the numerical derivative of the raw posterior $P'(x)$ at the boundaries:
$$
\lambda_L = \max\left( \frac{1}{\sigma_E}, - \frac{P'(x_L)}{1.0 - P(x_L)} \right)
$$
$$
\lambda_R = \max\left( \frac{1}{\sigma_N}, - \frac{P'(x_R)}{P(x_R)} \right)
$$
To prevent numerical instability, we cap $\lambda_L$ and $\lambda_R$ within the interval $[\frac{1}{\sigma_C}, \frac{10}{\sigma_C}]$.

##### Analytic Root Finding in the Tails
A massive advantage of this formulation is that we can solve for the transition boundaries $b_1$ and $b_2$ analytically when they fall in the tail regions, avoiding grid scanning failures:
- If $P(x_L) < 1 - p$ (where $p$ is the `posterior_tail` level, e.g., $0.1$), the lower boundary $b_2$ lies in the left tail and is given by:
  $$
  b_2 = x_L + \frac{1}{\lambda_L} \ln\left( \frac{p}{1.0 - P(x_L)} \right)
  $$
- If $P(x_R) > p$, the upper boundary $b_1$ lies in the right tail and is given by:
  $$
  b_1 = x_R - \frac{1}{\lambda_R} \ln\left( \frac{p}{P(x_R)} \right)
  $$

#### 2.3.3 Programmatic Validation Checkpoint
Below is the python implementation of the validation check and posterior correction to be integrated into `_band_posterior` and `_model_posterior_roots`:

```python
def get_corrected_posterior(x, f_noness, f_ess, pi_e, mu_e, sigma_e, mu_n, sigma_n, k=3.0):
    """
    Computes a C1-continuous tail-corrected posterior probability of essentiality.
    """
    pi_n = 1.0 - pi_e
    
    # Raw posterior function
    def raw_posterior(val):
        fe = np.asarray(f_ess(val), dtype=float)
        fn = np.asarray(f_noness(val), dtype=float)
        num = pi_e * fe
        den = num + pi_n * fn
        # Avoid division by zero
        return np.where(den > 0, num / den, 0.0)

    # Thresholds
    x_L = mu_e - k * sigma_e
    x_R = mu_n + k * sigma_n
    
    p_L = float(raw_posterior(x_L))
    p_R = float(raw_posterior(x_R))
    
    # Numerical derivative helper
    delta = 1e-4
    p_L_plus = float(raw_posterior(x_L + delta))
    p_L_minus = float(raw_posterior(x_L - delta))
    deriv_L = (p_L_plus - p_L_minus) / (2.0 * delta)
    
    p_R_plus = float(raw_posterior(x_R + delta))
    p_R_minus = float(raw_posterior(x_R - delta))
    deriv_R = (p_R_plus - p_R_minus) / (2.0 * delta)
    
    # Determine decay rates
    if p_L < 1.0:
        lambda_L = -deriv_L / (1.0 - p_L)
    else:
        lambda_L = 1.0 / sigma_e
    lambda_L = np.clip(lambda_L, 1.0 / sigma_e, 10.0 / sigma_e)
    
    if p_R > 0.0:
        lambda_R = -deriv_R / p_R
    else:
        lambda_R = 1.0 / sigma_n
    lambda_R = np.clip(lambda_R, 1.0 / sigma_n, 10.0 / sigma_n)
    
    # Vectorized evaluation
    x_arr = np.asarray(x, dtype=float)
    p_corr = raw_posterior(x_arr)
    
    left_mask = x_arr < x_L
    right_mask = x_arr > x_R
    
    p_corr[left_mask] = 1.0 - (1.0 - p_L) * np.exp(lambda_L * (x_arr[left_mask] - x_L))
    p_corr[right_mask] = p_R * np.exp(-lambda_R * (x_arr[right_mask] - x_R))
    
    return p_corr
```

#### 2.3.4 Recommended Test Suite (Verification Method)
To verify the correctness of the tail correction and prevent future regressions, implement the following pytest suite:

```python
import numpy as np
import pytest
from scipy.stats import t as t_dist

def test_student_t_tail_pathology_correction():
    # 1. Setup mock controls with wider essential standard deviation
    mu_n, sigma_n = 0.0, 0.25
    mu_e, sigma_e = -1.0, 0.50 # sigma_e > sigma_n
    
    # Fit student-t distributions with df = 4
    # Simulate fitted densities
    f_noness = lambda x: t_dist.pdf(x, 4.0, mu_n, sigma_n)
    f_ess = lambda x: t_dist.pdf(x, 4.0, mu_e, sigma_e)
    pi_e = 0.5
    
    # Test values in far tails
    x_far_left = -10.0
    x_far_right = 10.0
    
    # 2. Verify that raw posterior is capped (showing pathology)
    pi_n = 1.0 - pi_e
    raw_p_left = (pi_e * f_ess(x_far_left)) / (pi_e * f_ess(x_far_left) + pi_n * f_noness(x_far_left))
    raw_p_right = (pi_e * f_ess(x_far_right)) / (pi_e * f_ess(x_far_right) + pi_n * f_noness(x_far_right))
    
    # Raw limits should be around (sigma_n/sigma_e)^4 = (0.25/0.50)^4 = 1/16 = 0.0625 ratio
    # Essential posterior capped at 1 / (1 + 0.0625) = 94.1%
    assert raw_p_left < 0.95
    assert raw_p_right > 0.05  # Pathological non-zero probability in the right tail
    
    # 3. Verify that corrected posterior approaches 1.0 and 0.0 in the tails
    p_corrected_left = get_corrected_posterior(x_far_left, f_noness, f_ess, pi_e, mu_e, sigma_e, mu_n, sigma_n)
    p_corrected_right = get_corrected_posterior(x_far_right, f_noness, f_ess, pi_e, mu_e, sigma_e, mu_n, sigma_n)
    
    assert p_corrected_left == pytest.approx(1.0, abs=1e-5)
    assert p_corrected_right == pytest.approx(0.0, abs=1e-5)
    
    # 4. Verify continuity at the boundary x_L and x_R
    x_L = mu_e - 3.0 * sigma_e
    x_R = mu_n + 3.0 * sigma_n
    
    p_corr_L_minus = get_corrected_posterior(x_L - 1e-6, f_noness, f_ess, pi_e, mu_e, sigma_e, mu_n, sigma_n)
    p_corr_L_plus = get_corrected_posterior(x_L + 1e-6, f_noness, f_ess, pi_e, mu_e, sigma_e, mu_n, sigma_n)
    
    assert p_corr_L_minus == pytest.approx(p_corr_L_plus, abs=1e-5)
```

---

## Critique 3: Prior Boundary Discontinuity Hazard under EM Estimation Fallbacks

The module estimates the prior probability of essentiality $\pi \in [0, 1]$ by fitting a 2-component mixture model to the population data using an Expectation-Maximization (EM) loop. The handling of boundary convergence in this algorithm introduces numerical discontinuities.

### 3.1 EM Concavity and Linear Convergence
The mixture log-likelihood is:
$$
\mathcal{L}(\pi) = \sum_{i=1}^N \ln \left[ \pi f_E(x_i) + (1-\pi) f_N(x_i) \right]
$$
The first and second derivatives with respect to $\pi$ are:
$$
\frac{\partial \mathcal{L}}{\partial \pi} = \sum_{i=1}^N \frac{f_E(x_i) - f_N(x_i)}{\pi f_E(x_i) + (1-\pi) f_N(x_i)}
$$
$$
\frac{\partial^2 \mathcal{L}}{\partial \pi^2} = -\sum_{i=1}^N \left( \frac{f_E(x_i) - f_N(x_i)}{\pi f_E(x_i) + (1-\pi) f_N(x_i)} \right)^2 \le 0
$$
Since $\frac{\partial^2 \mathcal{L}}{\partial \pi^2} < 0$ for any non-degenerate data, the log-likelihood $\mathcal{L}(\pi)$ is strictly concave over $(0, 1)$. The EM update operator:
$$
M(\pi) = \frac{1}{N} \sum_{i=1}^N \frac{\pi f_E(x_i)}{\pi f_E(x_i) + (1-\pi) f_N(x_i)}
$$
satisfies $M(\pi) - \pi = \frac{\pi(1-\pi)}{N} \frac{\partial \mathcal{L}}{\partial \pi}$. The EM algorithm is guaranteed to converge to the unique MLE $\pi^*$. However, it exhibits linear convergence:
$$
\lim_{k\to\infty} \frac{|\pi^{(k+1)} - \pi^*|}{|\pi^{(k)} - \pi^*|} = 1 - \frac{\pi^*(1-\pi^*)}{N} \mathcal{I}(\pi^*)
$$
where $\mathcal{I}(\pi^*)$ is the observed Fisher information. In the overlap region, $\mathcal{I}(\pi^*)$ is small, leading to slow convergence. 

### 3.2 The Boundary Discontinuity Hazard
The code handles boundary convergence with the following check:
```python
return pi if 0.0 < pi < 1.0 else 0.5
```
If the MLE converges to a boundary ($\hat{\pi} \to 0$ or $\hat{\pi} \to 1$), the function discards the MLE and returns $0.5$ (the equal-prior assumption).
The crossover boundary $b_0$ satisfies:
$$
\frac{f_E(b_0)}{f_N(b_0)} = \frac{1-\pi}{\pi}
$$
Consider a dataset with a weak essentiality signal where the MLE $\pi$ converges toward $0$:
- If $\pi = 10^{-10}$, the solver requires $\frac{f_E(b_0)}{f_N(b_0)} = 10^{10}$, pushing $b_0$ to the far left tail ($b_0 \approx -2.5$).
- If a minor perturbation pushes $\pi$ to exactly $0.0$ (due to machine precision or underflow), the code falls back to $\pi = 0.5$. The solver then requires $\frac{f_E(b_0)}{f_N(b_0)} = 1.0$, which instantly resets $b_0 \approx -0.5$.

A negligible change in the data causes the decision boundary $b_0$ to jump by 2.0 standard units. This violates the principle of continuity and introduces instability in downstream analyses.

### 3.3 Support Truncation Bias
The component densities are evaluated on the population and truncated:
```python
keep = (fe > 0) | (fn > 0)
fe, fn = fe[keep], fn[keep]
```
The true essential prior in the population is:
$$
\pi_{true} = \frac{N_{E, in} + N_E^{out}}{N_{total}}
$$
where $N_{E, in}$ and $N_{N, in}$ are the counts within the support $\mathcal{S}$, and $N_E^{out}$ and $N_N^{out}$ are the counts in the tails. The estimated prior $\hat{\pi}$ from the truncated population converges to:
$$
\hat{\pi} \approx \frac{N_{E, in}}{N_{E, in} + N_{N, in}} = \frac{N_{E, in}}{N_{in}}
$$
The bias is:
$$
\text{Bias}(\hat{\pi}) = \hat{\pi} - \pi_{true} = \frac{N_{E, in} N_N^{out} - N_{N, in} N_E^{out}}{N_{in} N_{total}}
$$
Because the essential controls are highly curated and uniform, they have small variance and a narrow support. The full population contains over 18,000 genes, and many essential genes are noisy/context-dependent, falling below the support of essential controls ($x < \min(\mathcal{S})$). This means $N_E^{out}$ is substantial. Positive-selection genes are rare, making $N_N^{out}$ small. Therefore:
$$
N_{E, in} N_N^{out} < N_{N, in} N_E^{out} \implies \text{Bias}(\hat{\pi}) < 0
$$
The truncation logic systematically discards the most essential genes in the population, resulting in a negative bias.

Conversely, the population genes suffer from lower sgRNA efficiency and higher measurement noise than the controls, inflating the variance of the non-essential population ($g_N$ is wider than $f_N$). This causes the left tail of the non-essential population to spill into the region where $f_E(x) > f_N(x)$, inflating the False Positive Rate ($FPR$). Because essentiality is a minority class ($\theta_E \approx 0.1$):
$$
\text{Bias}(\hat{\pi}) \approx (1-\theta_E) FPR(\hat{\pi}) - \theta_E FNR(\hat{\pi}) \approx 0.9 \cdot FPR(\hat{\pi}) - 0.1 \cdot FNR(\hat{\pi}) > 0
$$
This variance inflation drives a massive upward bias.
The mixture prior estimator is caught in a fragile tug-of-war between support truncation (negative bias) and variance mismatch (positive bias), making the estimated prior highly sensitive to cohort-specific noise.

### 3.4 Proposed Solution / Recommended Test

#### 3.4.1 Proposed Programmatic Implementation
The following is the recommended robust implementation for `_fit_mixing_weight` and its helper `_prior_mixture` in `decision_boundaries.py`:

```python
def _fit_mixing_weight(
    f_noness,
    f_ess,
    population,
    mu_non: float = 0.0,
    mu_ess: float = -1.0,
    alpha: float = 1.01,
    beta: float = 1.01,
    eps_clamping: float = 1e-6
) -> float:
    """Robust essential mixing weight prior estimation using MAP estimation and tail correction.

    Args:
        f_noness (callable): Non-essential class density function.
        f_ess (callable): Essential class density function.
        population (array-like): Population observations.
        mu_non (float): Median/mean of non-essential controls.
        mu_ess (float): Median/mean of essential controls.
        alpha (float): Beta prior shape parameter (alpha > 1.0 for regularization).
        beta (float): Beta prior scale parameter (beta > 1.0 for regularization).
        eps_clamping (float): Safety boundary clamping parameter.

    Returns:
        float: Estimated prior probability pi_E in (0, 1).
    """
    if population is None:
        return 0.5
    x = _subsample(population)
    n_total = len(x)
    if n_total < 2:
        return 0.5

    # Compute component densities
    fe = np.nan_to_num(np.asarray(f_ess(x), dtype=float), nan=0.0)
    fn = np.nan_to_num(np.asarray(f_noness(x), dtype=float), nan=0.0)

    # Classify in-support and out-of-support points
    in_support = (fe > 0.0) | (fn > 0.0)
    
    # Calculate the decision boundary midpoint for tail correction
    midpoint = (mu_non + mu_ess) / 2.0

    # Initialize pi
    pi = 0.5
    
    # EM Loop (MAP Estimation)
    for _ in range(1000):
        # 1. E-step: Compute responsibilities
        gamma = np.zeros(n_total, dtype=float)
        
        # In-support points follow mixture responsibility
        if np.any(in_support):
            num = pi * fe[in_support]
            den = num + (1.0 - pi) * fn[in_support]
            den = np.where(den > 0.0, den, 1.0)
            gamma[in_support] = num / den
        
        # Out-of-support points (Tail Correction)
        # Left tail: x_i < midpoint -> essential (gamma = 1.0)
        # Right tail: x_i >= midpoint -> non-essential (gamma = 0.0)
        out_support = ~in_support
        if np.any(out_support):
            gamma[out_support] = np.where(x[out_support] < midpoint, 1.0, 0.0)

        # 2. M-step: Update pi with Beta(alpha, beta) prior
        sum_gamma = np.sum(gamma)
        new_pi = (sum_gamma + alpha - 1.0) / (n_total + alpha + beta - 2.0)
        
        # Clamping for safety
        new_pi = min(max(new_pi, eps_clamping), 1.0 - eps_clamping)

        if abs(new_pi - pi) < 1e-9:
            pi = new_pi
            break
        pi = new_pi

    return pi
```

To support this, the caller `_prior_mixture` should be modified to pass the medians:

```python
def _prior_mixture(model: str, df_noness, df_ess, population) -> float:
    """Data-driven pi_E: fit the essential mixing weight under control-fitted class densities."""
    if population is None or len(np.asarray(df_ess)) < 2 or len(np.asarray(df_noness)) < 2:
        return 0.5
    try:
        f_n, f_e = _class_densities(model, df_noness, df_ess)
        mu_non = float(np.median(df_noness))
        mu_ess = float(np.median(df_ess))
        return _fit_mixing_weight(
            f_n, f_e, population,
            mu_non=mu_non,
            mu_ess=mu_ess,
            alpha=1.01,
            beta=1.01
        )
    except Exception as e:
        print(f"Warning: '{model}' mixture prior failed ({e}). Falling back to equal prior (0.5).")
        return 0.5
```

#### 3.4.2 Recommended Unit Tests
To verify that the robust implementation functions correctly and avoids the boundary discontinuity hazard and truncation bias, the following unit test cases should be integrated into `test_prior_and_boundary.py`:

```python
def test_prior_estimation_boundary_continuity():
    """Verify that prior estimation does not exhibit boundary jumps when pi -> 0 or 1."""
    # Create extreme non-overlapping population where MLE pi is close to 0.0
    rng = np.random.default_rng(42)
    df_ess = rng.normal(-1.0, 0.1, 500)
    df_noness = rng.normal(0.0, 0.1, 500)
    
    # Population is entirely non-essential (pi_true = 0.0)
    pop = rng.normal(0.0, 0.1, 1000)
    
    f_n, f_e = db._class_densities("gaussian", df_noness, df_ess)
    
    # Under old logic, pi would converge to 0.0 and jump to 0.5.
    # Under new MAP / clamping logic, pi should be close to epsilon, not 0.5.
    pi = db._fit_mixing_weight(
        f_n, f_e, pop,
        mu_non=np.median(df_noness),
        mu_ess=np.median(df_ess),
        alpha=1.01,
        beta=1.01,
        eps_clamping=1e-6
    )
    
    assert pi < 0.05
    assert pi >= 1e-6
    assert pi != 0.5  # Crucial: no jump to fallback 0.5!


def test_prior_estimation_tail_correction():
    """Verify that out-of-support extreme tail values are correctly accounted for."""
    # Non-overlapping small support densities
    df_ess = np.array([-1.2, -1.0, -0.8])
    df_noness = np.array([-0.2, 0.0, 0.2])
    
    # Population contains extreme values outside both supports
    # -2.0 is extreme left (essential), +2.0 is extreme right (non-essential)
    pop = np.array([-2.0, -2.0, 2.0, 2.0, 2.0])
    
    f_n, f_e = db._class_densities("kde", df_noness, df_ess)
    
    # Compute robust prior
    pi = db._fit_mixing_weight(
        f_n, f_e, pop,
        mu_non=np.median(df_noness),
        mu_ess=np.median(df_ess),
        alpha=1.01,
        beta=1.01
    )
    
    # Expected proportion of essential (left tail -2.0): 2 / 5 = 0.40
    # MAP estimate will be slightly regularized towards prior, but should be near 0.40
    assert abs(pi - 0.40) < 0.05
```

---

## Critique 4: U-Shaped Posterior Curve and Quadratic Discriminant Root-Finding Failure

When using the Gaussian model for the transition band $b_1$ and $b_2$, a fundamental mathematical property of Gaussian mixtures creates a risk of solver failure.

### 4.1 Proof of the U-Shaped Posterior
Let $\sigma_N < \sigma_E$ (which holds for DepMap controls, where $\sigma_N \approx 0.17$ and $\sigma_E \approx 0.72$). The log-likelihood ratio is:
$$
\text{LLR}(x) = \ln \frac{f_E(x)}{f_N(x)} = \ln \frac{\sigma_N}{\sigma_E} - \frac{(x-\mu_E)^2}{2\sigma_E^2} + \frac{(x-\mu_N)^2}{2\sigma_N^2}
$$
We expand this as a quadratic function of $x$:
$$
\text{LLR}(x) = a x^2 + b x + c
$$
where:
$$
a = \frac{1}{2\sigma_N^2} - \frac{1}{2\sigma_E^2}
$$
$$
b = \frac{\mu_E}{\sigma_E^2} - \frac{\mu_N}{\sigma_N^2}
$$
$$
c = \frac{\mu_N^2}{2\sigma_N^2} - \frac{\mu_E^2}{2\sigma_E^2} + \ln \frac{\sigma_N}{\sigma_E}
$$
Since $\sigma_N < \sigma_E$, the coefficient of the quadratic term $x^2$ is positive:
$$
a = \frac{1}{2\sigma_N^2} - \frac{1}{2\sigma_E^2} > 0
$$
Since $a > 0$, the quadratic function is convex. As $x \to \pm \infty$, $\text{LLR}(x) \to +\infty$.
The posterior probability of essentiality is:
$$
P(\text{essential} \mid x) = \frac{1}{1 + e^{-(\text{LLR}(x) + L)}}
$$
where $L = \ln \frac{\pi_E}{1-\pi_E}$ is the prior log-odds.
As $x \to \pm \infty$:
$$
\lim_{x \to \pm \infty} P(\text{essential} \mid x) = \frac{1}{1 + e^{-\infty}} = 1.0
$$
Because $P(\text{essential} \mid x)$ is continuous, tends to $1.0$ at both infinities, and drops close to $0$ near the non-essential mean $\mu_N$, it is U-shaped and must possess a global minimum. Setting the derivative of the LLR to zero yields:
$$
x_{\min} = \frac{\frac{\mu_N}{\sigma_N^2} - \frac{\mu_E}{\sigma_E^2}}{\frac{1}{\sigma_N^2} - \frac{1}{\sigma_E^2}}
$$

### 4.2 Numerical Proof of Root-Finding Failure
Using typical DepMap values:
$$
\mu_N = 0.0, \quad \sigma_N = 0.17, \quad \mu_E = -1.0, \quad \sigma_E = 0.72
$$
1. **Minimum Location:**
   $$
   x_{\min} = \frac{0 - (-1.0 / 0.72^2)}{1 / 0.17^2 - 1 / 0.72^2} = \frac{1.929012}{34.602076 - 1.929012} \approx 0.05904
   $$
2. **Minimum LLR:**
   $$
   \text{LLR}(x_{\min}) = \ln\left(\frac{0.17}{0.72}\right) - \frac{(0.05904 + 1.0)^2}{2(0.72)^2} + \frac{(0.05904)^2}{2(0.17)^2}
   $$
   $$
   \text{LLR}(x_{\min}) = -1.44355 - \frac{1.05904^2}{1.0368} + \frac{0.05904^2}{0.0578}
   $$
   $$
   \text{LLR}(x_{\min}) = -1.44355 - 1.08176 + 0.06031 = -2.46500
   $$
3. **Minimum Posterior under Equal Prior ($L = 0$):**
   $$
   P_{\min} = \frac{1}{1 + e^{2.46500}} \approx \frac{1}{1 + 11.7634} \approx 0.0783 \quad (7.83\%)
   $$

Under the equal prior, the posterior probability of essentiality can never fall below $7.83\%$.
If a user sets a strict tail threshold $p = 0.05$ (meaning they want the upper boundary $b_1$ where $P(\text{essential} \mid x) = 0.05$), the equation has no real roots. The quadratic discriminant:
$$
\text{disc} = b^2 - 4 a c < 0
$$
The solver fails and $b_1$ falls back to the midpoint.

### 4.3 Mitigation via Data-Driven Mixture Prior
If a data-driven mixture prior is introduced (e.g., $\pi_E = 0.14$), the prior log-odds becomes:
$$
L = \ln \frac{0.14}{0.86} \approx -1.817
$$
The new minimum posterior probability is:
$$
P_{\min} = \frac{1}{1 + e^{2.46500 + 1.817}} = \frac{1}{1 + e^{4.282}} \approx \frac{1}{1 + 72.385} \approx 0.0136 \quad (1.36\%)
$$
Since $1.36\% < 5\%$, the equation $P(\text{essential} \mid x) = 0.05$ now has real roots, preventing the negative discriminant solver failure. The mixture prior is a mathematical necessity for solver stability under strict tail thresholds.

### 4.4 Proposed Solution / Recommended Test

#### 4.4.1 Implementation Design
We recommend implementing **Mitigation 1** (Validation Checkpoint) combined with **Mitigation 3** (Dynamic Prior Adjustment) or **Mitigation 2** (Dynamic Threshold Adjustment) as a robust fallback.
Specifically, in `_band_posterior`:
1.  Compute the Gaussian parameters $\mu_N, \sigma_N, \mu_E, \sigma_E$ and prior $\pi_E$.
2.  If the model is `"gaussian"` and $a > 0$:
    *   Compute $x_{\min}$, $\text{LLR}_{\min}$, and $P_{\min}$ analytically.
    *   If $p < P_{\min}$:
        *   Log a warning message.
        *   Adjust $p$ or $\pi_E$ to ensure the discriminant remains non-negative, or cleanly fallback both boundaries to the midpoint band to prevent inconsistent hybrid bands.

Here is the precise programmatic logic to integrate into `decision_boundaries.py`:

```python
# --- Recommended modifications inside _band_posterior in decision_boundaries.py ---

# 1. Inside `_band_posterior`, resolve the model and prior first:
model = str(posterior_model).lower() if posterior_model is not None else str(posterior_likelihood).lower()
if pi_e is None:
    pi_e = _estimate_prior(posterior_prior, df_noness, df_ess, population, posterior_model=model)

p = float(posterior_tail)

# 2. Check for U-shaped posterior and discriminant failure under the Gaussian model
if model == "gaussian":
    mu_n, sigma_n = float(np.mean(df_noness)), float(np.std(df_noness, ddof=1))
    mu_e, sigma_e = float(np.mean(df_ess)), float(np.std(df_ess, ddof=1))
    
    if sigma_n > 0 and sigma_e > 0:
        a = 1.0 / (2 * sigma_n ** 2) - 1.0 / (2 * sigma_e ** 2)
        b = mu_e / sigma_e ** 2 - mu_n / sigma_n ** 2
        c_base = mu_n ** 2 / (2 * sigma_n ** 2) - mu_e ** 2 / (2 * sigma_e ** 2) + np.log(sigma_n / sigma_e)
        prior_logodds = float(np.log(pi_e / (1.0 - pi_e)))
        
        if a > 0:
            # Convex LLR parabola -> U-shaped posterior
            x_min = -b / (2 * a)
            llr_min = c_base - (b ** 2) / (4 * a)
            p_min = 1.0 / (1.0 + np.exp(-(llr_min + prior_logodds)))
            
            if p < p_min:
                import warnings
                warnings.warn(
                    f"Tail threshold p={p} is lower than the minimum possible posterior "
                    f"probability P_min={p_min:.5f} under the Gaussian model. "
                    f"Adjusting tail threshold dynamically to prevent root-finding failure.",
                    UserWarning
                )
                # Dynamic threshold adjustment with safety epsilon
                p = p_min + 1e-6
```

#### 4.4.2 Recommended Unit Tests
To verify this implementation, we recommend adding the following tests to `apps/DepMapVariablyEssential/tests/test_posterior_boundaries.py`:

```python
def test_gaussian_posterior_discriminant_failure_warning_and_adjustment():
    """Verify that when p < P_min, a warning is raised and the solver recovers a valid boundary
    instead of failing silently or returning an inconsistent midpoint hybrid."""
    # Construct controls that mimic DepMap variances (sigma_n << sigma_e)
    # This forces a high P_min under equal prior (P_min ~ 7.8%)
    rng = np.random.default_rng(42)
    df_noness = rng.normal(0.0, 0.17, 2000)
    df_ess = rng.normal(-1.0, 0.72, 2000)
    
    # Calculate boundaries with a threshold p = 0.03 < P_min
    with pytest.warns(UserWarning, match="lower than the minimum possible posterior"):
        b0, b1, b2 = calculate_boundaries(
            df_noness, df_ess,
            method="posterior",
            posterior_prior="equal",
            posterior_tail=0.03,
            posterior_model="gaussian"
        )
    
    # Verify that we got a valid, ordered posterior band instead of midpoint fallbacks
    assert np.isfinite([b0, b1, b2]).all()
    assert b2 < b0 < b1
    # b1 should sit close to the minimum posterior vertex x_min
    mu_n, sigma_n = float(np.mean(df_noness)), float(np.std(df_noness, ddof=1))
    mu_e, sigma_e = float(np.mean(df_ess)), float(np.std(df_ess, ddof=1))
    a = 1.0 / (2 * sigma_n ** 2) - 1.0 / (2 * sigma_e ** 2)
    b = mu_e / sigma_e ** 2 - mu_n / sigma_n ** 2
    x_min = -b / (2 * a)
    assert abs(b1 - x_min) < 0.05
```
