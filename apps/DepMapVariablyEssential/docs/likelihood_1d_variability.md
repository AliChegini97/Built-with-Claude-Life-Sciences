# Likelihood1D: 1D Likelihood Ratio Entropy

## Overview

The **1D Likelihood Ratio Entropy** algorithm is designed to identify genes that are variably essential across different cell lines. It achieves this by first determining the essentiality state (Essential or Non-Essential) of each gene within each individual cell line using statistical modeling. Once the binary states are determined across all cell lines, it computes the Shannon Entropy for each gene to quantify its variability.

## Rationale

Gene knockout or knockdown effects are continuous values (e.g., CERES or Chronos scores in DepMap). Simply using an arbitrary threshold to define essentiality can be sensitive to scale differences between cell lines. 

By modeling the distributions of known **Essential** and **Non-Essential** control genes within *each* cell line independently, the algorithm normalizes against cell line-specific technical noise and differences in overall screen quality. The Log-Likelihood Ratio provides a robust, data-driven way to classify each gene's score as either "Essential" (more similar to the essential controls) or "Non-Essential" (more similar to the non-essential controls). 

Finally, calculating the Shannon Entropy of these binary states across the dataset highlights genes that are essential in a subset of cell lines and non-essential in others. A gene that is universally essential (always 1) or universally non-essential (always 0) will have an entropy of 0. The maximum entropy (high variability) is reached when a gene is essential in exactly 50% of the cell lines.

## Algorithm Steps and Formulas

### 1. Control Distribution Modeling (Per Cell Line)

For a given cell line $i$, the algorithm isolates the scores of known essential control genes ($X_{e}$) and non-essential control genes ($X_{ne}$). 

It then fits a Gaussian (Normal) distribution for both sets by calculating the mean ($\mu$) and standard deviation ($\sigma$):

- **Essential Controls:**
  - $\mu_e = \text{mean}(X_{e})$
  - $\sigma_e = \text{std}(X_{e})$

- **Non-Essential Controls:**
  - $\mu_{ne} = \text{mean}(X_{ne})$
  - $\sigma_{ne} = \text{std}(X_{ne})$

*(Note: The standard deviations are constrained to a minimum of $10^{-6}$ to prevent division by zero in downstream calculations).*

### 2. Log-Likelihood Calculation

For every gene $x$ in cell line $i$, the log-probability of observing score $x$ given the essential and non-essential distributions is calculated.

The probability density function for a Gaussian is $P(x) = \frac{1}{\sigma \sqrt{2\pi}} e^{-\frac{(x - \mu)^2}{2\sigma^2}}$.
Taking the natural logarithm and dropping the constant $-\frac{1}{2}\ln(2\pi)$ (since it will cancel out in the ratio), we get:

- **Log-Probability of being Essential:**
  $$ \log P_e(x) = -\ln(\sigma_e) - \frac{(x - \mu_e)^2}{2\sigma_e^2} $$

- **Log-Probability of being Non-Essential:**
  $$ \log P_{ne}(x) = -\ln(\sigma_{ne}) - \frac{(x - \mu_{ne})^2}{2\sigma_{ne}^2} $$

### 3. Log-Likelihood Ratio (LLR) and Discretization

The Log-Likelihood Ratio ($LLR$) is used to compare which state is more probable:

$$ LLR = \log P_e(x) - \log P_{ne}(x) $$

The state of the gene in cell line $i$ is then discretized:
- If $LLR > 0$, the gene is more likely to be essential. $\text{State} = 1$
- If $LLR \le 0$, the gene is more likely to be non-essential. $\text{State} = 0$

### 4. Probability of Essentiality

After evaluating all cell lines, a binary state matrix (Genes $\times$ Cell Lines) is obtained. For each gene, the probability of being essential ($p_{ess}$) across the dataset is the mean of its states (ignoring NaNs):

$$ p_{ess} = \frac{1}{N} \sum_{i=1}^{N} \text{State}_{i} $$

where $N$ is the number of valid cell lines for that gene.

### 5. Shannon Entropy (Variability Score)

To quantify variability, the Shannon Entropy is calculated for each gene based on $p_{ess}$. To handle edge cases, $p_{ess}$ is first clipped to the range $[10^{-9}, 1 - 10^{-9}]$ to avoid taking $\log_2(0)$.

$$ H = - \left( p_{ess} \log_2(p_{ess}) + (1 - p_{ess}) \log_2(1 - p_{ess}) \right) $$

If the original $p_{ess}$ is exactly $0.0$ or $1.0$, the entropy $H$ is explicitly set to $0.0$.

The resulting entropy score serves as the metric for "variable essentiality." High entropy genes are those with fluctuating states across the cell line panel.
