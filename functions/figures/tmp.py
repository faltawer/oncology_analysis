import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm
from statsmodels.stats.proportion import proportion_confint
from sklearn.linear_model import LogisticRegression

# TODO: a adapter avec ta structure mais je pense que la ligne d'après fonctionne je l'ai sorti de ton code
groups = []
resp = []
resp['ORR'] = resp['Response'].isin(['PR', 'CR'])

# Calculate ORR and exact 95% confidence interval for each group
n = dict()
orr = dict()
orr_ci = dict()

for g in groups:
    df = resp[resp['Group'] == g]
    n[g] = len(df)

    # ORR and confidence interval
    orr[g] = df['ORR'].mean()
    orr_ci[g] = proportion_confint(sum(df['ORR']), len(df), method='binom_test')

# Fisher Exact Test to compare ORR between treatment arms
contingency_table = pd.crosstab(resp['ORR'], resp['Group'])
odds_ratio, p_value = fisher_exact(contingency_table, alternative='two-sided')

# Difference in ORR with normal approximation confidence interval
def calculate_diff_ORR_CI(orr_A, orr_B, n_A, n_B):
    diff = orr_A - orr_B
    # Standard error for difference in proportions
    se = np.sqrt(orr_A * (1 - orr_A) / n_A + orr_B * (1 - orr_B) / n_B)
    # 95% confidence interval using normal approximation
    z = norm.ppf(1 - 0.05 / 2)
    ci_low = diff - z * se
    ci_high = diff + z * se
    return diff, (ci_low, ci_high)

diff, ci_diff = calculate_diff_ORR_CI(orr[groups[0]], orr[groups[1]], n[groups[0]], n[groups[1]])

