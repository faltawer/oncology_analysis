from math import ceil, sqrt, erf

import numpy as np
from lifelines import KaplanMeierFitter, CoxPHFitter
from scipy import stats
import seaborn as sns
import pandas as pd


def sample_size_calculation(df, alpha=.05, power=.8, ratio=1, criteria='mST'):
    # from: https://www.statsdirect.com/help/sample_size/survival.htm
    # ref: Dupont WD. Power and sample size calculations. Controlled Clinical Trials 1990;11:116-128.

    ctl = df['Group'] == 0
    exp = df['Group'] == 1

    if criteria == 'HR':
        cph = CoxPHFitter()
        cph.fit(df[['Group', 'Time', 'Event']], duration_col='Time', event_col='Event')

    kmf_ctl = KaplanMeierFitter(alpha=alpha)
    kmf_ctl.fit(df['Time'][ctl], df['Event'][ctl])

    kmf_exp = KaplanMeierFitter(alpha=alpha)
    kmf_exp.fit(df['Time'][exp], df['Event'][exp])

    # POWER: probability of detecting a real effect.
    # ALPHA: probability of detecting a false effect (two sided: double this if you need one sided).
    # A: accrual time during which subjects are recruited to the study.
    # F: additional follow-up time after the end of recruitment.
    # *: input either (C and r) or (C and E), where r=E/C.
    # C: median survival time for control group.
    # E: median survival time for experimental group.
    # r: hazard ratio or ratio of median survival times.
    # M: number of controls per experimental subject.

    A = 12 * 3
    F = 12
    C = kmf_ctl.median_survival_time_
    E = kmf_exp.median_survival_time_
    if criteria == 'HR':
        r = cph.hazard_ratios_.values[0]
    else:
        r = E / C  # cph.hazard_ratios_.values[0]
    M = ratio

    z_a = stats.norm.ppf(1 - alpha / 2)
    z_b = stats.norm.ppf(power)

    m = (C + E) / 2
    p_a = 1 - np.exp(-np.log(2) * A / m) / (np.log(2) * A / m)
    p = 1 - p_a * np.exp(-np.log(2) * F / m)
    n = (z_a + z_b) ** 2 * (((1 + 1 / m) / p) / (np.log(r) ** 2))

    return ceil(n)


def predictive_probability(df, n_final, alpha=.05):
    # from: https://www.statsdirect.com/help/sample_size/survival.htm
    # ref: Dupont WD. Power and sample size calculations. Controlled Clinical Trials 1990;11:116-128.

    followup_time = df['Time'].max()

    ctl = df['Group'] == 0
    exp = df['Group'] == 1

    kmf_ctl = KaplanMeierFitter(alpha=alpha)
    kmf_ctl.fit(df['Time'][ctl], df['Event'][ctl])

    kmf_exp = KaplanMeierFitter(alpha=alpha)
    kmf_exp.fit(df['Time'][exp], df['Event'][exp])

    cph = CoxPHFitter()
    cph.fit(df[['Group', 'Time', 'Event']], duration_col='Time', event_col='Event')
    # cph.print_summary()

    # Extract parameters
    n = len(df)
    events = df['Event'].sum()
    p_ctl = 1 - kmf_ctl.predict(followup_time)
    p_exp = 1 - kmf_exp.predict(followup_time)

    se = cph.standard_errors_
    lnHR = cph.params_[0]

    def phi(x, m, sd):
        return (1.0 + erf((x - m) / (sd * sqrt(2.0)))) / 2.0

    def phi_HR(n_n=0, x=0):
        n_events = round(n_n * (p_ctl + p_exp) / 2)
        if n_events > 0:
            sd = se * sqrt(events) * sqrt((1 / events) + (1 / n_events))
        else:
            sd = se

        # Cumulative distribution function for the standard normal distribution
        return phi(x, lnHR, sd)

    return phi_HR(n_final - n, x=0)


def power_probability(df, n_final, alpha=.05, condition='PPoS', ratio=1, success='trial', Dmin=0.8):
    # from: https://arxiv.org/pdf/2102.13550.pdf

    followup_time = df['Time'].max()

    ctl = df['Group'] == 0
    exp = df['Group'] == 1

    kmf_ctl = KaplanMeierFitter(alpha=alpha)
    kmf_ctl.fit(df['Time'][ctl], df['Event'][ctl])

    kmf_exp = KaplanMeierFitter(alpha=alpha)
    kmf_exp.fit(df['Time'][exp], df['Event'][exp])

    cph = CoxPHFitter()
    cph.fit(df[['Group', 'Time', 'Event']], duration_col='Time', event_col='Event')
    # cph.print_summary()

    # Extract parameters
    n = len(df)
    d = df['Event'].sum()
    p_ctl = 1 - kmf_ctl.predict(followup_time)
    p_exp = 1 - kmf_exp.predict(followup_time)
    D = round((n_final - n) * (p_ctl + p_exp) / 2) + d

    delta_d = cph.hazard_ratios_[0]
    Delta_1 = 1

    if (type(Dmin) is list) & (success == 'clinical'):
        r = sqrt((ratio + 1) ** 2 / ratio)
        k = 2 / sqrt(d)  # equivalent to cph.standard_errors_
        y = [- np.log(i) / k for i in Dmin]

        Delta_0 = delta_d
        sigma_0 = 2 / sqrt(d)

        if condition == 'CP':
            return [stats.norm.cdf(1 / r * (sqrt(D) * np.log(Delta_1 / delta_d) - r * i) * sqrt(D / (D - d)))
                    for i in y]
        elif condition == 'PPoS':
            return [stats.norm.cdf(1 / r * (sqrt(D) * np.log(Delta_1 / delta_d) - r * i) * sqrt(d / (D - d)))
                    for i in y]
        else:
            return [stats.norm.cdf((sqrt(D) * np.log(Delta_1 / Delta_0) - r * i) / sqrt(D * sigma_0 ** 2 + r ** 2))
                    for i in y]

    else:
        r = sqrt((ratio + 1) ** 2 / ratio)
        if success == 'trial':
            # for details, see: https://eclass.uoa.gr/modules/document/file.php/MATH301/PracticalSession3/LanDeMets.pdf
            y = stats.norm.ppf(1 - alpha, loc=0, scale=1)
        elif success == 'clinical':
            k = 2 / sqrt(d)  # equivalent to cph.standard_errors_
            y = - np.log(Dmin) / k

        Delta_0 = delta_d
        sigma_0 = 2 / sqrt(d)

        if condition == 'CP':
            return stats.norm.cdf(1 / r * (sqrt(D) * np.log(Delta_1 / delta_d) - r * y) * sqrt(D / (D - d)))
        elif condition == 'PPoS':
            return stats.norm.cdf(1 / r * (sqrt(D) * np.log(Delta_1 / delta_d) - r * y) * sqrt(d / (D - d)))
        else:
            return stats.norm.cdf((sqrt(D) * np.log(Delta_1 / Delta_0) - r * y) / sqrt(D * sigma_0 ** 2 + r ** 2))


def correlation_matrix(data, fig, alpha=0.05):
    ax = fig.get_axes()[0, 0]

    params = data.columns
    C = np.ndarray(shape=(len(params), len(params)), dtype=float)
    P = np.ndarray(shape=(len(params), len(params)), dtype=float)
    CC = np.ndarray(shape=(len(params), len(params)), dtype=bool)
    for i in range(len(params)):
        for j in range(len(params)):
            if i != j:
                C[i, j], P[i, j] = stats.chi2_contingency(
                    pd.crosstab(index=data[params[i]], columns=data[params[j]]))[:2]
                if P[i, j] > alpha:
                    CC[i, j] = False
                else:
                    CC[i, j] = True  # str(C[i, j])
            else:
                C[i, j], P[i, j] = np.nan, np.nan

    sns.heatmap(P, ax=ax, annot=CC, annot_kws={"size": 10}, cbar_kws={"label": "p-value"})
    ax.set_xticks(np.arange(0.5, len(params), 1))
    ax.set_xticklabels(params, rotation=30, fontdict={"horizontalalignment": "right"})
    ax.set_yticks(np.arange(0.5, len(params), 1))
    ax.set_yticklabels(params, rotation=0)

    fig.config()
    ax.set_aspect("equal", adjustable="box")
    ax.grid(False)
    return fig
