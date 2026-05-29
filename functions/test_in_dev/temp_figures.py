import os

import numpy as np
import pandas as pd

from clinlib.displaying import Figure
from functions.figures.response_analysis import database_responses


def responses_vs_experts(database, options={}, **kwargs):
    followup_time = options.get('followup_time', None)
    visits = options.get('visits', None)
    metric = options.get('metric', 'Volume')

    # Experts
    df_experts = pd.read_excel(
        "C:\\Users\\Fabien Boux\\Dropbox (NHTheraguix)\\22. MRI\\NANORAD 2\\Data\\experts\\responses.xlsx")
    df_experts.insert(column='W6', loc=1, value=df_experts['W6 expert 3'])
    df_experts.insert(column='M3', loc=1, value=df_experts['M3 expert 3'])
    # df_experts.loc[~df_experts['W6 expert 3'].isna(), 'W6'] = df_experts.loc[
    #     ~df_experts['W6 expert 3'].isna(), 'W6 expert 3']
    # df_experts.loc[~df_experts['W6 expert 3'].isna(), 'M3'] = df_experts.loc[
    #     ~df_experts['M3 expert 3'].isna(), 'M3 expert 3']
    df_experts = df_experts[['Patient', 'W6', 'M3']]

    # Intern
    df_intern = df_experts.copy()
    df_intern[['W6', 'M3']] = np.nan
    dat = database_responses(database, 'Diameter', criteria='auto')
    for i in df_experts.index:
        if df_experts.loc[i, 'Patient'] in dat.index:
            df_pat = dat.loc[df_experts.loc[i, 'Patient']]
            if 'W6' in list(df_pat['Session']):
                df_intern.loc[i, 'W6'] = df_pat[df_pat['Session'] == 'W6']['Response'].values[0]
            if 'M3' in list(df_pat['Session']):
                df_intern.loc[i, 'M3'] = df_pat[df_pat['Session'] == 'M3']['Response'].values[0]

    # Just in case of missing measures
    na = df_intern.isna() | df_experts.isna()
    for c in na.columns:
        df_intern.loc[na[c], c] = np.nan
        df_experts.loc[na[c], c] = np.nan

    coherence = ((df_experts[['W6', 'M3']].values == df_intern[['W6', 'M3']].values).sum()) / (
        ~df_experts[['W6', 'M3']].isna()).values.sum()

    for label in ['PD', 'SD', 'PR', 'CR']:
        ((df_experts[['W6', 'M3']].values == df_intern[['W6', 'M3']]) & (
                    df_experts[['W6', 'M3']] == label)).values.sum()
        (df_experts[['W6', 'M3']] == label).values.sum()

    df2_experts = df_experts.copy().replace(['SD', 'PR', 'CR'], ['DC', 'DC', 'DC'])
    df2_intern = df_intern.copy().replace(['SD', 'PR', 'CR'], ['DC', 'DC', 'DC'])

    ((df2_experts[['W6', 'M3']].values == df2_intern[['W6', 'M3']].values).sum()) / (
        ~df2_experts[['W6', 'M3']].isna()).values.sum()

    figure = Figure(2, sharey=True)
    axs = figure.get_axes().reshape(-1)
    colors = figure.get_colors()
    colors_rep = [colors[i] for i in [2, 0, 1, 3]]
    barwidth = 0.75

    labels = ['CR', 'PR', 'SD', 'PD']
    visits = ['W6', 'M3']
    groups = ['Committee', 'Intern']

    for g in range(len(groups)):
        if g == 0:
            resp_g = df_experts
        else:
            resp_g = df_intern

        n_g = len(resp_g.index.unique())

        for v in range(len(visits)):
            resp = resp_g[visits[v]]

            rates = np.array([list(resp).count(i) for i in labels])
            rates = 100 * rates / n_g

            for i in range(len(labels)):
                axs[g].bar(v, rates[i], barwidth, bottom=rates[:i].sum(), color=colors_rep[i])

            axs[g].bar(v, 100 - rates.sum(), barwidth, bottom=rates.sum(), color="gray", alpha=.5)
            axs[g].bar(v, rates[:3].sum(), barwidth, linestyle='--', fill=False, linewidth=2, edgecolor='k', alpha=.8)

        axs[g].set_title(groups[g])
        axs[g].set_xticks(np.arange(len(visits)))
        axs[g].set_xticklabels(visits)
        axs[g].set_xlabel('Session')

    axs[0].set_ylabel('Rates of responses (%)')

    for i in range(1, len(labels) + 1):
        axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
    axs[-1].plot(np.nan, np.nan, linestyle='--', color='k', label="DC")

    figure.config()
    axs[-1].legend(loc='upper left', bbox_to_anchor=(1, 0.95))
    figure.save(os.path.join(database.folders['figures'], 'QA_responses.png'))
    figure.save(os.path.join(database.folders['figures'], 'QA_responses.svg'))
    figure.close()
