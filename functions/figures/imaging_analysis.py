import math
import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import pearsonr
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score

from clinlib.displaying import Figure

from functions.utils.utils import merge_options


def parameters_correlation(database, parameters, sessions, regr=False, fit_intercept=True, groupby=None, options={},
                           **kwargs):
    """Generate correlation plots between specified parameters using data from the database."""
    # TODO: which metastases?/ groups ?
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population=population)

    if groupby is not None:
        metadata = metadata[['Patient', 'Group', groupby]]
        subgroups = metadata[groupby].dropna().unique()

    patients = database.get_patients(population=population)

    figure = Figure((len(parameters) - 1) ** 2, nb_columns=(len(parameters) - 1))
    if len(parameters) <= 2:
        figure.set_figsize((.5, .5))
    figure.figure.set_figheight(figure.figure.get_figwidth())
    axs = figure.get_axes()
    colors = figure.get_colors(list_colors, len(patients) if groupby is None else len(subgroups))

    par = [e for l in [[(parameters[i], parameters[j])
                        for j in range(i + 1, len(parameters))] for i in range(len(parameters) - 1)] for e in l]
    ses = [e for l in [[(sessions[i], sessions[j])
                        for j in range(i + 1, len(sessions))] for i in range(len(sessions) - 1)] for e in l]

    for p, patient in enumerate(patients):
        lesion = patient.get_lesion(metric, min_size=5, max_number=np.nan)
        values = [patient.get_data(metric) for metric in parameters]

        if not lesion.empty:
            for i, _ in enumerate(par):
                param_index_0 = 0
                param_index_1 = 1

                if (not values[param_index_0].empty) & (not values[param_index_1].empty):
                    col_name_0 = next((col for col in values[param_index_0].dropna(axis=1).columns if
                                       'Mean' in col or 'Value' in col),
                                      None)
                    col_name_1 = next((col for col in values[param_index_1].dropna(axis=1).columns if
                                       'Mean' in col or 'Value' in col),
                                      None)
                    if col_name_0 is not None and col_name_1 is not None:
                        y = values[param_index_0][values[param_index_0]['Session'] == ses[i][0]][['VOI', col_name_0]]
                        y = y[[val in lesion[lesion].index for val in list(y['VOI'].values)]]

                        x = values[param_index_1][values[param_index_1]['Session'] == ses[i][1]][['VOI', col_name_1]]
                        x = x[[val in lesion[lesion].index for val in list(x['VOI'].values)]]

                        if (not x.empty) & (not y.empty):
                            if groupby is None:
                                axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].plot(
                                    x[col_name_1], y[col_name_0], '.', color=colors[p])
                            else:
                                axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].plot(
                                    x[col_name_1], y[col_name_0], '.', color=colors[list(subgroups).index(
                                        metadata[metadata['Patient'] == patients[p].id][groupby].values[0])])

    for i, _ in enumerate(par):
        axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].set_xlabel(
            "%s at %s" % (par[i][1], ses[i][1]))
        axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].set_ylabel(
            "%s at %s" % (par[i][0], ses[i][0]))

        if regr:
            x = np.concatenate(
                [l.get_xdata() for l in axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].lines])
            y = np.concatenate(
                [l.get_ydata() for l in axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].lines])

            lr = LinearRegression(fit_intercept=fit_intercept)
            lr.fit(x.reshape(-1, 1), y)
            m, b = lr.coef_[0], lr.intercept_

            min_max = np.array([min(x), max(x)])
            if fit_intercept:
                axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].plot(
                    min_max, m * min_max + b, '--k',
                    label="n= {}\ny= {:.2f} x + {:.2f} (R²= {:.2f})\nr= {:.2f} (p= {:.2f})"
                          "".format(len(x), m, b, r2_score(y, m * x + b), pearsonr(x, y)[0], pearsonr(x, y)[1]))
            else:
                axs[i // (len(parameters) - 1), i % (len(parameters) - 1)].plot(
                    min_max, m * min_max + b, '--k',
                    label="n= {}\ny= {:.2f} x (R²= {:.2f})\nr= {:.2f} (p= {:.2f})"
                          "".format(len(x), m, r2_score(y, m * x + b), pearsonr(x, y)[0], pearsonr(x, y)[1]))

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Parameters_correlation.png'))
        figure.save(os.path.join(database.folders['figures'], 'Parameters_correlation.svg'))

    return figure


def dose_effect_plot(database, visit=None, trendline=None, min_size=0, options={}, **kwargs):
    """Return the graph "Dose effect" from responses and concentration"""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    patients = database.get_patients(population)

    figure = Figure(1)
    colors = figure.get_colors(list_colors, 10)
    ax = figure.get_axes()[0, 0]

    data = pd.DataFrame([], columns=['responses', 'concentrations'])

    unit, c = '?', 0
    for p, patient in enumerate(patients):
        concentration = patient.get_data("Cnew")
        D = patient.get_data(metric)

        if (not D.empty) & (not concentration.empty) & (visit in D['Session'].values):
            response = D[D['Session'] == visit]['Value'].values / D[D['Session'] == "Baseline"]['Value'].values

            response = response[D[D['Session'] == "Baseline"]['Value'].values >= min_size]
            concentration = concentration[D[D['Session'] == "Baseline"]['Value'].values >= min_size]

            ax.scatter(concentration['Mean'], response, s=concentration['Volume'] ** .5, color=colors[c], alpha=.75)

            data = pd.concat(
                (data, pd.DataFrame({'responses': response, 'concentrations': concentration['Mean'].values})))

            if c == 0:
                unit = concentration['Unit'].values[0]
            c += 1

    ax.set_xlabel('Concentration (%s)' % unit)
    ax.set_ylabel('Relative diameter\n%s / Baseline' % visit)

    if trendline is not None:
        data = data[~(data == np.inf).any(axis=1)].dropna()
        data = data[~(data == 0).any(axis=1)].dropna()

        if trendline == 'linear':
            model = np.poly1d(np.polyfit(data['concentrations'].values, data['responses'].values, 1))
            corr = stats.pearsonr(data['responses'], data['concentrations'])
        elif trendline == 'quadratic':
            model = np.poly1d(np.polyfit(data['concentrations'], data['responses'], 2))
            corr = stats.spearmanr(data['responses'], data['concentrations'])

        z = [data['concentrations'].min(), data['concentrations'].max()]
        ax.plot(np.nan, np.nan, color='black',
                label='Correlation: r= {:.2f}, pval< 1e{:d}'.format(corr.correlation,
                                                                    math.ceil(math.log(corr.pvalue, 10))))
        ax.plot(z, model(z), linestyle='--', color='black',
                label='Trendline (R²= {:.2f})'.format(r2_score(data['responses'], model(data['concentrations']))))

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Dose_effect.png'))
        figure.save(os.path.join(database.folders['figures'], 'Dose_effect.svg'))


import statsmodels.api as sm
import statsmodels.formula.api as smf


# def responses_lesion_scale(database, options, visit='W6', **kwargs):
#     (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
#      stat_analysis, list_colors) = merge_options(options, **kwargs)
#
#     min_size = 10
#
#     responses = database.get_patients_data(label_map=metric, population=population)
#     v0 = responses[responses['Session'] == 'Baseline'].set_index(['Patient', 'VOI'])
#
#     v1 = responses[responses['Session'] == visit]
#     v1['patient_id'] = v1['Patient']
#     v1 = v1.set_index(['Patient', 'VOI'])
#     v1['baseline_size'] = v0['Value']
#
#     for idx in v0.index:
#         if idx in v1.index:
#             if v0.loc[idx, 'Value'] >= min_size:
#                 v1.loc[idx, 'Value'] = 100 * (v1.loc[idx, 'Value'] - v0.loc[idx, 'Value']) / v0.loc[idx, 'Value']
#             else:
#                 v1.loc[idx, 'Value'] = np.nan
#
#     # Convert in responses
#     v1.loc[~v1['Value'].isna(), 'Response'] = 'SD'
#     v1.loc[v1['Value'] > 20, 'Response'] = 'PD'
#     v1.loc[v1['Value'] <= -30, 'Response'] = 'PR'
#     v1.loc[v1['Value'] <= -100, 'Response'] = 'CR'
#
#     v1['response_control'] = (v1['Response'] != 'PD').astype(int)
#     v1['response_response'] = ((v1['Response'] == 'CR') | (v1['Response'] == 'PR')).astype(int)
#     v1 = v1.loc[~v1['Value'].isna()]
#
#     # Initialize the figure and axes
#     figure = Figure(1)
#     ax = figure.get_axes()[0, 0]
#     colors = figure.get_colors(list_colors)
#
#     # Counts
#     counts = pd.DataFrame([], columns=['CR', 'PR', 'SD', 'PD', ' ', 'DC', 'DR'])
#     for g in groups:
#         tot = len(v1.loc[v1['Group'] == g])
#
#         for rep in ['CR', 'PR', 'SD', 'PD']:
#             counts.loc[g, rep] = (v1.loc[v1['Group'] == g, 'Response'] == rep).sum() / tot
#
#         counts.loc[g, ' '] = 0
#         counts.loc[g, 'DC'] = v1.loc[v1['Group'] == g, 'response_control'].sum() / tot
#         counts.loc[g, 'DR'] = v1.loc[v1['Group'] == g, 'response_response'].sum() / tot
#     counts = counts * 100
#
#     # Plot
#     width = 0.4
#     for c in range(len(counts.columns)):
#         ax.bar(c - width / 2, counts.loc[groups[0], counts.columns[c]], width=width, color=colors[0], alpha=0.7)
#         ax.bar(c + width / 2, counts.loc[groups[1], counts.columns[c]], width=width, color=colors[1], alpha=0.7)
#
#     x_labels = list(counts.columns)
#     x_ticks = range(len(x_labels))
#
#     ax.set_xticks(x_ticks)  # Set the tick positions
#     ax.set_xticklabels(x_labels)  # Set the tick labels
#
#     ax.legend([groups[0], groups[1]])
#     figure.config()
#
#     # Statistical analyses
#     # model = smf.gee("response_control ~ Group",  # + baseline_size",
#     #                 data=v1, groups=v1["patient_id"], family=sm.families.Binomial())
#     # result = model.fit()
#     # print(result.summary())
#     results_list = []
#     results_list_res = []
#     model = smf.gee("response_control ~ Group",  # + baseline_size",
#                     data=v1, groups=v1["patient_id"], family=sm.families.Binomial())
#     result = model.fit()
#
#     model_res = smf.gee("response_response ~ Group",  # + baseline_size",
#                         data=v1, groups=v1["patient_id"], family=sm.families.Binomial())
#     result_res = model_res.fit()
#
#     # print(result.summary())
#
#     # Save
#     if save_figure:
#         figure.save(os.path.join(database.folders['figures'], 'responses_lesion_scale.png'))
#         figure.save(os.path.join(database.folders['figures'], 'responses_lesion_scale.svg'))
#     # return figure
#
#     # NEW VERSION WITH TIME: Extend with time
#     responses = database.get_patients_data(label_map=metric, population=population)
#     responses['patient_id'] = responses['Patient']
#     responses['metastasis_id'] = responses['VOI']
#     responses = responses.set_index(['Patient', 'VOI'])
#
#     visits = ['Baseline', 'W6', 'M3', 'M6', 'M9', 'M12']
#     v0 = responses[responses['Session'] == 'Baseline']
#     responses = responses[responses['Session'].isin(visits)]
#
#     for visit in visits:
#         responses.loc[responses['Session'] == visit, 'baseline_size'] = v0['Value']
#
#         v1 = responses[responses['Session'] == visit]
#         for idx in v0.index:
#             if idx in v1.index:
#                 if v0.loc[idx, 'Value'] >= min_size:
#                     # v1.loc[idx, 'Value'] = 100 * (v1.loc[idx, 'Value'] - v0.loc[idx, 'Value']) / v0.loc[idx, 'Value']
#                     v1.loc[idx, 'Value'] = 100 * v1.loc[idx, 'Value']
#                 else:
#                     v1.loc[idx, 'Value'] = np.nan
#
#         responses.loc[responses['Session'] == visit, 'Value'] = v1
#
#     # Fit the GLMM model for continuous size response
#     df = responses[['Value', 'Group', 'Session', 'patient_id', 'metastasis_id']].dropna(subset=['Value'])
#     df['Value'] = df['Value'].astype('int')
#     df['Group'] = df['Group'].astype('category')
#     df['Session'] = df['Session'].astype('category')
#     df['Session'].cat.reorder_categories(['Baseline', 'W6', 'M3', 'M6', 'M9', 'M12'], ordered=True, inplace=True)
#     df['patient_id'] = df['patient_id'].astype('category')
#     df['metastasis_id'] = df['metastasis_id'].astype('category')
#
#     model = smf.mixedlm("Value ~ Group * C(Session, Treatment('Baseline'))",
#                         data=df, groups=df['patient_id'], re_formula="~metastasis_id")
#     result = model.fit(method='lbfgs')
#     print(result.summary())
#     return  figure

def responses_lesion_scale(database, options, visit, **kwargs):
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    min_size = 10

    responses = database.get_patients_data(label_map=metric, population=population)
    v0 = responses[responses['Session'] == 'Baseline'].set_index(['Patient', 'VOI'])

    v1 = responses[responses['Session'] == visit]
    v1['patient_id'] = v1['Patient']
    v1 = v1.set_index(['Patient', 'VOI'])
    v1['baseline_size'] = v0['Value']

    for idx in v0.index:
        if idx in v1.index:
            if v0.loc[idx, 'Value'] >= min_size:
                v1.loc[idx, 'Value'] = 100 * (v1.loc[idx, 'Value'] - v0.loc[idx, 'Value']) / v0.loc[idx, 'Value']
            else:
                v1.loc[idx, 'Value'] = np.nan

    # Convert in responses
    v1.loc[~v1['Value'].isna(), 'Response'] = 'SD'
    v1.loc[v1['Value'] > 20, 'Response'] = 'PD'
    v1.loc[v1['Value'] <= -30, 'Response'] = 'PR'
    v1.loc[v1['Value'] <= -100, 'Response'] = 'CR'

    v1['response_control'] = (v1['Response'] != 'PD').astype(int)
    v1['response_response'] = ((v1['Response'] == 'CR') | (v1['Response'] == 'PR')).astype(int)
    v1 = v1.loc[~v1['Value'].isna()]

    # Initialize the figure and axes
    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)

    # Counts
    counts = pd.DataFrame([], columns=['CR', 'PR', 'SD', 'PD', ' ', 'DC', 'DR'])
    for g in groups:
        tot = len(v1.loc[v1['Group'] == g])

        for rep in ['CR', 'PR', 'SD', 'PD']:
            counts.loc[g, rep] = (v1.loc[v1['Group'] == g, 'Response'] == rep).sum() / tot

        counts.loc[g, ' '] = 0
        counts.loc[g, 'DC'] = v1.loc[v1['Group'] == g, 'response_control'].sum() / tot
        counts.loc[g, 'DR'] = v1.loc[v1['Group'] == g, 'response_response'].sum() / tot
    counts = counts * 100

    # Plot
    width = 0.4
    for c in range(len(counts.columns)):
        ax.bar(c - width / 2, counts.loc[groups[0], counts.columns[c]], width=width, color=colors[0])
        ax.bar(c + width / 2, counts.loc[groups[1], counts.columns[c]], width=width, color=colors[1])

    ax.set_xticklabels([''] + list(counts.columns) + [''])
    ax.legend([groups[0], groups[1]])
    figure.config()

    # Statistical analyses
    model = smf.gee("response_control ~ Group",  # + baseline_size",
                    data=v1, groups=v1["patient_id"], family=sm.families.Binomial())
    result = model.fit()
    # print(result.summary())

    model = smf.gee("response_response ~ Group",  # + baseline_size",
                    data=v1, groups=v1["patient_id"], family=sm.families.Binomial())
    result = model.fit()
    # print(result.summary())

    # Save
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'responses_lesion_scale.png'))
        figure.save(os.path.join(database.folders['figures'], 'responses_lesion_scale.svg'))
    # return figure

    # NEW VERSION WITH TIME: Extend with time
    responses = database.get_patients_data(label_map=metric, population=population)
    responses['patient_id'] = responses['Patient']
    responses['metastasis_id'] = responses['VOI']
    responses = responses.set_index(['Patient', 'VOI'])

    visits = ['Baseline', 'W6', 'M3', 'M6', 'M9', 'M12']
    v0 = responses[responses['Session'] == 'Baseline']
    responses = responses[responses['Session'].isin(visits)]

    for visit in visits:
        responses.loc[responses['Session'] == visit, 'baseline_size'] = v0['Value']

        v1 = responses[responses['Session'] == visit]
        for idx in v1.index:
            if idx in v0.index:
                if v0.loc[idx, 'Value'] >= min_size:
                    v1.loc[idx, 'Value'] = 100 * (v1.loc[idx, 'Value'] - v0.loc[idx, 'Value']) / v0.loc[idx, 'Value']

                    if v1.loc[idx, 'Value'] >= 20:
                        v1.loc[idx, 'Response'] = 'PD'
                    elif v1.loc[idx, 'Value'] <= 100:
                        v1.loc[idx, 'Response'] = 'CR'
                    elif v1.loc[idx, 'Value'] <= 30:
                        v1.loc[idx, 'Response'] = 'PR'
                    else:
                        v1.loc[idx, 'Response'] = 'SD'

                else:
                    v1.loc[idx, ['Value', 'Response']] = np.nan
            else:
                v1.loc[idx, ['Value', 'Response']] = np.nan

        responses.loc[responses['Session'] == visit, 'Value'] = v1
        responses.loc[responses['Session'] == visit, 'Response'] = v1

    # Fit the GLMM model for continuous size response
    df = responses[['Group', 'Session', 'patient_id', 'metastasis_id', 'Value', 'Response']].dropna(subset=['Value'])
    df['Resp_bin'] = df['Response'].replace(['PD', 'SD', 'PR', 'CR'], ['0', '0', '1', '1']).astype('int')
    # df['Resp_bin'] = df['Resp_bin'].astype('float32')
    df['Response'] = df['Response'].astype('category')
    df['Group'] = df['Group'].astype('category')
    df['Group'].cat.reorder_categories(groups, ordered=True, inplace=True)
    df['Session'] = df['Session'].astype('category')
    df['Session'].cat.reorder_categories(visits, ordered=True, inplace=True)
    df['patient_id'] = df['patient_id'].astype('category')
    df['metastasis_id'] = df['metastasis_id'].astype('category')

    df2 = df[df['Session'] == 'W6'].copy()[['Group', 'patient_id', 'metastasis_id', 'Resp_bin']]
    # df2 = df2.groupby('Patient', group_keys=False).apply(lambda x: x.sample(n=1, random_state=42))
    df2 = df2.groupby("patient_id").head(10)

    model_2_modal = smf.mixedlm("Resp_bin ~ Group", data=df2, groups="patient_id", re_formula="~metastasis_id")
    result_2_modal = model_2_modal.fit()
    print(result_2_modal.summary())