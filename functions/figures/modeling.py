import math
import os
import random
from datetime import datetime

import numpy as np
import pandas as pd
import scipy as sp
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.metrics import r2_score

from clinlib.displaying import Figure
from functions.utils.utils import merge_options


def growth_model_exp(t, K):
    # Exponential tumor growth model
    return np.exp(K * t)


def growth_model_gompertz(t, A):
    # Gompertz tumor growth model (simplified with ratio a/b = 10)
    B = A / 10
    return np.exp(A / B * (1 - np.exp(-B * t)))


def growth_model_logistic():
    # TODO: Logistic tumor growth model
    return


def survival_model_lq(a, b, D):
    # Survival linear-quadratic (LQ) model
    return np.exp(-a * D - b * D ** 2)


# FUNCTIONS
def model_response(database, options={}, **kwargs):
    followup_time = kwargs.get("followup_time", options.get("followup_time", None))
    visits = kwargs.get("visits", options.get("visits", None))
    metric = kwargs.get("metric", options.get("metric", "Volume"))
    criteria = kwargs.get("criteria", options.get("criteria", "auto"))
    cutoff_date = kwargs.get("cutoff_date", options.get("cutoff_date", datetime.now().strftime("%d/%m/%Y")))
    groups = kwargs.get("groups", options.get("groups", None))
    adjust_pfs = kwargs.get("adjust_pfs", options.get("adjust_pfs", False))
    population = kwargs.get("population", options.get("population", None))
    save_figure = options.get("save_figure", True)

    metadata = database.get_metadata(population)

    if groups is None:
        groups = sorted(list(metadata['Group'].dropna().unique()))

    nb_col = 6
    figure = Figure(5 * nb_col, nb_columns=nb_col, sharex=True)
    axs = figure.get_axes()
    colors = figure.get_colors()
    figure.set_figsize((2, 1))

    # Define a model
    def tumor_evolution_model(t, L, R, k):
        V1 = np.exp(L * t - R)
        V2 = (1 - np.exp(-R)) * np.exp(-k * t)
        return V1 + V2  # * V0

    fit_parameters = {}
    c = 0
    patients = database.get_patients(metadata['Patient'])
    for p, patient in enumerate(patients):
        volume = patient.get_data(metric)
        lesion = patient.get_lesion(metric, min_size=5, max_number=np.inf)

        flag = False
        if (not lesion.empty) & (not volume.empty):
            volume = volume.dropna(subset='Value')

            val_pat = pd.DataFrame([], columns=['L', 'R', 'k', 'R²'], index=lesion[lesion].index)
            for bm in list(lesion[lesion].index):
                t = volume.loc[volume['VOI'] == bm, 'Time'].values
                v = volume.loc[volume['VOI'] == bm, 'Value'].values

                v = v[(t < 1) | (t > 30)]
                t = t[(t < 1) | (t > 30)]

                if len(t) > 3:
                    opt_parms, parm_cov = sp.optimize.curve_fit(tumor_evolution_model,
                                                                t, v / v[0],
                                                                bounds=([0, 0, 0], [0.05, 100, 0.1]),
                                                                p0=[0.002, 0.03 * 30, 0.01],
                                                                method='trf', maxfev=20000)

                    L, R, k = opt_parms
                    R2 = r2_score(v / v[0], tumor_evolution_model(t, L, R, k))

                    val_pat.loc[bm] = L, R, k, R2

                    if c < np.prod(axs.shape):
                        axs[c // nb_col, c % nb_col].scatter(t, v / v[0])

                        tsim = np.arange(t.min(), t.max())
                        vsim = tumor_evolution_model(tsim, L, R, k)
                        # axs[c // nb_col, c % nb_col].plot(tsim, vsim, alpha=0.5, label="{}: R²= {:.2f}".format(bm, R2))
                        axs[c // nb_col, c % nb_col].plot(tsim, vsim, alpha=0.5)

                        axs[c // nb_col, c % nb_col].set_title(patients[p].id)

                    flag = True

            if flag:
                c += 1
                fit_parameters[patients[p].id] = val_pat

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Modeling2.png'))
        figure.save(os.path.join(database.folders['figures'], 'Modeling2.svg'))
    figure1 = figure
    figure.close()

    l_patients = list(fit_parameters.keys())
    pat_group = [''] * len(l_patients)
    for p, l_patient in enumerate(l_patients):
        fit_parameters[p] = fit_parameters[l_patient][fit_parameters[l_patient]['R²'] > .95]
        pat_group[p] = metadata.loc[metadata['Patient'] == l_patient, 'Group'].values[0]

    pat_group = list(map(lambda x: x.replace('WBRT', 'W').replace('AGuIX', 'A'), pat_group))

    figure = Figure(3, nb_columns=1)
    axs = figure.get_axes().reshape(-1)

    # patients = list(fit_parameters.keys())
    # for p in range(len(patients)):
    axs[0].boxplot(x=[fit_parameters[p]['L'].values for p in l_patients], labels=pat_group,
                   patch_artist=True, boxprops=dict(facecolor="lightblue"), showfliers=False)
    axs[1].boxplot(x=[fit_parameters[p]['R'].values for p in l_patients], labels=pat_group,
                   patch_artist=True, boxprops=dict(facecolor="lightblue"), showfliers=False)
    axs[2].boxplot(x=[fit_parameters[p]['k'].values for p in l_patients], labels=pat_group,
                   patch_artist=True, boxprops=dict(facecolor="lightblue"), showfliers=False)

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Modeling.png'))
        figure.save(os.path.join(database.folders['figures'], 'Modeling.svg'))
    return figure1, figure


def radiosensitizing_effect_modeling(database, visit_treatment='Baseline', biomarker='Concentration',
                                     trendline=None, min_size=0, plot_mode='multiple', options={}, **kwargs):
    """
       This function models the radiosensitizing effect based on the provided database and parameters.

       Parameters:
       database (obj): The database object containing patient data.
       visit_treatment (str, optional): The visit treatment. Defaults to 'Baseline'.
       biomarker (str, optional): The biomarker to consider. Defaults to 'Concentration'.
       min_size = 25mm
       trendline (str, optional): The trendline to use in the model. Defaults to None.
       options (dict, optional): Additional options. Defaults to {}.
       **kwargs: Additional keyword arguments.

       Returns:
       figure (obj): The figure object containing the plots.
       """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    # Get patients and metadata from the database
    patients = database.get_patients(population=population)
    metadata = database.get_metadata(population=population)

    # If groups are not provided, use the unique groups in the metadata
    if groups is None:
        groups = sorted(list(metadata['Group'].dropna().unique()))

    if plot_mode == 'multiple':
        # Create a figure with len(groups) subplots
        figure = Figure(len(groups), nb_columns=1, sharex=True, sharey=True)
        axs = figure.get_axes().reshape(-1)
    else:
        # Create a single figure
        figure = Figure(1, nb_columns=1, sharex=True, sharey=True)
        ax = figure.get_axes()[0, 0]

    colors = figure.get_colors()

    # Data collection for all groups
    all_data = pd.DataFrame([], columns=['responses', 'concentrations', 'patients', 'group'])
    if biomarker=="Cnew":
        delta=1000
    else:
        delta=1
    # Iterate over each visit and group
    for visit in visits:
        for g, group in enumerate(groups):
            if plot_mode == 'multiple':
                ax = axs[g]

            data = pd.DataFrame([], columns=['responses', 'concentrations', 'patients'])

            unit, count_patient, count_lesions = '?', 0, 0
            metadata_filter = metadata[metadata['Group'] == group]

            # Iterate over each patient
            for p, patient in enumerate(patients):
                if not metadata_filter[metadata_filter['Patient'] == patient.id].empty:
                    concentration = patients[p].get_data(biomarker)
                    volume = patients[p].get_data(metric)

                    if (not volume.empty) & (not concentration.empty):
                        # Remove the Norm
                        concentration = concentration[concentration['VOI'] != 'Norm']
                        if (visit in volume['Session'].values) & (visit_treatment in concentration['Session'].values):
                            concentration = concentration[concentration['Session'] == visit_treatment]
                            # Filter the VOI for the next visits (if new meta appears)
                            VOI_baseline = concentration['VOI'].values
                            volume = volume[volume['VOI'].isin(VOI_baseline)]

                            # Volume at baseline
                            volume_baseline = volume[volume['Session'] == "Baseline"]

                            v0 = volume_baseline['Value'].values
                            response = volume[volume['Session'] == visit]['Value'].values / v0

                            v0 = v0[volume_baseline['Value'].values >= min_size]
                            response = response[volume_baseline['Value'].values >= min_size]

                            concentration = concentration[volume_baseline['Value'].values >= min_size]

                            # Reset index and convert to numpy array
                            concentration_mean = concentration['Mean'].reset_index(drop=True).values
                            v0 = np.array(v0, dtype=float)

                            ax.scatter(concentration_mean*delta, response, s=(v0 ** .5) * 4,
                                       color=colors[p], alpha=.75, label="")

                            # Add data to the DataFrame
                            data = pd.concat((data, pd.DataFrame(
                                {'responses': response, 'concentrations': concentration['Mean'].values,
                                 'v0': v0 ** .5, 'patients': [patients[p].id] * len(response)})))

                            if count_patient == 0 or unit is None:
                                unit = concentration['Unit'].iloc[0]
                            count_patient += 1
                            count_lesions += len(v0)

            all_data = pd.concat((all_data, data.assign(group=group)))

            if plot_mode == 'multiple':
                ax.set_title(f'{count_patient} patients in {group} arm / {count_lesions} lesions')

                if biomarker == "Cnew":
                    ax.set_xlabel(f'{biomarker} (μm)')
                else:
                    ax.set_xlabel(f'{biomarker} ({unit})')
                ax.set_ylabel(f'Relative size\n{visit} / Baseline')

                data = data[~(data == np.inf).any(axis=1)].dropna()
                data = data[~(data == 0).any(axis=1)].dropna()
                # Ensure 'concentrations' and 'responses' are numeric
                # Ensure 'concentrations' and 'responses' are numeric
                all_data['concentrations'] = pd.to_numeric(all_data['concentrations'], errors='coerce')
                all_data['responses'] = pd.to_numeric(all_data['responses'], errors='coerce')

                # Drop rows with NaN values
                all_data = all_data.dropna(subset=['concentrations', 'responses'])

                # Check for unique values in patients column

                # If trendline is not None and data is not empty, fit a model
                if (trendline is not None) & (not data.empty):
                    if trendline == 'quadratic':
                        model = np.poly1d(np.polyfit(data['concentrations'], data['responses'], 2))
                        s, corr = 'Spearman', stats.spearmanr(data['responses'], data['concentrations'])
                    else:  # 'linear'
                        model = np.poly1d(np.polyfit(data['concentrations'].values, data['responses'].values, 1))
                        s, corr = 'Pearson', stats.pearsonr(data['responses'], data['concentrations'])

                    ax.plot(np.nan, np.nan, color='black',
                            label="{}'s corr = {:.2f}, pval < 1e{:d}".format(s, corr.correlation,
                                                                             math.ceil(math.log(corr.pvalue, 10))))

                    model = smf.mixedlm("responses ~ concentrations", data=data, groups=data["patients"]).fit()
                    summary = model.summary()
                    p_value = float(summary.tables[1]['P>|z|']['concentrations'])
                    ax.plot(np.nan, np.nan, linestyle='--', color='black',
                            label='Mixed LM = {}, pval < 1e{:d}'.format(
                                summary.tables[1]['Coef.']['concentrations'],
                                (math.ceil(math.log(p_value, 10)) if p_value > 0 else -2)))

                    import statsmodels.api as sm
                    model = sm.OLS(data['responses'], sm.add_constant(data[['concentrations', 'v0']])).fit(
                        cov_type='HC3')
                    p_value = model.pvalues['concentrations']

    if plot_mode == 'single':
        ax.set_xlabel(f'{biomarker} ({unit})')
        ax.set_ylabel(f'Relative size\n{visit} / Baseline')
        ax.legend()

        all_data = all_data[~(all_data == np.inf).any(axis=1)].dropna()
        all_data = all_data[~(all_data == 0).any(axis=1)].dropna()
        # Ensure 'concentrations' and 'responses' are numeric
        all_data['concentrations'] = pd.to_numeric(all_data['concentrations'], errors='coerce')
        all_data['responses'] = pd.to_numeric(all_data['responses'], errors='coerce')

        # Drop rows with NaN values
        all_data = all_data.dropna(subset=['concentrations', 'responses'])

        # Check for unique values in patients column
        all_data['patients'] = all_data['patients'].astype('category')
        # If trendline is not None and data is not empty, fit a model
        if (trendline is not None) & (not all_data.empty):
            if trendline == 'quadratic':
                model_coeffs = np.polyfit(all_data['concentrations'], all_data['responses'], 2)
                model = np.poly1d(model_coeffs)
                s, corr = 'Spearman', stats.spearmanr(all_data['responses'], all_data['concentrations'])
            else:  # 'linear'
                model_coeffs = np.polyfit(all_data['concentrations'], all_data['responses'], 1)
                model = np.poly1d(model_coeffs)
                s, corr = 'Pearson', stats.pearsonr(all_data['responses'], all_data['concentrations'])

            # Plot correlation info
            ax.plot(np.nan, np.nan, color='black',
                    label="{}'s corr = {:.2f}, pval < 1e{:d}".format(s, corr.correlation,
                                                                     math.ceil(math.log(corr.pvalue, 10))))

            # Plot mixed linear model info
            mixed_model = smf.mixedlm("responses ~ concentrations", data=all_data, groups=all_data["patients"]).fit()
            summary = mixed_model.summary()
            p_value = float(summary.tables[1]['P>|z|']['concentrations'])
            ax.plot(np.nan, np.nan, linestyle='--', color='black',
                    label='Mixed LM = {:.2f}, pval < 1e{:d}'.format(
                        summary.tables[1]['Coef.']['concentrations'],
                        (math.ceil(math.log(p_value, 10)) if p_value > 0 else -2)))

            # Fit ordinary least squares model
            ols_model = sm.OLS(all_data['responses'], sm.add_constant(all_data[['concentrations', 'v0']])).fit(
                cov_type='HC3')
            p_value = ols_model.pvalues['concentrations']

            # Generate trendline values
            x = np.linspace(all_data['concentrations'].min(), all_data['concentrations'].max(), 100)
            y = model(x)
            ax.plot(x, y, color='red', label='Trendline')

            ax.legend()

    ax.set_ylim([-0, 1.55])
    ax.set_yticks([0, 0.5, 1.0, 1.5])
    figure.config()

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], f'Modeling_sensitizing_effect_{visit}.png'))
        figure.save(os.path.join(database.folders['figures'], f'Modeling_sensitizing_effect_{visit}.svg'))

    return figure
    # (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
    #  stat_analysis) = merge_options(options, **kwargs)
    #
    # visits = ['D28 post dotarem']
    # # Get patients and metadata from the database
    # patients = database.get_patients(population=population)
    # metadata = database.get_metadata(population=population)
    #
    # # If groups are not provided, use the unique groups in the metadata
    # if groups is None:
    #     groups = sorted(list(metadata['Group'].dropna().unique()))
    #
    # # Create a figure with len(groups) subplots
    # figure = Figure(len(groups), nb_columns=1, sharex=True, sharey=True)
    # axs = figure.get_axes().reshape(-1)
    #
    # colors = figure.get_colors(len(patients))
    # random.shuffle(colors)
    # # Iterate over each visit and group
    # for visit in visits:
    #     for g, group in enumerate(groups):
    #
    #         ax = axs[g]
    #
    #         data = pd.DataFrame([], columns=['responses', 'concentrations', 'patients'])
    #
    #         unit, count_patient, count_lesions = '?', 0, 0
    #         metadata_filter = metadata[metadata['Group'] == group]
    #
    #         # Iterate over each patient
    #         for p, patient in enumerate(patients):
    #             if not metadata_filter[metadata_filter['Patient'] == patient.id].empty:
    #                 concentration = patients[p].get_data(biomarker)
    #                 volume = patients[p].get_data(metric)
    #
    #                 if (not volume.empty) & (not concentration.empty):
    #                     # Remove the Norm
    #                     concentration = concentration[concentration['VOI'] != 'Norm']
    #                     if (visit in volume['Session'].values) & (visit_treatment in concentration['Session'].values):
    #                         concentration = concentration[concentration['Session'] == visit_treatment]
    #                         # Filter the VOI for the next visits (if new meta appears)
    #                         VOI_baseline = concentration['VOI'].values
    #                         volume = volume[volume['VOI'].isin(VOI_baseline)]
    #
    #                         # Volume at baseline
    #                         volume_baseline = volume[volume['Session'] == "Baseline"]
    #
    #                         v0 = volume_baseline['Value'].values
    #                         response = volume[volume['Session'] == visit]['Value'].values / v0
    #
    #                         v0 = v0[volume_baseline['Value'].values >= min_size]
    #                         response = response[volume_baseline['Value'].values >= min_size]
    #
    #                         concentration = concentration[volume_baseline['Value'].values >= min_size]
    #
    #                         # Reset index and convert to numpy array
    #                         concentration_mean = concentration['Mean'].reset_index(drop=True).values
    #                         v0 = np.array(v0, dtype=float)
    #
    #                         ax.scatter(concentration_mean, response, s=v0 ** .5,
    #                                    color=colors[count_patient], alpha=.75)
    #                         # ax.scatter(np.nan, np.nan, color=colors[c], label=patients[p].id)
    #
    #                         # Add data to the DataFrame
    #                         data = pd.concat((data, pd.DataFrame(
    #                             {'responses': response, 'concentrations': concentration['Mean'].values,
    #                              'v0': v0 ** .5, 'patients': [patients[p].id] * len(response)})))
    #
    #                         if count_patient == 0 or unit is None:
    #                             unit = concentration['Unit'].iloc[0]
    #                         count_patient += 1
    #                         count_lesions += len(v0)
    #
    #         ax.set_title(f'{count_patient} patients in {groups[g]} arm / {count_lesions} lesions')
    #         ax.set_xlabel(f'{biomarker} ({unit})')
    #         ax.set_ylabel(f'Relative size\n{visit} / Baseline')
    #
    #         data = data[~(data == np.inf).any(axis=1)].dropna()
    #         data = data[~(data == 0).any(axis=1)].dropna()
    #
    #         # If trendline is not None and data is not empty, fit a model
    #         if (trendline is not None) & (not data.empty):
    #             if trendline == 'quadratic':
    #                 model = np.poly1d(np.polyfit(data['concentrations'], data['responses'], 2))
    #                 s, corr = 'Spearman', stats.spearmanr(data['responses'], data['concentrations'])
    #             else:  # 'linear'
    #                 model = np.poly1d(np.polyfit(data['concentrations'].values, data['responses'].values, 1))
    #                 s, corr = 'Pearson', stats.pearsonr(data['responses'], data['concentrations'])
    #
    #             ax.plot(np.nan, np.nan, color='black',
    #                     label="{}'s corr = {:.2f}, pval < 1e{:d}".format(s, corr.correlation,
    #                                                                      math.ceil(math.log(corr.pvalue, 10))))
    #             # z = [data['concentrations'].min(), data['concentrations'].max()]
    #             # ax.plot(z, model(z), linestyle='--', color='black',
    #             #         label='Trendline (R²= {:.2f})'.format(r2_score(data['responses'], model(data['concentrations']))))
    #
    #             model = smf.mixedlm("responses ~ concentrations", data=data, groups=data["patients"]).fit()
    #             summary = model.summary()
    #             p_value = float(summary.tables[1]['P>|z|']['concentrations'])
    #             ax.plot(np.nan, np.nan, linestyle='--', color='black',
    #                     label='Mixed LM = {}, pval < 1e{:d}'.format(
    #                         summary.tables[1]['Coef.']['concentrations'],
    #                         (math.ceil(math.log(p_value, 10)) if p_value > 0 else -2)))
    #
    #             import statsmodels.api as sm
    #             model = sm.OLS(data['responses'], sm.add_constant(data[['concentrations', 'v0']])).fit(cov_type='HC3')
    #             p_value = model.pvalues['concentrations']
    #
    #             # model = sm.MixedLM(data['responses'], sm.add_constant(data[['concentrations', 'v0']]), groups=data['patients']).fit()
    #
    #     # Model relationship
    #     # ax = figure.get_axes()[0, 1]
    #     #
    #     # model = np.poly1d(np.polyfit(data['concentrations'].values, np.log(data['responses'].values), 1))
    #     #
    #     # cmin, cmax = data['concentrations'].min(), data['concentrations'].max()
    #     # c = np.arange(cmin, cmax, cmax / 100)
    #     # ax.plot(- model.coef[0] / c, c)
    #
    #     ax.set_ylim([-0, 2])
    #     figure.config()
    #     if save_figure:
    #         figure.save(os.path.join(database.folders['figures'], f'Modeling_sensitizing_effect_{visit}.png'))
    #         figure.save(os.path.join(database.folders['figures'], f'Modeling_sensitizing_effect_{visit}.svg'))
    return figure
