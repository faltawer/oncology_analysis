import os
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt
import matplotlib.transforms
from scipy.stats import mannwhitneyu, fisher_exact, norm
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.proportion import proportion_confint

from clinlib.displaying import Figure
from functions.utils.utils import visit_to_time, get_timetoevent_data, compute_evolution, \
    cutoff_in_metadata, merge_options
from sklearn.linear_model import LogisticRegression


def volumetry_plot(database, stat='mean', trendlines=True, groupby=None, options={}, **kwargs):
    # TODO: which metastases?
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date)

    if groupby is None:
        metadata = metadata[['Patient', 'Group']]
    else:
        metadata = metadata[['Patient', 'Group', groupby]]

    if groups is None:
        groups = sorted(list(metadata['Group'].dropna().unique()))

    if groupby is not None:
        # Create a subgroups, dropna(). If the size of the group is not >10% : mark as other.
        subgroups = metadata[groupby].dropna().unique()
        subgroups = list(subgroups[np.array([(metadata[groupby] == i).sum() for i in subgroups]) > (
                .1 * len(metadata[groupby].dropna()))])
        metadata[groupby][~metadata[groupby].isin(subgroups)] = 'Other'

        # Create a multiple plot
        if ('Other' == metadata[groupby]).any() and (metadata[groupby] == 'Other').sum() > (
                0.0 * len(metadata[groupby].dropna())):
            subgroups.append('Other')
        condition = len(subgroups) if len(subgroups) > 2 else 1
        figure_subgroup = Figure(condition, sharey=True)
        ax_subgroup = [figure_subgroup.get_axes()[0, i] for i in range(condition)]
        figure_subgroup.set_figsize((1.3, 1))
        fig = figure_subgroup.Fig()

    figure = Figure(1)
    figure.set_figsize((1.3, 1))
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)
    markers = ['-', '--', '-.', ':', '.', ',']

    df = pd.DataFrame([])

    patients = database.get_patients(metadata['Patient'])
    for p, patient in enumerate(patients):
        volume = patient.get_data(metric)
        lesion = patient.get_lesion(metric)

        if (not lesion.empty) & (not volume.empty):
            idx = [True if x in lesion[lesion].index else False for x in list(volume['VOI'].values)]
            evolution = compute_evolution(volume[idx])

            g = groups.index(metadata[metadata['Patient'] == patient.id]['Group'].values[0])
            if not trendlines:
                ax.plot(evolution['Time'], evolution['Evolution'].values[0], '-', color=colors[g],
                        alpha=1 / (len(patients) ** .4))

            evolution.insert(loc=0, column='Group', value=groups[g])
            if groupby is not None:
                evolution.insert(loc=1, column=groupby,
                                 value=metadata[metadata['Patient'] == patient.id][groupby].values[0])
            df = pd.concat((df, evolution))

    if visits is None:
        visits = list(df.index.unique())
    else:
        if 'Baseline' in df.index:
            visits = ['Baseline'] + visits
        df = df.loc[list(set(df.index.unique()).intersection(set(visits)))]

    info_legend = []
    for g, group in enumerate(groups):
        x = np.array(visit_to_time(visits, 'months'))
        df_filter_group = df[df['Group'] == group]

        if stat == 'mean':
            y = np.array([df_filter_group.loc[v, 'Evolution'].mean() if v in list(
                df_filter_group.index.unique()) else np.nan for v in visits])
            err = np.array([df_filter_group.loc[v, 'Evolution'].std() if v in list(
                df_filter_group.index.unique()) else np.nan for v in visits])

            if trendlines:
                ax.plot(x, y, color=colors[g], linewidth=2, label="Mean {}".format(groups[g]))
                plt.fill_between(x, y - err, y + err, color=colors[g], alpha=0.25)
            else:
                ax.plot(x, y, '--', color=colors[g], linewidth=4, label="Mean {}".format(groups[g]))
                ax.errorbar(x, y, err, fmt='none', color=colors[g], elinewidth=2, capsize=10, capthick=2)

            if groupby is not None:
                number_of_sub_graph = condition
                for s in range(number_of_sub_graph):
                    if condition == 1:
                        for t, subgroup in enumerate(
                                subgroups):  # TODO Verifier si il y un groupby mais qu'un seul groupe.
                            dt = [df[(df['Group'] == groups[g]) & (df[groupby] == subgroups[t])].loc[v, 'Evolution']
                                  if v in df[(df['Group'] == groups[g]) & (df[groupby] == subgroups[t])].index
                                  else np.array(np.nan) for v in visits]
                            z = np.array([v.mean() for v in dt])
                            n = np.array([len(v) if isinstance(v, pd.Series) else 0 if np.isnan(v) else 1 for v in dt])
                            ax_subgroup[s].plot(x, z, linestyle=markers[t], color=colors[g],
                                                label="{} : {}".format(groups[g], subgroups[t]))
                            info_legend.append([groups[g], subgroups[t], n])
                            ax_subgroup[s].set_xticks(x)
                            # ax_subgroup[s].set_xticklabels(
                            #     ["{:g}\n({})".format(round(x[i], 1), 0 if i == 0 else visits[i]) for i in
                            #      range(len(visits))])
                            ax_subgroup[s].set_xticklabels(
                                [f"{round(x[i], 1):g}\n({0 if i == 0 else visit})" for i, visit in enumerate(visits)]
                            )
                            ax_subgroup[s].set_xlim([min(x) - 0.5, max(x) + 0.5])
                            ax_subgroup[s].set_xlabel('Time (months) / Follow-up visit')
                            ax_subgroup[s].set_ylabel('Changes in volume of lesions\ncompared to baseline (%)')
                    else:
                        dt = [df[(df['Group'] == groups[g]) & (df[groupby] == subgroups[s])].loc[v, 'Evolution']
                              if v in df[(df['Group'] == groups[g]) & (df[groupby] == subgroups[s])].index
                              else np.array(np.nan) for v in visits]
                        z = np.array([v.mean() for v in dt])
                        n = np.array([len(v) if isinstance(v, pd.Series) else 0 if np.isnan(v) else 1 for v in dt])
                        ax_subgroup[s].plot(x, z, linestyle=markers[s], color=colors[g],
                                            label="{} : {}".format(groups[g], subgroups[s]))
                        info_legend.append([groups[g], subgroups[s], n, s])
                        ax_subgroup[s].set_xticks(x)
                        # ax_subgroup[s].set_xticklabels(
                        #     ["{:g}\n({})".format(round(x[i], 1), 0 if i == 0 else visits[i]) for i in
                        #      range(len(visits))])

                        ax_subgroup[s].set_xticklabels(
                            [f"{round(x[i], 1):g}\n({0 if i == 0 else visit})" for i, visit in enumerate(visits)]
                        )

                        ax_subgroup[s].set_xlim([min(x) - 0.5, max(x) + 0.5])
                        fig.text(0.5, -0.04, 'Time (months) / Follow-up visit', ha='center', fontsize=18)
                        fig.text(0.06, 0.5, 'Changes in volume of lesions\ncompared to baseline (%)', va='center',
                                 rotation='vertical', fontsize=18)

            if g == 1:
                plt.fill_between([np.nan], [np.nan], [np.nan], color='gray', alpha=0.4, label="Standard deviations")

        else:
            y = np.array([df[df['Group'] == groups[g]].loc[v, 'Evolution'].median() if v in list(
                df[df['Group'] == groups[g]].index.unique()) else np.nan for v in visits])
            err_low = np.array([df[df['Group'] == groups[g]].loc[v, 'Evolution'].quantile(.2) if v in list(
                df[df['Group'] == groups[g]].index.unique()) else np.nan for v in visits])
            err_high = np.array([df[df['Group'] == groups[g]].loc[v, 'Evolution'].quantile(.8) if v in list(
                df[df['Group'] == groups[g]].index.unique()) else np.nan for v in visits])

            if trendlines:
                ax.plot(x, y, color=colors[g], linewidth=2, label="Median group {}".format(groups[g]))
                plt.fill_between(x, err_low, err_high, color=colors[g], alpha=0.25)
            else:
                ax.plot(x, y, '--', color=colors[g], linewidth=4, label="Median group {}".format(groups[g]))
                ax.errorbar(x, y, np.vstack([y - err_low, err_high - y]), fmt='none', color=colors[g], elinewidth=2,
                            capsize=10, capthick=2)

            if groupby is not None:
                for s, subgroup in enumerate(subgroups):
                    dt = [df[(df['Group'] == groups[g]) & (df[groupby] == subgroup)].loc[v, 'Evolution']
                          if v in df[(df['Group'] == groups[g]) & (df[groupby] == subgroup)].index
                          else np.array(np.nan) for v in visits]
                    z = np.array([v.mean() for v in dt])
                    # z_err_low = np.array([df[df['Group'] == groups[g]].loc[v, 'Evolution'].quantile(.2) if v in list(
                    #     df[df['Group'] == groups[g]].index.unique()) else np.nan for v in visits])
                    # z_err_high = np.array([df[df['Group'] == groups[g]].loc[v, 'Evolution'].quantile(.8) if v in list(
                    #     df[df['Group'] == groups[g]].index.unique()) else np.nan for v in visits])
                    n = np.array([len(v) if isinstance(v, pd.Series) else 0 if np.isnan(v) else 1 for v in dt])
                    # ax_subgroup.plot(x, z, linestyle=markers[s], color=colors[g],
                    #                  label="{}: {} (n={})".format(groups[g], subgroups[s], n))

                    # ax_subgroup.errorbar(x, z, np.vstack([z - z_err_low, z_err_high - z]),
                    #                      fmt='none', color=colors[g], elinewidth=2, capsize=10, capthick=2)

            if g == 1:
                plt.fill_between([np.nan], [np.nan], [np.nan], color='gray', alpha=0.4, label="20-80 quantiles")

        # kstest(y, 'norm')
        if g == 0:
            y_ref = y
            val_ref = df[df['Group'] == groups[g]]['Evolution']
        else:
            val = df[df['Group'] == groups[g]]['Evolution']

            diff = y - y_ref
            for t, visit in enumerate(visits):
                if (visit in val_ref.index) & (visits[t] in val.index):
                    pval = mannwhitneyu(val_ref.loc[visits[t]], val.loc[visits[t]], alternative="two-sided").pvalue

                    if not np.isnan(diff[t]):
                        if stat_analysis:
                            plt.text(x[t], y[t] + (8 if diff[t] > 0 else - 8),
                                     "{:+.1f}%\n(p={:.2f})".format(diff[t], pval), ha='center', va='center')
                        else:
                            plt.text(x[t], y[t] + (8 if diff[t] > 0 else - 8),
                                     "{:+.1f}%".format(diff[t]), ha='center', va='center')

    for t, visit in enumerate(visits):
        if visit in val_ref.index:
            n_count = len(val_ref.loc[visit])
            group_counts = ['/{}'.format(list(df.loc[visit, 'Group']).count(gr)) for gr in groups[1:]]
        else:
            n_count = 0
            group_counts = ['/0'] * (len(groups) - 1)

        plt.text(x[t], plt.ylim()[1] + 5, f'n= {n_count}' + ''.join(group_counts),
                 ha='center', va='center')

        ax.set_xticks(x)
        ax.set_xticklabels([f"{round(x[i], 1):g}\n({visit})" for i, visit in enumerate(visits)])

        ax.set_xlabel('Time (months) / Follow-up visit')
        ax.set_ylabel('Changes in volume of lesions\ncompared to baseline (%)')
        ax.set_xlim([min(x) - 0.5, max(x) + 0.5])

    ax.set_ylim([-100, ax.get_ylim()[1]])

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Volumetry_plot.png'))
        figure.save(os.path.join(database.folders['figures'], 'Volumetry_plot.svg'))

    # Order the legend by group for the groupby legend.
    info_legend.sort(key=lambda item: item[3], reverse=False)
    info_legend_text = "\n".join([f"{item[0]}: {item[1]} \nn= {item[2]}\n" for item in info_legend])

    if groupby is not None:
        fig.text(0.92, 0.25, info_legend_text, fontsize=12)
        figure_subgroup.config()
        if save_figure:
            figure_subgroup.save(os.path.join(database.folders['figures'], 'Volumetry_plot_subgroup.png'))
            figure_subgroup.save(os.path.join(database.folders['figures'], 'Volumetry_plot_subgroup.svg'))
            figure_subgroup.close()
    return figure


def waterfall_plot(database, options={}, **kwargs):
    # TODO: which metastases?
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    if groups is None:
        metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date)
        groups = sorted(list(metadata['Group'].dropna().unique()))

    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event='OS',
                                            cutoff_date=cutoff_date, population=population, criteria=criteria)
    # df = database_responses(database, metric, criteria=criteria, population=population)
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    # Retrieve metadata from the database
    df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
                                            adjust_pfs=adjust_pfs, criteria=criteria)

    df_time_to_event['Event_Time'] = df_time_to_event['Event'] * df_time_to_event['Event_Time']
    df_time_to_event['Event_Time'].replace(0, np.nan, inplace=True)

    # Add Baseline to the visits
    visits_with_baseline = ['Baseline'] + visits
    # Iterate over each visit value and compare it with 'Time' column. Add Session for the death.
    for i, v in enumerate(visits_with_baseline):
        next_visit = visits_with_baseline[i + 1] if i < len(visits_with_baseline) - 1 else 'NA'
        threshold = 0 if v == 'Baseline' else int(v[1:]) / 4 if v[0] == 'W' else int(v[1:])
        df_time_to_event.loc[df_time_to_event['Event_Time'] > threshold, 'Session Death'] = next_visit

    # patients_size = df.index.nunique() // 2 + 1
    # TODO: these next lines are necessary but represent a bias (need investigations)
    patients_response = patients_response.replace(np.inf, 100)
    patients_response['Evolution'][patients_response['Evolution'] > 100] = 100

    if visits is None:
        visits = list(patients_response['Session'].unique())
    else:
        population_df = list(patients_response.index.unique())
        patients_response = patients_response[patients_response['Session'].isin(visits)]
        population_filter = list(patients_response.index.unique())
        patient_no_data = list(set(population_df) - set(population_filter))
    # patients_size = len(metadata)//2+1
    death_option = True
    patients_death_group = {}
    for visit in visits:
        # Retrieve IDs for deceased patients
        resp = patients_response[patients_response['Session'] == visit]
        response_types_reset = ['PD', 'SD', 'PR', 'CR']
        resp['Response'] = resp['Response'].map(
            {response: index for index, response in enumerate(response_types_reset)})

        figure = Figure(len(groups), nb_columns=1, sharey=True)
        axs = figure.get_axes().reshape(-1)
        colors = figure.get_colors(list_colors)

        for g, group in enumerate(groups):
            df_toe_filter = df_time_to_event[df_time_to_event['Group'] == group]
            ID_patients = df_toe_filter[df_toe_filter['Session Death'] == visit]
            if group not in patients_death_group:
                patients_death_group[group] = []
            patients_death_group[group] += ID_patients.Patient.to_list()

            resp_g = (resp[resp['Group'] == group]
                      .sort_values(['Evolution', 'Response'], ascending=[False, True])
                      .reset_index(drop=True))

            resp_g['Response'] = resp_g['Response'].map(
                {index: response for index, response in enumerate(response_types_reset)})

            if death_option:
                indices = list(range(1, len(patients_death_group[group]) + 1))
                indices_len = len(indices) + 1
                response_types = ['Death', 'PD', 'SD', 'PR', 'CR']
                resp_g.index = resp_g.index
            else:
                indices_len = 0
                resp_g.index = resp_g.index + 1
                response_types = ['PD', 'SD', 'PR', 'CR']

            colors_response = {'Death': '#DCDCDC', 'PD': colors[3], 'SD': colors[1], 'PR': colors[0], 'CR': colors[2]}
            axs[g].axhline(y=20, color=colors[3], alpha=0.5, zorder=1)
            axs[g].axhline(y=-30, color=colors[0], alpha=0.5, zorder=1)
            axs[g].axhline(y=-100, color=colors[2], alpha=0.5, zorder=1)

            for response_type in response_types:
                if response_type in resp_g['Response'].values:
                    filtered_resp = resp_g[resp_g['Response'] == response_type]
                    axs[g].bar(indices_len + filtered_resp.index, filtered_resp['Evolution'],
                               color=colors_response[response_type],
                               label=response_type)
                if response_type == "Death":
                    axs[g].bar(indices, 200, color=colors_response[response_type], label=response_type, bottom=-100,
                               alpha=0.7)

            axs[g].set_yticks([100, 75, 50, 20, 0, -30, -50, -75, -100])
            axs[g].set_yticklabels(['100', '75', '50', '20', '0', '-30', '-50', '-75', '-100'])

            axs[g].set_ylim(-110, 110)
            axs[g].set_xlim(-1, len(df_time_to_event) // 2 + 1)
            axs[g].set_ylabel(f'Tumor size evolution in {groups[g]} (%)')

        axs[g].set_xlabel('Patient rank')

        figure.config()
        for g, group in enumerate(groups):
            axs[g].legend(title=f"Response:\n{visit}", fancybox=True)
        if save_figure:
            figure.save(os.path.join(database.folders['figures'], f'Waterfall_plot_{visit}.png'))
            figure.save(os.path.join(database.folders['figures'], f'Waterfall_plot_{visit}.svg'))
        figure.close()

    response_order = {'CR': 0, 'PR': 1, 'SD': 2, 'PD': 3}
    patients_response['ResponseValue'] = patients_response['Response'].map(response_order)
    best_response = pd.DataFrame([], columns=patients_response.columns)
    # Remove the session and next one when a MRI is missing
    df = patients_response.reset_index().groupby('Patient').apply(filter_sessions, visits=visits).set_index('Patient')
    for patient in df.index.unique():
        recist = df[df.index == patient]
        min_response_value = recist['ResponseValue'].min()
        # Find the best response with the map response_order. Take the min value.
        resp_best = recist[recist['ResponseValue'] == min_response_value]
        # If multiples best response, take the one with the best evolution (-100 so min)
        best_response.loc[len(best_response)] = resp_best.iloc[resp_best['Evolution'].argmin()]

    figure = Figure(len(groups), nb_columns=1, sharey=True, sharex=True)
    axs = figure.get_axes().reshape(-1)

    indices_len = 0
    for g, group in enumerate(groups):
        df_toe_filter = df_time_to_event[df_time_to_event['Group'] == group]

        resp_g = best_response[best_response['Group'] == group].sort_values(
            ['Evolution', 'ResponseValue'], ascending=[False, True]).reset_index(drop=True)

        axs[g].axhline(y=20, color=colors[3], alpha=0.5, zorder=1)
        axs[g].axhline(y=-30, color=colors[0], alpha=0.5, zorder=1)
        axs[g].axhline(y=-100, color=colors[2], alpha=0.5, zorder=1)

        for response_type in response_types:
            if response_type == "Death":
                ID_patients = df_toe_filter[df_toe_filter['Session Death'] == visits[0]]
                indices = list(range(1, len(ID_patients) + 1))
                indices_len = len(indices)
                if indices_len:
                    axs[g].bar(indices, 200, color=colors_response[response_type], label=response_type, bottom=-100,
                               alpha=0.7)
            if response_type in resp_g['Response'].values:
                filtered_resp = resp_g[resp_g['Response'] == response_type]
                axs[g].bar(indices_len + filtered_resp.index + 1, filtered_resp['Evolution'],
                           color=colors_response[response_type],
                           label=response_type)

        # lims = axs[g].get_xlim()
        axs[g].set_xlim(-1, len(resp_g) + 3)
        axs[g].set_yticks([100, 75, 50, 20, 0, -30, -50, -75, -100])
        axs[g].set_yticklabels(['100', '75', '50', '20', '0', '-30', '-50', '-75', '-100'])
        # axs[g].set_xlim(lims)
        axs[g].set_ylim(-110, 110)
        axs[g].set_ylabel(f'Tumor size evolution in {groups[g]} (%)')

    axs[g].set_xlabel('Patient rank')
    range_visit = f'{visits[0]}-{visits[-1]}'
    figure.config()

    for g, group in enumerate(groups):
        axs[g].legend(title=f"Best response\n{range_visit}:", fancybox=True)
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], f'Waterfall_plot_best_response_{range_visit}.png'))
        figure.save(os.path.join(database.folders['figures'], f'Waterfall_plot_best_response_{range_visit}.svg'))

    return figure


def filter_sessions(df, visits):
    missing_visit = None
    for visit in visits:
        if visit not in df['Session'].values:
            missing_visit = visit
            break
    if missing_visit:
        index_to_remove = visits.index(missing_visit)
        return df.iloc[:index_to_remove]
    else:
        return df


#
# def responses_rate_zone(database, options, **kwargs):
#     (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
#      stat_analysis, list_colors) = merge_options(options, **kwargs)
#     # Retrieve metadata from the database
#     df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
#                                             adjust_pfs=adjust_pfs, criteria=criteria)
#
#     df_time_to_event['Event_Time'] = df_time_to_event['Event'] * df_time_to_event['Event_Time']
#     df_time_to_event['Event_Time'].replace(0, np.nan, inplace=True)
#     # visits = visits[:-1]
#     visits_with_baseline = ['Baseline'] + visits
#     # Iterate over each visit value and compare it with 'Event_Time' column. Add Session for the death.
#     for i, v in enumerate(visits_with_baseline):
#         next_visit = visits_with_baseline[i + 1] if i < len(visits_with_baseline) - 1 else 'NA'
#         threshold = 0 if v == 'Baseline' else int(v[1:]) / 4 if v[0] == 'W' else int(v[1:])
#         df_time_to_event.loc[df_time_to_event['Event_Time'] > threshold, 'Session Death'] = next_visit
#
#     # Get unique groups if not provided
#     if groups is None:
#         groups = sorted(list(df_time_to_event['Group'].dropna().unique()))
#
#     # Retrieve data for responses from the database
#     patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')
#
#     # Make sure df_time_to_event and df got the same patient.
#     df_time_to_event = df_time_to_event[df_time_to_event['Patient'].isin(patients_response.index.unique())]
#
#     # Get unique visits if not provided
#     if visits is None:
#         visits = list(patients_response['Session'].unique())
#
#     # Initialize the figure and axes
#     figure = Figure(len(groups), sharey=True)
#     figure.set_figsize((1.5, 1.125))
#     axs = figure.get_axes().reshape(-1)
#
#     # Set colors for each category
#     colors = figure.get_colors()
#     colors_rep = [colors[i] for i in [2, 0, 1, 3]]  # Categories for responses
#     colors_rep.append('#DCDCDC')
#     labels = ['CR', 'PR', 'SD', 'PD', 'Death']
#
#     # Dictionary to store data for each visit
#     visit_data = {}
#     # Dictionary to store number of patients for each visit
#     patient_per_visit = {}
#
#     visit_time_in_months = [int(visit[1:]) / 4 if visit[0] == 'W' else int(visit[1:]) for visit in visits]
#     # Iterate over each group
#     for g, group in enumerate(groups):
#         # Initialize variables
#         number_of_death_previously = 0
#
#
#         resp_g = patients_response[patients_response['Group'] == group]
#         patients_death, patient_outstudy = [], []
#         metadata_filter = df_time_to_event[df_time_to_event['Group'] == group]
#         initial_patients = list(metadata_filter.Patient.unique())
#
#         # Iterate over each visit
#         for visit in ["W6", "M3"]:
#             # Filter data for the current group and visit. Filter the patient outstudy.
#             resp = resp_g[(resp_g['Session'] == visit) & ~(resp_g.index.isin(patient_outstudy))]
#             metadata_filter = metadata_filter[~metadata_filter['Patient'].isin(patient_outstudy)]
#
#             # Retrieve IDs for deceased patients and patients in study
#             ID_patients = metadata_filter[metadata_filter['Session Death'] == visit]
#             patients_death += ID_patients.Patient.to_list()
#             patient_in_study = resp.index.unique().to_list()
#
#             # Count the deceased patients
#             number_of_death = len(ID_patients)
#
#             patient_irm_dead = list(set(patients_death) & set(patient_in_study))
#             # Check patients death and in study to avoid any double counts. Take only death as element.
#             if patient_irm_dead:
#                 print(patient_irm_dead)
#                 print('Error a patient with a IRM and death at the same session')
#                 resp = resp[~resp.index.isin(patient_irm_dead)]
#
#             # Retrieve all the patient outside the study. (Outside study if not dead and no IRM)
#             patient_outstudy = [patient for patient in initial_patients if
#                                 patient not in patients_death and patient not in patient_in_study]
#
#             # Calculate response rates. Add Death number (cumulative total)
#             rates_responses = np.array([list(resp['Response']).count(i) for i in labels])
#             rates = np.append(rates_responses[:4], number_of_death_previously + number_of_death)
#             number_of_death_previously += number_of_death
#             number_of_patient_in_study = rates.sum()
#
#             # Store data for the current visit
#             visit_data[visit] = 100 * rates / number_of_patient_in_study
#             patient_per_visit[visit] = number_of_patient_in_study
#
#         # Initialize bottom values for filling between categories
#         bottom = np.zeros(len(visits))
#
#         # Plot fill between categories for each visit
#         for i, category in enumerate(labels):
#             category_data = [visit_data[visit][i] for visit in visits]
#             axs[g].fill_between(visit_time_in_months, bottom, bottom + category_data, alpha=0.75, color=colors_rep[i])
#             bottom += category_data
#
#         # Set title and labels for the current group subplot
#         axs[g].set_title(f'{groups[g]} (n={len(initial_patients)})')
#         axs[g].set_xlabel('Session')
#
#         # Set x-ticks and labels
#         axs[g].set_xticks([x for x in visit_time_in_months])
#         axs[g].set_xticklabels([f'{visit} \n(n={patient_per_visit[visit]})' for visit in visits])
#         axs[g].margins(x=0, y=0)
#
#         # Create offset transform by 5 points in x direction
#         dx = 5 / 72.
#         dy = 1 / 72.
#         offset = matplotlib.transforms.ScaledTranslation(dx, dy, figure.figure.dpi_scale_trans)
#         for label in axs[g].xaxis.get_majorticklabels():
#             label.set_transform(label.get_transform() + offset)
#             +96 / 72
#
#     # Set y-label
#     axs[0].set_ylabel('Rates of responses (%)')
#
#     # Plot legend
#     for i in range(1, len(labels) + 1):
#         axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
#
#     figure.config()
#
#     # Place legend outside the plot box
#     axs[-1].legend(loc='upper left', bbox_to_anchor=(1.05, 0.95))
#
#     if save_figure:
#         figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.png'))
#         figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.svg'))
#     return figure


def responses_rate_plot(database, objective="ORR", visit_to_watch=['W35'], options={}, **kwargs):
    # TODO: which metastases?
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    TIME_MONTHS = visit_to_time(visit_to_watch[-1]) / 30.4
    barwidth = 0.15
    v = 0.4
    DELTA_V = 0.5
    vector = {}
    if objective == "ORR":
        response_to_keep = ['CR', 'PR']
    elif objective == "DCR":
        response_to_keep = ['CR', 'PR', 'SD']
    if groups is None:
        metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date)
        groups = sorted(list(metadata['Group'].dropna().unique()))

    # df = database_responses(database, metric, criteria=criteria, population=population)
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')
    resp = patients_response[patients_response['Session'].isin(visit_to_watch)]
    resp['ORR'] = resp['Response'].isin(response_to_keep)
    metadata = database.get_metadata(population)
    resp = resp[~resp.index.duplicated()]

    metadata['ORR'] = metadata['Patient'].map(resp['ORR']).fillna(False)

    if population == 'itt' and database.options['name'] == 'NANORAD2':
        metadata = metadata[metadata['Patient'] != '01-007']  # Remove the only ITT patient in Nanorad2

    if visits is None:
        visits = list(patients_response['Session'].unique())

    figure = Figure(1)
    axs = figure.get_axes().reshape(-1)[0]
    colors = figure.get_colors()
    colors_rep = [colors[i] for i in [2, 0, 1, 3]] + ['#c2c2c2']

    labels = ['CR', 'PR', 'SD', 'PD', 'Health status\ndeterioration']
    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event='OS',
                                            cutoff_date=cutoff_date, population=population, criteria=criteria)
    resp_g = patients_response[patients_response['Session'].isin(visit_to_watch)]
    patient_ORR_non_response = list(df_time_to_event[(df_time_to_event['Event_Time'] < TIME_MONTHS) &
                (df_time_to_event["Event"] == 0)].Patient.unique())

    metadata = metadata[~metadata['Patient'].isin(patient_ORR_non_response)]


    for g, group in enumerate(groups):
        df_time_to_event_group = df_time_to_event[df_time_to_event['Group'] == group]
        resp = resp_g[resp_g['Group'] == group].reset_index()
        meta_filter = metadata[metadata['Group'] == group].Patient

        # Filter responses for the current group and pivot the table to have one column per visit
        resp_pivot = resp.pivot(index='Patient', columns='Session', values='Response')

        # Identify patients with an event before TIME_M3_MONTHS or missing responses
        patient_event_list = list(meta_filter[~meta_filter.isin(resp_pivot.index)])
        patient_event_list += list(df_time_to_event_group[
                (df_time_to_event_group['Event_Time'] < TIME_MONTHS) &
                (df_time_to_event_group["Event"] == 1)
                ]['Patient'].unique())
        patient_event_list = list(set(patient_event_list))  # Remove duplicates

        # Define a function to map responses across all visits to a new response category
        def map_response(row):
            if row.name in patient_event_list:
                return 'Health status\ndeterioration'
            elif 'CR' in row.values:
                return 'CR'
            elif 'PR' in row.values:
                return 'PR'
            elif 'PsPD' in row.values:
                return 'PD'
            elif 'PD' in row.values:
                return 'PD'
            elif 'SD' in row.values:
                return 'SD'
            else:
                return 'Health status\ndeterioration'

        # for g, group in enumerate(groups):
        #     df_time_to_event_group = df_time_to_event[df_time_to_event['Group'] == group]
        #     resp = resp_g[resp_g['Group'] == group]
        #     meta_filter = metadata[metadata['Group'] == group].Patient
        #
        #     resp_W6 = resp[resp['Session'] == visit_to_watch[0]]
        #     resp_M3 = resp[resp['Session'] == visit_to_watch[1]]
        #     # Merge resp_W6 and resp_M3 based on a common identifier (e.g., 'PatientID')
        #     merged_resp = pd.merge(resp_W6, resp_M3, on='Patient', suffixes=('_W6', '_M3'), how='outer')
        #     patient_event_list = list(meta_filter[~meta_filter.isin(merged_resp.index)])
        #
        #     patient_event_list = list(set(list(
        #         df_time_to_event_group[
        #             df_time_to_event_group['Event_Time'] < TIME_M3_MONTHS].Patient.unique()) + patient_event_list))
        #
        #     # Define a function to map the combination of responses to a new response category
        #     def map_response(row):
        #         if row['Patient'] in patient_event_list:
        #             return 'Health status\ndeterioration'
        #         elif row['Response_W6'] == 'CR' or row['Response_M3'] == 'CR':
        #             return 'CR'
        #         elif row['Response_W6'] == 'PR' or row['Response_M3'] == 'PR':
        #             return 'PR'
        #         elif row['Response_W6'] == 'PD' or row['Response_M3'] == 'PD':
        #             return 'PD'
        #         elif row['Response_W6'] == 'SD' or row['Response_M3'] == 'SD':
        #             return 'SD'
        #         else:
        #             return 'Health status\ndeterioration'

        # Apply the function to create the new 'Response' column
        merged_resp = resp_pivot.reset_index()
        new_patient = pd.DataFrame({'Patient': patient_event_list, })
        missing_columns = set(merged_resp.columns) - set(new_patient.columns)
        for col in missing_columns:
            new_patient[col] = np.nan
        new_patient = new_patient[merged_resp.columns]
        merged_resp = pd.concat([merged_resp, new_patient], ignore_index=True)
        merged_resp = merged_resp.drop_duplicates('Patient')
        # Apply the mapping function to determine the overall response
        merged_resp['Response'] = merged_resp.apply(map_response, axis=1)
        n_g = len(merged_resp.index.unique())
        merged_resp['ORR'] = np.where(merged_resp['Response'].isin(response_to_keep), True, False)
        vector[group] = (merged_resp['ORR'].sum(), (~merged_resp['ORR']).sum())
        rates = np.array([list(merged_resp['Response']).count(i) for i in labels])
        rates = 100 * rates / n_g

        for i, label in enumerate(labels):
            axs.bar(v, rates[i], barwidth, bottom=rates[:i].sum(), color=colors_rep[i], alpha=.8)

        DR = rates[:len(response_to_keep)].sum()
        # Calculate the proportion for the DRs (for STD calculation)
        prop = DR / 100  # Convert back to a proportion (between 0 and 1)

        # 1. Calculate the standard error for the DR (√p(1−p)/n )
        std_error = np.sqrt(prop * (1 - prop) / n_g) * 100  # STD in percentage

        # 2. Plot the bar with dashed line for the first two rates
        axs.bar(v, DR, barwidth, linestyle='--', fill=False, linewidth=2, edgecolor='k', alpha=.8)

        # 3. Plot the correct error bars using the calculated standard error
        axs.errorbar(v, DR.sum(), yerr=std_error, fmt='none', ecolor='black', capsize=12, alpha=0.8)

        v += DELTA_V

    # Manually place group labels at the top
    for x, label in zip([0.4, 0.9], groups):
        # Assuming these are your xtick positions and group names
        axs.text(x, 1.05, label, transform=axs.get_xaxis_transform(),  # Place labels at the top
                 ha='center', fontsize=16)  # Adjust size and alignment

    axs.set_xticks([])  # Hide x-ticks
    axs.set_xticklabels([])  # Hide x-tick labels

    axs.set_xlabel('Groups')

    axs.set_ylabel('Objective responses rates (%)')

    for i, label in enumerate(labels, start=1):
        axs.plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
    axs.plot(np.nan, np.nan, linestyle='--', color='k', label="DR")

    if kwargs.get('display_stats'):
        a = statistics(vector, groups)
        axs.plot(np.nan, np.nan, linestyle='', color='k', label="\n".join(a))

    figure.config()
    axs.legend(loc='upper left', bbox_to_anchor=(1, 0.95))
    axs.set_xlim(0.1, 1.2)
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates.png'))
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates.svg'))
    return figure


def statistics(vector, groups):
    import numpy as np
    from scipy import stats
    from statsmodels.stats.proportion import proportion_confint
    from statsmodels.stats.contingency_tables import Table2x2

    # # Calculate ORR and exact 95% confidence interval for each group
    # resp = patients_response[patients_response['Session'].isin(['M3', 'W6'])]
    # resp['ORR'] = resp['Response'].isin(['PR', 'CR'])
    # metadata = database.get_metadata(population)
    # resp = resp[~resp.index.duplicated()]
    #
    # metadata['ORR'] = metadata['Patient'].map(resp['ORR']).fillna(False)
    # metadata['ORR'] = np.where(metadata['Patient'].isin(patient_ORR_non_response), False, metadata['ORR'])
    #
    n = dict()
    orr = dict()
    orr_ci = dict()

    #
    # for group in groups:
    #     df = metadata[metadata['Group'] == group]
    #     n[group] = len(df)
    #
    #     # ORR and confidence interval
    #     orr[group] = df['ORR'].mean()
    #     orr_ci[group] = proportion_confint(sum(df['ORR']), len(df), method='normal')
    #     print(group, orr[group], orr_ci[group])

    group_0 = vector[groups[0]][0]
    group_0_negative = vector[groups[0]][1]
    group_1 = vector[groups[1]][0]
    group_1_negative = vector[groups[1]][1]
    orr[groups[0]] = group_0 / (group_0 + group_0_negative)
    orr[groups[1]] = group_1 / (group_1 + group_1_negative)
    orr_ci[groups[0]] = proportion_confint(group_0, group_0 + group_0_negative, method='normal')
    orr_ci[groups[1]] = proportion_confint(group_1, group_1 + group_1_negative, method='normal')

    odds_ratio = (group_0 / group_0_negative) / (group_1 / group_1_negative)
    se = np.sqrt((1 / group_0) + (1 / group_0_negative) + (1 / group_1) + (1 / group_1_negative))
    # Calculate the 95% confidence interval
    log_odds_ratio = np.log(odds_ratio)
    lower_ci = np.exp(log_odds_ratio - 1.96 * se)
    upper_ci = np.exp(log_odds_ratio + 1.96 * se)

    # Print the results
    print(f"{groups[0]}/{groups[1]}")
    print(orr_ci)
    print(f"Odds ratio: {odds_ratio:.4f}")
    print(f"95% confidence interval: ({lower_ci:.4f}, {upper_ci:.4f})")

    def calculate_diff_ORR_CI(orr_A, orr_B, n_A, n_B):
        diff = orr_A - orr_B
        # Standard error for difference in proportions
        se = np.sqrt(orr_A * (1 - orr_A) / n_A + orr_B * (1 - orr_B) / n_B)
        # 95% confidence interval using normal approximation
        z = norm.ppf(1 - 0.05 / 2)
        ci_low = diff - z * se
        ci_high = diff + z * se
        return diff, (ci_low, ci_high)

    #
    diff, ci_diff = calculate_diff_ORR_CI(orr[groups[0]], orr[groups[1]], 49, 50)
    a = [f'odd ratio :{odds_ratio:.2f}',  # f'p_value:{p_value:.2f}'
         f'{groups[0]} {orr[groups[0]] * 100:.2f}',
         f'{groups[1]} {orr[groups[1]] * 100:.2f}', f'diff:{diff:.4f}',
         f'ci_diff{ci_diff[0]:.4f}-{ci_diff[1]:.4f}',
         # f'odd ratio strat :{odds_ratio_strat:.2f}', f'p_value strat:{p_value_strat:.2f}'
         ]
    # for group in groups:
    #     print(group, orr[group], orr_ci[group])

    # Calculate odds ratio
    # Fisher Exact Test to compare ORR between treatment arms
    # contingency_table = pd.crosstab(resp['ORR'], resp['Group'])
    # odds_ratio, p_value = fisher_exact(contingency_table, alternative='two-sided')
    # # Calculate 95% confidence interval for the odds ratio
    # count = contingency_table.values.flatten()
    # ci_low, ci_high = proportion_confint(count[:2], count[:2].sum(), alpha=0.05, method='normal')
    #
    # # Calculate odds ratio and p-value using Fisher's exact test
    # contingency_table = pd.crosstab(resp['ORR'], resp['Group'])
    # odds_ratio, p_value = fisher_exact(contingency_table, alternative='two-sided')
    #
    # # Flatten contingency table counts for OR calculation
    # a, b, c, d = contingency_table.values.flatten()
    # # Standard error for log(OR)
    # se_log_or = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    #
    # # 95% CI for log(OR)
    # z = 1.96  # Z-score for 95% confidence
    # log_or = np.log(odds_ratio)
    # ci_low_log = log_or - z * se_log_or
    # ci_high_log = log_or + z * se_log_or
    #
    # # Convert CI from log scale back to original scale
    # ci_low = np.exp(ci_low_log)
    # ci_high = np.exp(ci_high_log)
    #
    # # Print results
    # print('__' * 50)
    # print("Odds ratio: {:.2f} ({:.2f}, {:.2f})".format(odds_ratio, ci_low, ci_high))
    # print("p-value: {:.4f}".format(p_value))
    # print('__' * 50)
    #
    # # Difference in ORR with normal approximation confidence interval

    # print('__' * 50)
    # print("Odds ratio: {:.2f} ({:.2f}, {:.2f})".format(diff, ci_diff[0], ci_diff[1]))
    # print('__' * 50)
    #
    # def strat_mantel_haenszel(tables):
    #     # Perform Mantel-Haenszel test (stratified analysis)
    #     mh_test = StratifiedTable(tables)
    #     odds_ratio = mh_test.oddsratio_pooled
    #     p_value = mh_test.test_null_odds().pvalue
    #     return odds_ratio, p_value
    #
    # tables = list()
    # strata = ['Age group', 'Gender', 'Primary cancer', 'If lung', 'ECOG PS', 'Presence of ECM',
    #           'Number of BM', 'Sizes of BM', 'DS-GPA', 'Immunotherapy', 'Corticosteroids',
    #           'Hippocampal sparing']

    # for strat in strata:
    #     x = metadata[strat].unique()
    #     for valeur in x:
    #         if str(valeur) == 'nan':
    #             continue
    #         df_filter_0 = df_0[df_0[strat] == valeur]
    #         df_filter_1 = df_1[df_1[strat] == valeur]
    #         # Count occurrences of ORR == 1 and ORR == 0
    #         orr_0_pos = (df_filter_0['ORR'] == 1).sum()  # ORR == 1 for group 0
    #         orr_0_neg = (df_filter_0['ORR'] == 0).sum()  # ORR == 0 for group 0
    #         orr_1_pos = (df_filter_1['ORR'] == 1).sum()  # ORR == 1 for group 1
    #         orr_1_neg = (df_filter_1['ORR'] == 0).sum()  # ORR == 0 for group 1
    #         # Append the 2x2 contingency table to tables
    #         tables.append([[orr_0_pos, orr_0_neg],
    #                        [orr_1_pos, orr_1_neg]])
    #
    # # strat_mantel_haenszel(tables)
    # valid_tables = [table for table in tables if np.sum(table) > 0]
    # if len(valid_tables) > 0:
    #     odds_ratio_strat, p_value_strat = strat_mantel_haenszel(valid_tables)
    # print(odds_ratio_strat, p_value_strat)

    return a


# def responses_rate_plot(database, options={}, **kwargs):
#     # TODO: which metastases?
#     (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
#      stat_analysis, list_colors) = merge_options(options, **kwargs)
#     if groups is None:
#         metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date)
#         groups = sorted(list(metadata['Group'].dropna().unique()))
#
#     # df = database_responses(database, metric, criteria=criteria, population=population)
#     patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')
#
#     if visits is None:
#         visits = list(patients_response['Session'].unique())
#
#     figure = Figure(len(groups), sharey=True)
#     axs = figure.get_axes().reshape(-1)
#     colors = figure.get_colors(list_colors)
#     colors_rep = [colors[i] for i in [2, 0, 1, 3]]
#     barwidth = 0.35
#
#     labels = ['CR', 'PR', 'SD', 'PD']
#
#     for g, group in enumerate(groups):
#         resp_g = patients_response[patients_response['Group'] == group]
#         n_g = len(resp_g.index.unique())
#
#         for v, visit in enumerate(visits):
#             resp = resp_g[resp_g['Session'] == visit]
#
#             rates = np.array([list(resp['Response']).count(i) for i in labels])
#             rates = 100 * rates / n_g
#
#             for i, label in enumerate(labels):
#                 axs[g].bar(v, rates[i], barwidth, bottom=rates[:i].sum(), color=colors_rep[i])
#
#             axs[g].bar(v, 100 - rates.sum(), barwidth, bottom=rates.sum(), color="gray", alpha=.5)
#             axs[g].bar(v, rates[:3].sum(), barwidth, linestyle='--', fill=False, linewidth=2, edgecolor='k', alpha=.8)
#
#         axs[g].set_title(groups[g])
#         axs[g].set_xticks(np.arange(len(visits)))
#         axs[g].set_xticklabels(visits)
#         axs[g].set_xlabel('Session')
#
#     axs[0].set_ylabel('Rates of responses (%)')
#
#     for i, label in enumerate(labels, start=1):
#         axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
#     axs[-1].plot(np.nan, np.nan, linestyle='--', color='k', label="DC")
#
#     figure.config()
#     axs[-1].legend(loc='upper left', bbox_to_anchor=(1, 0.95))
#     if save_figure:
#         figure.save(os.path.join(database.folders['figures'], 'Responses_rates.png'))
#         figure.save(os.path.join(database.folders['figures'], 'Responses_rates.svg'))
#     return figure


def disease_control_plot(database, plot='DC', options={}, **kwargs):
    # TODO: which metastases?
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    if plot == 'DC':
        label = 'DC_time'
    elif plot == 'DR':
        label = 'DR_time'
    else:
        warnings.warn("Invalid 'plot' argument, replaced by Disease Control ('DC')!")
        label = 'DC_time'

    df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
                                            adjust_pfs=adjust_pfs, criteria=criteria)
    df_time_to_event = df_time_to_event[['Patient', 'Group', 'Event_Time', 'Event']]

    if groups is None:
        groups = sorted(list(df_time_to_event['Group'].dropna().unique()))

    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    if visits is None:
        visits = list(patients_response['Session'].unique())

    DC_rate = np.ndarray((len(groups), len(visits)))
    DR_rate = np.ndarray((len(groups), len(visits)))
    for g, group in enumerate(groups):
        df_g = patients_response[patients_response['Group'] == group]
        met_g = df_time_to_event[df_time_to_event['Group'] == group]
        n_g = len(df_g.index.unique())

        for v, visit in enumerate(visits):
            n_censored = (
                    (met_g['Event_Time'] <= visit_to_time(visits[v], unit='months')) & (met_g['Event'] == 0)).sum()

            rates = np.array(
                [list(df_g[df_g['Session'] == visits[v]]['Response']).count(i) for i in ['CR', 'PR', 'SD', 'PD']])

            if (n_g - n_censored) > 0:
                DC_rate[g, v] = 100 * rates[:3].sum() / (n_g - n_censored)
                DR_rate[g, v] = 100 * rates[:2].sum() / (n_g - n_censored)
            else:
                DC_rate[g, v] = np.nan
                DR_rate[g, v] = np.nan

    data = pd.DataFrame([], columns=['Patient', 'Group', 'DC_time', 'DR_time'])
    for patient in patients_response.index.unique():
        idx = len(data)
        data.at[idx, 'Patient'] = patient
        data.at[idx, 'Group'] = df_time_to_event[df_time_to_event['Patient'] == patient]['Group'].values[0]

        df_p = patients_response.loc[[patient]].sort_values('Event_Time').reset_index()

        if 'PD' in list(df_p['Response']):
            loc_pd = df_p[df_p['Response'] == 'PD'].index[0]

            if loc_pd == 0:
                data.at[idx, 'DC_time'] = 0
            else:
                data.at[idx, 'DC_time'] = df_p['Event_Time'][loc_pd - 1]
        else:
            loc_pd = None
            # TODO: can remove censored patient
            if not \
                    ((df_time_to_event[df_time_to_event['Patient'] == patient]['Event_Time'] < (
                            0.95 * followup_time)) & (
                             df_time_to_event[df_time_to_event['Patient'] == patient]['Event'] == 0)).values[0]:
                data.at[idx, 'DC_time'] = df_time_to_event[df_time_to_event['Patient'] == patient]['Event_Time'].values[
                    0]
            else:
                data.at[idx, 'DC_time'] = np.nan

        if ('PR' in list(patients_response.loc[patient, 'Response'])) | (
                'CR' in list(patients_response.loc[patient, 'Response'])):
            if not \
                    ((df_time_to_event[df_time_to_event['Patient'] == patient]['Event_Time'] < (
                            0.95 * followup_time)) & (
                             df_time_to_event[df_time_to_event['Patient'] == patient]['Event'] == 0)).values[0]:
                loc_pd = (df_p[(df_p['Response'] == 'PR') | (df_p['Response'] == 'CR')]).index[-1]
                data.at[idx, 'DR_time'] = df_p['Event_Time'][loc_pd]
            else:
                data.at[idx, 'DR_time'] = 0
        else:
            data.at[idx, 'DR_time'] = np.nan

    data[data[['DC_time', 'DR_time']] < 0] = 0

    figure = Figure(2, nb_columns=1)
    axs = figure.get_axes().reshape(-1)
    colors = figure.get_colors(list_colors)
    barwidth = 0.75

    sns.boxplot(ax=axs[1], x=data[label], y=data['Group'], order=groups, orient="h", width=0.5, whis=[0, 100])
    sns.swarmplot(ax=axs[1], x=data[label], y=data['Group'], order=groups, color=".25")

    for g, group in enumerate(groups):
        if plot == 'DC':
            axs[0].bar(np.arange(0, len(DC_rate[g])) + (g * 2 - 1) * barwidth / 4, DC_rate[g],
                       barwidth / 2, color=colors[g])
        elif plot == 'DR':
            axs[0].bar(np.arange(0, len(DR_rate[g])) + (g * 2 - 1) * barwidth / 4, DR_rate[g],
                       barwidth / 2, color=colors[g])

        x = data[data['Group'] == group][label].median()
        axs[1].text(x, g - barwidth / 4 - 0.1, '%.1f' % x, horizontalalignment='center')

        axs[0].bar(np.nan, np.nan, barwidth, color=colors[g], label=groups[g])

    axs[0].set_xticks(np.arange(len(visits)))
    axs[0].set_xticklabels(visits)
    axs[0].set_xlabel('Session')
    if plot == 'DC':
        axs[0].set_ylabel('Disease control rate (%)')
        axs[1].set_xlabel('Disease control time (months)')
    elif plot == 'DR':
        axs[0].set_ylabel('Disease response rate (%)')
        axs[1].set_xlabel('Disease response time (months)')

    figure.config()

    if plot == 'DC':
        name = 'Disease_control'
    elif plot == 'DR':
        name = 'Disease_response'
    else:
        name = ""
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], f'{name}.png'))
        figure.save(os.path.join(database.folders['figures'], f'{name}.svg'))

    return figure


def responses_rate_bar_count(database, options={}, **kwargs):
    """
     Plot a bar chart showing the rates of different responses (CR, PR, SD, PD) for each group.
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date)
    metadata = metadata[metadata["End of follow-up date"].notna()]
    metadata = metadata[['Patient', 'Group']]

    if groups is None:
        groups = sorted(metadata['Group'].dropna().unique().tolist())

    # Get response data from the database
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    if visits is None:
        visits = patients_response['Session'].unique().tolist()

    # Set up the figure and axes
    figure = Figure(1, sharey=True)
    axs = figure.get_axes().reshape(-1)
    colors = figure.get_colors(list_colors)
    colors_rep = [colors[i] for i in [2, 0, 1, 3]]
    barwidth = 0.35
    space_size = 0.1  # Specify the space size between bars

    labels = ['CR', 'PR', 'SD', 'PD']

    for g, group in enumerate(groups):
        resp_g = patients_response[patients_response['Group'] == group]
        n_g = len(resp_g.index.unique())
        rates_ratio_sum = np.zeros(len(labels))  # Initialize sum of rates as zeros array

        for v, visit in enumerate(visits[:-1]):
            resp = resp_g[resp_g['Session'] == visits[-v - 1]]
            if v != 0:
                # Exclude patients already counted in previous visits to avoid duplication
                resp = resp[~resp.index.isin(patient_to_remove)]
            patient_to_remove = resp.index

            # Count the occurrences of each patients_response label
            rates = np.array([resp['Response'].tolist().count(i) for i in labels])
            rates_ratio_sum += rates

        # Normalize the rates to percentages
        total_sum = np.sum(rates_ratio_sum) / 100
        rates_ratio_sum /= total_sum

        # Calculate the x positions for the bars with spacing
        x_positions = np.arange(len(labels)) + (barwidth + space_size) * g
        if g == 0:
            axs[0].bar(x_positions, rates_ratio_sum, barwidth, color=colors_rep, hatch='/')
            axs[0].bar(np.NAN, np.NAN, color='Grey', hatch='//', label=f'{groups[g]}, n={n_g}')
        else:
            axs[0].bar(x_positions, rates_ratio_sum, barwidth, color=colors_rep)
            axs[0].bar(np.NAN, np.NAN, color='Grey', label=f'{groups[g]}, n={n_g}')

    # Set x-axis ticks and labels
    axs[0].set_xticks(x_positions - (barwidth + space_size) / 2)
    custom_xtick_labels = [f'{label}' for label in labels]
    axs[0].set_xticklabels(custom_xtick_labels)
    axs[0].set_xlabel('Response')
    axs[0].set_ylabel('Rates of responses (%)')

    # Add legend for groups and responses
    for i in range(1, len(labels) + 1):
        axs[0].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])

    figure.config()
    axs[0].legend(loc='upper left', bbox_to_anchor=(1, 0.95))

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Responses_rate_bar_count.png'))
        figure.save(os.path.join(database.folders['figures'], 'Responses_rate_bar_count.svg'))


#
def responses_rate_zone(database, options, objective="ORR", **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    # Retrieve metadata from the database
    df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
                                            adjust_pfs=adjust_pfs, criteria=criteria)

    df_time_to_event['Event_Time'] = df_time_to_event['Event'] * df_time_to_event['Event_Time']
    df_time_to_event['Event_Time'].replace(0, np.nan, inplace=True)
    # visits = visits[:-1]
    visits_with_baseline = ['Baseline'] + visits
    # Iterate over each visit value and compare it with 'Event_Time' column. Add Session for the death.
    for i, v in enumerate(visits_with_baseline):
        next_visit = visits_with_baseline[i + 1] if i < len(visits_with_baseline) - 1 else 'NA'
        threshold = 0 if v == 'Baseline' else int(v[1:]) / 4 if v[0] == 'W' else int(v[1:])
        df_time_to_event.loc[df_time_to_event['Event_Time'] > threshold, 'Session Death'] = next_visit

    # Get unique groups if not provided
    if groups is None:
        groups = sorted(list(df_time_to_event['Group'].dropna().unique()))

    # Retrieve data for responses from the database
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    # Make sure df_time_to_event and df got the same patient.
    df_time_to_event = df_time_to_event[df_time_to_event['Patient'].isin(patients_response.index.unique())]
    metadata = database.get_metadata(population=population)
    # Get unique visits if not provided
    if visits is None:
        visits = list(patients_response['Session'].unique())

    # Initialize the figure and axes
    figure = Figure(len(groups), sharey=True)
    figure.set_figsize((1.5, 1.125))
    axs = figure.get_axes().reshape(-1)

    # Set colors for each category
    colors = figure.get_colors()
    colors_rep = [colors[i] for i in [2, 0, 1, 3]]  # Categories for responses
    colors_rep.append('#DCDCDC')
    labels = ['CR', 'PR', 'SD', 'PD', 'Health status\ndeterioration']

    # Dictionary to store data for each visit
    visit_data = {}
    # Dictionary to store number of patients for each visit
    patient_per_visit = {}

    visit_time_in_months = [int(visit[1:]) / 4 if visit[0] == 'W' else int(visit[1:]) for visit in visits]

    # Assuming we have a function to calculate the standard error
    def calculate_standard_error(data, category):
        """Calculate standard error for a given category's response rate data."""
        std_dev = np.std(data[category])  # Standard deviation of response rates for the category
        sample_size = len(data[category])  # Number of samples in the category
        return std_dev / np.sqrt(sample_size) if sample_size > 0 else 0

    stats = []
    # Iterate over each group
    for g, group in enumerate(groups):
        # Initialize variables
        number_of_death_previously = 0
        if population == "itt":
            # Add number of patients censored before baseline
            number_of_death_previously = metadata[metadata['Group'] == group]['Start'].isna().sum()

        resp_g = patients_response[patients_response['Group'] == group]
        patients_death, patient_outstudy = [], []
        metadata_filter = df_time_to_event[df_time_to_event['Group'] == group]
        metadata_group = metadata[metadata['Group'] == group]
        initial_patients = list(metadata_group.Patient.unique())

        # Iterate over each visit
        for visit in visits:
            # Filter data for the current group and visit. Filter the patient outstudy.
            resp = resp_g[(resp_g['Session'] == visit) & ~(resp_g.index.isin(patient_outstudy))]
            metadata_filter = metadata_filter[~metadata_filter['Patient'].isin(patient_outstudy)]

            # Retrieve IDs for deceased patients and patients in study
            ID_patients = metadata_filter[metadata_filter['Session Death'] == visit]
            patients_death += ID_patients.Patient.to_list()
            patient_in_study = resp.index.unique().to_list()

            # Count the deceased patients
            number_of_death = len(ID_patients)

            patient_irm_dead = list(set(patients_death) & set(patient_in_study))
            # Check patients death and in study to avoid any double counts. Take only death as element.
            if patient_irm_dead:
                print(patient_irm_dead)
                print('Error a patient with a IRM and death at the same session')
                resp = resp[~resp.index.isin(patient_irm_dead)]

            # Retrieve all the patient outside the study. (Outside study if not dead and no IRM)
            patient_outstudy = [patient for patient in initial_patients if
                                patient not in patients_death and patient not in patient_in_study]

            # Calculate response rates. Add Death number (cumulative total)
            rates_responses = np.array([list(resp['Response']).count(i) for i in labels])
            rates = np.append(rates_responses[:4], number_of_death_previously + number_of_death)
            number_of_death_previously += number_of_death
            number_of_patient_in_study = rates.sum()

            # Store data for the current visit
            visit_data[visit] = 100 * rates / number_of_patient_in_study
            patient_per_visit[visit] = number_of_patient_in_study
            print(group, visit, sum(visit_data[visit][:2]))
            # Append relevant data (event rates and number of patients) for later HR and OR calculation
            stats.append((group, visit, sum(rates[:2]), number_of_patient_in_study))

        # Initialize bottom values for filling between categories
        bottom = np.zeros(len(visits))

        if objective == 'DCR':
            category_objective = 'SD'
            response_to_keep = ['CR', 'PR', 'SD']
        else:
            category_objective = 'PR'
            response_to_keep = ['CR', 'PR']

        # Plot fill between categories for each visit
        for i, category in enumerate(labels):
            category_data = [visit_data[visit][i] for visit in visits]
            axs[g].fill_between(visit_time_in_months, bottom, bottom + category_data, alpha=0.75, color=colors_rep[i])
            # Calculate standard error for the current category

            if category == category_objective:
                if stat_analysis:
                    DR = rates[:len(response_to_keep)].sum()
                    resp_g = patients_response[patients_response['Group'] == group]
                    n_g = len(resp_g.index.unique())
                    # Calculate the proportion for the DRs (for STD calculation)
                    prop = DR / 100  # Convert back to a proportion (between 0 and 1)

                    # 1. Calculate the standard error for the DR (√p(1−p)/n )
                    std_error = np.sqrt(prop * (1 - prop) / 50) * 100  # STD in percentage

                    axs[g].errorbar(visit_time_in_months, bottom + category_data, yerr=10, fmt='o', color='black',
                                    capsize=1, alpha=0.5)
                # Plot a dashed line at the top of the "PR" category
                pr_top = bottom + category_data  # Calculate the top edge of the "PR" fill area
                axs[g].plot(visit_time_in_months, pr_top, '--', color="black",
                            linewidth=1.5)  # Dashed line on top of PR
            bottom += category_data

        # Set title and labels for the current group subplot
        axs[g].set_title(f'{groups[g]} (n={len(initial_patients)})')
        axs[g].set_xlabel('Session')

        # Set x-ticks and labels
        axs[g].set_xticks([x for x in visit_time_in_months])
        axs[g].set_xticklabels([f'{visit} \n(n={patient_per_visit[visit]})' for visit in visits])
        axs[g].margins(x=0, y=0)

        # Create offset transform by 5 points in x direction
        dx = 5 / 72.
        dy = 1 / 72.
        offset = matplotlib.transforms.ScaledTranslation(dx, dy, figure.figure.dpi_scale_trans)
        for label in axs[g].xaxis.get_majorticklabels():
            label.set_transform(label.get_transform() + offset)

    def calculate_diff_ORR_CI(orr_A, orr_B, n_A, n_B):
        diff = orr_A - orr_B
        # Standard error for difference in proportions
        se = np.sqrt(orr_A * (1 - orr_A) / n_A + orr_B * (1 - orr_B) / n_B)
        # 95% confidence interval using normal approximation
        z = norm.ppf(1 - 0.05 / 2)
        ci_low = diff - z * se
        ci_high = diff + z * se
        return diff, (ci_low, ci_high)

    #

    # After the loop ends, calculate HR and OR for the two groups
    group_1_stats = [stat for stat in stats if stat[0] == groups[0]]
    # Stats for group 1
    group_2_stats = [stat for stat in stats if stat[0] == groups[1]]  # Stats for group 2

    # Initialize lists to store HR and OR values
    HR_values = []
    OR_values = []
    diff_values = []
    orr = {}
    orr_ci = {}
    # Calculate HR and OR for each visit based on the statistics stored
    for visit in visits:
        # Find stats for both groups for the current visit
        group_1_stat = [stat for stat in group_1_stats if stat[1] == visit][0]
        group_2_stat = [stat for stat in group_2_stats if stat[1] == visit][0]
        orr[groups[0]] = group_1_stat[2] / group_1_stat[3]
        orr[groups[1]] = group_2_stat[2] / group_2_stat[3]
        orr_ci[groups[0]] = proportion_confint(group_1_stat[2], group_1_stat[3], method='normal')
        orr_ci[groups[1]] = proportion_confint(group_2_stat[2], group_2_stat[3], method='normal')

        odds_ratio = (group_1_stat[2] / (group_1_stat[3] - group_1_stat[2])) / (
                group_2_stat[2] / (group_2_stat[3] - group_2_stat[2]))
        se = np.sqrt((1 / group_1_stat[2]) + (1 / (group_1_stat[3] - group_1_stat[2])) + (1 / group_2_stat[2]) + (
                1 / (group_2_stat[3] - group_2_stat[2])))
        # Calculate the 95% confidence interval
        log_odds_ratio = np.log(odds_ratio)
        lower_ci = np.exp(log_odds_ratio - 1.96 * se)
        upper_ci = np.exp(log_odds_ratio + 1.96 * se)

        # Print the results
        print(f"{groups[0]}/{groups[1]}")
        print(orr_ci)
        print(f"Odds ratio: {odds_ratio:.4f}")
        print(f"95% confidence interval: ({lower_ci:.4f}, {upper_ci:.4f})")
        # Extract the number of events (CR + PR) and total patients in study
        event_rate_group_1 = group_1_stat[2]  # Sum of CR + PR as percentage
        number_of_patient_in_study_1 = group_1_stat[3]

        event_rate_group_2 = group_2_stat[2]
        number_of_patient_in_study_2 = group_2_stat[3]

        # Event rate (percent) to proportion (0-1 scale)
        event_rate_group_1 = event_rate_group_1 / 100
        event_rate_group_2 = event_rate_group_2 / 100

        # Calculate Hazard Ratio (HR) - the ratio of event rates
        HR = event_rate_group_1 / event_rate_group_2

        # Calculate Odds Ratio (OR) - Odds for each group
        odds_group_1 = event_rate_group_1 / (1 - event_rate_group_1)
        odds_group_2 = event_rate_group_2 / (1 - event_rate_group_2)

        OR = odds_group_1 / odds_group_2

        # Store the results
        HR_values.append((visit, HR))
        OR_values.append((visit, OR, f'{lower_ci:.4f}', f'{upper_ci:.4f}'))

        diff, ci_diff = calculate_diff_ORR_CI(orr[groups[0]], orr[groups[1]], group_1_stat[3], group_2_stat[3])
        # Print the results for each visit
        print(f"Visit: {visit}")
        print(f"HR (Group 1 vs Group 2): {HR:.2f}")
        print(f"OR (Group 1 vs Group 2): {OR:.2f}")
        print(f'ci_diff{ci_diff[0]:.4f}-{ci_diff[1]:.4f}')
        diff_values.append((visit, f'{diff * 100:.3f}% ({ci_diff[0] * 100:.1f}-{ci_diff[1] * 100:.1f})'))

    # Optionally, create DataFrames for HR and OR for visualization
    # HR_df = pd.DataFrame(HR_values, columns=["Visit", "HR"])
    OR_df = pd.DataFrame(OR_values, columns=["Visit", "OR", 'lower_ci', 'upper_ci'])
    diff_df = pd.DataFrame(diff_values, columns=["Visit", "Diff"])
    # print("Hazard Ratios (HR):")
    # print(HR_df)

    print("Odds Ratios (OR):")
    print(OR_df)
    print("Diff:")
    print(diff_df)

    # Set y-label
    axs[0].set_ylabel('Rates of responses (%)')

    # Plot legend
    for i in range(1, len(labels) + 1):
        axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
    axs[-1].plot(np.nan, np.nan, linestyle='--', color='k', label="DR")
    figure.config()

    # Place legend outside the plot box
    axs[-1].legend(loc='upper left', bbox_to_anchor=(1.05, 0.95))

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.png'))
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.svg'))
    return figure


def hazard_ratio_comparison(database, options, event="OS", **kwargs):
    # Extraction des paramètres depuis options et kwargs
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure,
     adjust_pfs, population_text, stat_analysis, list_colors) = merge_options(options, **kwargs)
    # Données factices pour exemple (à remplacer par les données réelles de `database`)
    # data_40 = {
    #     'Temps': ["ITT", "Favorable prognosis", "ECM ø"],
    #     'HR_OS': [1.0, 0.85, 0.8],
    #     'CI_OS_min': [0.9, 0.7, 0.65],
    #     'CI_OS_max': [1.1, 1.0, 0.95],
    #     'HR_iPFS': [1.0, 0.9, 0.85],
    #     'CI_iPFS_min': [0.85, 0.75, 0.7],
    #     'CI_iPFS_max': [1.15, 1.05, 1.0],
    #     'nb_patients': [40, 30, 10]
    # }
    data_70 = {
        'Temps': ["ITT", "Favorable prognosis", "ECM ø"],
        'HR_OS': [0.78, 0.57, 0.26],
        'CI_OS_min': [0.42, 0.29, 0.07],
        'CI_OS_max': [1.47, 1.12, 1.01],
        'OS_test': ["*", "*", ''],
        'HR_iPFS': [0.66, 0.51, 0.35],
        'CI_iPFS_min': [0.38, 0.29, 0.12],
        'CI_iPFS_max': [1.13, 0.92, 1.03],
        'PFS_test': ['', '', ''],
        'nb_patients': [70, 59, 22]
    }
    data_100 = {
        'Temps': ["ITT", "Favorable prognosis", "ECM ø"],
        'HR_OS': [0.95, 0.74, 0.38],
        'CI_OS_min': [0.55, 0.41, 0.12],
        'CI_OS_max': [1.66, 1.34, 1.21],
        'OS_test': ['', '*', ''],
        'HR_iPFS': [0.80, 0.68, 0.40],
        'CI_iPFS_min': [0.51, 0.42, 0.18],
        'CI_iPFS_max': [1.26, 1.10, 0.93],
        'PFS_test': ['', '', ''],
        'nb_patients': [100, 82, 33]
    }
    datasets = [data_70, data_100]
    population_text = ["Cut-off 70 Patients", "Cut-off 100 Patients"]
    # Conversion des données en tableaux NumPy

    # Création de la figure avec un sous-graphe pour chaque groupe
    figure = Figure(1, sharey=True)
    # figure.set_figsize((1.5, 1.125))
    ax = figure.get_axes().reshape(-1)[0]  # Transformation pour itérer facilement
    colors = figure.get_colors(list_colors)  # Récupération des couleurs pour chaque groupe
    delta = 0
    for i, data in enumerate(datasets):
        # Conversion des données en tableaux NumPy
        temps_labels = data['Temps']
        temps_indices = np.arange(len(temps_labels)) + delta
        hr_os = np.array(data['HR_OS'])
        OS_test = np.array(data['OS_test'])
        ci_os_min = np.array(data['CI_OS_min'])
        ci_os_max = np.array(data['CI_OS_max'])
        hr_ipfs = np.array(data['HR_iPFS'])
        PFS_test = np.array(data['PFS_test'])
        ci_ipfs_min = np.array(data['CI_iPFS_min'])
        ci_ipfs_max = np.array(data['CI_iPFS_max'])
        delta_text = -0.1 if i == 0 else +0.1
        if event == 'OS':
            # Tracer les HR et intervalles de confiance pour OS (décalé de +0.1)
            ax.errorbar(temps_indices, hr_os,
                        yerr=[hr_os - ci_os_min, ci_os_max - hr_os],
                        fmt='o', capsize=10, label=population_text[i], color=colors[i], alpha=0.8)
            for j in range(len(temps_labels)):
                ax.text(temps_indices[j], ci_os_min[j] - 0.05, f"n={data['nb_patients'][j]}",
                        color=colors[i], alpha=0.8,
                        fontsize=10, ha='center', va='center')

                ax.text(temps_indices[j] + delta_text, hr_os[j] - 0.004, f"{hr_os[j]}", rotation=0,
                        color=colors[i], alpha=0.8, fontsize=10, ha='center', va='center')
                ax.text(temps_indices[j], ci_os_max[j] + 0.02, f"{OS_test[j]}", rotation=0,
                        color=colors[i], alpha=0.8, fontsize=15, ha='center', va='center')
        elif event == 'PFS':
            # Tracer les HR et intervalles de confiance pour iPFS (décalé de -0.1)
            ax.errorbar(temps_indices, hr_ipfs,
                        yerr=[hr_ipfs - ci_ipfs_min, ci_ipfs_max - hr_ipfs],
                        fmt='o', capsize=10, label=population_text[i], color=colors[i])
            for j in range(len(temps_labels)):
                ax.text(temps_indices[j], ci_ipfs_min[j] - 0.05, f"n={data['nb_patients'][j]}", color=colors[i],
                        alpha=0.8,
                        fontsize=10, ha='center', va='center')
                ax.text(temps_indices[j] + delta_text, hr_ipfs[j] - 0.004, f"{hr_ipfs[j]:.2f}", rotation=0,
                        color=colors[i], alpha=0.8, fontsize=10, ha='center', va='center')
                ax.text(temps_indices[j], ci_ipfs_max[j] + 0.1, f"{PFS_test[j]}", rotation=0,
                        color=colors[i], alpha=0.8, fontsize=30, ha='center', va='center')

        if i == 0:
            ax.set_ylabel("Hazard Ratio (HR)")
        delta += 0.15
    # Légende
    # Ligne de référence pour HR = 1
    figure.fontsize = {'title': 18, 'labels': 16, 'text': 12, 'legend': 12, 'ticks': 16}
    ax.axhline(y=1, color='black', linestyle='--', linewidth=0.8)
    ax.set_ylim(0, 2)
    ax.set_xlim(min(temps_indices) - 0.5, max(temps_indices) + 0.3)
    ax.set_title(event)

    ax.set_xticks(temps_indices - 0.1)
    ax.set_xticklabels(temps_labels)
    ax.legend(title="Criteria")
    ax.set_xlabel("Population")
    # plt.tight_layout()

    # Récupération de la figure courante
    # figure = plt.gcf()
    figure.config()
    # for ax in axs:
    ax.grid(False, axis='x')
    ax.grid(True, axis='y')

    # Sauvegarde de la figure si nécessaire
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.png'))
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_zone.svg'))

    return figure


def responses_rates_side_by_side(database, options, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    # Retrieve df_time_to_event from the database
    df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
                                            adjust_pfs=adjust_pfs, criteria=criteria)
    df_time_to_event['Event_Time'] = df_time_to_event['Event'] * df_time_to_event['Event_Time']
    df_time_to_event['Event_Time'].replace(0, np.nan, inplace=True)

    # Add Baseline to the visits
    visits_with_baseline = ['Baseline'] + visits
    # Iterate over each visit value and compare it with 'Time' column. Add Session for the death.
    for i, v in enumerate(visits_with_baseline):
        next_visit = visits_with_baseline[i + 1] if i < len(visits_with_baseline) - 1 else 'NA'
        threshold = 0 if v == 'Baseline' else int(v[1:]) / 4 if v[0] == 'W' else int(v[1:])
        df_time_to_event.loc[df_time_to_event['Event_Time'] > threshold, 'Session Death'] = next_visit

    # Get unique groups if not provided
    if groups is None:
        groups = sorted(list(df_time_to_event['Group'].dropna().unique()))

    # Retrieve data for responses from the database
    # patients_response = database_responses(database, metric, criteria=criteria, population=population)
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    # Make sure df_time_to_event and patients_response got the same patient. #TODO verify database
    df_time_to_event = df_time_to_event[df_time_to_event['Patient'].isin(patients_response.index.unique())]

    # Get unique visits if not provided
    if visits is None:
        visits = list(patients_response['Session'].unique())

    # Initialize the figure and axes
    figure = Figure(len(groups))
    figure.set_figsize((1.5, 1))
    axs = figure.get_axes().reshape(-1)

    # Set colors for each category
    colors = figure.get_colors(list_colors)
    colors_rep = [colors[i] for i in [2, 0, 1, 3]]  # Categories for responses
    colors_rep.append('#DCDCDC')
    labels = ['CR', 'PR', 'SD', 'PD', 'Death']

    # Dictionary to store data for each visit
    visit_data = {}
    # Dictionary to store number of patients for each visit
    patient_per_visit = {}
    rates_n = {}

    # Iterate over each group
    for g, group in enumerate(groups):
        # Initialize variables
        number_of_death_previously = 0
        resp_g = patients_response[patients_response['Group'] == group]
        initial_patients = list(df_time_to_event[df_time_to_event['Group'] == group].Patient.unique())
        patients_death, patient_outstudy = [], []
        metadata_filter = df_time_to_event[df_time_to_event['Group'] == group]

        # Iterate over each visit
        for visit in visits:
            # Filter data for the current group and visit. Filter the patient outstudy.
            resp = resp_g[(resp_g['Session'] == visit) & ~(resp_g.index.isin(patient_outstudy))]
            metadata_filter = metadata_filter[~metadata_filter['Patient'].isin(patient_outstudy)]

            # Retrieve IDs for deceased patients and patients in study
            ID_patients = metadata_filter[metadata_filter['Session Death'] == visit]
            patients_death += ID_patients.Patient.to_list()
            patient_in_study = resp.index.unique().to_list()

            # Count the deceased patients
            number_of_death = len(ID_patients)

            patient_irm_dead = list(set(patients_death) & set(patient_in_study))
            # Check patients death and in study to avoid any double counts.
            if patient_irm_dead:
                print(patient_irm_dead)
                print('Error a patient with a IRM and death at the same session')
                resp = resp[~resp.index.isin(patient_irm_dead)]

            # Retrieve all the patient outside the study. (Outside study if not dead and no IRM)
            patient_outstudy = [patient for patient in initial_patients if
                                patient not in patients_death and patient not in patient_in_study]

            # Calculate response rates. Add Death number (cumulative total)
            rates_responses = np.array([list(resp['Response']).count(i) for i in labels])
            rates = np.append(rates_responses[:4], number_of_death_previously + number_of_death)
            number_of_death_previously += number_of_death
            number_of_patient_in_study = rates.sum()

            # Store data for the current visit
            visit_data[visit] = 100 * rates / number_of_patient_in_study
            rates_n[visit] = rates
            patient_per_visit[visit] = number_of_patient_in_study

        # Initialize bottom values for filling between categories
        bottom = np.zeros(len(visits))

        # Plot fill between categories for each visit
        for i, category in enumerate(labels):
            category_data = [visit_data[visit][i] for visit in visits]
            rat = [rates_n[visit][i] for visit in visits]

            axs[g].barh(visits, category_data, color=colors_rep[i], left=bottom)

            for j, v in enumerate(visits):
                if rat[j] == 0:
                    continue
                axs[g].text(bottom[j] + category_data[j] // 2, v, rat[j], ha='center', va='center')

            bottom += category_data
            # Annotate each bar with the corresponding rate

            # Set title and labels for the current group subplot
        axs[g].set_title(f'{groups[g]} (n={len(initial_patients)})')
        # Set x-label
        axs[g].set_yticks([x for x in visits])
        axs[g].set_yticklabels([f'{visit} \n(n={patient_per_visit[visit]})' for visit in visits])

        axs[g].margins(x=0, y=0)
        axs[g].set_xlabel('Rates of responses (%)')

        if g == 0:
            axs[g].set_xlim([0, 100])
            axs[g].invert_xaxis()
        else:
            # axs[g].invert_xaxis()
            axs[g].set_xlim([100, 0])
            axs[g].invert_xaxis()
            axs[g].tick_params(axis='y', labelright=True, labelleft=False)
        axs[g].invert_yaxis()

    # Plot legend
    for i in range(1, len(labels) + 1):
        axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
    # Set y-label
    axs[0].set_ylabel('Sessions')

    # Place legend outside the plot box
    axs[-1].legend(loc='upper left', bbox_to_anchor=(1.10, 0.95))

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'responses_rates_side_by_side.png'))
        figure.save(os.path.join(database.folders['figures'], 'responses_rates_side_by_side.svg'))
    return figure
