import os
from datetime import datetime

# import graphviz
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.dates import MonthLocator, DateFormatter
from scipy.stats import fisher_exact, mannwhitneyu

from clinlib.displaying import Figure
from functions.utils.utils_graph import render_mpl_table
from functions.utils.utils import merge_options


def enrollment_summary(database, options={}, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    nb_patients = len(population)

    metadata = database.get_metadata(population=population)
    metadata = metadata.dropna(subset=['Patient', 'Group'])

    df = pd.DataFrame([], columns=list(groups) + ['Overall'])

    df.loc['Number of patients'] = [(metadata['Group'] == g).sum() for g in groups] + [len(metadata['Group'])]
    df.loc['including censored'] = [metadata['End'][metadata['Group'] == g].isna().sum() for g in groups] + [
        metadata['End'].isna().sum()]

    metadata.loc[metadata['End'].isna(), 'End'] = datetime.now()
    metadata['End'] = metadata['End'].astype(metadata['Start'].dtypes)

    df.loc['Median follow-up (days)'] = [(metadata['End'][metadata['Group'] == g] - metadata['Start'][
        metadata['Group'] == g]).median().days for g in groups] + [
                                            (metadata['End'] - metadata['Start']).median().days]

    list_files = [f.split('.')[0] for f in os.listdir(database.folders['data']) if
                  os.path.isfile(os.path.join(database.folders['data'], f))]
    for i in metadata.index:
        if metadata.loc[i, 'Patient'] in list_files:
            metadata.loc[i, 'File'] = True

            xls = pd.ExcelFile(os.path.join(database.folders['data'], metadata.loc[i, 'Patient'] + '.xlsx'))
            visits = []
            for sheet_name in xls.sheet_names:
                if 'Session' in xls.parse(sheet_name).columns:
                    visits = visits + list(xls.parse(sheet_name)['Session'].unique())
            metadata.loc[i, 'Visits'] = len(set(visits))
            metadata.loc[i, 'Missing'] = 0
        else:
            metadata.loc[i, 'File'] = False
            metadata.loc[i, 'Visits'] = 0
            metadata.loc[i, 'Missing'] = 0

    df.loc['Patient with data'] = [metadata['File'][metadata['Group'] == g].sum() for g in groups] + [
        metadata['File'].sum()]
    df.loc['Number of visits'] = [metadata['Visits'][metadata['Group'] == g].sum() for g in groups] + [
        metadata['Visits'].sum()]

    if nb_patients is not None:
        figure_supp = Figure(1)
        figure_supp.set_figsize((0.5, 0.1))
        ax_supp = figure_supp.get_axes()[0, 0]

        # def hexcolor(value):
        #     if value <= 50:
        #         r, g, b = 255, int(255 * value / 50), 0
        #         lim = 2
        #     else:
        #         r, g, b = int(255 * (100 - value) / 50), 255, 0
        #         lim = 3
        #
        #     return "#%s%s%s" % tuple([hex(c)[lim:].rjust(2, "0") for c in (r, g, b)])

        def hexcolor(value):
            if value <= 50:
                r, g, b = 255, int(255 * value / 50), 0
            else:
                r, g, b = int(255 * (100 - value) / 50), 255, 0

            # Ensure r, g, and b are within the valid range of 0 to 255
            r = max(0, min(255, r))
            g = max(0, min(255, g))
            b = max(0, min(255, b))
            return "#{:02x}{:02x}{:02x}".format(r, g, b)

        prog_val = 100 * df.loc['Number of patients', 'Overall'] / float(nb_patients)

        ax_supp.barh(1, 100, height=1, color="gray", alpha=.3)
        ax_supp.barh(1, prog_val, height=1, color=hexcolor(prog_val))
        ax_supp.set_title("{}% of patients recruited".format(round(prog_val)))

        ax_supp.set_xlim([0, 100])
        ax_supp.set_ylim([0.5, 1.5])
        plt.axis('off')

        if save_figure:
            figure_supp.save(os.path.join(database.folders['figures'], 'StudyEnrollment_progress_bar.png'))
            figure_supp.save(os.path.join(database.folders['figures'], 'StudyEnrollment_progress_bar.svg'))
            figure_supp.close()

    df = df.fillna(0).astype(int)

    figure, ax = render_mpl_table(df, header_columns=1, col_width=3)

    if save_figure:
        figure.savefig(os.path.join(database.folders['figures'], 'StudyEnrollment_progress_table.png'))
        figure.savefig(os.path.join(database.folders['figures'], 'StudyEnrollment_progress_table.svg'))
    return figure


def enrollment_flowchart(database, options={}, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    print('➡️ Enrollment flowchart is not implemented yet (graphviz is not installed/change will be implemented later)')
    # metadata = database.get_metadata(population=population).dropna(subset=['Patient'])
    #
    # if groups is None:
    #     groups = sorted(list(metadata['Group'].dropna().unique()))
    #
    # if database.cutoff_date is not None:
    #     metadata = metadata[metadata['On study date'] <= database.cutoff_date]
    #
    # dot = graphviz.Digraph('enrollment_flowchart', format='png')
    #
    # # Nodes
    # dot.attr('node', {'color': 'lightblue2', 'style': 'filled'})
    # dot.node('inclusion', 'Inclusion (n={})'.format((~metadata['On study date'].isna()).sum()),
    #          shape='box')
    # if 'Study exit reason' in metadata.columns:
    #     if (~metadata['Study exit date'].isna()).sum() > 0:
    #         reasons = metadata['Study exit reason'].dropna().unique()
    #         dot.node('exclusion',
    #                  'Non eligible (n={})\n \n'.format((~metadata['Study exit date'].isna()).sum()) + '\l'.join(
    #                      ['- {} (n={})'.format(r, (metadata['Study exit reason'] == r).sum()) for r in reasons]),
    #                  shape='box')
    #     else:
    #         dot.node('exclusion', 'Non eligible (n={})'.format((~metadata['Study exit date'].isna()).sum()),
    #                  shape='box')
    # else:
    #     dot.node('exclusion', 'Non eligible (n={})'.format((~metadata['Study exit date'].isna()).sum()),
    #              shape='box')
    #
    # dot.node('rando', 'Per-protocol population\nallocation (n={})'.format(
    #     (~metadata['On study date'].isna()).sum() - (~metadata['Study exit date'].isna()).sum()), shape='box')
    #
    # for g, group in enumerate(groups):
    #     dot.node('group%d' % g,
    #              '{} group (n={})\n \n'
    #              '- Completed follow-up (n={})\l'
    #              '- Censored (n={})\l'
    #              ''.format(group,
    #                        ((metadata['Group'] == group) & metadata['Study exit date'].isna()).sum(),
    #                        ((metadata['Group'] == group) & metadata['Study exit date'].isna() & ~metadata[
    #                            'End'].isna()).sum(),
    #                        ((metadata['Group'] == group) & metadata['Study exit date'].isna() & metadata[
    #                            'End'].isna()).sum(),
    #                        ),
    #              shape='box')
    #
    # # Edges
    # dot.edge('inclusion', 'rando')
    # dot.edge('inclusion', 'exclusion')
    #
    # for g, _ in enumerate(groups):
    #     dot.edge('rando', 'group%d' % g)
    #
    # # Publish
    # if save_figure:
    #     dot.render(directory=database.folders['figures'], format='png')
    #     dot.render(directory=database.folders['figures'], format='svg')
    #     os.remove(os.path.join(database.folders['figures'], "enrollment_flowchart.gv"))
    #     if os.path.exists(os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.png")):
    #         os.remove(os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.png"))
    #     if os.path.exists(os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.svg")):
    #         os.remove(os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.svg"))
    #     os.rename(os.path.join(database.folders['figures'], "enrollment_flowchart.gv.png"),
    #               os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.png"))
    #     os.rename(os.path.join(database.folders['figures'], "enrollment_flowchart.gv.svg"),
    #               os.path.join(database.folders['figures'], "StudyEnrollment_flowchart.svg"))
    # return dot


def demographic_characteristics(database, list_selected, check_missing_data=False, options={}, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    metadata = database.get_metadata(population=population).dropna(subset=['Group'])
    if len(groups) > 2:
        groups = groups[:2]
    metadata = metadata[metadata['Group'].isin(groups)]
    df = pd.DataFrame([], columns=list(groups) + ['P-value'], index=[])

    # Identify columns with only 0, 1, or NaN values
    cols_to_transform = [col for col in metadata.columns if
                         metadata[col].isin([0.0, 1.0, np.NaN]).all()]

    # Apply the transformation to those columns
    for col in cols_to_transform:
        metadata[col] = metadata[col].replace({0: 'No', 1: 'Yes'})

    tot = metadata.Group.value_counts()
    for m in list_selected:
        met = metadata[[m, 'Group']].dropna()
        unique_values = met[m].unique()
        if len(unique_values) > 10:
            if type(unique_values[0]) is str:
                labels = sorted(list(unique_values))
                labels = sorted(labels, key=lambda x: 0 if x == "≤50" else 1)
                if '' in labels:
                    labels.remove('')
                for i in range(0, len(labels)):
                    met_group_m = [met[met["Group"] == g][m] for g in groups]
                    table = [[(labels[i] == data).sum() for data in met_group_m],
                             [(labels[i] != data).sum() for data in met_group_m]]
                    if (np.array(table) > 0).all() & (len(groups) == 2):
                        df.loc['{}: {}'.format(m, labels[i])] = table[0] + [
                            '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                    else:
                        df.loc['{}: {}'.format(m, labels[i])] = table[0] + [np.nan]

            else:
                labels = [np.quantile(met[m], q) for q in [0, 0.25, 0.50, 0.75]]
                for i, label in enumerate(labels):
                    if i == 0:
                        continue
                    met_group_m = [met[met["Group"] == g][m] for g in
                                   groups]  # Store met[met["Group"] == g][m] for each group
                    table = [[((labels[i - 1] <= data) & (data < label)).sum() for data in met_group_m],
                             [(~((labels[i - 1] <= data) & (data < label))).sum() for data in met_group_m]]

                    if (np.array(table) > 0).all() & (len(groups) == 2):
                        df.loc[f'{m}: {labels[i - 1]:.0f}-{labels[i]:.0f}'] = table[0] + [
                            f"{mannwhitneyu(met_group_m[0], met_group_m[1], alternative='two-sided')[1]:.2f}(MW)"]
                    else:
                        df.loc[f'{m}: {labels[i - 1]:.0f}-{labels[i]:.0f}'] = table[0] + [np.nan]
        else:
            labels = sorted(list(unique_values))
            labels = sorted(labels, key=lambda x: 0 if x == "≤50" else 1)
            if '' in labels:
                labels.remove('')
            met_group_m = [met[met["Group"] == g][m] for g in groups]
            table = [[(data == i).sum() for data in met_group_m] for i in labels]

            for i, label in enumerate(labels):
                # if (np.array(table) > 0).all() & (len(groups) == 2):
                #     df.loc['{}: {}'.format(m, str(labels[i]))] = table[i] + [
                #         '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                # else:
                try:
                    label_key = int(label)
                except ValueError:
                    label_key = str(label)

                df.loc[f'{m}: {label_key}'] = table[i] + [np.nan]

    # balance = pd.Series([np.nan] * len(df.index), index=df.index)
    # for i in df.index:
    #     if (df.loc[i][:-1] > 4).all():
    #         balance[i] = round(100 * df.loc[i].values[:-1].std() / df.loc[i].values[:-1].mean(), 1)

    # df.insert(loc=len(df.columns), column='Balance', value=balance)

    df = df.drop(columns='P-value')

    # Add total in the row.
    df = df.T
    tot = dict(metadata.Group.value_counts())
    df.insert(0, 'Total', [tot[groups[0]], tot[groups[1]]])
    df = df.T

    def calculate_percentages(df, groups):
        group0, group1 = groups

        # Calculate initial percentages
        df[f'% {group0}'] = round(df[group0] / (df[group0] + df[group1]) * 100, 1)
        df[f'% {group1}'] = round(df[group1] / (df[group0] + df[group1]) * 100, 1)

        # Iterate through the selected list and recalculate percentages based on subtotals
        for m in list_selected:
            filter_ = df.index.str.contains(m)
            sub_total = df.loc[filter_, [group0, group1]].sum()

            df.loc[filter_, f'% {group0}'] = round(df.loc[filter_, group0] / sub_total[group0] * 100, 1)
            df.loc[filter_, f'% {group1}'] = round(df.loc[filter_, group1] / sub_total[group1] * 100, 1)

        # Reorder and select columns
        columns = [group0, f'% {group0}', group1, f'% {group1}']
        df = df[columns]

        # Ensure data types are consistent
        df[[group0, group1]] = df[[group0, group1]].astype('int')

        return df

    df = calculate_percentages(df, groups)

    def calculate_missing_data(metadata, list_selected):
        missing_percentages = {}
        for m in list_selected:
            missing_count = metadata[m].isna().sum()
            total_count = len(metadata)
            missing_percentage = round((missing_count / total_count) * 100, 1)
            missing_percentages[m] = missing_count
        missing_data = missing_percentages
        return missing_data

    if check_missing_data:
        missing_data = calculate_missing_data(metadata, list_selected)

        df['Missing'] = f'{metadata[list_selected].isna().any(axis=1).sum()} / {len(metadata)}'
        for main_category, missing_count in missing_data.items():
            # Find all rows that start with the main category
            mask = df.index.str.startswith(main_category)
            # Set the missing count for the first row of each main category
            df.loc[mask, 'Missing'] = missing_count
            new_mask = mask & (np.cumsum(mask) > 1)
            # Set to empty string for other rows of the same main category
            df.loc[new_mask & (df['Missing'] != 0), 'Missing'] = f'='
            df.loc[mask & (df['Missing'] == 0), 'Missing'] = '-'

        # Ensure the 'Missing' column is the last one
        cols = df.columns.tolist()
        cols.append(cols.pop(cols.index('Missing')))
        df = df[cols]

    fig_mpl, ax = render_mpl_table(df, header_columns=1, col_width=3)
    # Iterate through each cell in the table
    table = ax.get_children()[0]

    for i, cell in enumerate(table.get_children()):
        if i % (len(df.columns)) != 0:  # Skip the first column
            cell.set_text_props(fontsize=12, ha='center')
    # df.to_excel(os.path.join(database.folders['figures'], 'Study_enrollment.xlsx'))

    figure = Figure(1)
    figure.fig(fig_mpl)
    # figure.config()

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'StudyEnrollment_demographic_characteristics.png'))
        figure.save(os.path.join(database.folders['figures'], 'StudyEnrollment_demographic_characteristics.svg'))

    return figure


def data_description(database, list_selected, options={}, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population=population).dropna(subset=['Group'])
    metadata = metadata[list_selected]

    figure = Figure(len(list_selected), nb_columns=len(list_selected))
    axs = figure.get_axes().reshape(-1)

    for a, list_sel in enumerate(list_selected):
        m = list_sel
        df = pd.DataFrame([], columns=list(groups) + ['P-value'], index=[])

        met = metadata[m].dropna()
        if len(met.unique()) > 10:
            if type(met.unique()[0]) is str:
                labels = list(met.unique())
                if '' in labels:
                    labels.remove('')
                for i in range(0, len(labels)):
                    table = [[(labels[i] == met[groups == g]).sum() for g in groups],
                             [(labels[i] != met[groups == g]).sum() for g in groups]]
                    if (np.array(table) > 0).all() & (len(groups) == 2):
                        df.loc['{}'.format(labels[i])] = table[0] + [
                            '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                    else:
                        df.loc['{}'.format(labels[i])] = table[0] + [np.nan]

            else:
                labels = [round(np.quantile(met, q)) for q in [0, 0.25, 0.50, 0.75, 1]]
                for i in range(1, len(labels)):
                    table = [[((labels[i - 1] <= met[groups == g]) & (met[groups == g] < labels[i])).sum()
                              for g in groups],
                             [(~((labels[i - 1] <= met[groups == g]) & (met[groups == g] < labels[i]))).sum()
                              for g in groups]]
                    if (np.array(table) > 0).all() & (len(groups) == 2):
                        df.loc['{:.2f}-{:.2f}'.format(labels[i - 1], labels[i])] = table[0] + [
                            '{:.2f}(MW)'.format(
                                mannwhitneyu(met[groups == groups[0]], met[groups == groups[1]],
                                             alternative='two-sided')[1])]
                    else:
                        df.loc['{:.2f}-{:.2f}'.format(labels[i - 1], labels[i])] = table[0] + [np.nan]
        else:
            labels = list(met.unique())
            if '' in labels:
                labels.remove('')

            table = [[(met[groups == g] == i).sum() for g in groups] for i in labels]
            for i, _ in enumerate(labels):
                if (np.array(table) > 0).all() & (len(groups) == 2):
                    df.loc['{}'.format(str(i))] = table[i] + [
                        '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                else:
                    df.loc['{}'.format(str(i))] = table[i] + [np.nan]

        df['all'] = df.sum(axis=1)

        axs[a].bar(range(len(df)), df['all'].values)
        axs[a].set_xticks(range(len(df)))
        axs[a].set_xticklabels(df.index, rotation=45, ha='right')
        axs[a].set_ylabel(m)

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Data_description.png'))
        figure.save(os.path.join(database.folders['figures'], 'Data_description.svg'))
    return figure


def count_of_patient_in_follow_up(database, options, **kwargs):
    # TODO ADD THE YEAR
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population)
    metadata['End_of_study'] = metadata['Randomization'] + pd.DateOffset(months=12)
    metadata = metadata[metadata['End'].isna() & ~metadata['End_of_study'].isna()]

    metadata = pd.DataFrame(metadata)
    metadata['End_of_study'] = pd.to_datetime(metadata['End_of_study'])
    # extract the month and year from the dates
    # set the index to the date and resample to get the count of patients by month

    month = metadata['End_of_study'].dt.month
    year = metadata['End_of_study'].dt.year
    counts = metadata.groupby([year, month])['End_of_study'].count()
    # convert the year and month components to a datetime object
    # get the year and month from the index of the counts series
    year = counts.index.get_level_values(0)
    month = counts.index.get_level_values(1)

    # convert the year and month components to a datetime object
    index = pd.to_datetime(year.astype(str) + '-' + month.astype(str), format='%Y-%m')

    # set the datetime object as the index of the counts series
    counts = counts.set_axis(index)

    # print the resulting series

    figure = Figure()
    ax = figure.get_axes()[0, 0]

    # Plotting
    ax.bar(counts.index, counts.values, width=10)
    ax.set_xlabel('Time')
    ax.set_ylabel('Count of patients')

    ax.grid(True, alpha=0.5)  # Increase bottom margin
    ax.set_yticks(range(int(counts.values.min()), int(counts.values.max()) + 1))
    plt.xticks(rotation=45, ha='right')

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Data_description.png'))
        figure.save(os.path.join(database.folders['figures'], 'Data_description.svg'))
    return figure


def end_of_follow_up_trial(database, follow_up_time=[6], additional_line=None, number_of_patient_end=None, options={},
                           **kwargs):
    """
    Calculate and plot the follow-up completion count over time for a clinical trial.

    Args:
        database (Database): A database object containing trial data.
        follow_up_time (list, optional): List of follow-up times in months. Default is [12].
        additional_line (str, optional): Additional line date in 'dd/mm/yyyy' format. Default is None.
        number_of_patient_end (int, optional): Number of patients at the end. Default is None.
        options (dict, optional): Dictionary of options for the analysis. Default is {}.
        **kwargs: Additional keyword arguments.

    Returns:
        Figure: A matplotlib Figure object.
    """
    # Merge options and keyword arguments.
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    follow_up_time.sort()

    # Get trial data and calculate follow-up completion count.
    metadata = database.get_metadata(population)
    metadata = metadata[metadata.Group.isin(groups)]
    metadata['End_of_study'] = metadata['Start'] + pd.DateOffset(months=24)

    SIZE_TOT_POP = len(metadata)

    # TODO add condition to chose either end or follow-up
    metadata = metadata[metadata['End'].isna() & ~metadata['End_of_study'].isna()]

    # Sort the end of the study by date.
    metadata = metadata.sort_values(by='End_of_study')

    # Create figure and axis objects.
    figure = Figure()
    ax = figure.get_axes()[0, 0]
    cumulative_counts_at_additional_date_list = []

    colors = figure.get_colors(list_colors=list_colors)
    for delta in follow_up_time:
        delta_t = pd.Timedelta(days=delta * 30.4)
        metadata["End_of_study_follow_up"] = np.minimum(metadata["End_of_study"], metadata['Start'] + delta_t)

        # Count of patient still in follow-up.
        in_follow_up = SIZE_TOT_POP - len(metadata)

        if in_follow_up <= 0:
            in_follow_up = 0
        # Retrieve the last patient data.
        last_patient = metadata.iloc[-1]

        # Plot follow-up completion count over time.
        def graph(col):
            """
            Plot follow-up completion count over time.

            Args:
                ax (matplotlib.axes.Axes): Axis object for plotting.
                metadata (pd.DataFrame): Metadata containing trial data.
                delta (int): Follow-up time in months.
                in_follow_up (int): Number of patients still in follow-up.
            """
            metadata['Month_Year'] = metadata[col].dt.to_period('D')
            cumulative_counts = metadata.groupby('Month_Year').size().cumsum() + in_follow_up
            if 'expected' in col:
                text = 'DS-GPA estimated follow-up'
            else:
                text = f'{delta}-Month follow-up'
            ax.plot(cumulative_counts.index.to_timestamp(), cumulative_counts.values, marker='o', label=text)
            return cumulative_counts, text

        cumulative_counts, text = graph("End_of_study_follow_up")

        # Draw vertical line at last patient's date

        last_patient_date = last_patient.loc['End_of_study_follow_up']
        middle = sum(cumulative_counts) / len(cumulative_counts)

        # # # Add text to the line
        if not 'hide_last_patient' in kwargs:
            # size_pop = SIZE_TOT_POP if number_of_patient_end >SIZE_TOT_POP else number_of_patient_end
            # index = np.where(cumulative_counts == size_pop)[0]
            ax.axvline(cumulative_counts.index.to_timestamp()[-1], color=colors[2], linestyle='--')
            ax.text(cumulative_counts.index.to_timestamp()[-1], middle,
                    f"Last patient currently in the study\n{last_patient_date.strftime('%B %d, %Y')}",
                    ha='center', va='center', rotation=90, color=colors[2])

        if additional_line is not None:
            additional_date = pd.to_datetime(additional_line, format="%d/%m/%Y")
            # Find the number of patients at this date
            additional_period = additional_date.to_period('D')
            cumulative_counts_at_additional_date = cumulative_counts[cumulative_counts.index <= additional_period].iloc[
                -1]
            cumulative_counts_at_additional_date_list.append(str(cumulative_counts_at_additional_date))

        if number_of_patient_end:
            current_date = pd.Timestamp.now()
            start_date_recent = pd.to_datetime(current_date - pd.DateOffset(months=6))
            average_mean_last_6_month = len(metadata[metadata['Start'] > start_date_recent]) // 6
            start_simulation = pd.to_datetime(last_patient_date).to_period('D')
            cumulative_counts_at_additional_date = cumulative_counts[cumulative_counts.index <= start_simulation].iloc[
                -1]
            start_date = start_simulation.to_timestamp().normalize()
            recruitment_dates = pd.date_range(start=start_date, periods=100, freq='7.5D', normalize=True)
            recruitment_counts = np.arange(cumulative_counts_at_additional_date,
                                           number_of_patient_end + average_mean_last_6_month / 4,
                                           average_mean_last_6_month / 4)

            min_length = min(len(recruitment_dates), len(recruitment_counts))
            recruitment_dates_updated = recruitment_dates[:min_length]
            recruitment_counts = recruitment_counts[:min_length]

            # Plot hypothetical recruitment curve

            if len(recruitment_dates_updated) != 0:
                ax.plot(recruitment_dates_updated, recruitment_counts, linestyle='--', color=colors[1])
                ax.axvline(recruitment_dates_updated.max(), color=colors[1], linestyle='--')
                ax.text(recruitment_dates_updated.max(), middle,
                        f"{number_of_patient_end} patients\n{recruitment_dates_updated.max().strftime('%B %d, %Y')}",
                        ha='center', va='center', rotation=90, color=colors[1])
        else:
            recruitment_dates_updated = 0

    if len(recruitment_dates_updated) != 0:
        ax.plot(np.NaN, np.NaN, linestyle='--', color=colors[1],
                label=f'Hypothetical recruitment\n{average_mean_last_6_month} Patients/Month')

    if additional_line is not None:
        additional_date = pd.to_datetime(additional_line, format="%d/%m/%Y")

        # Ensure the annotation is placed at the correct x-position
        ax.axvline(additional_date, color='grey', linestyle='--', alpha=0.7)

        ax.text(additional_date, middle,
                f"{'/'.join(cumulative_counts_at_additional_date_list)} patients\n{additional_date.strftime('%B %d, %Y')}",
                ha='center', va='center', rotation=90, color='black', alpha=1)
    # Set axis labels and limits
    ax.set_xlabel('Time')
    ax.set_ylabel('Follow-up completion count')
    ax.xaxis.set_major_locator(MonthLocator())
    ax.xaxis.set_major_formatter(DateFormatter('%B %Y'))  # Format: Month Year

    x_limit = datetime.now() - pd.DateOffset(months=5)
    ax.set_xlim(left=x_limit,
                right=max(metadata["End_of_study_follow_up"].max(), recruitment_dates_updated.max()) + pd.DateOffset(
                    months=1))
    ax.legend()
    plt.xticks(rotation=45, ha='right')
    figure.config()

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'end_of_follow_up_trial.png'))
        figure.save(os.path.join(database.folders['figures'], 'end_of_follow_up_trial.svg'))
    return figure


def x(x):
    x = database.get_patients_data(population=population, label_map="Diameter (Committee)")
    x = x[x['Session'] == 'Baseline']
    x[['Patient', 'Value']]
    fig = Figure()
    color = fig.get_colors()
    values = x['Value']

    # Create the figure and axes
    fig, ax = plt.subplots()

    # Plot the histogram
    ax.hist(values, bins=20, color=color[0], edgecolor='white', alpha=0.7)

    # Add labels and title
    ax.set_xlabel('Largest diameter (mm)')
    ax.set_ylabel('Frequency')

    # Calculate min, max, mean, and median
    filtered_values = [value for value in values if value != 0]
    min_value = min(filtered_values)
    max_value = max(values)
    mean_value = sum(values) / len(values)
    median = values.median()

    print(f"Min: {min_value:.1f}, Max: {max_value:.1f}, Mean: {mean_value:.1f}, Median: {median:.1f}")

    # Show and save the plot
    plt.savefig('nanorad2_histogram.png', bbox_inches='tight')  # Save before show
    plt.show()
