import datetime
import os

import numpy as np
import pandas as pd
from pandas import ExcelWriter

from clinlib.displaying import Figure
from functions.utils.utils import visit_to_time

import matplotlib.pyplot as plt
from functions.utils.utils import merge_options


def data_compliance(database, window=None, options={}, **kwargs):
    """ Calculates and visualizes data compliance metrics for a given database.
    Returns:
        object: A figure object displaying data compliance histograms.
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population=population)
    metadata['End'] = metadata['End'].fillna(datetime.datetime.now())
    metadata['Time'] = (metadata['End'] - metadata['Start']).dt.days

    times = np.array(visit_to_time(visits))

    patients_data = database.get_patients_data(population=population, label_map=metric)
    patients = patients_data.Patient.unique()
    delta = pd.DataFrame([], columns=visits)
    compliance = pd.DataFrame([], columns=visits)
    for pat in patients:
        volume = patients_data[patients_data['Patient'] == pat]

        if not volume.empty and len(volume['Time'].dropna()) > 0:
            visits_patient = [v in list(volume['Session']) if visit_to_time(v) < metadata.loc[
                metadata['Patient'] == pat, 'Time'].values[0] else np.nan for v in visits]
            dt = (volume[volume['Session'] == 'Baseline']['Study'].values[0] -
                  metadata.loc[metadata['Patient'] == pat, 'Start'].values[0]) / np.timedelta64(1, 'D')

            times_patient = np.array(
                [volume.loc[volume['Session'] == v]['Time'].values[0] if v in list(volume['Session']) else np.nan for v
                 in visits])

            delta = pd.concat((delta, pd.DataFrame([times_patient + dt - times], columns=visits)))
            compliance = pd.concat((compliance, pd.DataFrame([visits_patient], columns=visits)))

    delta.mean()
    delta.std()

    acquired = (compliance == True).sum()
    missing = (compliance == False).sum()
    100 * missing / (missing + acquired)

    figure = Figure(len(visits), nb_columns=len(visits), sharex=True, sharey=True)
    axs = figure.get_axes()[0]
    colors = figure.get_colors(list_colors)

    m = int(np.ceil(np.nanmax(np.abs(delta.values))))
    for v, visit in enumerate(visits):
        if window is None:
            axs[v].hist(delta[visits[v]], range=(-m, m), bins=2 * m + 1)
        else:
            val = delta[visits[v]].dropna()
            idx = np.abs(val) <= window
            axs[v].hist(val[idx], range=(-m, m), bins=2 * m + 1, color=colors[2],
                        label='In window: n={} ({:.1f}%)'.format(idx.sum(), 100 * idx.sum() / len(val)))
            axs[v].hist(val[~idx], range=(-m, m), bins=2 * m + 1, color=colors[3],
                        label='Out of window: n={} ({:.1f}%)'.format((~idx).sum(), 100 * (~idx).sum() / len(val)))

        axs[v].set_title('{}\n({} missing / {} acquired)'.format(visit,
                                                                 missing.loc[visit], acquired.loc[visit]))
        if v == 0:
            axs[v].set_ylabel('Nber of MRI visits')
        axs[v].set_xlim((-m, m))
        axs[v].set_xlabel('Delta compared to target (days)')

    figure.config()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Data_compliance.png'))
        figure.save(os.path.join(database.folders['figures'], 'Data_compliance.svg'))
    return figure


def visualize_metastases_comparison(database, method='Sum', plot_type="violon", options={}, **kwargs):
    """
    This function compares the number, volume, and diameter of metastases between two groups,
    based on the specified method and plot type. (At baseline time)

    Args:
        database (Database): An instance of the database containing patient data.
        method (str, optional): The method of comparison.  [Sum, Mean, Count]. Default is 'Sum'.
        plot_type (str, optional): The type of plot to generate.  [violon, box, scatter]. Default is 'violin'.
        options (dict, optional): Additional options for data analysis. Default is None.
        **kwargs: Additional keyword arguments.

    Returns:
        A plot (scatter, box or violon plot with the number or sizes of metastases)
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population)
    data = database.get_data(patient_ids=metadata.Patient)

    # Filter data for baseline sessions
    data = data[data['VOI'] != 'Norm']
    data_baseline = data[data['Session'] == 'Baseline']

    # Transform the values in eq mm
    data_baseline.loc[data_baseline['Map'] == "Product", 'Value'] **= 0.5
    data_baseline.loc[data_baseline['Map'] == "Volume", 'Value'] **= (1 / 3)
    data_baseline.loc[data_baseline['Map'] == "Volume", 'Value'] *= 10

    # Initialise variable
    number_value = {}
    n_patient = {}
    column_to_analyse = ['Diameter', 'Product', 'Volume']

    # Iterate through all the columns to analyze, group and aggregate data to calculate count and mean
    for map in column_to_analyse:
        # Group by patient and calculate statistics for each patient
        aggregated_data = data_baseline[data_baseline['Map'] == map].groupby('Patient').agg(
            Count=('Map', 'count'),
            Mean=('Value', 'mean'),
            Std=('Value', 'std'),
            Min=('Value', 'min'),
            Max=('Value', 'max'),
            Sum=('Value', 'sum')
        )
        # Merge with metadata to include the 'Group' information
        merged_data = aggregated_data.merge(metadata[['Patient', 'Group']], left_index=True, right_on='Patient',
                                            how='left')
        # Store the merged_data in the number_value dictionary
        n_patient[map] = merged_data['Group'].value_counts()
        number_value[map] = merged_data

    def plot_data(number_value, method='Sum', plot_type='scatter'):
        figure = Figure(len(number_value.keys()), sharex=False,
                        sharey=True)
        figure.set_figsize((1, 0.75))
        axes = figure.get_axes().flatten()
        colors = figure.get_colors(list_colors)

        for i, (map_name, map_data) in enumerate(number_value.items()):
            ax = axes[i]
            ax.set_title(map_name)

            if plot_type == 'scatter':
                ax.set_xlabel('Count of metastases')
                for group, color in zip(groups, colors):
                    group_data = map_data[map_data['Group'] == group]
                    ax.scatter(group_data['Count'], group_data[method], label=group, color=color, alpha=0.75)
                    ax.grid(True, alpha=0.2)
                ax.legend()

            elif plot_type == 'box':
                for j, group in enumerate(groups):
                    group_data = map_data[map_data['Group'] == group]
                    box_color = colors[j]
                    box_stats = ax.boxplot(group_data[method], widths=0.5, positions=[j], patch_artist=True,
                                           boxprops=dict(facecolor=box_color, color='black', alpha=0.75), )
                    # Extracting median value from boxplot statistics
                    median = box_stats['medians'][0].get_ydata()[0]
                    # Add median value to the graph
                    ax.text(j, median, f'{median:.2f}', ha='center', va='bottom', color='black')
                    ax.set_xticks(range(len(groups)))
                    ax.set_xticklabels([f'{group} n={n_patient[map_name][group]}' for group in groups])
                    ax.grid(True, alpha=0.2)

            elif plot_type == 'violon':
                for j, group in enumerate(groups):
                    box_color = colors[j]
                    group_data = map_data[map_data['Group'] == group]
                    # Create violin plot with specified color for each group
                    violin = ax.violinplot(group_data[method], positions=[j], showmedians=True)
                    # Annotate median on each violin
                    for pc in violin["bodies"]:
                        pc.set_facecolor(box_color)
                        pc.set_edgecolor("black")
                        pc.set_alpha(0.5)
                    median = group_data[method].median()
                    ax.text(j, median, f'{median:.2f}', ha='center', va='bottom', color='black')
                    plt.sca(ax)
                    plt.xticks(range(len(groups)), [
                        f'{group} \n(n={n_patient[map_name][group]})'
                        f'\ntotal of lesions={number_value[map_name][number_value[map_name]["Group"] == group]["Count"].sum()}'
                        for group in groups])
                    ax.grid(True, alpha=0.2)
        if method == 'Count':
            text_y_label = "Count of metastases"
        else:
            text_y_label = f'{method} (eq mm)'
        axes[0].set_ylabel(text_y_label)

        return figure

    figure = plot_data(number_value, method=method, plot_type=plot_type)
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], f'Metastases_Comparison_{plot_type}_{method}.png'))
    return figure


def response_test(database, cols=None, options=None, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    if cols is None:
        cols = ['computed RANO', 'RANO']

    patients_data = database.get_patients_data(population=population)
    patients_data = patients_data[patients_data['Map'].isin(cols) & (patients_data['Session'] != "Baseline")]

    filtered_data, filtered_data_x = filter_dataframes(patients_data, ['Session', 'Patient'])

    filtered_data = filtered_data.replace({"PsPD": "PD"})
    filtered_data_x = filtered_data_x.replace({"PsPD": "PD"})
    filter_similarity = filtered_data['Response'] == filtered_data_x['Response']
    similarity = (filter_similarity).value_counts()
    filtered_data_x[~filter_similarity]['Patient']
    # Calculate the number of similar and dissimilar responses
    n_similar = similarity[True]
    n_dissimilar = similarity[False]
    n_total = len(filtered_data)
    # Create a bar plot of the response counts for filtered_data_x
    percent_match = similarity[True] / len(filtered_data) * 100

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)

    labels = [f'Similarity (n={n_similar})', f'Disparity (n={n_dissimilar})']
    # Create a pie chart of the response match counts
    ax.pie([percent_match, 100 - percent_match], labels=labels, autopct='%1.1f%%', colors=colors)

    # Add a title to the plot
    plt.title(f'Response similarity between {", ".join(cols)} in {database.options["name"]} (n = {n_total})')

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], "Rate_similarity.png"))
        figure.save(os.path.join(database.folders['figures'], "Rate_similarity.svg"))
    return figure


def filter_dataframes(data, columns):
    """
    Filters two dataframes based on common values in specified columns.

    This function takes in two dataframes, df1 and df2, and a list of columns to compare, and returns filtered versions of the dataframes that only include rows where the values in the specified columns appear in both dataframes.

    Args:
        df1 (pandas.DataFrame): The first dataframe to filter.
        df2 (pandas.DataFrame): The second dataframe to filter.
        columns (list): A list of column names to compare between the two dataframes.

    Returns:
        tuple: A tuple containing the filtered versions of df1 and df2, respectively.
    """
    common_pairs = set(zip(*[data[0][col] for col in columns])).intersection(
        set(zip(*[data[1][col] for col in columns])))

    filtered_df1 = data[0][data[0][columns].apply(tuple, axis=1).isin(common_pairs)].reset_index(drop=True)
    filtered_df2 = data[1][data[1][columns].apply(tuple, axis=1).isin(common_pairs)].reset_index(drop=True)

    return filtered_df1, filtered_df2


def metadata_quality_missing(database, col_to_analyze_data_missing=None, options=None, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    trial_name = database.options.get('name', 'None').lower()
    if col_to_analyze_data_missing is None:
        if trial_name == 'nanogbm':
            col_to_analyze_data_missing = ['Group', 'Age', 'KPS', 'ECOG', 'Date of diagnosis', 'Multifocal', 'Biopsy',
                                           'Mutation IDH1', 'Mutation IDH2', 'MGMT']

        else:
            col_to_analyze_data_missing = ['Group', 'Age']

    metadata = database.get_metadata(population)
    metadata.set_index('Patient', inplace=True)
    cutoff_datetime = datetime.strptime(cutoff_date, '%d/%m/%Y')
    metadata['delta'] = ((metadata['End'].fillna(cutoff_datetime)) - metadata['Start'])

    visits = {'W11': 77, 'W23': 161, 'W35': 245, 'M3': 335, 'M6': 425, 'M9': 515, 'M12': 605}

    metadata['visits_expected'] = 0
    number_patient = {}
    # Iterate through each row of the DataFrame
    for index, row in metadata.iterrows():

        # Get the delta value for the current row
        delta = row['delta']

        # Iterate through each visit and update the "visits_expected" column if the delta value is greater than the visit day value
        for visit, visit_days in visits.items():
            if delta.days >= visit_days:
                metadata.at[index, 'visits_expected'] += 1
                if visit not in number_patient:
                    number_patient[visit] = 0
                number_patient[visit] += 1

    metadata['visits_expected'] = metadata['visits_expected'].replace(0, None)

    # Filter the metadata DataFrame to include only the columns of interest
    metadata_filtered = metadata[col_to_analyze_data_missing]

    # Calculate the percentage of missing data for each column
    missing_data_count = len(metadata_filtered) - metadata_filtered.isna().sum()
    missing_data_percentage = missing_data_count / len(metadata_filtered) * 100

    # Create a DataFrame with the missing data percentage and the number of missing elements
    missing_data_df = pd.DataFrame({
        'Data (%)': missing_data_percentage,
        'Actual/Expected (n)': missing_data_count,
    }, index=missing_data_percentage.index)

    missing_data_df['visits_expected'] = len(metadata_filtered)
    missing_data_df['Actual/Expected'] = missing_data_df.apply(
        lambda row: f'(n={int(row["Actual/Expected"])}/{int(row["visits_expected"])})', axis=1)

    # Only one significant digit.
    missing_data_df['Data (%)'] = missing_data_df['Data (%)'].round(1)
    missing_data_df['Actual/Expected'] = missing_data_df['Actual/Expected'].str.replace("nan", "0").str.replace(
        "None", "0")
    missing_data_df = missing_data_df.drop('visits_expected', axis=1)

    metadata_transposed = metadata_filtered.T

    # Calculate the number of available information elements for each patient
    metadata_filtered = metadata_filtered.reset_index()
    metadata = metadata.reset_index()
    metadata_filtered = metadata_filtered.merge(metadata[['Patient', 'visits_expected']], on='Patient', how='inner')

    patient_info_count = len(metadata_transposed) - metadata_transposed.isna().sum()
    patient_info_count = patient_info_count.replace(0, None)

    patient_info_percentage = patient_info_count / metadata_filtered.set_index('Patient')['visits_expected'] * 100
    patient_info_percentage = patient_info_percentage.replace(np.NaN, 0)

    missing_columns_per_patient = metadata_transposed.T.isna().apply(lambda row: row[row].index.tolist(), axis=1)

    # Create a DataFrame with the available information percentage and the number of available elements for each patient
    patient_info_df = pd.DataFrame({
        'Data (%)': patient_info_percentage.round(decimals=2),
        'Actual/Expected (n)': patient_info_count,
        'Missing col name': missing_columns_per_patient,
    })

    patient_info_df['Actual/Expected'] = patient_info_df['Actual/Expected'].replace(np.NaN, 0)
    metadata_filtered = metadata_filtered.replace(np.NaN, 0).set_index('Patient')
    patient_info_df['visits_expected'] = metadata_filtered['visits_expected']
    # Update the 'Number' column to display the number of available elements as a fraction
    patient_info_df['Actual/Expected (n)'] = patient_info_df.apply(
        lambda row: f'n={row["Actual/Expected (n)"]}/{row["visits_expected"]}' if pd.notnull(
            row['Actual/Expected (n)']) else '', axis=1)

    patient_info_df = patient_info_df.sort_values('Data (%)', ascending=False)
    if save_figure:
        with pd.ExcelWriter(os.path.join(database.folders['figures'], "data_quality.xlsx")) as writer:
            # Save the missing_data_df to the first sheet named 'Missing Data'
            missing_data_df.to_excel(writer, sheet_name='Missing Data')

            # Save the patient_info_df to the second sheet named 'Patient Info'
            patient_info_df.to_excel(writer, sheet_name='Patient Info')
            # Calculate the maximum length of text in each column

        missing_data_df = missing_data_df.reset_index()
        patient_info_df = patient_info_df.reset_index()

        fig, ax = render_mpl_table_2(missing_data_df, header_columns=0, col_width=3)
        fig.savefig(os.path.join(database.folders['figures'], "missing_metadata.png"))

        fig, ax = render_mpl_table_2(patient_info_df.iloc[:, :-2], header_columns=0, col_width=3)
        fig.savefig(os.path.join(database.folders['figures'], "patient_info_metadata.png"))

    return missing_data_df


def render_mpl_table_2(data, col_width=8.0, row_height=0.625, font_size=14,
                       header_color='#40466e', row_colors=['#f1f1f2', 'w'], edge_color='w',
                       bbox=[0, 0, 1, 1], header_columns=0,
                       ax=None, **kwargs):
    if ax is None:
        size = (np.array(data.shape[::-1]) + np.array([0, 1])) * np.array([col_width, row_height])
        fig, ax = plt.subplots(figsize=size)
        ax.axis('off')
    mpl_table = ax.table(cellText=data.values, bbox=bbox, colLabels=data.columns, cellLoc='center', **kwargs)

    mpl_table.auto_set_font_size(False)
    mpl_table.set_fontsize(font_size)

    for k, cell in mpl_table._cells.items():
        cell.set_edgecolor(edge_color)
        if k[0] == 0 or k[1] < header_columns:
            cell.set_text_props(weight='bold', color='w')
            cell.set_facecolor(header_color)
        else:
            cell.set_facecolor(row_colors[k[0] % len(row_colors)])
            if k[1] == 0:  # Set the alignment of the first column to the left
                cell.set_text_props(horizontalalignment='left')
        # Add percentage bars in the specified column
        # if  data.columns[k[1]] == 'Data (%)' and k[0] > 0:
        #     percentage_value = data.iloc[k[0] - 1]['Data (%)']  # Skip header row
        #     bar_width = percentage_value / 100  # Normalize percentage to 0-1
        #
        #     # Get the cell's bounding box (position and size)
        #     cell_bbox = cell.get_bbox()
        #
        #     # Correct placement of the bar in the second column (index 1)
        #     bar_height = row_height * 0.6  # Height of the bar (slightly smaller than the row height)
        #     bar_left = cell_bbox.x0 + 0.1  # Add some padding from the left of the cell
        #     bar_top = cell_bbox.y0 + row_height / 2 - bar_height / 2  # Center the bar vertically
        #
        #     # Plot the bar inside the table cell using the correct x and y position
        #     ax.barh( bar_width,k[0] - 1, color='#56B4E7', height=bar_height, left=bar_left, align='center')
    return ax.get_figure(), ax


def data_quality(database, quality_to_analyze="MRI", groupby_center=False, options=None, **kwargs):
    """Create two tables. One summary table with quality Scan and another one, with the quality per patient.
    quality_to_analyze = "MRI or response"""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    # Transform the cutoff date to an actual time stamp
    cutoff_datetime = pd.to_datetime(cutoff_date, dayfirst=True)

    if quality_to_analyze.lower() == "mri":
        col = metric
    elif quality_to_analyze.lower() == "response":
        col = criteria
    else:
        print("ERROR : please choose MRI or response. \nMRI scan are selected for this analysis")
        col = metric

    # Initialize data/metadata
    patients_data = database.get_patients_data(col, population=population)
    metadata = database.get_metadata(population)

    metadata.set_index('Patient', inplace=True)
    metadata['delta'] = ((metadata['End'].fillna(cutoff_datetime)) - metadata['Start'])

    # Variable'M3': 335, 'M6': 425, 'M9': 515,
    visits_to_time = {'W6': 42, 'W11': 77, 'W23': 161, 'W35': 245, 'M3': 91, 'M6': 182, 'M9': 274, 'M12': 365,
                      'M15': 457, 'M18': 548, 'M24': 730}
    number_patient = {}

    # Create a new column called "visits_expected" and initialize it to zero
    metadata['visits_expected'] = 0

    # Iterate through each row of the DataFrame
    for index, row in metadata.iterrows():
        # Get the delta value for the current row
        delta = row['delta']

        # Iterate through each visit and update the "visits_expected" column if the delta value is greater than the visit day value
        for visit in visits:
            if delta.days >= visits_to_time[visit]:
                metadata.at[index, 'visits_expected'] += 1
                if visit not in number_patient:
                    number_patient[visit] = 0
                number_patient[visit] += 1

    # Theorical visit per patient per session. Replace 0 by None to avoid divide by 0
    metadata['visits_expected'] = metadata['visits_expected'].replace(0, None)

    # Count the actual visits per patient per session.
    # session_counts = (patients_data.groupby('Patient')['Session'].nunique() - 1).clip(lower=0)
    #
    # # Calculated the ratio (actual/theorical)
    # ratios = (session_counts) / metadata['visits_expected'] * 100
    #
    # # Merge metadata with the actual count of visits
    # metadata = metadata.merge(session_counts, on='Patient', how="left")
    # metadata['Session'] = metadata['Session'].fillna(0).astype('int')
    #
    # # Transform the column to a string with this shape  "(n=actual/expected)"
    # metadata['Actual/Expected'] = metadata.apply(
    #     lambda row: f'(n={row["Session"]}/{row["visits_expected"]})', axis=1)
    #
    # # Create the dataframe with ratio, and the actual/expected per patient.
    # data_quality_MRI = pd.DataFrame({
    #     'Data (%)': ratios,
    #     'Actual/Expected': metadata['Actual/Expected'],
    # }, index=ratios.index)
    #
    # # Replace Nan by 0
    # data_quality_MRI = data_quality_MRI.replace(np.NaN, 0)
    #
    # # Sort values by percentage. #Todo sort values with the (actual/expected after percentage)
    # data_quality_MRI = data_quality_MRI.sort_values('Data (%)', ascending=False)
    #
    # # Only one significant digit.
    # data_quality_MRI['Data (%)'] = data_quality_MRI['Data (%)'].round(1)
    # data_quality_MRI['Actual/Expected'] = data_quality_MRI['Actual/Expected'].str.replace("nan", "0").str.replace(
    #     "None", "0")
    #
    # theoretical_counts = pd.Series(number_patient)
    #
    # # Count the actual MRI scan per session. Add the visits index of the theorical.
    # actual_counts = patients_data.Session.value_counts().reindex(theoretical_counts.index, fill_value=0)
    # percentages = actual_counts / theoretical_counts * 100
    #
    # # Create the dataframe for the summary quality.
    # comparison = pd.DataFrame({
    #     'Session': percentages.index,
    #     'Actual': actual_counts.values,
    #     'Theoretical': theoretical_counts.values,
    #     'Percentage (%)': percentages.values.round(1)
    # })
    #
    # # Transform the column to a string with this shape  "(n=actual/expected)"
    # comparison['Actual/Expected'] = comparison.apply(
    #     lambda row: f'(n={row["Actual"]}/{row["Theoretical"]})', axis=1)
    #
    # # Filter only the column usefull.
    # comparison = comparison[['Session', 'Actual/Expected', 'Percentage (%)']]
    # fig1, ax = render_mpl_table_2(data_quality_MRI.reset_index(), header_columns=0, col_width=3)
    # fig2, ax = render_mpl_table_2(comparison, header_columns=0, col_width=3)
    # if save_figure:
    #     # Create the patient data quality table.
    #     fig1.savefig(os.path.join(database.folders['figures'], f"patient_info_{criteria}.png"))
    #     # Create the summary table.
    #     fig2.savefig(os.path.join(database.folders['figures'], f"summary_{criteria}.png"))
    #
    # x = {'MRI': fig1, 'Response': fig2}
    results = {}

    if groupby_center:
        # Group by center and analyze each center separately
        centers = metadata['Center'].unique()
        for center in centers:
            # Filter metadata and patient data for the current center
            center_metadata = metadata[metadata['Center'] == center]
            center_patients = patients_data[patients_data['Patient'].isin(center_metadata.index)]
            # Create a new column called "visits_expected" and initialize it to zero
            center_metadata['visits_expected'] = 0
            number_patient = {}
            # Iterate through each row of the DataFrame
            for index, row in center_metadata.iterrows():
                # Get the delta value for the current row
                delta = row['delta']

                # Iterate through each visit and update the "visits_expected" column if the delta value is greater than the visit day value
                for visit in visits:
                    if delta.days >= visits_to_time[visit]:
                        center_metadata.at[index, 'visits_expected'] += 1
                        if visit not in number_patient:
                            number_patient[visit] = 0
                        number_patient[visit] += 1

            # Theorical visit per patient per session. Replace 0 by None to avoid divide by 0
            center_metadata['visits_expected'] = center_metadata['visits_expected'].replace(0, None)
            # Perform analysis for the center
            result = _analyze_group(database, center_patients, center_metadata, number_patient, criteria,
                                    save_figure, center)
            results[center] = result
    else:
        # Perform analysis for the overall dataset
        result = _analyze_group(database, patients_data, metadata, number_patient, criteria,
                                save_figure, center=None)
        results = result  # No need to nest in a dictionary for overall analysis

    return results if groupby_center else results.get(quality_to_analyze)
    # return x[quality_to_analyze]


def _analyze_group(database, group_patients, group_metadata, number_patient, criteria,
                   save_figure, center=None):
    # Calculate session counts
    session_counts = (group_patients.groupby('Patient')['Session'].nunique() - 1).clip(lower=0)

    # Calculate the ratio (actual/theoretical)
    ratios = session_counts / group_metadata['visits_expected'] * 100

    # Merge metadata with the actual count of visits
    group_metadata = group_metadata.merge(session_counts, on='Patient', how="left")
    group_metadata['Session'] = group_metadata['Session'].fillna(0).astype('int')

    # Transform the column to a string with this shape "(n=actual/expected)"
    group_metadata['Actual/Expected'] = group_metadata.apply(
        lambda row: f'n={row["Session"]}/{row["visits_expected"]}', axis=1)

    # Create the dataframe with ratio and actual/expected per patient
    data_quality_MRI = pd.DataFrame({
        'Data (%)': ratios,
        'Actual/Expected': group_metadata['Actual/Expected'],
    }, index=ratios.index)

    # Replace NaN with 0
    data_quality_MRI = data_quality_MRI.replace(np.NaN, 0)

    # Sort values by percentage
    data_quality_MRI = data_quality_MRI.sort_values('Data (%)', ascending=False)

    # Round to one significant digit
    data_quality_MRI['Data (%)'] = data_quality_MRI['Data (%)'].round(1)
    data_quality_MRI['Actual/Expected'] = data_quality_MRI['Actual/Expected'].str.replace("nan", "0").str.replace(
        "None", "0")

    # Create the theoretical counts and actual counts per session
    theoretical_counts = pd.Series(number_patient)
    actual_counts = group_patients.Session.value_counts().reindex(theoretical_counts.index, fill_value=0)
    percentages = actual_counts / theoretical_counts * 100

    # Create the dataframe for the summary quality
    comparison = pd.DataFrame({
        'Session': percentages.index,
        'Actual': actual_counts.values,
        'Theoretical': theoretical_counts.values,
        'Percentage (%)': percentages.values.round(1)
    })

    # Transform the column to a string with this shape "(n=actual/expected)"
    comparison['Actual/Expected'] = comparison.apply(
        lambda row: f'n={row["Actual"]}/{row["Theoretical"]}', axis=1)

    # Filter only the useful columns
    comparison = comparison[['Session', 'Actual/Expected', 'Percentage (%)']]

    # Render the tables for the current group (center or overall)
    fig1, ax = render_mpl_table_2(data_quality_MRI.reset_index(), header_columns=0, col_width=3)
    fig2, ax = render_mpl_table_2(comparison, header_columns=0, col_width=3)
    # Add text at the bottom of the figure
    if center is not None:
        center_label = f"Center: {center}"
        # Adjust the text position to appear below the table
        fig2.text(0.5, 0.01, center_label, ha='center', va='bottom', fontsize=10)

    if True:
        center_label = center if center is not None else "overall"
        # Save the patient data quality table
        fig1.savefig(os.path.join(database.folders['figures'], f"patient_info_{criteria}_{center_label}.png"))
        # Save the summary table
        fig2.savefig(os.path.join(database.folders['figures'], f"summary_{criteria}_{center_label}.png"))

    return {'MRI': fig1, 'Response': fig2}
    # data = {
    #     # 'T1/2 (min)': [1, 78, 156, 240, 314, 420, 624, 1248, 1440],
    #     'h': [0, 1, 1.3, 2.6, 4, 5.2, 7, 10.4, 20.8, 24],
    #     'AGuiX': [None, 100, 50, 25, 18.75000, 12.5, 9.37500, 6.25, 3.125, 2.34375],
    #     'rapport T/C': [None, 21.6, None, None, 18.1, None, 14.5, None, None, 16]
    # }
    #
    #
    # df = pd.DataFrame(data)
    #
    # # df['AGuiX'] = df['AGuiX'].interpolate(method='linear')
    #
    # # Extrapolate missing values at the end
    # # df['rapport T/C'] = df['rapport T/C'].interpolate(method='linear', limit_area='inside')
    # # df['[AGuiX]'] = df['[AGuiX]'].fillna(method='ffill')
    # plt.plot(df['h'], df['AGuiX'], color='blue', label='AGuIX')
    # plt.scatter(df['h'], df['AGuiX'])
    # plt.scatter(df['h'], df['rapport T/C'], color='red', label='T/C')
    # # plt.plot(df['h'], df['rapport T/C'], color='red', label='T/C')
    # plt.xlabel('Time (hour)')
    # plt.ylabel('AGuiX (mg/kg)')
    # plt.legend()
    # plt.grid(True)
    #
    # plt.show()
