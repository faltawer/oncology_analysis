import os

import numpy as np
import plotly.express as px
import pandas as pd
from datetime import datetime
import matplotlib.pyplot as plt

# from functions.figures.response_analysis import database_responses
from functions.utils.utils import get_timetoevent_data
import matplotlib.transforms


def AE_excel(database, options={}, **kwargs):
    groups = kwargs.get("groups") or options.get("groups", None)
    groups = ['50 mg/kg', '75 mg/kg', '100 mg/kg']
    metadata = pd.read_excel(database.resources['metadata'])
    metadata['Group'] = pd.Categorical(metadata['Group'], categories=groups, ordered=True)
    metadata = metadata.sort_values('Group')

    grade_columns = [f'Grade {i}' for i in range(1, 6)]
    # Ensure all grade columns exist and set them to 0 if missing
    for grade_col in grade_columns:
        metadata[grade_col] = metadata.get(grade_col, 0)
    result = metadata.groupby('Group').agg(
        {'Grade 1': 'sum', 'Grade 2': 'sum', 'Grade 3': 'sum', 'Grade 4': 'sum', 'Grade 5': 'sum',
         'AE possibly related to AGuIX': 'sum', 'SAE': 'sum', 'Total AE': 'sum',
         'SAE possibly related to AGuIX': 'sum'}).reset_index()

    result_count = metadata.groupby('Group').agg(
        {'Grade 1': lambda x: (x != 0).sum(),
         'Grade 2': lambda x: (x != 0).sum(),
         'Grade 3': lambda x: (x != 0).sum(),
         'Grade 4': lambda x: (x != 0).sum(),
         'Grade 5': lambda x: (x != 0).sum(),
         'Total AE': lambda x: (x != 0).sum(),
         'AE possibly related to AGuIX': lambda x: (x != 0).sum(),
         'SAE': lambda x: (x != 0).sum(),
         'SAE possibly related to AGuIX': lambda x: (x != 0).sum(),

         }).reset_index()

    group_lengths = metadata['Group'].value_counts().reset_index()
    group_lengths.columns = ['Group', 'Patient']
    group_lengths['Group'] = pd.Categorical(group_lengths['Group'], categories=groups, ordered=True)
    group_lengths = group_lengths.sort_values('Group')
    result_count = pd.merge(result_count, group_lengths, on='Group', how='right')

    # Calculate the percentage for each column
    columns = [col for col in result_count.columns if col not in ['Group', 'Patient']]
    for col in columns:
        result_count[f'{col} Percentage'] = (result_count[col] / result_count['Patient']) * 100
        result_count[f'{col} n: '] = result_count[col]

    df_tableau_vigilance = pd.DataFrame()
    df_tableau_vigilance['Group'] = result['Group']

    for col in columns:
        if col == "Group" or col == 'Patient':
            continue
        data = result[col].astype(str) + ' n=' + result_count[
            f'{col} n: '].astype(str) + ' ' + result_count[f'{col} Percentage'].round(1).astype(str) + '%'
        df_tableau_vigilance[col] = data
    df_tableau_vigilance.set_index('Group', inplace=True)
    df_tableau_vigilance = df_tableau_vigilance.T

    df_tableau_vigilance.to_excel(os.path.join(database.path, "AE_Grade.xlsx"))

    grade = []
    for col in columns:
        for group in result_count['Group']:
            result_filtered = result_count[result_count['Group'] == group]
            count = int(result[result['Group'].eq(group)][col])
            n = int(result_filtered[f'{col} n: '])
            percentage = float(result_filtered[f'{col} Percentage'].round(1))
            grade.append((group, col, count, n, percentage))

    grade_df = pd.DataFrame(grade, columns=['Group', 'Grade', 'count', 'n', 'percentage'])
    df = grade_df.pivot(index='Grade', columns='Group')
    # Reorder the levels and sort the columns
    order = ['Grade 1', 'Grade 2', 'Grade 3', 'Grade 4', 'Grade 5', 'Total AE', 'AE possibly related to AGuIX', 'SAE',
             'SAE possibly related to AGuIX']
    df = df.reindex(order)

    df = df.reorder_levels([1, 0], axis=1).sort_index(axis=1, ascending=[False, True])
    df.to_excel(os.path.join(database.path, "AE_Grade.xlsx"))


def sunburst(database, options):
    # color_mapping = {
    #     'Serious AE': 'red',  # Color for 'Serious AE'
    #     'AE': 'blue',  # Color for 'AE'
    #     'No Value': 'gray',  # Color for 'No Value'
    #     'No Link': 'purple',
    #     "AGuIX": "pink",
    #     # Color for 'No Link'
    # }

    # Map colors based on the 'EIG' column
    # df_AE['Color'] = df_AE['EIG'].map(color_mapping)
    # df_AE.to_excel('sunburst.xlsx')
    #
    # fig = px.sunburst(df_AE, path=['Group', 'EIGRADE', 'EIG', 'Cause for AE'])  # 'EIGRADE', 'EIG',
    # fig.update_traces(textinfo='label+percent parent')
    # fig.update_traces(
    #     marker_colors=[
    #         'purple' if label == 'Serious AE' else 'blue' if label == 'AGuIX' else None  # Default color
    #         for c, label in enumerate(fig.data[0].labels)
    #     ],
    #     leaf_opacity=1,
    # )
    # # Customize the chart appearance
    #
    # fig.show()
    pass


from clinlib.displaying import Figure

import seaborn as sns


def compare_metastases(database, method='sum', plot_type="violon", options=None, **kwargs):
    """
    This function compares the number, volume, and diameter of metastases between two groups,
        based on the specified method and plot type.

    Args:
        database (Database): An instance of the database containing patient data.
        method (str, optional): The method of comparison. sum, mean, Count. Default is 'Sum'.
        plot_type (str, optional): The type of plot to generate. violon, box. Default is 'violin'.
        options (dict, optional): Additional options for data analysis. Default is None.
        **kwargs: Additional keyword arguments.

    Returns:
        Violon or box plot
    """

    groups = kwargs.get("groups", options.get("groups", None))
    population = kwargs.get("population", options.get("population", None))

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

    def plot_data(number_value, method='Mean', plot_type='scatter'):
        figure = Figure(len(number_value.keys()), sharex=False,
                        sharey=True if plot_type == 'bar_plot' else False)
        figure.set_figsize((1, 0.75))
        axes = figure.get_axes().flatten()
        colors = figure.get_colors()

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

            elif plot_type == 'bar':
                for j, group in enumerate(groups):
                    group_data = map_data[map_data['Group'] == group]
                    group_counts = group_data[method].mean()
                    group_std = group_data[method].std()
                    ax.bar(group, group_counts, color=colors[j], alpha=0.75, yerr=group_std, capsize=5)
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
                        f'{group} \n(n={n_patient[map_name][group]})\ntotal of lesions={number_value[map_name][number_value[map_name]["Group"] == group]["Count"].sum()}'
                        for group in groups])
                    ax.grid(True, alpha=0.2)

            if method == 'Count':
                text_y_label = "Count of metastases"
                if plot_type == 'bar':
                    text_y_label = "Mean count of metastases"


            elif map_name == "Volume":
                text_y_label = f'{method} {map_name} (mm eq)'
            elif map_name == 'Product':
                text_y_label = f'{method} {map_name} (eq mm)'
            else:
                text_y_label = f'{method} {map_name} (eq mm)'
            ax.set_ylabel(text_y_label)

        figure.save(os.path.join(database.folders['figures'], f'{plot_type}_plot.png'))

    plot_data(number_value, method=method, plot_type=plot_type)


# def responses_rate_zone(database, options, **kwargs):


def new_plot(database, options, **kwargs):
    visits = kwargs.get('visits', options.get('visits', None))
    metric = kwargs.get('metric', options.get('metric', 'Volume'))
    groups = kwargs.get('groups', options.get('groups', None))
    criteria = kwargs.get('criteria', options.get('criteria', 'auto'))
    cutoff_date = kwargs.get('cutoff_date', options.get('cutoff_date', datetime.now().strftime('%m/%d/%Y')))
    population = kwargs.get("population", options.get("population", None))
    save_figure = options.get("save_figure", True)
    # visits = visits[::-1]
    # Retrieve metadata from the database
    df_time_to_event = get_timetoevent_data(database, event='OS', population=population, cutoff_date=cutoff_date,
                                    criteria=criteria)
    df_time_to_event['Event_Time'] = df_time_to_event['Event'] * df_time_to_event['Event_Time']
    df_time_to_event['Event_Time'].replace(0, np.nan, inplace=True)

    visits_with_baseline = ['Baseline'] + visits
    # Iterate over each visit value and compare it with 'Time' column. Add Session for the death.
    for i, v in enumerate(visits_with_baseline):
        next_visit = visits_with_baseline[i + 1] if i < len(visits_with_baseline) - 1 else 'NA'
        threshold = 0 if v == 'Baseline' else int(v[1:]) / 4 if v[0] == 'W' else int(v[1:])
        df_time_to_event.loc[df_time_to_event['Time'] > threshold, 'Session Death'] = next_visit

    # Get unique groups if not provided
    if groups is None:
        groups = sorted(list(df_time_to_event['Group'].dropna().unique()))

    # Retrieve data for responses from the database
    # df = database_responses(database, metric, criteria=criteria, population=population)
    patients_response = database.get_patients_data(label_map=criteria, population=population).set_index('Patient')

    # Make sure df_time_to_event and patients_response got the same patient. #TODO verify database
    df_time_to_event = df_time_to_event[df_time_to_event['Patient'].isin(patients_response.index.unique())]

    # Get unique visits if not provided
    if visits is None:
        visits = list(patients_response['Session'].unique())

    # Initialize the figure and axes
    figure = Figure(len(groups), sharey=True)
    figure.set_figsize((1, 0.75))
    axs = figure.get_axes().reshape(-1)

    # Set colors for each category
    colors = figure.get_colors()
    colors_rep = [colors[i] for i in [2, 0, 1, 3]]  # Categories for responses
    colors_rep.append('#DCDCDC')
    labels = ['CR', 'PR', 'SD', 'PD', 'Death']

    # Dictionary to store data for each visit
    visit_data = {}
    # Dictionary to store number of patients for each visit
    patient_per_visit = {}
    rates_n = {}

    visit_time_in_months = [int(visit[1:]) / 4 if visit[0] == 'W' else int(visit[1:]) for visit in visits]
    # Iterate over each group
    for g, group in enumerate(groups):
        # Initialize variables
        number_of_death_previously = 0
        resp_g = patients_response[patients_response['Group'] == group]
        initial_patients = resp_g.index.unique().to_list()
        patients_death, patient_outstudy = [], []
        df_toe_filter = df_time_to_event[df_time_to_event['Group'] == group]

        # Iterate over each visit
        for visit in visits:
            # Filter data for the current group and visit. Filter the patient outstudy.
            resp = resp_g[(resp_g['Session'] == visit) & ~(resp_g.index.isin(patient_outstudy))]
            df_toe_filter = df_toe_filter[~df_toe_filter['Patient'].isin(patient_outstudy)]

            # Retrieve IDs for deceased patients and patients in study
            ID_patients = df_toe_filter[df_toe_filter['Session Death'] == visit]
            patients_death += ID_patients.Patient.to_list()
            patient_in_study = resp.index.unique().to_list()

            # Count the deceased patients
            number_of_death = len(ID_patients)

            # Check patients death and in study to avoid any double counts.
            if list(set(patients_death) & set(patient_in_study)):
                print('Error a patient with a IRM and death at the same session')

            # Retrieve all the patient outside the study. (Outside study if not dead and no IRM)
            patient_outstudy = [patient for patient in initial_patients if
                                patient not in patients_death and patient not in patient_in_study]

            # Calculate response rates. Add Death number (cumulative total)
            rates = np.array([list(resp['Response']).count(i) for i in labels])
            rates = np.append(rates[:4], number_of_death_previously + number_of_death)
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
                axs[g].text(bottom[j] + category_data[j] // 2, v, rat[j], ha='center', va='center', fontsize=6)

            bottom += category_data
            # Annotate each bar with the corresponding rate

            # Set title and labels for the current group subplot
        axs[g].set_title(f'{groups[g]} (n={len(initial_patients)})')
        # Set x-label
        axs[g].set_xlabel('Rates of responses (%)')
        axs[g].set_xlim([0, 100])
        if g == 0:
            axs[g].invert_xaxis()
    axs[g].invert_yaxis()

    # Plot legend
    for i in range(1, len(labels) + 1):
        axs[-1].plot(np.nan, np.nan, color=colors_rep[-i], label=labels[-i])
    # Set y-label
    axs[0].set_ylabel('Sessions')
    figure.config()

    # Place legend outside the plot box
    axs[-1].legend(loc='upper left', bbox_to_anchor=(1.05, 0.95))

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_bar.png'))
        figure.save(os.path.join(database.folders['figures'], 'Responses_rates_bar.svg'))
    return figure
