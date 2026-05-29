import os
from clinlib.displaying import Figure
from itertools import combinations
import numpy as np
import pandas as pd

from scipy.stats import spearmanr, pearsonr
from matplotlib import pyplot as plt
import statsmodels.formula.api as smf
import statsmodels.api as sm

from functions.utils.utils import merge_options



# UTILS
def convert_time_to_minutes(time_value):
    """Convert time (str) into minutes (float)"""
    if isinstance(time_value, str):
        if time_value:  # Check if the string is not empty
            # Split the time string into hours, minutes, and seconds
            hours, minutes, seconds = map(int, time_value.split(':'))

            # Calculate the total number of minutes as an integer
            total_minutes = (hours * 60) + minutes + (seconds / 60)
            return total_minutes
        else:
            return None  # Return None for empty strings
    elif isinstance(time_value, float):
        # If it's already a float, assume it's in minutes
        return time_value
    else:
        # Handle other cases as needed (e.g., return None or a default value)
        return None


def generate_data_df(database, groups=None, metric=None, biomarker=None, session=None, population=None):
    """Create a Dataframe with all the data from patients.
    Return metric (Volume) (pow^1/3) and biomarker (SE)"""

    patients = database.get_patients(population=population)
    df = pd.DataFrame()
    for patient in patients:
        df_volume, df_biomarker = filter_by_session(metric, patient, "Baseline"), \
            filter_by_session(biomarker, patient, session)

        if df_biomarker is not None:
            x = df_volume['Value'].reset_index(drop=True)
            y = df_biomarker['Mean'].reset_index(drop=True)
            # TODO MAKE SURE VOI ARE CORRECTLY ALIGN BY BM
            # remove NaN value
            mask_x = ~np.isnan(x)
            mask_y = ~np.isnan(y)
            filtered_x = x[mask_x & mask_y]
            filtered_y = y[mask_x & mask_y]

            df = pd.concat([df, pd.DataFrame(
                {'patients': [patient.id] * len(filtered_x), metric: filtered_x, biomarker: filtered_y})])
    return df


def filter_by_session(sheet_name, patient, session):
    """filter the lesion by session"""
    df = patient.get_data(sheet_name)
    if not df.empty:
        if session is not None:
            filter_df = df[df['Session'] == session]
            # Remove other lesion like VOI="Norm", or anything not in format "BMXXX" ca
            list_bm = list(patient.get_lesion(min_size=0, max_number=100).index)
            if 'Norm' in list_bm:
                list_bm.remove('Norm')
            df = filter_df[filter_df["VOI"].isin(list_bm)]

        return df


def calculate_stats(data, column_name):
    stats = data[column_name].describe()
    return stats.loc['mean'], stats.loc['std'], stats.loc['count']


def analyze_patient_data(database, df, sheet, population, col="Time between end of injection and start of MRI (W0_1h)"):
    """
    Analyze patient data using linear regression and correlation measures.

    Args:
        df (DataFrame): A pandas DataFrame containing patient data.

    Returns:
        list: A list of dictionaries, each containing analysis results for a patient.
            The dictionary includes patient ID, linear regression coefficients (a and b),
            Spearman and Pearson correlation coefficients, and their respective p-values.
    """
    results = []
    metadata = database.get_metadata(population=population)

    # Group patient data by 'patients' column
    for patient_id, patient_data in df.groupby('patients'):
        metadata_patient = metadata[metadata["Patient"] == patient_id]
        time_injection = metadata_patient[col].values[0]
        volume_mean, volume_std, volume_count = calculate_stats(patient_data, sheet[1])
        size_tumor = volume_mean
        SE_mean, SE_std, _ = calculate_stats(patient_data, sheet[0])

        # Fit a linear equation (degree 1) using numpy's polyfit
        x = patient_data[sheet[0]]
        y = patient_data[sheet[1]]

        coefficients = np.polyfit(x, y, 1)
        a, b = coefficients
        x = x[:, np.newaxis]
        a_intercept, _, _, _ = np.linalg.lstsq(x, y)

        # Calculate Spearman correlation and p-value
        spearman_corr, spearman_pvalue = spearmanr(x, y)

        # Calculate Pearson correlation and p-value
        pearson_corr, pearson_pvalue = pearsonr(x, y)

        # Store analysis results in a dictionary and append to results list           
        time_injection_minutes = convert_time_to_minutes(time_injection)
        results.append({
            'patients': patient_id,
            'a': a,
            'a_intercept': a_intercept[0],
            'b': b,
            'time_injection': time_injection_minutes,
            'spearman_corr': spearman_corr,
            'pearson_corr': pearson_corr,
            'spearman_pvalue': spearman_pvalue,
            'pearson_pvalue': pearson_pvalue,
            'size tumor': size_tumor,
            'number of tumor': volume_count,
            f'{sheet[1]}_mean': volume_mean,
            f'{sheet[0]}_mean': SE_mean,
            f'{sheet[1]}_std': volume_std,
            f'{sheet[0]}_std': SE_std
        })

    return pd.DataFrame(results)


def calculate_and_plot_line_regression(x, y, xlabel, ylabel):
    """
    Calculate the Pearson correlation coefficient between two datasets (x and y),
    create a scatter plot, and save it to a file.

    Parameters:
    - database: The database object.
    - x: The first dataset.
    - y: The second dataset.
    - xlabel: Label for the x-axis.
    - ylabel: Label for the y-axis.
    - filename: The name of the file to save the plot.
    """
    # correlation_coefficient, p_value = pearsonr(x, y)
    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    ax.scatter(x, y, alpha=0.5)
    linear_regress(x, y, ax)
    ax.axline((0, 0), slope=1, color='black', alpha=0.2, linestyle='--', label='Target')

    ax.set_ylabel(ylabel)
    ax.set_xlim(0, max(x) * 1.2)
    ax.set_ylim(0, max(y) * 1.2)

    return figure


def linear_regress(x, y, ax, name=None):
    """
    Perform linear regression analysis and plot the regression line on an axis.

    Parameters:
        x (array-like): The x-coordinates of the data points.
        y (array-like): The y-coordinates of the data points.
        ax (Figure.Axes): The axis from the Figure Class to plot the regression line.
        name (str, optional): The name or label for the data (e.g., variable name).

    The function calculates the Pearson correlation coefficient, performs linear regression,
    and plots the regression line on the given axis. It also displays information about
    the regression line and correlation coefficients in the plot.

    Example usage:
    linear_regress(x_data, y_data, ax, name="Data Set A")
    plt.show()
    """

    correlation_coefficient, p_value = pearsonr(x, y)

    a, b = np.polyfit(x, y, 1)
    equation_label = f'Regression Line (y = {a:.2f}x + {b:.2f}), R² = {correlation_coefficient ** 2:.2f}' if b >= 0 else f'Regression Line (y = {a:.2f}x - {abs(b):.2f}), R² = {correlation_coefficient ** 2:.2f}'
    info_legend_text = "{}\nSpearman Correlation Coefficient: {:.2f}\np-value: {}\nn = {}".format(
        name, correlation_coefficient, "<0.001" if p_value < 0.001 else f"{p_value:.2f}",
        len(x)) if name else "Spearman Correlation Coefficient: {:.2f}\np-value: {}\nn = {}".format(
        correlation_coefficient, "<0.001" if p_value < 0.001 else f"{p_value:.2f}", len(x))
    ax.text(0.05, 0.85, info_legend_text, fontsize=12, transform=ax.transAxes, va='top', ha='left')
    ax.plot(x, x * a + b, color="red", alpha=0.5, label=equation_label)


def GLMM(df_se, biomarker=None):
    """Create a Generalized Mixed-Effect models, return the model (Take only the patients with pvalue <0.05)"""
    formula = f"{biomarker} ~ Volume + time_injection"

    # Create and fit the GLMM model
    model = smf.mixedlm(formula, data=df_se, groups=df_se['patients'])
    results = model.fit()

    return results


def OLS(df_se, biomarker=None):
    """Create Ordinary Least Squares and return the model"""
    # define predictor and response variables
    y = df_se[biomarker]
    x = df_se[['Volume', 'time_injection']]

    # add constant to predictor variables
    x = sm.add_constant(x)

    # fit linear regression model
    model = sm.OLS(y, x).fit()
    # view model summary
    return model


# DATA VISUALIZATION FUNCTIONS
def scatter_plot_metric_vs_biomarker(database, biomarker="Concentration", session="W0_1h", groups=None, options={},
                                     **kwargs):
    # TODO CORRECT THIS FUNCTION.
    """Create a scatter plot volume(metric)/SE (biomarker) at a particular session (W0_1H)"""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    df = generate_data_df(database, groups, metric, biomarker, session, population=population)
    if df.empty:
        print('The DataFrame is empty, please check group, metric or biomarker')
        return

    marker_size = 10
    name = f"{', '.join(groups)}: {biomarker} at {session}"
    filename = f"{'_'.join(groups)}_{biomarker}_session"

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]

    # Create the scatter plot
    ax.scatter(df[metric], df[biomarker], alpha=0.35, s=marker_size)
    x = df[metric]
    y = df[biomarker]

    linear_regress(x, y, ax, name=name)
    xlabel = metric + " (cc) eq pow(\u2153)"

    if biomarker == "Concentration":
        ylabel = biomarker + " (µm)"
    else:
        ylabel = biomarker + " (%)"

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)

    figure.config()
    figure.save(os.path.join(database.folders['figures'], f"{filename}.png"))
    figure.save(os.path.join(database.folders['figures'], f"{filename}.svg"))


def spectral_correlation(database, biomarker="Concentration", options={}, **kwargs):
    """Create a spectral correlation time injection vs Volume (metric) with SE (biomarker) (in color 3D)"""
    # TODO CORRECT THIS FUNCTION.
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    df = generate_data_df(database, groups, metric, biomarker, population=population)

    df_results = analyze_patient_data(database, df, [metric, biomarker], population)
    list_patients = df_results[(abs(df_results['pearson_pvalue']) < 0.05)].patients.unique()
    df = df[df['patients'].isin(list_patients)]

    # model = GLMM(df, df_results, biomarker)
    model = OLS(df, biomarker)

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    volume_values = np.random.uniform(0, 5, size=30000)
    time_values = np.random.uniform(0, 180, size=30000)

    SE_values = model.predict(sm.add_constant(pd.DataFrame({'Volume': volume_values, 'time_injection': time_values})))
    sc = plt.scatter(volume_values, time_values, c=SE_values, cmap='jet')

    # Create a colorbar
    plt.clim(0, 150)
    figure.figure.colorbar(sc, label=biomarker + (' (µm)' if biomarker == "Concentration" else '(%)'))

    # Set the colorbar limits
    ax.set_xlabel(metric + (' (cm³)'))
    ax.set_ylabel('Time injection (min)')
    ax.set_xlim(0, 5)
    ax.set_ylim(0, 180)
    ax.grid(True)
    filename = f"{metric}_{biomarker}_time_injection"

    figure.config()
    figure.save(os.path.join(database.folders['figures'], f"{filename}.png"))
    figure.save(os.path.join(database.folders['figures'], f"{filename}.svg"))


def percentage_expert_internal(database, col1, col2, col3, col4, options={}, **kwargs):
    # TODO AMELIORER FUNCTION (col1...)
    """
    Create a bar plot with the percentage of similarity between expert and internal for the RECIST RESPONSE.

    Args:
        database (object): Database object containing necessary information.
        col1 (str): Name of the first column to compare.
        col2 (str): Name of the second column to compare.
        col3 (str): Name of the third column to compare.
        col4 (str): Name of the fourth column to compare.
        options (dict): Additional options for customization.
        **kwargs: Additional keyword arguments.

    Returns:
        Figure: Matplotlib figure showing the bar plot.
    """
    # TODO voir pour mettre le nombre de colonnes que l'on veut

    save_figure = options.get("save_figure", True)
    visits = kwargs.get("visits", options.get("visits", None))
    visits = ['Baseline'] + visits
    df = pd.read_excel(database.parsers_setup['output_similarity_expert'], sheet_name="internal expert")
    mask = df['Session'].isin(visits)
    df = df[mask]

    # Calculate percentages of similarity for different comparisons
    percentages = {
        f'{col1} with {col2}': (df[col1] == df[col2]).mean() * 100,
        f'{col1} with {col3}': (df[col1] == df[col3]).mean() * 100,
        f'{col2} with {col3}': (df[col2] == df[col3]).mean() * 100,
        f'{col1} with {col4}': (df[col1] == df[col4]).mean() * 100, }

    def graph(percentages, df, save_figure):
        """
        Create a bar plot based on the provided percentages.

        Args:
            percentages (dict): Dictionary containing comparison names and corresponding similarity percentages.
            df (DataFrame): Dataframe containing the comparison data.
            save_figure (bool): Flag to determine whether to save the figure.

        Returns:
            Figure: Matplotlib figure showing the bar plot.
        """
        df_expert_internal = pd.DataFrame({'Comparison name': list(percentages.keys()),
                                           'Similarity Percentage': list(percentages.values())})

        df_expert_internal = df_expert_internal.sort_values('Similarity Percentage', ascending=False)

        # Create a bar plot
        figure = Figure(1)
        ax = figure.get_axes()[0, 0]

        x = df_expert_internal['Comparison name']
        y = df_expert_internal['Similarity Percentage']
        n = len(df)
        color = figure.get_colors()

        ax.barh(x, y, color=color[0], alpha=0.5)
        ax.set_xlabel('Similarity for the RECIST 1.1 response (%)')
        ax.set_xlim(0, 100)  # Set the x-axis limits to show percentages from 0% to 100%

        # Display the values on the bars
        for i, v in enumerate(y):
            ax.text(v + 1, i, f'{v:.2f}% (n={n})', va='center', fontsize=12)

        figure.config()
        if save_figure:
            figure.save(os.path.join(database.folders['figures'], "percentage_expert_internal.png"))
            figure.save(os.path.join(database.folders['figures'], "percentage_expert_internal.svg"))
        return figure

    figure = graph(percentages, df, save_figure)
    return figure


def correlation_expert_vs_internal(database, intern="Diameter_intern", expert="Diameter", options={},
                                   **kwargs):
    """Create three correlation scatter plots with Expert 1, Expert 2 and Internal NHT measurements.(Top 5 lesion)"""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options,
                                                 **kwargs)  # Dict with sheet name and the name to display on the plot
    dict_internal_expert = {intern: "Internal NH TherAguix", expert: "Expert"}

    box_pairs = list(combinations(set(dict_internal_expert.keys()), 2))

    # Get the list of patients from the database
    patients_data = database.get_patients_data(population=population)

    for key in box_pairs:
        internal_name = dict_internal_expert[key[0]]
        expert_name = dict_internal_expert[key[1]]
        internal_sum_values = []
        expert_sum_values = []
        patients_internal_data = patients_data[patients_data['Map'] == key[0]]
        patients_external_data = patients_data[patients_data['Map'] == key[1]]
    for patient in patients_data.Patient.unique():
        # TODO remove the loop through all the patients.
        internal_data = patients_internal_data[patients_internal_data['Patient'] == patient]
        expert_data = patients_external_data[patients_external_data['Patient'] == patient]
        if internal_data.empty or expert_data.empty:
            continue
        # List of sessions to consider
        session_list = set(internal_data['Session']).intersection(expert_data['Session'])
        custom_order = {
            'Baseline': 0,
            'W6': 1,
            'M1': 2,
            'M2': 3,
            'W11': 4,
            'M3': 5,
            'M4': 6,
            'M5': 7,
            'W23': 8,
            'M6': 9,
            'M7': 10,
            'M8': 11,
            'W34': 12,
            'M9': 13,
            'M10': 14,
            'M11': 15,
            'M12': 16
        }
        # Sort the list using the custom sorting order
        sorted_list = sorted(session_list, key=lambda x: custom_order.get(x, float('inf')))
        internal_data['Value'] = pd.to_numeric(internal_data['Value'], errors='coerce')
        expert_data['Value'] = pd.to_numeric(expert_data['Value'], errors='coerce')

        # Calculate sum of top 5 values for each session
        for session in sorted_list:
            internal_values = internal_data[internal_data['Session'] == session]['Value'].nlargest(5)
            expert_values = expert_data[expert_data['Session'] == session]['Value'].nlargest(5)

            # Take the same amount of element if one is missing from the other expert
            # if internal_values.sum() != 0 and expert_values.sum() != 0:
            if len(internal_values) > 0 and len(expert_values) > 0:
                values_to_use = min(len(internal_values), len(expert_values))
                internal_sum_values.append(internal_values.head(values_to_use).sum())
                expert_sum_values.append(expert_values.head(values_to_use).sum())

    internal = pd.Series(internal_sum_values)
    expert = pd.Series(expert_sum_values)

    if 'Diameter' in intern:
        small_or_large = 'large'
    else:
        small_or_large = 'small'

        # From the dict, take the name
    if not internal.empty and not expert.empty:
        figure = calculate_and_plot_line_regression(internal, expert,
                                                    f'Measurement of the {small_or_large} diameters (mm)\nby {internal_name}',
                                                    f'Measurement of the {small_or_large} diameters (mm)\nby {expert_name}\n')

    figure.config()
    if save_figure:
        # Add legends
        figure.save(os.path.join(database.folders['figures'], f"{internal_name}_{expert_name}.png"))
        figure.save(os.path.join(database.folders['figures'], f"{internal_name}_{expert_name}.svg"))

    return figure


def generate_excel_corr_and_result(database, options={}, **kwargs):
    """Generate Excel file, with SE/VOL. For research purpose only"""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    def add_time_injection(database, df, population):
        """For Excel file, with SE/VOL. For research purpose only"""
        metadata = database.get_metadata(population=population)
        patients = df['patients']
        time_injection_list = []

        for patient in patients:
            metadata_patient = metadata[metadata["Patient"] == patient]
            if not metadata_patient.empty:
                time_injection = metadata_patient["Time between end of injection and start of MRI (W0_1h)"].values[0]
                time_duration = convert_time_to_minutes(time_injection)
                time_injection_list.append(time_duration)
            else:
                # Handle the case where no metadata is found for the patient
                time_injection_list.append(None)

        df['time_injection'] = time_injection_list
        return df

    configurations = [
        # (['Volume', 'SE'], "AGuIX", "Baseline"),
        # (['Volume', 'SE'], "WBRT", "Baseline"),
        (['Volume', 'Concentration'], "Aguix_experimental", "W0_1h"),
        # (['Volume', 'SE'], "AGuIX", "W0_1h")
    ]

    excel_file_path = r".\data\NanoRad2\outputs\correlation.xlsx"  # TODO remove path
    with pd.ExcelWriter(excel_file_path, engine="openpyxl", mode="w") as writer:
        for sheet_names, group, session_name in configurations:
            df = add_time_injection(database,
                                    generate_data_df(database, group, sheet_names[0], sheet_names[1], session_name),
                                    population)
            results = analyze_patient_data(database, df, sheet_names, population)
            df.to_excel(writer, sheet_name=group, index=False)
            results.to_excel(writer, sheet_name=f"Corr {group}", index=False)
