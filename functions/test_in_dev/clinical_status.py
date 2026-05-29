import matplotlib.pyplot as plt

from clinlib.displaying import Figure
import numpy as np
import pandas as pd


def clinical_status(database, options, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis) = merge_options(options, **kwargs)

    # Define the map_deet dictionary
    map_deet = {'Détérioration': -1, 'stable': 0, 'improvement': 1}

    # Initializing the plotting figure
    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors()

    # Get the DataFrame from the database
    patients_response = database.get_patients_data(label_map='RANO', population=population)

    # Map the 'clinical status' column to the map_deet dictionary
    patients_response['Clinical status'] = patients_response['Clinical status'].map(map_deet)

    # Generate random clinical status values for demonstration purposes
    clinical_status = np.random.choice([-1, 0, 1], size=len(patients_response))
    patients_response['Clinical status'] = clinical_status

    # Create a dictionary to map patient IDs to colors
    color_map = dict(zip(patients_response['Patient'].unique(), colors))

    def plot_clinical_status(group, color):
        """
        Plots the clinical status values for a group of patients.

        Parameters:
        group (DataFrame): A DataFrame containing the clinical status values for a group of patients.
        color (str): The color to use for the line plot.
        """
        # Create a list of sessions
        sessions = group['Session'].unique()
        if len(sessions) != 1:
            # Create a list of clinical status values
            status = []
            status_values = 0
            # Loop through each session and add the clinical status values to the list
            for session in sessions:
                # Filter the DataFrame to include only the rows for the current session
                session_df = group[group['Session'] == session]
                status_values += session_df['Clinical status'].values
                # Add the clinical status values to the list
                status.extend(status_values.tolist())
            # Add a line to the plot
            ax.plot(range(len(status)), status, marker='o', linestyle='-', markersize=8, color=color,
                    label=group['Patient'].iloc[0])
            if 'W23' in sessions:
                ax.text(2, status[2], group['Patient'].iloc[0], color=color)
            # Return the line object

    # Group the DataFrame by the 'Patient' column and apply the plot_clinical_status() function to each group
    patients_response.groupby('Patient').apply(lambda x: plot_clinical_status(x, color_map[x['Patient'].iloc[0]]))

    # Set the limits of the y-axis
    ax.set_ylim(-5, 5)
    ax.set_xlim(0, len(visits))
    ax.set_xticklabels(['Baseline'] + visits)

    # Set the x-axis label
    ax.set_xlabel('Session')

    # Add a legend to the plot
    ax.legend(loc='upper left', title='Patient', bbox_to_anchor=(1.0, 1.0))

    # Set the y-axis label
    ax.set_ylabel('Clinical status')

    # Show the plot
    figure.show()
