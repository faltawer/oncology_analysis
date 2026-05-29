import os

import numpy as np
import pandas as pd
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from clinlib.database import Database


def parse_metadata(database: Database):
    """
    Parses and processes metadata from an Excel file and saves it with modified columns and formats.

    Args:
        database (Database): An instance of the Database class containing resource paths.
    """
    # Load the metadata and rename columns
    metadata = pd.read_excel(database.resources['resource'])[:15]
    dict_replace = {
        "Dose injectee": "Group",
        "Date de l injection": "On study date",
        "Le patient a-t-il suivi l'ensemble du protocole ?": "Event",
        "Date de sortie d'étude": "Off study date",
        "Identifiant dans l etude": 'Patient',
        'Sexe': 'Gender',
        'Date de diagnostic initial (tumeur primitive)': 'Diagnostic Date Primary Cancer',
        'Date IRM diagnostic metastase cerebrale': 'Diagnostic Date BM IRM',
        'Date Scanner diagnostic metastase cerebrale': 'Diagnostic Date BM Scanner',

    }
    metadata = metadata.rename(columns=dict_replace)

    # Format the 'Patient' column and replace 'Oui'/'Non' with True/False
    metadata['Patient'] = metadata['Patient'].apply(lambda x: f'{int(x):02}')
    metadata = metadata.replace(["Oui", "Non"], [True, False])
    conditions = [
        metadata['Tumeur primitive Poumon '] == True,
        metadata['Tumeur primitive Sein'] == True,
        metadata['Tumeur primitive Melanome malin'] == True
    ]

    choices = ['Lung', 'Breast', 'Melanoma']

    metadata['Cancer type'] = np.select(conditions, choices, default='sigmoid colon adenocarcinoma')
    metadata['Event'] = ~metadata['Event']
    metadata['End'] = metadata['Off study date']
    metadata['Start'] = metadata['On study date']
    low_dose = ['15 mg/kg', '30 mg/kg', '50 mg/kg']
    high_dose = ['75 mg/kg', '100 mg/kg']

    # Apply a lambda function to create the 'Group 2' column
    metadata['Dose'] = metadata['Group'].apply(
        lambda dose: 'Low dose' if dose in low_dose else 'High dose' if dose in high_dose else ''
    )

    #
    # Sexe, Tumeur primitive Poumon,

    # drop columns with all NaN's
    metadata = metadata.dropna(axis=1, how='all')

    # Ensure the 'Off study date' column exists, if not, create it
    if 'Study exit date' not in metadata.columns:
        metadata['Study exit date'] = pd.NaT

    # Save the processed metadata
    metadata.to_excel(database.resources["metadata"], index=False, engine="openpyxl")


def parse_data(database: Database):
    """
    Parses raw data from multiple Excel files, processes it, and writes patient-specific data to new Excel files.

    Args:
        database (Database): An instance of the Database class containing resource paths.
    """
    # Define paths and file names
    path = database.resources['rawdata']
    file_names = ['Diameter', 'd', 'SE', 'Concentration']
    session_times = {'Baseline':0,
        'D0 pre dotarem': 0, 'D0 post dotarem': 0, 'D1 post AGuIX': 1, 'D8 post AGuIX': 8,
        'D28 pre dotarem': 28, 'D28 post dotarem': 28, 'M3': 90, 'M6': 180, 'M9': 270, 'M12': 360
    }

    # Load Excel sheets into a dictionary
    sheet_dfs = {file_name: pd.read_excel(os.path.join(path, file_name + '.xlsx'), sheet_name=None) for file_name in
                 file_names}
    metadata = database.get_metadata()

    def write_patient_data(patient_id):
        """
        Processes and writes data for a specific patient to an Excel file.

        Args:
            patient_id (str): The patient identifier.
        """
        patient_file_path = os.path.join(database.folders['data'], f'{int(patient_id.split()[1]):02}.xlsx')
        with pd.ExcelWriter(patient_file_path) as writer:
            for file_name in file_names:
                df = sheet_dfs[file_name][patient_id]
                melted_df = df.melt(id_vars=['VOI'], var_name='Session', value_name='Value')
                melted_df['Time'] = melted_df['Session'].map(session_times)
                melted_df['Session'].replace({'D0 post dotarem': 'Baseline'}, inplace=True)
                melted_df = melted_df.groupby('Session').filter(lambda x: not x['Value'].isna().all())

                if file_name not in ['SE', 'Concentration']:
                    patient_start_date = \
                        metadata.loc[metadata['Patient'] == f'{int(patient_id.split()[1]):02}', 'On study date'].values[
                            0]
                    melted_df['Study'] = pd.to_timedelta(melted_df['Time'], unit='D') + patient_start_date
                    melted_df['Unit'] = 'mm'
                    melted_df = melted_df[['Time', 'Study', 'Session', 'VOI', 'Value', 'Unit']]
                else:
                    # melted_df = melted_df[melted_df['Session'] == 'AGuIX']
                    melted_df['Session'].replace({'AGuIX': 'Baseline', 'dotarem': 'D0 post dotarem', 'D1': 'Baseline'},
                                                 inplace=True)
                    melted_df['Time'] = melted_df['Session'].map(session_times)
                    melted_df['Unit'] = '%'
                    melted_df = melted_df.sort_values(by='Time')
                    melted_df = melted_df.rename(columns={"Value": "Mean"})

                melted_df.to_excel(writer, sheet_name=file_name, index=False)

    # Process data for each patient concurrently
    with ThreadPoolExecutor() as executor:
        futures = [executor.submit(write_patient_data, patient_id) for patient_id in sheet_dfs[file_names[0]].keys()]
        # Ensure at least one result to handle exceptions in the main thread
        futures[0].result()
