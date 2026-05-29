import warnings
import os
import pandas as pd

from functions.utils.utils import merge_options, get_timetoevent_data


def generate_DataFrame_data():
    """Generate a empty dataframe for the patient data. return 3 dataframe : Diameter, d, RANO"""
    Diameter = pd.DataFrame([], columns=['Time', 'Study', 'Session', 'VOI', 'Value', 'Unit'])
    RANO = pd.DataFrame([], columns=['Time', 'Study', 'Session', 'Response'])

    return Diameter, Diameter, RANO

# TODO CLEAN
def excel_sheet_opening(path_to_database, mapping, patient_id_column, visit_id_column):
    """Generate a metadata dataframe. In entry, take the database, mapping (Key/value for sheet/columns)
     the patient id column name, and the visit id      
    """
    metadata = pd.DataFrame([])
    patient = []
    for sheet in mapping.keys():
        # Read data from the 'metadata' Excel file for the current sheet
        source = pd.read_excel(path_to_database, skiprows=range(1), engine='openpyxl', sheet_name=sheet,
                               dtype={patient_id_column: str}).dropna(how='all', axis=0).sort_values(patient_id_column)

        if not patient:
            metadata['Patient'] = source[patient_id_column].unique()

        if len(source[patient]) == len(metadata):
            # If there's a one-to-one mapping between the patients in the source and metadata, extract data for the sheet
            df = source.loc[source[patient_id_column] == metadata['Patient'], mapping[sheet].keys()]
            metadata = pd.concat([metadata, df.rename(columns=mapping[sheet])], axis=1)
        else:
            # If there are multiple visits for the same patient, create new columns for each visit
            for visit in source[visit_id_column].unique():
                df = source.loc[source[visit_id_column] == visit, mapping[sheet].keys()].reset_index(drop=True)
                tmp_mapping = {}
                for i in list(mapping[sheet].items()):
                    tmp_mapping[i[0]] = i[1] + ' - ' + visit
                metadata = pd.concat([metadata, df.rename(columns=tmp_mapping)], axis=1)
    return metadata


def check_adverse_events(Column_name):
    """Check adverse events for 20% threshold and count top adverse events.
    Parameters:
        A dataFrame Serie.
    Returns:
        top_adverse_events (pandas DataFrame): DataFrame with the top adverse events and their counts.
    """
    elements = Column_name.value_counts()
    total_count = sum(elements.values)
    Percentage_warning = 0.2

    # Compare the count of the specific element with 20% of the total count
    for specific_element in elements.index:
        if elements[specific_element] > Percentage_warning * total_count:
            warnings.warn(
                f"The element '{specific_element}' with count {elements[specific_element]} is more than {Percentage_warning * 100}% of the total count ({elements[specific_element] / total_count * 100:.2f}%).")


# TODO CLEAN
def save_xls(list_dfs, list_names, xls_path):
    with open(xls_path, 'wb') as output:
        writer = pd.ExcelWriter(output, engine='openpyxl', engine_kwargs={})
        for n, df in enumerate(list_dfs):
            df.to_excel(writer, list_names[n], index=False)
        writer.save()


def read_all_excel_files(database):
    # Create an empty list to store DataFrames
    directory = database.resources['database']
    all_data_list = []

    metadata = database.get_metadata()

    # Loop through all files in the directory
    directory_data = os.path.join(directory, "data")
    for filename in os.listdir(directory_data):
        if filename.endswith(".xlsx"):
            # Read data from each Excel file
            file_path = os.path.join(directory_data, filename)
            file_data = pd.read_excel(file_path, sheet_name=None, engine='openpyxl')

            # Loop through all sheets in the file
            for sheet_name, sheet_data in file_data.items():
                # Add 'Map' and 'Patient' columns
                sheet_data['Map'] = sheet_name
                sheet_data['Patient'] = os.path.splitext(filename)[0]

                # Append the DataFrame to the list
                all_data_list.append(sheet_data)

    # Concatenate all DataFrames in the list
    all_data = pd.concat(all_data_list, ignore_index=True)
    map_patient_group = metadata[['Patient', 'Group']]
    all_data = pd.merge(all_data, map_patient_group, on='Patient', how='left')

    # Save the combined data to a new Excel file
    output_directory = os.path.join(directory, "patients_data.xlsx")
    all_data.to_excel(output_directory, index=False)

    return all_data


def quality_check_censored_event(database, event='OS', options={}, **kwargs):
    """Create an Excel file to verify the quality and identify errors for censored patients."""
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    trial_name = database.options['name']
    # Get the time-to-event data

    df_display = {}
    # Retrieve the time to event for each event
    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event=event,
                                            cutoff_date=cutoff_date, population=population, criteria=criteria)
    # Filter the columns
    if event == 'OS':
        cols = ['Patient', 'Group', 'Event', 'Event_Time', 'Start', 'End', f'Event date end/{event}']
    elif event == 'PFS':
        cols = ['Patient', 'Group', 'Event', 'Event_Time', 'Event OS date', 'Start', 'End', 'Progression date',
                'Censored session', 'Censored', f'Event date end/{event}', 'This patient was censored']

    # Save the dataframe to a excel file
    if save_figure:
        df_time_to_event[cols].to_excel(
            os.path.join(database.folders['figures'], f'quality_{event}_{trial_name}.xlsx'))

    # Add it to the dictionnary
    df_display[event] = df_time_to_event[cols]

    return df_display[event]
