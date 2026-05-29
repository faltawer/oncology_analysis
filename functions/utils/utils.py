from datetime import datetime
import warnings
import ast
from sklearn.impute import KNNImputer
from sklearn.preprocessing import LabelEncoder
from random import random

import numpy as np
import pandas as pd


def get_config(config, section, key, type, default=None):
    """Retrieves a configuration value from a given section using the specified type conversion."""
    get_methods = {
        str: config[section].get,
        int: config[section].getint,
        float: config[section].getfloat,
        bool: config[section].getboolean,
        list: lambda k: eval(config[section].get(k))
    }
    return get_methods[type](key) if key in config[section] else default


def parse_value(value):
    """ Attempt to parse the value as a literal (list, tuple, etc.) if parsing fails, return the original string"""
    return ast.literal_eval(value) if isinstance(value, str) else value


#
# def to_float(x):
#     try:
#         float(x)
#         return True
#     except ValueError:
#         return False
#
#
# def visit_to_time(visits, unit='days'):
#     time_units = {'days': 1, 'weeks': 7, 'months': 365 / 12, 'years': 365}
#     if type(visits) is list:
#         visits = ['D0' if visit.lower() == 'baseline' else visit.upper() for visit in visits]
#     elif type(visits) is str:
#         if visits.lower() == 'baseline':
#             visits = 'D0'
#
#     if type(visits) is list:
#         val = [(int(float(visit[1:])) if to_float(visit[1:]) else np.nan) * (
#             7 if visit[0] == 'W' else (365 / 12) if visit[0] == 'M' else 365 if visit[0] == 'Y' else 1) for visit in
#                visits]
#     elif type(visits) is str:
#         visit = visits
#         val = (int(float(visit[1:])) if to_float(visit[1:]) else np.nan) * (
#             7 if visit[0] == 'W' else (365 / 12) if visit[0] == 'M' else 365 if visit[0] == 'Y' else 1)
#     else:
#         return
#
#     if unit == 'months':
#         if type(visits) is list:
#             return list(np.array(val) / (365 / 12))
#         else:
#             return val / (365 / 12)
#     elif unit == 'years':
#         if type(visits) is list:
#             return list(np.array(val) / 365)
#         else:
#             return val / 365
#     else:
#         return val


def visit_to_time(visits, unit='days'):
    unit = unit[0].upper()
    time_units = {'D': 1, 'W': 7, 'M': 365 / 12, 'Y': 365}
    converted_visits = None

    if isinstance(visits, list):
        visits = ['D0' if visit.lower() == 'baseline' else visit.upper() for visit in visits]
        days_values = [(int(visit[1:]) if visit[1:].isdigit() else np.nan) * time_units[visit[0]] for visit in visits]
        converted_visits = [v / time_units[unit] for v in days_values]

    elif isinstance(visits, str):
        if visits.lower() == 'baseline':
            visits = 'D0'
        days_value = (int(visits[1:]) if visits[1:].isdigit() else np.nan) * time_units[visits[0].upper()]
        converted_visits = days_value / time_units[unit]

    return converted_visits


# TODO: only integers ?


def format_dataframe(df: pd.DataFrame, accepted: list, replace=None, columns=None):
    if columns is None:
        columns = df.columns

    for col in columns:
        for idx in df.index:
            if df.loc[idx, col] not in accepted:
                df.loc[idx, col] = replace

    return df


def compute_sum(volume):
    MONTHLY_AVG_DAYS = 365 / 12
    volume.groupby(['Time', 'Value'])

    sessions = volume['Session'].unique()
    baseline = list(set([x if x.lower() == 'baseline' else x if (float(x[1:]) if x[1:].isdigit()
                                                                 else 1) == 0 else None for x in sessions]))
    if None in baseline:
        baseline.remove(None)

    time = []
    sum = pd.DataFrame([])
    for ses in sessions:
        time.append(volume[volume['Session'] == ses]['Time'].mean() / MONTHLY_AVG_DAYS)
        sum.loc[0, ses] = volume[volume['Session'] == ses]['Value'].sum()

    return time, sum


def compute_evolution(volume, reference='baseline'):
    """
    Compute the evolution of volume over time relative to a reference session.

    Parameters:
    - volume (pd.DataFrame): DataFrame containing volume information.
    - reference (str): Reference session for computing evolution ('baseline' or 'nadir').

    Returns:
    - pd.DataFrame: DataFrame with 'Time' and 'Evolution' columns representing the evolution of volume over time.
    """
    sessions = volume['Session'].unique()
    # Identify the baseline sessions
    baseline = list(set([x if x.lower() == 'baseline' else x if (float(x[1:]) if x[1:].isdigit()
                                                                 else 1) == 0 else None for x in sessions]))
    if None in baseline:
        baseline.remove(None)

    df = pd.DataFrame([], columns=['Time', 'Evolution'], dtype=float)
    if reference == 'baseline' and len(baseline) > 0:
        # Calculate the total volume for the baseline session as ref
        ref = volume[volume['Session'] == baseline[0]]['Value'].sum()

        for ses in sessions:
            df.loc[ses, 'Time'] = volume[volume['Session'] == ses]['Time'].mean()
            # Calculate the percentage evolution relative to the baseline
            df.loc[ses, 'Evolution'] = 100 * (volume[volume['Session'] == ses]['Value'].sum() - ref) / ref

    elif reference == 'nadir':
        ref = pd.DataFrame([])
        for ses in sessions:
            ref.loc[0, ses] = volume[volume['Session'] == ses]['Value'].sum()
            df.loc[ses, 'Time'] = volume[volume['Session'] == ses]['Time'].mean()
            if np.array(ref).min() == 0:
                df.loc[ses, 'Evolution'] = np.inf
            else:
                # Calculate the percentage evolution relative to the nadir (minimum volume)
                df.loc[ses, 'Evolution'] = 100 * (
                        volume[volume['Session'] == ses]['Value'].sum() - ref.values.min()) / ref.values.min()
    return df


def compute_evolution_combined(volume, references=('baseline', 'nadir')):
    MONTHLY_AVG_DAYS = 365 / 12
    sessions = volume['Session'].unique()
    df = pd.DataFrame(index=sessions, columns=['Time', 'Evolution_baseline', 'Evolution_nadir'], dtype=float)
    df['Time'] = volume.groupby('Session')['Time'].mean() / MONTHLY_AVG_DAYS

    ref_values = {}

    for reference in references:
        if reference == 'baseline':
            ref_values[reference] = volume.groupby('Session')['Value'].transform('sum')
            df['Evolution_baseline'] = 100 * (
                    volume.groupby('Session')['Value'].transform('sum') - ref_values[reference]) / ref_values[
                                           reference]
        elif reference == 'nadir':
            ref_values[reference] = volume.groupby('Session')['Value'].transform('sum').min()
            df['Evolution_nadir'] = 100 * (
                    volume.groupby('Session')['Value'].transform('sum') - ref_values[reference]) / ref_values[
                                        reference]

    return df['Evolution_baseline'], df['Evolution_nadir']


def check_new_lesions(volume):
    """
        Checks for the presence of new lesions in the given volume data.

        Parameters:
        volume (pandas.DataFrame): The volume data for the lesions, with columns for 'Session' and 'Value'.

        Returns:
        visit_new_lesions (pandas.DataFrame): The new lesion data for the patients, with columns for 'Session' and 'New' (boolean).

        Variables:
        sessions (list): A list of unique session values in the volume data.
        visit_new_lesions (list): A list of boolean values that indicate whether a new lesion is present in the volume data for each session.
        v (int): The index of the current session being processed in the `sessions` list.
        """

    visits = list(volume['Session'].unique())

    visit_new_lesions = [False]
    for v, _ in enumerate(visits):
        # skip the first element
        if v == 0:
            continue
        if len(volume[volume['Session'] == visits[v - 1]]) < len(volume[volume['Session'] == visits[v]]):
            visit_new_lesions.append(True)
        else:
            visit_new_lesions.append(False)

    return pd.DataFrame(data=visit_new_lesions, index=visits, columns=['New'])


def compute_revised_RECIST(diameter, lesion):
    """
       Computes the revised RECIST (Response Evaluation Criteria in Solid Tumors) for the given diameter and lesion data.

       Parameters:
       diameter (pandas.DataFrame): The diameter data for the lesions, with columns for 'Session', 'VOI', and 'Value' (in mm).
       lesion (pandas.DataFrame): The lesion data for the patients, with columns for 'Patient_ID' and 'Lesion'.

       Returns:
       baseline (pandas.DataFrame): The revised RECIST data for the lesions, with columns for 'Session', 'Response', and 'Evolution' (in %).

       Variables:
       idx (list): A list of boolean values that indicate whether the VOI values in the diameter data are present in the Lesion values in the lesion data.
       baseline (pandas.DataFrame): The baseline RECIST data for the lesions, computed using the diameter data and the `compute_evolution` function.
       nadir (pandas.DataFrame): The nadir RECIST data for the lesions, computed using the diameter data and the `compute_evolution` function.
       new_lesion (pandas.DataFrame): The new lesion data for the patients, computed using the diameter data and the `check_new_lesions` function.
       vol (pandas.DataFrame): The volume data for the lesions, computed using the diameter data and the `compute_sum` function.
       val (numpy.ndarray): The first row of the volume data for the lesions, used to compute the evolution data for the RECIST data.
       ses (numpy.ndarray): The session values for the RECIST data, used to iterate over the RECIST data and compute the response and evolution values.
       """

    idx = [x in lesion[lesion].index for x in list(diameter['VOI'].values)]
    baseline = compute_evolution(diameter[idx], reference='baseline')
    nadir = compute_evolution(diameter[idx], reference='nadir')
    new_lesion = check_new_lesions(diameter)

    _, vol = compute_sum(diameter[idx])
    # val = vol.copy().values[0]
    val = vol.iloc[0].values
    for i in range(1, len(vol.columns)):
        vol[vol.columns[i]] = val[i] - val[:i].min()

    # TODO: check : unit, here need mm

    for ses in nadir.index.values:
        if new_lesion.loc[ses, 'New']:
            baseline.loc[ses, 'Response'] = 'PD'
            # TODO: baseline or nadir for evolution?

        elif (nadir.loc[ses, 'Evolution'] >= 20) & (vol[ses] > np.finfo(float).eps + 0.1).any():
            baseline.loc[ses, 'Response'] = 'PD'
            baseline.loc[ses, 'Evolution'] = nadir.loc[ses, 'Evolution']

        elif (baseline.loc[ses, 'Evolution'] <= -100):  # & (diameter[diameter['Session'] == ses]['Value'] < 10).all():
            baseline.loc[ses, 'Response'] = 'CR'

        elif baseline.loc[ses, 'Evolution'] <= -30:
            baseline.loc[ses, 'Response'] = 'PR'

        else:
            baseline.loc[ses, 'Response'] = 'SD'

    return baseline.reset_index(names='Session')


def compute_bidim(dia_product, lesion):
    # TODO: rename this function according to criteria name (same for compute_tridim)
    idx = [x in lesion[lesion].index for x in list(dia_product['VOI'].values)]
    baseline = compute_evolution(dia_product[idx], reference='baseline')
    nadir = compute_evolution(dia_product[idx], reference='nadir')
    new_lesion = check_new_lesions(dia_product)

    _, vol = compute_sum(dia_product[idx])
    val = vol.copy().values[0]
    for i in range(1, len(vol.columns)):
        vol[vol.columns[i]] = val[i] - val[:i].min()

    # TODO: check : unit, here need mm2

    for ses in nadir.index.values:
        if new_lesion.loc[ses, 'New']:
            baseline.loc[ses, 'Response'] = 'PD'

        elif (nadir.loc[ses, 'Evolution'] >= 25) & (vol[ses] > 5).any():
            baseline.loc[ses, 'Response'] = 'PD'
            baseline.loc[ses, 'Evolution'] = nadir.loc[ses, 'Evolution']

        elif (baseline.loc[ses, 'Evolution'] <= -100) & (
                dia_product[dia_product['Session'] == ses]['Value'] < 10).all():
            baseline.loc[ses, 'Response'] = 'CR'

        elif baseline.loc[ses, 'Evolution'] <= -50:
            baseline.loc[ses, 'Response'] = 'PR'

        else:
            baseline.loc[ses, 'Response'] = 'SD'

    return baseline


def compute_tridim(volume, lesion):
    idx = [x in lesion[lesion].index for x in list(volume['VOI'].values)]
    baseline = compute_evolution(volume[idx], reference='baseline')
    nadir = compute_evolution(volume[idx], reference='nadir')
    new_lesion = check_new_lesions(volume)

    _, vol = compute_sum(volume[idx])
    val = vol.copy().values[0]
    for i in range(1, len(vol.columns)):
        vol[vol.columns[i]] = val[i] - val[:i].min()

    # TODO: check : unit, here need mm3

    for ses in nadir.index.values:
        if new_lesion.loc[ses, 'New']:
            baseline.loc[ses, 'Response'] = 'PD'

        elif (nadir.loc[ses, 'Evolution'] >= 73) & (vol[ses] > 5).any():
            baseline.loc[ses, 'Response'] = 'PD'
            baseline.loc[ses, 'Evolution'] = nadir.loc[ses, 'Evolution']

        elif (baseline.loc[ses, 'Evolution'] <= -100) & (volume[volume['Session'] == ses]['Value'] < 10).all():
            baseline.loc[ses, 'Response'] = 'CR'

        elif baseline.loc[ses, 'Evolution'] <= -65:
            baseline.loc[ses, 'Response'] = 'PR'

        else:
            baseline.loc[ses, 'Response'] = 'SD'

    return baseline


def get_multiparametric_signature(patient, session='Baseline', parameters=None, features=None):
    if features is None:
        features = ['Mean']
    if parameters is None:
        parameters = ['T1', 'SE', 'SWI', 'ADC', 'FLAIR']
    data = get_formated_data(patient, parameters=parameters, features=features, norm=True)

    d = dict()
    empty_params = list()
    for param in list(data.keys()):
        if (not data[param].empty) & (list(data[param].columns).count(session) > 0):
            dt = data[param].loc[features[0], session]

            # Used ADC values given in an other unit
            if (param == 'ADC') & (not (200 < dt.mean() < 2000)):
                dt = dt * 1000

            # Used for qualitative parameters
            if param in ['T1', 'SWI', 'FLAIR']:
                dt = dt[dt.index != 'Norm'] / dt[dt.index == 'Norm'].values[0]
            # Used for quantitative parameters
            else:
                dt = dt[dt.index != 'Norm']

            d[param] = dt.values
        else:
            empty_params = empty_params + [param]

    for param in empty_params:
        if 'dt' in locals():
            d[param] = np.array([np.nan] * len(dt.index))
        else:
            return pd.DataFrame([])

    try:
        return pd.DataFrame(d, index=dt.index.values)
    except:
        return pd.DataFrame([])


def cutoff_in_data(data, cutoff_date=None):
    """
    Applies a cutoff date to all datetime columns in the dataframe, removing values
    that occur after the cutoff. Rows with 'Study' column as NaN after the cutoff are dropped.

    Args:
        data (pd.DataFrame): The input dataframe with datetime columns.
        cutoff_date (str or None): The cutoff date in '%d/%m/%Y' format. If None, current date is used.

    Returns:
        pd.DataFrame: The dataframe with values beyond the cutoff date set to NaN and rows without
                      valid 'Study' dates removed.
    """
    # Use current date if no cutoff is provided
    cutoff_date = datetime.now() if cutoff_date is None else datetime.strptime(cutoff_date, '%d/%m/%Y')

    # Get all datetime columns in the dataframe
    datetime_columns = data.select_dtypes(include=['datetime64[ns]']).columns

    # Create a temporary copy of the datetime columns
    temp_data = data[datetime_columns].copy()

    # Replace values beyond the cutoff date with NaN
    temp_data = temp_data.where((temp_data <= cutoff_date) | temp_data.isna(), np.nan)

    # Update the original dataframe with the modified datetime columns
    data[datetime_columns] = temp_data

    # Drop rows where 'Study' column is NaN, if the 'Study' column exists
    if 'Study' in data.columns:
        return data.dropna(subset=['Study'])

    return data


def cutoff_in_metadata(metadata, cutoff_date):
    """ Applies a cutoff date to specific date-related fields in the metadata dataframe.
    Updates the 'Event' status and adjusts 'Start' and 'End' dates based on the cutoff.

     Args:
        metadata (pd.DataFrame): Input dataframe containing metadata with date fields.
        cutoff_date (str or None): The cutoff date in '%d/%m/%Y' format. If None, current date is used.

    Returns:
        pd.DataFrame: Updated metadata dataframe with modified event statuses and adjusted dates."""
    # Use current date if no cutoff is provided
    cutoff_date = datetime.now() if cutoff_date is None else datetime.strptime(cutoff_date, '%d/%m/%Y')

    # Handle 'Event' status based on 'Event OS date' and the cutoff date
    if 'Event OS date' in metadata.columns:
        # TODO CORRECT Event OS date
        metadata['Event OS date'] = pd.to_datetime(metadata['Event OS date'], errors='coerce')
        metadata.loc[(metadata['Event OS date'] > cutoff_date) & (metadata['Event'] == 1), 'Event'] = 0

    # Modify 'Start' and 'End' dates based on the cutoff date
    if 'Start' in metadata.columns and 'End' in metadata.columns:
        metadata['Start'] = pd.to_datetime(metadata['Start'], errors='coerce')
        metadata['End'] = pd.to_datetime(metadata['End'], errors='coerce')

        # Set 'Start' dates beyond the cutoff to NaN
        metadata.loc[metadata['Start'] > cutoff_date, 'Start'] = np.nan

        # Ensure 'End' is NaN if 'Start' is NaN
        metadata.loc[metadata['Start'].isna(), 'End'] = np.nan

        # Adjust 'End' dates beyond the cutoff
        metadata.loc[(metadata['End'] > cutoff_date) & (~metadata['End'].isna()) & (
            ~metadata['Start'].isna()), 'End'] = cutoff_date
    else:
        warnings.warn("Missing 'Start' or 'End' columns in metadata.")

    return metadata


def get_timetoevent_data(database, event='OS', visits=['W6', 'M3', 'M6', 'M9', 'M12'], cutoff_date=None
                         , adjust_pfs=False, population=None, criteria='rRECIST', censored="Cut-off", tolerance=2):
    MONTHLY_AVG_DAYS = 365 / 12
    metadata = database.get_metadata(population=population)
    metadata = cutoff_in_metadata(metadata.dropna(subset='Start'), cutoff_date)

    metadata['Event'] = metadata['Event'].fillna(0)
    # metadata['End'] = metadata['End'].fillna(cutoff_date)
    if event == 'BS':
        metadata['Event'] = np.where(metadata['Cause of death'].isin(['IC', 'IC and EC']), 1, 0)
        metadata[f'Event {event} date'] = pd.to_datetime(np.where(metadata['Event'] == 1, metadata['Event OS date'], None))
        # Convert the 'Event OS date' to a number of days since a reference date

    if event == 'BS_PFS':
        metadata['Event'] = np.where(metadata['Cause of death'].isin(['IC', 'IC and EC']), 1, 0)
        metadata[f'Event OS date'] = pd.to_datetime(np.where(metadata['Event'] == 1, metadata['Event OS date'], None))

    if event == 'PFS' or event == 'BS_PFS':
        patients_response = database.get_patients_data(criteria, population=population)

        # if not "Progression date" in metadata:
        def get_first_relevant_study(group):
            # Filter rows for 'PD' or 'PsPD' and get the first study
            relevant = group[group['Response'].isin(['PD', 'PsPD'])]
            return relevant['Study'].iloc[0] if not relevant.empty else None

        progression = patients_response.groupby('Patient').apply(get_first_relevant_study).reset_index(
            name='Progression date')

        # add the first progression date for each patient in metadata col "Progression date"
        if len(progression) != len(metadata):
            print('ERROR the progression list doesnt match the metadata')
        metadata = metadata.merge(progression, on='Patient')

        def check_sessions(x):
            # TODO add quality check (if for example in the ini file there is not the good visits)
            missing_sessions = set(visits) - set(x['Session'])
            return visits[min(visits.index(s) for s in missing_sessions if s in visits)] if missing_sessions else None

        metadata = metadata.copy()
        metadata['Censored session'] = metadata['Patient'].map(
            patients_response.groupby('Patient').apply(check_sessions))

        # Transform the session into a timestamp days
        metadata['Censored delta'] = pd.to_timedelta(metadata['Censored session'].apply(visit_to_time), unit='d')

        # Add the Start+session to calculate the censored date.
        metadata['Censored'] = metadata['On treatment date'] + metadata['Censored delta']

        # combine the dataframes contains the earlier of the two dates for each patient, if available.
        metadata[f'Event {event} date'] = metadata['Progression date'].combine_first(metadata['Event OS date'])

        def check_condition(row):
            """MAKE SURE FOR THE EVENT A DATE IS ASSIGN"""
            if row['Event'] == 1 and pd.isna(row[f'Event OS date']):
                print(f'ERROR : {row["Patient"]} got event but no date. Please check')

        # Apply the function to each row
        metadata.apply(check_condition, axis=1)
        metadata['Event'] = metadata[f'Event {event} date'].notna().astype(float)

    metadata = metadata.copy()
    if database.options['end'] == 'End' and not metadata.get(f'Event {event} date', pd.Series()).empty:
        metadata[f'Event date end/{event}'] = metadata[f'Event {event} date'].combine_first(metadata['Off study date'])
    else:
        # metadata[database.options['end']].fillna(metadata['End'], inplace=True)
        metadata[f'Event date end/{event}'] = metadata[database.options['end']].combine_first(
            metadata[f'Event {event} date'])
        metadata['Event'] = metadata[f'Event date end/{event}'].notna().astype(float)
        metadata[f'Event date end/{event}'].fillna(metadata['End of trial'], inplace=True)
    # Parse the dates in the 'Event date end/{event}' column

    # TODO: FOR THE CENSORED DATE
    if censored == "End":
        # Special for NANORAD2, WHEN +12month death
        metadata[f'Event date end/{event}'].fillna(metadata['End'], inplace=True)
    else:
        metadata[f'Event date end/{event}'] = metadata[f'Event date end/{event}'].fillna(
            pd.to_datetime(cutoff_date, dayfirst=True))
    new_cols = {}
    new_cols['Event_Time'] = (metadata[f'Event date end/{event}'] - metadata['Start']).dt.days / MONTHLY_AVG_DAYS
    new_cols['This patient was censored'] = 0

    metadata = pd.concat([metadata, pd.DataFrame(new_cols)], axis=1)
    if adjust_pfs and event == 'PFS':
        delta_MRI = pd.Timedelta(weeks=0)
        # Create a filter if the censored+2weeks < Event time.
        filter = metadata['Censored delta'].dt.days / MONTHLY_AVG_DAYS + delta_MRI.days / MONTHLY_AVG_DAYS < metadata[
            'Event_Time']
        # All the patient censored got the event set to 0.
        metadata.loc[filter, 'Event'] = 0
        metadata.loc[filter, 'Event_Time'] = metadata[filter]['Censored delta'].dt.days / MONTHLY_AVG_DAYS
        metadata.loc[filter, 'This patient was censored'] = 1
        metadata.loc[filter, f'Event date end/{event}'] = metadata[filter]['Censored']

    # if add_censored:
    #     metadata = add_censored_manual(metadata)
    # metadata['Event'] = np.where(metadata['Cause of death'] == 'Other', 0, metadata['Event'])
    metadata = metadata[~(metadata['Event_Time'].isna())]

    return metadata


def add_censored_manual(metadata, event):
    """Censored event with a censored date manually added."""

    filter = metadata['Censored delta'].dt.days / MONTHLY_AVG_DAYS + delta_MRI.days / MONTHLY_AVG_DAYS < metadata[
        'Event_Time']
    metadata.loc[filter, 'Event'] = 0
    metadata.loc[filter, 'Event_Time'] = metadata[filter]['Censored delta'].dt.days / MONTHLY_AVG_DAYS
    metadata.loc[filter, 'This patient was censored'] = 1
    metadata.loc[filter, f'Event date end/{event}'] = metadata[filter]['Censored']

    return metadata


# TODO: keep this for now but remove latter
def compute_gpa(metadata, method='Sperduto2012'):
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'], 'Cancer': metadata['Cancer type CRF'], 'Age': metadata['Age'],
         'ECOG': metadata['ECOG PS'], 'ECM': metadata['Presence of extracranial metastases at inclusion'],
         'BM': metadata['Number of metastases']})

    # From: see Sandrine's classification
    metadata['KPS'] = round(101.427 - 17.447 * metadata['ECOG'], -1)

    na = metadata['Cancer'].isna()
    metadata['GPA'] = np.nan
    metadata['Expected MST'] = np.nan
    metadata['Cancer'] = metadata['Cancer'].str.lower()
    metadata['Cancer'] = metadata['Cancer'].fillna('')

    return metadata.apply(lambda x: calculate_gpa_mst(x, method), axis=1).tolist()


def calculate_gpa_mst(info, method):
    cancer = info['Cancer']
    gpa_score = np.nan
    expected_mst = np.nan
    flag = 0
    if method == 'Sperduto2012':
        if 'lung' in cancer:
            flag = 1
            if not info[['Age', 'KPS', 'ECM', 'BM']].isna().any():

                gpa_score = 0
                if (info['Age'] / 365) <= 60:
                    gpa_score += 0.5
                if (info['Age'] / 365) <= 50:
                    gpa_score += 0.5

                # TODO change the condition to got only one (and not incremental 0.5+0.5)
                if info['KPS'] >= 70:
                    gpa_score += 0.5
                if info['KPS'] >= 90:
                    gpa_score += 0.5

                if info['ECM'].lower() == 'no':
                    gpa_score += 1

                # TODO change the condition to got only one (and not incremental 0.5+0.5)
                if info['BM'] <= 3:
                    gpa_score += 0.5
                if info['BM'] <= 1:
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.0
                if 1 < gpa_score <= 2:
                    expected_mst = 5.5
                if 2 < gpa_score <= 3:
                    expected_mst = 9.4
                if 3 < gpa_score <= 4:
                    expected_mst = 14.8

        elif 'breast' in cancer:
            flag = 1
            if not info[['Age', 'KPS', 'BM']].isna().any():

                gpa_score = 0
                if info['Age'] / 365 < 60:
                    gpa_score += 0.5

                if info['KPS'] >= 60:
                    gpa_score += 0.5
                if info['KPS'] >= 70:
                    gpa_score += 0.5
                if info['KPS'] >= 90:
                    gpa_score += 0.5

                if ('hormone receptor pos' in cancer) & ('her2 neg' in cancer):
                    gpa_score += 1
                if ('hormone receptor neg' in cancer) & ('her2 pos' in cancer):
                    gpa_score += 1.5
                if ('hormone receptor pos' in cancer) & ('her2 pos' in cancer):
                    gpa_score += 2

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.4
                if 1 < gpa_score <= 2:
                    expected_mst = 7.7
                if 2 < gpa_score <= 3:
                    expected_mst = 15.1
                if 3 < gpa_score <= 4:
                    expected_mst = 25.3

        elif 'melanoma' in cancer:
            flag = 1
            if not info[['KPS', 'BM']].isna().any():

                gpa_score = 0
                if info['KPS'] >= 70:
                    gpa_score += 1
                if info['KPS'] >= 90:
                    gpa_score += 1

                if info['BM'] <= 3:
                    gpa_score += 1
                if info['BM'] <= 1:
                    gpa_score += 1

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.4
                if 1 < gpa_score <= 2:
                    expected_mst = 4.7
                if 2 < gpa_score <= 3:
                    expected_mst = 8.8
                if 3 < gpa_score <= 4:
                    expected_mst = 13.2

        elif ('kidney' in cancer) | ('renal' in cancer):
            flag = 1
            if not info[['KPS', 'BM']].isna().any():
                # Renal cell carcinoma (RCC)
                gpa_score = 0
                if info['KPS'] >= 70:
                    gpa_score += 1
                if info['KPS'] >= 90:
                    gpa_score += 1

                if info['BM'] <= 3:
                    gpa_score += 1
                if info['BM'] <= 1:
                    gpa_score += 1

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.3
                if 1 < gpa_score <= 2:
                    expected_mst = 7.3
                if 2 < gpa_score <= 3:
                    expected_mst = 11.3
                if 3 < gpa_score <= 4:
                    expected_mst = 14.8

        elif ('oesophagus' in cancer) | ('liver' in cancer) | ('stomach' in cancer) | ('pancreas' in cancer) | \
                ('colon' in cancer) | ('anal' in cancer):
            flag = 1
            if not info[['KPS']].isna().any():

                gpa_score = 0
                if info['KPS'] >= 70:
                    gpa_score += 1
                if info['KPS'] >= 80:
                    gpa_score += 1
                if info['KPS'] >= 90:
                    gpa_score += 1
                if info['KPS'] >= 100:
                    gpa_score += 1

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.1
                if 1 < gpa_score <= 2:
                    expected_mst = 4.4
                if 2 < gpa_score <= 3:
                    expected_mst = 6.9
                if 3 < gpa_score <= 4:
                    expected_mst = 13.5

        if flag == 0:
            # for now, we just do not predict MST or DS-GPA for these patients
            if not info[['Age', 'KPS', 'ECM', 'BM']].isna().any():
                # GPA
                gpa_score = 0
                if info['KPS'] >= 70:
                    gpa_score += 0.5
                if info['KPS'] >= 90:
                    gpa_score += 0.5

                if info['Age'] / 365 <= 60:
                    gpa_score += 0.5
                if info['Age'] / 365 <= 50:
                    gpa_score += 0.5

                if info['ECM'].lower() == 'no':
                    gpa_score += 1

                if info['BM'] <= 3:
                    gpa_score += 0.5
                if info['BM'] <= 1:
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3.1
                if 1 < gpa_score <= 2:
                    expected_mst = 5.4
                if 2 < gpa_score <= 3:
                    expected_mst = 9.6
                if 3 < gpa_score <= 4:
                    expected_mst = 16.7

                gpa_score = np.nan
                expected_mst = np.nan

    elif method == 'Sperduto2020':
        # From Survival in Patients With Brain Metastases: Summary Report on the Updated
        # Diagnosis-Specific Graded Prognostic Assessment and Definition of the Eligibility Quotient

        if 'lung' in cancer:
            flag = 1
            if not info[['Age', 'KPS', 'ECM', 'BM']].isna().any():

                gpa_score = 0
                if (info['Age'] / 365) < 70:
                    gpa_score += 0.5

                if info['KPS'] == 80:
                    gpa_score += 0.5
                elif info['KPS'] >= 90:
                    gpa_score += 1

                if info['ECM'].lower() == 'no':
                    gpa_score += 1

                if info['BM'] < 5:
                    gpa_score += 0.5

                # expected MST
                if 'adenocarcinoma' in cancer:
                    if gpa_score <= 1:
                        expected_mst = 7
                    elif gpa_score <= 2:
                        expected_mst = 13
                    elif gpa_score <= 3:
                        expected_mst = 25
                    elif gpa_score <= 4:
                        expected_mst = 46
                else:
                    if gpa_score <= 1:
                        expected_mst = 5
                    elif gpa_score <= 2:
                        expected_mst = 10
                    elif gpa_score <= 3:
                        expected_mst = 13
                    elif gpa_score <= 4:
                        expected_mst = np.nan

        elif 'breast' in cancer:
            flag = 1
            if not info[['Age', 'KPS', 'BM', 'ECM']].isna().any():

                gpa_score = 0
                if (info['Age'] / 365) < 60:
                    gpa_score += 0.5

                if 70 <= info['KPS'] <= 80:
                    gpa_score += 0.5
                elif 90 <= info['KPS'] <= 100:
                    gpa_score += 1

                if info['BM'] <= 1:
                    gpa_score += 0.5

                if info['ECM'].lower() == 'no':
                    gpa_score += 0.5

                if 'her2 pos' in cancer:
                    gpa_score += 1.5
                elif 'hormone receptor pos' in cancer:
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 6
                if 1 < gpa_score <= 2:
                    expected_mst = 13
                if 2 < gpa_score <= 3:
                    expected_mst = 24
                if 3 < gpa_score <= 4:
                    expected_mst = 36

        elif 'melanoma' in cancer:
            flag = 1
            if not info[['Age', 'KPS', 'BM', 'ECM']].isna().any():

                gpa_score = 0
                if (info['Age'] / 365) < 70:
                    gpa_score += 0.5

                if info['KPS'] == 80:
                    gpa_score += 0.5
                elif 90 <= info['KPS'] <= 100:
                    gpa_score += 1

                if info['BM'] <= 1:
                    gpa_score += 1
                elif info['BM'] <= 4:
                    gpa_score += 0.5

                if info['ECM'].lower() == 'no':
                    gpa_score += 1

                if 'braf mutated' in cancer:
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 5
                if 1 < gpa_score <= 2:
                    expected_mst = 8
                if 2 < gpa_score <= 3:
                    expected_mst = 16
                if 3 < gpa_score <= 4:
                    expected_mst = 34

        elif 'kidney' in cancer:  # Renal cell carcinoma (RCC)
            flag = 1
            if not info[['KPS', 'BM', 'ECM']].isna().any():

                gpa_score = 0
                if info['KPS'] == 80:
                    gpa_score += 1
                elif info['KPS'] >= 90:
                    gpa_score += 2

                if info['BM'] <= 4:
                    gpa_score += 1

                if info['ECM'].lower() == 'no':
                    gpa_score += 0.5

                if True:  # because hemoglobin; is unknow
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 4
                if 1 < gpa_score <= 2:
                    expected_mst = 12
                if 2 < gpa_score <= 3:
                    expected_mst = 17
                if 3 < gpa_score <= 4:
                    expected_mst = 35

        elif ('oesophagus' in cancer) | ('liver' in cancer) | ('stomach' in cancer) | (
                'pancreas' in cancer) | ('colon' in cancer) | ('anal' in cancer):
            # Gastrointestinal (GI) cancers
            flag = 1
            if not info[['Age', 'KPS', 'BM', 'ECM']].isna().any():

                gpa_score = 0
                if (info['Age'] / 365) < 60:
                    gpa_score += 0.5

                if info['KPS'] == 80:
                    gpa_score += 1
                elif info['KPS'] >= 90:
                    gpa_score += 2

                if info['BM'] <= 1:
                    gpa_score += 1
                elif info['BM'] <= 3:
                    gpa_score += 0.5

                if info['ECM'].lower() == 'no':
                    gpa_score += 0.5

                # expected MST
                if gpa_score <= 1:
                    expected_mst = 3
                if 1 < gpa_score <= 2:
                    expected_mst = 7
                if 2 < gpa_score <= 3:
                    expected_mst = 11
                if 3 < gpa_score <= 4:
                    expected_mst = 17

        if flag == 0:
            # for now, we just do not predict MST or DS-GPA for other patients
            gpa_score = np.nan
            expected_mst = np.nan
    return gpa_score, expected_mst


def computed_RANO(diameter, lesion, RANO):
    # TODO CLEAN
    """New RANO RESPONSE, use flair, clinical status for PD. Values are update for evolution"""
    idx = [x in lesion[lesion].index for x in list(diameter['VOI'].values)]
    baseline = compute_evolution(diameter[idx], reference='baseline')
    nadir = compute_evolution(diameter[idx], reference='nadir')
    new_lesion = check_new_lesions(diameter)
    RANO = RANO.set_index('Session')

    common_index = new_lesion.index.union(RANO.index)
    new_lesion = new_lesion.reindex(common_index)
    RANO = RANO.reindex(common_index)

    _, vol = compute_sum(diameter[idx])
    val = vol.copy().values[0]
    for i in range(1, len(vol.columns)):
        vol[vol.columns[i]] = val[i] - val[:i].min()
        # TODO: check : unit, here need mm
    for ses in nadir.index.values:
        if (new_lesion.loc[ses, 'New'] or RANO.loc[ses, 'Flair response'] ==
                'Increase' or RANO.loc[ses, 'Clinical status'] == 'Decrease'):
            baseline.loc[ses, 'Response'] = 'PD'
            # TODO: baseline or nadir for evolution?

        elif (nadir.loc[ses, 'Evolution'] >= 25) & (vol[ses] > 5).any():
            baseline.loc[ses, 'Response'] = 'PD'
            baseline.loc[ses, 'Evolution'] = nadir.loc[ses, 'Evolution']

        elif (baseline.loc[ses, 'Evolution'] <= -100) & (diameter[diameter['Session'] == ses]['Value'] < 10).all() and \
                RANO.loc[ses, 'Corticosteroids'] == 0:
            baseline.loc[ses, 'Response'] = 'CR'

        elif baseline.loc[ses, 'Evolution'] <= -50:
            baseline.loc[ses, 'Response'] = 'PR'

        elif 25 > baseline.loc[ses, 'Evolution'] > -50:
            baseline.loc[ses, 'Response'] = 'SD'

        else:
            baseline.loc[ses, 'Response'] = 'SD'
    return baseline.reset_index(names='Session')


def compute_RANO_intern(diameter, lesion):
    # TODO CLEAN
    """New RANO RESPONSE, use flair, clinical status for PD. Values are update for evolution"""
    idx = [x in lesion[lesion].index for x in list(diameter['VOI'].values)]
    baseline = compute_evolution(diameter[idx], reference='baseline')
    nadir = compute_evolution(diameter[idx], reference='nadir')
    new_lesion = check_new_lesions(diameter)
    # RANO = RANO.set_index('Session')

    _, vol = compute_sum(diameter[idx])
    val = vol.copy().values[0]
    for i in range(1, len(vol.columns)):
        vol[vol.columns[i]] = val[i] - val[:i].min()

    # TODO: check : unit, here need mm

    for ses in nadir.index.values:
        if new_lesion.loc[ses, 'New']:
            baseline.loc[ses, 'Response'] = 'PD'
            # TODO: baseline or nadir for evolution?

        elif (nadir.loc[ses, 'Evolution'] >= 25) & (vol[ses] > 5).any():
            baseline.loc[ses, 'Response'] = 'PD'
            baseline.loc[ses, 'Evolution'] = nadir.loc[ses, 'Evolution']

        elif (baseline.loc[ses, 'Evolution'] <= -100) & (diameter[diameter['Session'] == ses]['Value'] < 10).all():
            baseline.loc[ses, 'Response'] = 'CR'

        elif baseline.loc[ses, 'Evolution'] <= -50:
            baseline.loc[ses, 'Response'] = 'PR'

        elif 25 > baseline.loc[ses, 'Evolution'] > -50:
            baseline.loc[ses, 'Response'] = 'SD'

        else:
            baseline.loc[ses, 'Response'] = 'SD'

    return baseline.reset_index(names='Session')


def get_time_until_response(response, start_end_response):
    # TODO to remove
    """Find the time until response based on the start_end_response value."""

    if start_end_response == "0_PD":
        for i, event in enumerate(response["Response"]):
            if event == "PD":
                return response["Time"].iloc[i]
    elif start_end_response == "PR_PR":
        count_number_PR = 0
        for i, event in enumerate(response["Response"]):
            if event in ['PR', 'CR']:
                count_number_PR += 1
            if event in ['PD', 'SD'] and count_number_PR:
                break
        return response["Time"].iloc[count_number_PR - 1] if count_number_PR else 0
    return 0


def merge_options(options={}, **kwargs):
    """Merge default options, user-provided options, and keyword arguments.

    This function merges the default options, user-provided options, and keyword arguments
    in the specified order of priority: default_options < options < kwargs.

    Args:
        options (dict, optional): User-provided options. Defaults to {}.
        **kwargs: Keyword arguments to override default and user-provided options.

    Returns:
        tuple: A tuple of merged options in the same order as defined in default_options.
    """
    default_options = {
        "followup_time": None,
        "visits": None,
        "metric": "Volume",
        "criteria": "auto",
        "cutoff_date": datetime.now().strftime("%d/%m/%Y"),
        "groups": None,
        "population": None,
        "save_figure": True,
        "adjust_pfs": False,
        "population_text": None,
        "stat_analysis": False,
        "list_colors": None
    }

    # Merge dictionaries in the order of priority: default_options < options < kwargs
    # Dictionaries to the right will override the values of dictionaries to the left
    merged_options = {**default_options, **options, **kwargs}

    return (
        merged_options["followup_time"],
        merged_options["visits"],
        merged_options["metric"],
        merged_options["criteria"],
        merged_options["cutoff_date"],
        merged_options["groups"],
        merged_options["population"],
        merged_options["save_figure"],
        merged_options["adjust_pfs"],
        merged_options["population_text"],
        merged_options["stat_analysis"],
        merged_options["list_colors"]
    )


def fill_missing_data_knn(df, cov, neighbors=5):
    # Store original dtypes and column order
    df_time_to_event = df[cov]
    original_dtypes = df_time_to_event.dtypes
    original_columns = df_time_to_event.columns

    # Initialize dictionary to store label encoders
    label_encoders = {}
    # Transform categorical columns to numeric
    df_numeric = df_time_to_event.copy()
    # df_numeric.replace(np.nan, 'Unknown', inplace=True)
    for column in df_numeric.columns:
        if df_numeric[column].dtype == 'object' or df_numeric[column].dtype.name == 'category':
            le = LabelEncoder()
            # Fill NaNs with a placeholder string
            df_numeric[column].fillna(method='ffill', inplace=True)
            df_numeric[column] = df_numeric[column].astype(str)
            df_numeric[column] = le.fit_transform(df_numeric[column])
            label_encoders[column] = le

    df_numeric.replace('Unknown', np.nan, inplace=True)
    df_numeric[pd.isna(df_time_to_event)] = np.NaN

    # Impute all columns (now all numeric)
    imputer = KNNImputer(n_neighbors=neighbors, weights="uniform")
    imputed_data = imputer.fit_transform(df_numeric)

    # Create DataFrame with imputed values
    df_imputed = pd.DataFrame(imputed_data,
                              columns=df_numeric.columns,
                              index=df_numeric.index)

    df_reversed = reverse_transformation(df_imputed, label_encoders, original_dtypes, original_columns)
    df.update(df_reversed)
    return df


# Function to reverse the transformation (if needed)
def reverse_transformation(df_imputed, label_encoders, original_dtypes, original_columns):
    df_reversed = df_imputed.copy()
    for column, le in label_encoders.items():
        df_reversed[column] = le.inverse_transform(df_reversed[column].round().astype(int))

    # Restore original dtypes
    for column, dtype in original_dtypes.items():
        if column in label_encoders:
            df_reversed[column] = df_reversed[column].astype('category')
        else:
            df_reversed[column] = df_reversed[column].astype(dtype)

    # Reorder columns to match original dataframe
    df_reversed = df_reversed[original_columns]

    return df_reversed


def fill_missing_data(data, cov, method='5knn'):
    if method == '5knn':
        return fill_missing_data_knn(data, cov)
    if method == 'knn':
        return fill_missing_data_knn(data, cov, 1)
    # elif method == 'median':
    #     return fill_missing_with_median(data)
    else:
        return data


def safe_get_index(index, default=None):
    try:
        return index[0]  # Try to get the first value
    except IndexError:
        return default