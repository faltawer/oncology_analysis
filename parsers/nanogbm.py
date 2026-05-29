import os
import warnings
from datetime import datetime

import numpy as np
import pandas as pd
import regex as re

from clinlib.database import Database
from functions.utils.read_raw_data import save_xls
from functions.utils.utils_excel import generate_DataFrame_data

# CONSTANTS
percentage_warning_threshold = 0.2
PATIENT_CHANGE_W35_BY_W23 = ["NGBM-05-003"]


# UTILS

# Function to convert a date string in the format 'mm/dd/yyyy' to a datetime object
def apply_date(x):
    if type(x) is str:
        if re.fullmatch(r"\d{2}/\d{2}/\d{4}", x) is not None:
            return datetime.strptime(x, '%d/%m/%Y').replace(second=0)
    return x


# Next functions are used to parse AE
def merge_columns(row):
    if row['EIRELIE'] == 'RXT_TMZ' or row['CEIRELIEAAUTRE'] == "RXT_TMZ":
        return "RXT_TMZ"
    elif row['EIRELIE'] is not None:
        return row['EIRELIE']
    elif row['CEIRELIEAAUTRE'] is not None:
        return row['CEIRELIEAAUTRE']
    else:
        return None


def check_adverse_events(Column_name):
    """
    Check adverse events for 20% threshold and count top adverse events.

    Parameters:
        A dataFrame Serie.

    Returns:
        top_adverse_events (pandas DataFrame): DataFrame with the top adverse events and their counts.
    """
    elements = Column_name.value_counts()
    total_count = sum(elements.values)

    # Compare the count of the specific element with 20% of the total count
    for specific_element in elements.index:
        if elements[specific_element] > percentage_warning_threshold * total_count:
            warnings.warn(
                f"The element '{specific_element}' with count {elements[specific_element]} is more than {percentage_warning_threshold * 100}% of the total count ({elements[specific_element] / total_count * 100:.2f}%).")


def check_for_item(x, item):
    """Function return by default 'Yes' if the word is in the column."""
    return "Yes" if item in x.values else "No"


def rename_numeric_columns_to_grade(df):
    df.rename(columns=lambda col: f"Grade {col}" if col.isnumeric() else col, inplace=True)
    return df


# PARSERS

# Function to parse metadata related to clinical study patients
def parse_metadata(database: Database):
    mapping = get_mapping()
    center_id_column, patient_id_column, subject_id_column, visit_id_column = 'NOCENTRE', 'NOPATIENT', 'SUBJID', 'VISIT'
    date_id_column = {'DM': 'DNAISS', 'RANDO': 'DRANDO', 'CLINIQUE': 'EXCLIN', 'GLIOBLASTOME': 'DDIAG',
                      'ANAPATH': 'RESMGMT', 'RANO INCLUSION': 'DRANO', 'AGUIX': 'DPREPARATION', 'PK': 'DINJECTION',
                      'RANO SUIVI': 'DRANO', "FIN D'ETUDE": 'DEOSTUDY'}
    metadata = pd.DataFrame([])
    for sheet, column_mapping in mapping.items():
        source = read_metadata_sheet(database, sheet, center_id_column,
                                     patient_id_column, date_id_column[sheet])

        if metadata.empty:
            metadata['Patient'] = source[subject_id_column]

        source = filter_source_by_visit_id(source, metadata, visit_id_column)

        if len(source) == len(metadata):
            metadata = merge_one_to_one(source, metadata, column_mapping)
        else:
            metadata = handle_multiple_visits(source, metadata, column_mapping, visit_id_column)

    metadata = clean_up_metadata(database, metadata)
    quality_check(database, metadata)
    save_metadata_to_excel(metadata, database)


def get_mapping():
    return {'DM': {
        'NOCENTRE': 'Center',
        'AGE': 'Age',
        'SEXE': 'Gender'
    },
        'CLINIQUE': {
            'KARNOFSKY': 'KPS',
            'ECOG': 'ECOG'
        },
        'GLIOBLASTOME': {
            'DDIAG': 'Date of diagnosis',
            'TUMEURMULTIFOCALE': 'Multifocal',
            'BIOPSIE': 'Biopsy',
            'DCHIR': 'Surgery date', },

        'ANAPATH': {
            'MUTATIONIDH1': 'IDH1',
            'MUTATIONIDH2': 'IDH2',
            'RESMGMT': 'MGMT'},

        'AGUIX': {
            'DINJECTION': 'Injection date',
            'DOSEPRESCRITE': 'Dose'
        },
        "FIN D'ETUDE": {
            'DEOSTUDY': 'Off study date',
            'EOSDECES': 'Death',
            'CAUSEDECES': 'Cause of death',
            'DPROGR': 'Progression date (PFS)',
            'RAISONEOSTUDY': 'Study exit reason',

        },
        "RANO INCLUSION": {
            'DRANO': 'RANO inclusion',
            'LCSOMMEPRODS': 'RANO inclusion (sum)',
            'LESIONSNONCIBLE': 'RANO non target lesion inclusion',
        },
        "RANO SUIVI": {
            'DRANO': 'RANO date',
            'LCSOMMEPRODS': 'RANO value',
            'REPRANO': 'RANO response',
        },
        "RANDO": {
            "DRANDO": 'RANDO date',
            "BRAS": "Arm",
            "PHASE": "Phase",
            "RANDOMISATION": "Randomisation",
            "EXERESE": "Resection",
        }
    }


def read_metadata_sheet(database, sheet, center_id_column, patient_id_column, date_id_column):
    source = pd.read_excel(database.resources['resource'], skiprows=range(1), engine='openpyxl',
                           sheet_name=sheet, dtype={center_id_column: str, patient_id_column: str, date_id_column: str}) \
        .dropna(how='all', axis=0).sort_values('SUBJID')
    # source = source.applymap(lambda x: str(x) if pd.notna(x) else '')
    return source


def filter_source_by_visit_id(source, metadata, visit_id_column):
    if visit_id_column not in source:
        common_patients = set(metadata['Patient']).intersection(source['SUBJID'])
        source = source[source['SUBJID'].isin(common_patients)]
    return source


def merge_one_to_one(source, metadata, column_mapping):
    df = source.loc[source['SUBJID'] == metadata['Patient'], column_mapping.keys()]
    metadata = pd.concat([metadata, df.rename(columns=column_mapping)], axis=1)
    return metadata


def handle_multiple_visits(source, metadata, column_mapping, visit_id_column):
    for visit in source['VISIT'].unique():
        df = source.loc[source['VISIT'] == visit, column_mapping.keys()].reset_index(drop=True)
        tmp_mapping = {key: f"{value} - {visit}" for key, value in column_mapping.items()}
        metadata = pd.concat([metadata, df.rename(columns=tmp_mapping)], axis=1)
    return metadata


def quality_check(database, metadata):
    age_not_in_interval = metadata.query('18>Age | Age>75')
    if not age_not_in_interval.empty:
        print(f'ERROR PATIENT NOT WITH THE GOOD AGE {age_not_in_interval.Patient.unique()}')

    metadata['KPS'].replace('NF', np.NaN, inplace=True)
    metadata['KPS_numeric'] = pd.to_numeric(metadata['KPS'], errors='coerce')

    # Now you can safely query the numeric column
    result = metadata.query('KPS_numeric < 70')
    if not result.empty:
        print(f'Patient with a KPS too low (under 70%) {result}')

    removal_not_partial_biopsy = metadata[~(metadata['Resection'] == 'Partial') & ~(metadata['Resection'] == 'Biopsy')]
    if not removal_not_partial_biopsy.empty:
        print(f'Patient with Resection is not partial or biopsy {removal_not_partial_biopsy}')


def clean_up_metadata(database, metadata):
    life_expectancy = {"Biopsy": 9.4, "Partial": 13.5, "Complete": 18.8}

    metadata['Patient'] = [i.removeprefix('NGBM-') for i in metadata['Patient']]

    # Rename the columns.
    metadata['Phase'] = metadata['Phase'].replace('Extension', 'I')
    metadata['Phase'] = metadata['Phase'].replace({'Phase I': 'I', 'Phase II': 'II'})
    metadata['Arm'] = metadata['Arm'].replace(
        {'Bras expérimental': 'AGuIX', 'Bras contrôle': 'STUPP'})
    metadata['Resection'] = metadata['Resection'].replace({'Exerese partielle': 'Partial', 'Biopsie': 'Biopsy'})
    metadata['Group'] = metadata['Arm']
    metadata.loc[metadata['Patient'] == "01-001", 'Group'] = "AGuIX"
    metadata.loc[metadata['Patient'] == "01-002", 'Group'] = "AGuIX"

    filter_aguix = metadata['Group'] == 'AGuIX'
    df_aguix = metadata[filter_aguix][['RANDO date', 'Injection date - Visite S0']][8::].dropna()
    df_aguix = df_aguix.applymap(apply_date)
    df_aguix['diff'] = df_aguix['Injection date - Visite S0'] - df_aguix['RANDO date']
    # df_aguix['diff'].mean() and df_aguix['diff'].std()

    metadata['On study date'] = [metadata['Injection date - Visite S0'][i] if group == "AGuIX"
                                 else metadata['RANDO date'][i] for i, group in enumerate(metadata['Group'])]
    metadata['On study date'] = metadata['On study date'].fillna(metadata['RANDO date'])
    metadata['Study exit reason'] = metadata['Study exit reason'].replace('Décès', np.NaN)
    # metadata['Study exit date'] = pd.to_datetime(metadata['Study exit date'], dayfirst=True)
    metadata['Study exit date'] = pd.to_datetime(
        np.where(metadata['Study exit reason'].notna(), metadata['Off study date'], pd.NaT), dayfirst=True)

    metadata['Start'] = metadata['On study date']
    metadata['End'] = metadata['Off study date']
    metadata['Event'] = metadata['Death']
    # Convert in correct type
    for col in ['Start', 'End', 'Event date', 'On treatment date']:
        if col in metadata.columns:
            metadata[col] = pd.to_datetime(metadata[col], errors='coerce',
                                           dayfirst=True)  # Convert to datetime where possible
            metadata[col] = metadata[col].dt.strftime('%d/%m/%Y')  # Format as string

    metadata['Event OS date'] = pd.to_datetime(np.where(metadata['Death'] == 'Oui', metadata['Off study date'], None),
                                               dayfirst=True)
    metadata['On treatment date'] = metadata['On study date']

    metadata['Life expectancy'] = metadata['Resection'].map(life_expectancy)

    # TODO VERIFY OFF STUDY DATE WITHOUT DEATH
    metadata.loc[(~metadata['Off study date'].isna()) & ~(metadata['Death'] == 'Oui'), 'Event'] = 0

    # TODO CORRECT THE GROUP IF NO mG/KG
    # metadata.insert(loc=1, column='Group', value=["%d mg/kg" % i for i in metadata['Dose - Visite S0'].fillna(0)])
    # metadata['Group'].replace({"0 mg/kg": "STUPP", "100 mg/kg": 'AGuIX'}, inplace=True)
    metadata['Group'] = metadata['Arm']
    metadata.loc[metadata['Patient'] == "01-001", 'Group'] = "50 mg/kg"
    metadata.loc[metadata['Patient'] == "01-002", 'Group'] = "75 mg/kg"

    # If there is no data in Phase, remove the Group. #TODO verify if the data is available
    metadata['Group'] = np.where(metadata['Phase'].isna(), np.nan, metadata['Group'])

    # Translate in values
    metadata = metadata.replace(['Oui', 'Non'], [1, 0])
    metadata['MGMT'] = metadata['MGMT'].replace({'Méthylé': 1, 'Non méthylé': 0, 'Non interprétable': np.NaN})
    metadata['IDH2'] = metadata['IDH2'].replace({'D': 1, 'Oui': 0, 'Non interprétable': np.NaN})
    metadata['IDH1'] = metadata['IDH1'].replace({'Non interprétable': np.NaN})
    metadata = metadata.replace(['Homme', 'Femme'], ['Man', 'Woman'])

    metadata['Age group'] = np.where(metadata['Age'] <= 50, '≤50',
                                     np.where(metadata['Age'] <= 60, '50-60', '>60'))
    metadata['KPS group'] = pd.to_numeric(metadata['KPS'], errors='coerce')

    # Apply the condition while preserving NaN values
    metadata['KPS group'] = np.where(pd.notna(metadata['KPS group']) & (metadata['KPS group'] <= 80), '≤80',
                                     np.where(pd.notna(metadata['KPS group']), '>80', np.nan))

    # and in names of columns
    metadata.rename(columns={'Visite': 'Visit'}, inplace=True)

    # Drop rows with missing 'Patient' values and save the metadata to an Excel file
    metadata = metadata.dropna(subset=['Patient'])

    metadata_AE = pd.read_excel(database.parsers_setup['metadata_ae'], skiprows=range(1), engine='openpyxl',
                                sheet_name="AE", dtype={'SUBJID': str}).dropna(how='all', axis=0).sort_values(
        'NOPATIENT')

    # Select only the columns we are interested in.
    AE = metadata_AE[[
        'SUBJID',
        'NOCENTRE',
        # 'NOPATIENT', 'EINO',
        'EIDESCRIPTION', 'EIGRADE',
        # 'DDEBUTEI', 'ENCOURSEI', 'DFINEI', 'TDL', 'EITRT', 'EINOTRTCONCO',
        'EIRELIE', 'CEIRELIEAAUTRE', 'EIG']]

    # All the radiotherapy and chimio word in the two columns
    RXT = ['TMZ ET RXT', 'RXT TMZ', 'RXT + TMZ'] + ['RXT', 'TMZ']

    other = ['NON RELIE', 'CORTICOTHERAPIE'] + ['Autre']  # All the "other" in the two columns
    AE = AE.replace(RXT, 'RXT_TMZ').replace(other, 'Other').replace("Ne sait pas", "Unknown")
    AE['EIRELIE'].fillna('Unknown', inplace=True)
    AE['CEIRELIEAAUTRE'].fillna('Unknown', inplace=True)

    AE['Merged'] = AE.apply(merge_columns, axis=1)

    # Count the number of AE per patient and number of occurrences of each AE description
    AE['Number AE per patient'] = AE.groupby('SUBJID').cumcount() + 1
    AE['Count AE'] = AE['EIDESCRIPTION'].map(AE['EIDESCRIPTION'].value_counts())
    AE['Patient'] = [i.removeprefix('NGBM-') for i in AE['SUBJID']]

    check_adverse_events(AE['EIDESCRIPTION'])

    # For each patient, each grade get the number of Event
    AE_cible = AE.pivot_table(index='Patient', columns='EIGRADE', values='EIDESCRIPTION', aggfunc='count',
                              fill_value=0)

    # If the patient got a Serious AE/Aguix
    AE_cible['SAE'] = AE.groupby('Patient')["EIG"].apply(lambda x: x.eq("Oui").sum())

    # What is the reason of the AE (count)
    AE_cible['SAE possibly related to AGuIX'] = AE[AE['EIRELIE'].eq('AGuIX') & AE['EIG'].eq('Oui')].groupby(
        'Patient').size().reindex(AE_cible.index, fill_value=0)

    AE_cible = AE_cible.merge(AE.groupby('Patient')['Merged'].value_counts().unstack(fill_value=0), how='left',
                              on='Patient')
    AE_cible['SAE possibly related to AGuIX'] = AE[AE['EIRELIE'].eq('AGuIX') & AE['EIG'].eq('Oui')].groupby(
        'Patient').size().reindex(AE_cible.index, fill_value=0)

    # Rename, cleaning, and merging.
    AE_cible = rename_numeric_columns_to_grade(AE_cible)
    AE_cible.rename(columns={"AGuIX": 'AE possibly related to AGuIX'}, inplace=True)
    AE_cible['Total AE'] = (AE_cible.get('Grade 1', 0) + AE_cible.get('Grade 2', 0) + AE_cible.get('Grade 3', 0)
                            + AE_cible.get('Grade 4', 0) + AE_cible.get('Grade 5', 0))
    AE_cible = AE_cible.drop("NC", axis=1)
    AE_cible['SAE possibly related to AGuIX'] = 0
    AE_cible.reset_index(inplace=True)
    metadata = metadata.merge(AE_cible, on='Patient', how='left')
    metadata['Cancer type'] = 'Gliomastoma'
    metadata['ECOG'] = pd.to_numeric(metadata['ECOG'], errors='coerce')
    # metadata['Age group'] = np.where(metadata['Age'] > 50, '>50', '≤50')
    center = {"01": "1-Clermont-Ferrand",
              "02": "2-Grenoble",
              "03": "3-Lyon",
              "04": "4-Strasbourg",
              "05": "5-Brest",
              "06": "6-Nantes",
              "07": "7-Villejuif",
              "08": "8-Paris",
              }
    metadata['N°Center'] = metadata['Center']
    metadata['Center'] = metadata['Center'].map(center)
    return metadata


def save_metadata_to_excel(metadata, database):
    # Apply the 'apply_date' function to the entire metadata DataFrame to convert date strings to datetime objects
    metadata = metadata.applymap(apply_date)
    columns_to_move = ['Patient', 'Group', 'Age', 'Gender', 'Start', 'End', 'On study date', 'Study exit date']

    # Get the columns that are not in columns_to_move
    other_columns = [col for col in metadata.columns if col not in columns_to_move]

    # Rearrange the columns
    metadata = metadata[columns_to_move + other_columns]

    database.resources['metadata'] = os.path.join(database.path, 'metadata.xlsx')
    metadata.to_excel(database.resources['metadata'], index=False, engine='openpyxl')


# Function to parse data related to clinical study patients' responses and lesions
def parse_data(database: Database):
    # Read data related to RANO inclusion from the 'metadata' Excel file
    rano_inclusion = pd.read_excel(database.resources['resource'], skiprows=range(1), engine='openpyxl',
                                   sheet_name="RANO INCLUSION", dtype={'NOCENTRE': str, 'NOPATIENT': str}
                                   ).dropna(how='all', axis=0).sort_values('SUBJID')
    # rano_chir = pd.read_excel(database.resources['resource'], skiprows=range(1), engine='openpyxl',
    #                           sheet_name="GLIOBLASTOME", dtype={'NOCENTRE': str, 'NOPATIENT': str}
    #                           ).dropna(how='all', axis=0).sort_values('SUBJID')

    # Read data related to RANO followup from the 'metadata' Excel file
    rano_followup = pd.read_excel(database.resources['resource'], skiprows=range(1), engine='openpyxl',
                                  sheet_name="RANO SUIVI", dtype={'NOCENTRE': str, 'NOPATIENT': str}
                                  ).dropna(how='all', axis=0).sort_values('SUBJID')
    # rando = pd.read_excel(database.resources['resource'], skiprows=range(1), engine='openpyxl',
    #                       sheet_name="RANDO", dtype={'NOCENTRE': str, 'NOPATIENT': str}
    #                       ).dropna(how='all', axis=0).sort_values('SUBJID')

    large_diameters = pd.read_excel(database.resources['measures'], engine='openpyxl',
                                    sheet_name="large diameters", dtype={'Patient': str}
                                    )
    small_diameters = pd.read_excel(database.resources['measures'], engine='openpyxl',
                                    sheet_name="small diameters", dtype={'Patient': str}
                                    )

    rano_inclusion = rano_inclusion.applymap(apply_date)
    rano_followup = rano_followup.applymap(apply_date)
    # rando = rando.applymap(apply_date)

    # Replace some visit names with shorter versions
    rano_followup = rano_followup.replace([
        'Visite C1 (S11 = J70)',
        'Visite C4 (S23 = J154)',
        'Visite de Fin de Traitement',
        "Suivi jusqu'à Progression (3M)",
        "Suivi jusqu'à Progression (6M)",
        "Suivi jusqu'à Progression (9M)",
        "Suivi jusqu'à Progression (12M)",
        "Suivi jusqu'à Progression (15M)",
        "Suivi jusqu'à Progression (18M)"],
        ['W11', 'W23', 'W35', 'M3', 'M6', 'M9', 'M12', 'M15', 'M18']
    )
    rano_followup = rano_followup.dropna(subset='DRANO')

    # Dictionary for fallback values
    # TODO CORRECT THE BASELINE WITH THE NEW UPDATE
    # subjid_dict = {'NGBM-01-010': '05/09/2023', 'NGBM-01-018': '30/07/2024', 'NGBM-01-019': '08/08/2024'}
    # subjid_dict = {k: pd.to_datetime(v, dayfirst=False) for k, v in subjid_dict.items()}

    # Create a new column with the desired logic
    # rano_chir['FinalDate'] = (pd.to_datetime(
    #     rano_chir['DCHIR']
    #     .fillna(rano_chir['DBIOP']), dayfirst=True) + pd.DateOffset(months=1, dayfirst=True)).combine_first(rano_chir['SUBJID'].map(subjid_dict))  # Fallback to dictionary

    # Replace some response values with shorter versions
    rano_followup = rano_followup.replace(
        ['Stabilité (SD)', 'Progression (PD)', 'PseudoProg (PsPD)', 'Rép.partielle (RP)'], ['SD', 'PD', 'PsPD', 'PR'])

    # Check if the 'data' folder exists, and if not, create it
    if not os.path.exists(database.folders['data']):
        os.makedirs(database.folders['data'])

    number_of_lesion = ['LC1', 'LC2', 'LC3', 'LC4', 'LC5']
    columns = ['Time', 'Study', 'Session', 'VOI', 'Value', 'Unit']

    # Convert date columns to datetime
    # rando['DRANDO'] = pd.to_datetime(rando['DRANDO'], format='%d/%m/%Y')
    # # rano_inclusion['DRANO'] = pd.to_datetime(rano_inclusion['DRANO'], format='%d/%m/%Y')
    # # Merge DataFrames on SUBJID

    # merged = pd.merge(rando, rano_inclusion, on='SUBJID')[['SUBJID', 'DRANDO', 'DRANO']].dropna()
    #
    # # Calculate the time difference in days
    # merged['TimeDiff'] = (merged['DRANO'] - merged['DRANDO']).dt.days
    #
    # # Group by SUBJID and calculate the mean time difference
    # mean_time_diff = merged['TimeDiff'].mean()
    # df['DRANDO'] = pd.to_datetime(df['DRANDO'])
    # df['DRANO'] = pd.to_datetime(df['DRANO'])
    #
    # # Calculate the time difference in days
    # df['TimeDiff'] = (df['DRANO'] - df['DRANDO']).dt.days

    # Group by SUBJID and calculate the mean time difference
    # mean_time_diff = df.groupby('SUBJID')['TimeDiff'].mean().reset_index()

    metadata = database.get_metadata()
    for patient in rano_inclusion['SUBJID']:
        # Create 3 DataFrames to store lesion diameter (d), total diameter (D), and RANO response data for each patient

        visit = 'Baseline'

        date_0 = metadata[metadata['Patient'] == patient[5:]]['Start'].values[0]
        # Using the start (currenlty rando or first treatment date)
        # date_RANO =rano_chir.loc[rano_inclusion['SUBJID'] == patient, 'FinalDate'].values[0]
        Diameter, d, RANO = generate_DataFrame_data()

        # for visit in ['Baseline', 'W11', 'W23']:
        #     d_val_no_clinic = small_diameters.loc[small_diameters['Patient'] == patient[5:]][visit].values[0]
        #     D_val_no_clinic = large_diameters.loc[large_diameters['Patient'] == patient[5:]][visit].values[0]
        #     Diameter_intern = pd.concat([Diameter, pd.DataFrame([[0, date_0, visit, '001', D_val_no_clinic, 'mm']],
        #                                                         columns=columns)])
        #     d_intern = pd.concat([d, pd.DataFrame([[0, date_0, visit, '001', d_val_no_clinic, 'mm']],
        #                                           columns=columns)])
        # Followup
        rano_tmp = rano_followup.loc[rano_followup['SUBJID'] == patient]
        # Check if 'W23' and 'W35' exist and are not None or NaN
        if ('W23' in rano_tmp['VISIT'].values and rano_tmp[rano_tmp['VISIT'] == 'W23']['REPRANO'].notna().all()) and \
                ('W35' in rano_tmp['VISIT'].values and rano_tmp[rano_tmp['VISIT'] == 'W35']['REPRANO'].notna().all()):
            # Check if the data for VISIT 'W23' is the same as for 'W35'
            if rano_tmp[rano_tmp['VISIT'] == 'W23'].equals(rano_tmp[rano_tmp['VISIT'] == 'W35']):
                # Remove the row with VISIT 'W35' from rano_tmp
                rano_tmp = rano_tmp[rano_tmp['VISIT'] != 'W35']

        if patient in PATIENT_CHANGE_W35_BY_W23:
            print('Patient 05-003: Replace W35 with W23')
            rano_tmp.replace('W35', 'W23', inplace=True)

        for lesion in number_of_lesion:  # ['LNC1', 'LNC2', 'LNC3', 'LNC4', 'LNC5']
            # Baseline
            visit = 'Baseline'
            d_val = rano_inclusion.loc[rano_inclusion['SUBJID'] == patient, '%sPETITAXE' % lesion].values[0]
            D_val = rano_inclusion.loc[rano_inclusion['SUBJID'] == patient, '%sGRANDAXE' % lesion].values[0]

            # Add baseline data to the 'd' and 'Diameter' DataFrames
            d = pd.concat([d, pd.DataFrame([[0, date_0, visit, lesion, d_val, 'mm']],
                                           columns=columns)])
            Diameter = pd.concat([Diameter, pd.DataFrame([[0, date_0, visit, lesion, D_val, 'mm']],
                                                         columns=columns)])
            RANO = pd.concat([Diameter, pd.DataFrame([[0, date_0, visit, "SD", np.NaN, np.NaN, 0, np.NaN, np.NaN]],
                                                     columns=['Time', 'Study', 'Session', 'Response',
                                                              'T1 gadolinium enhancing disease',
                                                              'Flair response', 'New lesion', 'Corticosteroids',
                                                              'Clinical status'])])

            for visit in rano_tmp['VISIT'].unique():
                date = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'DRANO'].values[0]
                time = (date - date_0) / np.timedelta64(1, 'D')
                d_val = rano_tmp.loc[rano_tmp['VISIT'] == visit, '%sPETITAXE' % lesion].values[0]
                d_val = pd.to_numeric(d_val, errors='coerce')  # Make sure it's a numerical values, else NAN.
                D_val = rano_tmp.loc[rano_tmp['VISIT'] == visit, '%sGRANDAXE' % lesion].values[0]
                D_val = pd.to_numeric(D_val, errors='coerce')
                response = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'REPRANO'].values[0]
                gadolinium = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'CONCLUSIONT1GADOLINIUM'].values[0]
                flair = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'CONCLUSIONT2FLAIR'].values[0]
                newlesion = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'NOUVELLELESION'].values[0]
                corticosteroids = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'CORTICOTHERAPIE'].values[0]
                clinical = rano_tmp.loc[rano_tmp['VISIT'] == visit, 'EVOLSTATUTNEURO'].values[0]

                # Add followup data to the 'd', 'Diameter', and 'RANO' DataFrames
                d = pd.concat([d, pd.DataFrame([[time, date, visit, lesion, d_val, 'mm']],
                                               columns=columns)])
                Diameter = pd.concat([Diameter, pd.DataFrame([[time, date, visit, lesion, D_val, 'mm']],
                                                             columns=columns)])

                RANO = pd.concat(
                    [RANO, pd.DataFrame(
                        [[time, date, visit, response, gadolinium, flair, newlesion, corticosteroids, clinical]],
                        columns=['Time', 'Study', 'Session', 'Response', 'T1 gadolinium enhancing disease',
                                 'Flair response', 'New lesion', 'Corticosteroids', 'Clinical status'])])
                RANO = RANO.replace(['Oui', 'Non'], [1, 0])
                RANO = RANO.replace(['Augmentation', 'Dose augmentée'], 'Increase')
                RANO = RANO.replace(['Stabilité', 'Dose stable'], 'Stable')
                RANO = RANO.replace(['Diminution', 'Dose diminuée'], 'Decrease')
                RANO = RANO.replace({'Détérioration': 'Deterioration'})

        # Save the processed data for the patient in separate Excel files
        d = d.dropna(subset=['Value']).sort_values(['Time', 'VOI'])
        Diameter = Diameter.dropna(subset=['Value']).sort_values(['Time', 'VOI'])
        RANO = RANO.dropna(subset=['Response']).sort_values(['Time']).drop_duplicates()

        pat = patient[5:]
        if pat in large_diameters.Patient.unique() and pat in small_diameters.Patient.unique():
            large_diameters['Session'] = 'Value'
            Diameter_intern = large_diameters[large_diameters['Patient'] == pat].set_index('Session').T
            Diameter_intern = Diameter_intern.drop('Patient')
            Diameter_intern['VOI'] = '001'
            Diameter_intern['Unit'] = 'mm'
            Diameter_intern = Diameter_intern.reset_index()
            Diameter_intern.columns = ['Session', 'Value', 'VOI', 'Unit']
            Diameter_intern = Diameter_intern.merge(Diameter[['Time', 'Study', 'Session']], on='Session', how='left')
            Diameter_intern = Diameter_intern[Diameter.columns]

            small_diameters['Session'] = 'Value'
            Small_intern = small_diameters[small_diameters['Patient'] == pat].set_index('Session').T
            Small_intern = Small_intern.drop('Patient')
            Small_intern['VOI'] = '001'
            Small_intern['Unit'] = 'mm'
            Small_intern = Small_intern.reset_index()
            Small_intern.columns = ['Session', 'Value', 'VOI', 'Unit']
            Small_intern = Small_intern.merge(Diameter[['Time', 'Study', 'Session']], on='Session', how='left')
            Small_intern = Small_intern[Diameter.columns]

            def calculate_study_date(base_date, weeks):
                return base_date + pd.to_timedelta(weeks, unit='W')

            # Fill 'Study' and 'Time' columns
            baseline_date = Diameter_intern.loc[Diameter_intern['Session'] == 'Baseline', 'Study'].values[0]
            Diameter_intern['Study'] = Diameter_intern.apply(
                lambda row: calculate_study_date(baseline_date, int(row['Session'][1:])) if pd.isna(row['Study']) and
                                                                                            row[
                                                                                                'Session'] != 'Baseline' else
                row['Study'], axis=1)
            Small_intern['Study'] = Diameter_intern.apply(
                lambda row: calculate_study_date(baseline_date, int(row['Session'][1:])) if pd.isna(row['Study']) and
                                                                                            row[
                                                                                                'Session'] != 'Baseline' else
                row['Study'], axis=1)
            Diameter_intern['Time'] = Diameter_intern.apply(
                lambda row: int(row['Session'][1:]) * 7 if pd.isna(row['Time']) and row['Session'] != 'Baseline' else
                row['Time'], axis=1)
            Small_intern['Time'] = Diameter_intern.apply(
                lambda row: int(row['Session'][1:]) * 7 if pd.isna(row['Time']) and row['Session'] != 'Baseline' else
                row['Time'], axis=1)

            if pd.isna(Diameter_intern.loc[Diameter_intern['Session'] == 'Baseline', 'Time'].values[0]):
                Diameter_intern.loc[Diameter_intern['Session'] == 'Baseline', 'Time'] = 0
            Diameter_intern = Diameter_intern.dropna(subset=['Value']).sort_values(['Time']).drop_duplicates()

            if pd.isna(Small_intern.loc[Small_intern['Session'] == 'Baseline', 'Time'].values[0]):
                Small_intern.loc[Small_intern['Session'] == 'Baseline', 'Time'] = 0
            Small_intern = Small_intern.dropna(subset=['Value']).sort_values(['Time']).drop_duplicates()

        else:
            Diameter_intern = Diameter[:0]
            Small_intern = Diameter[:0]

        save_xls([d, Diameter, RANO, Diameter_intern, Small_intern],
                 ['d', 'Diameter', 'RANO', 'Diameter_intern', 'd_intern'],
                 os.path.join(database.folders['data'], '%s.xlsx' % patient.removeprefix('NGBM-')))
