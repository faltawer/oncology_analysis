import os
import re
import shutil
from datetime import datetime
import numpy as np
import pandas as pd
from datetime import timedelta

from clinlib.database import Database
from functions.utils.utils import compute_gpa, format_dataframe, compute_revised_RECIST


# UTILS
def import_remarks(database: Database, path, ext=".xlsx"):
    for file in os.listdir(path):
        if ("remarques" in file) & file.endswith(ext):
            shutil.copy(os.path.join(path, file), os.path.join(database.path, "raw"))


def get_clinical_metadata(database, metadata, labels):
    if type(labels) is str:
        labels = [labels]
    add_meta = pd.read_excel(database.resources["clinic"], skiprows=4)
    data = pd.DataFrame([], columns=labels, index=metadata.index)
    for index in metadata.index:
        patient = metadata.loc[index, "Patient"]
        if patient in list(add_meta["Patient number"]):
            data.loc[index] = add_meta.loc[add_meta[add_meta["Patient number"] == patient].index, labels].values
    return data


def patient_censored(metadata):
    metadata['Censored'] = metadata['End'].isna() | metadata['Study exit date'].notna()
    metadata['Censored'].replace({True: "Censored", False: 'Not Censored'})
    return metadata


def get_largest_meta_size(database, metadata):
    """
    This function retrieves the largest BM size for each patient from the provided database
    and metadata, and returns a list of these sizes.

    Args:
        database,  metadata

    Returns:
        dt (list): A list of the largest BM sizes for each patient in the metadata. If a patient
                   is not found in the database or does not have a BM size, np.nan is appended instead.
    """
    dt = list()

    # Get the list of patients and their IDs from the database
    patients = database.get_patients()
    ids = list(database.metadata.Patient.unique())

    # Iterate over each row in the metadata
    for p in metadata.index:
        if metadata.loc[p, "Patient"] in ids:
            idx = ids.index(metadata.loc[p, "Patient"])

            # Get the largest BM size for the patient
            bm, val = patients[idx].get_bm(which="largest", output="value")

            # Append the BM size to the list. If the patient does not have a BM size, append np.nan instead.
            dt.append(val[bm].get(0, np.nan))
        else:
            # If the patient ID is not found in the list of IDs, append np.nan to the list.
            dt.append(np.nan)
    return dt


def compute_ongoing_treatments(database, metadata):
    """
    Compute ongoing treatments for chemotherapy, immunotherapy, and stereotactic RT.
    """
    add_meta = pd.read_excel(database.resources["clinic"], skiprows=4)

    chemotherapy = [f for f in add_meta.columns if "Dates Chemotherapy/Targeted Therapy" in f]
    immunotherapy = [f for f in add_meta.columns if "Dates Immunotherapy" in f]
    stereo_rt = [f for f in add_meta.columns if "Dates Stereotactic radiotherapy" in f]

    data = pd.DataFrame([], columns=["Ongoing chemotherapy/targeted therapy", "Ongoing immunotherapy",
                                     "Ongoing stereotactic RT", ], )

    for index in metadata.index:
        patient = metadata.loc[index, "Patient"]
        if (add_meta.loc[
                add_meta[(add_meta["Patient number"] == patient)].index, chemotherapy].values == "Ongoing").any():
            data.loc[index, "Ongoing chemotherapy/targeted therapy"] = True
        else:
            data.loc[index, "Ongoing chemotherapy/targeted therapy"] = False

        if (add_meta.loc[
                add_meta[(add_meta["Patient number"] == patient)].index, immunotherapy].values == "Ongoing").any():
            data.loc[index, "Ongoing immunotherapy"] = True
        else:
            data.loc[index, "Ongoing immunotherapy"] = False

        if (add_meta.loc[add_meta[(add_meta["Patient number"] == patient)].index, stereo_rt].values == "Ongoing").any():
            data.loc[index, "Ongoing stereotactic RT"] = True
        else:
            data.loc[index, "Ongoing stereotactic RT"] = False

    return data


def insert_col(df, session_time_pairs):
    """Transform and insert Session and Time into a expert data """
    df = df.transpose()

    df.reset_index(inplace=True)
    melted = pd.melt(df, id_vars='index', var_name='VOI', value_name='Value')
    melted.rename(columns={'index': 'Session'}, inplace=True)

    # Define a mapping for session sorting
    session_order = {'Baseline': 0, 'W6': 1, 'M3': 2, 'M6': 3, 'M9': 4, 'M12': 5}
    melted['SessionOrder'] = melted['Session'].map(session_order)

    melted['Unit'] = 'mm'
    melted = melted.sort_values(by=['SessionOrder', 'Session'])
    melted.drop(columns=['SessionOrder'], inplace=True)
    if session_time_pairs is not None:
        melted = melted.merge(session_time_pairs, on='Session', how='left')
    else:
        melted['Study'] = '1900-01-01'
        melted['Time'] = ''

    melted.set_index('Time', inplace=True)
    melted = melted[["Study", 'Session', 'VOI', 'Value', 'Unit']]
    melted['Study'] = pd.to_datetime(melted['Study'], format="%Y-%m-%d")

    return melted


def recist(database, patient_id, metric="Diameter", new_lesion=None):
    """
    Calculate the RECIST (Response Evaluation Criteria In Solid Tumors) based on the provided patient's data.

    Parameters:
        database (Database): The database class containing patient information and data.
        patient_id (str): The ID of the patient in the format "XX-XXX".
        metric :
        new_lesion :

    Returns:
        DataFrame: A DataFrame containing the calculated RECIST values for lesions.
    """

    patient = database.get_patients(patient_ids=[patient_id])
    patient = patient[0]
    diameter = patient.get_data(metric)
    lesion = patient.get_lesion(metric)

    if not lesion.empty:
        result = compute_revised_RECIST(diameter, lesion).reset_index(names='Session')
        result = result.drop(columns=['Time', 'Evolution'])
        if new_lesion is not None:
            new_lesion = new_lesion.replace(np.NaN, 0)
            for session in result['Session']:
                if new_lesion.loc['Appearance of new metastases', session] == 'Yes':
                    # Update the 'Response' column to 'PD' for the current session
                    result.loc[result['Session'] == session, 'Response'] = 'PD'

        return result


def add_voi_for_metastases(data, disease):
    """
    Add Volume of Interest (VOI) for new metastases in each session.

    Args:
        data (pd.DataFrame): The input DataFrame containing session data.
        disease (pd.DataFrame): The DataFrame containing disease-related information.

    Returns:
        pd.DataFrame: A modified DataFrame with VOI added for new metastases.
    """

    # Reset the index of the input DataFrame
    data = data.reset_index()

    # Initialize the count of new metastases to 0
    prev_new_meta = 0

    # Iterate through unique sessions in the data
    for session in data['Session'].unique():
        # Filter data for the current session
        session_data = data[data['Session'] == session]

        # Check if there's a new metastasis appearance in the current session
        if disease[disease['Session'] == session]['Appearance of new metastases'].any():
            prev_new_meta += 1  # Increment count of new metastases

            # Find the maximum VOI within the session
            last_voi = session_data['VOI'].max()

            # Iterate to create a new VOI for each new metastasis
            for i in range(prev_new_meta):
                if pd.notna(last_voi):
                    new_voi = f'{int(last_voi) + (i + 1):03d}'
                else:
                    new_voi = '000'

                # Find the session index to insert the new row after
                session_index = session_data.index.max()

                # Create a new row with the updated 'VOI' value
                new_row = pd.DataFrame({
                    'Time': session_data['Time'].values[0],
                    'Study': session_data['Study'].values[0],
                    'Session': session_data['Session'].values[0],
                    'VOI': new_voi,
                    'Value': np.nan,
                    'Unit': session_data['Unit'].values[0],
                }, index=[session_index + 1])

                # Append the new row to the original DataFrame
                data = pd.concat([data.iloc[:session_index + 1], new_row, data.iloc[session_index + 1:]],
                                 ignore_index=True)

    # Set the 'Time' column as the index and return the modified DataFrame
    return data.set_index('Time')


def add_bm_size(database):
    """
    This function reads the metadata from an Excel file in the provided database,
    calculates the largest BM size for each patient, categorizes it into size bins (>5cm,<3cm, 3-5cm),
    counts the number of occurrences in each bin, and then writes the updated metadata back to the Excel file.

    Args:
        database: An object containing resources, including the metadata Excel file.

    Returns:
        None. However, it updates the metadata Excel file with new columns 'Main BM size' and 'Main BM size Count'.
    """
    # Read the metadata from the Excel file
    metadata = pd.read_excel(database.resources["metadata"], engine="openpyxl",
                             dtype={"Patient": str, "Group": str}, ).dropna(how="all", axis=0)

    # Insert a new column 'Main BM size' with the largest BM size for each patient
    metadata.insert(loc=len(metadata.columns), column="Main BM size", value=get_largest_meta_size(database, metadata), )

    # Categorize the BM size into '<3cm', '3-5cm', and '>5cm' bins
    metadata["Main BM size"] = [np.nan if np.isnan(i) else ">5cm" if i > 50 else "<3cm" if i < 30 else "3-5cm" for i in
                                metadata["Main BM size"]]

    # Count the number of occurrences in each size bin
    counts = metadata["Main BM size"].value_counts()

    # Add a new column 'Main BM size Count' with the count of each size bin
    metadata["Main BM size Count"] = metadata["Main BM size"].map(counts)

    # Replace 'YES' and 'NO' with True and False, respectively, in the metadata
    metadata = metadata.replace(["YES", "NO"], [True, False])

    # Write the updated metadata back to the Excel file
    metadata.to_excel(database.resources["metadata"], index=False, engine="openpyxl")


# PARSERS
def parse_metadata(database: Database):
    metadata = read_metadata(database)
    metadata = add_required_columns(metadata)
    metadata = add_clinical_metadata(database, metadata)
    metadata = add_clinical_history(database, metadata)
    metadata = rename_columns(metadata)
    metadata = modify_existing_data(metadata)
    metadata = patient_censored(metadata)
    metadata.to_excel(database.resources["metadata"], index=False, engine="openpyxl")


def read_metadata(database):
    """Read metadata from Excel file and perform initial cleanup."""
    metadata = pd.read_excel(database.resources["resource"], skiprows=range(8),
                             engine="openpyxl", dtype={"Patient": str, "Group": str}, ).dropna(how="all", axis=0)
    metadata = metadata.rename(columns={"Study": "Trial_Study"})
    metadata = metadata.dropna(subset="Patient")

    return metadata


def add_required_columns(metadata):
    """Add required columns to metadata DataFrame."""
    metadata.insert(loc=len(metadata.columns), column="On treatment date", value=metadata["Start WBRT"], )
    metadata.insert(loc=len(metadata.columns), column="Off treatment date", value=np.nan)
    metadata.insert(loc=len(metadata.columns), column="On study date", value=metadata["Start WBRT"])
    metadata.insert(loc=len(metadata.columns), column="Off study date", value=metadata["End of follow-up date"], )
    metadata["Start"] = metadata['On treatment date']
    metadata["End"] = metadata["Off study date"]
    # metadata.insert(loc=len(metadata.columns), column="Off study date", value=metadata["Off study date"])
    metadata.insert(loc=len(metadata.columns), column="Event",
                    value=metadata["Death during the study"].replace(["YES", "NO"], [True, False]))
    metadata.insert(loc=len(metadata.columns), column="Event OS date", value=metadata["Death date (during study)"])
    metadata.insert(loc=len(metadata.columns), column="Event OS date (all)", value=metadata["Death date (all)"])

    pattern = re.compile(r'follow\-?up\s+completed', re.IGNORECASE)
    filter_study_exit_completed = metadata['Study exit reason'].str.contains(pattern).fillna(False)

    metadata['Study exit date'] = metadata['Study exit date'].where(~filter_study_exit_completed, np.nan)
    return metadata


def add_clinical_history(database, metadata):
    diagnostic_number = 2
    BM_number = 1
    clinic = pd.read_excel(database.resources['clinic'], skiprows=range(4), engine='openpyxl').dropna(how='all', axis=0)
    clinic['Patient'] = clinic['Patient number']
    clinic.dropna(subset=['Patient'], inplace=True)
    # metadata = metadata.merge(clinic, on='Patient', how='left')
    metadata['Date of initial diagnosis'] = metadata['Patient'].map(
        clinic.set_index('Patient')['Date of initial diagnosis'])
    metadata['Date of initial diagnosis of brain metastases'] = metadata['Patient'].map(
        clinic.set_index('Patient')['Date of initial diagnosis of brain metastases'])
    metadata['EGFR'] = clinic['If Lung cancer, precise: EGFR mutated']
    metadata['Prior intra-cranial local treatment'] = metadata['Patient'].map(
        clinic.set_index('Patient')['History of local intracranial treatment']).replace(['Yes', 'No', ''],
                                                                                        [True, False, np.nan])

    # Calculate time since initial diagnosis and initial diagnosis of brain metastases
    metadata['Time initial diagnosis'] = (pd.to_datetime(metadata['Date of initial diagnosis']) -
                                          metadata[
                                              'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365
    metadata['Time initial BM'] = (pd.to_datetime(metadata['Date of initial diagnosis of brain metastases']) -
                                   metadata[
                                       'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365
    metadata['Time initial diagnosis group'] = metadata['Time initial diagnosis'].apply(
        lambda x: f'>{diagnostic_number}' if x < -diagnostic_number else (
            f"<={diagnostic_number}" if x > -diagnostic_number else None))
    metadata['Time initial BM group'] = metadata['Time initial BM'].apply(
        lambda x: f'>{BM_number}' if x < -BM_number else (f"<={BM_number}" if x > -BM_number else None))
    return metadata


def add_clinical_metadata(database, metadata):
    """Add clinical metadata to metadata DataFrame."""
    metadata.insert(loc=len(metadata.columns), column="Presence of extracranial metastases at inclusion",
                    value=get_clinical_metadata(database, metadata,
                                                'Presence of extracranial metastases at the time of inclusion'))
    metadata[['GPA_2012', 'Expected_2012']] = compute_gpa(metadata, method="Sperduto2012")
    metadata[['GPA_2020', 'Expected_2020']] = compute_gpa(metadata, method="Sperduto2020")
    # print(metadata.loc[metadata['Expected_2012'].isna()].to_excel('version_2.xlsx'))

    # metadata["DS-GPA"] = ["≤1" if g <= 1 else ">1" if g > 1 else np.nan for g in
    #                       metadata['GPA']]
    metadata["DS-GPA"] = np.where(metadata['GPA_2012'] <= 1, '≤1', np.where(metadata['GPA_2012'] > 1, '>1', np.nan))
    metadata["DS-GPA CRF"] = get_clinical_metadata(database, metadata, 'DS-GPA score')
    metadata["DS-GPA CRF"] = [i.replace(' ', '') if type(i) is str else i for i in metadata["DS-GPA CRF"]]
    # metadata.insert(loc=len(metadata.columns), column="Expected",
    #                 value=compute_gpa(metadata, method="Sperduto2012")[1], )
    metadata.insert(loc=len(metadata.columns), column="Age group",
                    value=[">70" if g > 70 else "≤70" if g <= 70 else np.nan for g in metadata["Age"] / 365], )
    metadata.insert(loc=len(metadata.columns), column="Primary cancer", value=metadata["Cancer type"], )
    metadata.loc[~metadata["Primary cancer"].str.lower().isin(["lung", "breast"]), "Primary cancer"] = "Others"
    metadata.insert(loc=len(metadata.columns), column="Sizes of BM",
                    value=["≤60 mm" if g <= 60 else ">60 mm" if g > 60 else np.nan for g in
                           metadata["Sum of target lesion largest diameters MRI BL (mm) NHT"]], )
    metadata.insert(loc=len(metadata.columns), column="Sizes of BM CRF",
                    value=["≤60 mm" if g <= 60 else ">60 mm" if g > 60 else np.nan for g in
                           metadata["Sum of target lesion largest diameters MRI BL (mm)"]], )

    metadata.insert(loc=len(metadata.columns), column="ECOG PS group",
                    value=[">1" if g > 1 else "≤1" if g <= 1 else np.nan for g in metadata["ECOG PS"]], )
    metadata.insert(loc=len(metadata.columns), column="Number of BM",
                    value=["≤10" if g <= 10 else ">10" if g > 10 else np.nan for g in
                           metadata["Number of metastases"]])
    metadata.insert(loc=len(metadata.columns), column="Number of BM 15",
                    value=["≤15" if g <= 15 else ">15" if g > 15 else np.nan for g in
                           metadata["Number of metastases"]])
    ongoing_treatments = compute_ongoing_treatments(database, metadata)
    metadata.insert(loc=len(metadata.columns), column="Cx/TT therapy",
                    value=ongoing_treatments["Ongoing chemotherapy/targeted therapy"].replace([True, False],
                                                                                              ["Yes", "No"]), )
    metadata.insert(loc=len(metadata.columns), column="Immunotherapy",
                    value=ongoing_treatments["Ongoing immunotherapy"].replace([True, False], ["Yes", "No"]), )
    metadata.insert(loc=len(metadata.columns), column="SRT",
                    value=ongoing_treatments["Ongoing stereotactic RT"], )
    metadata.insert(loc=len(metadata.columns), column="Corticosteroids",
                    value=get_clinical_metadata(database, metadata, ["Corticosteroids"]).values, )
    metadata.insert(loc=len(metadata.columns), column="Lung subtype", value=format_dataframe(
        get_clinical_metadata(database, metadata, ["If Lung cancer, precise:"]).replace(
            ["Other: undifferentiated carcinoma", "Infiltrating carcinoma"],
            ["Neuroendocrine carcinoma ", "Adenocarcinoma"], ),
        ["Adenocarcinoma", "Small cell carcinoma", "Neuroendocrine carcinoma ", np.nan, ], "Other",
    ).replace(["Adenocarcinoma", "Small cell carcinoma", "Neuroendocrine carcinoma ", "Other", ],
              ["NSCLC", "SCLC", "NSCLC", np.nan], ).values, )

    return metadata


def rename_columns(metadata):
    """Rename columns in metadata DataFrame."""
    metadata = metadata.rename(columns={"Presence of extracranial metastases at inclusion": "Presence of ECM",
                                        "Sum of target lesion largest diameters MRI BL (mm)": "Sum of target lesion largest diameters", })
    return metadata


def modify_existing_data(metadata):
    """Modify existing data in metadata DataFrame."""
    metadata["Cause of death"] = metadata["Cause of death"].fillna("Alive").replace({
        "Intracranial progression ": "IC",
        "Extracranial progression ": "EC",
        "Intra and extra cranial progression ": "IC and EC"
    })
    metadata.loc[(metadata['Cause of death'] == 'Alive') & (metadata[
                                                                'Death during the study'] == 'YES'), 'Cause of death'] = "Other"
    metadata["Hippocampal sparing"] = metadata["Hippocampal sparing"].replace(["YES", "NO"], ["Yes", "No"])

    # TODO move up
    metadata['NSCLC'] = metadata["Cancer type"].str.contains('lung', case=False, na=False) \
                        & ~metadata["Cancer type CRF"].str.contains('small cell', case=False, na=False)
    metadata['If lung'] = metadata["Cancer type"].str.contains('lung', case=False, na=False).replace([True, False],
                                                                                                     ['NSCLC', np.nan])
    metadata['If lung'][metadata["Cancer type CRF"].str.contains('small cell', case=False, na=False)] = 'SCLC'

    metadata['Death at any time'] = metadata['Death at any time'].fillna('NO').replace(['YES', 'NO'],
                                                                                       ['Deceased', 'Alive'])
    metadata['Death (during study)'] = metadata['Death during the study'].fillna('NO').replace(['YES', 'NO'],
                                                                                               ['Deceased', 'Alive'])
    cancer_list = ['Lung', 'Breast']
    metadata['Cancer type all'] = metadata['Cancer type'].copy()
    metadata['Cancer type'] = metadata['Cancer type'].map(lambda x: x if x in cancer_list else "Other")
    metadata = metadata.replace(["YES", "NO"], [True, False])

    center_map = {'1- GRENOBLE': '1-Grenoble',
                  '2- APHP - HEGP': '2-Paris',
                  '3- APHP - PITIE SALPETRIERE': '3-Paris',
                  '4- CAEN CRLCC FRANCOIS BACLESSE': '4-Caen',
                  '6- BORDEAUX CRLCC - INSTITUT BERGONIE': '6-Bordeaux',
                  '7- STRASBOURG CRLCC PAUL STRAUSS': '7-Strasbourg',
                  '8- NANCY ICL ALEXIS VAUTRIN': '8-Nancy',
                  '10- HCL-LYON SUD': '10-Lyon',
                  '11- INSTITUT CURIE-Saint Cloud': '11-Paris',
                  '13- CGFL Dijon': '13-Dijon',
                  '15- IUCT Oncopole Toulouse': '15-Toulouse'}

    metadata['Center'] = metadata['Center'].map(center_map)
    metadata['Center group'] = np.where(
        (metadata['Center'] == '1-Grenoble') | (metadata['Center'] == '4-Caen'),
        metadata['Center'], 'Other')

    return metadata


def parse_data(database: Database):
    """
    Process expert interpretation data for patient diameters and volumes and
    store the processed data in specific sheets within a database Excel file.

    Parameters:
    - database (object): The database object containing relevant attributes.

    The function iterates through files in the expert interpretation directory,
    extracting patient identifiers from file names. It reads small and large
    diameter data, disease from expert Excel files, calculates volumes, and then writes
    the processed data to corresponding sheets within the database Excel file.
    """

    # Update metadata
    add_bm_size(database)
    # Merge Gd concentration per lesion quantified by Audrey
    process_concentration_data(database)
    # Process the experts data
    process_diameter_experts(database)


def process_concentration_data(database):
    """
    Process concentration data for all files in the specified path and save it to Excel.

    Args:
        database (object): The database object containing necessary configurations.

    Returns:
        None
    """
    # Check if the 'concentration_1h' key exists in the database's parsers setup
    if 'concentration_1h' in database.parsers_setup.keys():
        # Retrieve the path from the database's parsers setup
        path = database.parsers_setup['concentration_1h']

        # Iterate through all files in the specified path
        for file in os.listdir(path):
            # Extract the patient identifier from the file name
            patient = file[:6]
            excel_file = os.path.join(database.folders["data"], patient + ".xlsx")

            # Check if the Excel file exists
            if os.path.isfile(excel_file):
                # Read the Excel file into a DataFrame and preprocess the data
                df = (pd.read_excel(os.path.join(path, file), skipfooter=2)
                .set_index("Label").reset_index(drop=True)
                .rename(
                    columns={"Name": "VOI", "Volume (mm3)": "Volume", "Mean (mM)": "Mean", "StdDev (mM)": "Std",
                             "Min (mM)": "Min", "Max (mM)": "Max"}))

                # Add additional columns to the DataFrame
                df.insert(loc=0, column="Session", value="W0_1h")
                df.insert(loc=2, column="Map", value="Concentration")
                df.insert(loc=len(df.columns), column="Unit", value="mM")
                df.insert(loc=0, column="Study", value=datetime.strptime("1900-01-01", "%Y-%m-%d"))
                df.insert(loc=0, column="Time", value="5")

                # Write the DataFrame to the Excel file
                with pd.ExcelWriter(excel_file, engine="openpyxl", mode="a") as writer:
                    if "Cnew" in writer.sheets:
                        book = writer.book
                        book.remove(book["Cnew"])
                    df.to_excel(writer, "Cnew", index=False)


def process_diameter_experts(database):
    """
    Process diameter data from expert interpretations and save to the database Excel file.

    Args:
        database (object): The database object containing necessary configurations.

    Returns:
        None
    """
    if 'diameter_experts' in database.parsers_setup.keys():
        path_expert = database.parsers_setup['diameter_experts']
        # iterate only with Committee
        i = 2
        COUNT_EXPERT_3 = 0
        number_response = 0
        number_response_3 = 0

        for file in os.listdir(path_expert):
            # Extract the patient identifier from the file name
            patient_id = file[:6]
            # if patient_id in ["01-038", "15-003", "11-005", "11-003"]:
            #     print("hre")

            # Define paths to the expert Excel file and the corresponding database Excel file
            excel_file = f"{path_expert}/{patient_id}.xlsx"
            session_time_pairs = None
            excel_data_file = f"{database.folders['data']}/{patient_id}.xlsx"
            sheet_name_to_check = f'Expert {i + 1}'

            # Check if both the expert Excel file and the corresponding database Excel file exist
            if os.path.isfile(excel_file) and os.path.isfile(excel_data_file):
                with pd.ExcelFile(excel_file) as xls:
                    sheet_names = xls.sheet_names
                    if sheet_name_to_check in sheet_names and i < 2:
                        # The sheet exists (expert 1, expert 2, expert 3), so you can read it into a DataFrame
                        expert_data = pd.read_excel(xls, sheet_name=sheet_name_to_check)
                    # If both are agreed => take the expert for the expert 3 value
                    elif "Adjudication" in sheet_names and "Expert 1" in sheet_names and "Expert 2" in sheet_names:
                        # Read adjudication, expert 1, and expert 2 data
                        adjudication = pd.read_excel(xls, sheet_name="Adjudication")
                        expert_data_1 = pd.read_excel(xls, sheet_name="Expert 1")
                        sum_expert_1 = expert_data_1.iloc[17]

                        expert_data_2 = pd.read_excel(xls, sheet_name="Expert 2")
                        sum_expert_2 = expert_data_2.iloc[17]

                        # Extract information from adjudication for further processing
                        adjudication_M3 = adjudication['M3']
                        sum_evolution = adjudication_M3.loc[3]
                        visit = adjudication_M3.iloc[2]

                        # Determine which expert data to use based on adjudication
                        if adjudication["M12"].iloc[0] == "Yes":
                            expert_data = pd.read_excel(xls, sheet_name="Expert 3")
                        else:
                            expert_data = pd.read_excel(xls, sheet_name="Expert 1")

                        if adjudication["M3"].iloc[0] == "Yes" or adjudication["M12"].iloc[0] == "Yes":
                            COUNT_EXPERT_3 += 1
                        # Process expert 3 data on session Baseline to M3 if adjudication M3 is "Yes"
                        if adjudication["M3"].iloc[0] == "Yes" and "Expert 3" in sheet_names:
                            expert_3_data = pd.read_excel(xls, sheet_name="Expert 3").set_index("Unnamed: 0")
                            # Extract relevant columns (Baseline, W6, M3) and
                            # concatenate with the corresponding columns from the current expert_data.
                            filtered_expert_3_data = expert_3_data[['Baseline', 'W6', 'M3']]
                            expert_data = expert_data.set_index("Unnamed: 0")
                            filtered_expert = expert_data[['M6', 'M9', 'M12']]
                            expert_data = pd.concat([filtered_expert_3_data, filtered_expert],
                                                    axis=1).reset_index()

                        # Process expert 1 or 2 data on session Baseline to M3
                        elif adjudication["M3"].iloc[0] == "No" and sum_evolution is not None:
                            if pd.notna(visit):
                                if int(sum_expert_1[visit]) == sum_evolution:
                                    expert_data_M3 = pd.read_excel(xls, sheet_name="Expert 1").set_index(
                                        "Unnamed: 0")
                                elif int(sum_expert_2[visit]) == sum_evolution:
                                    expert_data_M3 = pd.read_excel(xls, sheet_name="Expert 2").set_index(
                                        "Unnamed: 0")
                                filtered_expert_1_data = expert_data_M3[['Baseline', 'W6', 'M3']]
                                expert_data = expert_data.set_index("Unnamed: 0")
                                filtered_expert = expert_data[['M6', 'M9', 'M12']]
                                expert_data = pd.concat([filtered_expert_1_data, filtered_expert],
                                                        axis=1).reset_index()
                    else:
                        continue

                if not expert_data.drop(columns="Unnamed: 0").isnull().all().all():
                    # Check if "Diameter" sheet exists in the Excel file
                    if "Diameter" in pd.ExcelFile(excel_data_file).sheet_names:
                        patient_data = pd.read_excel(excel_data_file, sheet_name="Diameter")
                        session_time_pairs = patient_data[['Session', 'Study', 'Time']].drop_duplicates()
                    elif "Volume" in pd.ExcelFile(excel_data_file).sheet_names:
                        patient_data = pd.read_excel(excel_data_file, sheet_name="Volume")
                        session_time_pairs = patient_data[['Session', 'Study', 'Time']].drop_duplicates()

                    # Read the first section of the expert Excel file containing small diameter data
                    small_diameter = expert_data.iloc[1:6, :].set_index("Unnamed: 0").dropna(how="all", axis=1)
                    # Read the second section of the expert Excel file containing large diameter data
                    large_diameter = expert_data.iloc[6:11, :].set_index("Unnamed: 0").dropna(how="all", axis=1)

                    # it will split the sums by the number of lesion
                    sum_expert = expert_data.iloc[11][2:].dropna()

                    def process_missing_columns(df, sum_expert):
                        # Check if all columns in sum_expert are present in the DataFrame
                        if not set(sum_expert.index).issubset(set(df.columns)):
                            # Identify missing columns
                            missing_columns = list(set(sum_expert.index) - set(df.columns))
                            rows_to_distribute = len(df)

                            # Check if sum_expert is not None and the first element is a string
                            if sum_expert is not None and isinstance(sum_expert[0], str):
                                # Fill missing columns with 0 when sum_expert is a string
                                for col in missing_columns:
                                    df[col] = 0
                            else:
                                # Fill missing columns with values distributed from sum_expert
                                for col in missing_columns:
                                    df[col] = sum_expert[col] / rows_to_distribute

                    process_missing_columns(large_diameter, sum_expert)
                    process_missing_columns(small_diameter, sum_expert)

                    # Read the third section of the expert Excel file containing disease data
                    disease = format_disease_data(expert_data, session_time_pairs)
                    number_response += (disease.Session.isin(["W6", "M3", "M6", "M9", "M12"])).sum()
                    if adjudication["M3"].iloc[0] == "Yes":
                        number_response_3 += (disease.Session.isin(["W6", "M3"])).sum()
                    if adjudication["M12"].iloc[0] == "Yes":
                        number_response_3 += (disease.Session.isin(["M6", "M9", "M12"])).sum()
                    # Format common_column, new_index, and set indices for large and small diameter DataFrames
                    common_column = small_diameter.columns
                    new_index = [f"{j:03d}" for j in range(5)]  # format the number of lesion => "00X"
                    large_diameter.index = new_index
                    small_diameter.index = new_index

                    if small_diameter.count().sum() != large_diameter.count().sum():
                        # Add session from large_diameter to small_diameter if large_diameter has more columns
                        for session in large_diameter.columns:
                            if session not in small_diameter.columns:
                                small_diameter[session] = np.nan

                        # Add session from small_diameter to large_diameter if small_diameter has more columns
                        for session in small_diameter.columns:
                            if session not in large_diameter.columns:
                                large_diameter[session] = np.nan
                        mask = (small_diameter.isna() & large_diameter.isna()).all(axis=1)
                        #
                        #     # Drop rows where both DataFrames have NaN values
                        small_diameter = small_diameter[~mask]
                        large_diameter = large_diameter[~mask]
                    # product_expert = pd.DataFrame()
                    #
                    # for col in common_column:
                    #     # Calculate volume by multiplying small and large diameters at each time point
                    #     product_expert[col] = pd.DataFrame(
                    #         data=small_diameter[col].values * large_diameter[col].values,
                    #         columns=[col]).set_index(large_diameter.index)
                    #
                    large_diameter = add_voi_for_metastases(insert_col(large_diameter, session_time_pairs), disease)
                    # small_diameter = add_voi_for_metastases(insert_col(small_diameter, session_time_pairs), disease)
                    # product_expert = add_voi_for_metastases(insert_col(product_expert, session_time_pairs), disease)
                    large_diameter = large_diameter.dropna()
                    # small_diameter = small_diameter.dropna()
                    # product_expert = product_expert.dropna()

                    # Write small diameter data to the database Excel file
                    name = f"expert {i + 1}" if i < 2 else "Committee"
                    with pd.ExcelWriter(excel_data_file, engine="openpyxl", mode="a",
                                        if_sheet_exists='replace') as writer:
                        #     small_diameter.to_excel(writer, sheet_name=f"d ({name})")
                        large_diameter.to_excel(writer, sheet_name=f"Diameter ({name})")
                    #     product_expert.to_excel(writer, sheet_name=f"Product ({name})")
                    disease['VOI'] = "000"

                    with pd.ExcelWriter(excel_data_file, engine="openpyxl", mode="a",
                                        if_sheet_exists='replace') as writer:
                        disease.to_excel(writer, sheet_name=f"rRECIST ({name})")


def format_disease_data(expert_data, session_time_pairs):
    """Format disease data from expert interpretations."""
    disease = (expert_data.iloc[12:19, :].set_index("Unnamed: 0").dropna(how="all", axis=1).T.reset_index(
        names="Session"))
    visit_to_time = {
        "Baseline": 0.000000,
        "W6": 42.987500,
        "M3": 90.978472,
        "M6": 188.997222,
        "M9": 280.138889,
        "M12": 370.138889
    }

    visit = disease.Session.unique()
    visit_to_merge = session_time_pairs.Session.unique()

    missing_sessions = np.setdiff1d(visit, visit_to_merge)
    Baselinedate = session_time_pairs.iloc[0, 1]
    for session in missing_sessions:
        # Calculate the date for the session by adding days to the Baselinedate
        session_date = Baselinedate + timedelta(days=visit_to_time[session])

        # Add the new row to session_time_pairs (creating a new dataframe with the same structure)
        new_row = pd.DataFrame({
            "Session": [session],
            "Study": [session_date],
            "Time": [visit_to_time[session]]
        })

        # Append the new row to session_time_pairs
        session_time_pairs = pd.concat([session_time_pairs, new_row], ignore_index=True)

    if session_time_pairs is not None:
        disease = disease.merge(session_time_pairs, on='Session', how='left')
    else:
        disease['Time'] = ''

    disease.replace({'No': False, 'Yes': True}, inplace=True)
    disease.rename(columns={'Treatment response according to modified RECIST v1.1 criteria': 'Response',
                            'Evolution of the sum of the largest diameter of the 5 target lesions (comparison with the baseline MRI)': "Evolution"},
                   inplace=True)
    first_nan_index = disease['Response'].index[0]
    disease.at[first_nan_index, 'Evolution'] = 0
    disease.at[first_nan_index, 'Response'] = 'SD'

    disease.set_index('Time', inplace=True)
    disease = disease[['Study', 'Session', 'Perilesional edema', 'Intralesional hemorrhage',
                       'Tumor necrosis', 'Mass effect', 'Appearance of new metastases',
                       'Evolution', 'Response']]

    return disease


def check_consecutive_missing_visits(x):
    """Check if two consecutive visits are missing in the session."""
    y = x[x['Map'] == 'rRECIST (Committee)']
    y.groupby('Patient').apply(lambda x: check_consecutive_missing_visits(x))
    # Loop through the visits list
    visits = ['W6', 'M3', 'M6', 'M9', 'M12']
    session = x.Session.unique()
    for i in range(len(visits) - 1):
        # Check if both consecutive visits are missing from the session
        if visits[i] not in session and visits[i + 1] not in session:
            return visits[i]  # Two consecutive visits are missing
    return None


expected_sessions = ['Baseline', 'W6', 'M3', 'M6', 'M9', 'M12']


def check_missing_sessions(group):
    # Sort the sessions based on expected order
    sorted_sessions = sorted(group['Session'], key=lambda x: expected_sessions.index(x))
    # Check if 'Baseline' exists
    if 'Baseline' not in sorted_sessions:
        return 'Missing Baseline'
    # Iterate through the sorted sessions and check for missing ones
    missing_session_str = []
    for i in range(len(sorted_sessions) - 1):
        current_idx = expected_sessions.index(sorted_sessions[i])
        next_idx = expected_sessions.index(sorted_sessions[i + 1])
        # Check if there is a missing session between the two
        if next_idx - current_idx > 1:
            missing_session_str.append(f"Missing session: {expected_sessions[current_idx + 1]}")

    return missing_session_str
