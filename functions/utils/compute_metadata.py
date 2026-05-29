import os

import numpy as np
import pandas as pd


def compute_gpa(folder_in, metadata, method=''):
    """The function return the GPA and expected MST columns and will calculate the KPS from the ECOG column.
       Check the type of cancer (lung, breast, melanoma,kidney, oesophagus), age, KPS, BM and calculate the gpa_score. 
       -----
       Return the expected_mst. 
    """
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'], 'Cancer': metadata['Cancer type CRF'], 'Age': metadata['Age'],
         'ECOG': metadata['ECOG PS'], 'ECM': metadata['Presence of extracranial metastases at inclusion'],
         'BM': metadata['Number of metastases']})

    file_list = os.listdir(folder_in)
    filenames = list()
    patients = list()
    for f in file_list:
        if f.endswith('.xlsx'):
            filenames.append(f)
            patients.append(f.split('.xlsx')[0])

    # From: "Can Karnofsky performance status be transformed to the eastern cooperative oncology group scoring scale
    # and vice versa?"
    metadata['KPS'] = 101.427 - 17.447 * metadata['ECOG']

    na = metadata.isnull().any(axis=1)
    metadata['GPA'] = [np.nan] * len(metadata)
    metadata['Expected MST'] = [np.nan] * len(metadata)
    metadata[['GPA', 'Expected MST']] = metadata.apply(calculate_gpa_mst, axis=1)

    for p in metadata.index:
        if not na.loc[p]:
            info = metadata.loc[p]
            cancer = info['Cancer'].lower()
            gpa_score = np.nan
            expected_mst = np.nan

            flag = 0

            if 'lung' in cancer:
                if not info[['Age', 'KPS', 'ECM', 'BM']].isna().any():
                    flag = 1

                    # From: "Estimating survival in patients with lung cancer and brain metastases an update of the
                    # graded prognostic assessment for lung cancer using molecular markers (Lung - molGPA)"
                    gpa_score = 0
                    if info['Age'] / 365 < 70:
                        gpa_score += 0.5

                    if info['KPS'] >= 70:
                        gpa_score += 0.5
                    if info['KPS'] >= 80:  # TODO: check
                        gpa_score += 0.5
                    if info['KPS'] >= 90:
                        gpa_score += 0.5

                    if info['ECM'].lower() == 'no':
                        gpa_score += 1

                    if info['BM'] <= 4:
                        gpa_score += 0.5

                    if 'EGFR pos' in cancer:
                        gpa_score += 1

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
                if not info[['Age', 'KPS', 'BM']].isna().any():
                    flag = 1

                    # From: "Single institution validation of a modified graded prognostic assessment of patients with
                    # breast cancer brain metastases"
                    gpa_score = 0
                    if info['Age'] / 365 <= 50:
                        gpa_score += 0.5

                    if info['KPS'] >= 60:
                        gpa_score += 0.5
                    if info['KPS'] >= 70:
                        gpa_score += 0.5
                    if info['KPS'] >= 80:
                        gpa_score += 0.5
                    if info['KPS'] >= 90:
                        gpa_score += 0.5

                    if info['BM'] <= 4:
                        gpa_score += 0.5

                    if ('hormone receptor pos' in cancer) & ('her2 neg' in cancer):
                        gpa_score += 0.5
                    if ('hormone receptor neg' in cancer) & ('her2 pos' in cancer):
                        gpa_score += 1
                    if ('hormone receptor pos' in cancer) & ('her2 pos' in cancer):
                        gpa_score += 1.5

                    if gpa_score <= 1:
                        expected_mst = 1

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
                if not info[['KPS', 'BM']].isna().any():
                    flag = 1

                    gpa_score = 0
                    if info['KPS'] >= 70:
                        gpa_score += 1
                    if info['KPS'] >= 80:  # TODO: check
                        gpa_score += 0.5
                    if info['KPS'] >= 90:
                        gpa_score += 0.5

                    if info['BM'] <= 3:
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

            elif 'kidney' in cancer:
                if not info[['KPS', 'BM']].isna().any():
                    flag = 1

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
                if not info[['KPS']].isna().any():
                    flag = 1

                    # DIAGNOSIS-SPECIFIC PROGNOSTIC FACTORS, INDEXES, AND TREATMENT OUTCOMES FOR PATIENTS WITH NEWLY
                    # DIAGNOSED BRAIN METASTASES: A MULTI-INSTITUTIONAL ANALYSIS OF 4,259 PATIENT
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

        metadata['GPA'][p] = gpa_score
        metadata['Expected MST'][p] = expected_mst

    return metadata['GPA'], metadata['Expected MST']


def calculate_gpa_mst(info):
    cancer = info['Cancer'].lower()
    gpa_score = np.nan
    expected_mst = np.nan

    flag = 0

    if 'lung' in cancer:
        if not info[['Age', 'KPS', 'ECM', 'BM']].isna().any():
            flag = 1

            # From: "Estimating survival in patients with lung cancer and brain metastases an update of the
            # graded prognostic assessment for lung cancer using molecular markers (Lung - molGPA)"
            gpa_score = 0
            if info['Age'] / 365 < 70:
                gpa_score += 0.5

            if info['KPS'] >= 70:
                gpa_score += 0.5
            if info['KPS'] >= 80:  # TODO: check
                gpa_score += 0.5
            if info['KPS'] >= 90:
                gpa_score += 0.5

            if info['ECM'].lower() == 'no':
                gpa_score += 1

            if info['BM'] <= 4:
                gpa_score += 0.5

            if 'EGFR pos' in cancer:
                gpa_score += 1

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
        if not info[['Age', 'KPS', 'BM']].isna().any():
            flag = 1

            # From: "Single institution validation of a modified graded prognostic assessment of patients with
            # breast cancer brain metastases"
            gpa_score = 0
            if info['Age'] / 365 <= 50:
                gpa_score += 0.5

            if info['KPS'] >= 60:
                gpa_score += 0.5
            if info['KPS'] >= 70:
                gpa_score += 0.5
            if info['KPS'] >= 80:
                gpa_score += 0.5
            if info['KPS'] >= 90:
                gpa_score += 0.5

            if info['BM'] <= 4:
                gpa_score += 0.5

            if ('hormone receptor pos' in cancer) & ('her2 neg' in cancer):
                gpa_score += 0.5
            if ('hormone receptor neg' in cancer) & ('her2 pos' in cancer):
                gpa_score += 1
            if ('hormone receptor pos' in cancer) & ('her2 pos' in cancer):
                gpa_score += 1.5

            if gpa_score <= 1:
                expected_mst = 1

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
        if not info[['KPS', 'BM']].isna().any():
            flag = 1

            gpa_score = 0
            if info['KPS'] >= 70:
                gpa_score += 1
            if info['KPS'] >= 80:  # TODO: check
                gpa_score += 0.5
            if info['KPS'] >= 90:
                gpa_score += 0.5

            if info['BM'] <= 3:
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

    elif 'kidney' in cancer:
        if not info[['KPS', 'BM']].isna().any():
            flag = 1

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
        if not info[['KPS']].isna().any():
            flag = 1

            # DIAGNOSIS-SPECIFIC PROGNOSTIC FACTORS, INDEXES, AND TREATMENT OUTCOMES FOR PATIENTS WITH NEWLY
            # DIAGNOSED BRAIN METASTASES: A MULTI-INSTITUTIONAL ANALYSIS OF 4,259 PATIENT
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
    return gpa_score, expected_mst


def compute_ongoing_treatments(database, metadata):
    """Return the dataFrame ‘Ongoing chemotherapy/targeted therapy', 'Ongoing immunotherapy' (true or false) """
    add_meta = pd.read_excel(database.resources['clinic'], skiprows=4)

    chemotherapy = [f for f in add_meta.columns if "Dates Chemotherapy/Targeted Therapy" in f]
    immunotherapy = [f for f in add_meta.columns if "Dates Immunotherapy" in f]

    data = pd.DataFrame([], columns=['Ongoing chemotherapy/targeted therapy', 'Ongoing immunotherapy'])
    for index in metadata.index:
        patient = metadata.loc[index, 'Patient']
        if (add_meta.loc[
                add_meta[(add_meta['Patient number'] == patient)].index, chemotherapy].values == 'Ongoing').any():
            data.loc[index, 'Ongoing chemotherapy/targeted therapy'] = True
        else:
            data.loc[index, 'Ongoing chemotherapy/targeted therapy'] = False

        if (add_meta.loc[
                add_meta[(add_meta['Patient number'] == patient)].index, immunotherapy].values == 'Ongoing').any():
            data.loc[index, 'Ongoing immunotherapy'] = True
        else:
            data.loc[index, 'Ongoing immunotherapy'] = False

    return data
