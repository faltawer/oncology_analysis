import datetime
import os

import numbers
import numpy as np
import pandas as pd
from openpyxl import load_workbook

from functions.utils.compute_metadata import compute_gpa


def export_MRI_data(database, parameters=None):
    """The function writes two columns in the excel file MRI data for each patient.
     The data includes specific parameters such as 'd+D', 'SE', and 'Concentration' measured at different time points 
     ('Baseline', 'W0_1h', 'W0_4h', 'Fr6', 'W6', 'M3', 'M6', 'M9', 'M12'). 
     ---
     The data is organized with the 'Parameters' and 'VOI' columns indicating the parameter name and the region of interest, respectively.
     """
    if parameters is None:
        parameters = ['d+D', 'SE', 'Concentration']
    filename = os.path.join(database.path, 'NR2-MRI-data.xlsx')

    writer = pd.ExcelWriter(filename, engine='openpyxl', engine_kwargs={})

    for patient in database.get_patients():
        df = patient.get_formated_data(parameters, norm=False)
        params = list(df.keys())

        dat = dict()
        for p in params:
            dat[p] = df[p].rename({'Mean': p})

        dat = pd.concat((dat[i] for i in params))
        dat = dat[[i for i in ['Baseline', 'W0_1h', 'W0_4h', 'Fr6', 'W6', 'M3', 'M6', 'M9', 'M12'] if i in dat.columns]]

        dat = dat.dropna(how='all')
        dat.insert(loc=0, column='VOI', value=[d[1] for d in dat.index])
        dat.insert(loc=0, column='Parameters', value=[d[0] for d in dat.index])

        dat.to_excel(writer, sheet_name=patient.id, index=False)

    writer.save()


def export_clinical_data(database, population='all'):
    """The function reads clinical data from database/NR2-clinical-data and combines it with the metadata retrieved from the database.
      After removing rows that have missing 'Group' values, the resulting metadata DataFrame is stored as a sheet named 'Clinical data’.
    """
    # First, export a summary of clinical trial data
    export_ct_summary(database, population=population)

    filename = os.path.join(database.path, 'NR2-clinical-data.xlsx')
    writer = pd.ExcelWriter(filename, engine='openpyxl', engine_kwargs={})

    metadata = database.get_metadata(population=population)

    dat = pd.read_excel(database.resources['clinic'], skiprows=4).reset_index(drop=True)
    metadata = database.merge_metadata(metadata, dat.columns[6:])

    metadata = metadata[~metadata['Group'].isna()]
    metadata = metadata.reset_index(drop=True)

    metadata.to_excel(writer, sheet_name='Clinical data', index=True)
    writer.save()


def monitor_processing(database):
    """The functions write the columns “['WBRT (n)', 'WBRT (%)', 'AGuIX (n)', 'AGuIX (%)']” from the data column (yes/no) """
    # index = pd.MultiIndex.from_product([features, data[par][index].unique()],names=['Feature', index]), dtype = float)
    metadata = database.get_metadata(population='all')

    sessions = ['Baseline', 'W6', 'M3', 'M6', 'M9', 'M12']
    sess_list = ['Sum of target lesion largest diameters MRI {} (mm)'.format(i) for i in
                 ['BL', 'W6', 'M3', 'M6', 'M9', 'M12']]
    acq_list = ['MRI Baseline (BL)', 'MRI W6', 'MRI M3', 'MRI M6', 'MRI M9', 'MRI M12']

    fu = pd.DataFrame([])
    patients = database.get_patients()
    patient_ids = list(database.metadata.Patient.unique())
    for p in metadata['Patient'].dropna().values:
        sess = sessions[:len(metadata[acq_list][metadata['Patient'] == p].dropna(axis=1).columns)]
        dt = pd.DataFrame([], columns=['NHT', 'Radiologists', 'Expert 1', 'Expert 2', 'Expert 3'],
                          index=pd.MultiIndex.from_product([[p], sess], names=['Patient', 'Session']), dtype=bool)
        dt.values[:] = False

        # NHT
        if p in patient_ids:
            idx = [i for i, x in enumerate(patient_ids) if x == p][0]
            df = patients[idx].get_formated_data(['d+D'], norm=False)['d+D']

            dt['NHT'].values[:] = [
                True if isinstance(metadata[sess_list[s]][metadata['Patient'] == p].values[0], float) else False for s
                in range(len(sess))]

        # Radiologists
        dt['Radiologists'].values[:] = [
            True if not np.isnan(metadata[sess_list[s]][metadata['Patient'] == p].values[0]) else False for s in
            range(len(sess))]

        # Experts
        if p in os.listdir(database.resources['experts']):
            wb = load_workbook(os.path.join(database.resources['experts'], p, 'cr.xlsx'), read_only=True)
            for expert in ['Expert 1', 'Expert 2', 'Expert 3']:
                if expert in wb.sheetnames:
                    df = pd.read_excel(os.path.join(database.resources['experts'], p, 'cr.xlsx'), sheet_name=expert)
                    dt[expert].values[:min(len(dt[expert]), 3)] = [True if not np.isnan(df[i].values[0]) else False for
                                                                   i in ['D Baseline', 'D W6', 'D M3']][
                                                                  :min(len(dt[expert]), 3)]
            wb.close()

        fu = pd.concat((fu, dt))

    fu = fu.replace(True, 1).replace(False, 0)
    fu.to_excel(os.path.join(database.resources['experts'], 'follow-up.xlsx'))


def export_ct_summary(database, population='all'):
    """Write a summary of the clinical Trial. NR2-summary-ct.xlsx"""
    metadata = database.get_metadata(population=population)

    ll = ['Treatment by immunotherapy', 'Chemotherapy/Targeted therapy', 'Number of treatment line(s)',
          'History of local intracranial treatment', 'Corticosteroids', 'Surgery to remove brain metastasis(es)',
          'Stereotactic radiotherapy (SR) of brain metastasis(es)',
          'Presence of extracranial metastases at the time of inclusion']
    metadata = database.merge_metadata(metadata, ll)

    df = pd.DataFrame([], columns=['WBRT (n)', 'WBRT (%)', 'AGuIX (n)', 'AGuIX (%)'])

    rt = metadata['Group'] == 'WBRT'
    ax = metadata['Group'] == 'AGuIX'

    df.loc[0, 'WBRT (n)'] = rt.sum()
    df.loc[0, 'AGuIX (n)'] = ax.sum()

    df.loc[1, 'WBRT (n)'] = np.array([True if str(j).find('M') >= 0 else False for j in metadata['Gender'][rt]]).sum()
    df.loc[1, 'AGuIX (n)'] = np.array([True if str(j).find('M') >= 0 else False for j in metadata['Gender'][ax]]).sum()
    df.loc[2, 'WBRT (n)'] = np.array([True if str(j).find('W') >= 0 else False for j in metadata['Gender'][rt]]).sum()
    df.loc[2, 'AGuIX (n)'] = np.array([True if str(j).find('W') >= 0 else False for j in metadata['Gender'][ax]]).sum()

    n = len(df)
    metadata['Age'] = metadata['Age'] / 365
    df.loc[n + 1, 'WBRT (n)'] = "{:.0f} [{:.0f}-{:.0f}]".format(metadata['Age'][rt].median(), metadata['Age'][rt].min(),
                                                                metadata['Age'][rt].max())
    df.loc[n + 1, 'AGuIX (n)'] = "{:.0f} [{:.0f}-{:.0f}]".format(metadata['Age'][ax].median(),
                                                                 metadata['Age'][ax].min(),
                                                                 metadata['Age'][ax].max())
    n = len(df)
    histos = ['Lung', 'Breast', 'Melanoma', 'Kidney', 'Oesophagus', 'Colon', 'Pancreas',
              ['Pelvic', 'Ovary', 'Uterine', 'Cervix']]
    for i in range(len(histos)):
        if type(histos[i]) is list:
            df.loc[n + 1 + i, 'WBRT (n)'] = np.array(
                [True if any(str(j).find(k) >= 0 for k in histos[i]) else False for j in
                 metadata['Cancer type'][rt]]).sum()
            df.loc[n + 1 + i, 'AGuIX (n)'] = np.array(
                [True if any(str(j).find(k) >= 0 for k in histos[i]) else False for j in
                 metadata['Cancer type'][ax]]).sum()
        else:
            df.loc[n + 1 + i, 'WBRT (n)'] = np.array(
                [True if str(j).find(histos[i]) >= 0 else False for j in metadata['Cancer type'][rt]]).sum()
            df.loc[n + 1 + i, 'AGuIX (n)'] = np.array(
                [True if str(j).find(histos[i]) >= 0 else False for j in metadata['Cancer type'][ax]]).sum()

    n = len(df)
    ecog = [0, 1, 2]
    for i in range(len(ecog)):
        df.loc[n + 1 + i, 'WBRT (n)'] = (metadata['ECOG PS'][rt] == i).sum()
        df.loc[n + 1 + i, 'AGuIX (n)'] = (metadata['ECOG PS'][ax] == i).sum()

    n = len(df)
    df.loc[n + 1, 'WBRT (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in
         metadata['Presence of extracranial metastases at the time of inclusion'][rt]]).sum()
    df.loc[n + 1, 'AGuIX (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in
         metadata['Presence of extracranial metastases at the time of inclusion'][ax]]).sum()
    df.loc[n + 2, 'WBRT (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in
         metadata['Presence of extracranial metastases at the time of inclusion'][rt]]).sum()
    df.loc[n + 2, 'AGuIX (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in
         metadata['Presence of extracranial metastases at the time of inclusion'][ax]]).sum()

    n = len(df)
    df.loc[n + 1, 'WBRT (n)'] = "{} [{:.1f}]".format(
        np.array(
            [True if str(j).find('Yes') >= 0 else False for j in metadata['Treatment by immunotherapy'][rt]]).sum(),
        np.array([j for j in metadata['Number of treatment line(s)'][rt] if type(j) is int]).mean())
    df.loc[n + 1, 'AGuIX (n)'] = "{} [{:.1f}]".format(
        np.array(
            [True if str(j).find('Yes') >= 0 else False for j in metadata['Treatment by immunotherapy'][ax]]).sum(),
        np.array([j for j in metadata['Number of treatment line(s)'][ax] if type(j) is int]).mean())
    df.loc[n + 2, 'WBRT (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Treatment by immunotherapy'][rt]]).sum()
    df.loc[n + 2, 'AGuIX (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Treatment by immunotherapy'][ax]]).sum()

    n = len(df)
    df.loc[n + 1, 'WBRT (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in metadata['Chemotherapy/Targeted therapy'][rt]]).sum()
    df.loc[n + 1, 'AGuIX (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in metadata['Chemotherapy/Targeted therapy'][ax]]).sum()
    df.loc[n + 2, 'WBRT (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Chemotherapy/Targeted therapy'][rt]]).sum()
    df.loc[n + 2, 'AGuIX (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Chemotherapy/Targeted therapy'][ax]]).sum()

    n = len(df)
    df.loc[n + 1, 'WBRT (n)'] = "{} [{} / {}]".format(
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['History of local intracranial treatment'][rt]]).sum(),
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['Surgery to remove brain metastasis(es)'][rt]]).sum(),
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['Stereotactic radiotherapy (SR) of brain metastasis(es)'][rt]]).sum())
    df.loc[n + 1, 'AGuIX (n)'] = "{} [{} / {}]".format(
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['History of local intracranial treatment'][ax]]).sum(),
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['Surgery to remove brain metastasis(es)'][ax]]).sum(),
        np.array([True if str(j).find('Yes') >= 0 else False
                  for j in metadata['Stereotactic radiotherapy (SR) of brain metastasis(es)'][ax]]).sum())
    df.loc[n + 2, 'WBRT (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in
         metadata['History of local intracranial treatment'][rt]]).sum()
    df.loc[n + 2, 'AGuIX (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in
         metadata['History of local intracranial treatment'][ax]]).sum()

    n = len(df)
    df.loc[n + 1, 'WBRT (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in metadata['Corticosteroids'][rt]]).sum()
    df.loc[n + 1, 'AGuIX (n)'] = np.array(
        [True if str(j).find('Yes') >= 0 else False for j in metadata['Corticosteroids'][ax]]).sum()
    df.loc[n + 2, 'WBRT (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Corticosteroids'][rt]]).sum()
    df.loc[n + 2, 'AGuIX (n)'] = np.array(
        [True if str(j).find('No') >= 0 else False for j in metadata['Corticosteroids'][ax]]).sum()

    for i in df.index[1:]:
        if isinstance(df.loc[i, 'WBRT (n)'], numbers.Number):
            df.loc[i, 'WBRT (%)'] = "{:.1f}%".format(100 * df.loc[i, 'WBRT (n)'] / rt.sum())
        else:
            df.loc[i, 'WBRT (%)'] = "{:.1f}%".format(100 * float(df.loc[i, 'WBRT (n)'].split(' ')[0]) / rt.sum())
        if isinstance(df.loc[i, 'AGuIX (n)'], numbers.Number):
            df.loc[i, 'AGuIX (%)'] = "{:.1f}%".format(100 * df.loc[i, 'AGuIX (n)'] / ax.sum())
        else:
            df.loc[i, 'AGuIX (%)'] = "{:.1f}%".format(100 * float(df.loc[i, 'AGuIX (n)'].split(' ')[0]) / ax.sum())

    writer = pd.ExcelWriter(os.path.join(database.path, 'NR2-summary-ct.xlsx'), engine='openpyxl', engine_kwargs={})

    df.to_excel(writer, index=True)
    writer.save()


def export_iddi(database, cutoffdate=None, t0='Start WBRT'):
    metadata = database.get_metadata(population='all')
    metadata['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata)
    metadata = database.merge_metadata(metadata, 'Treatment by immunotherapy')
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'].values, 'Center': metadata['Center'].values, 'Group': metadata['Group'].values,
         'Cancer': metadata['Cancer type'].values, 'DS-GPA': metadata['DS-GPA'].values,
         'Immunotherapy': metadata['Treatment by immunotherapy'].values,
         'AGuIX injection': metadata['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata['Start WBRT'].values, 'Randomisation': metadata['Randomisation'].values,
         'Death': metadata['Death date (during study)'].values, 'End': metadata['End of follow-up date'].values,
         'Exit': metadata['Study exit date'].values, 'Cause': metadata['Cause of death'],
         }).dropna(how='all')
    metadata['Immunotherapy'] = [
        True if metadata['Immunotherapy'][i].find('Yes') >= 0 else False if metadata['Immunotherapy'][i].find(
            'No') >= 0 else np.nan for i in range(len(metadata))]
    metadata['AGuIX injection'] = [
        metadata['Start WBRT'][i] if np.isnat(metadata['AGuIX injection'].values[i]) else
        metadata['AGuIX injection'][i] for i in range(len(metadata))]

    for i in metadata.index:
        if not isinstance(metadata['Start WBRT'][i], datetime.datetime):
            metadata = metadata.drop(i, axis=0)
        if not isinstance(metadata['Group'][i], str):
            metadata = metadata.drop(i, axis=0)

    if cutoffdate is None:
        if database.cutoff_date is not None:
            cutoffdate = database.cutoff_date
        else:
            cutoffdate = datetime.datetime.now()
    else:
        cutoffdate = datetime.datetime.strptime(cutoffdate, '%d/%m/%Y')

    metadata = metadata[np.isnat(metadata['Exit'])]

    v = ~np.isnat(metadata['End'])

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoffdate)
    metadata['End'] = metadata['End'].fillna(cutoffdate)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'center': metadata['Center'], 'group': metadata['Group'],
         'immuno': metadata['Immunotherapy'], 'cancer': metadata['Cancer'], 'gpa': metadata['DS-GPA'],
         'time': metadata['End'], 'event': event, 'start': metadata[t0]})
    data['time'] = (data['time'] - metadata[t0]).dt.total_seconds() / 3600 / 24

    v = v[~(data.time.isna()) & (data['time'] >= 0)]
    data = data[~(data.time.isna()) & (data['time'] >= 0)]

    data['time'] = data['time'] / (365 / 12)

    rt = np.array([True if x.lower() == 'wbrt' else False for x in data['group']])

    export = pd.DataFrame({"Patient": data['patient'], "Treatment": data['group'], "Time OS": data['time'],
                           "Event OS": data['event']})

    patients = database.get_patients()
    all_pat = list(data['patient'])
    for p in range(len(patients)):
        if patients[p].id in all_pat:
            all_pat.remove(patients[p].id)
        df = patients[p].get_data(['RECIST'], norm=True)['RECIST']
        if not df.empty:
            # df['Study'] = df['Study'] - df['Study'][df['Session'] == 'Baseline'].values[0]
            df['Study'] = df['Study'] - data[data['patient'] == patients[p].id]['start'].values[0]

            if 'PD' in list(df['mRECIST response'].values):
                t = df['Study'][[i for i, x in enumerate(list(df['mRECIST response'].values)) if x == 'PD'][0]]
                data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = t.days / (365 / 12)
                data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = True

    export.insert(loc=len(export.columns), column="Time iPFS", value=data['time'])
    export.insert(loc=len(export.columns), column="Event iPFS", value=data['event'])

    export = export.replace(True, 1).replace(False, 0)
    export = export.reset_index(drop=True)
    export.to_excel("resources/data_iddi.xlsx")


def export_lab(database, path, start='Start WBRT', population='PP'):
    """Export metadata from the database, perform data transformations and calculations,
    and save the resulting metadata to an Excel file at the specified path.
    """
    followuptime = 13
    adjust_ipfs = False
    cutoffdate = datetime.datetime.now()

    metadata2 = database.get_metadata(population='all')
    metadata2['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata2)
    metadata2 = database.merge_metadata(metadata2, 'Treatment by immunotherapy')
    metadata2 = pd.DataFrame(
        {'Patient': metadata2['Patient'].values, 'Center': metadata2['Center'].values,
         'Group': metadata2['Group'].values,
         'Cancer': metadata2['Cancer type'].values, 'DS-GPA': metadata2['DS-GPA'].values,
         'Immunotherapy': metadata2['Treatment by immunotherapy'].values,
         'AGuIX injection': metadata2['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata2['Start WBRT'].values, 'Randomisation': metadata2['Randomisation'].values,
         'Death': metadata2['Death date (during study)'].values, 'End': metadata2['End of follow-up date'].values,
         'Exit': metadata2['Study exit date'].values, 'Cause': metadata2['Cause of death'],
         }).dropna(how='all')
    metadata2['Immunotherapy'] = [
        True if metadata2['Immunotherapy'][i].find('Yes') >= 0 else False if metadata2['Immunotherapy'][i].find(
            'No') >= 0 else np.nan for i in range(len(metadata2))]
    metadata2['AGuIX injection'] = [
        metadata2['Start WBRT'][i] if np.isnat(metadata2['AGuIX injection'].values[i]) else
        metadata2['AGuIX injection'][i] for i in range(len(metadata2))]

    for i in metadata2.index:
        if not isinstance(metadata2['Start WBRT'][i], datetime.datetime):
            metadata2 = metadata2.drop(i, axis=0)
        if not isinstance(metadata2['Group'][i], str):
            metadata2 = metadata2.drop(i, axis=0)

    if population == 'PP':
        metadata2 = metadata2[np.isnat(metadata2['Exit'])]

    v = ~np.isnat(metadata2['End'])

    event = ~np.isnat(metadata2['Death'])
    metadata2['Death'] = metadata2['Death'].fillna(cutoffdate)
    metadata2['End'] = metadata2['End'].fillna(cutoffdate)

    data = pd.DataFrame(
        {'patient': metadata2['Patient'], 'center': metadata2['Center'], 'group': metadata2['Group'],
         'immuno': metadata2['Immunotherapy'], 'cancer': metadata2['Cancer'], 'gpa': metadata2['DS-GPA'],
         'time': metadata2['End'], 'event': event, 'start': metadata2[start]})
    data['time'] = (data['time'] - metadata2[start]).dt.total_seconds() / 3600 / 24

    v = v[~(data.time.isna()) & (data['time'] >= 0)]
    data = data[~(data.time.isna()) & (data['time'] >= 0)]

    data['time'] = data['time'] / (365 / 12)

    rt = np.array([True if x.lower() == 'wbrt' else False for x in data['group']])

    patients = database.get_patients()
    all_pat = list(data['patient'])
    for p in range(len(patients)):
        if patients[p].id in all_pat:
            all_pat.remove(patients[p].id)
        df = patients[p].get_data(['RECIST'], norm=True)['RECIST']
        if not df.empty:
            # df['Study'] = df['Study'] - df['Study'][df['Session'] == 'Baseline'].values[0]
            df['Study'] = df['Study'] - data[data['patient'] == patients[p].id]['start'].values[0]

            if 'PD' in list(df['mRECIST response'].values):
                t = df['Study'][[i for i, x in enumerate(list(df['mRECIST response'].values)) if x == 'PD'][0]]
                data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = t.days / (365 / 12)
                data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = True
            elif (data['patient'] == patients[p].id).any() & adjust_ipfs:
                tt = df['Session'].values[-1]
                tt = (np.inf if (tt.find('M12') >= 0) else 12 if (tt.find(
                    'M9') >= 0) else 9 if tt == 'M6' else 6 if tt == 'M3' else 3 if tt == 'W6' else 1.5)
                if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > tt:
                    data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = tt
                    data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False
        else:
            if adjust_ipfs:
                if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > 1.5:
                    data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = 1.5
                    data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False
    if adjust_ipfs:
        for pat in all_pat:
            if data.at[data[data['patient'] == pat].index[0], 'time'] > 1.5:
                data.at[data[data['patient'] == pat].index[0], 'time'] = 1.5
                data.at[data[data['patient'] == pat].index[0], 'event'] = False
    data['time'].loc[data['time'] > followuptime] = followuptime
    v = (v | data['event'])

    metadata = database.get_metadata(population='all').dropna(subset=['Patient', 'Group']).reset_index(drop=True)
    metadata['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata)
    metadata = database.merge_metadata(metadata, [
        'Date of initial diagnosis', 'Date of initial diagnosis of brain metastases',
        'Presence of extracranial metastases at the time of inclusion', 'DS-GPA score',
        'Treatment by immunotherapy', 'Chemotherapy/Targeted therapy', 'Number of treatment line(s)',
        'Surgery to remove brain metastasis(es)', 'History of local intracranial treatment',
        'Corticosteroids', 'Corticosteroids dose',
    ])

    metadata['Start'] = metadata[start]
    metadata['End OS'] = metadata['Death date (during study)']
    metadata['Event OS'] = metadata['Death during the study']

    metadata['End iPFS'] = metadata['Death date (during study)']
    metadata['Event iPFS'] = metadata['Death during the study']

    if population == 'PP':
        metadata = metadata[~metadata['Start'].isna()]
        metadata = metadata[metadata['Study exit date'].isna()].reset_index(drop=True)

    metadata = metadata.replace('Yes', 1).replace('No', 0).replace('Yes ', 1).replace('No ', 0)
    metadata = metadata.replace('YES', 1).replace('NO', 0).replace('YES ', 1).replace('NO ', 0)
    metadata = metadata.replace(True, 1).replace(False, 0)

    writer = pd.ExcelWriter(os.path.join(path, 'metadata.xlsx'), engine='openpyxl', engine_kwargs={})
    metadata.to_excel(writer, index=True)
    writer.save()
