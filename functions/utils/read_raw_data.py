import os
import numpy as np
import pandas as pd
import datetime

import dateparser

np.seterr(divide='ignore', invalid='ignore')
pd.options.mode.chained_assignment = None


# def save_xls(list_dfs, list_names, xls_path):
#     with open(xls_path, 'wb') as output:
#         writer = pd.ExcelWriter(output, engine='openpyxl', engine_kwargs={})
#         for n, df in enumerate(list_dfs):
#             df.to_excel(writer, list_names[n], index=False)
#         writer.save()
def save_xls(dataframes, sheet_names, xls_path):
    """Save a list of dataframes to an Excel file with specified sheet names.

    Args:
        dataframes (list of pd.DataFrame): List of DataFrames to save.
        sheet_names (list of str): List of sheet names corresponding to each DataFrame.
        xls_path (str): Path where the Excel file will be saved.
    """
    with pd.ExcelWriter(xls_path, engine='openpyxl') as writer:
        for dataframes, sheet_name in zip(dataframes, sheet_names):
            dataframes.to_excel(writer, sheet_name=sheet_name, index=False)


def load_data(file_list, source="olea"):
    # Depending on sources
    if source == 'olea':
        sep, decimal, thousands = ',', ',', '.'
        mapping_col = {'Étude': 'Study', 'Nombre': 'Number', 'Nom': 'VOI', 'Série': 'Map', 'Moyenne': 'Mean',
                       'Min.': 'Min', 'Max.': 'Max', 'Sd': 'Std', 'Petit Axe (mm)': 'd (mm)',
                       'Grand Axe (mm)': 'D (mm)', 'Produit (mm²)': 'd*D (mm²)'}
        mapping_val = {}

    if source == 'sdk':
        sep, decimal, thousands = ',', '.', None
        mapping_col = {'Volume': 'Volume (cc)'}
        mapping_val = {'T1w': 'T1', 'T1w_postCA': 'T1_GADO', 'R1_map': 'R1_MAP', 'DWI': 'ADC'}

    # Load data according to previous source
    data = pd.DataFrame([])
    for file in file_list:
        data = pd.concat([data, pd.read_csv(file, sep=sep, decimal=decimal, thousands=thousands)])
    data = data.drop_duplicates()
    data = data.reset_index(drop=True)

    # Format date
    for i in data.index:
        if source == 'olea':
            if isinstance(data.loc[i, 'Étude'], str):
                data.loc[i, 'Étude'] = dateparser.parse(data.loc[i, 'Étude'])
            if isinstance(data.loc[i, 'Étude'], datetime.datetime):
                pass
        if source == 'sdk':
            data.loc[i, 'Study'] = datetime.datetime.strptime(data.loc[i, 'Study'], '%Y%m%d-%H%M%S').replace(second=0)

    # Format column labels according to previous source
    if not data.empty:
        for key, value in mapping_col.items():
            data.columns = data.columns.str.replace(key, value, regex=False)
        for key, value in mapping_val.items():
            data = data.replace(key, value)

        data = data.sort_values(["Study", "VOI"]).reset_index(drop=True)

        return data
    else:
        return -1


def compute_se(ref, gado):
    """Compute the Signal Enhancement (SE) by normalizing the Gado data based on a reference (ref).

    Args:
        ref (pd.DataFrame): Reference DataFrame containing pre-Gado data.
        gado (pd.DataFrame): Gado DataFrame containing post-Gado data.

    Returns:
        pd.DataFrame: DataFrame with SE values, or an empty DataFrame if the operation fails.
    """
    study_times_gado = gado["Study"].unique()

    # Copy the reference and post-gado data
    ref_copy = ref.copy()
    gado_copy = gado.copy()

    normalization_success = False

    # Process post-Gado data for each unique time point
    for idx, time in enumerate(study_times_gado):
        study_mask_gado = gado_copy["Study"] == time
        gado_subset = gado_copy[study_mask_gado]

        # Normalize data if 'Norm' VOI is found
        if (gado_subset["VOI"] == 'Norm').any():
            norm_values = gado_subset["Mean"][gado_subset["VOI"] == 'Norm']
            gado_subset[['Min', 'Max', 'Std']] = 0
            gado_subset['Mean'] = gado_subset['Mean'] / norm_values.mean()
            gado_copy.loc[study_mask_gado] = gado_subset
            normalization_success = True

    # Process pre-Gado data for the first time point
    study_times_ref = ref_copy["Study"].unique()
    ref_subset = ref_copy[ref_copy["Study"] == study_times_ref[0]]

    if (ref_subset["VOI"] == 'Norm').any():
        norm_values = ref_subset["Mean"][ref_subset["VOI"] == 'Norm']
        ref_subset[['Min', 'Max', 'Std']] = 0
        ref_subset['Mean'] = ref_subset['Mean'] / norm_values.mean()
    else:
        normalization_success = False

    if normalization_success:
        se_df = gado_copy.copy()
        se_df[['Min', 'Max', 'Std']] = 0

        # Compute Signal Enhancement (SE) for each time point and VOI
        for idx, time in enumerate(study_times_gado):
            study_mask_gado = gado_copy["Study"] == time
            unique_rois = gado_copy["VOI"].unique()

            for roi in unique_rois:
                roi_mask_gado = gado_copy["VOI"] == roi
                roi_mask_ref = ref_subset["VOI"] == roi

                if roi_mask_ref.any() and roi_mask_gado.any():
                    se_df.loc[study_mask_gado & roi_mask_gado, 'Mean'] = (
                            100 * (gado_copy.loc[study_mask_gado & roi_mask_gado, 'Mean'].values -
                                   ref_subset.loc[roi_mask_ref, 'Mean'].values) /
                            ref_subset.loc[roi_mask_ref, 'Mean'].values
                    )

        se_df["Map"] = "SE"
        se_df["Unit"] = "%"
        return se_df
    else:
        return pd.DataFrame([])


def compute_concentration(data):
    """Compute the concentration for each time and VOI in the dataset.

    Args:
        data (pd.DataFrame): Input DataFrame containing Study and VOI columns with corresponding data.

    Returns:
        pd.DataFrame: DataFrame with calculated concentration values.
    """
    # Define the theoretical constant
    CONCENTRATION_FACTOR = 1 / 0.830
    RELAXIVITE_AGUIX = 8.9

    unique_studies = data["Study"].unique()
    unique_rois = data["VOI"].unique()

    # Create a copy and reset all columns after the 3rd to 0
    concentration_df = data.copy()
    # TODO : check  the columns
    concentration_df.iloc[:, 3:] = 0
    concentration_df["Map"] = "Concentration"
    concentration_df["Unit"] = ""

    # Normalize Mean values based on the 'Norm' VOI
    for study_time in unique_studies:
        norm_mask = (data['Study'] == study_time) & (data['VOI'] == 'Norm')
        norm_mean = data.loc[norm_mask, 'Mean'].values[0]

        data.loc[data['Study'] == study_time, 'Mean'] *= CONCENTRATION_FACTOR / norm_mean

    # Compute concentration for each VOI
    baseline_mask = data["Study"] == unique_studies[0]
    for roi in unique_rois:
        roi_mask = data["VOI"] == roi

        # Concentration calculation for each VOI relative to baseline
        concentration_df.loc[roi_mask, 'Mean'] = 1000 * (data.loc[roi_mask, 'Mean'] -
                                                         data.loc[
                                                             baseline_mask & roi_mask, 'Mean'].mean()) / RELAXIVITE_AGUIX

    return concentration_df


#
# def compute_recist(dat_small, dat_large):
#     """
#     Computes RECIST metrics and responses based on small and large datasets.
#
#     Args:
#         dat_small (pandas.DataFrame): Small dataset from DATA (patient) containing study, VOI, and value information.
#         dat_large (pandas.DataFrame): Large dataset from DATA (patient) containing study, VOI, and value information.
#
#     Returns:
#          DataFrame with calculated RECIST metrics and responses.
#     """
#     data = pd.DataFrame(
#         {"Study": dat_small["Study"], "VOI": dat_small["VOI"], "Small": dat_small["Value"], "Large": dat_large["Value"],
#          "Sum": dat_small["Value"] + dat_large["Value"], "Prod": dat_small["Value"] * dat_large["Value"]})
#
#     times = data["Study"].unique()
#
#     recist = np.empty(len(times))
#     recist[:] = np.nan
#     mrecist_nt = np.empty(len(times))
#     mrecist_nt[:] = np.nan
#     mrecist = np.empty(len(times))
#     mrecist[:] = np.nan
#     my_recist = np.empty(len(times))
#     my_recist[:] = np.nan
#     rano = np.empty(len(times))
#     rano[:] = np.nan
#
#     # data["Large"][data["Large"] < 5] = 0
#
#     for t in range(len(times)):
#         if t == 0:
#             vv = (data["Study"] == times[t]) & (data["Large"] >= 5)
#             v = data["Large"][vv].sort_values()[-5:]
#             v = data["VOI"][v.index].values
#             vvv = (data["Study"] == times[t]) & ((data["Sum"]) >= 10)
#             vvvv = data["VOI"][vvv].values
#         else:
#             vv = (data["Study"] == times[t])
#             vvv = (data["Study"] == times[t])
#         tt = np.zeros((1, len(vv)), dtype=bool)
#         ttt = np.zeros((1, len(vv)), dtype=bool)
#         for i in range(len(v)):
#             tt = tt | ((data.VOI == v[i]) & vv)
#         for i in range(len(vvvv)):
#             ttt = ttt | ((data.VOI == vvvv[i]) & vvv)
#         if data["Large"][tt].isna().all():
#             mrecist[t] = np.nan
#             my_recist[t] = np.nan
#             rano[t] = np.nan
#         else:
#             mrecist[t] = np.nansum(data["Large"][tt])
#             mrecist_nt[t] = np.nansum(data["Large"][ttt & ~tt])
#             my_recist[t] = np.nansum(data["Large"][ttt])
#             rano[t] = np.nansum(data["Prod"][ttt])
#
#     mevol = mrecist.copy()
#     mevol_ = np.array([0] + [100 * (mevol[x] - min(mevol[:x])) / min(mevol[:x]) for x in range(1, len(mevol))])
#     mevol = 100 * (mevol - mevol[0]) / mevol[0]
#     mrecist_nt = 100 * (mrecist_nt - mrecist_nt[0]) / mrecist_nt[0]
#     mrecist_nt = np.array([-100 if np.isnan(x) else x for x in mrecist_nt])
#     mevol_bl = mevol
#
#     mresp = ['' if np.isnan(mevol[i]) else 'SD' for i in range(len(mevol))]
#     mresp = ['PR' if (mevol[x] <= -30) else mresp[x] for x in range(len(mresp))]
#     mresp = ['PD' if (mevol_[x] >= 20) else mresp[x] for x in range(len(mresp))]
#     mevol = [mevol_[x] if (mevol_[x] >= 20) else mevol[x] for x in range(len(mresp))]
#     mresp = ['CR' if (mevol[x] <= -100) & (mrecist_nt[x] <= -100) else mresp[x] for x in range(len(mresp))]
#     mresp[0] = ''
#
#     my_evol = my_recist.copy()
#     my_evol_ = np.array(
#         [0] + [100 * (my_evol[x] - min(my_evol[:x])) / min(my_evol[:x]) for x in range(1, len(my_evol))])
#     my_evol = 100 * (my_evol - my_evol[0]) / my_evol[0]
#
#     my_resp = ['' if np.isnan(my_evol[i]) else 'SD' for i in range(len(my_evol))]
#     my_resp = ['PR' if (my_evol[x] <= -30) else my_resp[x] for x in range(len(my_resp))]
#     my_resp = ['PD' if (my_evol_[x] >= 20) else my_resp[x] for x in range(len(my_resp))]
#     my_evol = [my_evol_[x] if (my_evol_[x] >= 20) else my_evol[x] for x in range(len(my_resp))]
#     my_resp = ['CR' if (my_evol[x] <= -100) else my_resp[x] for x in range(len(my_resp))]
#     my_resp[0] = ''
#
#     rano_evol = rano.copy()
#     rano_evol = 100 * (rano_evol - rano_evol[0]) / rano_evol[0]
#
#     rano_resp = ['' if np.isnan(rano_evol[i]) else 'SD' for i in range(len(rano_evol))]
#     rano_resp = ['PR' if (rano_evol[x] <= -30) else rano_resp[x] for x in range(len(rano_resp))]
#     rano_resp = ['PD' if (rano_evol[x] >= 20) else rano_resp[x] for x in range(len(rano_resp))]
#     rano_resp = ['CR' if (rano_evol[x] <= -100) else rano_resp[x] for x in range(len(rano_resp))]
#     rano_resp[0] = ''
#
#     for t in range(len(times)):
#         if t == 0:
#             vv = (data["Study"] == times[t]) & (data["Sum"] >= 10)
#             v = data["Sum"][vv].sort_values()
#             v = data["VOI"][v.index].values
#         else:
#             vv = (data["Study"] == times[t])
#             tt = np.zeros((1, len(vv)), dtype=bool)
#
#         for i in range(len(v)):
#             tt = tt | ((data["VOI"] == v[i]) & vv)
#             recist[t] = data["Large"][tt].sum()
#
#             evol = recist
#             evol = 100 * (evol - evol[0]) / evol[0]
#
#             resp = ['SD'] * len(times)
#             resp = ['PD' if (evol[x] >= 20) else resp[x] for x in range(len(resp))]
#             resp = ['PR' if (evol[x] <= -30) else resp[x] for x in range(len(resp))]
#             resp = ['CR' if (evol[x] <= -100) else resp[x] for x in range(len(resp))]
#             resp[0] = ''
#
#     d = {'Study': times, 'RECIST': recist, 'RECIST evolution (%)': evol, 'RECIST response': resp,
#          'mRECIST': mrecist, 'mRECIST evolution (%)': mevol, 'mRECIST evolution baseline (%)': mevol_bl,
#          'mRECIST response': mresp,
#          'myRECIST': my_recist, 'myRECIST evolution (%)': my_evol, 'myRECIST response': my_resp,
#          'RANO': rano, 'RANO (%)': rano_evol, 'RANO response': rano_resp}
#     df = pd.DataFrame(data=d)
#
#     return df


def isolate_volumes(data, reference="T1_GADO"):
    """Isolate and adjust the volumes for a specific map reference.

    Args:
        data (pd.DataFrame): Input DataFrame containing the data to process.
        reference (str): The map reference to filter the data. Default is 'T1_GADO'.

    Returns:
        pd.DataFrame: Adjusted DataFrame with volume information.
    """
    # Filter rows where the Map column matches the reference
    map_mask = data["Map"] == reference
    volume_df = data.loc[map_mask].copy()

    # Update Map and Mean columns
    volume_df["Map"] = "Volume"
    volume_df["Mean"] = volume_df["Volume (cc)"]

    # Drop duplicates before concatenation
    volume_df = volume_df.drop_duplicates()

    # Concatenate the modified volume DataFrame with the original data
    result_df = pd.concat([data, volume_df])

    # Drop unwanted columns if they exist
    columns_to_drop = ["Volume (cc)", "Evol. du volume (%)", "Number", 'Median']
    result_df = result_df.drop(columns=[col for col in columns_to_drop if col in result_df.columns], axis=1)

    return result_df


def insert_visits(patient, data, metadata):
    """
    Inserts session visit information for a given patient into the provided dataset.

    Args:
        patient_id (str): The patient ID to filter for.
        data (list of pd.DataFrame): List of DataFrames containing study data.
        metadata (pd.DataFrame): Metadata containing visit dates for patients.

    Returns:
        list of pd.DataFrame: Updated list of DataFrames with inserted session visit information.
    """
    # Define column lists for matching visits in metadata
    visit_columns = ['Patient', 'MRI Baseline', 'MRI W0_1h', 'MRI W0_4h', 'MRI Fr6',
                     'MRI W6', 'MRI M3', 'MRI M6', 'MRI M9', 'MRI M12']
    session_labels = ['Patient', 'Baseline', 'W0_1h', 'W0_4h', 'Fr6', 'W6',
                      'M3', 'M6', 'M9', 'M12']

    times = data[0]["Study"].unique()
    for d in data:
        times = np.concatenate((times, pd.to_datetime(d["Study"].unique())), axis=None)
    times = [t for t in times if isinstance(t, datetime.datetime) | isinstance(t, np.datetime64)]

    times = list(set(times))
    times.sort()
    times = pd.to_datetime(times)

    dates = pd.DataFrame()
    count = 0
    for c in range(len(metadata.columns)):
        for t in range(len(visit_columns)):
            if metadata.columns[c].find(visit_columns[t]) >= 0:
                df = metadata[metadata.columns[c]]
                dates.insert(count, session_labels[t], df.values, True)
                count = count + 1

    indices = []
    for p in range(len(dates)):
        if dates.Patient[p] == patient:
            for t in range(len(times)):
                for c in range(1, len(dates.columns)):
                    if isinstance(dates.values[p, c], datetime.datetime):
                        if dates.values[p, c].date() == times[t].date():
                            indices = indices + [dates.columns[c]]
    output = []
    for x in indices:
        if x not in output:
            output.append(x)
    indices = output

    for i in range(len(data)):
        if not ('Session' in data[i].columns):
            data[i].insert(loc=1, column="Session", value=data[i]["Study"].values)

            if len(times) == len(indices):
                for t in range(len(times)):
                    data[i]["Session"][data[i]["Study"] == times[t]] = indices[t]

    return data


def insert_times(data):
    dt = data.copy()
    t0 = np.nan
    t0_min = pd.to_datetime(dt[0]['Study'].min())
    for d in dt:
        if 'Baseline' in d['Session']:
            t0 = d[d['Session'] == 'Baseline']['Study'].values[0]
        t0_min = min(t0_min, d['Study'].min())
    t0 = t0 if not np.isnan(t0) else t0_min

    for d in dt:
        d.insert(loc=0, column='Time', value=[t - t0 for t in d['Study'].values])

    return dt


def split_diameters(data: pd.DataFrame, label: str, min_diameter: float = 0) -> pd.DataFrame:
    """Splits diameter-related columns based on the label and applies a threshold if provided.

    Args:
        data (pd.DataFrame): Input DataFrame containing diameter columns.
        label (str): Column label to determine which data to keep ('diameter', 'Diameter', or 'Product').
        threshold (float): Threshold value below which the diameters are set to zero (default is 0).

    Returns:
        pd.DataFrame: Modified DataFrame with the specified columns and unit.
    """
    dt = data.copy()

    # Apply threshold to relevant columns if needed
    if min_diameter > 0:
        dt.loc[dt['D (mm)'] < min_diameter, ['D (mm)', 'd (mm)', 'd*D (mm²)']] = 0

    # Define the mapping of labels to drop columns, value column, and unit
    column_operations = {
        "diameter": {
            "drop": ["D (mm)", "d*D (mm²)"],
            "value": "d (mm)",
            "unit": "mm"
        },
        "Diameter": {
            "drop": ["d (mm)", "d*D (mm²)"],
            "value": "D (mm)",
            "unit": "mm"
        },
        "Product": {
            "drop": ["d (mm)", "D (mm)"],
            "value": "d*D (mm²)",
            "unit": "mm²"
        }
    }

    if label in column_operations:
        # Drop unnecessary columns
        dt.drop(columns=column_operations[label]["drop"], inplace=True)

        # Add 'Unit' column and rename the selected value column
        dt.insert(loc=len(dt.columns), column="Unit", value=column_operations[label]["unit"])
        dt.rename(columns={column_operations[label]["value"]: "Value"}, inplace=True)

    return dt


def load_remarks(folder, patient_id):
    """
    Loads and processes remarks for a specific patient from Excel files in the given folder.

    Args:
        folder (str): Path to the folder containing Excel files.
        patient_id (str): ID of the patient whose remarks are to be loaded.

    Returns:
        pd.DataFrame: DataFrame with remarks for the given patient, or an empty DataFrame if not found.
    """
    df = pd.DataFrame([])
    column_mapping = {'Étude': 'Study', 'Nom': 'VOI', 'Remarque': 'Remark', 'Commentaire': 'Comment'}

    # List all Excel files in the folder
    file_list = [f for f in os.listdir(folder) if 'xls' in f]

    # Find the file that matches the patient ID and contains 'remarques' in the name
    for file_name in file_list:
        if file_name.startswith(patient_id) and 'remarques' in file_name:
            # Load the Excel file and drop rows where all elements are NaN
            df = pd.read_excel(os.path.join(folder, file_name)).dropna(axis=0, how='all')
            # Rename columns according to the mapping
            df.columns = df.columns.to_series().replace(column_mapping, regex=False)

            return df
    return df


#
# def check_quality(data, series):
#     series_tocheck = ['T1', 'T1_GADO', 'R1_MAP', 'Volume', 'SE', 'Concentration', 'd+D']
#     comments = list()
#
#     times = pd.DataFrame([])
#     labels = pd.DataFrame([])
#     vois = pd.DataFrame([])
#     ser = list()
#     for st in range(len(series_tocheck)):
#         for s in range(len(series)):
#             if series_tocheck[st] == series[s]:
#                 ser.append(s)
#                 if 'Study' in data[s].columns:
#                     times = pd.concat([times, data[s]['Study']])
#                     labels = pd.concat([labels, data[s]['Session']])
#                 if 'VOI' in data[s].columns:
#                     vois = pd.concat([vois, data[s]['VOI']])
#     times = times.drop_duplicates()
#     labels = labels.drop_duplicates()
#     vois = vois.drop_duplicates()
#
#     # All maps (according to the patient's group)
#     comments.append(str(len(vois) - 1) + ' BM at inclusion')
#     if not labels.empty:
#         gado_labels = list({'W0_1h', 'W0_4h', 'Fr6'} & set(labels[0].values))
#         long_labels = list({'W6', 'M3', 'M6', 'M9', 'M12'} & set(labels[0].values))
#         if len(long_labels) > 0:
#             long_labels = [sorted(long_labels)[-1]] + sorted(long_labels)[:-1]
#             comments.append('Longitudinal study, ' + str(len(long_labels)) + ' time(s): ' + str(long_labels))
#         else:
#             comments.append('No longitudinal study')
#         if len(gado_labels) > 0:
#             comments.append('AGuIX at: ' + str(gado_labels))
#
#         # Content: volume + axes
#         if not 'Volume' in series:
#             comments.append('Volumes are missing')
#         if not 'd+D' in series:
#             comments.append('Axes are missing')
#
#         # Check norm VOI
#         if not 'Norm' in vois.values:
#             comments.append('Norm VOI is missing')
#
#         # All VOIs for each maps at each time
#         for s in ser:
#             for t in range(len(times)):
#                 if times.values[t][0] in data[s]["Study"].unique():
#                     for v in range(len(vois)):
#                         if np.count_nonzero(
#                                 (data[s]['Study'] == times.values[t][0]) & (
#                                         data[s]['VOI'] == vois.values[v][0])) == 0:
#                             comments.append(
#                                 vois.values[v][0] + ' is missing in ' + series[s] + ' at ' + str(
#                                     pd.to_datetime(times.values[t][0])) + ' (' + str(labels.values[t][0]) + ')')
#
#         idx = []
#         for c in range(len(comments)):
#             if comments[c].startswith('Norm is missing in d+D'):
#                 idx.append(comments[c])
#         for c in idx:
#             comments.remove(c)
#
#         # Check for unusual values
#         for s in range(len(series)):
#             if series[s] == 'SE':
#                 if (data[s]['Mean'] < 0).any():
#                     comments.append('There is(are) ' + str((data[s]['Mean'] < 0).sum()) + ' negative SE value(s)')
#             if series[s] == 'Volume':
#                 if (data[s]['Value'] == 0).any():
#                     comments.append(
#                         'There is(are) ' + str((data[s]['Value'] == 0).sum()) + ' zero volume value(s)')
#
#         # Check for unusual volume variations
#         for s in range(len(series)):
#             if series[s] == 'Volume':
#                 t = data[s]['Study'].unique()
#                 for tt in range(1, len(t)):
#                     if (data[s]['Study'] == t[tt - 1]).sum() == (data[s]['Study'] == t[tt]).sum() == len(
#                             data[s]['Value'][data[s]['Study'] == t[0]]):
#                         evol = 100 * (data[s]['Value'][data[s]['Study'] == t[tt - 1]].values - data[s]['Value'][
#                             data[s]['Study'] == t[tt]].values) / data[s]['Value'][data[s]['Study'] == t[0]].values
#                         if (np.abs(evol) > 50).any():
#                             comments.append('VOI volume variation(s) > 50% at ' + str(pd.Timestamp(t[tt])))
#                     else:
#                         comments.append(
#                             'Different number of volume measures between %s, %s or %s' % (t[tt - 1], t[tt], t[0]))
#
#     return comments


def check_quality(data, series):
    """
    Checks the quality of data by identifying missing volumes, axes, VOIs, and unusual values or variations.

    Args:
        data (list of pd.DataFrame): List of DataFrames containing study data for different series.
        series (list of str): List of series names corresponding to the data.

    Returns:
        list: List of comments related to data quality issues.
    """
    # Series to check for quality control
    series_to_check = ['T1', 'T1_GADO', 'R1_MAP', 'Volume', 'SE', 'Concentration', 'd+D']
    comments = []

    # Initialize data containers
    times = pd.DataFrame([])
    labels = pd.DataFrame([])
    vois = pd.DataFrame([])
    series_indices = []

    # Collect times, labels, and VOIs from specified series
    for s, series_name in enumerate(series):
        if series_name in series_to_check:
            series_indices.append(s)
            if 'Study' in data[s].columns:
                times = pd.concat([times, data[s]['Study']])
                labels = pd.concat([labels, data[s]['Session']])
            if 'VOI' in data[s].columns:
                vois = pd.concat([vois, data[s]['VOI']])

    times = times.drop_duplicates()
    labels = labels.drop_duplicates()
    vois = vois.drop_duplicates()

    # Add general comments
    comments.append(f'{len(vois) - 1} BM at inclusion')

    if not labels.empty:
        # Preserve order by keeping the original occurrence of labels
        gado_labels = [label for label in ['W0_1h', 'W0_4h', 'Fr6'] if label in labels[0].values]
        long_labels = [label for label in ['W6', 'M3', 'M6', 'M9', 'M12'] if label in labels[0].values]

        if long_labels:
            long_labels = [long_labels[-1]] + long_labels[:-1]  # Adjust to required order
            comments.append(f'Longitudinal study, {len(long_labels)} time(s): {long_labels}')
        else:
            comments.append('No longitudinal study')

        if gado_labels:
            comments.append(f'AGuIX at: {gado_labels}')

        # Check for missing volume and axes
        if 'Volume' not in series:
            comments.append('Volumes are missing')
        if 'd+D' not in series:
            comments.append('Axes are missing')

        # Check for missing Norm VOI
        if 'Norm' not in vois.values:
            comments.append('Norm VOI is missing')

        # Check if all VOIs exist for each series and each time point
        for s in series_indices:
            for time in times.values:
                if time[0] in data[s]["Study"].unique():
                    for voi in vois.values:
                        if not ((data[s]['Study'] == time[0]) & (data[s]['VOI'] == voi[0])).any():
                            comments.append(
                                f'{voi[0]} is missing in {series[s]} at {pd.to_datetime(time[0])} ({labels.values[0][0]})')

        # Remove duplicate "Norm is missing" comments related to d+D series
        comments = [c for c in comments if not c.startswith('Norm is missing in d+D')]

        # Check for unusual values in SE and Volume series
        for s, series_name in enumerate(series):
            if series_name == 'SE' and (data[s]['Mean'] < 0).any():
                comments.append(f'{(data[s]["Mean"] < 0).sum()} negative SE value(s)')
            if series_name == 'Volume' and (data[s]['Value'] == 0).any():
                comments.append(f'{(data[s]["Value"] == 0).sum()} zero volume value(s)')

        # Check for unusual volume variations (>50%)
        for s, series_name in enumerate(series):
            if series_name == 'Volume':
                unique_studies = data[s]['Study'].unique()
                for i in range(1, len(unique_studies)):
                    study_prev = unique_studies[i - 1]
                    study_curr = unique_studies[i]
                    if (data[s]['Study'] == study_prev).sum() == (data[s]['Study'] == study_curr).sum() == len(
                            data[s]['Value'][data[s]['Study'] == unique_studies[0]]):
                        volume_change = 100 * (data[s]['Value'][data[s]['Study'] == study_prev].values -
                                               data[s]['Value'][data[s]['Study'] == study_curr].values) / \
                                        data[s]['Value'][data[s]['Study'] == unique_studies[0]].values
                        if (np.abs(volume_change) > 50).any():
                            comments.append(f'VOI volume variation(s) > 50% at {pd.Timestamp(study_curr)}')
                    else:
                        comments.append(
                            f'Different number of volume measures between {study_prev}, {study_curr}, or {unique_studies[0]}')

    return comments


def consider_remarks(data, rmk):
    dt = data.copy()
    dropi = np.array([])

    # Treat all remarks one by one
    for r in range(len(rmk)):

        # DISAPPEARANCE: add 0 values at disappearance time and following times
        if (str(rmk['Remark'][r]).find('dispar') >= 0):
            # Look for "reappearance"
            flag = 0
            for rr in range(len(rmk)):
                if (str(rmk['Remark'][rr]).find('réap') >= 0) & (rmk['VOI'][r] == rmk['VOI'][rr]):
                    reap_time = rmk['Study'][rr]
                    flag = 1
            for s in range(len(dt)):
                if 'VOI' in dt[s].columns:
                    v = (dt[s]['VOI'] == rmk['VOI'][r]) & (dt[s]['Study'] >= rmk['Study'][r])
                    if flag == 1:
                        v = v & (dt[s]['Study'] < reap_time)

                    if v.any():
                        for c in dt[s].columns:
                            if dt[s][c][v].dtype == 'float64':
                                dt[s][c][v] = 0

        # INVERSE: inverse 2 VOIs at a time
        if (str(rmk['Remark'][r]).find('invers') >= 0):
            for s in range(len(dt)):
                if ('VOI' in dt[s].columns) & ('Petit Axe (mm)' in dt[s].columns):
                    v1 = (dt[s]['VOI'] == rmk['VOI'][r]) & (dt[s]['Study'] >= rmk['Study'][r]) & (
                            dt[s]['Study'] <= rmk['Study'][r] + datetime.timedelta(days=1))
                    if v1.any():
                        v2 = (dt[s]['VOI'] == ("BM%03d" % rmk['Comment'][r])) & (
                                dt[s]['Study'] >= rmk['Study'][r]) & (
                                     dt[s]['Study'] <= rmk['Study'][r] + datetime.timedelta(days=1))
                        if v2.any():
                            for c in dt[s].columns:
                                if (dt[s][c][v1].dtype == 'float64') & (dt[s][c][v2].dtype == 'float64'):
                                    tmp = dt[s][c][v1].values
                                    dt[s][c][v1] = dt[s][c][v2].values
                                    dt[s][c][v2] = tmp
                            dropi = np.append(dropi, rmk.index[r])

        # NECROTIC: add NaN values at necrotic time and following times
        # if (str(rmk['Remark'][r]).find('nécro') >= 0):
        #     for s in range(len(dt)):
        #         if dt[s].columns.__contains__('VOI'):
        #             v = (dt[s]['VOI'] == rmk['VOI'][r]) & (dt[s]['Study'] >= rmk['Study'][r])
        #             if v.any():
        #                 for c in dt[s].columns:
        #                     if dt[s][c][v].dtype == 'float64':
        #                         dt[s][c][v] = 0 # pd.NA

        # ADDITIONAL TREATMENT (eg. SURGERY)
        if str(rmk['Remark'][r]).find('chirurgie') >= 0:
            for s in range(len(dt)):
                if 'VOI' in dt[s].columns:
                    v = (dt[s]['Study'] >= rmk['Study'][r])
                    if v.any():
                        for c in dt[s].columns:
                            if dt[s][c][v].dtype == 'float64':
                                dt[s][c][v] = np.nan

    # Drop some remarks once it's done
    rmk = rmk.drop(index=dropi)

    return dt, rmk


# def consider_remarks(dataframes, remarks):
#     """
#     Adjusts data based on the remarks provided and returns updated dataframes and remarks.
#
#     Args:
#         dataframes (list of pd.DataFrame): List of dataframes to be adjusted.
#         remarks (pd.DataFrame): DataFrame containing remarks with instructions for adjustments.
#
#     Returns:
#         tuple: Updated list of dataframes and remarks DataFrame with processed remarks removed.
#     """
#     updated_dataframes = [df.copy() for df in dataframes]
#     remarks_to_drop = []
#
#     for idx, remark in remarks.iterrows():
#         voi = remark['VOI']
#         study_date = remark['Study']
#         remark_text = str(remark['Remark'])
#
#         # Handle disappearance remarks
#         if 'dispar' in remark_text:
#             reappearance_time = None
#             for _, reappearance in remarks.iterrows():
#                 if 'réap' in str(reappearance['Remark']) and voi == reappearance['VOI']:
#                     reappearance_time = reappearance['Study']
#                     break
#
#             for df in updated_dataframes:
#                 if 'VOI' in df.columns:
#                     mask = (df['VOI'] == voi) & (df['Study'] >= study_date)
#                     if reappearance_time:
#                         mask &= df['Study'] < reappearance_time
#
#                     if mask.any():
#                         for col in df.columns:
#                             if pd.api.types.is_float_dtype(df[col]):
#                                 df.loc[mask, col] = 0
#
#         # Handle inverse remarks
#         elif 'invers' in remark_text:
#             for df in updated_dataframes:
#                 if 'VOI' in df.columns and 'Petit Axe (mm)' in df.columns:
#                     mask1 = (df['VOI'] == voi) & (df['Study'] >= study_date) & (
#                                 df['Study'] <= study_date + datetime.timedelta(days=1))
#                     if mask1.any():
#                         other_voi = f"BM{remark['Comment']:03d}"
#                         mask2 = (df['VOI'] == other_voi) & (df['Study'] >= study_date) & (
#                                     df['Study'] <= study_date + datetime.timedelta(days=1))
#
#                         if mask2.any():
#                             for col in df.columns:
#                                 if pd.api.types.is_float_dtype(df[col]):
#                                     temp_values = df.loc[mask1, col].values
#                                     df.loc[mask1, col] = df.loc[mask2, col].values
#                                     df.loc[mask2, col] = temp_values
#                             remarks_to_drop.append(idx)
#
#         # Handle additional treatment (e.g., surgery) remarks
#         elif 'chirurgie' in remark_text:
#             for df in updated_dataframes:
#                 if 'VOI' in df.columns:
#                     mask = df['Study'] >= study_date
#                     if mask.any():
#                         for col in df.columns:
#                             if pd.api.types.is_float_dtype(df[col]):
#                                 df.loc[mask, col] = np.nan
#
#     # Drop remarks that have been processed
#     updated_remarks = remarks.drop(index=remarks_to_drop)
#
#     return updated_dataframes, updated_remarks

def excel_generator(input_files, output_file, metadata):
    series = ['T1', 'T1_GADO', 'R1_MAP', 'Volume', 'ADC', 'SWI', 'FLAIR']

    # Identify files of interest
    folder_in = os.path.dirname(input_files[0])
    patient_id = metadata['Patient'].values[0]

    # Load data
    files_csv = [f for f in input_files if f.endswith('csv')]
    files_voi = [f for f in files_csv if 'voi' in os.path.basename(f)]

    # Load data
    data = load_data(files_voi, source='sdk' if 'sdk' in files_voi[0] else 'olea') if files_voi else -1
    axes_data = load_data([f for f in files_csv if 'axes' in os.path.basename(f)])

    # Specific formatting
    if isinstance(data, pd.DataFrame):
        data = data.replace({'MISC_1': 'T1_GADO'})  # for patients when MISC_T1 is used as T1_GADO map
    if isinstance(axes_data, pd.DataFrame):
        axes_data['VOI'] = ["BM%03d" % i for i in axes_data['VOI']]  # for name consistency

    # Isolate volumes
    if isinstance(data, pd.DataFrame):
        data = isolate_volumes(data)

    # Extract each parameters/volumetric data
    dataframes =  []
    if isinstance(data, pd.DataFrame):
        for ser in series:
            dataframes.append(data[data["Map"] == ser])
            dataframes[-1] = dataframes[-1].reset_index(drop=True)
            dataframes[-1].insert(loc=len(dataframes[-1].columns), column="Unit", value="")
    else:
        series = list()

    # Extract and format small/large axes
    if isinstance(axes_data, pd.DataFrame):
        columns_to_process = ["Diameter", "diameter", "Product"]
        for column in columns_to_process:
            dataframes.append(split_diameters(axes_data, column))
            if column == "diameter":
                column = "d"
            series.append(column)

    # Add and consider remarks
    remarks = load_remarks(folder_in, patient_id)
    if not remarks.empty:
        remarks['VOI'] = ["BM%03d" % i if (not type(i) is str) & (not pd.isna(i)) else i for i in remarks['VOI']]
        dataframes, remarks = consider_remarks(dataframes, remarks)

    # Compute signal enhancement (SE)
    if ("T1" in series) & ("T1_GADO" in series):
        se_data = compute_se(dataframes[series.index("T1")], dataframes[series.index("T1_GADO")])
        if not se_data.empty:
            dataframes.append(se_data)
            series.append("SE")

    # Compute concentration
    if "R1_MAP" in series:
        if not dataframes[series.index("R1_MAP")].empty:
            concentration = compute_concentration(dataframes[series.index("R1_MAP")])
            dataframes.append(concentration)
            series.append("Concentration")

    # Find visit labels
    if isinstance(data, pd.DataFrame) | isinstance(axes_data, pd.DataFrame):
        dataframes = insert_visits(patient_id, dataframes, metadata=metadata)

    # Reformat volume data
    for i, name in enumerate(series):
        if name == "Volume":
            dataframes[i] = dataframes[i].rename(columns={'Mean': 'Value'})
            dataframes[i]["Unit"] = "cc"
            dataframes[i] = dataframes[i].drop(["Min", "Max", "Std"], axis=1)

    # Insert times
    if isinstance(data, pd.DataFrame) | isinstance(axes_data, pd.DataFrame):
        dataframes = insert_times(dataframes)

    # Q&A
    comments = check_quality(dataframes, series)

    if comments:
        dataframes.append(pd.DataFrame(data={'QA report': comments}))
        series.append("QA")

    # Insert remarks
    if not remarks.empty:
        dataframes.append(remarks)
        series.append("Remarks")

    # Clean and save
    series = [series[l] for l, data in enumerate(dataframes) if not data.empty]
    dataframes = [data for l, data in enumerate(dataframes) if not data.empty]

    if len(dataframes) > 0:
        save_xls(dataframes, series, output_file)
