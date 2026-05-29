#     visits = ['W6', 'M3', 'M6', 'M9', 'M12']
#
#
#     # Function to check if all sessions are present for a patient
#     def check_sessions(x):
#         missing_sessions = [session for session in visits if session not in x['Session'].values]
#         if missing_sessions:
#             first_missing_index = visits.index(missing_sessions[0])
#             sliced_visits = visits[first_missing_index:]
#         else:
#             sliced_visits = []
#         return ~x['Session'].isin(sliced_visits)
#
#
#     df = database.get_patients_data('rRECIST')
#     # Group by patient and apply the function
#     mask = df.groupby('Patient').apply(check_sessions)
#     mask.reset_index(level='Patient', drop=True, inplace=True)
#     filtered_df = df[mask]
#     # Filter the DataFrame
#     df_filtered = df[df['Patient'].isin(mask[mask].index)]
#
#     ----
#
#     # Group by 'Patient' and filter for the first occurrence of 'PD'
#     # Adjust time with the start that can be different from the baseline MRI
#     # Retrieve study, merge with metadata. And substrat Study from start.
#     volume = database.get_patients_data(label_map=metric, population=population)
#     volume_baseline = volume[volume['Session'] == 'Baseline'].drop_duplicates('Patient')[['Patient', 'Study']]
#     merged_data = df.merge(volume_baseline, on='Patient')
#
#     # Calculate the Delta (for each patient)
#     merged_data['dt'] = (merged_data['Start'] - merged_data['Study']).apply(
#         lambda x: x.total_seconds() / 3600 / 24 / (365 / 12))
#
#     # Initiate the RECIST.
#     recist_all_patient = database.get_patients_data(label_map=criteria, population=population).set_index('Session')
#     recist_all_patient = recist_all_patient.rename(columns={'Time': 'Time_response'})
#     if visits is not None:
#         recist_all_patient = recist_all_patient[recist_all_patient.index.isin(visits)]
#
#     # Merge the Time, Dt info to the RECIST.
#     recist_all_patient = recist_all_patient.reset_index().merge(merged_data[['Patient', 'dt', 'Event_Time']],
#                                                                 on='Patient')
#
#     # Calculate the Time with delta (for each patient)
#     recist_all_patient['Time_response'] = recist_all_patient['Time_response'] / 365 * 12 - recist_all_patient[
#         'dt']
#
#     response = 'PD'
#     result = recist[recist['Response'] == response].groupby('Patient').first()[['study']]
#
#     ------
#
# def get_timetoevent_data(database, event='OS', visits=None, cutoff_date=None, metric='Volume', adjust_pfs=False,
#                          population=None, criteria='rRECIST', tolerance=2):
#     metadata = database.get_metadata(population=population)
#     metadata = cutoff_in_metadata(metadata.dropna(subset='Start'), cutoff_date)
#     df = database.get_patients_data(criteria, population=population)
#
#
#     def first_date_progression(df):
#         # Filter rows where Response is PD and select the first row
#         first_pd_row = df.query("Response == 'PD'")
#
#         # If there are no rows where Response is PD, return None
#         if first_pd_row.empty:
#             return None
#         else:
#             # Extract the value in the Study column of the first row
#             first_pd_date = first_pd_row.iloc[0]['Study']
#             return first_pd_date
#
#
#     # add the first progression date for each patient in metadata col "Progression date"
#     progression = df.groupby('Patient').apply(first_date_progression)
#     metadata = metadata.merge(progression.reset_index(), on='Patient')
#     metadata = metadata.rename(columns={0: 'Progression date'})
#
#
#     def check_sessions(x):
#         """From the list visits, check if all the session from the recist are in the visits. Return the first one missing"""
#         missing_sessions = [session for session in visits if session not in x['Session'].values]
#         if missing_sessions:
#             first_missing_index = visits.index(missing_sessions[0])
#             return visits[first_missing_index]
#
#
#     # Calculate when the censore of the patient should be.
#     session_missing = df.groupby('Patient').apply(check_sessions)
#     metadata = metadata.merge(session_missing.reset_index(), on='Patient')
#     metadata = metadata.rename(columns={0: 'Censore'})
#
#     # Transform the session into a timestamp days
#     metadata['Censore'] = pd.to_timedelta(metadata['Censore'].apply(visit_to_time), unit='d')
#
#     # Add the Start+session to calculate the censore date.
#     metadata['Censore'] = metadata['On treatment date'] + metadata['Censore']
#
#     if adjust_pfs:
#         delta_MRI = pd.Timedelta(weeks=tolerance)
#         x = (metadata['Censore'] + delta_MRI < metadata['Event OS date']) | (
#                     metadata['Censore'] + delta_MRI < metadata['Progression date'])
#         # All the patient censored got the event set to 0.
#         metadata['Event'] = metadata['Event'] * (~x).astype(int)
#
#     if event == 'PFS':
#         # combine the dataframes contains the earlier of the two dates for each patient, if available.
#         metadata['Event PFS date'] = metadata['Event OS date'].combine_first(metadata['Progression date'])
#         # metadata['Event PFS date'] = metadata['Off study date'].combine_first(metadata['Event PFS date'])
#         # All the patient censored got the event set to 0.
#         metadata['Event'] = metadata['Event PFS date'].notna().astype(int)
#
#     return metadata
