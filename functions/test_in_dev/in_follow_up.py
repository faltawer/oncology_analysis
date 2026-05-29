import os
from datetime import datetime

import pandas as pd


def in_follow_up_description(database, options, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis) = merge_options(options, **kwargs)

    metadata = database.get_metadata(population='pp')
    metadata = metadata.loc[metadata['Study exit date'].dropna().index]
    metadata['Time'] = (metadata['Study exit date'] - metadata['Randomization']).dt.days / 30.4375
    metadata = metadata[
        ['Patient', 'Group', 'Start', 'Study exit date', 'Study exit reason', 'Time']]
    metadata = metadata.sort_values('Time', ascending=False)
    metadata.to_excel((os.path.join(database.folders['figures'], 'censore.xlsx')), index=False)


    population = ['01-037', '01-038', '01-040', '03-011', '08-006', '08-007', '10-003', '11-003', '11-005', '13-002',
                  '13-004', '15-003']
    metadata = database.get_metadata(population=population)

    metadata['End_of_study'] = metadata['Randomization'] + pd.DateOffset(months=12)
    metadata['Time'] = (datetime.now() - metadata['Randomization']).dt.days / 30.4375
    metadata = metadata[['Patient', 'Group', 'Age group', 'Cancer type', 'ECOG PS', 'Presence of ECM', 'DS-GPA',
                         'GPA_2012', 'Immunotherapy', 'Cx/TT therapy', 'Corticosteroids', 'BM status',
                         'BM number', 'Randomization', 'End_of_study', 'Time', 'Expected_2012']]
    metadata = metadata.sort_values('Time', ascending=False)

    metadata.to_excel((os.path.join(database.folders['figures'], 'in_follow_up.xlsx')), index=False)

    metadata.loc[metadata['Study exit date'].dropna().index][
        ['Patient', 'Group', 'Start', 'Study exit date', 'Study exit reason']]

    # Iterate over the groups of the metadata DataFrame grouped by the 'Patient' column
    # for patient, group in metadata.groupby('Patient'):
    #     # Export the group to an Excel file named after the patient
    #     group.to_excel((os.path.join(database.folders['figures'], f'{patient}.xlsx')), index=False)
