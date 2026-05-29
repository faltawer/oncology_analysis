import numpy as np
import pandas as pd
import datetime as dt

from lifelines import CoxPHFitter, KaplanMeierFitter

# Définir les paramètres de la simulation
n_simulations = 1000
n_months = 12
n_patients_per_month = 3
n_patients = n_months * n_patients_per_month
HR = 0.7
groups = ['STUPP', 'AGuIX']
# Définir les intervalles de survie pour chaque type de résection
partial_std = (16.4 - 11.9) / 2
biopsy_std = (13.6 - 7.5) / 2
partial_mean = 13.5
biopsy_mean = 9.4

follow_up_time = [6, 12, 24]
follow_up_time =[24]
df = pd.read_excel('./data/nanogbm/metadata_sim.xlsx')

# Créer une liste vide pour stocker les résultats des simulations

for time in follow_up_time:
    results = []
    index = 40
    delta_time = pd.Timedelta(days=time * 30.4)
    # Effectuer les simulations
    for i in range(n_simulations):
        start_date = dt.datetime.now()
        index = len(df)
        patient_df = pd.DataFrame(columns=['Patient', 'Start'])
        month = 1
        patient_count = df['Group'].value_counts()

        stupp_patients_needed = 20 - patient_count[groups[0]]
        aguix_patients_needed = 40 - patient_count[groups[1]]
        index_max = index + aguix_patients_needed + stupp_patients_needed
        all_patients = np.arange(index, index_max)
        aguix_patients = np.random.choice(all_patients, size=aguix_patients_needed, replace=False)

        # Remove the selected AGuIX patients from the list of all patients
        remaining_patients = np.setdiff1d(all_patients, aguix_patients)

        # Select patients for the STUPP group from the remaining patients
        stupp_patients = np.random.choice(remaining_patients, size=stupp_patients_needed,
                                          replace=False)  # select remaining patients for STUPP group from remaining patients

        while index < index_max:
            n_patients_this_month = np.random.randint(n_patients_per_month - 1, n_patients_per_month + 2)

            random_int = np.random.randint(1, 29, n_patients_this_month)  # generating random day of the month
            base_date = start_date + dt.timedelta(days=30 * month)  # generating base date
            inclusion_dates = [base_date.replace(day=day) for day in random_int]

            aguix_indices = \
                np.intersect1d(aguix_patients, range(index, index + len(inclusion_dates)), return_indices=True)[
                    1]
            stupp_indices = \
                np.intersect1d(stupp_patients, range(index, index + len(inclusion_dates)), return_indices=True)[
                    1]
            remaining_indices = set(range(len(inclusion_dates))) - set(aguix_indices) - set(stupp_indices)

            groups_random = [groups[1]] * len(aguix_indices) + [groups[0]] * len(stupp_indices) + [
                np.random.choice(groups, p=[0.65, 0.35]) for i in remaining_indices]

            data_to_append = [{'Start': date, 'Patient': f"XX-0{i + index + 1:02d}", 'Group': group} for date, i, group
                              in
                              zip(inclusion_dates, range(len(inclusion_dates)), groups_random)]
            patient_df = pd.concat([patient_df, pd.DataFrame(data_to_append)], ignore_index=True)
            index += len(inclusion_dates)
            month += 1

        patient_df['Removal'] = np.random.choice(['Partial', 'Biopsy'], size=len(patient_df), p=[0.3, 0.7])
        metadata = pd.concat([df, patient_df], ignore_index=True)
        metadata['Start'] = metadata['Start'].fillna(start_date)
        # TODO find a better way to create a normal curve


        # metadata['survival_months'] = np.where(
        #     metadata['Removal'] == 'Partial',
        #     np.where(
        #         metadata['Group'] == groups[0],
        #         np.random.normal(loc=partial_mean, scale=partial_std, size=len(metadata)),
        #         np.random.normal(loc=partial_mean / 0.7, scale=partial_std, size=len(metadata))
        #     ),
        #     np.where(
        #         metadata['Group'] == groups[0],
        #         np.random.normal(loc=biopsy_mean, scale=biopsy_std, size=len(metadata)),
        #         np.random.normal(loc=biopsy_mean / 0.7, scale=biopsy_std, size=len(metadata))
        #     )
        # )

        metadata['survival_months'] = metadata['survival_months'] = np.where(
            metadata['Removal'] == 'Partial',
            np.where(
                metadata['Group'] == groups[0],
                np.random.exponential(scale=15, size=len(metadata)),
                np.random.exponential(scale=15 / 0.7, size=len(metadata))
            ),
            np.where(
                metadata['Group'] == groups[0],
                np.random.exponential(scale=10, size=len(metadata)),
                np.random.exponential(scale=10 / 0.7, size=len(metadata))
            )
        )
        # Add benefice for aguix.

        metadata['survival_months'] = metadata['survival_months'].fillna(10)

        metadata['Start'] = metadata['Start'].fillna(start_date)

        # Ajouter une colonne "Event OS date" au dataframe des patients en fonction de la date d'inclusion et de la survie
        metadata['Event OS date'] = pd.to_datetime(np.where(
            metadata['survival_months'] > 0,
            metadata['Start'] + pd.to_timedelta(30 * metadata['survival_months'], unit='D'),
            pd.NaT
        ))
        end_of_follow_up = ((metadata['Event OS date'] - metadata['Start']) > delta_time) | metadata['Event']
        metadata['Event OS date'] = np.where(end_of_follow_up, pd.NaT, metadata['Event OS date'])
        metadata['Event OS date'] = np.where(metadata['Event'] == 1, metadata['Off study date'],
                                             metadata['Event OS date'])
        metadata['Event OS date'] = pd.to_datetime(metadata['Event OS date'])

        metadata['End'] = np.where(end_of_follow_up, metadata['Start'] + delta_time, metadata['Event OS date'])
        metadata['End'] = metadata['End'].fillna(metadata['Start'] + delta_time)
        metadata['Event'] = np.where(end_of_follow_up, 0, 1)
        metadata['Event'] = metadata['Event'].fillna(0)
        metadata['Event'] = np.where(metadata['Death'] == 1, 1, metadata['Event'])
        metadata['End'] = np.where(metadata['Death'] == 1, metadata['Off study date'], metadata['End'])

        cph = CoxPHFitter()
        metadata_filter = metadata.copy()
        metadata_filter = metadata_filter[metadata_filter.Group.isin(groups)]
        metadata_filter['Group'] = metadata_filter['Group'].replace({groups[0]: 0, groups[1]: 1})
        cph.fit(metadata_filter[["Group", "survival_months", "Event"]], duration_col="survival_months", event_col="Event")
        if 0.71 > cph.hazard_ratios_[0] > 0.65:
            metadata.to_excel('./data/nanogbm/metadata.xlsx')

        results.append(metadata['End'].max())

    unix_timestamps = [ts.timestamp() for ts in results]
    # Calculate the mean of Unix timestamps
    mean = pd.Timestamp.fromtimestamp(np.mean(unix_timestamps))
    min = pd.Timestamp.fromtimestamp(np.min(unix_timestamps))
    max = pd.Timestamp.fromtimestamp(np.max(unix_timestamps))
    # Convert mean Unix timestamp back to a Timestamp object if needed
    print(f'With {n_simulations} simulations end of follow-up {delta_time}:')
    print(f'The trial will finish the {mean} (Mean time) (min: {min}  max:{max} )')
