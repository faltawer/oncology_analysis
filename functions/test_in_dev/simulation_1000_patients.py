import random

import numpy as np
import pandas as pd


def simulation_patients(database, n=1000, options, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, _) = merge_options(options, **kwargs)

    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date).dropna(how="all")
    # Create a list of 20 DataFrames, each containing the original metadata
    metadata_list = [metadata] * (20)

    # Concatenate the DataFrames in the list into a single DataFrame
    metadata_duplicated = pd.concat(metadata_list, ignore_index=True)

    metadata_duplicated[['GPA_2012', 'Expected_2012']] = compute_gpa(metadata_duplicated, method="Sperduto2012")
    metadata_duplicated[['GPA_2020', 'Expected_2020']] = compute_gpa(metadata_duplicated, method="Sperduto2020")
    metadata_duplicated.to_excel('metadata_simulation.xlsx')


def compute_gpa(metadata, method='Sperduto2012'):
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'], 'Cancer': metadata['Cancer type CRF'], 'Age': metadata['Age'],
         'ECOG': metadata['ECOG PS'], 'ECM': metadata['Presence of ECM'],
         'BM': metadata['Number of metastases'], 'NSCLC': metadata['NSCLC']})

    # From: see Sandrine's classification
    metadata['KPS'] = round(101.427 - 17.447 * metadata['ECOG'], -1)

    na = metadata['Cancer'].isna()
    metadata['GPA'] = np.nan
    metadata['Expected MST'] = np.nan
    metadata['Cancer'] = metadata['Cancer'].str.lower()
    metadata['Cancer'] = metadata['Cancer'].fillna('')

    # metadata[['GPA', 'Expected MST']] = metadata.apply(calculate_gpa_mst, args=(method,), axis=1).tolist()
    return metadata.apply(lambda x: calculate_gpa_mst(x, method), axis=1).tolist()


def calculate_gpa_mst(info, method):
    interval_mst = (0, 100)
    cancer = info['Cancer']
    gpa_score = np.nan
    expected_mst = np.nan
    flag = 0
    values = [np.NaN, np.NaN]
    median_expected_mst = None

    def generate_random_number(Q1, Q2, Q3):
        # initial_params = [2, 2]
        # result = minimize(beta_fit_cost, initial_params,
        #                   args=(quantiles, [values[0], median_expected_mst, values[1]]),
        #                   bounds=[(0.01, None), (0.01, None)])
        # a, b = result.x
        # expected_mst = stats.beta.pdf(expected_mst, 90, 140)
        # print(expected_mst)  # Générer 1 nombres aléatoires
        interval = random.randint(1, 4)
        #
        if interval == 1:
            return random.uniform(0, Q1)
        elif interval == 2:
            return random.uniform(Q1, Q2)
        elif interval == 3:
            return random.uniform(Q2, Q3)
        else:
            return random.uniform(Q3, 100)

        # interval = random.randint(1, 4)
        #
        # if interval == 1:
        #     # Generate random number from beta distribution within Q1 range
        #     return np.random.beta(a, b, 1) * Q1
        # elif interval == 2:
        #     # Generate random number from beta distribution within Q2 range
        #     return np.random.beta(a, b, 1) * (Q3 - Q1) + Q1
        # elif interval == 3:
        #     # Generate random number from beta distribution within Q3 range
        #     return np.random.beta(a, b, 1) * (100 - Q3) + Q3
        # else:
        #     # Generate random number from beta distribution beyond Q3
        #     return np.random.beta(a, b, 1) * (100 - Q3) + Q3

    def approx_std(values):
        return (values[1] - values[0]) / 4

    def approx_mean(mean, values):
        return (sum(values) + mean) / 3

    def approx_std_2(values):
        return (values[1] - values[0]) / 3

    from scipy import stats
    import matplotlib.pyplot as plt
    from scipy.optimize import minimize

    # Exemple de quantiles de votre distribution
    quantiles = [0.25, 0.5, 0.75]

    # values = [0.2, 0.5, 0.8]  # Les valeurs correspondant à ces quantiles dans votre distribution

    # Ajuster une distribution bêta à ces quantiles
    # Initialiser une fonction de coût pour l'ajustement
    def beta_fit_cost(params, quantiles, values):
        a, b = params
        estimated_values = stats.beta.ppf(quantiles, a, b)
        return np.sum((estimated_values - values) ** 2)

    # Utiliser une optimisation pour trouver les meilleurs paramètres a et b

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
                if info['NSCLC']:
                    if gpa_score <= 1:
                        median_expected_mst = 3.0
                        std = approx_std_2([2.63, 3.84])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 1 < gpa_score <= 2:
                        median_expected_mst = 5.5
                        std = approx_std_2([4.83, 6.40])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 2 < gpa_score <= 3:
                        median_expected_mst = 9.4
                        std = approx_std_2([8.38, 10.80])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 3 < gpa_score <= 4:
                        median_expected_mst = 14.8
                        std = approx_std_2([11.80, 18.8])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)

                else:
                    if gpa_score <= 1:
                        median_expected_mst = 2.8
                        std = approx_std_2([1.83, 3.12])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 1 < gpa_score <= 2:
                        median_expected_mst = 4.9
                        std = approx_std_2([4.04, 6.51])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 2 < gpa_score <= 3:
                        median_expected_mst = 7.7
                        std = approx_std_2([6.27, 9.13])
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)
                    if 3 < gpa_score <= 4:
                        std = approx_std_2([4.70, 27.43])
                        median_expected_mst = 17.1
                        expected_mst = np.clip(
                            np.random.normal(median_expected_mst, std),
                            *interval_mst)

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
                    median_expected_mst = 3.4
                    std = approx_std_2([3.13, 3.78])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 1 < gpa_score <= 2:
                    median_expected_mst = 7.7
                    std = approx_std_2([5.62, 8.74])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 2 < gpa_score <= 3:
                    median_expected_mst = 15.1
                    std = approx_std_2([12.94, 15.87])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 3 < gpa_score <= 4:
                    median_expected_mst = 25.3
                    std = approx_std_2([23.10, 26.51])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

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
                    median_expected_mst = 3.4
                    std = approx_std_2([2.53, 4.27])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

                if 1 < gpa_score <= 2:
                    median_expected_mst = 4.7
                    std = approx_std_2([4.07, 5.39])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

                if 2 < gpa_score <= 3:
                    median_expected_mst = 8.8
                    std = approx_std_2([6.74, 10.77])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

                if 3 < gpa_score <= 4:
                    median_expected_mst = 13.2
                    std = approx_std_2([9.13, 15.64])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)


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
                    median_expected_mst = 3.3
                    std = approx_std_2([2.04, 5.10])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 1 < gpa_score <= 2:
                    median_expected_mst = 7.3
                    std = approx_std_2([3.73, 10.91])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 2 < gpa_score <= 3:
                    median_expected_mst = 11.3
                    std = approx_std_2([8.80, 14.80])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 3 < gpa_score <= 4:
                    median_expected_mst = 14.8
                    std = approx_std_2([9.73, 19.79])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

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
                    median_expected_mst = 3.1
                    std = approx_std_2([2.73, 4.57])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 1 < gpa_score <= 2:
                    median_expected_mst = 4.4
                    std = approx_std_2([3.37, 6.53])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 2 < gpa_score <= 3:
                    median_expected_mst = 6.9
                    std = approx_std_2([4.86, 11.63])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)
                if 3 < gpa_score <= 4:
                    median_expected_mst = 13.5
                    std = approx_std_2([9.76, 27.12])
                    expected_mst = np.clip(
                        np.random.normal(median_expected_mst, std),
                        *interval_mst)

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
                        median_expected_mst = 7
                        values = [2, 15]
                    elif gpa_score <= 2:
                        median_expected_mst = 13
                        values = [5, 24]
                    elif gpa_score <= 3:
                        values = [11, 53]
                        median_expected_mst = 25
                    elif gpa_score <= 4:
                        values = [25, 75]
                        median_expected_mst = 46
                else:
                    if gpa_score <= 1:
                        values = [2, 10]
                        median_expected_mst = 5
                    elif gpa_score <= 2:
                        values = [4, 21]
                        median_expected_mst = 10
                    elif gpa_score <= 3:
                        values = [7, 29]
                        median_expected_mst = 13
                    elif gpa_score <= 4:
                        # expected_mst = np.clip(np.random.normal(median_mst, 0.5), *interval_mst)
                        expected_mst = np.nan
                        values = [np.nan, np.nan]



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
                    median_expected_mst = 6
                    values = [2, 12]
                if 1 < gpa_score <= 2:
                    median_expected_mst = 13
                    values = [6, 27]
                if 2 < gpa_score <= 3:
                    median_expected_mst = 24
                    values = [11, 47]
                if 3 < gpa_score <= 4:
                    median_expected_mst = 36
                    values = [18, 78]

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
                    median_expected_mst = 5
                    values = [2, 11]
                if 1 < gpa_score <= 2:
                    median_expected_mst = 8
                    values = [4, 18]
                if 2 < gpa_score <= 3:
                    median_expected_mst = 16
                    values = [8, 49]
                if 3 < gpa_score <= 4:
                    median_expected_mst = 34
                    values = [15, 60]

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
                    median_expected_mst = 4
                    values = [2, 8]
                if 1 < gpa_score <= 2:
                    median_expected_mst = 12
                    values = [4, 25]
                if 2 < gpa_score <= 3:
                    values = [8, 36]
                    median_expected_mst = 17
                if 3 < gpa_score <= 4:
                    median_expected_mst = 35
                    values = [13, 61]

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
                    values = [2, 8]
                    median_expected_mst = 3
                if 1 < gpa_score <= 2:
                    values = [3, 17]
                    median_expected_mst = 7
                if 2 < gpa_score <= 3:
                    values = [4, 21]
                    median_expected_mst = 11
                if 3 < gpa_score <= 4:
                    # or the desired interval for this GPA score
                    values = [9, 30]
                    median_expected_mst = 17

        if flag == 0:
            # for now, we just do not predict MST or DS-GPA for other patients
            gpa_score = np.nan
            expected_mst = np.nan
        else:
            if median_expected_mst != None:
                # expected_mst = generate_random_number(values[0], median_expected_mst, values[1])
                expected_mst = np.clip(
                        np.random.normal(median_expected_mst, 1),
                        *interval_mst)

    return gpa_score, expected_mst
