import os
import datetime

import pandas as pd
import numpy as np


# Function to generate experimental metadata
def generate_experimental_data_AE():
    np.random.seed(42)
    # Parameters for the serious adverse events (SAE) Gaussian distribution
    mean_sae = 1
    std_sae = 0.5
    # Parameters for the second adverse events (AE) Gaussian distribution
    mean_ae = 14.0
    std_ae = 3
    # Number of data points to generate
    num_points = 200

    # Generate random data for the two curves
    SAE = np.round(abs(np.random.normal(loc=mean_sae, scale=std_sae, size=num_points)))
    AE = np.round(np.random.normal(loc=mean_ae, scale=std_ae, size=num_points))

    return SAE, AE


def generate_experimental_metadata(
        filename,
        nb_patients=200,
        nb_groups=2,
        rando=None,
        nb_tumors=10,
        start_enrollment="01/01/2010",
        time_enrollment=365,
        followup=365,
        ongoing=False,
):
    """
    Simulates data of a clinical data in oncology.
    Generates survival data from initial inclusion of the first patient to the observation date.

    :param filename: name of the file where the data will be stored
    :param nb_patients: number of patients in the clinical trial
    :param nb_groups: number of groups
    :param rando: randomisation frequency list (e.g. [.5, .5] means that patients are equally distributed among the two groups)
    :param nb_tumors: mean number of tumors by patients

    :param start_enrollment: date, format dd/mm/yyyy, of the beginning of recruitment
    :param time_enrollment: enrollment duration in days
    :param followup: followup duration in days
    """
    np.random.seed(42)
    # Format parameters
    if isinstance(start_enrollment, str):
        start_enrollment = datetime.datetime.strptime(start_enrollment, "%d/%m/%Y")

    # Generate metadata DataFrame
    metadata = pd.DataFrame(
        {
            "Patient": ["%03d" % i for i in range(1, nb_patients + 1)],
            "Group": np.random.choice(
                np.arange(0, nb_groups),
                p=[1 / nb_groups] * nb_groups if rando is None else rando,
                size=nb_patients,
            ),
            "Start": start_enrollment
                     + np.array(
                [
                    datetime.timedelta(np.random.randint(time_enrollment))
                    for i in range(nb_patients)
                ]
            ),
            "End": np.array(
                [
                    datetime.timedelta(np.random.randint(time_enrollment))
                    for i in range(nb_patients)
                ]
            ),  # Init
            "Event_date": np.random.gamma(1, 2, size=nb_patients) * followup / 4,  # Init
        })

    # Compute 'End' column values based on 'Group' column
    metadata["End"] = np.array([metadata.loc[i, "Start"] + datetime.timedelta(metadata.loc[i, "Event_date"])
                                for i in range(nb_patients)])

    benefit = 2  # Benefit on time-to-event of drug for group 1
    additional_benefit_lung = 1  # Benefit on time-to-event of drug for lung group
    cancer_types = ["Breast", "Lung", "Kidney", "Oesophagus/cardio", "Melanoma", "Pelvic", "Ovary",
                    "Uterine endocervix", "Pancreas", "Colon", "Cervix", "Rectum", "Other"]

    metadata["Cancer type"] = metadata["Cancer type"] = np.random.choice(cancer_types, size=200)

    metadata["End"] = [metadata["Start"][i] + benefit * (metadata["End"][i] - metadata["Start"][i])
                       if metadata["Group"][i] == 1 else metadata["End"][i] for i in metadata.index]

    metadata['Death date (all)'] = [metadata["End"][0] + 0.1 * (metadata["End"][0] - metadata["Start"][0])
                                    if metadata["Group"][i] == 1 else metadata["End"][0] for i in metadata.index]

    # metadata["End"] = [
    #     metadata["Start"][i] + (benefit_group_1 + additional_benefit_lung) * (metadata["End"][i] - metadata["Start"][i])
    #     if metadata["Group"][i] == 1 and metadata["Cancer type"][i] == "Lung"
    #     else metadata["Start"][i] + benefit_group_1 * (metadata["End"][i] - metadata["Start"][i])
    #     if metadata["Group"][i] == 1
    #     else metadata["End"][i]
    #     for i in metadata.index
    # ]

    # TODO: look at modify the name of group here: 1 -> experimental

    # Adapt the 'Event' based on 'End'
    proportion_censored = 0.1  # Percentage of censored patients
    metadata["Event"] = [
        0
        if np.random.random() < proportion_censored
        else int((metadata.loc[i, "End"] - metadata.loc[i, "Start"]).days < followup)
        for i in range(nb_patients)
    ]

    metadata['Event OS date'] = np.where(metadata['Event'] == 1, metadata["End"], np.datetime64('NaT'))
    # metadata['Event OS date'] = metadata['Event OS date'].replace(0, np.NaN)

    # If ongoing is True, introduce randomness in 'End' and 'Event' columns
    # TODO: look at this part of code plz
    # if ongoing:
    #     max = (metadata['End'] - metadata['Start']).max()
    #     metadata['End'] = [
    #         metadata['End'][i] if np.random.random() / 2 < (metadata['End'][i] - metadata['Start'][i]) / max
    #         else np.nan for i in metadata.index]
    #     metadata.loc[metadata['End'].isna(), 'Event'] = np.nan

    # Generate additional metadata columns randomly
    for m in np.arange(nb_tumors):
        if np.random.random() < 0.6:
            metadata.insert(
                loc=len(metadata.columns),
                value=np.random.randint(0, 2, nb_patients),
                column="Metadata {}".format(m))

        elif np.random.random() < 0.6:
            metadata.insert(
                loc=len(metadata.columns),
                value=np.random.randint(0, np.random.randint(3, 7), nb_patients),
                column="Metadata {}".format(m))
        else:
            metadata.insert(
                loc=len(metadata.columns),
                value=np.random.random(nb_patients) * np.random.randint(0, 10, 1),
                column="Metadata {}".format(m))

    metadata["On study date"] = metadata["Start"]
    metadata["Age"] = np.random.randint(20, 100, 200) * 365
    metadata["On treatment date"] = metadata["Start"]
    metadata["Off treatment date"] = metadata["Start"] + pd.DateOffset(days=np.random.randint(15, 28))

    metadata["Off study date"] = metadata["Start"] + pd.to_timedelta(np.random.randint(45, 350, size=len(metadata)), unit='days')
    num_rows = len(metadata)
    num_nulls = int(num_rows * 0.95)
    random_indices = np.random.choice(metadata.index, size=num_nulls, replace=False)
    metadata.loc[random_indices, "Off study date"] = pd.NaT
    metadata["End"] = np.where(metadata["Off study date"].isna(),metadata["End"], metadata["Off study date"])

    metadata["Study exit date"] = metadata["End"]
    metadata["Group"] = metadata["Group"].replace({0: "Control", 1: "Experimental"})
    metadata["SAE"], metadata["AE"] = generate_experimental_data_AE()
    metadata["Time between end of injection and start of MRI (W0_1h)"] = np.NaN
    metadata.loc[
        metadata["Group"] == "Experimental", "Time between end of injection and start of MRI (W0_1h)"] = np.round(
        abs(np.random.normal(loc=60, scale=45, size=len(metadata.loc[metadata["Group"] == "Experimental"]))))

    metadata.loc[metadata["Group"] == "Control", "AE"] = \
        metadata.loc[metadata["Group"] == "Control", "AE"]
    metadata.loc[metadata["Group"] == "Control", "SAE"] = \
        metadata.loc[metadata["Group"] == "Control", "SAE"]
    metadata['End of follow-up date'] = metadata['On treatment date'] + pd.DateOffset(months=12)

    # Save metadata to an Excel file
    # metadata.to_excel(filename, index=False)
    # At the end of generate_experimental_metadata, before saving:
    metadata["Complete treatment"] = "Yes"
    metadata["Map"] = "rRECIST"
    # metadata["Start"] = pd.to_datetime(metadata["Start"])
    # metadata["Event OS date"] = pd.to_datetime(metadata["Event OS date"])

    metadata.to_excel(filename, index=False)
    metadata.to_pickle(filename.replace(".xlsx", ".pkl"))


# Function to generate experimental data
def generate_experimental_data(metadata_file, data_folder=None, nb_param=1, visit_times=np.arange(30, 365, 30),
                               dist_lesions=(9, 4)):
    if data_folder is None:
        data_folder = os.path.dirname(metadata_file)
    if not os.path.exists(data_folder):
        os.makedirs(data_folder)

    all_data_list = []
    # Read metadata from Excel file
    metadata = pd.read_excel(metadata_file)
    metadata["End"] = metadata["End"].fillna(datetime.datetime.now())

    # Generate experimental data for each patient
    time_diff = datetime.timedelta(days=1)
    for pat in metadata.index:
        nb_lesions = 1 + abs(round(np.random.normal(dist_lesions[0], dist_lesions[1])))
        time = np.array([0] * nb_lesions)
        session = np.array(["Baseline"] * nb_lesions)
        lesion = np.array(["L{}".format(i) for i in np.arange(nb_lesions)])
        study = np.array([metadata.loc[pat, "Start"] + (time[i] * time_diff)
                          for i in range(nb_lesions)])
        data = {}

        for par in np.arange(nb_param) + 1:
            data["Param {}".format(par)] = pd.DataFrame(
                {"Study": study, "Time": time, "Session": session, "VOI": lesion, "Value": np.random.random(nb_lesions),
                 "Unit": ""})

        # Initial volume and evolution according to a basic model and depending on group
        growth = abs(np.random.normal(5e-4, 1e-3))
        D_rt = 30

        # Radioresistance is based on the survival to be coherent with tumor size evolution
        survival = (metadata.loc[pat, "End"] - metadata.loc[pat, "Start"]).days / (
                metadata["End"] - metadata["Start"]).median().days
        alpha = 0.5 / D_rt

        volume = abs(np.random.normal(10, 4, nb_lesions))
        v0 = volume.copy()

        if metadata.loc[pat, 'Group'] != 'Control':
            D_rt = max(D_rt, D_rt * survival)

        D_eff = D_rt * (1 + np.array(
            [data[list(data.keys())[par - 1]]["Value"].values for par in np.arange(nb_param) + 1]).sum(axis=0))

        alpha_eff = np.random.normal(alpha, alpha / 6)

        for i, ses in enumerate(visit_times):
            if ses < (metadata.loc[pat]["End"] - metadata.loc[pat]["Start"]).days:
                if np.random.random() > 0.02:
                    session = np.append(session, np.array(["M{}".format(i + 1)] * nb_lesions))
                    time = np.append(time, np.array([ses] * nb_lesions))
                    lesion = np.append(lesion, np.array(["L{}".format(i) for i in np.arange(nb_lesions)]))
                    volume = np.append(volume, v0 * np.exp(growth * ses) * np.exp(- alpha_eff * D_eff))

        study = np.array([((metadata.loc[pat, "Start"] + (time[i] * time_diff)) if i > 0 else (
                metadata.loc[pat, "Start"] + (time[i] * datetime.timedelta(hours=1)))) for i in range(len(time))])
        data["Volume"] = pd.DataFrame(
            {"Study": study, "Time": time, "Session": session, "VOI": lesion, "Value": volume, "Unit": "mm", })

        a = np.random.normal(0.8, 0.2)
        b = np.random.normal(-0.2, 0.15)
        error = np.random.normal(10, 5)
        concentration = np.NaN
        time_injection = []
        if metadata.loc[pat, "Group"] == 'Experimental':
            for i, ses in enumerate(session):
                if ses == "W0_1h":
                    time = metadata.loc[pat, "Time between end of injection and start of MRI (W0_1h)"]
                    time_injection.append(time)
                else:
                    time_injection.append(0)

            concentration = volume ** 2 * a + b * np.array(time_injection) + error + 50

        data_vol = data["Volume"]
        data_vol['Map'] = "Volume"
        data_vol['Patient'] = "%03d" % metadata["Patient"][pat]
        data_vol = data_vol.assign(Map="Volume", Min=np.NaN, Max=np.NaN, Mean=np.NaN, Std=np.NaN, Unit=np.NaN)
        # Append data for the current patient to the list
        all_data_list.append(data_vol)

        data["Concentration"] = pd.DataFrame(
            {"Study": study, "Time": time, "Session": session, "Map": "Concentration", "VOI": lesion, "Min": 0,
             "Max": 0, "Mean": concentration, "Std": 0, "Unit": "mm"})

        # Save data to an Excel file
        writer = pd.ExcelWriter(os.path.join(data_folder, "%03d.xlsx" % metadata["Patient"][pat]), engine="openpyxl", )

        for sheet_name, data in data.items():
            data.to_excel(writer, sheet_name=sheet_name, index=False)

        writer.close()
    # all_data = pd.concat(all_data_list, ignore_index=True, axis=0)

    folder = r"..\data\dummy"
    # Save the concatenated data to a pickle file with the 'Patient' column
    # all_data.to_excel(os.path.join(folder, "all_data.xlsx"), index=False)


if __name__ == "__main__":
    # TODO: move this variable in config file
    folder = r".\data\dummy"

    if not os.path.exists(folder):
        os.makedirs(folder)

    # Generate experimental metadata
    generate_experimental_metadata(os.path.join(folder, "metadata.xlsx"))

    # Generate experimental data using the generated metadata
    generate_experimental_data(metadata_file=os.path.join(folder, "metadata.xlsx"),
                               data_folder=os.path.join(folder, "data"), )
