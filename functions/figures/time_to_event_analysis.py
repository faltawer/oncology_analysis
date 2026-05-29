import math
import os
import re
import smtplib
import warnings
from collections import Counter
import datetime
from itertools import product
# import rpy2.robjects as ro
# from rpy2.robjects import pandas2ri
from lifelines import CoxPHFitter

from scipy.stats import chi2

from numpy.linalg import inv

import numpy as np
import openpyxl
import pandas as pd
from joblib import delayed, Parallel
from lifelines import CoxPHFitter, KaplanMeierFitter, WeibullAFTFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import logrank_test, proportional_hazard_test
from matplotlib import pyplot as plt
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

from zepid import RiskRatio
from zepid.graphics import EffectMeasurePlot

from clinlib.displaying import Figure
from functions.utils.forest_plot import EffectMeasurePlot as EffectMeasurePlot2
from functions.utils.statistical_analysis import correlation_matrix
from functions.utils.utils import (visit_to_time, get_timetoevent_data, cutoff_in_data, cutoff_in_metadata,
                                   get_time_until_response, merge_options, fill_missing_data, safe_get_index)
from lifelines.exceptions import ConvergenceWarning

warnings.filterwarnings("ignore",
                        message="Column Group have very low variance when conditioned on death event present or not.*")
warnings.filterwarnings("ignore", category=ConvergenceWarning)


def swimmer_plot_quality(database, groupby=None, followup_time_split=6, col_groups=None, expected=False,
                         list_patient={},
                         options={},
                         **kwargs):
    """Create a swimmer Plot
    groupby = groupby a column
    col_groups = Column to choose. To be used if you want another group than "Group". 'Need to change group
     in ini file/kwargs groups too'
    """

    days_delta = 14  # days to add to the IRMS range (delta)
    MONTHLY_AVG_DAYS = 365 / 12
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    followup_time_split = round(followup_time_split, 1)
    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date).dropna(how="all")
    if col_groups in metadata.columns:
        if groups is None:
            groups = metadata[col_groups].unique()
    else:
        col_groups = "Group"
        groups = [group for group in groups if group in metadata[col_groups].unique()]

    mt = ["Patient", col_groups, "Start", "End", "Event", "Off study date", "Study exit date"]
    if ("Expected" in metadata.columns) & expected:
        mt.append("Expected")
    else:
        expected = False

    if (groupby in metadata.columns) & (groupby not in mt):
        mt.append(groupby)

    df = metadata[mt].copy()
    df = df[df[col_groups].isin(groups)]

    # Calculating time intervals and handling missing values
    df['Start'] = pd.to_datetime(df['Start'])  # Ensure it's a datetime array
    now = pd.Timestamp(datetime.datetime.now())  # Convert the current datetime to pd.Timestamp
    df["End_of_study_theorical"] = (now - df['Start']).dt.days / MONTHLY_AVG_DAYS

    df['follow_up_cat'] = np.where(df["End_of_study_theorical"] > followup_time_split,
                                   f">{followup_time_split}-Month", f"<{followup_time_split}-Month", )
    # df['follow_up_cat'] = np.where(censored, False, df['follow_up_cat'])
    df['follow_up_cat'] = np.where(~df['Study exit date'].isna(), f">{followup_time_split}-Month",
                                   df['follow_up_cat'])
    df['follow_up_cat'] = np.where(df['Event'] == 1, f">{followup_time_split}-Month", df['follow_up_cat'])

    groupby = 'follow_up_cat'
    df["End"] = df["End"].fillna(pd.to_datetime(cutoff_date, dayfirst=True))
    df["Time"] = (df["End"] - df["Start"]).dt.days / MONTHLY_AVG_DAYS

    df[df["Time"] < 0] = np.nan
    df = df[~(df["Time"].isna())]

    # Handling default values and setting up plotting parameters
    if groups is None:
        groups = sorted(list(df[col_groups].dropna().unique()))

    if followup_time is None:
        followup_time = df["Time"].max()
    else:
        df.loc[df["Time"] > followup_time, "Event"] = 0
        df.loc[df["Time"] > followup_time, "Time"] = followup_time

    # Sorting data for plotting
    if groupby in df.columns:
        df[groupby] = df[groupby].fillna('no data')
        df_mapping = (pd.DataFrame({groupby: list(
            pd.DataFrame(sorted(df[groupby], key=Counter(df[groupby]).get))[0].unique())}).reset_index().set_index(
            groupby))
        df["mapping"] = df[groupby].map(df_mapping["index"])
        df = df.sort_values(["mapping", "Time"], ascending=False).reset_index(drop=True)
    else:
        df = df.sort_values(["Time"], ascending=False).reset_index(drop=True)
    barWidth = 0.45

    if list_patient.get('list_patient', None) is not None:
        df = df.sort_values(by="Patient", key=lambda x: x.map(
            {p: i for i, p in enumerate(list_patient['list_patient'])})).reset_index(drop=True)
        # Initializing the plotting figure
        figure = Figure(1)
        figure.set_figsize((1.5, 4.5 * (len(metadata) / 94)))
        ax = figure.get_axes()[0, 0]
        colors = figure.get_colors(list_colors)
        r2 = list_patient['r2']
        v = list_patient['v']
        if expected:
            df.loc[df["Expected"] > followup_time, "Expected"] = followup_time
            y1 = df["Expected"][v]
        else:
            y1 = [np.nan] * v.sum()
    else:
        # Initializing the plotting figure
        figure = Figure(1)
        figure.set_figsize((1.6, len(df) * 4.5 / 100))
        ax = figure.get_axes()[0, 0]
        colors = figure.get_colors(list_colors)

        # All the patients without event
        v = ~df["Time"].isna()
        if expected:
            df.loc[df["Expected"] > followup_time, "Expected"] = followup_time
            y1 = df["Expected"][v]
        else:
            y1 = [np.nan] * v.sum()

        r2 = np.arange(len(y1))

        r1 = np.array([x - barWidth / 4 for x in r2])
        r2 = np.array([x + barWidth / 2 for x in r2])

    y2 = df["Time"][v]
    patient_ids = df["Patient"][v]
    time_follow_up = df["End_of_study_theorical"]

    # Add extra space (for the legend)
    if len(df) < 10:
        ax.text(1, len(df) + 2, " ")

    if groupby in df.columns:
        jumps = list(Counter(df[groupby].dropna()).values())
        jumps.reverse()
        jumps = np.array(jumps).cumsum()
        for i, jump in enumerate(jumps[:-1]):
            r1[-(jump):] = r1[-(jump):] + 1
            r2[-(jump):] = r2[-(jump):] + 1

    # TODO CHANGE THE EVENT DATA WITH 0/1
    censored = df['Off study date'][v].isna()
    study_exit = ~df['Study exit date'][v].isna()
    # else:
    #     censored = df["Event"][v].isna()
    event = df["Event"][v] == 1
    ax.barh(r2, time_follow_up, height=barWidth, color='grey', alpha=0.10,
            label="Theorical without no event")

    # Plotting for each group
    for g, group in enumerate(groups):
        v_group = np.array([df[col_groups][p] == group for p in df[v].index])

        if expected:
            idx = v_group & ~censored
            idx[~event & (y2 < 0.95 * followup_time)] = False  # Patients that complete at least 95% of follow-up period
            mst = np.nanmedian(y2[idx] - y1[idx])

            ax.barh(r2[v_group], y2[v_group], height=barWidth, color=colors[g], alpha=0.65,
                    label="{} patient survival\n(compared to expected: {:+.1f} months; n={})"
                          "".format(group, mst, idx.sum()), )
        else:
            ax.barh(r2[v_group], y2[v_group], height=barWidth, color=colors[g], alpha=0.65,
                    label="{} patient survival".format(group))

        ax.plot(y2[v_group & censored], r2[v_group & censored], "_", color="black")
        ax.plot(y2[v_group & censored] + followup_time * 0.01, r2[v_group & censored], ">", color="black")
        # Get the x and y coordinates for the 'S' markers
        x_coordinates = y2[v_group & study_exit]
        y_coordinates = r2[v_group & study_exit]

        # Add the 'S' markers using the text function
        for x, y in zip(x_coordinates, y_coordinates):
            ax.text(x, y, "|", color="black", fontweight="bold", ha="center", va="center")

    if expected:
        ax.barh(r1, y1, height=barWidth / 2, color="gray", alpha=0.5, label="Expected survival (if available)")

    if not 'skip_data' in database.resources.keys():
        patients_data = database.get_patients_data(population=population)
    else:
        patients_data = pd.DataFrame()

    # Precompute common data

    df_patient_indices = {patient_id: r2[df[df['Patient'] == patient_id].index] for patient_id in patient_ids}
    metadata_patient_start = metadata.set_index('Patient')['Start']
    count = {key: value for x in groups for key, value in [(f'{x} Response', 0), (f'{x} Patients', 0)]}

    def process_patient(patient):
        patient_id = patient
        y_pos = df_patient_indices[patient_id]

        if visits is not None:
            flwt = visits.copy()

        patient_start = df[df['Patient'] == patient]['Start'].iloc[0]
        response = patients_data[(patients_data['Map'] == criteria) & (patients_data['Patient'] == patient_id)]
        response = response[response['Session'].isin(visits)]

        if not response.empty:
            response["Time"] = response["Time"] / (MONTHLY_AVG_DAYS)
            response = response.set_index('Session')

        if not "RANO" in criteria:
            volume = cutoff_in_data(
                patients_data[(patients_data['Map'] == metric) & (patients_data['Patient'] == patient_id)], cutoff_date)
            if not response.empty and not volume.empty:
                baseline_study = volume.loc[volume["Session"] == "Baseline", "Study"].iloc[0]
                start_time = metadata_patient_start.loc[patient_id]
                dt = (start_time - baseline_study).total_seconds() / (3600 * 24 * (MONTHLY_AVG_DAYS))
                response["Time"] = response["Time"] - dt

        resp_list = ['PR', 'CR', 'PD', 'PsPD', 'SD']
        if not response.empty:
            response_sorted = response.sort_values('Time')
            previous_resp = "SD"
            prev_t = None
            missing_data = False

            for idx, (s, row) in enumerate(response_sorted.iterrows()):
                resp = row["Response"]
                t = row["Time"]
                if pd.isna(t):
                    t = visit_to_time(s, "months")

                flag_in = visits is None or s in flwt

                if flag_in:
                    if visits is not None and s in flwt:
                        flwt.remove(s)

                    if resp in resp_list:
                        ax.plot(t, y_pos, "o", color="black", markersize=3)

                    if s == visits[idx] and missing_data:
                        if resp in resp_list and previous_resp in resp_list:
                            ax.plot([0, t], [y_pos, y_pos], color="black", markersize=5)
                            ax.plot([prev_t, t], [y_pos, y_pos], color="black", markersize=5)

                        if visits[idx] == visits[1]:
                            count[f'{response["Group"].iloc[0]} Patients'] += 1

                    else:
                        missing_data = True

                    count[f'{response["Group"].iloc[0]} Response'] += 1

                    time_theorical_irm = visit_to_time(s)
                    if time_theorical_irm is not None:
                        if (time_theorical_irm + days_delta) > row[
                            'Time'] * MONTHLY_AVG_DAYS > (time_theorical_irm - days_delta):
                            pass
                        else:
                            ax.plot(t, y_pos, "s", color="red", markersize=10)

                    if "RANO" == criteria:
                        if row[['T1 gadolinium enhancing disease', 'Flair response', 'Corticosteroids',
                                'New lesion']].isna().any():
                            ax.plot(t, y_pos, "*", color="black", markersize=12)
                        if pd.isna(row['Clinical status']):
                            ax.plot(t, y_pos, "s", color="blue", markersize=5)

                    if pd.isna(t):
                        ax.plot(visit_to_time(s, 'months'), y_pos, "o", color="green", markersize=5)

                    previous_resp = resp
                    prev_t = t

        if visits is not None and flwt:
            tt = np.array([x for x in visit_to_time(flwt, "months") if
                           (x <= y2[patient_ids[patient_ids == patient].index[0]]) & (x > 0)])
            ax.scatter(tt, [y_pos] * len(tt), color="black", marker="$?$", zorder=20)

        if df.loc[df['Patient'] == patient_id, 'Event'].values[0] == 1:
            ax.plot(df[df['Patient'] == patient_id]['Time'].values, y_pos, "x", color="black", markersize=5)

    # Apply the function to each patient
    if not patients_data.empty:
        _ = list(map(process_patient, patient_ids))
    # Plotting additional information, legends, and labels
    # if groupby in df.columns:
    c = 0
    jumps = list(Counter(df[groupby].dropna()).values())
    group_sizes = df.groupby(groupby).size().to_dict()
    for i, jump in enumerate(jumps):
        group_value = df[groupby].unique()[i]
        ax.plot([-0.2, -0.2], [c - 0.1, c + jump - 0.5], color="black")
        plt.text(-0.85, c + 0.4, f"{group_value} (n={group_sizes[group_value]})", rotation=90, fontsize="16", )
        c += jump + 1

    ax.plot(np.nan, np.nan, ">", color="black", label="Patient in follow-up")
    ax.plot(np.nan, np.nan, color="gray", label="All IRMS are present in the study")
    ax.plot(np.nan, np.nan, "s", color="red", markersize=10,
            label=f'IRMS are not done withing delta of {days_delta} days')
    ax.plot(np.nan, np.nan, "o", color="green", markersize=10,
            label=f'No "time" in the data')
    if criteria == "RANO":
        ax.plot(np.nan, np.nan, "s", color="blue", markersize=10,
                label=f'RANO: No clinical status')
        ax.plot(np.nan, np.nan, "*", color="black", markersize=10,
                label=f'RANO: No data to calculate it')
    ax.plot(np.nan, np.nan, "o", color="black",
            label="Responses")
    ax.scatter(np.nan, np.nan, color="black", marker="$?$", label="Missing follow-up visit")
    ax.plot(np.nan, np.nan, "|", color="black", label="Study exit", markersize=10)
    ax.plot(np.nan, np.nan, "x", color="black", label="Death", markersize=5)

    # Adjusting x and y-axis ticks and labels
    if visits is not None:
        ax.set_xticks([0] + list(np.array(visit_to_time(visits, "months"))))
        ax.set_xticklabels(["{:g}\n({})".format(round(a, 1), b) for a, b in
                            zip([0] + list(np.array(visit_to_time(visits, "months"))), ["Baseline"] + visits, )])

    ax.set_yticks(r2)
    ax.set_yticklabels(list(df["Patient"][v].values))

    # Adding axis labels and adjusting plot limits
    ax.set_xlabel("Time (months) / Follow-up visit")
    ax.set_ylabel(f"Patients (n = {v.sum()})")
    result = ''.join(f"{key}:{value}\n" for key, value in count.items())
    ax.plot(np.nan, np.nan, "s", color="black", label=result, markersize=5)
    ax.set_xlim([ax.get_xlim()[0] - 0.2, followup_time + 0.2])
    ax.set_ylim([r2[0] - 2 * barWidth, r2[-1] + 2 * barWidth])

    figure.config()
    plt.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))
    ax.grid(True, which="major", axis="x", linestyle="--")
    ax.grid(False, axis="y")

    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"Swimmer_plot.png"))
        figure.save(os.path.join(database.folders["figures"], f"Swimmer_plot.svg"))

    return figure


def swimmer_plot(database, groupby=None, col_groups=None, expected=False, list_patient={}, options={}, **kwargs):
    """Create a swimmer Plot
    groupby = groupby a column
    col_groups = Column to choose. To be used if you want another group than "Group". 'Need to change group
     in ini file/kwargs groups too'
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    MONTHLY_AVG_DAYS = 365 / 12
    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date).dropna(how="all")
    if col_groups in metadata.columns:
        if groups is None:
            groups = metadata[col_groups].unique()
    else:
        col_groups = "Group"
        groups = [group for group in groups if group in metadata[col_groups].unique()]

    mt = ["Patient", col_groups, "Start", "End", "Event", "Off study date", "Study exit date"]
    if ("Expected" in metadata.columns) & expected:
        mt.append("Expected")
    else:
        expected = False
    if (groupby in metadata.columns) & (groupby not in mt):
        mt.append(groupby)

    df = metadata[mt].copy()
    df = df[df[col_groups].isin(groups)]

    # Calculating time intervals and handling missing values
    df["End"] = df["End"].fillna(pd.to_datetime(cutoff_date, dayfirst=True))
    df["Time"] = (df["End"] - df["Start"]).dt.days / (MONTHLY_AVG_DAYS)

    df[df["Time"] < 0] = np.nan
    df = df[~(df["Time"].isna())]

    # Handling default values and setting up plotting parameters
    if groups is None:
        groups = sorted(list(df[col_groups].dropna().unique()))

    if followup_time is None:
        followup_time = df["Time"].max()
    else:
        df.loc[df["Time"] > followup_time, "Event"] = 0
        df.loc[df["Time"] > followup_time, "Time"] = followup_time

    # # Initializing the plotting figure
    # figure = Figure(1)
    # figure.set_figsize((1.6, len(df) * 4 / 100))
    # ax = figure.get_axes()[0, 0]
    # colors = figure.get_colors(list_colors)

    # Sorting data for plotting
    if groupby in df.columns:
        df[groupby] = df[groupby].fillna('no data')
        df_mapping = (pd.DataFrame({groupby: list(
            pd.DataFrame(sorted(df[groupby], key=Counter(df[groupby]).get))[0].unique())}).reset_index().set_index(
            groupby))
        df["mapping"] = df[groupby].map(df_mapping["index"])
        df = df.sort_values(["mapping", "Time"], ascending=False).reset_index(drop=True)
    else:
        df = df.sort_values(["Time"], ascending=False).reset_index(drop=True)
    barWidth = 0.45

    if list_patient.get('list_patient', None) is not None:
        df = df.sort_values(by="Patient", key=lambda x: x.map(
            {p: i for i, p in enumerate(list_patient['list_patient'])})).reset_index(drop=True)
        # Initializing the plotting figure
        figure = Figure(1)
        figure.set_figsize((1.5, 4.5 * (len(metadata) / 94)))
        ax = figure.get_axes()[0, 0]
        colors = figure.get_colors(list_colors)
        r2 = list_patient['r2']
        v = list_patient['v']
        if expected:
            df.loc[df["Expected"] > followup_time, "Expected"] = followup_time
            y1 = df["Expected"][v]
        else:
            y1 = [np.nan] * v.sum()
    else:
        # Initializing the plotting figure
        figure = Figure(1)
        figure.set_figsize((1.6, len(df) * 4.5 / 100))
        ax = figure.get_axes()[0, 0]
        colors = figure.get_colors(list_colors)

        # All the patients without event
        v = ~df["Time"].isna()
        if expected:
            df.loc[df["Expected"] > followup_time, "Expected"] = followup_time
            y1 = df["Expected"][v]
        else:
            y1 = [np.nan] * v.sum()

        r2 = np.arange(len(y1))

        r1 = np.array([x - barWidth / 4 for x in r2])
        r2 = np.array([x + barWidth / 2 for x in r2])

    y2 = df["Time"][v]
    patient_ids = df["Patient"][v]

    # Add extra space (for the legend)
    if len(df) < 10:
        ax.text(1, len(df) + 2, " ")

    if groupby in df.columns:
        jumps = list(Counter(df[groupby].dropna()).values())
        jumps.reverse()
        jumps = np.array(jumps).cumsum()
        for i, jump in enumerate(jumps[:-1]):
            r1[-(jump):] = r1[-(jump):] + 1
            r2[-(jump):] = r2[-(jump):] + 1

    # TODO CHANGE THE EVENT DATA WITH 0/1
    censored = df['Off study date'][v].isna()
    study_exit = ~df['Study exit date'][v].isna()
    # else:
    #     censored = df["Event"][v].isna()
    event = df["Event"][v] == 1

    # Plotting for each group
    for g, group in enumerate(groups):
        v_group = np.array([df[col_groups][p] == group for p in df[v].index])

        if expected:
            idx = v_group & ~censored
            idx[~event & (y2 < 0.95 * followup_time)] = False  # Patients that complete at least 95% of follow-up period
            mst = np.nanmedian(y2[idx] - y1[idx])

            ax.barh(r2[v_group], y2[v_group], height=barWidth, color=colors[g], alpha=0.65,
                    label="{} patient survival\n(compared to expected: {:+.1f} months; n={})"
                          "".format(group, mst, idx.sum()), )
        else:
            ax.barh(r2[v_group], y2[v_group], height=barWidth, color=colors[g], alpha=0.65,
                    label="{} patient survival".format(group))

        ax.plot(y2[v_group & censored], r2[v_group & censored], "_", color="black")
        ax.plot(y2[v_group & censored] + followup_time * 0.01, r2[v_group & censored], ">", color="black")
        # Get the x and y coordinates for the 'S' markers
        x_coordinates = y2[v_group & study_exit]
        y_coordinates = r2[v_group & study_exit]

        # Add the 'S' markers using the text function
        for x, y in zip(x_coordinates, y_coordinates):
            ax.text(x, y, "|", color="black", fontweight="bold", ha="center", va="center")

    if expected:
        ax.barh(r1, y1, height=barWidth / 2, color="gray", alpha=0.5, label="Expected survival (if available)")

    if not 'skip_data' in database.resources.keys():
        patients_data = database.get_patients_data(population=population)
    else:
        patients_data = pd.DataFrame()

    # Precompute common data

    df_patient_indices = {patient_id: r2[df[df['Patient'] == patient_id].index] for patient_id in patient_ids}
    metadata_patient_start = metadata.set_index('Patient')['Start']

    def process_patient(patient):
        patient_id = patient
        y_pos = df_patient_indices[patient_id]

        if visits is not None:
            flwt = visits.copy()

        response = patients_data[(patients_data['Map'] == criteria) & (patients_data['Patient'] == patient_id)]
        if not response.empty:
            response["Time"] = response["Time"] / (MONTHLY_AVG_DAYS)
            response = response.set_index('Session')

        if not "RANO" in criteria:
            volume = cutoff_in_data(
                patients_data[(patients_data['Map'] == metric) & (patients_data['Patient'] == patient_id)], cutoff_date)
            if not response.empty and not volume.empty:
                baseline_study = volume.loc[volume["Session"] == "Baseline", "Study"].iloc[0]
                start_time = metadata_patient_start.loc[patient_id]
                dt = (start_time - baseline_study).total_seconds() / (3600 * 24 * (MONTHLY_AVG_DAYS))
                response["Time"] = response["Time"] - dt
        # else:
        #     baseline_reference = response["Time"].min()  # Adjust as per your data needs
        #     response["Time"] = response["Time"] - baseline_reference

        if not response.empty:
            response_sorted = response.sort_values('Time')
            previous_resp = ""
            prev_t = None

            for s, row in response_sorted.iterrows():
                resp = row["Response"]
                t = row["Time"]
                if pd.isna(t):
                    t = visit_to_time(s)
                flag_in = visits is None or s in flwt

                if flag_in:
                    if visits is not None and s in flwt:
                        flwt.remove(s)

                    if resp == "PR":
                        ax.plot(t, y_pos, ".", color="green")
                    elif resp == "CR":
                        ax.plot(t, y_pos, "h", color="green")
                    elif resp == "PD":
                        ax.plot(t, y_pos, "*", color="red", markersize=5)
                    elif resp == "PsPD":
                        ax.plot(t, y_pos, "*", color="red", markersize=2)

                    if ((resp == "PR") | (resp == "CR")) & ((previous_resp == "PR") | (previous_resp == "CR")):
                        ax.plot([prev_t, t], [y_pos, y_pos], color="green")
                    if ((resp == "PD") | (resp == "PsPD")) & ((previous_resp == "PD") | (previous_resp == "PsPD")):
                        ax.plot([prev_t, t], [y_pos, y_pos], color="red")

                    previous_resp = resp
                    prev_t = t

        if visits is not None and flwt:
            tt = np.array([x for x in visit_to_time(flwt, "months") if
                           (x <= y2[patient_ids[patient_ids == patient].index[0]]) & (x > 0)])
            ax.scatter(tt, [y_pos] * len(tt), color="black", marker="$?$", zorder=20)

        if df.loc[df['Patient'] == patient_id, 'Event'].values[0] == 1:
            ax.plot(df[df['Patient'] == patient_id]['Time'].values, y_pos, "x", color="black", markersize=5)

    # Apply the function to each patient
    if not patients_data.empty:
        _ = list(map(process_patient, patient_ids))
    # Plotting additional information, legends, and labels
    if groupby in metadata.columns:
        c = 0
        jumps = list(Counter(df[groupby].dropna()).values())
        for i, jump in enumerate(jumps):
            ax.plot([-0.2, -0.2], [c - 0.1, c + jump - 0.5], color="black")
            plt.text(-0.85, c + 0.4, f"{df[groupby].unique()[i]}", rotation=90, fontsize="16", )
            c += jump + 1

    # plt.subplots_adjust(left=0.2)
    ax.plot(np.nan, np.nan, ">", color="black", label="Patient in follow-up")
    ax.plot(np.nan, np.nan, ".", color="green", label="Partial Response (PR)")
    ax.plot(np.nan, np.nan, "h", color="green", label="Complete Response (CR)")
    ax.plot(np.nan, np.nan, "*", color="red", label="Pseudo-Progressive Disease (PsPD)", markersize=2)
    ax.plot(np.nan, np.nan, "*", color="red", label="Progressive Disease (PD)", markersize=5)
    ax.plot(np.nan, np.nan, color="gray", label="Durable response or progression")
    ax.scatter(np.nan, np.nan, color="white",
               label="Absence of response or progression\ncorresponds to a stabilization", )
    ax.scatter(np.nan, np.nan, color="black", marker="$?$", label="Missing follow-up visit")
    ax.plot(np.nan, np.nan, "|", color="black", label="Study exit", markersize=10)
    ax.plot(np.nan, np.nan, "x", color="black", label="Death", markersize=5)

    # Adjusting x and y-axis ticks and labels
    if visits is not None:
        ax.set_xticks([0] + list(np.array(visit_to_time(visits, "months"))))
        ax.set_xticklabels(["{:g}\n({})".format(round(a, 1), b) for a, b in
                            zip([0] + list(np.array(visit_to_time(visits, "months"))), ["Baseline"] + visits, )])

    ax.set_yticks(r2)
    ax.set_yticklabels(list(df["Patient"][v].values))

    # Adding axis labels and adjusting plot limits
    ax.set_xlabel("Time (months) / Follow-up visit")
    ax.set_ylabel(f"Patients (n = {v.sum()})")
    ax.set_xlim([ax.get_xlim()[0] - 0.2, followup_time + 0.2])
    ax.set_ylim([r2[0] - 2 * barWidth, r2[-1] + 2 * barWidth])

    figure.config()
    plt.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))
    ax.grid(True, which="major", axis="x", linestyle="--")
    ax.grid(False, axis="y")

    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"Swimmer_plot.png"))
        figure.save(os.path.join(database.folders["figures"], f"Swimmer_plot.svg"))

    return figure


def mean_time_response(database, groupby=None, start_end_response="0_PD", expected=False, options={}, **kwargs):
    # TODO REMOVE THIS
    """
    Plot the mean time until PD (Progressive Disease) for two groups.

    Args:
        database (Database): The database containing patient data.
        groupby (str, optional): The column to group patients by. Default is None.
        start_end_response (str) two possibilities "0_PD" or "PR_PR". "0_PD" will be the time from the start to the first PD.
        "PR_PR" will be the first progressive response to the last until a stable or PD.
        expected (bool, optional): Whether to consider the expected follow-up time. Default is False.
        options (dict, optional): Additional options for the plot. Default is an empty dictionary.

    Returns:
        Figure: The generated matplotlib figure.

    Raises:
        ValueError: If there are not exactly two groups in the provided data.

    Note:
        This function requires the database_utils and plotting_utils modules.
    """
    MONTHLY_AVG_DAYS = 365 / 12

    # TODO remake this function shorter/faster
    # Extract options
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    if not start_end_response in ['PR_PR', '0_PD']:
        raise ValueError("start_end_response is not valid, please try '0_PD' or 'PR_PR'")

    # Get metadata and preprocess it
    metadata = cutoff_in_metadata(database.get_metadata(population=population), cutoff_date).dropna(how="all")

    # Columns required for analysis
    mt = ["Patient", "Group", "Start", "End", "Event"]
    if ("Expected" in metadata.columns) & expected:
        mt.append("Expected")
    else:
        expected = False
    if (groupby in metadata.columns) & (groupby not in mt):
        mt.append(groupby)

    # Extract relevant data for analysis
    df = metadata[mt].copy()
    df["End"] = df["End"].fillna(cutoff_date)
    df["Time"] = (df["End"] - df["Start"]).dt.days / (MONTHLY_AVG_DAYS)
    df[df["Time"] < 0] = np.nan
    df = df[~(df["Time"].isna())]

    # If no groups are specified, get all unique groups in the data
    if groups is None:
        groups = sorted(list(df["Group"].dropna().unique()))

    # Check if there are exactly 2 groups
    if len(groups) != 2:
        raise ValueError("More than 2 Groups")

    # If follow-up time is not provided, use the maximum time available
    if followup_time is None:
        followup_time = df["Time"].max()
    else:
        # Set event to 0 for patients with follow-up time greater than specified
        df.loc[df["Time"] > followup_time, "Event"] = 0
        df.loc[df["Time"] > followup_time, "Time"] = followup_time

    # Sort the data based on group and time, if groupby is specified
    if groupby in df.columns:
        df_mapping = pd.DataFrame({groupby: df[groupby].value_counts().index}).reset_index().set_index(groupby)
        df["mapping"] = df[groupby].map(df_mapping["index"])
        df = df.sort_values(["mapping", "Time"], ascending=False).reset_index(drop=True)
    else:
        df = df.sort_values(["Time"], ascending=False).reset_index(drop=True)
    v = ~df["Time"].isna()
    if expected:
        df.loc[df["Expected"] > followup_time, "Expected"] = followup_time
        y1 = df["Expected"][v]
    else:
        y1 = np.full(v.sum(), np.nan)

    patient_ids = df["Patient"][v]

    barWidth = 0.45
    r2 = np.arange(len(y1))
    r1 = np.array([x - barWidth / 4 for x in r2])
    r2 = np.array([x + barWidth / 2 for x in r2])

    patients = database.get_patients(patient_ids)
    responses = database.get_patients_data(population, criteria)
    responses = [patients[p].get_data(criteria) for p, _ in enumerate(r1)]
    # responses = [get_patient_response(metadata, patients[p], criteria, cutoff_date) for p in range(len(r1))]
    time_until_pd_first_values = [get_time_until_response(response, start_end_response) for p, response in
                                  enumerate(responses) if df["Group"][p] == groups[0] and len(response) > 0]
    time_until_pd_second_values = [get_time_until_response(response, start_end_response) for p, response in
                                   enumerate(responses) if df["Group"][p] == groups[1] and len(response) > 0]

    # Plotting
    figure = Figure(1)
    figure.set_figsize((1.5, 1))
    bx = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)

    # bx.plot(np.nan, np.nan, " ", color="green", label="Time beetween Baseline and the first Progressive Disease (PD)") if start_end_response=="0_PD" else bx.plot(np.nan, np.nan, " ", color="green", label="Time between the first Partial Response (PR) to the last PR") 
    bx.set_yticks(r2)
    bx.set_xlabel("Time (months) / Follow-up visit")
    bx.set_ylabel("Group")
    bx.set_xlim([0, max(max(time_until_pd_first_values), max(time_until_pd_second_values)) + 8])
    bx.set_ylim([0, 1])
    label = "with PD" if start_end_response == "0_PD" else "with response"

    time_until_pd_first_without_0 = [value for value in time_until_pd_first_values if not value == 0]
    time_until_pd_second_without_0 = [value for value in time_until_pd_second_values if not value == 0]
    median = np.median(time_until_pd_first_without_0)
    median_2 = np.median(time_until_pd_second_without_0)

    bx.boxplot(
        time_until_pd_first_without_0,
        positions=[barWidth * 2 + 0.1],
        vert=False,
        widths=0.4,
        patch_artist=True,
        boxprops=dict(facecolor=colors[0], alpha=0.65),
        medianprops=dict(color='black'),
        whiskerprops=dict(color='black'),
        capprops=dict(color='black'),
        flierprops=dict(marker='o', markerfacecolor='white', markersize=4, linestyle='none'),
    )

    bx.boxplot(
        time_until_pd_second_without_0,
        positions=[barWidth / 2 + 0.1],
        vert=False,
        widths=0.4,
        patch_artist=True,
        boxprops=dict(facecolor=colors[1], alpha=0.65),
        medianprops=dict(color='black'),
        whiskerprops=dict(color='black'),
        capprops=dict(color='black'),
        flierprops=dict(marker='o', markerfacecolor='white', markersize=4, linestyle='none'),
    )

    bx.text(median, barWidth * 2.5 + 0.1, f'Median: {median:.1f}', ha='center', va='bottom', fontsize=14)
    bx.plot(np.NAN, np.NAN, color=colors[0], label="{} : {} n={}\nTotal n={}".format(
        groups[0], label, len(time_until_pd_first_without_0), len(time_until_pd_first_values)))
    bx.text(median_2, barWidth + 0.1, f'Median: {median_2:.1f}', ha='center', va='bottom', fontsize=14)
    bx.plot(np.NAN, np.NAN, color=colors[1], label="{}: {} n={}\nTotal n={}".format(
        groups[1], label, len(time_until_pd_second_without_0), len(time_until_pd_second_values)))

    bx.set_xlim([-0.1, max(max(time_until_pd_first_without_0),
                           max(time_until_pd_second_without_0)) + 1])  # TODO en fonction du nombre max
    bx.set_ylim([0, 1.5])
    bx.set_xlabel("Time (months)")
    bx.set_yticks([])

    figure.config()
    plt.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))
    bx.grid(True, which="major", axis="x", linestyle="--")
    bx.grid(False, axis="y")

    if start_end_response == "0_PD":
        progression = "PD"
    else:
        progression = "PR"

    if len(population) > 5:
        population = "subpopulation"
    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"mean_time_response_{progression}_{population}.png"))
        figure.save(os.path.join(database.folders["figures"], f"mean_time_response_{progression}_{population}.svg"))

    return figure


def simulate_kaplan_meier(times, duration=12):
    """
    To simulate an exponential survival curve based on the median survival and eventually the confidence interval in
    the list of floats 'times' (length is 1 or 3).
    """

    # Generate the Kaplan-Meier survival curve
    sorted_times = np.arange(0, duration, duration / 2000)
    survival_probabilities = np.exp(-np.log(2) / times[0] * np.array(sorted_times))

    if len(times) > 1:
        min_survival_probabilities = np.exp(-np.log(2) / times[1] * np.array(sorted_times))
        max_survival_probabilities = np.exp(-np.log(2) / times[2] * np.array(sorted_times))

        return sorted_times, survival_probabilities, min_survival_probabilities, max_survival_probabilities

    return sorted_times, survival_probabilities


def kaplan_meier_plot(database, event="OS", groupby=None, synthetic=None, options={}, **kwargs):
    """Create a Kaplan-Meier plot for the given event and groups.

    This function generates a Kaplan-Meier plot for the specified event and groups, with optional subgroup analysis.
    The plot shows the survival probability over time, along with censored patients, confidence intervals, and
    median survival times.

    Args:
        database: The database object containing the data.
        event (str, optional): The event for which to generate the Kaplan-Meier plot. Defaults to "OS".
        groupby (str, optional): The column by which to group the data for subgroup analysis. Defaults to None.
        synthetic (bool, optional): Whether to include synthetic data. Defaults to False.
        options (dict, optional): A dictionary of options for the plot. Defaults to {}.
        **kwargs: Additional keyword arguments to override options.

    Returns:
        figure: The generated Kaplan-Meier plot.
    """

    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    # Get the time-to-event data
    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event=event,
                                            cutoff_date=cutoff_date, population=population, criteria=criteria,
                                            censored=kwargs.get("censored", "cut-off"))
    df_time_to_event_copy = df_time_to_event

    # Filter data based on groups
    if groups is None:
        groups = sorted(list(df_time_to_event["Group"].dropna().unique()))

    df_time_to_event = df_time_to_event[df_time_to_event['Group'].isin(groups)]

    # Check if there are enough groups
    if len(groups) < 2:
        warnings.warn("Only 1 group, required at least 2 groups: ignore figure.")
        return

    # Handle synthetic data
    if synthetic is not None and (synthetic not in df_time_to_event_copy.columns):
        synthetic = False

    # Handle follow-up time
    # ------------------------------------
    if followup_time is None:
        followup_time = df_time_to_event["Event_Time"].max()
    else:
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event"] = 0
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event_Time"] = followup_time

    # TEST to verify the quality of data
    # Convert 'Event_Time' column to numeric type, coerce non-numeric values to NaN
    df_time_to_event['Event_Time'] = pd.to_numeric(df_time_to_event['Event_Time'], errors='coerce')

    # Check for NaN or values outside the range of 0 to follow-up
    invalid_values = df_time_to_event['Event_Time'][
        (df_time_to_event['Event_Time'].isna()) | (df_time_to_event['Event_Time'] < 0) | (
                df_time_to_event['Event_Time'] > followup_time)]

    if not invalid_values.empty:
        print(invalid_values)
        print("Values in 'Event_Time' column could be NaN or between 0 and follow_up.")

    # Check for invalid values in the 'Event' column
    invalid_event_values = df_time_to_event['Event'][~df_time_to_event['Event'].isin([0, 1])]

    if not invalid_event_values.empty:
        print("Error: 'Event' column contains invalid values:")
        print(invalid_event_values)

    # ------------------------------------

    if stat_analysis:
        logrank = logrank_test(
            df_time_to_event["Event_Time"][df_time_to_event["Group"] == groups[0]],
            df_time_to_event["Event_Time"][df_time_to_event["Group"] == groups[1]],
            event_observed_A=df_time_to_event["Event"][df_time_to_event["Group"] == groups[0]],
            event_observed_B=df_time_to_event["Event"][df_time_to_event["Group"] == groups[1]])

    # Initialize figures and axes
    figure = Figure()
    colors = figure.get_colors(list_colors)
    ax = figure.get_axes()[0, 0]
    markers = ["--", "-.", ":", ".", ","]

    ax.plot([0, followup_time * 4], [0.5, 0.5], markers[0], color="black", alpha=0.9,
            label=("Median PFS (mPFS)" if event == "PFS" else "Median survival (mS)"))

    kmf_model = dict()
    kmf_subgroup_model = dict()
    revkmf_model = dict()
    median = {}
    label_synthetic = {}
    for g, group in enumerate(groups):
        v = df_time_to_event["Group"] == group
        kmf_model[group] = KaplanMeierFitter(alpha=0.05)
        kmf_model[group].fit(df_time_to_event["Event_Time"][v], df_time_to_event["Event"][v],
                             label=f"{group} (n={v.sum()})")

        revkmf_model[group] = KaplanMeierFitter(alpha=0.05)
        revkmf_model[group].fit(df_time_to_event["Event_Time"][v], df_time_to_event["Event"][v].replace([0, 1], [1, 0]),
                                label="{} (n={})".format(group, v.sum()))

        last_followup_time = df_time_to_event["Event_Time"][v].max()
        event_display = "mPFS" if event == "PFS" else "mS"
        if kmf_model[group].median_survival_time_ > followup_time:
            x = min(followup_time, last_followup_time)
            lab = f" ≥{x:.1f}"
        else:
            x = kmf_model[group].median_survival_time_
            lab = f"= {x:.1f}"
        leg = f"{group} (n={v.sum()}): {event_display}{lab}\nMedian follow-up time: {revkmf_model[group].median_survival_time_:.1f}"

        # Confidence intervals for the survival function
        ci_survival = revkmf_model[group].confidence_interval_survival_function_



        # Find the time where the survival probability crosses 0.5 in the confidence bounds
        lower_bound_median = safe_get_index(ci_survival.index[ci_survival[f"{group} (n={v.sum()})_lower_0.95"] <= 0.5])
        upper_bound_median = safe_get_index(ci_survival.index[ci_survival[f"{group} (n={v.sum()})_upper_0.95"] <= 0.5])

        if lower_bound_median and upper_bound_median:
            median_survival = f"Median Survival CI: ({lower_bound_median:.1f}-{upper_bound_median:.1f})"
        else:
            median_survival = f"Median Survival CI: (Not applicable)"

        median[group] = lab
        kmf_model[group].plot_survival_function(ax=ax, ci_show=True, show_censors=True,
                                                color=colors[groups.index(group)],
                                                label=leg)
        ax.plot([kmf_model[group].median_survival_time_, kmf_model[group].median_survival_time_],
                [0, 0.5], markers[0], alpha=0.9, color=colors[groups.index(group)])

        show_median_survival = False
        if show_median_survival:
            ci = pd.DataFrame(kmf_model[group].confidence_interval_)
            low_median_survival = f"{ci[ci[ci.columns[0]] < .5].index[0]:.1f}"
            try:
                high_median_survival = f"{ci[ci[ci.columns[1]] < .5].index[0]:.1f}"
            except:
                high_median_survival = f">{ci.index[-1]:.1f}"
            legend_interval = f"{kmf_model[group].median_survival_time_:.1f} ({low_median_survival}-{high_median_survival})"
            ax.plot(np.NaN, np.NaN, markers[0], label=legend_interval)

    month_prediction = kwargs.get("month_prediction")
    if month_prediction is not None:
        confidence_intervals = {}
        confidence_interval_strs = {}
        for group in groups:
            group_data = kmf_model[group]
            index = group_data.confidence_interval_.index.get_loc(month_prediction, method='nearest')
            confidence_intervals[group] = group_data.confidence_interval_.iloc[index]
            confidence_interval_strs[
                group] = f"{confidence_intervals[group][0] * 100:.0f}%-{confidence_intervals[group][1] * 100:.0f}%"

        predict_group0 = round(kmf_model[groups[0]].predict(month_prediction), 2)
        predict_group1 = round(kmf_model[groups[1]].predict(month_prediction), 2)
        ax.axvline(np.nan, color="gray", alpha=0.5, linestyle=markers[0],
                   label=f"{month_prediction:.1f}-Month {event}:\n{groups[0]}: {predict_group0 * 100:.0f}% ({confidence_interval_strs[groups[0]]}) \n{groups[1]}: {predict_group1 * 100:.0f}% ({confidence_interval_strs[groups[1]]})")
        ax.axvline(x=month_prediction, color="gray", linestyle=markers[0],
                   alpha=0.5)  # ax.fill_between([np.nan], [np.nan], color="gray", alpha=0.7, label="Prediction interval")

    ax.fill_between([np.nan], [np.nan], color="gray", alpha=0.7, label="95% confidence interval")
    ax.plot([np.nan], [np.nan], ".", color="k", label="Censored patient")

    df_time_to_event_fit = df_time_to_event[["Group", "Event_Time", "Event"]].replace(groups, np.arange(len(groups)))
    cph = CoxPHFitter()
    cph.fit(df_time_to_event_fit[["Group", "Event_Time", "Event"]], duration_col="Event_Time", event_col="Event")

    # plot the residual
    # cph.check_assumptions(df_time_to_event_fit[["Group", "Event_Time", "Event"]], show_plots=True)
    # plt.show()
    p_value = proportional_hazard_test(fitted_cox_model=cph,
                                       training_df=df_time_to_event_fit[["Group", "Event_Time", "Event"]],

                                       time_transform="km", ).p_value[0]
    hazard_ratio = cph.hazard_ratios_[0]
    ci_low = cph.confidence_intervals_.values[0, 0]
    ci_high = cph.confidence_intervals_.values[0, 1]

    hazard_ratio = '>>10' if hazard_ratio > 10 else f"{hazard_ratio:.2f}"
    if ci_high > 10:
        ci_low_exp = 0
        ci_high_exp = np.inf
    else:
        ci_low_exp = np.exp(ci_low)
        ci_high_exp = np.exp(ci_high)
    if (p_value >= .05):
        # WARNING: We can assume the proportional hazards if p>0.05

        warnings.filterwarnings("ignore",
                                message="Column Group have very low variance when conditioned on death event present or not.*")
        warnings.filterwarnings("ignore",
                                message="Newton-Rhaphson convergence completed successfully but norm(delta) is still high.*")
        if stat_analysis:
            ax.plot(np.nan, np.nan, "-", color="k",
                    label=f"Hazard ratio={hazard_ratio} ({ci_low_exp:.2f}-{ci_high_exp:.2f})\nLog-rank test: p={logrank.p_value:.2f} (n={len(df_time_to_event_fit)})")
            # ax.plot(np.nan, np.nan, "-", color="g",
            #         label=f"Median Survival CI: [{lower_bound_median:.1f}, {upper_bound_median:.1f}]")
        else:
            ax.plot(np.nan, np.nan, "-", color="k",
                    label=f"Hazard ratio= {hazard_ratio} ({ci_low_exp:.2f}-{ci_high_exp:.2f})")

    else:
        # WARNING: We can assume the proportional hazards if p>0.05
        # hazard_ratio = cph.hazard_ratios_[0]
        # ci_low = cph.confidence_intervals_.values[0, 0]
        # ci_high = cph.confidence_intervals_.values[0, 1]
        # # Check if the values are too large
        # if ci_high > 100:
        #     ci_low_exp = 0
        #     ci_high_exp = np.inf
        # else:
        #     ci_low_exp = np.exp(ci_low)
        #     ci_high_exp = np.exp(ci_high)

        warnings.filterwarnings("ignore",
                                message="Column Group have very low variance when conditioned on death event present or not.*")
        warnings.filterwarnings("ignore",
                                message="Newton-Rhaphson convergence completed successfully but norm(delta) is still high.*")
        if stat_analysis:
            ax.plot(np.nan, np.nan, "-", color="k",
                    label=f"Hazard ratio={hazard_ratio} ({ci_low_exp:.2f}-{ci_high_exp:.2f})\nLog-rank test: p={logrank.p_value:.2f} (n={len(df_time_to_event_fit)})")
        else:
            ax.plot(np.nan, np.nan, "-", color="k",
                    label=f"Hazard ratio= {hazard_ratio}* ({ci_low_exp:.2f}-{ci_high_exp:.2f})\n*PH assumption failed (p={p_value:.3f})")
            # ax.plot(np.nan, np.nan, "*", color="k",
            #         label=f"PH assumption failed (p={p_value:.3f})")
    # else:
    #     ax.plot(np.nan, np.nan, "-", color="k", label="Schoenfeld residual test: p={:.2f}".format(
    #         proportional_hazard_test(fitted_cox_model=cph,
    #                                  training_df=df_time_to_event_fit[["Group", "Event_Time", "Event"]],
    #                                  time_transform="km").p_value[0], len(df_time_to_event_fit)))

    for i in np.arange(1, 3 * len(groups), 3):
        if len(ax.lines) > i:
            ax.lines[i].set_marker(".")
            ax.lines[i].set_markeredgewidth(0)
            ax.lines[i].set_markersize(12)
            ax.lines[i].set_alpha(0.5)
    ax.lines[0].set_marker(".")
    ax.lines[0].set_markeredgewidth(0)
    if kwargs.get("theoretical", None) is not None:
        floats = [float(num) for num in re.findall(r"[-+]?\d*\.\d+|\d+", kwargs.get("theoretical", None))]

        if len(floats) > 1:
            times, probabilities, times_min, times_max = simulate_kaplan_meier(floats, duration=followup_time)
            ax.step(times, probabilities, ':', color='gray', label='Theoretical survival')
            plt.fill_between(times, times_min, times_max, color='gray', alpha=0.3)
        else:
            times, probabilities = simulate_kaplan_meier(floats, duration=followup_time)
            ax.step(times, probabilities, ':')

    if synthetic:
        for g, group in enumerate(groups):
            synth_df_time_to_event = df_time_to_event_copy[df_time_to_event_copy["Group"] == group].dropna(
                subset=synthetic)

            kmf_synth = KaplanMeierFitter(alpha=0.05)
            kmf_synth.fit(synth_df_time_to_event[synthetic], [1] * len(synth_df_time_to_event[synthetic]),
                          label="")
            kmf_synth.plot_survival_function(ax=ax, ci_show=False, show_censors=False,
                                             color=colors[groups.index(group)],
                                             alpha=0.85, linestyle=":", linewidth=2)
            label_synthetic[group] = len(synth_df_time_to_event[synthetic])

        group_labels = ', '.join([f'{group} (n={label_synthetic[group]})' for group in groups])
        ax.axhline(y=[np.nan], color="k", linestyle=":", label=f"Expected Sperduto {synthetic[-4:]}\n{group_labels}")

    # Add labels, legend, limits
    ax.set_xlabel("Time (months)")
    ax.set_ylabel("Progression-free survival (PFS) probability" if event == "PFS" else "Survival probability")
    ax.set_xlim([0, followup_time])
    ax.set_ylim([0, 1.05])
    figure.figure.set_figheight(figure.figure.get_figwidth())

    if visits is not None:
        ax.set_xticks([0] + visit_to_time(visits, "months"))
        ax.set_xticklabels(["0"] + ["{:.2g}\n({})".format(visit_to_time(i, "months"), i) for i in visits])
        add_at_risk_counts(kmf_model[groups[0]], kmf_model[groups[1]], ax=ax,
                           xticks=[0] + visit_to_time(visits, "months"), )
    else:
        add_at_risk_counts(kmf_model[groups[0]], kmf_model[groups[1]], ax=ax)

    figure.config()

    if len(population) > 5 and population_text is None:
        population_text = "subpopulation"

    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"KaplanMeier_{event}_{population_text}.png"))
        figure.save(os.path.join(database.folders["figures"], f"KaplanMeier_{event}_{population_text}.svg"))

        # update_excel_results(database, kmf_model, cph, groups, median, event, 'Kaplan')

    if groupby is not None:
        # Initialize figures and axes if groupby
        figure_subgroup = Figure(1)
        ax_subgroup = figure_subgroup.get_axes()[0, 0]
        subgroups = df_time_to_event[groupby].dropna().unique()
        ax_subgroup.plot([0, followup_time], [0.5, 0.5], color="black", alpha=0.5,
                         label=("Median PFS (mPFS)" if event == "PFS" else "Median survival (mS)"))
        for group in groups:
            for s, subgroup in enumerate(subgroups):
                vsg = v & (df_time_to_event[groupby] == subgroup)

                kmf_subgroup_model[group, s] = KaplanMeierFitter(alpha=0.05)
                kmf_subgroup_model[group, s].fit(df_time_to_event["Event_Time"][vsg], df_time_to_event["Event"][vsg],
                                                 label="{} (n={})".format(group, vsg.sum()))

                kmf_subgroup_model[group, s].plot_survival_function(
                    ax=ax_subgroup, ci_show=False, show_censors=True, linestyle=markers[s],
                    color=colors[groups.index(group)], label="{}: {} (n={})".format(group, subgroup, vsg.sum()))
                ax_subgroup.plot([kmf_subgroup_model[group, s].median_survival_time_] * 2, [0, 0.5], alpha=0.5,
                                 color=colors[groups.index(group)])

        ax_subgroup.plot([np.nan], [np.nan], ".", color="k", label="Censored patient")

        for i in np.arange(1, 3 * len(groups) * len(subgroups), 3):
            ax_subgroup.lines[i].set_marker(".")
            ax_subgroup.lines[i].set_markeredgewidth(0)
            ax_subgroup.lines[i].set_markersize(12)
            ax_subgroup.lines[i].set_alpha(0.5)

        if visits is not None:
            ax_subgroup.set_xticks([0] + visit_to_time(visits, "months"))
            ax_subgroup.set_xticklabels(["0"] + ["{:.2g}\n({})".format(visit_to_time(i, "months"), i) for i in visits])

        ax_subgroup.set_xlabel("Time (months)")
        ax_subgroup.set_ylabel("Progression-free survival probability" if event == "PFS" else "Survival probability")
        ax_subgroup.set_xlim([0, followup_time])
        ax_subgroup.set_ylim([0, 1.05])
        figure_subgroup.figure.set_figheight(figure_subgroup.figure.get_figwidth())

        figure_subgroup.config()
        # Save the subgroup figure
        if save_figure:
            figure_subgroup.save(
                os.path.join(database.folders["figures"], f"KaplanMeier_{event}_{population_text}_subgroup.png"))
            figure_subgroup.save(
                os.path.join(database.folders["figures"], f"KaplanMeier_{event}_{population_text}_subgroup.svg"))
            figure_subgroup.close()

    return figure


def calculate_hr_logrank(time, event, group):
    """
    Calculate Hazard Ratio using log-rank test statistics.

    Parameters:
    time (array-like): Event times or censoring times
    event (array-like): Event indicators (1 for event, 0 for censored)
    group (array-like): Group indicators (can be string or any other type)

    Returns:
    tuple: (hazard_ratio, confidence_interval_lower, confidence_interval_upper, p_value)
    """
    # Sort data by time
    order = np.argsort(time)
    time = time[order]
    event = event[order]
    group = group[order]

    # Get unique groups
    unique_groups = np.unique(group)
    if len(unique_groups) != 2:
        raise ValueError("This function requires exactly two groups")

    # Calculate observed and expected events
    n1 = sum(group == unique_groups[0])
    n2 = sum(group == unique_groups[1])
    n = n1 + n2

    O1 = 0  # Observed events in group 0
    O2 = 0  # Observed events in group 1
    E1 = 0  # Expected events in group 0

    at_risk1 = n1
    at_risk2 = n2

    for i in range(len(time)):
        if event[i] == 1:
            if group[i] == unique_groups[0]:
                O1 += 1
            else:
                O2 += 1

            E1 += at_risk1 / (at_risk1 + at_risk2)

        if i < len(time) - 1 and time[i] != time[i + 1]:
            at_risk1 -= sum((group == unique_groups[0]) & (time == time[i]))
            at_risk2 -= sum((group == unique_groups[1]) & (time == time[i]))

    # Calculate log-rank statistic
    O = O1 + O2
    E = E1
    V = E * (1 - E) * (n - O) / (n - 1)

    log_rank_statistic = (O1 - E1) ** 2 / V
    p_value = 1 - stats.chi2.cdf(log_rank_statistic, 1)

    # Calculate Hazard Ratio
    hr = (O1 / E1) / (O2 / (O - E1))
    se_log_hr = np.sqrt(1 / E1 + 1 / (O - E1))

    ci_lower = np.exp(np.log(hr) - 1.96 * se_log_hr)
    ci_upper = np.exp(np.log(hr) + 1.96 * se_log_hr)

    return hr, ci_lower, ci_upper, p_value, unique_groups[0], unique_groups[1]


def forest_plot(database, list_metadata, model="HR", n_min=4, event="OS", strata=None, handling_missing_data=None,
                options={}, **kwargs):
    """Create a forest plot from the list_metadata"""
    limit_interval = True
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    # Get the dataframe (time to event) filter by population/cutoffdate
    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event=event,
                                            cutoff_date=cutoff_date, population=population, criteria=criteria)
    df_time_to_event = df_time_to_event[df_time_to_event['Group'].isin(groups)]

    if groups is None:
        groups = sorted(list(df_time_to_event["Group"].dropna().unique()))

    # Create a dictionary to map each group to a new value
    group_dict = {group: i for i, group in enumerate(groups)}

    # Replace the values in the DataFrame
    df_time_to_event.replace(group_dict, inplace=True)

    if len(groups) < 2:
        warnings.warn("Only 1 group provided, required at least 2 groups: ignore figure.")
        return

    elif len(groups) > 2:
        # warnings.warn("More than 2 groups provided: figure will only consider the first two groups.")
        groups = groups[:2]

    if followup_time is not None:
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event"] = 0
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event_Time"] = followup_time

    figure = Figure(1)
    colors = figure.get_colors(list_colors)
    figure.close()

    # Prepare data according to labels of metadata in 'labs'
    labs = []
    measure, lower, upper = [], [], []
    n_g0, n_g1, group_sizes = [], [], []
    ev_g0, ev_g1, ev_sizes = [], [], []
    median, median1, month_6, month_61, month_9, month_91 = [], [], [], [], [], []
    list_col = [measure, lower, upper, n_g0, n_g1, ev_g0, ev_g1, median, median1, month_6, month_61, month_9, month_91]
    kmf_model = {}
    MONTH_PREDICTION_FIRST = 6
    MONTH_PREDICTION_SECOND = 12

    if handling_missing_data is not None:
        df_time_to_event = fill_missing_data(df_time_to_event, cov=list_metadata, method=handling_missing_data)
        # df_time_to_event.to_excel('missing_full.xlsx')

    for i, element_meta in enumerate(list_metadata):
        cat = sorted(df_time_to_event[element_meta].dropna().unique())
        labs.append(f"{element_meta}:")
        group_sizes.append("")
        for col in list_col:
            col.append(np.nan)
        for j in cat:
            v = df_time_to_event[element_meta] == j
            df_toe_filter = df_time_to_event[v]

            group_0 = df_toe_filter["Group"] == 0
            group_1 = df_toe_filter["Group"] == 1
            if ((group_0).sum() >= n_min) & ((group_1).sum() >= n_min) & \
                    (df_toe_filter[group_0].Event.sum() > 0) & (df_toe_filter[group_1].Event.sum() > 0):
                n_g0.append((group_0).sum())
                n_g1.append((group_1).sum())
                ev_g0.append((df_toe_filter[group_0]['Event'] == 1).sum())
                ev_g1.append((df_toe_filter[group_1]['Event'] == 1).sum())

                if model == "HR":
                    cph = CoxPHFitter()
                    cph.fit(
                        df_time_to_event[["Group", "Event_Time", "Event"] + (strata if strata is not None else [])][v],
                        duration_col="Event_Time", event_col="Event", strata=strata)

                    measure.append(float(float("{:.2f}".format(np.exp(cph.params_[0])))))
                    lower.append(float("{:.2f}".format(np.exp(cph.confidence_intervals_.values[0, 0]))))
                    upper.append(float("{:.2f}".format(np.exp(cph.confidence_intervals_.values[0, 1]))))

                if model == "RR":
                    rr = RiskRatio()
                    rr.fit(df_time_to_event[["Group", "Event"]][v], exposure="Group", outcome="Event")

                    measure.append(float(f"{rr.results.RiskRatio[1]:.2f}"))
                    lower.append(float(f"{rr.results.RR_LCL[1]:.2f}"))
                    upper.append(float(f"{rr.results.RR_UCL[1]:.2f}"))

                if model == "TR":
                    weibull_aft = WeibullAFTFitter()
                    weibull_aft.fit(df_time_to_event[["Group", "Event_Time", "Event"]][v], duration_col="Event_Time",
                                    event_col="Event")

                    measure.append(float("{:.2f}".format(np.exp(weibull_aft.params_[0]))))
                    lower.append(float("{:.2f}".format(np.exp(weibull_aft.confidence_intervals_.values[0, 0]))))
                    upper.append(float("{:.2f}".format(np.exp(weibull_aft.confidence_intervals_.values[0, 1]))))

                labs.append(f"    {str(j)}")
                group1_size = (group_0).sum()
                group2_size = (group_1).sum()
                group_sizes.append(f"(n={group1_size}/{group2_size})")
                ev_sizes.append("(n={}/{})".format((df_toe_filter[group_0]['Event'] == 1).sum(),
                                                   (df_toe_filter[group_1]['Event'] == 1).sum()))

                for j, group in enumerate(groups):
                    df_toe_filter_group = df_toe_filter[df_toe_filter['Group'] == j]
                    kmf_model[j] = KaplanMeierFitter(alpha=0.05)
                    kmf_model[j].fit(df_toe_filter_group["Event_Time"], df_toe_filter_group["Event"])
                    lab = (
                        f">{followup_time:.0f}" if kmf_model[
                                                       j].median_survival_time_ > followup_time else f"{kmf_model[j].median_survival_time_:.1f}")
                    predict = f'{kmf_model[j].predict(MONTH_PREDICTION_FIRST) * 100:.1f}'
                    predict_9 = f'{kmf_model[j].predict(MONTH_PREDICTION_SECOND) * 100:.1f}'
                    if j == 0:
                        median1.append(lab)
                        month_61.append(predict)
                        month_91.append(predict_9)
                    else:
                        median.append(lab)
                        month_6.append(predict)
                        month_9.append(predict_9)

    labs = [x.replace("False", "No").replace("True", "Yes") for x in labs]

    labs = ["ALL PATIENTS"] + labs
    group_sizes.insert(0, "(n={}/{})".format((df_time_to_event["Group"] == 0).sum(),
                                             (df_time_to_event["Group"] == 1).sum()))
    n_g0.insert(0, (df_time_to_event["Group"] == 0).sum())
    n_g1.insert(0, (df_time_to_event["Group"] == 1).sum())
    ev_sizes.insert(0,
                    "(n={}/{})".format((df_time_to_event[df_time_to_event["Group"] == 0]['Event'] == 1).sum(),
                                       (df_time_to_event[df_time_to_event["Group"] == 1]['Event'] == 1).sum()))
    ev_g0.insert(0, (df_time_to_event[df_time_to_event["Group"] == 0]['Event'] == 1).sum())
    ev_g1.insert(0, (df_time_to_event[df_time_to_event["Group"] == 1]['Event'] == 1).sum())

    # Calculate OVERALL OR
    if model == "HR":
        cph = CoxPHFitter()
        cph.fit(
            df_time_to_event[["Group", "Event_Time", "Event"] + (strata if strata is not None else [])],
            duration_col="Event_Time", event_col="Event", strata=strata)

        measure.insert(0, float("{:.2f}".format(np.exp(cph.params_[0]))))

        lower.insert(0, float("{:.2f}".format(np.exp(cph.confidence_intervals_.values[0, 0]))))
        upper.insert(0, float("{:.2f}".format(np.exp(cph.confidence_intervals_.values[0, 1]))))

    for j, group in enumerate(reversed(groups)):
        df_toe_filter_group = df_time_to_event[df_time_to_event['Group'] == j]
        kmf_model['Overall'] = KaplanMeierFitter(alpha=0.05)
        kmf_model['Overall'].fit(df_toe_filter_group["Event_Time"], df_toe_filter_group["Event"])
        lab = (
            (f">{followup_time:.0f}" if kmf_model['Overall'].median_survival_time_ > followup_time else "{:.1f}".format(
                kmf_model['Overall'].median_survival_time_)))
        predict = f'{kmf_model["Overall"].predict(MONTH_PREDICTION_FIRST) * 100:.1f}'
        predict_9 = f'{kmf_model["Overall"].predict(MONTH_PREDICTION_SECOND) * 100:.1f}'
        if j == 0:
            median1.insert(0, lab)
            month_61.insert(0, predict)
            month_91.insert(0, predict_9)
        else:
            median.insert(0, lab)
            month_6.insert(0, predict)
            month_9.insert(0, predict_9)

    if model == "RR":
        rr = RiskRatio()
        rr.fit(df_time_to_event[["Group", "Event"]], exposure="Group", outcome="Event")

        measure.insert(0, float("{:.2f}".format(rr.results.RiskRatio[1])))
        lower.insert(0, float("{:.2f}".format(rr.results.RR_LCL[1])))
        upper.insert(0, float("{:.2f}".format(rr.results.RR_UCL[1])))

    if model == "TR":
        weibull_aft = WeibullAFTFitter()
        weibull_aft.fit(df_time_to_event[["Group", "Event_Time", "Event"]], duration_col="Time", event_col="Event")

        measure.insert(0, float("{:.2f}".format(np.exp(weibull_aft.params_[0]))))
        lower.insert(0, float("{:.2f}".format(np.exp(weibull_aft.confidence_intervals_.values[0, 0]))))
        upper.insert(0, float("{:.2f}".format(np.exp(weibull_aft.confidence_intervals_.values[0, 1]))))

    survival_month_1 = [MONTH_PREDICTION_FIRST] + list(zip(month_6, month_61))
    survival_month_2 = [MONTH_PREDICTION_SECOND] + list(zip(month_9, month_91))

    # TODO: check if exponential function is required for 'RR' and 'TR'
    p = EffectMeasurePlot2(label=labs, effect_measure=measure, lcl=lower, ucl=upper, n_pop=list(zip(n_g1, n_g0)),
                           n_events=list(zip(ev_g1, ev_g0)), groups=groups, median=list(zip(median, median1)),
                           survival_month_1=survival_month_1, survival_month_2=survival_month_2, event=event)

    # Iterate over the labels on the x-axis (assuming the titles are on the x-axis)
    p.colors(pointshape="D", pointcolor=colors[0], errorbarcolor=colors[0])
    p.scale = "log"

    x_min = max(0.1, round(min([0.95, (min(lower) * 0.95 if min(lower) > 0 else min(lower) * 1.05)]), 2))
    upper = [x if not math.isinf(x) else 30 for x in upper]
    x_max = max(4, round(max([1.05, (max(upper) * 1.5 if max(upper) > 0 else max(upper) * 0.95)]), 2))

    ax = p.plot(figsize=(20, len(group_sizes) * 0.3), t_adjuster=0.012, max_value=x_max,
                min_value=x_min)  # group_sizes=group_sizes
    ax.axvline(x=measure[0], color='black', linestyle='--', alpha=0.3)
    if limit_interval:
        ax.set_xlim([0.20, 5.00])
        xtick_positions = [0.25, 1.0, 4.0]
        # Set the xticks at specific positions
        ax.set_xticks(xtick_positions)
    if model == "TR":
        ax.set_xlim(ax.get_xlim()[::-1])

    # Custom adaptation of the figure
    ax.set_yticklabels(ax.get_yticklabels(), ha="left", x=-0.6)

    ax.set_xticklabels(
        [f"← Favors {groups[1]}\n({model} < 1)",
         "No effect\n(HR = 1)",
         f"Favors {groups[0]} →\n({model} > 1)"],
        fontdict={"fontsize": 12})

    ax.tick_params(axis="x")
    for tick_label, color in zip(ax.get_xticklabels(), [colors[0], '#030303', colors[0]]):
        tick_label.set_color(color)

    ax.spines["top"].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines["bottom"].set_visible(True)
    ax.spines["left"].set_visible(False)
    # Retrieve current x-ticks
    ax.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=True)

    figure.fig(plt.gcf())
    # Further configuration if needed
    # figure.config()

    if len(labs) < 20:
        y = 1.50
    else:
        y = 1.20
    plt.text(0.5, y, ' ')

    # figure.figure.subplots_adjust(left=0.25)
    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"Forest_plot_{event}.png"))
        figure.save(os.path.join(database.folders["figures"], f"Forest_plot_{event}.svg"))
    return figure


def base_multivariate(database, event="OS", covariates=[], handling_missing_data='5knn', options={}, **kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event=event,
                                            cutoff_date=cutoff_date, population=population)
    df_time_to_event = df_time_to_event[df_time_to_event['Group'].isin(groups)]

    # Handle categorical covariates
    if "Primary cancer" in covariates:
        df_time_to_event = pd.get_dummies(df_time_to_event, columns=["Primary cancer"], prefix_sep=" : ", )
        new_columns = [col for col in df_time_to_event.columns if col.startswith('Primary cancer :')]
        covariates.remove('Primary cancer')
        covariates.extend(new_columns)

    if "Center group" in covariates:
        df_time_to_event = pd.get_dummies(df_time_to_event, columns=["Center group"], prefix_sep=" : ", )
        new_columns = [col for col in df_time_to_event.columns if col.startswith('Center group :')]
        covariates.remove('Center group')
        covariates.extend(new_columns)

    # # Handle continuous covariates
    # if "Age" in covariates:
    #     scaler = StandardScaler()
    #     df_time_to_event['Age'] = scaler.fit_transform(df_time_to_event[['Age']])

    # Handle warnings for the number of groups
    if groups is None:
        groups = sorted(list(df_time_to_event["Group"].dropna().unique()))
    if len(groups) < 2:
        warnings.warn("Only 1 group provided, required at least 2 groups: ignore figure.")
        return
    elif len(groups) > 2:
        warnings.warn("More than 2 groups provided: figure will only consider the first two groups.")
        groups = groups[:2]

    # Handle the follow-up time
    if followup_time is not None:
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event"] = 0
        df_time_to_event.loc[df_time_to_event["Event_Time"] > followup_time, "Event_Time"] = followup_time

    # Handle the covariates
    for cov in covariates:
        if not cov in df_time_to_event.columns:
            covariates.remove(cov)
            warnings.warn("Covariate '%s' does not exist and is removed from multivariate analysis!" % cov)

    # Preprocess the data
    df_time_to_event = df_time_to_event[["Group", "Event_Time", "Event", "Patient"] +
                                        covariates].replace(groups, np.arange(len(groups)))

    if handling_missing_data is not None:
        df_time_to_event = fill_missing_data(df_time_to_event, covariates, handling_missing_data)
    df_time_to_event = df_time_to_event.dropna()

    smax = 20
    labs = covariates.copy()
    cov_to_remove = []
    vals = {}

    for cov in covariates.copy():
        df_time_to_event = df_time_to_event.sort_values(cov)

        unique_values = df_time_to_event[cov].unique()

        if (len(df_time_to_event[cov].unique()) > 2) & (df_time_to_event[cov].dtype in ["float", "int"]):
            median_val = df_time_to_event[cov].median()
            value_median = round(df_time_to_event[cov].median(), 1)
            vals[cov] = [f"≤{value_median}", f">{value_median}"]
            labs[covariates.index(cov)] = labs[covariates.index(cov)][:smax] + f": >{value_median} vs. ≤{value_median}"
            df_time_to_event[cov] = df_time_to_event[cov] > median_val

            # vals[cov] = [f"≤{df_time_to_event[cov].min()}", f">{df_time_to_event[cov].max()}"]
            # labs[covariates.index(cov)] = labs[covariates.index(cov)][:smax] + f": >{df_time_to_event[cov].min()} vs. ≤{df_time_to_event[cov].max()}"
            # df_time_to_event[cov] = [x > df_time_to_event[cov].median() for x in df_time_to_event[cov]]

        if (len(df_time_to_event[cov].unique()) == 2) & (type(df_time_to_event[cov].values[0]) is str):
            vals[cov] = [f"{unique_values[0]}", f"{unique_values[1]}"]
            labs[covariates.index(cov)] = labs[covariates.index(cov)][:smax] \
                                          + ": {} vs. {}".format(unique_values[1], unique_values[0])
            df_time_to_event[cov] = df_time_to_event[cov].replace(unique_values, [0, 1])

        # elif (len(df_time_to_event[cov].unique()) > 2) & (type(df_time_to_event[cov].values[0]) is str):
        #
        #     covariates.remove(cov)
        # else:
        #     cov_to_remove.append(cov)
        # covariates.remove(cov)

    for cov in cov_to_remove:
        labs.remove(cov)
        covariates.remove(cov)
    # Fit the Cox proportional hazards model
    return df_time_to_event, covariates, labs, vals


def backward_selection(data, duration_col, event_col, predictors, model_size=None, max_iter=10):
    """
    Perform backward selection for the Cox Proportional Hazards model.

    Args:
        data (pd.DataFrame): DataFrame containing the data.
        duration_col (str): The column name representing the duration.
        event_col (str): The column name representing the event.
        predictors (List[str]): List of predictor column names.
        model_size (Optional[int]): The minimum number of predictors to retain in the model.
        max_iter (int): Maximum number of iterations to perform.

    Returns:
        List of selected predictors after backward elimination.
    """

    # Initialize the list of included predictors with all predictors
    included = list(predictors)

    # Set a high initial AIC value
    best_aic = float('inf')

    iter = 0
    while len(included) > (model_size if model_size else 1) and iter < max_iter:

        # Fit the Cox model with the current included predictors
        model = CoxPHFitter()
        model.fit(data[[duration_col, event_col] + included], duration_col=duration_col, event_col=event_col)

        # Identify the predictor with the highest p-value (least statistically significant)
        worst_pval = model.summary['p'].idxmax()

        # Remove the predictor if its p-value is above a threshold (e.g., 0.05) or reduce model size
        if model_size is None or len(included) > model_size:
            included.remove(worst_pval)

        model.fit(data[[duration_col, event_col] + included], duration_col=duration_col, event_col=event_col)

        # Calculate the AIC for the model
        current_aic = model.AIC_partial_

        # If this is the best AIC so far, update best_aic
        if current_aic < best_aic:
            best_aic = current_aic
        else:
            included.append(worst_pval)
            break

        # Increment iteration
        iter += 1

    return included


def stepwise_selection(data, duration_col, event_col, predictors, model_size, minimum_predictors=None,
                       max_iter=10, n_jobs=-1):
    """
    Perform stepwise selection for the Cox Proportional Hazards model.

    Args:
        data (pd.DataFrame): DataFrame containing the data.
        duration_col (str): The column name representing the duration.
        event_col (str): The column name representing the event.
        predictors (List[str]): List of predictor column names.
        model_size (int): The maximum number of predictors in the final model.
        minimum_predictors (Optional[List[str]]): List of predictor column names to include in the model initially.
        max_iter (int): Maximum number of iterations to perform.
        n_jobs (int): Number of parallel jobs for the forward step. -1 uses all processors.

    Returns:
    - included: List of selected predictors.
    """

    # Initialize the list of included predictors
    included = list(minimum_predictors) if minimum_predictors else []

    # Initialize the best AIC value
    best_aic = float('inf')

    def evaluate_model(new_column):
        # TODO: no unexpected executions here?
        # try:
        model = CoxPHFitter()
        model.fit(data[["Group", duration_col, event_col] + included + [new_column]],
                  duration_col=duration_col, event_col=event_col)
        return model.AIC_partial_

        # except Exception:
        #     return float('inf')

    iter = 0
    while len(included) < model_size and iter < max_iter:

        # Forward step
        excluded = list(set(predictors) - set(included))
        # if not excluded:
        #     print("No more predictors to evaluate.")
        #     break
        # Evaluate the model with each excluded column in parallel
        # Sequential evaluation of each excluded predictor
        new_aic = []
        for new_column in excluded:
            aic_value = evaluate_model(new_column)
            new_aic.append((new_column, aic_value))

        # Convert to Series for easy min extraction
        new_aic = pd.Series(dict(new_aic))
        # new_aic = Parallel(n_jobs=n_jobs)(delayed(evaluate_model)(new_column) for new_column in excluded)
        # Create a Series from the new AIC values
        new_aic = pd.Series(new_aic, index=excluded)
        # Get the best new AIC value and the corresponding feature
        best_new_aic = new_aic.min()
        best_feature = new_aic.idxmin()

        # If the best new AIC is better than the current best AIC, update the best AIC and include the best feature
        if best_new_aic < best_aic:
            best_aic = best_new_aic
            included.append(best_feature)

        # Backward step
        if included:
            model = CoxPHFitter()
            model.fit(data[["Group", duration_col, event_col] + included], duration_col=duration_col,
                      event_col=event_col)
            current_aic = model.AIC_partial_

            # Get the predictor with the worst p-value
            worst_pval = model.summary['p'].idxmax()

            # If the current AIC is better than the best AIC and the worst p-value is greater than 0.05,
            # update the best AIC and remove the worst predictor
            if current_aic < best_aic:  # and model.summary.loc[worst_pval, 'p'] > 0.05:
                best_aic = current_aic
                included.remove(worst_pval)

        # Increment the iteration counter
        iter += 1

    # Return the list of included predictors
    return included


def multivariate_analysis(database, event="OS", covariates=[], options={}, **kwargs):
    """
    This function performs a multivariate analysis on a given dataset and generates a figure to visualize the results.

    Parameters:
    database (obj): The database object containing the data.
    event (str, optional): The event of interest. Defaults to "OS".
    covariates (list, optional): A list of covariates to include in the analysis. Defaults to an empty list.
    options (dict, optional): A dictionary of options for the analysis. Defaults to an empty dictionary.
    **kwargs: Additional keyword arguments to be passed to the merge_options function.

    Returns:
    fig (obj): A matplotlib figure object containing the visualization of the multivariate analysis results.

    Note:
    - The function first preprocesses the data and fits a Cox proportional hazards model.
    - It then generates a correlation matrix and calculates the hazard ratios with confidence intervals.
    - The function creates a forest plot to visualize the hazard ratios and their confidence intervals.
    - The function also updates an Excel file with the results of the analysis.
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    df_time_to_event, covariates, labs, vals = base_multivariate(database, event="OS", covariates=covariates,
                                                                 options=options, **kwargs)

    figure = Figure(1)
    colors = figure.get_colors(list_colors)
    figure.close()

    cph = CoxPHFitter()
    cph.fit(df_time_to_event[["Group", "Event_Time", "Event"] + covariates], duration_col="Event_Time",
            event_col="Event")

    # Generate correlation before computing analysis
    if len(covariates) > 1:
        fig_supp = correlation_matrix(df_time_to_event[covariates], Figure(1))
        if save_figure:
            fig_supp.save(
                os.path.join(database.folders["figures"], f"Multivariate_analysis_CorrMat_{event}.png".format(event)))
            fig_supp.save(
                os.path.join(database.folders["figures"], f"Multivariate_analysis_CorrMat_{event}.svg".format(event)))

        fig_supp.close()

    figure, cph = end_multivariete_analysis(df_time_to_event, groups, labs, covariates, colors)

    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"Multivariate_analysis_{event}.png"))
        figure.save(os.path.join(database.folders["figures"], f"Multivariate_analysis_{event}.svg"))
        # Update the Excel file with the results
        # sum_n = (df_time_to_event["Group"] == 0).sum() + (df_time_to_event["Group"] == 1).sum()
        # update_excel_results(database, sum_n, cph, groups, np.NaN, event, "multi")
    return figure


def multivariate_analysis_stepwise(database, nb_predictors=5, event="OS", covariates=[], minimum_predictors=[],
                                   options={}, best_responders=False, **kwargs):
    """
    Perform a stepwise selection for a Cox Proportional Hazards model and generate a multivariate analysis figure.

    Args:
        database (Database): The database object.
        nb_predictors (int, optional): The maximum number of predictors in the final model. Default to 10.
        event (str, optional): The event of interest. Defaults to "OS".
        covariates (list, optional): The list of covariate column names. Defaults to [].
        minimum_predictors (list, optional): The list of predictor column names to include in the model initially.
            Defaults to None.
        options (dict, optional): Additional options. Defaults to {}.
        **kwargs: Additional keyword arguments.

    Returns:
        Figure: The generated figure.

    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    df_time_to_event, covariates, labs, vals = base_multivariate(database, event=event, covariates=covariates,
                                                                 options=options, **kwargs)

    figure = Figure(1)
    colors = figure.get_colors(list_colors)
    figure.close()
    # Automatically select best predictors
    if kwargs.get("stepwise_or_backward") == "Stepwise":
        covariates = stepwise_selection(df_time_to_event[["Group", "Event_Time", "Event"] + covariates],
                                        duration_col="Event_Time", event_col="Event", predictors=covariates,
                                        model_size=nb_predictors, minimum_predictors=minimum_predictors)
    else:
        covariates = backward_selection(df_time_to_event[["Group", "Event_Time", "Event"] + covariates],
                                        duration_col="Event_Time", event_col="Event", predictors=covariates)

    labs = [f for i in covariates for f in labs if i in f]

    # Fit the Cox proportional hazards model
    cph = CoxPHFitter()
    cph.fit(df_time_to_event[["Group", "Event_Time", "Event"] + covariates], duration_col="Event_Time",
            event_col="Event")

    figure, cph = end_multivariete_analysis(df_time_to_event, groups, labs, covariates, colors, accuracy=True)

    # df_time_to_event[["Group", "Event_Time", "Event"] + covariates].to_excel('meta.xlsx')

    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"Multivariate_analysis_stepwise_{event}.png"))
        figure.save(os.path.join(database.folders["figures"], f"Multivariate_analysis_stepwise_{event}.svg"))

    if best_responders:
        # Identify best responders
        profiles = pd.DataFrame(list(product([0, 1], repeat=len(covariates) + 1)), columns=['Group'] + covariates)
        pred = cph.predict_expectation(profiles)
        hr = pred[:int(len(pred) / 2)].values / pred[int(len(pred) / 2):].values
        best_profiles = profiles[covariates].loc[np.argsort(hr)].transpose()
        # Generate all possible combinations of 0 and 1 for the given number of covariates
        all_profiles = list(product([0, 1], repeat=len(covariates)))

        # Convert to a list of lists
        all_profiles = [list(profile) for profile in all_profiles]
        cph.plot_partial_effects_on_outcome(covariates, values=all_profiles)
        plt.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))
        plt.text(1.02, 0.95, ' ')
        figure.fig(plt.gcf())
        # figure.config()
        # figure.save(os.path.join(database.folders["figures"], f"best_reponders{event}.png"))
        # legend = fig.legend(loc="upper right")
        # legend.get_frame().set_alpha(0)  # Make the legend frame transparent
        # legend.set_bbox_to_anchor((1.1, 1.5))
        # cph.plot_partial_effects_on_outcome(covariates, values=[[0, 0, 0], [0, 0, 1], [1, 0, 0], [0, 1, 0]])

        for i in best_profiles.index:
            best_profiles.loc[i, :] = (best_profiles.loc[i, :]).replace([0, 1], vals[i])
        best_profiles.loc['HR', :] = (
            np.sort(pred[:int(len(pred) / 2)].values / pred[int(len(pred) / 2):].values)).round(2)
        return best_profiles

    return figure


def end_multivariete_analysis(df_time_to_event, groups, labs, covariates, colors, accuracy=False):
    """
    Perform multivariate analysis and create a forest plot of the hazard ratios for each covariate.

    Parameters:
        df_time_to_event (pandas.DataFrame): The dataframe containing the time-to-event data.
        groups (list): The names of the two groups being compared.
        labs (list): The names of the covariates being tested.
        covariates (list): The names of the covariates to include in the model.
        colors (list): The colors to use for the plot.

    Returns:
        figure (Figure): The figure object containing the forest plot.
        cph (CoxPHFitter): The fitted Cox proportional hazards model.
    """
    cph = CoxPHFitter()
    cph.fit(df_time_to_event[["Group", "Event_Time", "Event"] + covariates], duration_col="Event_Time",
            event_col="Event")

    # Calculate the hazard ratios and confidence intervals
    measure = round(np.exp(cph.params_), 2).values
    lower = round(np.exp(cph.confidence_intervals_["95% lower-bound"]), 2).values
    upper = round(np.exp(cph.confidence_intervals_["95% upper-bound"]), 2).values

    # Find the maximum distance from 1 in log space
    max_distance = max(np.max(np.abs(np.log(upper))), np.max(np.abs(np.log(lower))))

    # Calculate symmetric min and max in log space
    log_x_min = -max_distance
    log_x_max = max_distance

    # Convert back to linear space
    x_min = round(np.exp(log_x_max), 2)
    x_max = round(np.exp(log_x_min), 2)

    figure = Figure(1)

    label = [f"Group: {groups[1]} vs. {groups[0]}"] + labs

    # label_test = []
    # label_test_2 = []
    # for lab in label:
    #     lab.split(': ')
    #     label_test.append(lab.split(': ')[0])
    #     label_test_2.append(lab.split(': ')[1])

    # Create the forest plot
    p = EffectMeasurePlot(label=label, effect_measure=[f"{v:.2f}" for v in measure], lcl=[f"{v:.2f}" for v in lower],
                          ucl=[f"{v:.2f}" for v in upper])

    # p=EffectMeasurePlot(label=labs, effect_measure=measure, lcl=lower, ucl=upper)
    # p.plot(t_adjuster=-3,text_size=150)
    p.labels(effectmeasure="HR", center=1)
    p.colors(pointshape="D", pointcolor=[colors[0]] + ["grey"] * (len(covariates)),
             errorbarcolor=[colors[0]] + ["grey"] * (len(covariates)))
    p.scale = "log"

    # Fix the tick labels when cov <1.
    add = 0
    if len(covariates) < 1:
        add = 0.5
        y = 0.75
    elif len(covariates) < 2:
        y = 0.85
    else:
        y = 0.9 + 0.015 * len(covariates)

    lim_intervall = True  # TODO CORRECT AFTER NANORAD2
    if lim_intervall:
        x_min = 5
        x_max = 0.2

    ax = p.plot(figsize=(7, (len(covariates) + 1.2 + add) * 0.3), t_adjuster=0.09, max_value=x_min, min_value=x_max)

    # Custom adaptation of the figure
    ax.set_yticklabels(ax.get_yticklabels(), ha="left", x=-0.6)

    ax.set_xticklabels(["← favour 1ˢᵗ value\n(HR < 1)", "No effect\n(HR = 1)", "favour 2ⁿᵈ value →\n(HR > 1)"],
                       fontdict={"fontsize": 12})

    # limit_interval = True
    # if limit_interval:
    #     # ax.set_xlim([0.20, 5.00])
    #     xtick_positions = [0.98, 1.0, 1.1]
    # #     # Set the xticks at specific positions
    #     ax.set_xticks(xtick_positions)
    ax.tick_params(axis="x")

    for tick_label, color in zip(ax.get_xticklabels(), [colors[0], '#030303', colors[0]]):
        tick_label.set_color(color)
    # Add colored text for "1ˢᵗ" and "2ⁿᵈ"
    y_title = 1.11
    plt.text(s="Group and Covariates:", x=-3, y=y_title, color='black', fontsize=14, ha='center')
    plt.text(-2.30, y_title, "1ˢᵗ", color=colors[0], fontsize=12, ha='center')
    plt.text(-2.15, y_title, "  vs. ", color='black', fontsize=12, ha='center')
    plt.text(-2, y_title, " 2ⁿᵈ", color=colors[0], fontsize=12, ha='center')
    # n_number = f'(n={(df_time_to_event["Group"] == 1).sum()}/{(df_time_to_event["Group"] == 0).sum()}, events={cph.event_observed.sum()})'

    if accuracy:
        n_number = f'(n={(df_time_to_event["Group"] == 1).sum()}/{(df_time_to_event["Group"] == 0).sum()}, events={cph.event_observed.sum()}, AIC={cph.AIC_partial_:.1f})'
    else:
        n_number = f'(n={(df_time_to_event["Group"] == 1).sum()}/{(df_time_to_event["Group"] == 0).sum()}, events={cph.event_observed.sum()})'
    plt.text(-2.3, y, n_number, color='black', fontsize=10, ha='right')
    # plt.text(-3, 0.90 + 0.015 * len(covariates), n_number, color='black', fontsize=10, ha='center')

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(True)
    ax.spines["left"].set_visible(False)
    # ax.grid(axis='x', linestyle='--', alpha=0.3)
    p.colors(pointshape="D", pointcolor=colors, errorbarcolor=[color + '80' for color in colors])

    for i in range(len(label)):
        ax.axhline(y=i, color='#f0f0f0', zorder=0)

    # ax.axvline(x=measure[0], color='black', linestyle='--', alpha=0.3)

    ax.tick_params(axis='x', which='both', bottom=False, top=False, labelbottom=True)
    figure.fig(plt.gcf())
    # figure.config()

    return figure, cph


def resume_os_pfs(database, events=None, options={}, **kwargs):
    """
    Generate a bar chart comparing OS and PFS survival probabilities for specified groups
    at a given time point in months, based on event data from the database.

    Args:
        events (list, optional): List of events to compare (default: ["OS", "PFS"]).
    """
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    if events is None:
        events = ["OS", "PFS"]

    if len(visits) > 1:
        visit = visits[len(visits) // 2]
    else:
        visit = visits[0]

    time_point_in_month = visit_to_time(visit, "months")

    def survival_proba(df, group, time_point_in_month):
        """
        Calculate the survival probability for a specific group at a given time point in months.
        """
        mask_group = df["Group"] == group
        kmf_model = KaplanMeierFitter(alpha=0.05)
        kmf_model.fit(df["Event_Time"][mask_group], df["Event"][mask_group],
                      label=f"{group} (n={mask_group.sum()})")
        return kmf_model.survival_function_at_times([time_point_in_month]).values[0]

    # Plot
    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)
    figure.set_figsize((0.8, 1))
    bar_width = 0.3

    event_data = {}
    xtick = []
    # Add new event (the event will be darker and smaller)
    for i, event in enumerate(events):
        event_data[event] = {'label_suffix': event, 'alpha': 0.4 + i * 0.3, 'width_multiplier': 1.0}

    for i, group in enumerate(groups):
        for event in events:
            if event in event_data:
                event_info = event_data[event]
                df_time_to_event = get_timetoevent_data(database, visits=visits, adjust_pfs=adjust_pfs, event=event,
                                                        cutoff_date=cutoff_date, population=population,
                                                        criteria=criteria)
                result = survival_proba(df_time_to_event, group, time_point_in_month)
                bar_width_multiplier = event_info['width_multiplier']
                # print(result * 100, f"{group}: {event_info['label_suffix']}")
                ax.bar(0.3 + i / 2, result * 100,
                       width=bar_width * bar_width_multiplier,
                       color=colors[i], alpha=event_info['alpha'])
        xtick.append(0.3 + i / 2)

    # Set the axis labels
    ax.set_xticks(xtick)
    ax.set_xticklabels(groups)

    ax.set_ylim(0, 100)
    ax.set_xlim(0, len(groups) // 2 + 0.1)
    ax.set_ylabel(f"{', '.join(events)} at {visit} (%)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))
    figure.config()

    # Save the figure as PNG and SVG files
    if save_figure:
        figure.save(os.path.join(database.folders["figures"], f"resume_os_pfs_{visit}.png"))
        figure.save(os.path.join(database.folders["figures"], f"resume_os_pfs_{visit}.svg"))
    return figure


def update_excel_results(database, kmf_model, cph, groups, median, event, name):
    """Create an Excel File with HR, median, n, event for kaplan meier and multivari (OS/PFS)"""
    if 'population_name' in database.options:
        population_name = database.options['population_name']
    else:
        population_name = "NONAME"
    trial_name = database.options['name']
    if name == 'Kaplan':
        total_n = kmf_model[groups[0]].event_table.sum().iloc[3] + kmf_model[groups[1]].event_table.sum().iloc[3]
        total_death = kmf_model[groups[0]].event_table.sum().iloc[1] + kmf_model[groups[1]].event_table.sum().iloc[1]
        median_text = ' - '.join([str(float(median[group]))
                                  if median[group][0] != '>' and median[group].replace('>', '', 1).isdigit() else
                                  median[group] for group in groups])
    else:
        total_n = kmf_model
        total_death = cph.event_observed.sum()
        median_text = None

    hazard_ratio = "{:.2f} ({:.2f}-{:.2f})".format(cph.hazard_ratios_[0],
                                                   np.exp(cph.confidence_intervals_.values[0, 0]),
                                                   np.exp(cph.confidence_intervals_.values[0, 1]))

    # Load the Excel file
    try:
        wb = openpyxl.load_workbook(database.folders['reports'] + '/results.xlsx')
    except FileNotFoundError:
        # If the workbook does not exist, create a new one
        wb = openpyxl.Workbook()

        # Create two sheets: one for OS and one for PFS
        ws_os = wb.create_sheet(f'OS_{name}_{trial_name}')
        ws_os.append(['Function', 'Population', 'Total n', 'Total events', 'Hazard ratio', 'Median'])

        ws_pfs = wb.create_sheet(f'PFS_{name}_{trial_name}')
        ws_pfs.append(['Function', 'Population', 'Total n', 'Total events', 'Hazard ratio', 'Median'])

    else:
        # Check if the sheets already exist, and if not, create them
        if f'OS_{name}_{trial_name}' not in wb.sheetnames:
            ws_os = wb.create_sheet(f'OS_{name}_{trial_name}')
            ws_os.append(['Function', 'Population', 'Total n', 'Total events', 'Hazard ratio', 'Median'])
        if f'PFS_{name}_{trial_name}' not in wb.sheetnames:
            ws_pfs = wb.create_sheet(f'PFS_{name}_{trial_name}')
            ws_pfs.append(['Function', 'Population', 'Total n', 'Total events', 'Hazard ratio', 'Median'])

        # Get the OS and PFS sheets
    ws_os = wb[f'OS_{name}_{trial_name}']
    ws_pfs = wb[f'PFS_{name}_{trial_name}']

    # Choose the sheet based on the event type
    if event == 'OS':
        ws = ws_os
    else:
        ws = ws_pfs

    # Append a new row to the chosen sheet
    ws.append([name, population_name, total_n, total_death, hazard_ratio, median_text])

    # Save the Excel file
    wb.save(database.folders['reports'] + '/results.xlsx')


def medical_history_plot(database, choice=None, options={}, **kwargs):
    """
    Generate a medical history plot based on patient data.

    Args:
        database (Database): The database containing patient data.
        choice (str, optional): Type of plot to generate (e.g., 'Medical history', 'Swimmer plot').
        options (dict, optional): Additional options for plotting.
        **kwargs: Additional keyword arguments.

    Returns:
        dict: A dictionary containing the generated plots.
    """

    # Extract options
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)
    col_groups = 'Group'

    # Merge metadata with clinic data
    metadata = database.get_metadata(population)
    metadata = metadata.dropna(how='all')
    clinic = pd.read_excel(database.resources['clinic'], skiprows=range(4), engine='openpyxl').dropna(how='all', axis=0)
    clinic['Patient'] = clinic['Patient number']
    metadata = metadata.merge(clinic, on='Patient', suffixes=('', '_DROP')).filter(regex='^(?!.*_DROP)')

    # Format metadata
    metadata = metadata[~metadata['Start WBRT'].isna()].reset_index(drop=True)
    metadata = metadata.replace('', np.nan)

    # Calculate time since initial diagnosis and initial diagnosis of brain metastases
    metadata['Time'] = (pd.to_datetime(metadata['Date of initial diagnosis']) - metadata[
        'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365
    metadata['Time BM'] = (pd.to_datetime(metadata['Date of initial diagnosis of brain metastases']) - metadata[
        'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365

    # Group patients based on the cancer type
    metadata['Groupby'] = metadata['Histology'].copy()
    metadata['Groupby'] = metadata['Groupby'].replace(np.nan, '')
    metadata['If Lung cancer, precise:'] = metadata['If Lung cancer, precise:'].replace(np.nan, '')

    # Categorize patients based on the cancer type
    def custom_function(row):
        type_cancer = row['Groupby'].lower()
        if 'lung' in type_cancer:
            if 'nsclc' in row['If lung']:
                return 'Lung: NSCLC'
            elif 'sclc' in row['If lung']:
                return 'Lung: Small cells'
            elif row['If Lung cancer, precise:'] == '':
                return 'Lung: ?'

        elif 'breast' in type_cancer:
            if 'her2 positive' in row['Cancer type CRF']:
                return 'Breast: HER2+'
            elif 'her2 negative' in row['Cancer type CRF']:
                return 'Breast: HER2-'
            else:
                return 'Breast: HER2?'

        elif 'kidney' in type_cancer:
            return 'Kidney'
        elif 'melanoma' in type_cancer:
            return 'Melanoma'
        elif 'pancreas' in type_cancer:
            return 'Pancreas'
        elif np.array([c in type_cancer for c in ['uterine', 'ovary', 'pelvic']]).any():
            return 'Genital'
        elif 'colon' in type_cancer:
            return 'Colon'
        elif 'oesophagus' in type_cancer:
            return 'Oesophagus'
        else:
            return 'Other'

    metadata['Groupby'] = metadata.apply(custom_function, axis=1)

    # Drop rows with NaN values in 'Time' column
    metadata = metadata[~metadata['Time'].isna()]
    metadata = metadata.sort_values(['Groupby', 'Group', 'Patient']).reset_index(drop=True)

    # Prepare data for survival analysis
    event = ~np.isnat(metadata['Death date (during study)'])
    metadata['Death date (during study)'] = metadata['Death date (during study)'].fillna(
        pd.to_datetime(cutoff_date, dayfirst=True))
    metadata['Cause of death'][~event] = 'Alive'

    metadata['Survival'] = metadata['End of follow-up date'].fillna(pd.to_datetime(cutoff_date, dayfirst=True))

    # Replace "ONGOING" with the current time
    # TODO correct start WBRT each patient
    pattern = re.compile(r'\bongoing\b', re.IGNORECASE)

    # Plot
    figure = Figure(1)
    figure.set_figsize((1.5, 4.5 * (len(metadata) / 94)))
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)

    # Prepare data for plotting
    v = ~metadata['Time'].isna()
    y1 = metadata['Time'][v]
    y2 = metadata['Time BM'][v]
    pats = metadata[v]

    barWidth = 0.5
    color_lst = ['blue', 'red']
    r1 = np.arange(len(y1))
    r2 = np.array([x - 3 * barWidth / 4 for x in r1])

    jumps = list(Counter(metadata['Groupby']).values())
    jumps.reverse()
    jumps = np.array(jumps).cumsum()
    for i in range(len(jumps) - 1):
        r1[-(jumps[i]):] = r1[-(jumps[i]):] + 1
        r2[-(jumps[i]):] = r2[-(jumps[i]):] + 1

    v_rt = np.array([True if metadata['Group'][p] == 'WBRT' else False for p in metadata[v].index])
    v_ax = np.array([False if metadata['Group'][p] == 'WBRT' else True for p in metadata[v].index])

    # Plot treatments and events for each patient
    def plot_treatments(row, ax, r1, r2):
        t_inclusion = pd.Timestamp(row['Start WBRT']).to_pydatetime()
        row = row.replace(pattern, t_inclusion)

        treatments = {
            'Treatment by immunotherapy': {
                'start_col': 'Dates Immunotherapy %d: Start',
                'end_col': 'Dates Immunotherapy %d: End',
                'color': color_lst[0],
                'marker': '.'
            },
            'Chemotherapy/Targeted therapy': {
                'start_col': 'Dates Chemotherapy/Targeted Therapy line %d: Start',
                'end_col': 'Dates Chemotherapy/Targeted Therapy line %d: End',
                'color': color_lst[1],
                'marker': '.'
            },
            'Surgery to remove brain metastasis(es)': {
                'start_col': 'Date Surgery %d',
                'end_col': 'Date Surgery %d',
                'color': 'black',
                'marker': '*',
                'alpha': 0.7
            },
            'Stereotactic radiotherapy (SR) of brain metastasis(es)': {
                'start_col': 'Dates Stereotactic radiotherapy %d: Start',
                'end_col': 'Dates Stereotactic radiotherapy %d: End',
                'color': 'black',
                'marker': '^',
                'alpha': 0.7
            }
        }

        for treatment, info in treatments.items():
            if row[treatment] == 'Yes':
                max_i = max([i for i in range(1, len(metadata.columns) + 1) if
                             info['start_col'] % i in metadata.columns and not metadata[
                                 info['start_col'] % i].isna().all()])
                for i in range(1, max_i + 1):
                    value = row[info['start_col'] % i]
                    if (not pd.isna(value) or value) and pd.notna(
                            pd.to_datetime(value, dayfirst=True, errors='coerce')):
                        start = (pd.Timestamp(
                            value).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365

                        end = (pd.Timestamp(
                            row[info[
                                    'end_col'] % i]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365
                        start = min(start, 0)
                        end = min(end, 0)
                        ax.plot(start, r1[row.name], info['marker'], color=info['color'])
                        ax.plot([start, end], [r1[row.name], r1[row.name]], color=info['color'])

            # ECM
            if row['Presence of extracranial metastases at the time of inclusion'] == 'Yes':
                ax.text(0.2, (r2[row.name] + r1[row.name]) / 2, '+', va='center', ha='center')
            elif row['Presence of extracranial metastases at the time of inclusion'] == 'No':
                ax.text(0.2, (r2[row.name] + r1[row.name]) / 2, '-', va='center', ha='center')

            # DS-GPA
            if not pd.isna(row['GPA_2012']):
                if row['GPA_2012'] > 1:
                    ax.text(0.5, (r2[row.name] + r1[row.name]) / 2, '>1', va='center', ha='center')
                else:
                    ax.text(0.5, (r2[row.name] + r1[row.name]) / 2, '≤1', va='center', ha='center')

    metadata.reset_index(drop=True, inplace=True)  # Make sure the index of the DataFrame is unique
    metadata.apply(plot_treatments, args=(ax, r1, r2), axis=1)

    ax.text(0.25, r2[-1] + 1, 'ECM', va='bottom', ha='right', weight='bold', rotation=-45)
    ax.text(0.55, r2[-1] + 1, 'DS-GPA', va='bottom', ha='right', weight='bold', rotation=-45)

    c = 0
    for g in metadata['Groupby'].unique():
        n = sum(metadata['Groupby'] == g)
        ax.plot([0.7, 0.7], [c - 0.6, c + n - 0.6], color='black')
        plt.text(0.85, c - 0.6 + n / 2, '{}'.format(g), va='center')
        c = c + n + 1

    y1[y1 > 0] = 0

    ax.barh(r1[v_rt], y1[v_rt], height=barWidth, color=colors[0], alpha=0.65)
    ax.barh(r1[v_ax], y1[v_ax], height=barWidth, color=colors[1], alpha=0.65)
    ax.barh(r2, y2, height=3 * barWidth / 4, color="gray", alpha=0.5)

    legend_labels = ["WBRT patients\nPrimary cancer diagnosis",
                     "AGuIX patients\nPrimary cancer diagnosis"]

    ax.barh(np.nan, np.nan, color='gray', alpha=0.5, label="Diagnosis of brain metastases")
    ax.barh(np.nan, np.nan, color=colors[0], label=legend_labels[0], alpha=0.65)
    ax.barh(np.nan, np.nan, color=colors[1], label=legend_labels[1], alpha=0.65)
    ax.plot(np.nan, np.nan, '*', color='black', label='Surgery')
    ax.plot(np.nan, np.nan, '^', color='black', label='Stereotactic radiotherapy')
    ax.plot(np.nan, np.nan, color=color_lst[0], label='Immunotherapy')
    ax.plot(np.nan, np.nan, color=color_lst[1], label='Chemo/targeted therapy')

    ax.set_yticks(r1)
    ax.set_yticklabels(list(metadata['Patient'][v].values))

    ax.set_xlabel('Time (years) before start of WBRT (past 10 years)')
    ax.set_ylabel('Patients (n = {})'.format(v.sum()))

    ax.set_xlim([-10, 0.75])
    ax.set_ylim([r2[0] - 2 * barWidth, r2[-1] + 2 * barWidth])

    figure.config()
    ax.grid(True, which='major', axis='x', linestyle='--')
    ax.grid(False, axis='y')
    plt.legend(loc="upper left", bbox_to_anchor=(-0.4, 0.95))

    # TODO à corriger le nom de la variable
    list_patient = {"list_patient": metadata['Patient'].unique(), "r2": r2, "y2": y2, 'v': v}
    figure_swimmer = swimmer_plot(database, groupby=None, col_groups=None, expected=False, list_patient=list_patient,
                                  options=options, **kwargs)

    fig = {'Medical history': figure, 'Swimmer plot': figure_swimmer}

    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Medical_history_plot.png'))

    return fig.get(choice, None)
