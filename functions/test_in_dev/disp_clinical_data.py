import datetime
import os
import re
from itertools import compress

from math import *
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import proportional_hazard_test
from matplotlib import pyplot as plt
from collections import Counter

from scipy import stats
from zepid.graphics import EffectMeasurePlot

from scipy.stats import fisher_exact, mannwhitneyu
from scipy import stats
from scipy.integrate import quad

from clinlib.displaying import Figure
from functions.utils.compute_metadata import compute_gpa, compute_ongoing_treatments

pd.options.mode.chained_assignment = None
sns.set(color_codes=False)


def disp_population_summary(database, plot='Demography'):
    # 'plot' argument is: 'Demography', 'Pathology', or 'History'
    metadata = database.get_metadata(which='randomized').dropna(how='all')

    ll = ['Treatment by immunotherapy', 'Chemotherapy/Targeted therapy', 'Number of treatment line(s)',
          'History of local intracranial treatment', 'Corticosteroids',
          'Dates Chemotherapy/Targeted Therapy line 1: End',
          'Dates Chemotherapy/Targeted Therapy line 2: End',
          'Dates Chemotherapy/Targeted Therapy line 3: End',
          'Dates Chemotherapy/Targeted Therapy line 4: End',
          'Dates Chemotherapy/Targeted Therapy line 5: End',
          'Dates Chemotherapy/Targeted Therapy line 6: End',
          'Dates Immunotherapy 1: End',
          'Dates Immunotherapy 2: End',
          'Dates Immunotherapy 3: End']
    metadata = database.merge_metadata(metadata, ll)

    # Only for 'Cancer type', need to regroup categories and for 'Center', format font
    for j in metadata.index:
        if isinstance(metadata['Cancer type'][j], str):
            metadata['Cancer type'][j] = re.split('[ ;:]', metadata['Cancer type'][j])[0].title()
        if isinstance(metadata['Center'][j], str):
            metadata['Center'][j] = metadata['Center'][j].title()

    if plot == 'Demography':
        list_dem_data = ['Center', 'Gender', 'Age']
        list_titles = ['Center', 'Gender', 'Age']
    if plot == 'Pathology':
        list_dem_data = ['Cancer type', 'Presence of extracranial metastases at inclusion', 'ECOG PS']
        list_titles = ['Cancer type', 'Presence of ECM', 'ECOG PS']
    if plot == 'History':
        list_dem_data = ['Treatment by immunotherapy', 'Chemotherapy/Targeted therapy',
                         'History of local intracranial treatment', 'Corticosteroids']
        list_titles = ['Immunotherapy', 'Chemotherapy /\ntargeted therapy', 'Local intracranial\ntreatment',
                       'Corticoids']

    list_group = ['WBRT', 'AGuIX']

    figure = Figure(len(list_dem_data) * len(list_group), nb_columns=2)
    figure.set_figsize((1, 0.6))
    axs = figure.get_axes()
    colors = figure.get_colors()
    colors = colors + colors

    for i in range(len(list_dem_data)):
        for j in range(len(list_group)):
            ax = axs[i][j]

            data = metadata[metadata['Group'] == list_group[j]][list_dem_data[i]]

            if list_dem_data[i] == 'Chemotherapy/Targeted therapy':
                treat = metadata[metadata['Group'] == list_group[j]][
                    ['Dates Chemotherapy/Targeted Therapy line 1: End',
                     'Dates Chemotherapy/Targeted Therapy line 2: End',
                     'Dates Chemotherapy/Targeted Therapy line 3: End',
                     'Dates Chemotherapy/Targeted Therapy line 4: End',
                     'Dates Chemotherapy/Targeted Therapy line 5: End',
                     'Dates Chemotherapy/Targeted Therapy line 6: End']]
                treat = treat.replace('Ongoing ', 'Ongoing')
                data[(data == 'Yes') & (treat == 'Ongoing').any(axis=1)] = 'Yes (ongoing)'

            if list_dem_data[i] == 'Treatment by immunotherapy':
                treat = metadata[metadata['Group'] == list_group[j]][['Dates Immunotherapy 1: End',
                                                                      'Dates Immunotherapy 2: End',
                                                                      'Dates Immunotherapy 3: End']]
                treat = treat.replace('Ongoing ', 'Ongoing')
                data[(data == 'Yes') & (treat == 'Ongoing').any(axis=1)] = 'Yes (ongoing)'

            if plot == 'History':
                labels = sorted(list(set(data.dropna())), reverse=False)
                data = [(data == l).sum() for l in labels]
            else:
                if list_dem_data[i] == 'Age':
                    data = ['< 50' if d < 50 else '50-60' if d < 60 else '60-70' if d < 70 else '> 70' for d in
                            data / 365]
                    labels = list(set(data))
                    data = [data.count(l) for l in labels]
                else:
                    labels = list(metadata[list_dem_data[i]].dropna().unique())
                    data = [(data == l).sum() for l in labels]

            ax.pie(list(compress(data, [False if s == 0 else True for s in data])),
                   labels=list(compress(labels, [False if s == 0 else True for s in data])), autopct='%1.1f%%',
                   shadow=True, startangle=90, colors=list(compress(colors, [False if s == 0 else True for s in data])))
            ax.axis('equal')
            if i == 0:
                if j == 0:
                    ax.set_title('WBRT (n=' + str((metadata['Group'] == list_group[j]).sum()) + ')', fontweight="bold")
                if j == 1:
                    ax.set_title(
                        'AGuIX + WBRT (n=' + str((metadata['Group'] == list_group[j]).sum()) + ')', fontweight="bold")
            if j == 0:
                ax.set_ylabel(list_titles[i], fontweight="bold")

    figure.config()
    for i in range(len(list_dem_data)):
        for j in range(len(list_group)):
            try:
                axs[i][j].get_legend().remove()
            except:
                pass
    figure.save(os.path.join(database.folders['figures'], 'Population_Data_{}.png'.format(plot)))
    return figure


def disp_kaplan_meier(database, plot='OS', followup_time=13, cutoff_date=None, t0='Start WBRT', population='PP',
                      all=False, adjust_ipfs=False):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA crf'] = metadata['DS-GPA']
    metadata['DS-GPA'], metadata['Expected'] = compute_gpa(database.folders['data'], metadata)
    metadata = database.merge_metadata(metadata, 'Treatment by immunotherapy')
    metadata = pd.concat(
        (metadata, compute_ongoing_treatments(database, metadata).replace([True, False, np.nan], ['Yes', 'No', ''])),
        axis=1)
    clinic = pd.read_excel(database.resources['clinic'], skiprows=range(4), engine='openpyxl').dropna(how='all', axis=0)
    metadata = database.merge_metadata(metadata, clinic[[
        'Histology', 'If Lung cancer, precise:', 'If Breast cancer, precise: HER2 overexpressed', 'Corticosteroids',
        'History of local intracranial treatment', 'Stereotactic radiotherapy (SR) of brain metastasis(es)']])

    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'].values, 'Center': metadata['Center'].values, 'Group': metadata['Group'].values,
         'Cancer': metadata['Cancer type'].values, 'Age': metadata['Age'], 'ECOG': metadata['ECOG PS'],
         'DS-GPA': metadata['DS-GPA'].values, 'DS-GPA crf': metadata['DS-GPA crf'].values,
         'Immunotherapy': metadata['Treatment by immunotherapy'].values,
         'Chemotherapy': metadata['Ongoing chemotherapy/targeted therapy'].replace(['No', 'Yes'], [False, True]),
         'AGuIX injection': metadata['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata['Start WBRT'].values, 'Randomization': metadata['Randomization'].values,
         'Death': metadata['Death date (during study)'].values, 'End': metadata['End of follow-up date'].values,
         'Exit': metadata['Study exit date'].values,
         'ECM': metadata['Presence of extracranial metastases at inclusion'].replace(['No', 'Yes'], [False, True]),
         'Cause': metadata['Cause of death'], 'Expected': metadata['Expected'],
         'Histology': metadata['Histology'], 'Lung': metadata['If Lung cancer, precise:'],
         'Breast': metadata['If Breast cancer, precise: HER2 overexpressed'],
         'Corticoids': metadata['Corticosteroids'].replace(['No', 'Yes', ''], [False, True, np.nan]),
         'Prior IC': metadata['History of local intracranial treatment'].replace(['No', 'Yes', ''],
                                                                                 [False, True, np.nan]),
         'SRT': metadata['Stereotactic radiotherapy (SR) of brain metastasis(es)'].replace(['No', 'Yes', ''],
                                                                                           [False, True, np.nan]),
         }).dropna(how='all')

    metadata['Immunotherapy'] = [
        True if metadata['Immunotherapy'][i].find('Yes') >= 0 else False if metadata['Immunotherapy'][i].find(
            'No') >= 0 else np.nan for i in range(len(metadata))]
    metadata['AGuIX injection'] = [
        metadata['Start WBRT'][i] if np.isnat(metadata['AGuIX injection'].values[i]) else
        metadata['AGuIX injection'][i] for i in range(len(metadata))]
    metadata['Cause'] = metadata['Cause'].replace(
        ['Intracranial progression ', 'Extracranial progression ', 'Intra and extra cranial progression '],
        ['IP+', 'IP-', 'IP+'])

    for i in metadata.index:
        if not isinstance(metadata['Start WBRT'][i], datetime.datetime):
            metadata = metadata.drop(i, axis=0)
        if not isinstance(metadata['Group'][i], str):
            metadata = metadata.drop(i, axis=0)

    # Cantype subgroups
    metadata['Histology'] = metadata['Histology'].replace(np.nan, '')
    metadata['Lung'] = metadata['Lung'].replace(np.nan, '')

    for i in metadata.index:
        if 'lung' in metadata['Histology'][i].lower():
            if 'small cell' in metadata['Lung'][i].lower():
                metadata.loc[i, 'Histology'] = 'Lung: Small cells'
            elif metadata['Lung'][i] == '':
                metadata.loc[i, 'Histology'] = 'Lung: ?'
            else:
                metadata.loc[i, 'Histology'] = 'Lung: NSCLC'

        elif 'breast' in metadata['Histology'][i].lower():
            if metadata['Breast'][i] == 'Yes':
                metadata.loc[i, 'Histology'] = 'Breast: HER2+'
            elif metadata['Breast'][i] == 'No':
                metadata.loc[i, 'Histology'] = 'Breast: HER2-'
            else:
                metadata.loc[i, 'Histology'] = 'Breast: HER2?'

        elif 'kidney' in metadata['Histology'][i].lower():
            metadata.loc[i, 'Histology'] = 'Kidney'
        elif 'melanoma' in metadata['Histology'][i].lower():
            metadata.loc[i, 'Histology'] = 'Melanoma'
        elif 'pancreas' in metadata['Histology'][i].lower():
            metadata.loc[i, 'Histology'] = 'Pancreas'
        elif np.array([c in metadata['Histology'][i].lower() for c in ['uterine', 'ovary', 'pelvic']]).any():
            metadata.loc[i, 'Histology'] = 'Genital'
        elif 'colon' in metadata['Histology'][i].lower():
            metadata.loc[i, 'Histology'] = 'Colon'
        elif 'oesophagus' in metadata['Histology'][i].lower():
            metadata.loc[i, 'Histology'] = 'Oesophagus'
        else:
            metadata.loc[i, 'Histology'] = 'Other'

    # if cutoff_date is None:
    #     if database.cutoff_date is not None:
    #         cutoff_date = database.cutoff_date
    #     else:
    #         cutoff_date = datetime.datetime.now()
    # else:
    #     cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    if population == 'PP':
        metadata = metadata[np.isnat(metadata['Exit'])]

    v = ~np.isnat(metadata['End'])

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoff_date)
    metadata['End'] = metadata['End'].fillna(cutoff_date)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'center': metadata['Center'], 'group': metadata['Group'],
         'immuno': metadata['Immunotherapy'], 'cancer': metadata['Cancer'], 'gpa': metadata['DS-GPA'],
         'gpa crf': metadata['DS-GPA crf'], 'age': metadata['Age'], 'ecog': metadata['ECOG'],
         'chemo': metadata['Chemotherapy'],
         'ecm': metadata['ECM'], 'cause': metadata['Cause'], 'expected': metadata['Expected'],
         'time': metadata['End'], 'event': event, 'start': metadata[t0], 'histo': metadata['Histology'],
         'corticoids': metadata['Corticoids'], 'ic': metadata['Prior IC'], 'srt': metadata['SRT']})
    data['time'] = (data['time'] - metadata[t0]).dt.total_seconds() / 3600 / 24

    # data.loc[~(data['cause'] == 'IP+'), 'event'] = False

    v = v[~(data.time.isna()) & (data['time'] >= 0)]
    data = data[~(data.time.isna()) & (data['time'] >= 0)]

    data['time'] = data['time'] / (365 / 12)

    rt = np.array([True if x.lower() == 'wbrt' else False for x in data['group']])

    if plot == 'iPFS':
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
                    tt = (inf if (tt.find('M12') >= 0) else 12 if (tt.find(
                        'M9') >= 0) else 9 if tt == 'M6' else 6 if tt == 'M3' else 3 if tt == 'W6' else 1.5)
                    if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > tt:
                        data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = tt
                        data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False
                        # if data.at[data[data['patient'] == patients[p].id].index[0], 'event']:
                        #     if metadata[metadata['Patient'] == patients[p].id]['Cause'].values[
                        #         0] == 'Intracranial progression ':
                        #         data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = tt
                        #     elif metadata[metadata['Patient'] == patients[p].id]['Cause'].values[
                        #         0] == 'Intra and extra cranial progression ':
                        #         data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = np.mean(
                        #             [data.at[data[data['patient'] == patients[p].id].index[0], 'time'], tt])
                        #     elif metadata[metadata['Patient'] == patients[p].id]['Cause'].values[0] == np.nan:
                        #         if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > tt:
                        #             data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = 1.5
                        #             data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False
            else:
                if adjust_ipfs:
                    if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > 1.5:
                        data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = 1.5
                        data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False
                    # if data.at[data[data['patient'] == patients[p].id].index[0], 'event']:
                    #     if metadata[metadata['Patient'] == patients[p].id]['Cause'].values[0] == 'Intracranial progression ':
                    #         data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = 1.5
                    #     elif metadata[metadata['Patient'] == patients[p].id]['Cause'].values[
                    #         0] == 'Intra and extra cranial progression ':
                    #         data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = np.mean(
                    #             [data.at[data[data['patient'] == patients[p].id].index[0], 'time'], 1.5])
                    #     elif metadata[metadata['Patient'] == patients[p].id]['Cause'].values[0] == np.nan:
                    #         if data.at[data[data['patient'] == patients[p].id].index[0], 'time'] > 1.5:
                    #             data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = 1.5
                    #             data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = False

        if adjust_ipfs:
            for pat in all_pat:
                if data.at[data[data['patient'] == pat].index[0], 'time'] > 1.5:
                    data.at[data[data['patient'] == pat].index[0], 'time'] = 1.5
                    data.at[data[data['patient'] == pat].index[0], 'event'] = False
                # if data.at[data[data['patient'] == pat].index[0], 'event']:
                #     if metadata[metadata['Patient'] == pat]['Cause'].values[0] == 'Intracranial progression ':
                #         data.at[data[data['patient'] == pat].index[0], 'time'] = 1.5
                #     elif metadata[metadata['Patient'] == pat]['Cause'].values[0] == 'Intra and extra cranial progression ':
                #         data.at[data[data['patient'] == pat].index[0], 'time'] = np.mean(
                #             [data.at[data[data['patient'] == pat].index[0], 'time'], 1.5])
                #     elif metadata[metadata['Patient'] == patients[p].id]['Cause'].values[0] == np.nan:
                #         if data.at[data[data['patient'] == pat].index[0], 'time'] > 1.5:
                #             data.at[data[data['patient'] == pat].index[0], 'time'] = 1.5
                #             data.at[data[data['patient'] == pat].index[0], 'event'] = False

    data['time'].loc[data['time'] > followup_time] = followup_time
    v = (v | data['event'])

    kmf_rt = KaplanMeierFitter(alpha=0.05)
    kmf_rt.fit(data['time'][rt], data['event'][rt], label='WBRT (n={})'.format(rt.sum()))
    kmf_ax = KaplanMeierFitter(alpha=0.05)
    kmf_ax.fit(data['time'][~rt], data['event'][~rt], label='AGuIX+WBRT (n={})'.format((~rt).sum()))

    from lifelines.statistics import logrank_test
    nb = 1
    results_all = logrank_test(np.repeat(data['time'][rt], nb), np.repeat(data['time'][~rt], nb),
                               event_observed_A=np.repeat(data['event'][rt], nb),
                               event_observed_B=np.repeat(data['event'][~rt], nb))

    # df = data[['group', 'time', 'event']].replace('AGuIX', 1).replace('WBRT', 0).replace(True, 1).replace(False, 0)
    # cph = CoxPHFitter()
    # cph.fit(df[['group', 'time', 'event']], duration_col='time', event_col='event')
    # proportional_hazard_test(fitted_cox_model=cph, training_df=df[['group', 'time', 'event']],
    #                          time_transform='log').p_value[0]
    # cph.check_assumptions(df[['group', 'time', 'event']], p_value_threshold=0.05) # swho_plots=True
    # http://eprints.lse.ac.uk/84988/1/06_ParkHendry2015-ReassessingSchoenfeldTests_Final.pdf

    if all:
        # Projection 100 patient: 50/50
        n = 100

        n = round(n / 2)
        t_rt_sim = np.tile(data['time'][rt & v], 100)
        e_rt_sim = np.tile(data['event'][rt & v], 100)
        t_ax_sim = np.tile(data['time'][~rt & v], 100)
        e_ax_sim = np.tile(data['event'][~rt & v], 100)

        rep = 1000  # TODO: 1000 prefered
        idx_rt = np.arange(len(t_rt_sim))
        idx_ax = np.arange(len(t_ax_sim))
        pval = np.array([np.nan] * rep)
        for i in range(rep):
            np.random.shuffle(idx_rt)
            np.random.shuffle(idx_ax)

            results = logrank_test(t_rt_sim[idx_rt[:n]], t_ax_sim[idx_ax[:n]],
                                   event_observed_A=e_rt_sim[idx_rt[:n]], event_observed_B=e_ax_sim[idx_ax[:n]])
            pval[i] = results.p_value

        # results.print_summary()
        print('Projection to {} patients (50/50): p={:.2f}+/-{:.2f}'.format(2 * n, pval.mean(), pval.std()))

    # Compute p-values at different times
    # times = [1.5, 3, 4.5, 6, 7.5, 9, 12]
    # pvalues = [survival_difference_at_fixed_point_in_time_test(i, kmf_rt, kmf_ax).p_value for i in times]
    #
    # figure = Figure(1)
    # ax = figure.get_axes()[0, 0]
    # ax.axis('tight')
    # ax.axis('off')
    # ax.table(cellText=[['%1.2f' % i for i in pvalues]], rowLabels=['p-value'],
    #          colLabels=['{} months'.format(i) for i in times], loc='bottom')
    # figure.config()
    # figure.save(os.path.join(database.folders['figures'], 'KaplanMeier_pvalues.png'))

    # Apply Cox model for the estimation of HR
    data['group'][data['group'] == 'WBRT'] = 0
    data['group'][data['group'] == 'AGuIX'] = 1
    cph = CoxPHFitter()
    cph = cph.fit(data[['group', 'time', 'event']], duration_col='time', event_col='event')

    # TODO: temp
    # data = data[['group', 'time', 'event', 'cancer', 'ecm', 'gpa', 'chemo', 'ic', 'corticoids']].dropna()
    # data['gpa'][data['gpa'] <= 1] = 0
    # data['gpa'][data['gpa'] > 1] = 1
    # data['cancer'][~((data['cancer'] == 'Lung') | (data['cancer'] == 'Breast'))] = 0
    # data['cancer'][data['cancer'] == 'Lung'] = 1
    # data['cancer'][data['cancer'] == 'Breast'] = 2
    # cph = cph.fit(data[['group', 'time', 'event', 'cancer', 'ecm', 'gpa', 'chemo', 'ic', 'corticoids']].dropna(),
    #               duration_col='time', event_col='event')

    # IDDI bayesian analysis
    mn = np.log(cph.hazard_ratios_[0])
    D = (100 - v.sum()) * (1 - (kmf_rt.predict(12) + kmf_ax.predict(12)) / 2)
    sd_prior = (4 * (1 / (kmf_rt.event_observed.sum() + kmf_ax.event_observed.sum()))) ** .5
    sd_pred = (4 * (1 / (kmf_rt.event_observed.sum() + kmf_ax.event_observed.sum()) + 1 / round(D))) ** .5

    def normal_distribution_function(x):
        return stats.norm.pdf(x, mn, sd_prior)

    prob_prior = 100 * quad(normal_distribution_function, -np.inf, 0)[0]

    def normal_distribution_function(x):
        return stats.norm.pdf(x, mn, sd_pred)

    prob_pred = 100 * quad(normal_distribution_function, -np.inf, 0)[0]

    # All
    figure = Figure()
    colors = figure.get_colors()
    ax = figure.get_axes()[0, 0]

    ax.plot([np.nan], [np.nan], color='w', linewidth=0,
            label='Median follow-up times:\n{:.2f} (WBRT) / {:.2f} (AGuIX+WBRT)'.format(data['time'][rt].median(),
                                                                                        data['time'][~rt].median()))
    ax.plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.7, label=(
        'Median iPFS time (miPFST)' if plot == 'iPFS' else 'Median survival time (mST)'))

    leg = ('miPFST' if plot == 'iPFS' else 'mST')
    lab = ('>{}'.format(followup_time) if kmf_rt.median_survival_time_ > followup_time else '{:.2f}'.format(
        kmf_rt.median_survival_time_))
    kmf_rt.plot_survival_function(ax=ax, ci_show=True, show_censors=True, color=colors[0],
                                  label='WBRT (n={}): {}= {}'.format(rt.sum(), leg, lab))
    lab = ('>{}'.format(followup_time) if kmf_ax.median_survival_time_ > followup_time else '{:.2f}'.format(
        kmf_ax.median_survival_time_))
    kmf_ax.plot_survival_function(ax=ax, ci_show=True, show_censors=True, color=colors[1],
                                  label='AGuIX+WBRT (n={}): {}= {}'.format((~rt).sum(), leg, lab))
    ax.fill_between([np.nan], [np.nan], color="gray", alpha=0.7, label="95% confidence interval")

    ax.plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
    ax.plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
    ax.plot([np.nan], [np.nan], '.', color='k', label='Censored patients')

    # ax.plot(np.nan, np.nan, '-', color='k',
    #         label='Log-rank test: p={:.2f} (n={})\nwith censored: p={:.2f} (n={})'.format(results.p_value, v.sum(),
    #                                                                                       results_all.p_value,
    #                                                                                       len(rt)))
    # ax.plot(np.nan, np.nan, '-', color='k',
    #         label='Hazard ratio: HR={:.2f} (n={})'.format(cph.hazard_ratios_[0], len(rt)))
    # ax.plot(np.nan, np.nan, '-', color='k', label='Log-rank test: p={:.2f} (n={})'.format(results_all.p_value, len(rt)))
    ax.lines[2].set_marker('.')
    ax.lines[2].set_markeredgewidth(0)
    ax.lines[2].set_markersize(12)
    ax.lines[2].set_alpha(0.5)
    ax.lines[4].set_marker('.')
    ax.lines[4].set_markeredgewidth(0)
    ax.lines[4].set_markersize(12)
    ax.lines[4].set_alpha(0.5)

    ax.set_xlabel('Time (months)')
    ax.set_ylabel('Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')
    ax.set_xlim([0, 12])
    ax.set_ylim([0, 1.05])
    figure.figure.set_figheight(figure.figure.get_figwidth())

    ax.set_xticks([0, 1.5, 3, 6, 9, 12])
    ax.set_xticklabels([0, 1.5, 3, 6, 9, 12])
    add_at_risk_counts(kmf_rt, kmf_ax, ax=ax, xticks=[0, 1.5, 3, 6, 9, 12])

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'KaplanMeier_{}.png'.format(plot)))

    if all:
        # Percentage
        fig = Figure(6, nb_columns=3)
        fig.set_figsize((0.6, 0.6))
        axs = fig.get_axes()

        ll = [1.5, 3, 6]
        lll = ['W6', 'M3', 'M6']
        for i in range(len(ll)):
            v = data['event'] | (data['time'] > ll[i])

            d = [(data['time'].values[v & rt] < ll[i]).sum(), (data['time'].values[v & rt] >= ll[i]).sum()]
            axs[0, i].pie(d, autopct='%1.1f%%', shadow=True, startangle=90)

            d = [(data['time'].values[v & ~rt] < ll[i]).sum(), (data['time'].values[v & ~rt] >= ll[i]).sum()]
            axs[1, i].pie(d, autopct='%1.1f%%', shadow=True, startangle=90)

            axs[0, i].set_title('{} (n={}/{})'.format(lll[i], (v & rt).sum(), (v & ~rt).sum()), fontweight="bold")

        axs[0, 0].set_ylabel('WBRT', fontweight="bold")
        axs[1, 0].set_ylabel('AGuIX+WBRT', fontweight="bold")

        axs[0, 0].legend(['Died', 'Alive'])

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_6-month_survival_{}.png'.format(plot)))
        fig.close()

        # By histo
        histos = ['Lung']

        fig = Figure(len(histos) + 1)
        axs = fig.get_axes()[0]

        rcc = np.array([False] * len(rt))
        for i in range(len(histos) + 1):
            if i < len(histos):
                rc = np.array([True if x == histos[i] else False for x in data['cancer']])
                rcc = rcc | rc
            else:
                rc = ~rcc

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            lab = ('>{}'.format(followup_time) if kmf_rt.median_survival_time_ > followup_time else '{:.2f}'.format(
                kmf_rt.median_survival_time_))
            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={}): mST= {}'.format((rt & rc).sum(), lab))
            lab = ('>{}'.format(followup_time) if kmf_ax.median_survival_time_ > followup_time else '{:.2f}'.format(
                kmf_ax.median_survival_time_))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={}): mST= {}'.format((~rt & rc).sum(), lab))

            results_all = logrank_test(np.repeat(data['time'][rt & rc], nb), np.repeat(data['time'][~rt & rc], nb),
                                       event_observed_A=np.repeat(data['event'][rt & rc], nb),
                                       event_observed_B=np.repeat(data['event'][~rt & rc], nb))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')
            # axs[i].plot(np.nan, np.nan, '-', color='k',
            #             label='Log-rank test: p={:.2f} (n={})'.format(results_all.p_value, rc.sum()))

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)
            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')
            if i < len(histos):
                axs[i].set_title('Histology: ' + histos[i])
            else:
                axs[i].set_title('Others')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byHisto_{}.png'.format(plot)))
        fig.close()

        # By DS-GPA
        fig = Figure(2)
        axs = fig.get_axes()[0]
        threshold = 1

        for i in range(2):
            if i == 0:
                rc = data['gpa'] <= threshold
                rc = data['gpa'] <= 1
            if i == 1:
                rc = data['gpa'] > threshold
                rc = data['gpa'] > 1

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format(((~rt & rc)).sum()))

            results_all = logrank_test(np.repeat(data['time'][rt & rc], nb), np.repeat(data['time'][~rt & rc], nb),
                                       event_observed_A=np.repeat(data['event'][rt & rc], nb),
                                       event_observed_B=np.repeat(data['event'][~rt & rc], nb))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')
            # axs[i].plot(np.nan, np.nan, '-', color='k',
            #             label='Log-rank test: p={:.2f} (n={})'.format(results_all.p_value, rc.sum()))
            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)

            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')
            if i == 0:
                axs[i].set_title('DS-GPA <= ' + str(threshold))
            if i == 1:
                axs[i].set_title('DS-GPA > ' + str(threshold))

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byDSGPA_{}.png'.format(plot)))
        fig.close()

        # By Center
        centers = metadata['Center'].unique()
        ll = np.empty(len(centers))
        for c in range(len(centers)):
            ll[c] = len(metadata[metadata['Center'] == centers[c]])
        centers = centers[ll > 6]

        fig = Figure(len(centers), nb_columns=len(centers))
        axs = fig.get_axes()[0]

        for i in range(len(centers)):
            rc = data['center'] == centers[i]

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format(((~rt & rc)).sum()))

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)
            for j in ([0, 2] if len(axs[i].lines) == 5 else [1]):
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            axs[i].set_title(centers[i])

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byCenter_{}.png'.format(plot)))
        fig.close()

        # If they receive chemo at inclusion
        fig = Figure(2)
        axs = fig.get_axes()[0]

        for i in range(2):
            if i == 0:
                rc = data['chemo'] == False
            if i == 1:
                rc = data['chemo'] == True

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format(((~rt & rc)).sum()))

            results_all = logrank_test(np.repeat(data['time'][rt & rc], nb), np.repeat(data['time'][~rt & rc], nb),
                                       event_observed_A=np.repeat(data['event'][rt & rc], nb),
                                       event_observed_B=np.repeat(data['event'][~rt & rc], nb))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')
            # axs[i].plot(np.nan, np.nan, '-', color='k',
            #             label='Log-rank test: p={:.2f} (n={})'.format(results_all.p_value, rc.sum()))

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)
            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            if i == 0:
                axs[i].set_title('No chemo/targeted therapy\nat inclusion')
            if i == 1:
                axs[i].set_title('Ongoing chemo/targeted therapy\nat inclusion')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byChemo_{}.png'.format(plot)))
        fig.close()

        # If ECM at inclusion
        fig = Figure(3)
        axs = fig.get_axes()[0]

        for i in range(3):
            if i == 0:
                rc = data['ecm'] == False
                rc_g = rc
            if i == 1:
                rc = data['ecm'] == True
                rc_g = data['gpa'] > 1
            if i == 2:
                rc = data['ecm'] == True
                rc_g = data['gpa'] <= 1

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc & rc_g], data['event'][rt & rc & rc_g])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc & rc_g], data['event'][~rt & rc & rc_g])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc & rc_g).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format((~rt & rc & rc_g).sum()))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)

            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            if i == 0:
                axs[i].set_title('ECM-')
            if i == 1:
                axs[i].set_title('ECM+ / DS-GPA >1')
            if i == 2:
                axs[i].set_title('ECM+ / DS-GPA ≤1')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byECM_{}.png'.format(plot)))
        fig.close()

        # Custom subgroups
        fig = Figure(2)
        axs = fig.get_axes()[0]

        for i in range(2):
            if i == 0:
                rc = ((data['ecm'] == False) | (data['gpa'] > 1))  # | (data['chemo'] == False))
            if i == 1:
                rc = ~((data['ecm'] == False) | (data['gpa'] > 1))  # | (data['chemo'] == False))

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format((~rt & rc).sum()))

            cph = CoxPHFitter()
            cph = cph.fit(data[['group', 'time', 'event', 'corticoids', 'ic']][rc].dropna(),
                          duration_col='time', event_col='event')
            cph = cph.fit(data[['group', 'time', 'event']][rc].dropna(), duration_col='time', event_col='event')

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)

            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            # if i == 0:
            #     axs[i].set_title('ECM- or DS-GPA >1 or No TT')
            # if i == 1:
            #     axs[i].set_title('Others')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_CUSTOM_{}.png'.format(plot)))
        fig.close()

        # If cause of death is related to intracranial progression
        fig = Figure(2)
        axs = fig.get_axes()[0]

        for i in range(2):
            if i == 0:
                rc = data['cause'] == 'IP-'
            if i == 1:
                rc = data['cause'] == 'IP+'

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX+WBRT (n={})'.format(((~rt & rc)).sum()))

            results_all = logrank_test(np.repeat(data['time'][rt & rc], nb), np.repeat(data['time'][~rt & rc], nb),
                                       event_observed_A=np.repeat(data['event'][rt & rc], nb),
                                       event_observed_B=np.repeat(data['event'][~rt & rc], nb))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')
            # axs[i].plot(np.nan, np.nan, '-', color='k',
            #             label='Log-rank test: p={:.2f} (n={})'.format(results_all.p_value, rc.sum()))

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)
            for j in [0, 2]:
                if (~data['event'][(rt if j == 0 else ~rt) & rc]).any():
                    axs[i].lines[j].set_marker('.')
                    axs[i].lines[j].set_markersize(12)
                    axs[i].lines[j].set_alpha(0.5)

            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            if i == 0:
                axs[i].set_title('IP-')
            if i == 1:
                axs[i].set_title('IP+')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byCause_{}.png'.format(plot)))
        fig.close()

        # Histology
        fig = Figure(2)
        axs = fig.get_axes()[0]

        for i in range(2):
            if i == 0:
                rc = (data['cancer'] == 'Breast') | (data['cancer'] == 'Lung')
                rc = data['histo'] == 'Lung: NSCLC'
            elif i == 1:
                rc = data['cancer'] == 'Lung'

            kmf_rt = KaplanMeierFitter(alpha=0.05)
            kmf_rt.fit(data['time'][rt & rc], data['event'][rt & rc])
            kmf_ax = KaplanMeierFitter(alpha=0.05)
            kmf_ax.fit(data['time'][~rt & rc], data['event'][~rt & rc])

            kmf_rt.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[0],
                                          label='WBRT (n={})'.format((rt & rc).sum()))
            kmf_ax.plot_survival_function(ax=axs[i], ci_show=False, show_censors=True, color=colors[1],
                                          label='AGuIX (n={})'.format((~rt & rc).sum()))

            axs[i].plot([kmf_rt.median_survival_time_, kmf_rt.median_survival_time_], [0, 0.5], '--', color=colors[0])
            axs[i].plot([kmf_ax.median_survival_time_, kmf_ax.median_survival_time_], [0, 0.5], '--', color=colors[1])
            axs[i].plot([np.nan], [np.nan], '.', color='k', label='Censored patients')
            cph = CoxPHFitter()
            cph = cph.fit(data[['group', 'time', 'event']][rc].dropna(), duration_col='time', event_col='event')

            axs[i].plot([0, followup_time], [0.5, 0.5], '--', color="black", alpha=0.8)

            for j in [0, 2]:
                axs[i].lines[j].set_marker('.')
                axs[i].lines[j].set_markersize(12)
                axs[i].lines[j].set_alpha(0.5)
            axs[i].set_xlim([0, followup_time])
            axs[i].set_ylim([0, 1.05])
            axs[i].set_xlabel('Time (months)')

            # if i == 0:
            #     axs[i].set_title('Breast')
            # if i == 1:
            #     axs[i].set_title('Lung')

        axs[0].set_ylabel(
            'Intracranial progression-free survival probability' if plot == 'iPFS' else 'Survival probability')

        fig.config()
        fig.save(os.path.join(database.folders['figures'], 'KM_byHisto2_{}.png'.format(plot)))
        fig.close()

    return figure


def disp_survival_times(database, cutoff_date=None, followup_time=12):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA'], metadata['Expected MST'] = compute_gpa(database.folders['data'], metadata)
    metadata = pd.DataFrame({'Patient': metadata['Patient'].values, 'Group': metadata['Group'].values,
                             'Cancer': metadata['Cancer type'].values, 'DS-GPA': metadata['DS-GPA'].values,
                             'MST': metadata['Expected MST'].values, 'Start': metadata['Start WBRT'].values,
                             'Death': metadata['Death date (during study)'].values}).dropna(how='all')

    for i in metadata.index:
        if not isinstance(metadata['Start'][i], datetime.datetime):
            metadata = metadata.drop(i, axis=0)
        if not isinstance(metadata['Group'][i], str):
            metadata = metadata.drop(i, axis=0)

    if cutoff_date is None:
        if database.cutoff_date is not None:
            cutoff_date = database.cutoff_date
        else:
            cutoff_date = datetime.datetime.now()
    else:
        cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoff_date)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'group': metadata['Group'], 'cancer': metadata['Cancer'],
         'gpa': metadata['DS-GPA'], 'mst': metadata['MST'], 'time': metadata['Death'], 'event': event})
    data['time'] = (data['time'] - metadata['Start']).dt.total_seconds() / 3600 / 24
    data['time'][data['time'] > 365] = 367
    data['time'] = data['time'] / 30.5
    data['mst'][data['mst'] > followup_time] = followup_time
    data['delta'] = data['time'] - data['mst']
    data['delta'][(data['event'] == False) & (data['time'] < followup_time)] = np.nan
    data = data[~(data.time.isna())]

    data = data.iloc[np.argsort(data['mst'].values)]

    figure = Figure(1)
    figure.set_figsize((1, 2))
    axs = figure.get_axes()[0]
    colors = figure.get_colors()

    data = data.sort_values('mst')
    v = ~data['mst'].isna()
    y1 = data['mst'][v]
    y2 = data['time'][v]

    barWidth = 0.4
    r1 = np.array(range(len(y1)))
    r2 = np.array([x + barWidth for x in r1])

    v_rt = [True if data['group'][p] == 'WBRT' else False for p in data[v].index]
    v_ax = [False if data['group'][p] == 'WBRT' else True for p in data[v].index]
    ev = data['event'][v].values | (data['time'][v].values > followup_time)
    axs[0].barh(r1, y1, height=barWidth, color=['gray' for i in y1], alpha=0.6)
    axs[0].barh(r2[v_rt & ev], y2[v_rt & ev], height=barWidth, color=colors[0])
    axs[0].barh(r2[v_rt & ~ev], y2[v_rt & ~ev], height=barWidth, color=colors[0], hatch='///')
    axs[0].barh(r2[v_ax & ev], y2[v_ax & ev], height=barWidth, color=colors[1])
    axs[0].barh(r2[v_ax & ~ev], y2[v_ax & ~ev], height=barWidth, color=colors[1], hatch='///')

    axs[0].set_yticks(range(len(y1)))
    axs[0].set_yticklabels(list(data['patient'][v].values))

    axs[0].set_xlabel('Survival times (months)')
    axs[0].set_ylabel('Patients (n={})'.format(v.sum()))
    axs[0].set_xlim([0, followup_time])

    # figure2 = Figure(1)
    # axs = figure2.get_axes()[0]
    #
    # rt = data['group'] == 'WBRT'
    #
    # sns.violinplot(ax=axs[0], x="group", y="delta", data=data, inner="quartile", order=['WBRT', 'AGuIX'])
    # sns.swarmplot(ax=axs[0], x="group", y="delta", data=data, color="white", edgecolor="gray", order=['WBRT', 'AGuIX'])
    # plt.text(0.35, axs[0].get_ylim()[1] * 1.1,
    #          'p = {:.2f}'.format(stats.mannwhitneyu(data[rt]['delta'].dropna(), data[~rt]['delta'].dropna())[1]))
    #
    # axs[0].set_xlabel(' ')
    # axs[0].set_ylabel('Survival time compared to MST')

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'Survival_times.png'))
    return figure


def disp_swimmer_plot(database, cutoff_date=None, followup_time=12, adjust=False):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA'], metadata['Expected MST'] = compute_gpa(database.folders['data'], metadata)
    metadata = pd.DataFrame({'Patient': metadata['Patient'].values, 'Group': metadata['Group'].values,
                             'Cancer': metadata['Cancer type'].values, 'DS-GPA': metadata['DS-GPA'].values,
                             'MST': metadata['Expected MST'].values, 'Start': metadata['Start WBRT'].values,
                             'Death': metadata['Death date (during study)'].values,
                             'Exit': metadata['Study exit date'].values,
                             'End of follow-up date': metadata['End of follow-up date'].values,
                             'Cause death': metadata['Cause of death'].values}).dropna(how='all')
    metadata = metadata[np.isnat(metadata['Exit'])]

    for i in metadata.index:
        if not isinstance(metadata['Start'][i], datetime.datetime):
            metadata = metadata.drop(i, axis=0)
        if not isinstance(metadata['Group'][i], str):
            metadata = metadata.drop(i, axis=0)

    if cutoff_date is None:
        if database.cutoff_date is not None:
            cutoff_date = database.cutoff_date
        else:
            cutoff_date = datetime.datetime.now()
    else:
        cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoff_date)
    metadata['Cause death'][~event] = 'Alive'

    metadata['Time'] = metadata['End of follow-up date'].fillna(cutoff_date)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'group': metadata['Group'], 'cancer': metadata['Cancer'],
         'gpa': metadata['DS-GPA'], 'mst': metadata['MST'], 'time': metadata['Time'], 'start': metadata['Start'],
         'cause': metadata['Cause death'], 'event': event,
         'follow': np.isnat(metadata['End of follow-up date'])})
    data['time'] = (data['time'] - metadata['Start']).dt.total_seconds() / 3600 / 24
    data['time'] = data['time'] / (365 / 12)

    data['follow'][data['time'] > followup_time] = False
    data['time'][data['time'] > followup_time] = followup_time
    data['mst'][data['mst'] > followup_time] = followup_time

    data['delta'] = data['time'] - data['mst']
    data['delta'][data['follow'] | (~data['event'] & (data['time'] < followup_time * 0.95))] = np.nan
    data = data[~(data.time.isna())]
    data = data[data['time'] >= 0].reset_index()

    # data = data.iloc[np.argsort(data['mst'].values)]

    figure = Figure(1)
    figure.set_figsize((1.5, 2.8))
    axs = figure.get_axes()[0]
    colors = figure.get_colors()

    # Group by ?
    data = data.sort_values(['cause', 'time']).reset_index(drop=True)

    data['mst'][data['mst'].isna()] = 0
    v = ~data['mst'].isna()
    y1 = data['mst'][v]
    y2 = data['time'][v]
    pats = data[v].reset_index(drop=True)

    barWidth = 0.5
    r2 = np.arange(len(y1))
    r1 = np.array([x - barWidth / 4 for x in r2])
    r2 = np.array([x + barWidth / 2 for x in r2])

    jumps = list(Counter(data['cause']).values())
    jumps.reverse()
    jumps = np.array(jumps).cumsum()
    for i in range(len(jumps) - 1):
        r1[-(jumps[i]):] = r1[-(jumps[i]):] + 1
        r2[-(jumps[i]):] = r2[-(jumps[i]):] + 1

    v_rt = np.array([True if data['group'][p] == 'WBRT' else False for p in data[v].index])
    v_ax = np.array([False if data['group'][p] == 'WBRT' else True for p in data[v].index])
    ev = np.array([~data['follow'][p] for p in data[v].index])

    axs[0].barh(r2[v_rt], y2[v_rt], height=barWidth, color=colors[0], alpha=0.65,
                label="WBRT patient survival\n(compared to expected: {:+.1f} months; n={})".format(
                    np.nanmedian(data['delta'][v_rt]), len(data['delta'][v_rt].dropna())))
    # np.nanmean(data['delta'][v_rt]), len(data['delta'][v_rt].dropna())))
    axs[0].plot(y2[v_rt & ~ev], r2[v_rt & ~ev], "_", color='black')
    axs[0].plot(y2[v_rt & ~ev] + 0.1, r2[v_rt & ~ev], ">", color='black')
    axs[0].barh(r2[v_ax], y2[v_ax], height=barWidth, color=colors[1], alpha=0.65,
                label="AGuIX+WBRT patient survival\n(compared to expected: {:+.1f} months; n={})".format(
                    np.nanmedian(data['delta'][v_ax]), len(data['delta'][v_ax].dropna())))
    # np.nanmean(data['delta'][v_ax]), len(data['delta'][v_ax].dropna())))
    axs[0].plot(y2[v_ax & ~ev], r2[v_ax & ~ev], "_", color='black')
    axs[0].plot(y2[v_ax & ~ev] + 0.1, r2[v_ax & ~ev], ">", color='black')
    axs[0].barh(r1, y1, height=barWidth / 2, color=['gray'] * len(y1), alpha=0.5,
                label="Expected survival (if available)")

    for p in range(len(r1)):
        t = -1
        if pats.loc[p]['patient'] + '.xlsx' in os.listdir(database.folders['data']):
            dat = pd.read_excel(os.path.join(database.folders['data'], pats.loc[p]['patient'] + '.xlsx'),
                                sheet_name='RECIST')
            if cutoff_date is not None:
                dat = dat[dat['Study'] <= cutoff_date]

            for i in ["W0_1h", "W0_4h", "Fr6"]:
                dat = dat[dat['Session'] != i]
            dat = dat.reset_index(drop=True)

            previous_resp = ''
            for s in range(1, len(dat['Session'])):
                resp = dat['mRECIST response'][s]
                if adjust:
                    t = (1.5 if dat['Session'][s] == 'W6' else 3 if dat['Session'][s] == 'M3' else
                    6 if dat['Session'][s] == 'M6' else 9 if dat['Session'][s] == 'M9' else
                    12 if dat['Session'][s] == 'M12' else -1)
                else:
                    t = (dat['Study'][s] - pats.loc[p]['start']).days / (365 / 12)

                if resp == 'PR':
                    axs[0].plot(t, r2[p], '.', color='green')
                if resp == 'CR':
                    axs[0].plot(t, r2[p], 'h', color='green')
                if resp == 'PD':
                    axs[0].plot(t, r2[p], '*', color='red')

                if ((resp == 'PR') | (resp == 'CR')) & ((previous_resp == 'PR') | (previous_resp == 'CR')):
                    axs[0].plot([prev_t, t], [r2[p], r2[p]], color='green')
                if (resp == 'PD') & (previous_resp == 'PD'):
                    axs[0].plot([prev_t, t], [r2[p], r2[p]], color='red')

                previous_resp = resp
                prev_t = t

            if t > 1:
                if (t < 2) & ((y2[p] - t) > 1.5):
                    axs[0].scatter(t + 1.5, r2[p], color='black', marker='$?$')
                elif (t >= 2) & ((y2[p] - t) > 3):
                    tt = [t + x for x in [3, 6, 9, 12] if x <= (y2[p] - t)]
                    axs[0].scatter(tt, [r2[p]] * len(tt), color='black', marker='$?$')
            # if (y2[p] > 12):
            #     axs[0].plot(12, r2[p], color='black', marker='$?$')

        else:
            tt = [x for x in [1.5, 3, 6, 9, 12] if x <= y2[p]]
            axs[0].scatter(tt, [r2[p]] * len(tt), color='black', marker='$?$')

    c = 0
    for i in range(len(data['cause'].unique())):
        c = c
        n = sum(data["cause"] == data['cause'].unique()[i])
        axs[0].plot([-0.2, - 0.2], [c - 0.1, c + n - 0.5], color='black')
        if data['cause'].unique()[i] == "Intra and extra cranial progression ":
            plt.text(-0.5, c + 0.2, '{}'.format("Intra and extra"), rotation=90)
        elif data['cause'].unique()[i] == "Intracranial progression ":
            plt.text(-0.5, c + 0.2, '{}'.format("Intra"), rotation=90)
        elif data['cause'].unique()[i] is np.nan:
            plt.text(-0.5, c + 0.2, '{}'.format("?"), rotation=90)
        else:
            plt.text(-0.5, c + 0.2, '{}'.format(data['cause'].unique()[i]), rotation=90)
        c = c + n + 1

    axs[0].plot(np.nan, np.nan, ">", color='black', label='Patient in follow-up')
    axs[0].plot(np.nan, np.nan, '.', color='green', label='Partial Response (PR)')
    axs[0].plot(np.nan, np.nan, 'h', color='green', label='Complete Response (CR)')
    axs[0].plot(np.nan, np.nan, color='green', label='Durable response')
    axs[0].plot(np.nan, np.nan, '*', color='red', label='Progressive Disease (PD)')
    axs[0].scatter(np.nan, np.nan, color='black', marker='$?$', label='Missing follow-up visit')
    axs[0].scatter(np.nan, np.nan, color='white',
                   label='Absence of response or progression\ncorresponds to a stabilization')

    axs[0].set_xticks([0, 1.5, 3, 6, 9, 12])
    axs[0].set_xticklabels(['0', '1.5 (W6)', '3 (M3)', '6 (M6)', '9 (M9)', '12 (M12)'])
    axs[0].set_yticks(r2)
    axs[0].set_yticklabels(list(data['patient'][v].values))

    axs[0].set_xlabel('Time (months) / Follow-up visit')
    axs[0].set_ylabel('Patients (n = {})'.format(v.sum()))
    axs[0].set_xlim([axs[0].get_xlim()[0], followup_time + 0.2])

    figure.config()
    axs[0].grid(True, which='major', axis='x', linestyle='--')
    axs[0].grid(False, axis='y')
    axs[0].legend(loc='center left', bbox_to_anchor=(1, 0.7))

    figure.save(os.path.join(database.folders['figures'], 'Swimmer_plot.png'))

    fig_supp = Figure(4, nb_columns=2)
    axs = fig_supp.get_axes()
    inner_colors = colors

    # axs[0, 0] = plt.subplot(321, projection='polar')
    # axs[1, 0] = plt.subplot(323, projection='polar')
    # axs[2, 0] = plt.subplot(325, projection='polar')

    for i in range(2):
        if i == 0:
            v = (data['cause'] == "Intracranial progression ") | (
                    data['cause'] == "Intra and extra cranial progression ")
            axs[i, 0].set_ylabel("Intracranial progression\n ")
        elif i == 1:
            v = (data['cause'] == "Extracranial progression ")
            axs[i, 0].set_ylabel("Extracranial progression\n ")
        else:
            v = (data['cause'] == "Alive") & (data['time'] > 12)
            axs[i, 0].set_ylabel("Ended follow-up alive\n ")

        dt = data['group'][v]

        axs[i, 0].pie([(dt == 'WBRT').sum(), (dt == 'AGuIX').sum()], labels=['WBRT', 'AGuIX'],
                      autopct='%1.1f%%', shadow=True, startangle=90)

        dt = data[v]
        dt = np.array(
            [[(dt[dt['group'] == 'WBRT']['delta'] >= 0).sum(), (dt[dt['group'] == 'WBRT']['delta'] < 0).sum()],
             [(dt[dt['group'] == 'AGuIX']['delta'] >= 0).sum(), (dt[dt['group'] == 'AGuIX']['delta'] < 0).sum()]])
        n = (dt[0].sum(), dt[1].sum())
        dt = np.array([list(dt[0] / dt[0].sum()), list(dt[1] / dt[1].sum())])
        # norm = dt / np.sum(dt) * 2 * np.pi
        # left = np.cumsum(np.append(0, norm.flatten()[:-1])).reshape(dt.shape)
        # size = 6
        #
        # # axs[i, 0] = plt.axes(polar=True)
        # axs[i, 0].bar(x=left[:, 0], width=norm.sum(axis=1), bottom=1 - size, height=size, color=colors, edgecolor='w',
        #               linewidth=1, align="edge")
        #
        # axs[i, 0].bar(x=left.flatten(), width=norm.flatten(), bottom=1 - 2 * size, height=size, color=inner_colors,
        #               edgecolor='w', linewidth=1, align="edge")
        #
        # # axs[i, 0].set_axis_off()
        # axs[i, 0].set_xticklabels(' ')
        # axs[i, 0].spines['polar'].set_visible(False)

        dt = 100 * dt
        bl = axs[i, 1].bar(['WBRT', 'AGuIX'], [dt[0, 0], dt[1, 0]])
        bl[0].set_color(colors[0])
        bl[1].set_color(colors[1])
        axs[i, 1].bar(['WBRT', 'AGuIX'], [dt[0, 1], dt[1, 1]], bottom=[dt[0, 0], dt[1, 0]], color=colors[7], alpha=0.6)
        axs[i, 1].set_xticks([0, 1])
        axs[i, 1].set_xticklabels(['WBRT (n={})'.format(n[0]), 'AGuIX (n={})'.format(n[1])])

        axs[i, 1].set_ylim([0, 100])
        if i == 1:
            axs[i, 1].set_ylabel('Proportion of patients that exceeded\nthe expected survival time (%)')
        else:
            axs[i, 1].set_ylabel(' ')

        # sns.violinplot(ax=axs[i, 1], x="group", y="delta", data=data[v], inner="quartile", order=['WBRT', 'AGuIX'])
        # sns.swarmplot(ax=axs[i, 1], x="group", y="delta", data=data[v], color="white", edgecolor="gray",
        #               order=['WBRT', 'AGuIX'])
        #
        # axs[i, 1].set_xlabel(' ')
        # if i == 1:
        #     axs[i, 1].set_ylabel('Expected survival - survival (months)')
        # else:
        #     axs[i, 1].set_ylabel(' ')

    fig_supp.config()
    for i in range(len(axs)):
        axs[i, 0].get_legend().remove()
    fig_supp.save(os.path.join(database.folders['figures'], 'Swimmer_plot_supp.png'))
    fig_supp.close()

    return figure


def compare_bm_nber(database):
    metadata = database.get_metadata()
    patients = database.get_patients()
    aguix = list(metadata['Group'])

    nb = pd.DataFrame(index=range(len(patients)), columns=['BM Nber', 'BM volume', 'Mean BM volume', 'Group'],
                      dtype=float)
    for p in range(len(patients)):

        data = patients[p].get_formated_data(['d+D', 'Volume'])

        if (not data['Diameter'].empty) & (not data['Volume'].empty):
            D = data['Diameter'].loc['Mean']
            volume = data['Volume'].loc['Mean']
            try:
                nb['BM Nber'][p] = len(D['Baseline'].index)
                nb['BM volume'][p] = volume['Baseline'].sum()
                nb['Mean BM volume'][p] = nb['BM volume'][p] / nb['BM Nber'][p]
                nb['Group'][p] = aguix[p]
            except:
                pass

    nb = nb.dropna()

    figure = Figure(4, nb_columns=2)
    axs = figure.get_axes()
    colors = figure.get_colors()

    rt = nb['Group'] == 'WBRT'

    lims = [round(np.percentile(nb['BM Nber'][rt], i)) for i in [0, 25, 50, 75, 100]]
    labels = ["{}<  <{}".format(lims[i - 1], lims[i]) for i in range(1, len(lims))]

    data = [((lims[i - 1] <= nb['BM Nber'][rt]) & (nb['BM Nber'][rt] < lims[i])).sum() for i in range(1, len(lims))]
    axs[0, 0].pie(list(compress(data, [False if s == 0 else True for s in data])),
                  labels=list(compress(labels, [False if s == 0 else True for s in data])), autopct='%1.1f%%',
                  shadow=True, startangle=90, colors=list(compress(colors, [False if s == 0 else True for s in data])))

    data = [((lims[i - 1] <= nb['BM Nber'][~rt]) & (nb['BM Nber'][~rt] < lims[i])).sum() for i in
            range(1, len(lims))]
    axs[0, 1].pie(list(compress(data, [False if s == 0 else True for s in data])),
                  labels=list(compress(labels, [False if s == 0 else True for s in data])), autopct='%1.1f%%',
                  shadow=True, startangle=90, colors=list(compress(colors, [False if s == 0 else True for s in data])))

    axs[0, 0].set_ylabel('Number of BM', fontweight="bold")

    lims = [round(np.percentile(nb['BM volume'][rt], i)) for i in [0, 25, 50, 75, 100]]
    labels = ["{}<  <{}cm3".format(lims[i - 1], lims[i]) for i in range(1, len(lims))]

    data = [((lims[i - 1] <= nb['BM volume'][rt]) & (nb['BM volume'][rt] < lims[i])).sum() for i in range(1, len(lims))]
    axs[1, 0].pie(list(compress(data, [False if s == 0 else True for s in data])),
                  labels=list(compress(labels, [False if s == 0 else True for s in data])), autopct='%1.1f%%',
                  shadow=True, startangle=90, colors=list(compress(colors, [False if s == 0 else True for s in data])))

    data = [((lims[i - 1] <= nb['BM volume'][~rt]) & (nb['BM volume'][~rt] < lims[i])).sum() for i in
            range(1, len(lims))]
    axs[1, 1].pie(list(compress(data, [False if s == 0 else True for s in data])),
                  labels=list(compress(labels, [False if s == 0 else True for s in data])), autopct='%1.1f%%',
                  shadow=True, startangle=90, colors=list(compress(colors, [False if s == 0 else True for s in data])))

    axs[1, 0].set_ylabel('Total BM volume', fontweight="bold")

    axs[0, 0].set_title(f'WBRT (n={str(rt.sum().sum())})', fontweight="bold")
    axs[0, 1].set_title(f'AGuIX WBRT (n=str((~rt).sum())', fontweight="bold")

    figure.config()
    for i in range(len(axs)):
        for j in range(len(axs)):
            axs[i, j].get_legend().remove()
    figure.save(os.path.join(database.folders['figures'], 'bm_numbers.png'))

    fig_supp = Figure(2)
    axs_supp = fig_supp.get_axes()[0]

    sns.boxplot(ax=axs_supp[0], x='Group', y='BM Nber', data=nb, showfliers=False, order=['WBRT', 'AGuIX'])
    # sns.swarmplot(ax=axs_supp[0], x='Group', y='BM Nber', data=nb, color="gray", size=2, edgecolor="gray", order=['WBRT', 'AGuIX'])
    sns.boxplot(ax=axs_supp[1], x='Group', y='BM volume', data=nb, showfliers=False, order=['WBRT', 'AGuIX'])

    axs_supp[0].set_ylabel('Number of brain metastases')
    axs_supp[1].set_ylabel('Total volume of brain metastases (cm3)')

    fig_supp.config()
    fig_supp.save(os.path.join(database.folders['figures'], 'bm_numbers_histo.png'))
    fig_supp.close()

    return figure


def compare_bm_sizes(database):
    metadata = database.get_metadata()
    patients = database.get_patients()
    aguix = list(metadata['Group'])

    sizes = np.array([])
    volumes = np.array([])
    group = np.array([])
    for p in range(len(patients)):
        data = patients[p].get_formated_data(['d+D', 'Volume'])

        try:
            if (not data['Diameter'].empty) & (not data['Volume'].empty):
                D = data['Diameter'].loc['Mean']
                vol = data['Volume'].loc['Mean']

                sizes = np.concatenate((sizes, D['Baseline'].values))
                volumes = np.concatenate((volumes, vol['Baseline'].values))
                group = np.concatenate((group, [aguix[p]] * len(D['Baseline'])))
        except:
            pass

    data = pd.DataFrame(data={"Group": group, "Sizes": volumes})

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]

    sns.violinplot(x="Group", y="Sizes", data=data, inner=None, order=['WBRT', 'AGuIX'])
    sns.swarmplot(x="Group", y="Sizes", data=data, color="white", edgecolor="gray", size=2, order=['WBRT', 'AGuIX'])

    ax.set_ylabel('Large axis size of BM (mm)')
    ax.set_ylim([0, ax.get_ylim()[1]])
    ax.set_title('(n=' + str((group == 'WBRT').sum()) + '/' + str((group == 'AGuIX').sum()) + ' BM)',
                 fontweight="bold")

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'bm_sizes.png'))
    return figure


def compare_medical_history(database):
    metadata = database.get_metadata()

    metadata = pd.concat((metadata, history_treatments(database, metadata)), axis=1)

    dates = ['Date of initial diagnosis', 'Date of initial diagnosis of brain metastases']
    metadata = database.merge_metadata(metadata, dates)

    lg = ['Dt chemotherapy/targeted therapy', 'Dt immunotherapy', 'Dt stereotactic RT', 'Dt surgery']
    for i in lg + dates:
        metadata.loc[metadata[i] == 0, i] = metadata.loc[metadata[i] == 0, 'Start WBRT']
        metadata[i] = (metadata[i].apply(pd.to_datetime) - metadata['Start WBRT'].apply(pd.to_datetime))
        for j in metadata.index:
            metadata.loc[j, i] = metadata.loc[j, i].days / 30.4
        metadata[i] = metadata[i].replace(np.datetime64('NaT'), np.nan)

    figure = Figure(2, nb_columns=1)
    axs = figure.get_axes().reshape(-1)
    colors = figure.get_colors()
    barWidth = 0.4

    nb = ['Nb chemotherapy/targeted therapy', 'Nb immunotherapy', 'Nb stereotactic RT', 'Nb surgery']
    x = np.arange(len(nb))
    y_rt = [(metadata[metadata['Group'] == 'WBRT'][i] > 0).sum() for i in nb]
    y_ax = [(metadata[metadata['Group'] == 'AGuIX'][i] > 0).sum() for i in nb]

    axs[0].bar(x - barWidth / 2, y_rt, width=barWidth, color=colors[0], alpha=1, label='WBRT')
    axs[0].bar(x + barWidth / 2, y_ax, width=barWidth, color=colors[1], alpha=1, label='AGuIX')

    nb = ['Chemotherapy/\ntargeted therapy', 'Immunotherapy', 'Stereotactic RT', 'Surgery']

    axs[0].set_xticks(x)
    axs[0].set_xticklabels(nb)
    axs[0].set_ylabel('Number of patient\nthat received the treatment\nbefore inclusion')
    axs[0].set_ylim([0, 50])

    # axs[1].bar(np.nan, np.nan, barWidth, color=colors[0], label='WBRT')
    # axs[1].bar(np.nan, np.nan, barWidth, color=colors[1], label='AGuIX+WBRT')
    tmp = pd.DataFrame([])
    for i in range(len(lg)):
        tmp = pd.concat((tmp, pd.DataFrame({'Group': metadata['Group'], 'Treatment': nb[i], 'Time': metadata[lg[i]]})),
                        axis=0)

    sns.boxplot(ax=axs[1], y=tmp['Treatment'], x=tmp['Time'], hue=tmp['Group'], hue_order=['WBRT', 'AGuIX'],
                orient="h", width=0.5)

    axs[1].set_xlabel('Delay between the end of treatment and inclusion (months)')
    axs[1].set_ylabel(' ')

    axs[1].set_xlim([-30, 0])

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'medical_history.png'))

    fig_supp = Figure(1)
    ax_supp = fig_supp.get_axes()[0, 0]

    dt = ['Primary cancer', 'Brain metastases']
    tmp = pd.DataFrame([])
    for i in range(len(dates)):
        tmp = pd.concat(
            (tmp, pd.DataFrame({'Group': metadata['Group'], 'Diagnosis': dt[i], 'Time': metadata[dates[i]]})),
            axis=0)

    sns.boxplot(ax=ax_supp, y=tmp['Diagnosis'], x=tmp['Time'], hue=tmp['Group'], hue_order=['WBRT', 'AGuIX'],
                orient="h", width=0.5)

    ax_supp.set_xlabel('Delay between diagnosis and inclusion (months)')
    ax_supp.set_ylabel(' ')
    ax_supp.set_xlim([-120, 0])

    fig_supp.config()
    fig_supp.save(os.path.join(database.folders['figures'], 'medical_history_supp.png'))
    fig_supp.close()

    return figure


def hist_mri_sessions(database):
    metadata = database.get_metadata()
    patients = database.get_patients()
    aguix = list(metadata['Group'])

    size = pd.DataFrame([])
    volume = pd.DataFrame([])
    for p in range(len(patients)):
        data = patients[p].get_formated_data(['d+D', 'Volume'])

        if (not data['Diameter'].empty) & (not data['Volume'].empty):
            D = pd.DataFrame(data['Diameter'].loc['Mean', 'BM000'])
            vol = pd.DataFrame(data['Volume'].loc['Mean', 'BM000'])

            D.insert(0, 'Patient', [patients[p].id] * len(D))
            D.insert(1, 'Group', [aguix[p]] * len(D))
            size = pd.concat((size, D))

            vol.insert(0, 'Patient', patients[p].id)
            vol.insert(1, 'Group', aguix[p])
            volume = pd.concat((volume, vol))

    data = pd.concat((size[['Patient', 'Group']], volume[['Patient', 'Group']])).reset_index().drop_duplicates()
    data = data.rename(columns={'index': 'Session'})

    times = ['Baseline', 'W0_1h', 'W0_4h', 'Fr6', 'W6', 'M3', 'M6', 'M9', 'M12']
    data = data.groupby(['Session'])['Group'].value_counts().unstack()
    data = data.reindex(times, columns=['WBRT', 'AGuIX'])

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]

    data.plot.bar(ax=ax)
    ax.set_xlabel('Sessions')
    ax.set_ylabel('Number of MRI sessions')
    ax.set_xticklabels(ax.get_xticklabels(), rotation=30)

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'hist_mri_session.png'))
    return figure


def response_crf(database):
    metadata = database.get_metadata()

    figure = Figure(1)
    figure.set_figsize((2, 1))

    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors()

    times = np.array([0, 6 * 7 / 30, 3, 6, 9, 12])
    r_rt = pd.DataFrame([], columns=['BL', 'W6', 'M3', 'M6', 'M9', 'M12'])
    r_ax = pd.DataFrame([], columns=['BL', 'W6', 'M3', 'M6', 'M9', 'M12'])
    for p in range(len(metadata)):
        if isinstance(metadata['Sum of target lesion largest diameters MRI BL (mm)'][p], float):
            bl = metadata['Sum of target lesion largest diameters MRI BL (mm)'][p]
            if isinstance(metadata['Sum of target lesion largest diameters MRI W6 (mm)'][p], (float, int)):
                w6 = (metadata['Sum of target lesion largest diameters MRI W6 (mm)'][p] - bl) / bl
            else:
                w6 = np.nan
            if isinstance(metadata['Sum of target lesion largest diameters MRI M3 (mm)'][p], (float, int)):
                m3 = (metadata['Sum of target lesion largest diameters MRI M3 (mm)'][p] - bl) / bl
            else:
                m3 = np.nan
            if isinstance(metadata['Sum of target lesion largest diameters MRI M6 (mm)'][p], (float, int)):
                m6 = (metadata['Sum of target lesion largest diameters MRI M6 (mm)'][p] - bl) / bl
            else:
                m6 = np.nan
            if isinstance(metadata['Sum of target lesion largest diameters MRI M9 (mm)'][p], (float, int)):
                m9 = (metadata['Sum of target lesion largest diameters MRI M9 (mm)'][p] - bl) / bl
            else:
                m9 = np.nan
            if isinstance(metadata['Sum of target lesion largest diameters MRI M12 (mm)'][p], (float, int)):
                m12 = (metadata['Sum of target lesion largest diameters MRI M12 (mm)'][p] - bl) / bl
            else:
                m12 = np.nan
            recist = np.array([0, w6, m3, m6, m9, m12])

            if metadata['Group'][p] == 'WBRT':
                ax.plot(times, 100 * recist, color=colors[0], linewidth=1.5, alpha=0.5)
                r_rt.loc[p] = recist
            if metadata['Group'][p] == 'AGuIX':
                ax.plot(times, 100 * recist, color=colors[1], linewidth=1.5, alpha=0.5)
                r_ax.loc[p] = recist

    n_rt = (~r_rt.isna()).sum()
    n_ax = (~r_ax.isna()).sum()
    m_rt = 100 * r_rt.median()
    m_ax = 100 * r_ax.median()

    ax.plot(times, m_rt, '--', color=colors[0], linewidth=4, label='$^*$Median WBRT')
    ax.plot(times, m_ax, '--', color=colors[1], linewidth=4, label='$^°$Median AGuIX+WBRT')

    ax.set_xlabel('Times (months)')
    ax.set_ylabel('Changes in sum of largest diameter of target BM (%)')
    ax.set_xlim([0, 12])

    for t in range(1, len(times)):
        plt.text(times[t] - 0.5, plt.ylim()[1] * 1.25, '  {:.1f}%'.format(100 * (m_rt[t] - m_ax[t]) / m_rt[t]))
        plt.text(times[t] - 0.5, plt.ylim()[1] * 1.08, 'n = {}$^*$/ {}$^°$'.format(int(n_rt[t]), int(n_ax[t])))

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'response_CRF.png'))
    return figure


def disp_cause_death(database):
    filename = "C:\\Users\\Fabien Boux\\Dropbox (NHTheraguix)\\DATA ROOM CLIN REG\\CLINICAL TRIALS\\2.Ongoing " \
               "trials\\NANORAD 2 Brain Mets\\\Pharmacovigilance\\2021-11-17_NANORAD2_Causes of death.xlsx"
    dat = pd.read_excel(filename, sheet_name='export')
    dat = pd.DataFrame(
        {'Patient': dat['Investigation number'], 'Group': dat['Treatment arm'],
         'Cause of death': dat['Cause of death '],
         'Survival time': dat['Delay between start of RT and death (months)']})
    dat = dat.replace('Radiotherapy', 'WBRT').replace('AGuIX + Radiotherapy', 'AGuIX')
    dat = dat[[True if (isinstance(x, str) | (str(x).lower().find('sortie étude') >= 0)) else False for x in
               dat['Cause of death'].values]]

    dat['Cause of death'] = [
        'Intra- and extracranial progression' if ((x.lower().find('intra') >= 0) & (
                x.lower().find('extra') >= 0)) else 'Intracranial progression' if x.lower().find(
            'intra') >= 0 else 'Extracranial progression' if x.lower().find('extra') >= 0 else 'Other' for x in
        dat['Cause of death'].values]

    # metadata = database.get_metadata(which='all')

    dat.insert(loc=len(dat.columns), column='Response', value=[np.nan] * len(dat))
    patients = database.get_patients()
    for p in range(len(patients)):
        idx = np.array([True if x == patients[p].id else False for x in dat['Patient']])

        if idx.any():
            df = patients[p].get_data(['RECIST'], norm=True)['RECIST']
            dat['Response'].loc[list(dat['Patient'].values).index(patients[p].id)] = df['mRECIST evolution (%)'].values[
                -1]

    rt = dat['Group'] == 'WBRT'

    figure = Figure(1)
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors()

    st = dat['Survival time']
    rp = dat['Response']

    list_causes = ['Intracranial progression', 'Extracranial progression', 'Intra- and extracranial progression',
                   'Other']
    markers = ['.', 's', 'h', '*']
    for i in range(len(list_causes)):
        v = dat['Cause of death'] == list_causes[i]

        ax.plot(st[rt & v], rp[rt & v], markers[i], color=colors[0], alpha=0.5)
        ax.plot(st[~rt & v], rp[~rt & v], markers[i], color=colors[1], alpha=0.5)

        ax.plot(np.nan, np.nan, markers[i], color='black', label=list_causes[i])

    ax.plot(np.nan, np.nan, 'o', color=colors[0], label='WBRT')
    ax.plot(np.nan, np.nan, 'o', color=colors[1], label='AGuIX+WBRT')

    ax.set_xlabel('Survival time (months)')
    ax.set_ylabel('Response at last MRI before death (%)')

    figure.config()
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.7))
    return figure


def randomization_time_variability(database):
    metadata = database.get_metadata(which='all').dropna(how='all')
    metadata['Delay'] = metadata['Start WBRT'] - metadata['Randomization']
    metadata = metadata[['Group', 'Delay']].dropna()
    metadata['Delay'] = [float(x) / 1e9 / 3600 / 24 for x in metadata['Delay'].values]

    figure = Figure()
    figure.set_figsize((1, 2)),
    ax = figure.get_axes()[0, 0]

    sns.boxplot(ax=ax, x='Group', y='Delay', data=metadata, order=['WBRT', 'AGuIX'])

    ax.set_ylabel('Delay randomization-start WBRT (days)')

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'variability_delay_randomization.png'))
    return figure


def response_times(database, followup_time=12, cutoff_date=None, t0='AGuIX injection', population='PP'):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata)
    metadata = database.merge_metadata(metadata, 'Treatment by immunotherapy')
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'].values, 'Center': metadata['Center'].values, 'Group': metadata['Group'].values,
         'Cancer': metadata['Cancer type'].values, 'DS-GPA': metadata['DS-GPA'].values,
         'Immunotherapy': metadata['Treatment by immunotherapy'].values,
         'AGuIX injection': metadata['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata['Start WBRT'].values, 'Randomization': metadata['Randomization'].values,
         'Death': metadata['Death date (during study)'].values, 'End': metadata['End of follow-up date'].values,
         'Exit': metadata['Study exit date'].values,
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

    if cutoff_date is None:
        if database.cutoff_date is not None:
            cutoff_date = database.cutoff_date
        else:
            cutoff_date = datetime.datetime.now()
    else:
        cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    if population == 'PP':
        metadata = metadata[np.isnat(metadata['Exit'])]

    metadata.insert(loc=2, column='DoR', value=metadata['Death'].values)
    metadata.insert(loc=2, column='TTR', value=[pd.NaT] * len(metadata))

    for p in metadata.index:
        if metadata['Patient'].loc[p] + '.xlsx' in os.listdir(database.folders['data']):
            df = pd.read_excel(os.path.join(database.folders['data'], metadata['Patient'].loc[p] + '.xlsx'),
                               sheet_name='RECIST')
            if cutoff_date is not None:
                dat = dat[dat['Study'] <= cutoff_date]

            if not df.empty:
                if 'PD' in df['mRECIST response'].values:
                    first_progression = df[df['mRECIST response'] == 'PD'].index[0]
                    metadata['DoR'].loc[p] = df['Study'].loc[first_progression]

                if ('PR' in df['mRECIST response'].values) | ('CR' in df['mRECIST response'].values):
                    first_response = df[(df['mRECIST response'] == 'PR') | (df['mRECIST response'] == 'CR')].index[0]
                    metadata['TTR'].loc[p] = df['Study'].loc[first_response]

    metadata['DoR'][metadata['TTR'].isna()] = pd.NaT

    data = pd.DataFrame(
        {'Patient': metadata['Patient'], 'Center': metadata['Center'], 'Group': metadata['Group'],
         'DoR': metadata['DoR'], 'TTR': metadata['TTR']})

    data['DoR'] = (data['DoR'] - metadata[t0]).dt.total_seconds() / 3600 / 24 / (365 / 12)
    data['TTR'] = (data['TTR'] - metadata[t0]).dt.total_seconds() / 3600 / 24 / (365 / 12)

    figure = Figure(2)
    axs = figure.get_axes()[0]

    sns.boxplot(ax=axs[0], x='Group', y='DoR', data=data, order=['WBRT', 'AGuIX'])
    sns.stripplot(ax=axs[0], x='Group', y='DoR', data=data, order=['WBRT', 'AGuIX'], color='black', alpha=0.4)

    sns.boxplot(ax=axs[1], x='Group', y='TTR', data=data, order=['WBRT', 'AGuIX'])
    sns.stripplot(ax=axs[1], x='Group', y='TTR', data=data, order=['WBRT', 'AGuIX'], color='black', alpha=0.4)

    axs[0].set_ylabel('DoR (months)')
    axs[1].set_ylabel('TTR (months)')

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'DoR_TTR.png'))
    return figure


def cox_model(database, plot='OS', followup_time=12, cutoff_date=None, t0='Start WBRT', population='PP'):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata)
    metadata = database.merge_metadata(metadata, 'Treatment by immunotherapy')
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'].values, 'Center': metadata['Center'].values, 'Group': metadata['Group'].values,
         'Cancer': metadata['Cancer type'].values, 'DS-GPA': metadata['DS-GPA'].values,
         'Immunotherapy': metadata['Treatment by immunotherapy'].values,
         'AGuIX injection': metadata['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata['Start WBRT'].values, 'Randomization': metadata['Randomization'].values,
         'Death': metadata['Death date (during study)'].values, 'End': metadata['End of follow-up date'].values,
         'Exit': metadata['Study exit date'].values,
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

    if cutoff_date is None:
        if database.cutoff_date is not None:
            cutoff_date = database.cutoff_date
        else:
            cutoff_date = datetime.datetime.now()
    else:
        cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    if population == 'PP':
        metadata = metadata[np.isnat(metadata['Exit'])]

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoff_date)
    metadata['End'] = metadata['End'].fillna(cutoff_date)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'center': metadata['Center'], 'group': metadata['Group'],
         'immuno': metadata['Immunotherapy'], 'cancer': metadata['Cancer'], 'gpa': metadata['DS-GPA'],
         'time': metadata['End'], 'event': event})
    data['time'] = (data['time'] - metadata[t0]).dt.total_seconds() / 3600 / 24

    data = data[~(data.time.isna())]
    data = data[data['time'] >= 0]

    data['time'] = data['time'] / (365 / 12)

    v = data['event'] | (data['time'] >= (followup_time * (365 / 12)))

    rt = np.array([True if x.lower() == 'wbrt' else False for x in data['group']])

    if plot == 'iPFS':
        patients = database.get_patients()
        for p in range(len(patients)):
            df = patients[p].get_data(['RECIST'], norm=True)['RECIST']
            if 'PD' in list(df['mRECIST response'].values[:-1]):
                df['Study'] = df['Study'] - df['Study'][df['Session'] == 'Baseline'].values[0]
                t = df['Study'][[i + 1 for i, x in enumerate(list(df['mRECIST response'].values)[:-1]) if x == 'PD'][0]]
                data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = t.days / 30.5
                data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = True

    # Fit Kaplan Meier
    kmf_rt = KaplanMeierFitter(alpha=0.05)
    kmf_rt.fit(data['time'][rt], data['event'][rt], label='WBRT (n={})'.format(rt.sum()))
    kmf_ax = KaplanMeierFitter(alpha=0.05)
    kmf_ax.fit(data['time'][~rt], data['event'][~rt], label='AGuIX+WBRT (n={})'.format((~rt).sum()))

    # Fit model Cox
    df = data[['group', 'time', 'event']]
    df = df.replace('AGuIX', 1).replace('WBRT', 0)

    cph = CoxPHFitter()
    cph.fit(df, duration_col='time', event_col='event')
    # cph.print_summary()

    # Extract parameters
    n = len(df)
    events = df['event'].sum()
    p_wbrt = 1 - kmf_rt.predict(12)
    p_aguix = 1 - kmf_ax.predict(12)

    se = cph.standard_errors_
    lnHR = cph.params_[0]

    def phi(x, m, sd):
        return (1.0 + erf((x - m) / (sd * sqrt(2.0)))) / 2.0

    def phi_HR(n_n=0, x=0):
        n_events = round(n_n * (p_wbrt + p_aguix) / 2)
        if n_events > 0:
            sd = se * sqrt(events) * sqrt((1 / events) + (1 / n_events))
        else:
            sd = se

        # Cumulative distribution function for the standard normal distribution
        return phi(x, lnHR, sd)

    # def phi_HR(n_n=0, x=0):
    #     n_events = round(n_n * (p_wbrt + p_aguix) / 2)
    #     if n_events > 0:
    #         sd = se * sqrt(n_events / (n_events + events))
    #     else:
    #         sd = se
    #
    #     # Cumulative distribution function for the standard normal distribution
    #     return phi(x, lnHR, sd)

    # # Figure that plot modeled survival curves
    # fig_supp = Figure(1)
    # ax = fig_supp.get_axes()[0, 0]
    # colors = fig_supp.get_colors()
    #
    # v = np.arange(0, 12, 0.05)
    # ax.plot(v, [kmf_rt.predict(i) for i in v], '--', label='WBRT (KMF)', color=colors[0])
    # ax.plot(cph.baseline_hazard_.index, 1 - cph.baseline_hazard_.values.cumsum(), label='WBRT (CPH)', color=colors[0])
    # ax.plot(v, [kmf_ax.predict(i) for i in v], '--', label='AGuIX+WBRT (KMF)', color=colors[1])
    # ax.plot(cph.baseline_hazard_.index, 1 - cph.baseline_hazard_.values.cumsum() * np.exp(lnHR),
    #         label='AGuIX+WBRT (CPH)', color=colors[1])
    #
    # fig_supp.config()
    # fig_supp.save(os.path.join(database.folders['figures'], 'Model_IDDI_supp.png'))
    # fig_supp.close()

    figure = Figure(2)
    axs = figure.get_axes()[0]
    colors = figure.get_colors()

    axs[0].scatter(range(100), [phi_HR(i, x=0) for i in range(100)], color=colors[0], label="P( HR < 1 )")
    axs[0].scatter(range(100), [phi_HR(i, x=np.log(.8)) for i in range(100)], color=colors[1], label="P( HR < 0.8 )")
    axs[0].scatter(range(100), [phi_HR(i, x=np.log(.7)) for i in range(100)], color=colors[2], label="P( HR < 0.7 )")

    axs[0].plot([100 - n, 100 - n], axs[0].get_ylim(), 'k--', label="Total 100 patients")

    axs[0].set_xlabel("Nber of additional patients")
    axs[0].set_ylabel("Probability")

    hr = [1, 0.8, 0.7]
    labels = ['WBRT', 'AGuIX+WBRT if HR=0.8', 'AGuIX+WBRT if HR=0.7']
    for i in range(len(hr)):
        bh = np.repeat(np.array(cph.baseline_hazard_.index), 2)[:-1]
        cs = np.repeat(cph.baseline_hazard_.values.cumsum(), 2)[1:]

        axs[1].plot(bh, 1 - cs * hr[i], label=labels[i], color=colors[i])

    axs[1].set_xlim([0, 12])
    axs[1].set_ylim([0, 1.05])

    axs[1].set_xlabel('Time (months)')
    axs[1].set_ylabel('Simulated iPFS probability')

    figure.config()
    figure.save(os.path.join(database.folders['figures'], 'Model_IDDI.png'))
    figure.close()

    # # Model the logrank test
    # def proj(p0, p1, n, ratio=0.5):
    #     n0 = round(n * ratio)
    #     n1 = round(n * ratio)
    #     n = n0 + n1
    #
    #     d0 = round(p0 * n0)
    #     d1 = round(p1 * n1)
    #
    #     d = d0 + d1
    #
    #     return ((d0 - n0 * d / n) ** 2) / (n0 * n1 * d * (n - d) / ((n - 1) * n ** 2))
    #
    # # The Upper-tail critical values of chi-square distribution table gives a critical value of 11.070 at 95%
    # # significance level (here 1 degree of freedom):
    # from scipy.stats import chi2
    # chi = chi2.ppf(0.95, 1)  # for p-value = 0.05
    #
    # figure = Figure(1)
    # ax = figure.get_axes()[0, 0]
    # colors = figure.get_colors()
    #
    # ax.scatter(range(100), [proj(p_wbrt, p_aguix, n + i) for i in range(100)], color=colors[0], label="Benefit")
    #
    # ax.plot(ax.get_xlim(), [chi, chi], 'k-', label="95% significance level")
    # ax.plot([100 - n, 100 - n], ax.get_ylim(), 'k--', label="Total 100 patients")
    #
    # ax.set_xlabel("Nber of additional patients")
    # ax.set_ylabel("P( lnHR < x )")
    #
    # figure.config()
    # figure.save(os.path.join(database.folders['figures'], 'Model_logrank.png'))
    # figure.close()


def disp_subgroup_analysis(database, plot='OS', followup_time=12, cutoff_date=None, t0='Start WBRT', population='PP',
                           adjust_ipfs=False, model='lnHR'):
    metadata = database.get_metadata(which='all')
    metadata['DS-GPA CRF'] = metadata['DS-GPA'].copy()
    metadata['DS-GPA'], _ = compute_gpa(database.folders['data'], metadata)
    # metadata = database.merge_metadata(metadata, ['Treatment by immunotherapy', 'Chemotherapy/Targeted therapy'])
    metadata = pd.concat(
        (metadata, compute_ongoing_treatments(database, metadata).replace([True, False, np.nan], ['Yes', 'No', ''])),
        axis=1)
    metadata = database.merge_metadata(metadata, ['History of local intracranial treatment'])
    metadata = pd.DataFrame(
        {'Patient': metadata['Patient'].values, 'Center': metadata['Center'].values, 'Group': metadata['Group'].values,
         'Cancer': metadata['Cancer type'].values,
         'DS-GPA': metadata['DS-GPA'].values, 'DS-GPA CRF': metadata['DS-GPA CRF'].values,
         'ECOG': metadata['ECOG PS'].values,
         'ECM': metadata['Presence of extracranial metastases at inclusion'].values,
         'Number of BM': metadata['Number of metastases'].values,
         'Immunotherapy': metadata['Ongoing immunotherapy'].values,
         'Chemo/targeted therapy': metadata['Ongoing chemotherapy/targeted therapy'].values,
         'Prior IC treatment': metadata['History of local intracranial treatment'].replace(['Yes', 'No', ''],
                                                                                           [True, False, np.nan]),
         'AGuIX injection': metadata['Inj 1 AGuIX /MRI W0_1h'].values,
         'Start WBRT': metadata['Start WBRT'].values, 'Randomization': metadata['Randomization'].values,
         'Death': metadata['Death date (during study)'].values, 'End': metadata['End of follow-up date'].values,
         'Exit': metadata['Study exit date'].values,
         }).dropna(how='all')

    metadata['Cancer'] = [c if (('Lung' in str(c)) | ('Breast' in str(c))) else 'Others' for c in metadata['Cancer']]

    metadata['DS-GPA'] = ['≤ 1' if gpa < 1.5 else '> 1' if not np.isnan(gpa) else gpa for gpa in metadata['DS-GPA']]
    metadata['Number of BM'] = ['< 6' if nb < 6 else '6 - 10' if nb < 11 else '> 10' if not np.isnan(nb) else nb for nb
                                in metadata['Number of BM']]

    metadata['Immunotherapy'] = [
        True if metadata['Immunotherapy'][i].find('Yes') >= 0 else False if metadata['Immunotherapy'][i].find(
            'No') >= 0 else np.nan for i in range(len(metadata))]
    metadata['Chemo/targeted therapy'] = [
        True if metadata['Chemo/targeted therapy'][i].find('Yes') >= 0 else False if metadata['Chemo/targeted therapy'][
                                                                                         i].find('No') >= 0 else np.nan
        for i in range(len(metadata))]
    metadata['ECM'] = [str(i) for i in metadata['ECM']]
    metadata['ECM'] = [
        True if metadata['ECM'][i].find('Yes') >= 0 else False if metadata['ECM'][i].find('No') >= 0 else np.nan for i
        in range(len(metadata))]

    metadata['AGuIX injection'] = [
        metadata['Start WBRT'][i] if np.isnat(metadata['AGuIX injection'].values[i]) else
        metadata['AGuIX injection'][i] for i in range(len(metadata))]

    for i in metadata.index:
        if not isinstance(metadata['Start WBRT'][i], datetime.datetime):
            metadata = metadata.drop(i, axis=0)
        if not isinstance(metadata['Group'][i], str):
            metadata = metadata.drop(i, axis=0)

    if cutoff_date is None:
        if database.cutoff_date is not None:
            cutoff_date = database.cutoff_date
        else:
            cutoff_date = datetime.datetime.now()
    else:
        cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    if population == 'PP':
        metadata = metadata[np.isnat(metadata['Exit'])]

    v = ~np.isnat(metadata['End'])

    event = ~np.isnat(metadata['Death'])
    metadata['Death'] = metadata['Death'].fillna(cutoff_date)
    metadata['End'] = metadata['End'].fillna(cutoff_date)

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'group': metadata['Group'], 'Center': metadata['Center'],
         'Immunotherapy': metadata['Immunotherapy'], 'Cancer type': metadata['Cancer'],
         'DS-GPA': metadata['DS-GPA'], 'DS-GPA CRF': metadata['DS-GPA CRF'],
         'ECOG': metadata['ECOG'], 'Prior IC treatment': metadata['Prior IC treatment'],
         'Presence of ECM': metadata['ECM'], 'Chemo/targeted therapy': metadata['Chemo/targeted therapy'],
         'Number of BM': metadata['Number of BM'],
         'time': metadata['End'], 'event': event})
    data['time'] = (data['time'] - metadata[t0]).dt.total_seconds() / 3600 / 24

    v = v[~(data.time.isna()) & (data['time'] >= 0)]
    data = data[~(data.time.isna()) & (data['time'] >= 0)]

    data['time'] = data['time'] / (365 / 12)

    rt = np.array([True if x.lower() == 'wbrt' else False for x in data['group']])

    if plot == 'iPFS':
        patients = database.get_patients()
        all_pat = list(data['patient'])
        for p in range(len(patients)):
            if patients[p].id in all_pat:
                all_pat.remove(patients[p].id)
            df = patients[p].get_data(['RECIST'], norm=True)['RECIST']
            if not df.empty:
                df['Study'] = df['Study'] - df['Study'][df['Session'] == 'Baseline'].values[0]

                if 'PD' in list(df['mRECIST response'].values):
                    t = df['Study'][[i for i, x in enumerate(list(df['mRECIST response'].values)) if x == 'PD'][0]]
                    data.at[data[data['patient'] == patients[p].id].index[0], 'time'] = t.days / 30.5  # TODO: 30.4
                    data.at[data[data['patient'] == patients[p].id].index[0], 'event'] = True
                elif (data['patient'] == patients[p].id).any() & adjust_ipfs:
                    tt = df['Session'].values[-1]
                    tt = (inf if (tt.find('M12') >= 0) else 12 if (tt.find(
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

    data['time'].loc[data['time'] > followup_time] = followup_time
    data = data.replace(['AGuIX', 'WBRT'], [1, 0])

    figure = Figure(1)
    colors = figure.get_colors()
    figure.close()

    # meta_labs = ["Cancer type", "Presence of ECM", "ECOG", "DS-GPA", "Chemo/targeted therapy"]  # , "Immunotherapy"]
    meta_labs = ["Cancer type", "Presence of ECM", "DS-GPA", "Chemo/targeted therapy", "Immunotherapy",
                 "Prior IC treatment"]
    n_min = 4

    # Prepare data according to labels of metadata in 'labs'
    labs = []
    measure = []
    lower = []
    upper = []
    n_rt = []
    n_ax = []
    group_sizes = []
    for i in range(len(meta_labs)):
        cat = sorted(data[meta_labs[i]].dropna().unique())

        for j in cat:
            v = data[meta_labs[i]] == j

            if ((data[v]['group'] == 0).sum() >= n_min) & ((data[v]['group'] == 1).sum() >= n_min):
                cph = CoxPHFitter()
                cph.fit(data[['group', 'time', 'event']][v], duration_col='time', event_col='event')

                measure.append(round(cph.params_[0], 2))
                lower.append(round(cph.confidence_intervals_.values[0, 0], 2))
                upper.append(round(cph.confidence_intervals_.values[0, 1], 2))

                n_rt.append((data[v]['group'] == 0).sum())
                n_ax.append((data[v]['group'] == 1).sum())
                labs.append("{}: {}".format(meta_labs[i], str(j)))
                group_sizes.append("(n={}/{})".format((data[v]['group'] == 0).sum(), (data[v]['group'] == 1).sum()))

    labs = [x.replace('False', 'No').replace('True', 'Yes') for x in labs]

    cph = CoxPHFitter()
    cph.fit(data[['group', 'time', 'event']], duration_col='time', event_col='event')

    measure.append(round(cph.params_[0], 2))
    lower.append(round(cph.confidence_intervals_.values[0, 0], 2))
    upper.append(round(cph.confidence_intervals_.values[0, 1], 2))
    labs.append("OVERALL")
    group_sizes.append("(n={}/{})".format((data['group'] == 0).sum(), (data['group'] == 1).sum()))
    n_rt.append((data['group'] == 0).sum())
    n_ax.append((data['group'] == 1).sum())

    if model == 'HR':
        measure = np.exp(measure)
        lower = np.exp(lower)
        upper = np.exp(upper)

    p = EffectMeasurePlot(label=labs, effect_measure=measure, lcl=lower, ucl=upper)
    p.labels(effectmeasure=model, center=(0 if model == "lnHR" else 1))
    p.colors(pointshape="D", pointcolor=colors[0], errorbarcolor=colors[0])

    x_min = round(max([1.05, (max(upper) * 1.05 if max(upper) > 0 else max(upper) * 0.95)]), 2)
    x_max = round(min([0.95, (min(lower) * 0.95 if min(lower) > 0 else min(lower) * 1.05)]), 2)
    ax = p.plot(figsize=(7, 3.6), t_adjuster=0.03, max_value=x_min, min_value=x_max, group_sizes=group_sizes)

    # Custom adaptation
    ax.set_yticklabels(ax.get_yticklabels(), ha='left', x=-0.6)
    plt.suptitle("Subgroup", x=-0.12, y=0.92)
    # plt.title("Hazard Ratio", loc="right", x=0.83, y=1.045)
    # ax.set_xlabel("Hazard ratio (HR)", fontsize=10)
    ax.set_xticklabels(['← favour AGuIX+WBRT\n(HR < 1)', 'No effect\n(HR = 1)', 'favour WBRT →\n(HR > 1)'],
                       fontdict={'fontsize': 12})
    ax.tick_params(axis='x', colors=colors[0])

    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(True)
    ax.spines['left'].set_visible(False)

    plt.savefig(os.path.join(database.folders['figures'], 'Forest_plot_{}.png'.format(plot)), bbox_inches='tight')
    plt.close()

    fig_supp = Figure(1)
    ax = fig_supp.get_axes()[0, 0]

    C = np.ndarray(shape=(len(meta_labs), len(meta_labs)), dtype=float)
    P = np.ndarray(shape=(len(meta_labs), len(meta_labs)), dtype=float)
    CC = np.ndarray(shape=(len(meta_labs), len(meta_labs)), dtype=float)
    for i in range(len(meta_labs)):
        for j in range(len(meta_labs)):
            if i != j:
                C[i, j], P[i, j] = stats.chi2_contingency(
                    pd.crosstab(index=data[meta_labs[i]], columns=data[meta_labs[j]]))[:2]
                if P[i, j] > .05:
                    CC[i, j] = np.nan
                else:
                    CC[i, j] = C[i, j]
            else:
                C[i, j], P[i, j] = np.nan, np.nan

    sns.heatmap(C, ax=ax, annot=CC, fmt=".2", annot_kws={'size': 10}, cbar_kws={'label': 'Chi2 test'})
    ax.set_xticks(np.arange(.5, len(meta_labs), 1))
    ax.set_xticklabels(meta_labs, rotation=30)
    ax.set_yticks(np.arange(.5, len(meta_labs), 1))
    ax.set_yticklabels(meta_labs, rotation=0)
    # ax.set_title('(n=' + str(len(1)) + ')', fontweight="bold")

    fig_supp.config()
    ax.set_aspect('equal', adjustable='box')
    ax.grid(False)
    ax.grid(False)
    fig_supp.save(os.path.join(database.folders['figures'], 'Forest_plot_corr_mat.png'))
    fig_supp.close()


def enrollment_flowchart(database):
    mtdat = database.get_metadata('all').dropna(subset=['Patient'])

    if database.cutoff_date is not None:
        mtdat = mtdat[mtdat['Inclusion'] <= database.cutoff_date]

    dot = graphviz.Digraph('enrollment_flowchart', format='png')

    # Nodes
    dot.attr('node', {'color': 'lightblue2', 'style': 'filled'})
    dot.node('inclusion', 'Inclusion (n={})'.format((~mtdat['Inclusion'].isna()).sum()),
             shape='box')
    dot.node('exclusion', 'Non eligible (n={})\n \n'
                          '- Screen failure (n={})\l'
                          '- Death before treatment (n={})\l'
                          '- Declined to participate (n={})\l'
                          '- Other reasons (n={})\l'
                          ''.format((~mtdat['Study exit date'].isna()).sum(),
                                    (mtdat['Study exit reason'] == 'Screen failure').sum(),
                                    (mtdat['Study exit reason'] == 'Death before treatment').sum(),
                                    (mtdat['Study exit reason'] == 'Declined to participate').sum(),
                                    (mtdat['Study exit reason'] == 'Other reasons').sum(),
                                    ),
             shape='box')

    dot.node('rando', 'Per-protocol population\nallocation (n={})'.format(mtdat['Study exit date'].isna().sum()),
             shape='box')

    dot.node('wbrt', 'WBRT group (n={})\n \n'
                     '- Completed follow-up (n={})\l'
                     '- Censored (n={})\l'
                     ''.format(((mtdat['Group'] == 'WBRT') & mtdat['Study exit date'].isna()).sum(),
                               ((mtdat['Group'] == 'WBRT') & mtdat['Study exit date'].isna() & ~mtdat[
                                   'End of follow-up date'].isna()).sum(),
                               ((mtdat['Group'] == 'WBRT') & mtdat['Study exit date'].isna() & mtdat[
                                   'End of follow-up date'].isna()).sum(),
                               ),
             shape='box')
    dot.node('aguix', 'AGuIX+WBRT group (n={})\n \n'
                      '- Completed follow-up (n={})\l'
                      '- Censored (n={})\l'
                      ''.format(((mtdat['Group'] == 'AGuIX') & mtdat['Study exit date'].isna()).sum(),
                                ((mtdat['Group'] == 'AGuIX') & mtdat['Study exit date'].isna() & ~mtdat[
                                    'End of follow-up date'].isna()).sum(),
                                ((mtdat['Group'] == 'AGuIX') & mtdat['Study exit date'].isna() & mtdat[
                                    'End of follow-up date'].isna()).sum(),
                                ),
             shape='box')

    # Edges
    dot.edge('inclusion', 'rando')
    dot.edge('inclusion', 'exclusion')

    dot.edge('rando', 'wbrt')
    dot.edge('rando', 'aguix')

    # Publish
    dot.render(directory=database.folders['figures'])


def balance_table(database):
    metadata = database.get_metadata(which='all').dropna(subset=['Group'])

    ll = ['Treatment by immunotherapy', 'Chemotherapy/Targeted therapy', 'Number of treatment line(s)',
          'History of local intracranial treatment', 'Corticosteroids', 'DS-GPA score',
          'Date of initial diagnosis of brain metastases', 'Date of initial diagnosis']
    metadata = database.merge_metadata(metadata, ll)

    list_selected = ['Age', 'Gender', 'Cancer type', 'DS-GPA score', 'Presence of extracranial metastases at inclusion',
                     'Treatment by immunotherapy',
                     'Chemotherapy/Targeted therapy', 'History of local intracranial treatment', 'Corticosteroids']

    group = metadata['Group']
    group_labels = group.dropna().unique()

    metadata = metadata[list_selected]

    df = pd.DataFrame([], columns=list(group_labels) + ['P-value'], index=[])
    for m in list_selected:
        met = metadata[m].dropna()
        if len(met.unique()) > 10:
            if type(met.unique()[0]) is str:
                labels = sorted(list(met.unique()))
                if '' in labels:
                    labels.remove('')
                for i in range(1, len(labels)):
                    table = [[(labels[i] == met[group == g]).sum() for g in group_labels],
                             [(labels[i] != met[group == g]).sum() for g in group_labels]]
                    if (np.array(table) > 0).all() & (len(group_labels) == 2):
                        df.loc['{}: {}'.format(m, labels[i])] = table[0] + [
                            '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                    else:
                        df.loc['{}: {}'.format(m, labels[i])] = table[0] + [np.nan]

            else:
                labels = [np.quantile(met, q) for q in [0, 0.25, 0.50, 0.75]]
                for i in range(1, len(labels)):
                    table = [
                        [((labels[i - 1] <= met[group == g]) & (met[group == g] < labels[i])).sum() for g in
                         group_labels],
                        [(~((labels[i - 1] <= met[group == g]) & (met[group == g] < labels[i]))).sum() for g in
                         group_labels]]
                    if (np.array(table) > 0).all() & (len(group_labels) == 2):
                        df.loc['{}: {:.2f}-{:.2f}'.format(m, labels[i - 1], labels[i])] = table[0] + [
                            '{:.2f}(MW)'.format(
                                mannwhitneyu(met[group == group_labels[0]], met[group == group_labels[1]],
                                             alternative='two-sided')[1])]
                    else:
                        df.loc['{}: {:.2f}-{:.2f}'.format(m, labels[i - 1], labels[i])] = table[0] + [np.nan]
        else:
            labels = sorted(list(met.unique()))
            if '' in labels:
                labels.remove('')
            for i in labels:
                if (np.array(table) > 0).all() & (len(group_labels) == 2):
                    df.loc['{}: {}'.format(m, str(i))] = [(met[group == g] == i).sum() for g in group_labels] + [
                        '{:.2f}(F)'.format(fisher_exact(table, alternative="two-sided")[1])]
                else:
                    df.loc['{}: {}'.format(m, str(i))] = [(met[group == g] == i).sum() for g in group_labels] + [np.nan]

    balance = pd.Series([np.nan] * len(df.index), index=df.index)
    for i in df.index:
        if (df.loc[i][:-1] > 4).all():
            balance[i] = round(100 * df.loc[i].values[:-1].std() / df.loc[i].values[:-1].mean(), 1)

    df.insert(loc=len(df.columns), column='Balance', value=balance)

    N = 200
    vals = np.ones((N, 4))
    vals[:, 0] = np.concatenate((np.linspace(0, 1, N // 2), np.linspace(1, 1, N // 2)), axis=None)
    vals[:, 1] = np.concatenate((np.linspace(.9, .5, N // 2), np.linspace(.5, 0, N // 2)), axis=None)
    vals[:, 2] = np.concatenate((np.linspace(0, 0, N // 2), np.linspace(0, 0, N // 2)), axis=None)
    from matplotlib.colors import ListedColormap
    my_cmap = ListedColormap(vals)

    def make_pretty(styler, column):
        styler.background_gradient(axis=None, vmin=10, vmax=30, cmap=my_cmap, subset=column)
        styler.format(precision=1)
        return styler

    for g in group_labels:
        df[g] = [int(x) for x in df[g]]

    df.style.pipe(make_pretty, column='Balance')
    df.insert(loc=0, column=' ', value=df.index)

    import matplotlib.pyplot as plt
    def render_mpl_table(data, col_width=3.0, row_height=0.45, font_size=14, header_color='#40466e',
                         row_colors=['#f1f1f2', 'w'], edge_color='w', bbox=[0, 0, 1, 1], header_columns=0, ax=None,
                         **kwargs):
        if ax is None:
            size = (np.array(data.shape[::-1]) + np.array([0, 1])) * np.array([col_width, row_height])
            fig, ax = plt.subplots(figsize=size)
            ax.axis('off')
        mpl_table = ax.table(cellText=data.values, bbox=bbox, colLabels=data.columns, **kwargs)
        for i in range(data.shape[1]):
            mpl_table.auto_set_column_width(i)
        mpl_table.auto_set_font_size(False)
        mpl_table.set_fontsize(font_size)

        for k, cell in mpl_table._cells.items():
            cell.set_edgecolor(edge_color)
            if k[0] == 0 or k[1] < header_columns:
                cell.set_text_props(weight='bold', color='w')
                cell.set_facecolor(header_color)
            else:
                cell.set_facecolor(row_colors[k[0] % len(row_colors)])
        return ax.get_figure(), ax

    fig, ax = render_mpl_table(df, header_columns=1, col_width=3)
    fig.savefig(os.path.join(database.folders['figures'], 'balance_at_inclusion.png'))
    plt.close(fig)


def medical_history_plot(database, options={},**kwargs):
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis) = merge_options(options, **kwargs)

    metadata = database.get_metadata('pp')
    metadata = metadata.dropna(how='all')
    clinic = pd.read_excel(database.resources['clinic'], skiprows=range(4), engine='openpyxl').dropna(how='all', axis=0)
    clinic['Patient'] = clinic['Patient number']
    metadata = metadata.merge(clinic, on='Patient')

    # Format metadata
    metadata = metadata[~metadata['Start WBRT'].isna()].reset_index(drop=True)
    metadata = metadata.replace('', np.nan)

    metadata['Time'] = (pd.to_datetime(metadata['Date of initial diagnosis']) - metadata[
        'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365
    metadata['Time BM'] = (pd.to_datetime(metadata['Date of initial diagnosis of brain metastases']) - metadata[
        'Start WBRT']).dt.total_seconds() / 3600 / 24 / 365

    # Group patient
    metadata['Groupby'] = metadata['Histology'].copy()
    metadata['Groupby'] = metadata['Groupby'].replace(np.nan, '')
    metadata['If Lung cancer, precise:'] = metadata['If Lung cancer, precise:'].replace(np.nan, '')

    for i in metadata.index:
        if 'lung' in metadata['Groupby'][i].lower():
            if 'small cell' in metadata['If Lung cancer, precise:'][i].lower():
                metadata.loc[i, 'Groupby'] = 'Lung: Small cells'
            elif metadata['If Lung cancer, precise:'][i] == '':
                metadata.loc[i, 'Groupby'] = 'Lung: ?'
            else:
                metadata.loc[i, 'Groupby'] = 'Lung: NSCLC'

        elif 'breast' in metadata['Groupby'][i].lower():
            if metadata['If Breast cancer, precise: HER2 overexpressed'][i] == 'Yes':
                metadata.loc[i, 'Groupby'] = 'Breast: HER2+'
            elif metadata['If Breast cancer, precise: HER2 overexpressed'][i] == 'No':
                metadata.loc[i, 'Groupby'] = 'Breast: HER2-'
            else:
                metadata.loc[i, 'Groupby'] = 'Breast: HER2?'

        elif 'kidney' in metadata['Groupby'][i].lower():
            metadata.loc[i, 'Groupby'] = 'Kidney'
        elif 'melanoma' in metadata['Groupby'][i].lower():
            metadata.loc[i, 'Groupby'] = 'Melanoma'
        elif 'pancreas' in metadata['Groupby'][i].lower():
            metadata.loc[i, 'Groupby'] = 'Pancreas'
        elif np.array([c in metadata['Groupby'][i].lower() for c in ['uterine', 'ovary', 'pelvic']]).any():
            metadata.loc[i, 'Groupby'] = 'Genital'
        elif 'colon' in metadata['Groupby'][i].lower():
            metadata.loc[i, 'Groupby'] = 'Colon'
        elif 'oesophagus' in metadata['Groupby'][i].lower():
            metadata.loc[i, 'Groupby'] = 'Oesophagus'
        else:
            metadata.loc[i, 'Groupby'] = 'Other'

    metadata = metadata[~metadata['Time'].isna()]
    metadata = metadata.sort_values(['Groupby', 'Group', 'Patient']).reset_index(drop=True)

    # For standard swimmer plot
    # if cutoff_date is None:
    #     if database.cutoff_date is not None:
    #         cutoff_date = database.cutoff_date
    #     else:
    #         cutoff_date = datetime.datetime.now()
    # else:
    #     cutoff_date = datetime.datetime.strptime(cutoff_date, '%d/%m/%y')

    event = ~np.isnat(metadata['Death date (during study)'])
    metadata['Death date (during study)'] = metadata['Death date (during study)'].fillna(
        pd.to_datetime(cutoff_date, dayfirst=True))
    metadata['Cause of death'][~event] = 'Alive'

    metadata['Survival'] = metadata['End of follow-up date'].fillna(pd.to_datetime(cutoff_date, dayfirst=True))

    data = pd.DataFrame(
        {'patient': metadata['Patient'], 'group': metadata['Group'], 'cancer': metadata['Cancer type'],
         'gpa': metadata['GPA_2012'], 'mst': metadata['Expected_2012'], 'time': metadata['Survival'],
         'start': metadata['Start'], 'cause': metadata['Cause of death'], 'event': event,
         'follow': np.isnat(metadata['End of follow-up date'])})
    data['time'] = (data['time'] - metadata['Start']).dt.total_seconds() / 3600 / 24
    data['time'] = data['time'] / (365 / 12)

    data['follow'][data['time'] > followup_time] = False
    data['time'][data['time'] > followup_time] = followup_time
    data['mst'][data['mst'] > followup_time] = followup_time

    data['delta'] = data['time'] - data['mst']
    data['delta'][data['follow'] | (~data['event'] & (data['time'] < followup_time * 0.95))] = np.nan
    data = data[~(data.time.isna())]
    data = data[data['time'] >= 0].reset_index()

    # Plot
    figure = Figure(1)
    figure.set_figsize((1.5, 4.5))
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors()

    v = ~metadata['Time'].isna()
    y1 = metadata['Time'][v]
    y2 = metadata['Time BM'][v]
    pats = metadata[v]

    barWidth = 0.5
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
    color_lst = ['#3535c1', 'red']
    for p in range(len(r1)):

        patient = metadata['Patient'] == pats.loc[p]['Patient']
        t_inclusion = pd.Timestamp(metadata[patient]['Start WBRT'].values[0]).to_pydatetime()
        metadata[patient] = metadata[patient].replace('Ongoing', t_inclusion)
        try:
            # Immunotherapy
            if (metadata[patient]['Treatment by immunotherapy'] == 'Yes').values[0]:
                for i in range(1, int(metadata[patient]['Immunotherapy: number of treatment line(s)']) + 1):
                    # metadata['Dates Immunotherapy %d: Start' % i] = metadata[
                    #     'Dates Immunotherapy %d: Start' % i].str.replace('UN', '01')
                    start = (pd.Timestamp(metadata[patient]['Dates Immunotherapy %d: Start' % i].values[
                                              0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365
                    end = (pd.Timestamp(metadata[patient]['Dates Immunotherapy %d: End' % i].values[
                                            0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365

                    ax.plot(start, r1[p], '.', color=color_lst[0])
                    ax.plot([start, end], [r1[p], r1[p]], color=color_lst[0])

            # Chemo/targeted therapy
            if (metadata[patient]['Chemotherapy/Targeted therapy'] == 'Yes').values[0]:
                for u in range(1, int(
                        metadata[patient]['Chemotherapy/Targeted therapy: number of treatment line(s)']) + 1):
                    start = (pd.Timestamp(
                        metadata[patient]['Dates Chemotherapy/Targeted Therapy line %d: Start' % u].values[
                            0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365
                    end = (pd.Timestamp(
                        metadata[patient]['Dates Chemotherapy/Targeted Therapy line %d: End' % u].values[
                            0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365

                    ax.plot(start, r1[p], '.', color=color_lst[1])
                    ax.plot([start, end], [r1[p], r1[p]], color=color_lst[1])

            # Surgery
            if (metadata[patient]['Surgery to remove brain metastasis(es)'] == 'Yes').values[0]:
                for x in range(1, int(metadata[patient]['Number of surgery(s)']) + 1):
                    event = (pd.Timestamp(metadata[patient]['Date Surgery %d' % x].values[
                                              0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365

                    ax.plot(event, r2[p], '*', markersize=4, color='black', alpha=0.7)

            # Stereotatic radiotherapy
            if (metadata[patient]['Stereotactic radiotherapy (SR) of brain metastasis(es)'] == 'Yes').values[0]:
                for j in range(1, int(metadata[patient]['Number of Stereotactic Radiotherapy(s)']) + 1):
                    event = (pd.Timestamp(metadata[patient]['Dates Stereotactic radiotherapy %d: Start' % j].values[
                                              0]).to_pydatetime() - t_inclusion).total_seconds() / 3600 / 24 / 365

                    ax.plot(event, r2[p], '^', markersize=4, color='black', alpha=0.7)

            # ECM
            if (metadata[patient]['Presence of extracranial metastases at the time of inclusion'] == 'Yes').values[0]:
                ax.text(0.2, (r2[p] + r1[p]) / 2, '+', va='center', ha='center')
            elif (metadata[patient]['Presence of extracranial metastases at the time of inclusion'] == 'No').values[0]:
                ax.text(0.2, (r2[p] + r1[p]) / 2, '-', va='center', ha='center')

            # DS-GPA
            if ~metadata[patient]['GPA_2012'].isna().values[0]:
                if (metadata[patient]['GPA_2012'] > 1).values[0]:
                    ax.text(0.5, (r2[p] + r1[p]) / 2, '>1', va='center', ha='center')
                else:
                    ax.text(0.5, (r2[p] + r1[p]) / 2, '≤1', va='center', ha='center')
        except Exception as error:
            print(metadata[patient].Patient, metadata[patient]['Treatment by immunotherapy'],
                  metadata[patient]['Chemotherapy/Targeted therapy'],
                  metadata[patient]['Stereotactic radiotherapy (SR) of brain metastasis(es)'],
                  metadata[patient]['Presence of extracranial metastases at the time of inclusion'], "error", error)

    ax.text(0.25, r2[p] + 1, 'ECM', va='bottom', ha='right', weight='bold', rotation=-45)
    ax.text(0.55, r2[p] + 1, 'DS-GPA', va='bottom', ha='right', weight='bold', rotation=-45)

    c = 0
    for g in metadata['Groupby'].unique():
        n = sum(metadata['Groupby'] == g)
        ax.plot([0.7, 0.7], [c - 0.6, c + n - 0.6], color='black')
        plt.text(0.85, c - 0.6 + n / 2, '{}'.format(g), va='center')
        c = c + n + 1

    ax.barh(r1[v_rt], y1[v_rt], height=barWidth, color=colors[0], alpha=0.65
                )

    ax.barh(r1[v_ax], y1[v_ax], height=barWidth, color=colors[1], alpha=0.65
                )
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

    figure.config()
    ax.grid(True, which='major', axis='x', linestyle='--')
    ax.grid(False, axis='y')

    figure.show()
    if save_figure:
        figure.save(os.path.join(database.folders['figures'], 'Medical_history_plot.png'))

    fig_supp = Figure(1)
    fig_supp.set_figsize((1.5, 4.5))
    ax = fig_supp.get_axes()[0, 0]
    colors = fig_supp.get_colors()

    data['mst'][data['mst'].isna()] = 0
    v = ~data['mst'].isna()
    y1 = data['mst'][v]
    y2 = data['time'][v]
    pats = data[v].reset_index(drop=True)

    v_rt = np.array([data['group'][p] == 'WBRT' for p in data[v].index])
    v_ax = ~v_rt
    ev = np.array([~data['follow'][p] for p in data[v].index])

    ax.barh(r1, y1, height=barWidth / 2, color=['gray'] * len(y1), alpha=0.5,
                label="Expected survival")

    median_wbrt = np.nanmedian(data['delta'][v_rt])
    n_wbrt = len(data['delta'][v_rt].dropna())
    ax.barh(r2[v_rt], y2[v_rt], height=barWidth, color=colors[0], alpha=0.65,
                label=f"WBRT patient survival\nCompared to expected:\n{median_wbrt:+.1f} months (n={n_wbrt})")

    ax.plot(y2[v_rt & ~ev], r2[v_rt & ~ev], "_", color='black')
    ax.plot(y2[v_rt & ~ev] + 0.1, r2[v_rt & ~ev], ">", color='black')

    median_agx = np.nanmedian(data['delta'][v_ax])
    n_agx = len(data['delta'][v_ax].dropna())
    ax.barh(r2[v_ax], y2[v_ax], height=barWidth, color=colors[1], alpha=0.65,
                label=f"AGuIX patient survival\nCompared to expected: {median_agx:+.1f} months (n={n_agx})")

    ax.plot(y2[v_ax & ~ev], r2[v_ax & ~ev], "_", color='black')
    ax.plot(y2[v_ax & ~ev] + 0.1, r2[v_ax & ~ev], ">", color='black')

    patients_data = database.get_patients_data(population=population)

    for p in range(len(r1)):
        t = -1
        dat = patients_data[(patients_data['Map'] == 'rRECIST') & (patients_data['Patient'] == pats.loc[p]['patient'])]
        if not dat.empty:
            if cutoff_date is not None:
                dat = dat[dat['Study'] <= pd.to_datetime(cutoff_date, dayfirst=True)]

            for i in ["W0_1h", "W0_4h", "Fr6"]:
                dat = dat[dat['Session'] != i]
            dat = dat.reset_index(drop=True)

            previous_resp = ''
            for s in range(1, len(dat['Session'])):
                resp = dat['Response'][s]
                if False:
                    t = (1.5 if dat['Session'][s] == 'W6' else
                         3 if dat['Session'][s] == 'M3' else
                         6 if dat['Session'][s] == 'M6' else
                         9 if dat['Session'][s] == 'M9' else
                         12 if dat['Session'][s] == 'M12' else -1)
                else:
                    t = (dat['Study'][s] - pats.loc[p]['start']).days / (365 / 12)

                if resp == 'PR':
                    ax.plot(t, r2[p], '.', color='green')
                if resp == 'CR':
                    ax.plot(t, r2[p], 'h', color='green')
                if resp == 'PD':
                    ax.plot(t, r2[p], '*', color='red')

                if ((resp == 'PR') | (resp == 'CR')) & ((previous_resp == 'PR') | (previous_resp == 'CR')):
                    ax.plot([prev_t, t], [r2[p], r2[p]], color='green')
                if (resp == 'PD') & (previous_resp == 'PD'):
                    ax.plot([prev_t, t], [r2[p], r2[p]], color='red')

                previous_resp = resp
                prev_t = t

            if t > 1:
                if (t < 2) & ((y2[p] - t) > 1.5):
                    ax.scatter(t + 1.5, r2[p], color='black', marker='$?$')
                elif (t >= 2) & ((y2[p] - t) > 3):
                    tt = [t + x for x in [3, 6, 9, 12] if x <= (y2[p] - t)]
                    ax.scatter(tt, [r2[p]] * len(tt), color='black', marker='$?$')
        else:
            tt = [x for x in [1.5, 3, 6, 9, 12] if x <= y2[p]]
            ax.scatter(tt, [r2[p]] * len(tt), color='black', marker='$?$')

    ax.plot(np.nan, np.nan, ">", color="black", label="Patient in follow-up")
    ax.plot(np.nan, np.nan, ".", color="green", label="Partial Response (PR)")
    ax.plot(np.nan, np.nan, "h", color="green", label="Complete Response (CR)")
    # ax.plot(np.nan, np.nan, "*", color="red", label="Pseudo-Progressive Disease (PsPD)", markersize=2)
    ax.plot(np.nan, np.nan, "*", color="red", label="Progressive Disease (PD)", markersize=5)
    ax.plot(np.nan, np.nan, "x", color="black", label="Death", markersize=5)

    ax.plot(np.nan, np.nan, color="gray", label="Durable response or progression")
    ax.plot(np.nan, np.nan, "|", color="black", label="Study exit", markersize=10)
    ax.scatter(np.nan, np.nan, color="black", marker="$?$", label="Missing follow-up visit")
    ax.scatter(np.nan, np.nan, color="white",
               label="Absence of response or progression\ncorresponds to a stabilization", )

    # Adjusting x and y-axis ticks and labels
    if visits is not None:
        ax.set_xticks([0] + list(np.array(visit_to_time(visits, "months"))))
        ax.set_xticklabels(["{:g}\n({})".format(round(a, 1), b) for a, b in
                            zip([0] + list(np.array(visit_to_time(visits, "months"))), ["Baseline"] + visits, )])

    # ax.set_xticks([0, 1.5, 3, 6, 9, 12])
    # ax.set_xticklabels(['0', '1.5 (W6)', '3 (M3)', '6 (M6)', '9 (M9)', '12 (M12)'])
    ax.set_yticks(r2)
    ax.set_yticklabels(list(data['patient'][v].values))

    ax.set_xlabel('Time (months) / Follow-up visit')
    ax.set_ylabel('Patients (n = {})'.format(v.sum()))
    ax.set_xlim([ax.get_xlim()[0], followup_time + 0.2])

    fig_supp.config()
    ax.grid(True, which='major', axis='x', linestyle='--')
    ax.grid(False, axis='y')
    ax.legend(loc='center left', bbox_to_anchor=(1, 0.9))
    fig_supp.show()

    if save_figure:
        fig_supp.save(os.path.join(database.folders['figures'], 'Medical_history_plot_supp.png'))
    fig_supp.close()

    return figure
