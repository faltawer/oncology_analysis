import ast

import streamlit as st

from functions.figures.correlation import *
from functions.figures.imaging_analysis import parameters_correlation, dose_effect_plot, responses_lesion_scale
from functions.figures.modeling import radiosensitizing_effect_modeling
from functions.figures.quality_control import *
from functions.figures.response_analysis import *
from functions.figures.safety import plot_bar
# Add the function imports from the functions module
from functions.figures.study_enrollment import *
from functions.figures.time_to_event_analysis import *
from functions.utils.utils import parse_value
from functions.utils.utils_excel import quality_check_censored_event

# Initialize the number with nice emoji 1️⃣2️⃣3️⃣4️⃣
number = {1: ':one:', 2: ':two:', 3: ':three:', 4: ':four:', 5: ':five:', 6: ':six:',
          7: ':seven:', 8: ':eight:', 9: ':nine:', 10: ':keycap_ten:', 11: '⏸️', 12: ':one::two:',
          13: ':one::three:', 14: ':one::four:', 15: ':one::five:', 16: ':one::six:', 17: ':one::seven:',
          18: ':one::eight:', 19: ':one::nine:', 20: ':two::zero:'}


def none_options(columns, i, metadata, default, database):
    return {
        "function": None,
        "arguments": {},
    }


def additionnal_options(args, name, i):
    options = st.session_state.options
    config = st.session_state.get('config', {}).get(f'figure_{i - 1}')
    population = st.session_state.get('population')

    if config and config.get('additional_options'):
        default = config['additional_options']
        visits = config['visits']
        index_population = list(population.keys()).index(config['subset_population'])
        index_metric = options["metric"].index(config['metric'])
        follow_up_time = config['followup_time']
        groups = config['groups']
    else:
        default = False
        visits = options['visits']
        index_population = list(population.keys()).index(options['subset_population'])
        follow_up_time = options['followup_time']
        index_metric = options["metric"].index(options['metric'])
        groups = options['groups']

    if st.checkbox("Show Additional Options", value=default, key=f"{i}_{name}_sidebar"):
        args['groups'] = ast.literal_eval(st.text_input("Groups", groups,
                                                        key=f"{i}_{name}groups"))
        visits = st.text_input("Visits", ", ".join(visits), key=f"{i}_{name}visits")
        args['visits'] = [visit.strip() for visit in visits.split(",")]
        subset_population = st.selectbox("Population", list(population.keys()), index=index_population,
                                         key=f"{i}_{name}population")
        args['population'] = parse_value(population[subset_population])
        args['metric'] = st.text_input("Metric", options["metric"], key=f"{i}_{name}metric")
        args['followup_time'] = st.slider("Follow-up Time", min_value=0.0, value=follow_up_time,
                                          max_value=options['followup_time'] * 3,
                                          key=f"{i}_{name}follow")
        args['subset_population'] = subset_population
        args['additional_options'] = True
    else:
        args['additional_options'] = False

    return args


def correlation_expert_vs_internal_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: correlation_expert_vs_internal"),
        "intern": st.selectbox("Intern", ['Diameter', 'Diameter_intern', 'd', 'd_intern'],
                               key=f"{i}correlation_intern"),
        "expert": st.selectbox("Expert", ['Diameter', "Diameter (Committee)", 'd'],
                               key=f"{i}correlation_expert"),
        "options": {}
    }
    args = additionnal_options(args, "Correlation Expert vs Internal", i)
    return {
        "function": correlation_expert_vs_internal,
        "arguments": args
    }


def data_compliance_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Data Compliance"),
        "window": st.number_input("Window Size", 0, key=f"{i}data_compliance_window"),
        "options": {}
    }
    args = additionnal_options(args, "Data Compliance", i)
    return {
        "function": data_compliance,
        "arguments": args
    }


def data_description_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Data Description"),
        "list_selected": st.multiselect("Select Items", ["Item1", "Item2", "Item3"],
                                        key=f"{i}data_description_list"),
        "options": {}
    }
    args = additionnal_options(args, "Data Description", i)
    return {
        "function": data_description,
        "arguments": args
    }


def data_quality_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Data Quality")
    args = {
        # "follow_up_time": st.multiselect("Follow-up_time", [6, 12, 24], default=[12], key=f"{i}_Estimation"),
        'quality_to_analyze': st.selectbox("quality_to_analyze", ['MRI', 'Response'], key=f"{i}Data"),
        'groupby_center': st.selectbox("Check Missing Data", [False, True],
                                       key=f"{i}data_quality{i}"),
        "options": {},
    }
    args = additionnal_options(args, "Data Quality", i)

    return {
        "function": data_quality,
        "arguments": args
    }


def demographic_characteristics_options(columns, i, metadata, default, database):
    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        default = st.session_state.config.get(f'figure_{i - 1}')['list_selected']
        index_check_missing_data = [False, True].index(
            st.session_state.config.get(f'figure_{i - 1}')['check_missing_data'])
    else:
        index_check_missing_data = 0
    args = {
        "name": st.header(f"{number[i]}: Demographic Characteristics"),
        "list_selected": st.multiselect("Select Items", list(columns), default=default,
                                        key=f"{i}Demographic"),
        'check_missing_data': st.selectbox("Check Missing Data", [False, True], index=index_check_missing_data,
                                           key=f"{i}Demographic_check_missing_data"),
        "options": {}
    }
    args = additionnal_options(args, "Demographic Characteristics", i)
    return {
        "function": demographic_characteristics,
        "arguments": args
    }


def disease_control_plot_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Disease Control"),
        "plot": st.selectbox("Plot Type", ["DC", "DR"], key=f"{i}disease_control_plot"),
        "options": {}
    }
    args = additionnal_options(args, "Disease Control", i)
    return {
        "function": disease_control_plot,
        "arguments": args
    }


def dose_effect_plot_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Dose Effect"),
        "visit": st.text_input("Visit", "Visit1", key=f"{i}dose_effect_visit"),
        "trendline": st.selectbox("Trendline", ["Trendline1", "Trendline2"], key=f"{i}dose_effect_trendline"),
        "min_size": st.number_input("Minimum Size", 0, key=f"{i}dose_effect_min_size"),
        "options": {}
    }
    args = additionnal_options(args, "Dose Effect", i)
    return {
        "function": dose_effect_plot,
        "arguments": args
    }


def estimation_end_of_follow_up_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Estimation end of follow-up")
    args = {
        "follow_up_time": st.multiselect("Follow-up_time", [0, 5.3, 6, 9, 12, 24], default=[12], key=f"{i}_Estimation"),
        'additional_line': None,
        'number_of_patient_end': st.number_input('Number of Patients', value=62),
        "options": {}
    }
    if st.checkbox('Additional line'):
        args['additional_line'] = pd.to_datetime(st.date_input('Additional line', format='DD/MM/YYYY'),
                                                 format='%Y-%m-%d')
    if st.checkbox('Hide last patient line'):
        args['hide_last_patient'] = "Hide"
    args = additionnal_options(args, "Estimation end of follow-up", i)

    return {
        "function": end_of_follow_up_trial,
        "arguments": args
    }


def enrollment_flowchart_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Enrollment Flowchart"),
        "options": {}
    }
    args = additionnal_options(args, "Enrollment Flowchart", i)
    return \
        {
            "function": enrollment_flowchart,
            "arguments": args
        }


def forest_plot_options(columns, i, metadata, default, database):
    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        default = st.session_state.config.get(f'figure_{i - 1}')['list_metadata']
        index_model = ["HR", "RR", "TR"].index(st.session_state.config.get(f'figure_{i - 1}')['model'])
        value = st.session_state.config.get(f'figure_{i - 1}')['n_min']
        index_event = ["OS", "PFS"].index(st.session_state.config.get(f'figure_{i - 1}')['event'])
        index_handling_missing_data = [None, '5knn', 'knn'].index(
            st.session_state.config.get(f'figure_{i - 1}')['handling_missing_data'])
    else:
        index_model = 0
        index_handling_missing_data = 0
        index_event = 0
        value = 4

    # default=['Age group', 'Gender', 'Primary cancer', 'ECOG PS group', 'Presence of ECM', 'Number of BM',
    #  'Sizes of BM', 'DS-GPA', 'Immunotherapy', 'Corticosteroids', 'Hippocampal sparing', 'Cx/TT therapy']
    args = {
        "name": st.header(f"{number[i]}: Forest Plot"),
        "list_metadata": st.multiselect("Select columns", columns,
                                        default=default,
                                        key=f"{i}Forest1"),
        "model": st.selectbox("Model", ["HR", "RR", "TR"], index=index_model, key=f"{i}Forest2"),
        "n_min": st.number_input("Minimum Count", 1, value=value, key=f"{i}Forest3"),
        "event": st.selectbox("Event", ["OS", "PFS"], index=index_event, key=f"{i}Forest4"),
        "strata": None,
        "handling_missing_data": st.selectbox("Fill missing data", [None, '5knn', 'knn'],
                                              index=index_handling_missing_data,
                                              key=f"{i}Forest_missing_data"),
        "options": {}
    }
    args = additionnal_options(args, "Forest Plot", i)
    return {
        "function": forest_plot,
        "arguments": args
    }


# def generate_excel_corr_and_result_options(columns, i):
#     args = {
#         "name": st.header(f"{number[i]}: generate_excel_corr_and_result"),
#         "options": {}
#     }
#     additionnal_options(args, "Generate Excel Correlation and Result", i)
#     return {
#         "function": generate_excel_corr_and_result,
#         "arguments": args
#     }

def kaplan_meier_plot_options(columns, i, metadata, default, database):
    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        index_event = ["OS", "PFS"].index(st.session_state.config.get(f'figure_{i - 1}')['event'])
        index_synthetic = [None, "Expected_2012", "Expected_2020"].index(
            st.session_state.config.get(f'figure_{i - 1}')['synthetic'])
    else:
        index_event = 0
        index_synthetic = 0

    args = {
        "name": st.header(f"{number[i]}: Kaplan Meier"),
        "event": st.selectbox("📅Event", ["OS", "PFS", "BS", "BS_PFS"], index=index_event, key=f"{i}_kaplan_event"),
        # "groupby": st.selectbox("Group By", [None] + list(columns), key=f"{i}_kaplan_groupby"),
        "synthetic": st.selectbox("Expected", [None, "Expected_2012", "Expected_2020"], index=index_synthetic,
                                  key=f"{i}_kaplan_synthetic"),
        "stat_analysis": st.selectbox("🧮Stat Analysis", [False, True], index=0, key=f"{i}_kaplan_stat_analysis"),
        "month_prediction": st.number_input("📈Month Prediction", 1.0, 30.0, None, 0.1,
                                            key=f"{i}_kaplan_month_prediction"),
        "censored": st.selectbox("Censored", ["Cut-off", "End"], key=f"{i}_kaplan_censored"),
        "theoretical": st.selectbox("Theoretical",
                                    [None, '13.5 (11.9, 16.4)', '11.5 (9.7–15.0)', '9.4 (7.5, 13.6)', '6.9 (5.8, 8.2)'],
                                    key=f"{i}_kaplan_theoretical"),
        "options": {}
    }

    args = additionnal_options(args, "Kaplan", i)

    return {
        "function": kaplan_meier_plot,
        "arguments": args
    }


def parameters_correlation_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Parameters Correlation"),
        "parameters": st.multiselect("Select Parameters", ['SE', 'SE', 'Concentration', 'Concentration'],
                                     key=f"{i}parameters_corr"),
        "sessions": st.multiselect("Select Sessions", ['W0_1h', 'Baseline'], key=f"{i}sessions_corr"),
        "regr": st.checkbox("Regression", False, key=f"{i}regr_corr"),
        "fit_intercept": st.checkbox("Fit Intercept", True, key=f"{i}fit_intercept_corr"),
        "groupby": st.selectbox("Group By", [None] + list(columns), key=f"{i}groupby_corr"),
        "options": {}
    }
    args = additionnal_options(args, "Parameters Correlation", i)
    return {
        "function": parameters_correlation,
        "arguments": args
    }


def percentage_expert_internal_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Percentage Expert Internal"),
        "options": {}
    }
    args = additionnal_options(args, "Percentage Expert Internal", i)
    return {
        "function": percentage_expert_internal,
        "arguments": args
    }


def plot_bar_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Plot Bar"),
        "column_to_analyze": st.multiselect("Column to Analyze", [None] + list(columns),
                                            key=f"{i}plot_bar_column"),
        "mean_or_sum": st.selectbox("Mean or Sum", ["mean", "sum"], key=f"{i}plot_bar_mean_or_sum"),
        "options": {}
    }
    args = additionnal_options(args, "Plot Bar", i)
    return {
        "function": plot_bar,
        "arguments": args
    }


def quality_check_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Quality")
    args = {
        "event": st.selectbox("Event", ["OS", "PFS"], key=f"{i}_kaplan_devent"),
        "options": {}
    }
    args = additionnal_options(args, "Quality", i)

    return {
        "function": quality_check_censored_event,
        "arguments": args
    }


# def AE_excel_options(columns, i, metadata, default, database):
#     args = {
#         "name": st.header(f"{number[i]}: AE_excel"),
#         "options": {}
#     }
#     additionnal_options(args, "AE Excel", i)
#     return {
#         "function": AE_excel,
#         "arguments": args
#     }

def mean_time_response_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Mean Time Response"),
        "groupby": st.selectbox("Group By", [None] + list(columns), key=f"{i}mean_time_response_groupby1"),
        "start_end_response": st.selectbox("Start/End Response", ["0_PD", "PR_PR"],
                                           key=f"{i}mean_time_response_groupby2"),
        "expected": st.checkbox("Expected", False, key=f"{i}mean_time_response_groupby3"),
        "options": {}
    }
    args = additionnal_options(args, "Mean Time Response", i)
    return {
        "function": mean_time_response,
        "arguments": args
    }


def medical_history_plot_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Medical History")
    args = {
        # "follow_up_time": st.multiselect("Follow-up_time", [6, 12, 24], default=[12], key=f"{i}_Estimation"),
        'choice': st.selectbox("Choice", ['Medical history', 'Swimmer plot'], key=f"{i}Medical"),
        "options": {},
    }
    args = additionnal_options(args, "Medical History", i)

    return {
        "function": medical_history_plot,
        "arguments": args
    }


def multivariate_analysis_options(columns, i, metadata, default, database):
    # default = ['Age group', 'Gender', 'Primary cancer', 'ECOG PS group', 'Presence of ECM', 'Number of BM',
    #            'Sizes of BM', 'DS-GPA', 'Immunotherapy', 'Corticosteroids', 'Hippocampal sparing', 'Cx/TT therapy']

    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        index_event = ["OS", "PFS"].index(st.session_state.config.get(f'figure_{i - 1}')['event'])
        default = st.session_state.config.get(f'figure_{i - 1}')['covariates']
    else:
        index_event = 0

    args = {
        "name": st.header(f"{number[i]}: Multivariate Analysis"),
        "event": st.selectbox("Event", ["OS", "PFS"], index=index_event, key=f"{i}Multivariate1"),
        "covariates": st.multiselect("Select Covariates", columns,
                                     default=default,
                                     key=f"{i}Multivariate2",
                                     help='By default, all covarietes are defined in functions_st.py (line 560)'),
        "options": {}
    }
    args = additionnal_options(args, "Multivariate Analysis", i)
    return {
        "function": multivariate_analysis,
        "arguments": args
    }


def multivariate_analysis_stepwise_options(columns, i, metadata, default, database):
    # default = ['Age group', 'Gender', 'Primary cancer', 'ECOG PS group', 'Presence of ECM', 'Number of BM',
    #            'Sizes of BM', 'DS-GPA', 'Immunotherapy', 'Corticosteroids', 'Hippocampal sparing', 'Cx/TT therapy']

    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        index_event = ["OS", "PFS"].index(st.session_state.config.get(f'figure_{i - 1}')['event'])
        index_handling_missing_data = [None, '5knn', 'knn'].index(
            st.session_state.config.get(f'figure_{i - 1}')['handling_missing_data'])
        index_best_responders = [None, '5knn', 'knn'].index(
            st.session_state.config.get(f'figure_{i - 1}')['handling_missing_data'])
        nb_predictors = st.session_state.config.get(f'figure_{i - 1}')['nb_predictors']
        default = st.session_state.config.get(f'figure_{i - 1}')['covariates']
    else:
        index_event = 0
        index_best_responders = 1
        index_handling_missing_data = 0
        nb_predictors = 10

    args = {
        "name": st.header(f"{number[i]}: Multivariate Analysis"),
        "event": st.selectbox("Event", ["OS", "PFS"], index=index_event,
                              key=f"{i}Multivariate_step_event"),
        "handling_missing_data": st.selectbox("Fill missing data", [None, '5knn', 'knn'],
                                              index=index_handling_missing_data,
                                              key=f"{i}Multivariate_step_missing_data"),
        "nb_predictors": st.number_input("Select number of predictors", 0, 20, nb_predictors,
                                         key=f"{i}Multivariate_step_predic"),
        'best_responders': st.selectbox("Best responders", [True, False], index=index_best_responders,
                                        key=f"{i}Multivariate_step_event_responders"),
        "covariates": st.multiselect("Select Covariates", columns,
                                     default=default,
                                     key=f"{i}Multivariate_step_cov",
                                     help='By default, all covarietes are defined in functions_st.py (line 560)'),
        "stepwise_or_backward": st.selectbox("Stepwise or Backward", ["Stepwise", "Backward"],
                                             key=f"{i}Multivariate_step"),
        "options": {}
    }
    args = additionnal_options(args, "Multivariate Analysis stepwise", i)
    return {
        "function": multivariate_analysis_stepwise,
        "arguments": args
    }


def radiosensitizing_effect_modeling_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Radiosensitizing Effect Modeling")
    args = {
        "visit_treatment": st.selectbox("Visit Treatment",
                                        ['Baseline', 'W0_1h', 'M1', 'M2', 'M3', 'M4', 'M5', 'M6', 'M7', 'M8'],
                                        key=f"{i}radiosensitizing_treatment"),
        "biomarker": st.selectbox("Biomarker", ["SE", "Concentration", "Cnew"],
                                  key=f"{i}radiosensitizing_biomarker"),
        "trendline": st.selectbox("Trendline", [None, "linear", "quadratic"],
                                  key=f"{i}radiosensitizing_trendline"),
        "plot_mode": st.selectbox("Plot", ['multiple', "single"],
                                  key=f"{i}radiosensitizing_trendlineplot_mode"),
        "min_size": st.number_input("Minimum Size", 0, key=f"{i}radiosensitizing_min_size"),
        "options": {}
    }
    args = additionnal_options(args, "Radiosensitizing Effect Modeling", i)

    return {
        "function": radiosensitizing_effect_modeling,
        "arguments": args
    }


def responses_rate_plot_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Responses Rate Plot"),
        "objective": st.selectbox("Objective", ["ORR", "DCR"], key=f"{i}Responses_Rate_Objective"),
        "display_stats": st.selectbox("Statistics", [False, True], key=f"{i}Responses_Rate_Display_Stats"),
        "visit_to_watch": st.multiselect("Select Visits", database.options['visits'], key=f"{i}visit_selects"),
        "options": {}
    }
    args = additionnal_options(args, "Responses Rate Plot", i)
    return {
        "function": responses_rate_plot,
        "arguments": args
    }


def responses_rate_zone_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Responses rate zone")

    args = {
        "objective": st.selectbox("Objective", ["ORR", "DCR"], key=f"{i}Responses_Rate_Objective"),
        "stat_analysis": st.selectbox("Statistics", [False, True], key=f"{i}Responses_Rate_Display_Stats"),
        "options": {},
    }
    args = additionnal_options(args, "Responses Rate Zone", i)

    return {
        "function": responses_rate_zone,
        "arguments": args
    }


def hazard_ratio_comparison_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Hazard Ratio Comparison")

    args = {
        "event": st.selectbox("Event", ["OS", "PFS"], key=f"{i}hazard_ratio_comparison"),
        "stat_analysis": st.selectbox("Statistics", [False, True], key=f"{i}hazard_ratio_comparisdon"),
        "options": {},
    }
    args = additionnal_options(args, "Hazard Ratio Comparison", i)

    return {
        "function": hazard_ratio_comparison,
        "arguments": args
    }


def response_test_options(col, i):
    st.header(f"{number[i]}: RANO quality")
    args = {
        "options": {}
    }
    args = additionnal_options(args, "Quality", i)

    return {
        "function": response_test,
        "arguments": args
    }


def resume_os_pfs_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Resume OS PFS"),
        "events": st.multiselect("Select Events", ["OS", "PFS"], key=f"{i}Resume"),
        "visits": st.selectbox("Select Visits", database.options['visits'], key=f"{i}Resums"),
        "options": {}
    }
    args = additionnal_options(args, "Resume OS PFS", i)
    return {
        "function": resume_os_pfs,
        "arguments": args
    }


def responses_lesion_scale_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Response Lesion Scale"),
        "visit": st.selectbox("Select Visit", database.options['visits'], key=f"{i}Responselesion"),
        "options": {}
    }
    args = additionnal_options(args, "Response Lesion Scale", i)
    return {
        "function": responses_lesion_scale,
        "arguments": args
    }


def scatter_plot_metric_vs_biomarker_options(columns, i, metadata, default, database):
    groups = metadata['Group'].unique()
    args = {
        "name": st.header(f"{number[i]}: Metric vs Biomarker"),
        "biomarker": st.selectbox("Biomarker", ["SE", "Concentration"],
                                  key=f"{i}scatter_biomarker"),
        "session": st.text_input("Session", "W0_1h", key=f"{i}scatter_session"),
        "groups": st.multiselect("Select Groups", groups, key=f"{i}scatter_groups"),
        "options": {}
    }
    args = additionnal_options(args, "Scatter Plot Metric vs Biomarker", i)
    return {
        "function": scatter_plot_metric_vs_biomarker,
        "arguments": args
    }


def swimmer_plot_options(columns, i, metadata, default, database):
    list_columns = [None] + list(columns)
    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        index_groupby = list_columns.index(st.session_state.config.get(f'figure_{i - 1}')['groupby'])
        index_col_groups = list_columns.index(st.session_state.config.get(f'figure_{i - 1}')['col_groups'])
    else:
        index_groupby = 0
        index_col_groups = 0

    args = {
        "name": st.header(f"{number[i]}: 🌊Swimmer Plot"),
        "groupby": st.selectbox("Group By", list_columns, index=index_groupby, key=f"{i}Swimmer1"),
        "col_groups": st.selectbox("Other Groups", list_columns, index=index_col_groups, key=f"{i}Swimmercol_groups",
                                   help='If you want to select another group than AGuIX/Control'),
        "expected": False,
        "options": {},
    }
    if args['col_groups'] is not None:
        args['groups'] = metadata[args['col_groups']].unique()

    args = additionnal_options(args, "Swimmer", i)
    return {
        "function": swimmer_plot,
        "arguments": args
    }


def swimmer_plot_quality_options(columns, i, metadata, default, database):
    list_columns = [None] + list(columns)
    if st.session_state.get('config', {}).get(f'figure_{i - 1}'):
        value_follow = list_columns.index(st.session_state.config.get(f'figure_{i - 1}')['followup_time_split'])
    else:
        value_follow = 6.0

    args = {
        "name": st.header(f"{number[i]}: Swimmer Plot"),
        "followup_time_split": st.number_input("Follow-up time split", 0.0, 24.0, value_follow, 0.1,
                                               key=f"{i}Swimmer1"),
        "expected": False,
        "options": {},
    }

    args = additionnal_options(args, "Swimmer", i)
    return {
        "function": swimmer_plot_quality,
        "arguments": args
    }


def spectral_correlation_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Spectral Correlation"),
        "biomarker": st.selectbox("Biomarker", ["Biomarker1", "Biomarker2", "Biomarker3"],
                                  key=f"{i}spectral_biomarker"),
        "options": {}
    }
    args = additionnal_options(args, "Spectral Correlation", i)
    return {
        "function": spectral_correlation,
        "arguments": args
    }


def visualize_metastases_comparison_options(columns, i, metadata, default, database):
    st.header(f"{number[i]}: Visualize metastases comparison")
    args = {
        "method": st.selectbox("method", ['Sum', 'Mean', 'Count'],
                               key=f"{i}Visualize_method"),
        "plot_type": st.selectbox("plot_type", ["violon", "box", 'scatter'],
                                  key=f"{i}Visualizeplot_type"),
        "options": {}
    }
    args = additionnal_options(args, "Visualize Metastases Comparison", i)

    return {
        "function": visualize_metastases_comparison,
        "arguments": args
    }


def volumetry_plot_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Volumetry Plot"),
        "stat": st.selectbox("Stat", ["mean", "median"], key=f"{i}volumetry_stat"),
        "trendlines": st.checkbox("Show Trendlines", True, key=f"{i}volumetry_trendlines"),
        "groupby": st.selectbox("Group By", [None] + list(columns), key=f"{i}volumetry_groupby"),
        "options": {}
    }
    args = additionnal_options(args, "Volumetry Plot", i)
    return {
        "function": volumetry_plot,
        "arguments": args
    }


def waterfall_plot_options(columns, i, metadata, default, database):
    args = {
        "name": st.header(f"{number[i]}: Waterfall Plot"),
        "options": {}
    }
    args = additionnal_options(args, "Waterfall Plot", i)
    return {
        "function": waterfall_plot,
        "arguments": args
    }


def snake_case(name):
    # Convert a string to snake_case, - or space characters are replaced with _
    name = re.sub(r'[\s-]+', '_', name.strip().lower())
    function_name = name + "_options"
    return function_name


# Now, you can create a function to get the options based on the function name
def get_function_options(database, name, i):
    """Return options from the select function."""
    metadata = database.get_metadata()
    trial_name = database.options['name']
    columns = sorted(metadata.columns)

    if trial_name.lower() == 'nanorad2':
        default = ['Age group', 'Gender', 'Center group', 'Primary cancer', 'ECOG PS group', 'Presence of ECM',
                   'Number of BM',
                   'Sizes of BM', 'DS-GPA', 'Immunotherapy', 'Cx/TT therapy', 'Corticosteroids', 'Hippocampal sparing']
    elif trial_name.lower() == 'nanogbm':
        default = ['Gender', 'Age group', 'KPS group', 'MGMT', 'IDH1', 'IDH2', 'Resection']
    else:
        default = ['Age']
    with st.sidebar.container(border=True):
        name = name.replace("⭐", "")
        function_name = snake_case(name)
        selected_function = globals().get(function_name)
        return selected_function(columns, i, metadata, default, database)


def function_names():
    function_names = ["None",
                      # "Correlation Expert vs Internal",
                      # "Data Compliance",
                      "Data Quality",
                      # "Data Description",
                      "Demographic Characteristics",
                      # "Disease Control Plot",
                      # "Dose Effect Plot",
                      # "Enrollment Flowchart",
                      # "Estimation end of follow-up",
                      "Forest Plot",
                      "Hazard Ratio Comparison",
                      "Kaplan Meier Plot",
                      'Medical History Plot',
                      # "Mean Time Response",
                      # "Model Response",
                      "Multivariate Analysis",
                      "Multivariate Analysis Stepwise",
                      "Quality Check",
                      # "Parameters Correlation",
                      # "Percentage Expert Internal",
                      # "Plot Bar",
                      "Radiosensitizing Effect Modeling",
                      "Responses Rate Plot",
                      "Responses Rate Zone",
                      "Responses Lesion Scale",
                      "Resume OS PFS",
                      "Scatter Plot Metric vs Biomarker",
                      # "Spectral Correlation",
                      "Swimmer Plot",
                      "Swimmer Plot Quality",
                      "Volumetry Plot",
                      "Visualize Metastases Comparison",
                      "Waterfall Plot"
                      ]

    # updated_function_names = add_number_to_function_names(function_names)

    return function_names


def add_number_to_function_names(function_names):
    # Initialize an empty list to store the updated names
    updated_function_names = ["None"]

    # Initialize the counter for numbering
    count = 1

    # Iterate through the function names
    for name in function_names:
        # Skip names that are commented out (start with '#')
        if (not name.startswith("#")) or (name != 'None'):
            # Add the number and dash before the name
            updated_function_names.append(f"{count} - {name}")
            # Increment the counter
            count += 1

    return updated_function_names
