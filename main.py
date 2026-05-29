import configparser
import os
import pickle
import sys
import traceback
import warnings
from datetime import datetime
from importlib import import_module
from pathlib import Path
from typing import Dict

import matplotlib.pyplot as plt

from clinlib.database import Database
from clinlib.execution import Run
from functions.utils.utils import get_config, parse_value
from functions.utils.utils_excel import read_all_excel_files

from functions.figures.study_enrollment import enrollment_flowchart, enrollment_summary, \
    demographic_characteristics, data_description, end_of_follow_up_trial, count_of_patient_in_follow_up
from functions.figures.time_to_event_analysis import swimmer_plot, swimmer_plot_quality, mean_time_response, \
    kaplan_meier_plot, \
    forest_plot, multivariate_analysis, resume_os_pfs, medical_history_plot, multivariate_analysis_stepwise

from functions.figures.response_analysis import volumetry_plot, waterfall_plot, responses_rate_plot, \
    disease_control_plot, responses_rate_bar_count, responses_rate_zone, responses_rates_side_by_side, \
    hazard_ratio_comparison
from functions.figures.imaging_analysis import parameters_correlation, dose_effect_plot, responses_lesion_scale

from functions.figures.correlation import correlation_expert_vs_internal, scatter_plot_metric_vs_biomarker, \
    spectral_correlation, generate_excel_corr_and_result, spectral_correlation, percentage_expert_internal

from functions.figures.quality_control import data_compliance, visualize_metastases_comparison, data_quality
from functions.figures.safety import plot_bar
from functions.test_in_dev.function_in_dev import new_plot
from functions.figures.modeling import model_response, radiosensitizing_effect_modeling

CONFIG_FILE_PATH = "ini"
DEFAULT_INIT_FILE = ("dummy.ini")

# For fast figures. /!\ If True => no reset.
Fast = False

if Fast:
    print('❌NO RESET❌')

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", message="The localize method is no longer necessary,"
                                          " as this time zone supports the fold attribute.")


def load_configuration(init_file=DEFAULT_INIT_FILE, exc: Run = None) -> configparser:
    """Load Config from the ini file"""
    if exc is None:
        exc = Run()

    # Check if the specified initialization file exists in the "ini" directory
    if not os.path.isfile(os.path.join(CONFIG_FILE_PATH, init_file)):
        exc.error("Init file does not exist!")
        exc.error("Please enter a valid init file")
        exc.stop()  # Stop the execution if the file doesn't exist

    exc.run("🔄 Initialization")
    config = configparser.ConfigParser()
    config.read(os.path.join(CONFIG_FILE_PATH, init_file), encoding="utf-8")
    exc.done()

    return config


def get_options(config: configparser, exc: Run = None) -> Dict:
    """Retrieve options configurations"""
    if exc is None:
        exc = Run()

    exc.run("📖 Read configuration parameters")

    # Retrieve various configuration parameters from the 'config' object using the 'get_config()' function
    options = {
        "nb_patients": get_config(config, "TRIAL", "Nb_patients", int, default=None),
        "followup_time": get_config(config, "TRIAL", "Followup", float, default=None),
        "groups": get_config(config, "TRIAL", "Groups", list, default=None),
        "visits": get_config(config, "TRIAL", "Visits", list, default=None),
        "population": get_config(config, "TRIAL", "Population", str, default="all"),
        "metric": get_config(config, "TRIAL", "Metric", str, default="Volume"),
        "criteria": get_config(config, "TRIAL", "Criteria", str, default="auto"),
        "name": get_config(config, "TRIAL", "Trial", str, default=None),
        "adjust_pfs": get_config(config, "ADVANCED", "Adjust_pfs", bool, default=False),
        "stat_analysis": get_config(config, "EXECUTION", "Statistics", bool, default=False),
        "cutoff_date": get_config(config, "EXECUTION", "Cutoff_date", str,
                                  default=datetime.now().strftime("%d/%m/%Y")),
        "save_figure": get_config(config, "EXECUTION", "Save_figure", bool, default=True),
        'after_study': get_config(config, "PARSERS SETUP", "After_study", bool, default=False),
        'end': get_config(config, "PARSERS SETUP", "End", str, default='End'),
        'start': get_config(config, "PARSERS SETUP", "Start", str, default='Start'),
        'id_length': get_config(config, "ADVANCED", "Id_length", int, default=6),
    }
    exc.done()

    return options


def create_database(config: configparser, options: Dict, exc: Run = None) -> Database:
    """Create a database object"""
    if exc is None:
        exc = Run()

    exc.run("✏️ Create database")

    # Set the value for clearing the data folder on init.
    clear_on_init = eval(config["EXECUTION"]["Reset"]) and not Fast
    # Return the retrieved configuration parameters/ Initialize the database class.
    database = Database(
        path=config["PATH"]["Database"],
        idlength=int(config["ADVANCED"]["Id_length"]),
        skiprow_in_metadata_file=0,
        cutoff_date=datetime.strptime(options["cutoff_date"], "%d/%m/%Y"),
        clear_on_init=clear_on_init,
        options=options,
    )

    # exc.msg("\tPath: %s" % database.path)
    exc.msg(f'  💾 Database created with cutoff at {options["cutoff_date"]} - {options["name"]}')
    exc.done()
    database.config = config

    return database


def import_data(database: Database, config: configparser, exc: Run = None):
    """Import PATH and data to the database object"""
    if exc is None:
        exc = Run()

    exc.run("📥 Import PATH")
    # Import the path from the ini file (PATH configuration)
    for resource_type in config["PATH"]:
        database.add_resource({resource_type: config["PATH"][resource_type]})
    exc.done()

    # Slow execution skip the creation of data
    if not Fast:
        list_raw_files = os.listdir(database.folders["raw"])

        if "Rawdata" in config["PATH"]:
            exc.run("📥 Import raw data")
            database.import_raw(config["PATH"]["Rawdata"])
            exc.done()

        # Check if the file "Remarks and parsers" exist
        if "Remarks" in config["PATH"]:
            exc.run("📥 Import remarks")
            database.import_remarks(config["PATH"]["Remarks"], config["EXECUTION"]["parsers"])
            exc.done()

        # Parse data
        if "Parsers" in config["EXECUTION"]:
            # If the user provide additional paths that used in the parsers, add these paths to the database
            if "PARSERS SETUP" in config.sections():
                database.parsers_setup = dict(config["PARSERS SETUP"])

        exc.run("📑 Parse metadata")
        # Create the metadata file. (Summary of each patient)
        database.parse_metadata(config["EXECUTION"]["Parsers"])
        exc.done()

        # Format and aggregate "Rawdata" and "Remarks" information
        exc.run("🧹 Clean raw data")

        newlist_raw_files = os.listdir(database.folders['raw'])
        list_updtfiles = [x for x in list(set(list_raw_files) - set(newlist_raw_files)) + list(
            set(newlist_raw_files) - set(list_raw_files))]
        patient_ids_updtfiles = list(
            set([x[:database.id_length] for x in list_updtfiles if ((x.find('axe') >= 0) | (x.find('voi') >= 0))]))
        exc.done()
        # Identify patients that required a processing of data
        try:
            exc.run('⚙️ Process data')
            exc.msg(f"\t{len(patient_ids_updtfiles)} patient(s) required data processing")
            # Create the data file for each patient.
            database.generate_data(patient_ids=patient_ids_updtfiles)
            exc.done()

        except Exception:
            try:
                exc_info = sys.exc_info()
                TypeError("Again !?!")
            finally:
                traceback.print_exception(*exc_info)
                [os.remove(os.path.join(database.folders["raw"], f)) for f in list_updtfiles]
                exc.error("Failed process data or generate report")
                exc.stop()

        # Additional data can be manually add to previous data according to the appropriate parser
        if "parsers" in config["EXECUTION"]:
            exc.run("🔍 Parse data")
            database.parse_data(config["EXECUTION"]["parsers"])
            exc.done()

        # Add RECIST response for each patient
        exc.run("🧬 Create response")

        # TODO REMOVE CONDITIONNAL
        if database.options['name'] == "DUMMY":
            metric = "Volume"
        else:
            metric = "Diameter"

        if DEFAULT_INIT_FILE == "nanogbm.ini":
            database.add_response_data(criteria="computed RANO", metric=metric)
            database.add_response_data(criteria="computed RANO no clinic", metric='Diameter_intern')
        else:
            database.add_response_data(criteria="rRECIST", metric=metric)
        exc.done()

        # Concatenate all the data in one file.
        exc.run("✏️ Create Patients_data")
        read_all_excel_files(database)
        exc.done()

    exc.run("🚀 Load in cache the data")
    loading_datas(database, config)
    exc.done()


def loading_datas(database, config):
    database.new_version = eval(config["EXECUTION"]["new_version"])

    # Make sure to load the last data.
    database.metadata_loaded = False
    database.patients_data_loaded = False

    # load in cache the dataframe
    database.load_metadata()
    database.load_data()


def analyze_results(database: Database, config: configparser, exc: Run = None):
    """Process the analysis and create resulting figures"""
    if exc is None:
        exc = Run()
    exc.run('📊 Creation of Figures')

    options = database.options
    RED = "\033[1;31m"
    RESET = "\033[0;0m"
    GREEN = "\033[1;32m"
    GREEN_RESET = "\033[0;0m"
    BOLD = "\033[1m"
    BOLD_RESET = "\033[0m"

    if "Analyses" in config["EXECUTION"]:
        # Export the ini file in the figure folder.
        with open(os.path.join(database.folders['figures'], 'ini.txt'), 'w') as file:
            config.write(file)
        # Import the module specified by the 'Analyses' key in 'EXECUTION'
        p = import_module(f'ini.{config["EXECUTION"]["Analyses"]}')

        # Get the analysis pipeline from the imported module
        pipe = p.analysis_pipe()
        if not pipe:
            exc.msg('❌ No analysis specified in the analysis pipeline ❌')
            return
        # for each population, it will make all the graph with the new pops
        for pop in config['POPULATION']:
            database.create_population_directory(pop)
            population = parse_value(config['POPULATION'][pop])
            # while cutoff_date <= end_date:
            # Iterate through each analysis and its parameters in the pipeline
            for graph, parameters in pipe.items():
                func = globals()[graph]
                if func:
                    try:
                        if isinstance(parameters, dict):
                            parameters['population'] = population
                            parameters['population_text'] = pop
                            fig = func(database, options=options, **parameters)
                            if fig is None:
                                exc.msg(
                                    f'\t❌ Analysis "{RED}{graph}{RESET}": {parameters} failed {RED}return None{RESET}')
                                exc.msg(Exception)
                            else:
                                exc.msg(
                                    f'\t✅ Analysis "{BOLD}{graph}{BOLD_RESET}" with parameters {GREEN}{parameters}{GREEN_RESET}: done'
                                )
                        elif isinstance(parameters, list):
                            for parameter in parameters:
                                parameter['population'] = population
                                parameter['population_text'] = pop
                                try:
                                    fig = func(database, options=options, **parameter)
                                    if fig is None:
                                        exc.msg(
                                            f'\t❌ Analysis "{RED}{graph}{RESET}": {parameters} failed {RED}Return None{RESET}')
                                    else:
                                        exc.msg(
                                            f'\t✅ Analysis "{BOLD}{graph}{BOLD_RESET}" with parameters: {GREEN}{parameter}{GREEN_RESET}: done'
                                        )
                                except Exception as e:
                                    exc.msg(f'\t❌ Analysis "{RED}{graph}{RESET}": {parameter} failed')
                                    exc.msg(e)
                                    exc.done()
                        else:
                            exc.msg(
                                f'\t❌ Invalid parameter(s) for {RED}{graph}{RESET} with parameters: {RED}{parameters}{RESET}'
                            )
                            exc.done()
                    except Exception as e:
                        exc.msg(f'\t❌ Analysis "{RED}{graph}{RESET}": {parameters} failed: {e}')
                        exc.done()
                        traceback.print_exc()
                else:
                    exc.msg(f'\t❌ Analysis "{graph}" is {RED}invalid{RESET}!')
                    exc.done()

                plt.close('all')

    else:
        exc.msg("\t❌ No analysis given, skipped!")

    figures_path = database.folders['figures']
    parent_folder = os.path.dirname(figures_path)
    parent_folder_uri = Path(parent_folder).as_uri()
    exc.run("📁 Path to Figures")
    exc.msg(f"  {parent_folder_uri}")
    exc.done()


def create_database_pickles(database, config, path=None):
    """Save a database object to a pickle file."""
    # Get the values under the 'Population' section
    population_values = config['POPULATION']
    pop = {}

    # Convert lists to Python lists
    for key, value in population_values.items():
        pop[key] = value
    database.options['all_population_of_ini_file'] = pop
    name = database.options.get('name').lower()
    if path is None:
        path = f"./dashboard_streamlit/database_object/database_{name}.pkl"
    # Save the database object to a file
    with open(path, "wb") as file:
        pickle.dump(database, file)


def generate_report(database: Database, config: configparser, exc: Run = None):
    """Generate the final report of the results obtained with the analysis"""
    if exc is None:
        exc = Run()

    # Check if the 'Report' key is truthy in the 'EXECUTION' section of 'config'
    if eval(config["EXECUTION"]["Report"]):
        try:
            # Run the 'Generate report' command and print the number of patients in the database
            exc.run("Generate report")
            exc.msg(f"\t{len(database.metadata.Patient.unique())} patients in database")
            # Generate the report using the database
            database.generate_report()
            # Call the 'done' method to indicate the completion of report generation
            exc.done()
        except:
            # If an exception occurs during report generation, print the traceback
            try:
                exc_info = sys.exc_info()
                TypeError("Again !?!")
            finally:
                traceback.print_exception(*exc_info)

# MAIN FUNCTION
def analysis(init_file: str = DEFAULT_INIT_FILE, create_figure=True):
    """Main function used to execute the different parts of the complete processing"""
    exc = Run()
    config = load_configuration(init_file, exc)
    if "PATH" in config:
        options = get_options(config, exc)
        database = create_database(config, options, exc)
        import_data(database, config, exc)
        create_database_pickles(database, config)
        if create_figure != 'False':
            analyze_results(database, config, exc)

        if eval(config["EXECUTION"]["Report"]):
            generate_report(database, config)


    else:
        exc.error("Please enter a valid PATH section in the ini file")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        analysis(sys.argv[1], sys.argv[2])
    else:
        analysis()
