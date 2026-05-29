import os
import pickle
import shutil

from clinlib.execution import Run
from main import create_database_pickles, analyze_results

init_file = 'dummy'
parent_dir = os.path.abspath(os.path.join(os.getcwd(), *(['..'] * 1)))
path = os.path.join(parent_dir, "dashboard", "database_object", f"database_{init_file}.pkl")


def setup_folder_figure_for_unit_test(database, folder="new_figures"):
    database.folders['figures'] = f'./{folder}'
    database.folders['temp_figures'] = f'./{folder}'

    if not os.path.isdir(database.folders['figures']):
        os.makedirs(database.folders['figures'])

    # Clean the folder before
    for filename in os.listdir(f'./{folder}'):
        file_path = os.path.join(f'./{folder}', filename)
        try:
            if os.path.isfile(file_path) or os.path.islink(file_path):
                os.unlink(file_path)
            elif os.path.isdir(file_path):
                shutil.rmtree(file_path)
        except Exception as e:
            print('Failed to delete %s. Reason: %s' % (file_path, e))
    path = fr"./{folder}/database_dummy_{folder}.pkl"


    create_database_pickles(database, database.config, path)


def load_database(path):
    """
    Load a database object from the given path.

    Args:
        path (str): Path to the database pickle file.

    Returns:
        object: Loaded database object.
    """
    with open(path, "rb") as file:
        database = pickle.load(file)

    database.new_version = True
    database.save_figure = False

    return database


if __name__ == "__main__":
    """Create the new figures based on the latest generation of dummy.pickle"""

    print("Start the generation of figures according to current version of the library.")

    database = load_database(path)
    setup_folder_figure_for_unit_test(database)
    database.config["EXECUTION"]["Analyses"] = "dummy_unit_test_pipe"

    analyze_results(database, database.config, exc=Run())

    print('Add the new figures to tests/new_figures')
