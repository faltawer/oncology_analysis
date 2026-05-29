import pickle
import pytest
from pandas.testing import assert_frame_equal

from functions.figures.response_analysis import responses_rates_side_by_side
from functions.figures.time_to_event_analysis import kaplan_meier_plot, swimmer_plot


class TestDatabase:
    """
    Test class for database-related functions and comparisons.
    """

    def setup_class(cls):
        """Set up class variables for paths"""
        cls.init_file = 'dummy'
        cls.path = fr".\new_figures\database_{cls.init_file}_new_figures.pkl"
        cls.path_reference = fr".\reference\database_{cls.init_file}_reference.pkl"

    @staticmethod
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

    @staticmethod
    def load_legend_from_plot(path, plot_function):
        """
        Load the legend texts from a plot function.

        Args:
            path (str): Path to the database pickle file.
            plot_function (function): Function to generate the plot.

        Returns:
            list: List of legend texts.
        """
        database = TestDatabase.load_database(path)
        database.options['save_figure'] = False
        figure = plot_function(database, options=database.options, unit_test=True)
        legend = figure.figure.legend()
        legend_texts = [text.get_text() for text in legend.get_texts()]
        return legend_texts

    @staticmethod
    def load_kaplan_legend(path):
        return TestDatabase.load_legend_from_plot(path, kaplan_meier_plot)

    @staticmethod
    def load_swimmer_legend(path):
        return TestDatabase.load_legend_from_plot(path, swimmer_plot)

    @staticmethod
    def load_response_legend(path):
        return TestDatabase.load_legend_from_plot(path, responses_rates_side_by_side)

    @staticmethod
    def load_HR(path):
        """
        Load the HR value from the Kaplan-Meier plot.

        Args:
            path (str): Path to the database pickle file.

        Returns:
            str: HR value.
        """
        return TestDatabase.load_kaplan_legend(path)[5]

    @staticmethod
    def load_population_n(path):
        """
        Load the population size from the Kaplan-Meier plot.

        Args:
            path (str): Path to the database pickle file.

        Returns:
            str: Population size.
        """
        return TestDatabase.load_kaplan_legend(path)[2]

    @staticmethod
    def load_censored_patient(path):
        """
        Load the number of censored patients from the Kaplan-Meier plot.

        Args:
            path (str): Path to the database pickle file.

        Returns:
            str: Number of censored patients.
        """
        return TestDatabase.load_kaplan_legend(path)[4]

    def test_check_if_good_trial(self):
        """
        Test if the trial name matches the expected value.
        """
        database = self.load_database(self.path)
        assert self.init_file == database.options['name'].lower()

    def test_kaplan_meier_HR(self):
        """
        Test if the HR values are the same between database and reference.
        """
        reference_HR = 'Hazard ratio=0.63 (0.45-0.87)\nLog-rank test: p=0.01 (n=200)'
        assert self.load_HR(self.path) == reference_HR

    def test_kaplan_meier_pop(self):
        """
        Test if the population sizes are the same between database and reference.
        """
        reference_pop = 'Experimental (n=98): mS= 7.5\nMedian follow-up time: 20.0'
        assert self.load_population_n(self.path) == reference_pop

    def test_metadata_are_the_same(self):
        """
        Test if metadata DataFrames are the same between database and reference.
        """
        database = self.load_database(self.path)
        database_reference = self.load_database(self.path_reference)
        assert_frame_equal(database_reference.get_metadata(), database.get_metadata())

    def test_all_data_are_the_same(self):
        """
        Test if all data DataFrames are the same between database and reference.
        """
        database = self.load_database(self.path)
        database_reference = self.load_database(self.path_reference)
        assert_frame_equal(database_reference.get_all_data(), database.get_all_data())

    def test_all_data_count_of_patient_same_as_database(self):
        """
        Test if the list of patient are in all_data and database.
        """
        database = self.load_database(self.path)
        list_patient = database.get_all_data()['Patient'].unique()

        assert sorted(list_patient) == sorted(database.get_patient_ids())


if __name__ == "__main__":
    pytest.main()
