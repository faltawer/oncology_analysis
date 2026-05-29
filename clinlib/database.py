import os
import shutil
import warnings
from datetime import datetime
from importlib import import_module

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from concurrent.futures import ThreadPoolExecutor

from functions.utils.read_raw_data import excel_generator
from functions.utils.utils import compute_revised_RECIST, computed_RANO, compute_RANO_intern


class Database:
    """Database class"""

    def __init__(self, path, idlength=2, skiprow_in_metadata_file=0, cutoff_date=None, clear_on_init=True,
                 options={}):
        self.path = os.path.abspath(path)
        self.id_length = idlength
        self.skiprow_in_metadata_file = skiprow_in_metadata_file
        self.cutoff_date = cutoff_date

        # This variable can be used to link additional files such as the clinical data file
        self.resources = {}

        # Create database structure (folders)
        self.folders = {}

        # Initialize patients_data and metadata; if they are loaded, set the corresponding flags to True.
        self.patients_data = pd.DataFrame()
        self.metadata = pd.DataFrame()
        self.patients_data_loaded = False
        self.metadata_loaded = False

        # Use the old or the new_version
        self.new_version = False

        for folder in ['raw', 'data', 'figures', 'reports']:
            self.folders[folder] = os.path.join(self.path, folder)
            if not os.path.exists(os.path.join(self.path, folder)):
                os.makedirs(os.path.join(self.path, folder))

        # Add option parameters if specified
        # self.options['']
        self.options = options
        self.config = None

        # Provide space for any paths needed by parsers
        self.parsers_setup = {}

        # Instantiate the 'inner' patient class
        self.patient = Patient(cutoff_date=self.cutoff_date, database=self)

        # Check if clear_on_init is True, and if so, clear the 'figures' folder
        if clear_on_init:
            self.clear()

        # Remove empty folder
        self.clear_empty_figures_folders()
        # Create timestamped directory on initialization
        self.create_timestamped_directory()

    def create_timestamped_directory(self, base_directory='figures'):
        """ This method generates a timestamped directory name based on the current date
        and time (in the format YYYY-MM-DD-HH-MM-SS) and creates the directory within
        the specified base directory. If the base directory does not exist, it will
        be created as well."""
        now = datetime.now()
        # Format the date and time as YYYY-MM-DD-HH-MM-SS
        timestamp = now.strftime("%Y-%m-%d_%H-%M-%S")
        directory_name = f"{timestamp}"
        directory_path = os.path.join(self.folders[base_directory], directory_name)
        os.makedirs(directory_path, exist_ok=True)
        self.folders['figures'] = directory_path
        self.folders['temp_figures'] = directory_path

    def create_population_directory(self, population_name="Population"):
        """ This method generates a directory with population name and creates the directory within
        the timestamped directory. If the directory does not exist, it will
        be created as well."""
        self.folders['figures'] = self.folders['temp_figures']
        self.options['population_name'] = f"{population_name}"
        directory_name = f"{population_name}"
        directory_path = os.path.join(self.folders['figures'], directory_name)
        os.makedirs(directory_path, exist_ok=True)
        self.folders['figures'] = directory_path

    # def set_idlength(self, id_length):
    #     self.id_length = id_length

    # def set_cutoff_date(self, date, format='%d/%m/%Y'):
    #     self.cutoff_date = datetime.strptime(date, format)

    # def get_patient_ids(self):
    #     return sorted(list(set([file[:self.id_length] for file in os.listdir(self.folders['data'])])))

    # def get_patient_ids(self, population='all'):
    #     metadata = self.get_metadata(population)
    #
    #     if not metadata.empty:
    #         return sorted(list(set(metadata['Patient'])))
    #     else:
    #         return []

    def get_patients(self, patient_ids=None, population='all'):
        if patient_ids is None:
            metadata = self.get_metadata(population)
            if not metadata.empty:
                patient_ids = sorted(list(set(metadata['Patient'])))
            else:
                patient_ids = []

        return [Patient(p, self.folders['raw'], self.folders['data'], self.folders['reports'],
                        cutoff_date=self.cutoff_date, database=self) for p in patient_ids]

    def get_data(self, patient_ids=None):  # TODO Remove ?
        data_frames = []
        for patient in self.get_patients(patient_ids):
            data_frames.append(patient.get_data())
        data = pd.concat(data_frames)
        return data

    def load_metadata(self):
        if 'metadata' in self.resources.keys() and (not self.metadata_loaded or self.metadata.empty):
            self.metadata = pd.read_excel(self.resources['metadata'], skiprows=range(self.skiprow_in_metadata_file),
                                          engine='openpyxl', dtype={'Patient': str, 'Group': str}).dropna(how='all',
                                                                                                          axis=0)
            # TODO DO A SYSTEM TO HAVE/KEEP END/START
            self.metadata['End_copy'] = self.metadata["End"].copy()
            self.metadata['Event_copy'] = self.metadata['Event']
            self.metadata['Start_copy'] = self.metadata["Start"]
            self.metadata_loaded = True

    def load_data(self):
        if not self.patients_data_loaded:
            if 'patients_data' in self.resources.keys() and self.patients_data.empty and not 'skip_data' in self.resources.keys():
                self.patients_data = pd.read_excel(self.resources['patients_data'],
                                                   dtype={"Patient": str, "Group": str},
                                                   parse_dates=['Study'],
                                                   engine='openpyxl')
                self.patients_data_loaded = True

    def get_patients_data(self, label_map=None, population=None, Group=None, cutoff=None):
        """
        Retrieve the 'patients_data' DataFrame from resources if not already loaded.

        If 'patients_data' is present in the resources dictionary and the self.patients_data DataFrame is empty,
        it loads the data from an Excel file specified in resources and assigns it to self.patients_data.

        Use the variable patients_response for the all criteria response
        Use the variable patients_data for global data
        Use the variable patients_metric for specific
        Returns:
            pandas.DataFrame: The 'patients_data' DataFrame.
        """
        self.load_data()

        filtered_data = self.patients_data.copy()
        if label_map:
            filtered_data = filtered_data[filtered_data['Map'] == label_map]
        if population:
            population = self.get_metadata(population)['Patient']
            filtered_data = filtered_data[filtered_data['Patient'].isin(population)]
            # Convert 'Patient' column to set for faster membership test
            patient_set = set(filtered_data['Patient'])

            # Filter out patients that already exist in filtered_data
            new_patients = [patient for patient in population if patient not in patient_set]

            # Concatenate the new patients and group with filtered_data
            filtered_data = pd.concat([filtered_data, self.get_metadata(new_patients)[['Patient', 'Group']]],
                                      ignore_index=True)
            if Group:
                filtered_data = filtered_data[filtered_data['Group'] == Group]
        # if cutoff is not None :
        #     filtered_data = filtered_data['Study']>cutoff
        return filtered_data

    def get_metadata(self, population='all'):
        """which = either a str ('mitt', 'pp', 'all', 'randomized') or a list of patient
        return metadata with the population filter"""

        # Load metadata
        self.load_metadata()

        # Prepocess metadata by changing the end and the start.
        self.preprocess_metadata()
        if isinstance(population, str):
            return self.string_to_population_list(population)

        # which is a list => return the metadata filter
        if isinstance(population, list):
            return self.metadata[self.metadata['Patient'].isin(population)]

    def string_to_population_list(self, population):
        # TODO voir pour l'ajout en amont du code
        population = population.lower()

        if population == 'all':
            return self.metadata.reset_index(drop=True)

        elif (population == 'randomized') or (population == 'itt'):
            return self.metadata.dropna(subset=['Group']).reset_index(drop=True)

        elif population == 'mitt':
            return self.metadata[~self.metadata['Start'].isna()].dropna(subset=['Group']).reset_index(drop=True)

        elif population == 'pp':
            if "Complete treatment" in self.metadata.columns:
                return self.metadata[
                    (~self.metadata["Start"].isna()) & (self.metadata["Complete treatment"].fillna(True))]
            else:
                return self.metadata[~self.metadata["Start"].isna()].reset_index(drop=True)

    def preprocess_metadata(self):
        # Guard: create _copy columns if they don't exist yet
        if 'End_copy' not in self.metadata.columns:
            self.metadata['End_copy'] = self.metadata["End"].copy()
        if 'Event_copy' not in self.metadata.columns:
            self.metadata['Event_copy'] = self.metadata['Event'].copy()
        if 'Start_copy' not in self.metadata.columns:
            self.metadata['Start_copy'] = self.metadata["Start"].copy()

        # Reset from copies
        self.metadata["End"] = self.metadata['End_copy']
        self.metadata["Start"] = self.metadata['Start_copy']
        self.metadata['Event'] = self.metadata['Event_copy']

        self.metadata['Start'] = self.metadata[self.options.get('start', 'Start')]

    def parse_metadata(self, parser=None):
        if os.path.isfile(os.path.join("parsers", parser + ".py")):
            parsers = import_module("parsers.%s" % parser)
            if "parse_metadata" in dir(parsers):
                parsers.parse_metadata(self)
            else:
                warnings.warn("Parser for metadata doest not exist! Should be named 'parse_metadata'")
        else:
            warnings.warn("File of parsers does not exist!")

    def import_remarks(self, path, parser=None):
        if os.path.isfile(os.path.join("parsers", parser + ".py")):
            parsers = import_module("parsers.%s" % parser)
            if "import_remarks" in dir(parsers):
                parsers.import_remarks(self, path)
            else:
                warnings.warn("Parser for importing remarks does not exist! Should be named 'import_remarks'")
        else:
            warnings.warn("File of parsers does not exist!")

    def change_group_in_metadata(self):
        """Change the Group columns to another columns"""
        # Reset the Group by default
        self.metadata['Group'] = self.metadata['Group_copy']

        # Change the Group with the column selected
        col_groups = self.options.get('col_groups', None)
        if col_groups in self.metadata.columns:
            self.metadata['Group'] = self.metadata[col_groups]

    def parse_data(self, parser=None):
        if os.path.isfile(os.path.join("parsers", parser + ".py")):
            parsers = import_module("parsers.%s" % parser)
            if "parse_data" in dir(parsers):
                parsers.parse_data(self)
            else:
                warnings.warn("Parser for metadata does not exist! Should be named 'parse_data'")
        else:
            warnings.warn("File of parsers does not exist!")

    def add_resource(self, item):
        self.resources.update(item)

    def remove_resource(self, name):
        del self.resources[name]

    def import_raw(self, path, ext='.csv'):
        for file in os.listdir(path):
            if (('axes' in file) | ('voi' in file) | ('expe' in file) | ('safety' in file)) & file.endswith(ext):
                shutil.copy(os.path.join(path, file), os.path.join(self.path, 'raw'))

    def generate_data(self, patient_ids=None):
        if len(patient_ids) > 0:
            metadata = self.get_metadata(population='all').dropna(how='all')
            if type(metadata['Patient'][0]) is not str:
                metadata['Patient'] = [str(i).zfill(self.id_length) for i in metadata['Patient']]
            for patient in self.get_patients(patient_ids):
                patient.generate_data(metadata[metadata['Patient'] == patient.id])

    def generate_report(self, patient_ids=None):
        print("A nice pdf report named 'REPORT.pdf' should be generated in the path folder")

    def clear(self, patient_ids='', remove_figures=False):
        """Remove all the patient data's files & figures"""
        if isinstance(patient_ids, str):
            patient_ids = [patient_ids]
        for folder in self.folders:
            for f in os.listdir(self.folders[folder]):
                if os.path.isfile(os.path.join(self.folders[folder], f)) & np.array(
                        [p in f for p in patient_ids]).any():
                    os.remove(os.path.join(self.folders[folder], f))

        # Remove all the figure in the figure folder. By default, it's False.
        if 'figures' in self.folders and remove_figures == True:
            shutil.rmtree(self.folders['figures'])
            os.makedirs(self.folders['figures'])

    def clear_empty_figures_folders(self):
        """"Clear empty subdirectories within the 'figures' folder."""
        # TODO NE MARCHE PLUS A CAUSE DU FICHIER INI
        if 'figures' in self.folders:
            figures_folder = self.folders['figures']
            for subdir in os.listdir(figures_folder):
                subdir_path = os.path.join(figures_folder, subdir)
                if os.path.isdir(subdir_path) and not os.listdir(subdir_path):
                    shutil.rmtree(subdir_path)

    def export(self, path):
        if os.path.isdir(path):
            for d in self.folders.values():
                directory = os.path.basename(d)

                if os.path.exists(os.path.join(path, directory)):
                    shutil.rmtree(os.path.join(path, directory))
                shutil.copytree(d, os.path.join(path, directory))
        else:
            warnings.warn("Invalid path for export!")

    def add_response_data(self, criteria, metric='Diameter'):
        """Add response (RANO/RECIST) in the data"""
        metadata = self.get_metadata()
        result_response = {}

        # Fetch all patient data once before the loop
        all_patient_data = {patient.id: (patient.get_data(metric), patient.get_lesion(metric)) for patient in
                            self.get_patients()}

        if criteria == "computed RANO":
            RANO_all_patient = {patient.id: (patient.get_data("RANO")) for patient in
                                self.get_patients()}

        if "RANO" in criteria:
            IRM_date = pd.read_excel(self.resources['measures'], engine='openpyxl',
                                     sheet_name="IRM_date", index_col=0).T

        # Function to compute response for a single patient
        def compute_patient_response(patient_id):

            diameter, lesion = all_patient_data[patient_id]
            response = pd.DataFrame([])

            # Compute response
            if not lesion.empty and "Baseline" in diameter.Session.unique():
                if criteria == 'rRECIST':
                    if (not lesion.empty) & (not diameter.empty):
                        response = compute_revised_RECIST(diameter, lesion)

                elif criteria == 'computed RANO':
                    RANO = RANO_all_patient[patient_id]
                    if (not lesion.empty) & (not diameter.empty):
                        response = computed_RANO(diameter, lesion, RANO)

                elif criteria == 'computed RANO no clinic':
                    # RANO = RANO_all_patient_nc[patient_id]
                    if (not lesion.empty) & (not diameter.empty):
                        response = compute_RANO_intern(diameter, lesion)

                response = response.merge(diameter[['Session', 'Study']].drop_duplicates('Session'), on='Session')
                response = response[['Time', 'Study', 'Session', 'Evolution', 'Response']]

                # TODO CHANGE FOR IRM WITH START +DELTA
                # ADD FOR NANOGBM STUDY. ADD THE IRM DATE TO THE RESPONSE
                if response['Study'].isna().any() or response[response['Session'] == 'Baseline']['Study'].isna().any():
                    if patient_id in IRM_date:  # Check if patient_id exists in IRM_date
                        response['Study'] = response['Session'].map(IRM_date[patient_id])
                    else:
                        if isinstance(response['Study'].iloc[0], pd.Timestamp):
                            response['Study'] = response['Study'].iloc[0] + pd.to_timedelta(response['Time'], unit='d')
                        else:
                            start = metadata[metadata['Patient'] == patient_id]['Start'].values[0]
                            response['Study'] = start + pd.to_timedelta(response['Time'], unit='d')
                            # print("NANOGBM study not found for patient: ", patient_id, 'Database line 384')

                # ADD FOR NANOGBM STUDY. ADD THE IRM DATE TO THE RESPONSE

                # response = compute_response(diameter, lesion, criteria, RANO).reset_index(names='Session')
                # Add Study column to the response DataFrame

                return patient_id, response
            else:
                response = pd.DataFrame(columns=['Time', 'Study', 'Session', 'Evolution', 'Response'])
                return patient_id, response

        # Parallel processing to compute responses
        with ThreadPoolExecutor() as executor:
            results = executor.map(compute_patient_response, all_patient_data.keys())

        # Collect results
        for patient_id, response in results:
            result_response[patient_id] = response

        path_data = self.folders['data']
        # Batch writing to Excel
        for file in os.listdir(path_data):
            # Extract the patient identifier from the file name
            patient = file[:self.options['id_length']]
            result_per_patient = result_response.get(patient)
            excel_file = os.path.join(path_data, patient + ".xlsx")
            if os.path.isfile(excel_file) and result_per_patient is not None:
                with pd.ExcelWriter(excel_file, engine="openpyxl", mode="a", if_sheet_exists='replace') as writer:
                    result_per_patient.to_excel(writer, criteria, index=False)

        return result_response


class Patient:

    def __init__(self, id='ID', folder_raw=os.getcwd(), folder_data=os.getcwd(),
                 folder_report=os.getcwd(),
                 cutoff_date=None, database=None):
        self.id = id
        self.cutoff_date = cutoff_date
        self.database = database
        self.patients_data = pd.DataFrame()
        self.patients_data_loaded = False
        # self.patients_data = patients_data if patients_data is not None else pd.DataFrame()

        self.files = {
            'raw': [os.path.relpath(os.path.join(folder_raw, file), os.getcwd())
                    for file in os.listdir(folder_raw)
                    if file.startswith(id)],
            'data': os.path.relpath(os.path.join(folder_data, id + '.xlsx'), os.getcwd()),
            'report': os.path.relpath(os.path.join(folder_report, id + '.pdf'), os.getcwd())
        }

    def generate_data(self, metadata):
        """
        Used to create a .xlsx file with data, one parameter per sheet (sheetname is the parameter)
        """
        excel_generator(self.files["raw"], self.files["data"], metadata)

    def get_lesion(self, parameters='Volume', ref=None, min_size=0, max_number=5):
        """
        Used to identify specific lesions
        """

        data = self.get_data(parameters).reset_index(drop=True)
        small_diameter = self.get_data("d").reset_index(drop=True)

        d = pd.DataFrame([])
        # print('CAREFULL ONLY FOR FILTER 1CM')
        # if not data.empty and not small_diameter.empty and parameters == "Diameter":
        #     if np.array([x in data.columns for x in ['Time', 'Session', 'Value', 'VOI']]).all():
        #         if ref is None:
        #             ref = data[data['Time'] == data['Time'].min()]['Session'].values[0]
        #         data = data[(data['Session'] == ref)]
        #         small_diameter = small_diameter[(small_diameter['Session'] == ref)]
        #         # filter only the lesions with more than 1cm (small+diameter)
        #         d = data['Value'] + small_diameter['Value'] >= 10
        #         d.index = data['VOI'].values[d.index]

        if not data.empty:
            if np.array([x in data.columns for x in ['Time', 'Session', 'Value', 'VOI']]).all():
                if ref is None:
                    ref = data[data['Time'] == data['Time'].min()]['Session'].values[0]
                data = data[(data['Session'] == ref)]
                d = data[data['Value'] >= min_size]['Value']

                if not d.empty:
                    d = d >= d[d.index[np.argsort(d).values][(-max_number if len(d) >= max_number else -len(d))]]
                    d = pd.Series([idx in d.index[d] for idx in range(len(data))])

                d.name = None
                d.index = data['VOI'].values[d.index]

        return d

    def get_data(self, parameters=None, norm=False):
        """
        Used to create a structure of data from the .xlsx file data
        """

        if self.database.new_version:
            if not self.patients_data_loaded:
                self.patients_data = self.database.get_patients_data()
                self.patients_data_loaded = True

            if not self.patients_data.empty:
                data = self.patients_data[self.patients_data["Patient"] == self.id]

                if parameters is not None:
                    data = data[data["Map"] == parameters]

                # if self.cutoff_date is not None:
                #     data = data[data["Study"] <= self.cutoff_date]
            else:
                warnings.warn("No data in patients_data")

        else:
            if not os.path.exists(self.files["data"]):
                # warnings.warn("File {} does not exist!".format(self.files['data']))
                return pd.DataFrame([])

            wb = load_workbook(self.files["data"], read_only=True)
            data = {}

            if parameters is None:
                for sheet in wb.sheetnames:
                    data[sheet] = pd.read_excel(self.files["data"], sheet_name=sheet)
                parameters = wb.sheetnames

            flag = False
            if type(parameters) is str:
                parameters = [parameters]
                flag = True

            if type(parameters) is list:
                if np.array(True if x is str else False for x in parameters).all():
                    for sheet in parameters:
                        if sheet in wb.sheetnames:

                            data[sheet] = pd.read_excel(self.files["data"], sheet_name=sheet)
                            # if self.cutoff_date is not None:
                            #     data[sheet] = data[sheet].fillna(
                            #         value={'Study': pd.Timestamp.min})  # Avoid error due to NA values
                            #     data[sheet] = data[sheet].loc[data[sheet]["Study"] <= self.cutoff_date]
                            #     # TODO CHANGE THE CUTOFF DATE TO AVOID REMOVING NEW DATA
                        else:
                            data[sheet] = pd.DataFrame([])
            if flag:
                data = data[parameters[0]]
        return data.reset_index(drop=True)

    def get_bm(self, which="valids", output=None):  # TODO: this function is no longer needed, please check
        """
        Used to identify specific brain metastasis
        """
        diam = self.get_data("d")
        Diam = self.get_data("Diameter")
        d = pd.Series([], dtype=bool)
        val = pd.Series([], dtype=float)

        if (not diam.empty) & (not Diam.empty):
            diam = diam[diam["Session"] == "Baseline"]
            Diam = Diam[Diam["Session"] == "Baseline"]

            if which == "largest":
                d = Diam["Value"] == Diam["Value"].max()

            if which == "valids":
                d = (diam["Value"] + Diam["Value"]) >= 10

            if which == "targets":
                d = Diam["Value"][Diam["Value"] >= 5]
                d = (d >= d[d.index[np.argsort(d).values][(-5 if len(d) >= 5 else -len(d))]])
                d = pd.Series([True if idx in d.index[d] else False for idx in range(len(Diam["Value"]))])

            if which == "all":
                d = (diam["Value"] + Diam["Value"]) >= 0

            val = Diam["Value"]
            val.name = None
            val.index = Diam["VOI"].values[d.index]

            d.name = None
            d.index = Diam["VOI"].values[d.index]

        if output == "value":
            return d, val
        else:
            return d
