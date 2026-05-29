
---

# Database Class Documentation

## Overview

The `Database` class is designed for managing and analyzing medical data within a structured directory. It provides functionality for organizing data, parsing metadata, importing resources, and generating reports.

## Class Initialization

### `Database(path, idlength=2, skiprow_in_metadata_file=0, cutoff_date=None, clear_on_init=True, options={})`

- **Parameters:**
  - `path` (str): The root directory path of the database.
  - `idlength` (int, optional): The length of patient IDs (default is 2).
  - `skiprow_in_metadata_file` (int, optional): Number of rows to skip when reading the metadata file (default is 0).
  - `cutoff_date` (datetime, optional): The cutoff date for data analysis.
  - `clear_on_init` (bool, optional): If True, clears the 'figures' folder during initialization.
  - `options` (dict, optional): Additional options for the database.

- **Attributes:**
  - `path` (str): Absolute path to the database directory.
  - `id_length` (int): Length of patient IDs.
  - `skiprow_in_metadata_file` (int): Number of rows to skip when reading metadata file.
  - `cutoff_date` (datetime): Cutoff date for data analysis.
  - `resources` (dict): Additional files or resources linked to the database.
  - `folders` (dict): Paths to various subfolders within the database.
  - `options` (dict): Additional options for the database.
  - `parsers_setup` (dict): Paths needed by parsers.
  - `patient` (Patient): An inner patient class for managing patient-specific data.

- **Methods:**
  - `create_timestamped_directory(base_directory='figures')`: Creates a timestamped directory for storing figures.
  - `set_idlength(id_length)`: Sets the patient ID length.
  - `set_cutoff_date(date, format='%d/%m/%Y')`: Sets the cutoff date.
  - `get_patient_ids()`: Retrieves a list of unique patient IDs.
  - `get_patients(patient_ids=None)`: Retrieves a list of `Patient` objects.
  - `get_patients_group()`: Groups patients by their treatment group.
  - `get_data(patient_ids=None)`: Retrieves data for specified patients.
  - `get_metadata(which='in')`: Retrieves metadata based on the specified criteria.
  - `parse_metadata(parser=None)`: Parses metadata using a custom parser.
  - `import_remarks(path, parser=None)`: Imports remarks using a custom parser.
  - `parse_data(parser=None)`: Parses data using a custom parser.
  - `add_resource(item)`: Adds a resource to the database.
  - `remove_resource(name)`: Removes a resource from the database.
  - `import_raw(path, ext='.csv')`: Imports raw data files to the 'raw' folder.
  - `generate_data(patient_ids=None)`: Generates data for specified patients.
  - `generate_report(patient_ids=None)`: Generates a PDF report for specified patients.
  - `clear(patient_ids='', remove_figures=True)`: Clears data and figures for specified patients.
  - `clear_empty_figures_folders()`: Clears empty subdirectories in the 'figures' folder.
  - `export(path)`: Exports the database to a specified directory.
  - `disp()`: Placeholder method for future enhancements.

## Inner Class: Patient

The `Patient` class is an inner class of `Database` for managing patient-specific data.

### `Patient(id='ID', folder_raw=os.getcwd(), folder_data=os.getcwd(), folder_report=os.getcwd(), cutoff_date=None)`

- **Parameters:**
  - `id` (str): Patient ID.
  - `folder_raw` (str): Path to the raw data folder.
  - `folder_data` (str): Path to the data folder.
  - `folder_report` (str): Path to the report folder.
  - `cutoff_date` (datetime): Cutoff date for data analysis.

- **Attributes:**
  - `id` (str): Patient ID.
  - `cutoff_date` (datetime): Cutoff date for data analysis.
  - `files` (dict): Paths to various files associated with the patient.

- **Methods:**
  - `set_files(label, files)`: Sets the file paths for the patient.
  - `add_files(label, files)`: Adds file paths for the patient.
  - `remove_files(label, files)`: Removes specified files.
  - `set_cutoff_date(date=None)`: Sets the patient's cutoff date.
  - `generate_data(metadata)`: Generates patient-specific data.
  - `get_lesion(label='Volume', ref=None, min_size=5, max_number=5)`: Retrieves specific lesions.

## Example Usage

```python
# Import the necessary libraries and modules
import os
from datetime import datetime
from database import Database

# Define the path to your database directory
database_path = '/path/to/medical_database'

# Initialize a Database object
database = Database(path=database_path, idlength=2, clear_on_init=True)

# Set the cutoff date for data analysis (optional)
cutoff_date = datetime(2023, 5, 15)
database.set_cutoff_date(cutoff_date)

# Import raw medical data to the 'raw' folder (provide the path to your raw data)
raw_data_path = '/path/to/raw/medical_data'
database.import_raw(raw_data_path, ext='.csv')

# Parse metadata (assuming you have a custom parser for metadata)
database.parse_metadata(parser='metadata_parser')

# Import additional resources (e.g., clinical data)
clinical_data_path = '/path/to/clinical_data.xlsx'
database.add_resource({'clinical_data': clinical_data_path})

# Generate patient-specific medical data
patient_ids = database.get_patient_ids()
database.generate_data(patient_ids=patient_ids)

# Get a list of patient objects
patients = database.get_patients(patient_ids=patient_ids)

# Export the database to a different directory
export_path = '/path/to/exported_database'
database.export(export_path)

# Clear data and figures for a specific patient
patient_to_clear = '01'
database.clear(patient_ids=patient_to_clear)

# Generate a PDF report for a specific patient
patient_to_report = '02'
database.generate_report(patient_ids=patient_to_report)
---
