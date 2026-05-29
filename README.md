# OncologyAnalysis
Processing clinical data from oncology clinical trial.
![img.png](documentation/img.png)
## Installation
#### Download and install Anaconda from the official website: https://www.anaconda.com/download
#### Open Anaconda Power Shell.
#### Navigate to the location where you want to create your repository.
```bash
cd path
```
#### Download OncologyAnalysis from GitHub by running the following command:
```bash
git clone https://github.com/NH-TherAguix/OncologyAnalysis.git
cd OncologyAnalysis
```
####  Create a new Anaconda environment and install the required dependencies by running the following command:
```bash
conda env create -f environment.yml
conda activate oncology
pip install graphviz
```
Note : To export the env :
```bash
conda env export > environment.yml
```

####  Run the main script to start the analysis:
```bash
python main.py
```


## Usage
Once the project is set up and the main script is running, the OncologyAnalysis tool will process the clinical data and generate insights based on the provided data files. The results can be viewed and further analyzed using the appropriate visualizations or exported for external use.


## Inputs

### a) Configuration File / ini (Mandatory)

A configuration file is required for setting up the study parameters. The file should be in the `.ini` format and contain the following sections and elements (*is all the non mandatory):

```ini
[DEFAULT]
• Trial
• Nb_patients
• Followup (Duration of the study (month))
• Groups = ['GROUP1', 'GROUP2']
• Visits = ['W6', 'M3', 'M6', 'M9', 'M12', 'M24', ...]
• Metric = Diameter
• Criteria = rRECIST

[EXECUTION]
• Reset = False
• Report = True
• Parsers = dummy
• Analyses = dummy_pipe
• Statistics*
• Cutoff_date*
• Save_figure = True
• New_version = True

[ADVANCED]
• Id_length = 6
• Measures = NHT
• Adjust_pfs = False

[PATH]
• Database: Path to the data after parsing.
• Rawdata: Raw data from RMI.
• Remarks: Labels.
• Resource: Path to the data before parsing. 
• Experts*
• Clinic*
• Export*

[PARSERS SETUP]
Start_rando = Randomization
End = End

[POPULATION]
itt_rando = 'itt_rando'
mitt = 'mitt'
pp = 'pp'
Pronostic = ['01-001', '01-002', '01-003', '01-004', '01-005']
```
Note : In the 'ini' folder, there exists a Python script named 'rename_ini_file.py'. This script allows for rapid modification of specific text within all the .ini files present.

You can adjust the 'text_to_find' variable to specify the text you want to replace, and assign a replacement value to the 'replacement_text' variable. By running the script, all occurrences of 'text_to_find' within the .ini files will be replaced with 'replacement_text'.
```
Example:
text_to_find = r"USER\NHTheraguix Dropbox\USER"
replacement_text = r"new_USER\NHTheraguix Dropbox\new_USER"
```


### b) Clinical Data / Metadata (Mandatory)

Clinical data is essential for the analysis and should be provided in a table file, preferably in `.xlsx` format. The table must have a header row containing labels, and each subsequent row represents the information about a patient. The mandatory inputs include:

- Patient
- Group
- On study date
- Off study date
- Study exit date
- On treatment date
- Off treatment date
- Start
- End
- Event

The following inputs are optional:

- Study exit reason*
- Expected*

Note that this information can be directly entered in the table file or added using a parser function in the main file (see example).

### c) MRI Data

MRI data is crucial for specific analyses and should include the following mandatory inputs:

- Patient
- Group

### d) Labels* (Not Mandatory)

In the "Labels" folder, you may find two files for each patient (Annotated XX-XXX):

1. A PDF file: This contains a Brain MRI with the size in GB tumor. We will determine the GB count within the brain and its size.

2. An Excel file: This file contains GB values annotated with remarks such as "nécrosée," "disparue," "fragmentée," and "réapparu". These remarks are useful for the analyst but are not mandatory.

### e) Results* (Not Mandatory)

The "Results" folder contains the sizes (in mm²) of the GM tumor for each patient in all axes. This data is not mandatory but can be included for additional analysis and visualization purposes.

### f) Analyst/Pipe

The library provides various functions to aid the analyst. The following functions are available:

- From `functions.figures.study_enrollment`:
  - enrollment_flowchart
  - enrollment_summary
  - demographic_characteristics

- From `functions.figures.time_to_event_analysis` (for "basic" statistical analysis):
  - swimmer_plot
  - kaplan_meier_plot
  - forest_plot
  - multivariate_analysis
  - resume_os_pfs

- From `functions.figures.response_analysis` (Only for MRI data):
  - volumetry_plot
  - waterfall_plot
  - responses_rate_plot
  - disease_control_plot
  - responses_rate_bar_count
  - responses_rate_zone
  - responses_rates_side_by_side

- From `functions.figures.imaging_analysis` (Only for MRI data):
  - parameters_correlation
  - dose_effect_plot

- From `functions.figures.quality_control`:
  - data_compliance

## Creating the Analysis Pipe

To initiate the analysis pipeline, follow these steps:

1. Create a new Python file.
2. Define the function `analysis_pipe()`.
3. Select the desired parameters to include in the pipe by listing them in the `list_selected` variable.
4. Create a dictionary named `pipe`, where the keys are graph names, and the values are the corresponding parameters.
5. Return the `pipe` dictionary from the function.

Example:

```python
def analysis_pipe():
  # Pipe is a dictionary with key/value as graph/parameters
  # Define the graphs and their parameters in the pipe dictionary
    pipe = {
        'swimmer_plot':
            {'groupby': 'Phase'},

        'kaplan_meier_plot': [
            {'event': 'OS'},
            {'event': 'PFS'},
        ],

        'forest_plot':
            {'list_metadata': ['Age', 'Gender']}
      # Add more graphs and parameters as needed
    }

    return pipe

```
## Update
The file 'Update.mp' contains all the recent updates made on GitHub.

## Dashboard
Please refer to the Readme file located in the 'dashboard_streamlit' folder to use the dashboard.

## Unit test
In unit_test folder,
There are some unit-tests with dummy data.
One set of data is fix. The reference.
The other will be created with "generation_figure_uni_test.py". Please note, a dummy.pkl is necessary for this (Launch main.py with dummy)

----
```
NHTherAGuIX - Data Processing Unit
```