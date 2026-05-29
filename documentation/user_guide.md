
## 1. Configuration

Different variables can be defined here (e.g., paths of data). These changes will be saved in a configuration file (by default, ```config.ini```) and will therefore not have to be redefined each time. Note that program execution can also modify this file.

## 1.1. General

The database is a structure of files organized in different folders. Some files are mandatory and other are optionnals. Let first introduce the mandatory files and associated options (the next section for optional files and options).

All paths are given according to the root of the database, the default minimum structure is:
- a ```.\data\``` folder that contains the files of data (one per patient).
- a ```.\metadata.xlsx``` file that contains the metadata of patients.

## 1.2. Study design

The next options are used for specific analysis.
Some of these options allow to go further in the analyses and others to modify the analysis framework (e.g., the cut-off date allows repeating analyses at a given time).

Following parameter have to be modified in the configuration file in section ```Study```:
- ```cutoff date```.
- ```followup```: duration in days.
- ```groups```: list of groups separated by commas. Nota that the first group is used as reference.
- ```nber_patients```: number of total patients who have been/will be recruited.
- ```visits```: list of visits separated by commas. Format is unit letter and number (e.g., "W5" for 5 weeks or "M2" for 2 months).

