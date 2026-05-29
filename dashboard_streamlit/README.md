# Oncology Analysis Dashboard

## Usage

The Oncology Analysis Dashboard is a comprehensive tool for analyzing oncology trial data. Below is a guide on how to use each of the available pages and their functionalities.

**Running the Dashboard:**

Make sure your conda env oncology is activate.
```bash
run exe.bat
or 
streamlit run ".\dashboard.py"
```

This will open the dashboard in your default web browser.

### 1. Figures Page

1. **Generate Data:**
   - [IN PROGRESS] Click the "Generate Data" button to generate data for the analysis. Only need to create the data once.

2. **Select Trial:**
   - Choose a trial from the dropdown menu.

3. **Navigate to Figures:**
   - Use the sidebar to select the "Figures" page.

4. **View Analysis Figures:**
   - The dashboard displays analysis figures in columns.
   
5. **Options:**
   - On the left sidebar, you will find various options for configuring the clinical trial analysis. These options include:
     - Cutoff Date
     - Follow-up time
     - Groups
     - Visits
     - Metric
     - Your population list : a subset population (you need to chose 'supp' in population below)
     - Population ('All', 'itt', 'mitt', (pop in the ini file) or subset population (list): 'supp')
     - Criteria Response
     - Censoring Patient if missing Data
     - Post-Trial Outcomes
   - Adjust these options to customize your analysis according to the specific requirements of the clinical trial data.

5. **Save Figures:**
   - Optionally, save figures to a specified directory by checking the "Save figure?" checkbox.
   - Figures will be saved in PNG and SVG formats in the selected directory.

### 2. Subset of Population Page

1. **Navigate to Subset of Population:**
   - Use the sidebar to select the "Subset of Population" page.

2. **Filter and Group Data:**
   - Choose the desired population by providing criteria like age, gender, or any relevant column.
   - Select columns for comparison using the multiselect dropdowns.
   - Choose the columns for filtering with greater than or less than conditions.
   - Optionally, group the data by selecting columns for groupby.

3. **View Filtered Data:**
   - The filtered data, along with the selected columns, will be displayed in a dataframe.

4. **Copy Subset Population:**
   - Copy the list of unique patient IDs in the subset population to the clipboard by clicking the "Copy List to Clipboard" button.
   - Useful for further analysis or reference.
5. **Export population into ini files:**
   - Click the "Export Population INI" button to directly export the selected population to the INI file.
   - After exporting, you can use the new population.

### 3. Cancer type distribution Page
[In Progress] This page is for visual purpose only.


## Notes

- Make sure to have Python installed (`python.org/downloads`).
- Install required packages using `pip install -r requirements.txt`.

Deep appreciation to Streamlit for providing a robust and elegant platform, enabling us to create professional and
interactive data visualizations effortlessly
```
- NHTherAGuIX - Data Processing Unit