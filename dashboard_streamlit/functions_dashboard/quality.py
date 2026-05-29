import os
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import requests
import streamlit as st


def create_dynamic_boxes(self, figure_quality, cols_per_row=2):
    """
    Creates dynamic boxes of figures based on the number of items in the figure_quality list.

    Args:
    figure_quality (list): List of figure names to be displayed.
    cols_per_row (int, optional): Number of columns per row. Defaults to 2.

    Returns:
    None
    """
    # Calculate the number of rows needed based on the number of items and cols_per_row
    num_items = len(figure_quality)
    num_rows = (num_items + cols_per_row - 1) // cols_per_row

    # Iterate over the rows and create the boxes of figures
    for row in range(num_rows):
        # Create a container for each row
        # Create columns for each row
        with st.container(border=True, height=500):
            cols = st.columns(cols_per_row)
                # Iterate over the columns and create boxes for each figure
            for col in range(cols_per_row):
                # Calculate the index of the figure in the figure_quality list
                index = row * cols_per_row + col
                # If the index is within the range of the figure_quality list, create a box
                if index < num_items:
                    cols[col].write(self.number.get(index + 1, None) + " " + f':blue-background[{figure_quality[index]}]')
                    self.create_box(cols[col], index, quality_figure=figure_quality[index])


def quality(self):
    """
    This function creates the quality control figures based on the database selected.

    It checks the database name and creates a list of quality control figures to be displayed. The figures are then displayed in a dynamic number of rows and columns.

    Parameters:
    None

    Returns:
    None
    """

    # Function to fetch a joke from the API
    # def fetch_joke():
    #     response = requests.get("https://official-joke-api.appspot.com/random_joke")
    #     time.sleep(1)
    #     if response.status_code == 200:
    #         joke = response.json()
    #         return f"{joke['setup']} {joke['punchline']}"
    #     else:
    #         return "Failed to fetch a joke."
    #
    # with st.container(height=500):
    #     prompt = st.chat_input("Say something")
    #     if prompt:
    #         st.markdown("<h1 style='text-align: center; color: red;'>🛠️ WORK IN PROGRESS 🛠️</h1>",
    #                     unsafe_allow_html=True)
    #
    #         st.write(f"This page is still in progress, i don't have the time to answer you!")
    #         joke = fetch_joke()
    #         st.title(joke)
    if 'name_quality' not in st.session_state:
        st.session_state['name_quality'] = self.database.options['name'].lower()

    if st.session_state['name_quality'] != self.database.options['name'].lower():
        # Update current_name in session state and rerun the app
        # rerun to apply the changes
        st.session_state['name_quality'] = self.database.options['name'].lower()
        self.number_figure = None
        st.rerun()

    figure_quality = ["Quality Check", "Swimmer Plot Quality", "Data Quality", "Estimation end of follow-up"]
    #
    create_dynamic_boxes(self, figure_quality, cols_per_row=2)

    # if st.button('diff'):
    #     comparison_quality()


def comparison_quality():
    # Set the directories containing the figures
    fig_dir1 = './new_figures'
    fig_dir2 = './reference'

    def get_image_files(directory):
        image_files = []
        path = Path(directory)
        # Use the rglob method to recursively find all image files
        for file in path.rglob('*'):
            if file.suffix in ('.png', '.jpg', '.jpeg'):
                image_files.append(file)

        return image_files

    # Get a list of all the figure files in each directory

    list_fig_new = get_image_files(fig_dir1)
    list_fig_reference = get_image_files(fig_dir2)

    # Sort the figure files alphabetically
    list_fig_new.sort()
    list_fig_reference.sort()

    if len(list_fig_reference) == len(list_fig_new):

        if 'i' not in st.session_state:
            st.session_state.i = 0

        # Initialize the index for the current figure

        # Define a function to load and cache the image files
        @st.cache_resource
        def load_image(file_path):
            with open(file_path, "rb") as f:
                return f.read()

        # Define a function to display the figures side by side
        def display_figures():
            # Check if there are more figures to display
            if st.button('Next'):
                st.session_state.i += 1
            i = st.session_state.i
            if not (i < len(list_fig_new) or i < len(list_fig_reference)):
                # Display the current figures side by side
                st.session_state.i = 0
                i = st.session_state.i
            fig_ref = load_image(list_fig_reference[i])
            fig_new = load_image(list_fig_new[i])
            # get the creation time in seconds since the epoch
            creation_time = os.path.getctime(list_fig_reference[i])
            # convert the creation time to a datetime object
            creation_date = datetime.fromtimestamp(creation_time)
            # Add a "Next" button to display the next figures

            # get the creation time in seconds since the epoch
            creation_time_2 = os.path.getctime(list_fig_new[i])
            # convert the creation time to a datetime object
            creation_date_2 = datetime.fromtimestamp(creation_time_2)
            # Reset the index to 0 and display the first figures
            col1, col2 = st.columns(2)
            with col1:
                st.title('REFERENCE')
                st.image(fig_ref)
                st.text(creation_date)
            with col2:
                st.title('NEW FIGURE')
                st.image(fig_new)
                st.text(creation_date_2)

        # Call the function to display the initial figures
        display_figures()
    else:
        st.write('ERROR NOT THE SAME SIZE, PLZ CHECK THE TWO FOLDERS REFERENCE AND NEW_FIGURES')


@st.dialog('Verify all settings:')
def verify_settings():
    option_descriptions = {
        # "nb_patients": "👥 Number of Patients",
        "followup_time": "⏳ Follow-up Time",
        "followup_time_max": "⏳ Maximum Follow-up Time",
        "groups": "🧍‍♂️/🧍 Groups",
        "visits": "🏥 Visits",
        "metric": "📏 Metric",
        "criteria": "📉 Criteria Response",
        "cutoff_date": "📅 Cutoff Date",
        "population": "👩‍👩‍👧‍👦 Population",
        "adjust_pfs": "❌ Censoring Patient If Missing Data",
        # "stat_analysis": "📊 Statistical Analysis",
        # "save_figure": "💾 Save Figure",
        "after_study": "🔚 Post-Trial Outcomes",
        "end": "🏁 End of Study",
        # "start": "🏁 Start of Study",
    }

    # st.write("Verify all settings:")
    all_checked = True
    # Create checkboxes for each setting

    for key, value in st.session_state.options.items():
        if key in option_descriptions:
            description = option_descriptions.get(key, key)
            if isinstance(value, (int, float)):
                checked = st.checkbox(f":blue-background[{description}]: {value}")
            elif isinstance(value, datetime):
                checked = st.checkbox(f":blue-background[{description}]: {value.strftime('%Y-%m-%d')}")
            elif isinstance(value, np.ndarray):
                checked = st.checkbox(f":blue-background[{description}]: {', '.join(map(str, value))}")
            elif isinstance(value, list):
                checked = st.checkbox(f":blue-background[{description}]: {', '.join(map(str, value))}")
            elif value is None:
                checked = st.checkbox(f":blue-background[{description}]: None")
            elif isinstance(value, bool):
                checked = st.checkbox(f":blue-background[{description}]: {'Yes' if value else 'No'}")
            else:
                checked = st.checkbox(f":blue-background[{description}]: {value}")
            if not checked:
                st.warning("⚠️ Please verify settings.")
            all_checked &= checked

    if all_checked:
        st.session_state.config_verified = True
        st.success("✅ All settings have been verified!")
        time.sleep(1)
        st.rerun()

    else:
        st.warning("⚠️ Please verify all settings.")
