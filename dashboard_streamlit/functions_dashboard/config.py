import os
import pickle
import time
from pathlib import Path

import dill
import streamlit as st


class ConfigManager:
    def __init__(self, name):
        self.name = name
        self.config_list = []
        self.config = []
        self.number = {}
        self.config_help = {}
        self.create_config_list()

    def load_config_file(self):
        """
        Loads the config file from the local storage for the specified name.
        It displays a button for each config file in the database_object folder.
        When a button is clicked, it stores the config file name in the session state.
        This function is called when the user clicks on a button in the sidebar.
        """
        st.markdown(f"""<h2 style="text-align: center; color:#3B658E;">{"Pick your config file"}</h2>""",
                                unsafe_allow_html=True)

        # Split the screen into 3 columns
        col1, col2, col3 = st.columns([0.5, 0.2, 0.25])
        config_name = None

        # Iterate over all the config files in the database_object folder
        for i, config_file in enumerate(self.config_list):
            file_name = config_file.stem
            desired_part = file_name.split(f'pipe_{self.name.lower()}_')[-1]

            # Display a button for each config file
            if col1.button(f"{self.number.get(i + 1, None)}: {desired_part}",
                           help=self.config_help.get(desired_part)):
                config_name = config_file

            # Display a button to remove the config file
            if col3.button(f"🗑️", key=f'rubbish{desired_part}'):
                st.session_state.remove_config = config_file

        # If the user wants to remove the config file, ask for confirmation
        if st.session_state.get('remove_config'):
            st.warning(f"Are you sure you want to remove the config file {desired_part}?")
            st.button("Yes", key=f'{desired_part}_yes', on_click=self.remove_config_file, args=(config_file,))

        # Display a button to reset the dashboard
        with st.container(border=True):
            if st.button('Reset', help=self.config_help.get('Reset'), use_container_width=True):
                config_name = 'Reset'

        # Store the config file name in the session state
        st.session_state.config_file = config_name

        # Load the config file and return it
        return self.load_config(config_name)



    def remove_config_file(self, config_file):
        """
        Removes the config file from the local storage.
        """
        if config_file.suffix == '.pkl' and config_file.is_file():
            os.remove(config_file)
            st.session_state.remove_config = None
        else:
            st.write('No valid .pkl config file found to remove.')

    def create_config_list(self):
        """
        Creates the list of config files in the database_object folder.
        """
        folder_path = Path(f"./dashboard_streamlit/database_object/")
        file_prefix = f"pipe_{self.name.lower()}"
        self.config_list = [file for file in folder_path.glob(f"{file_prefix}*")]

    def load_config(self, config_file=None):
        """
        Loads the config from the session state or from a .pkl file.
        If config_file is None, it loads the config from the session state.
        If config_file is 'Reset', it resets the config to an empty list.
        If config_file is a valid .pkl file, it loads the config from the file.
        """
        # If the user wants to reset the dashboard, reset the config
        if config_file == 'Reset':
            self.config = []
            self.reset_dashboard()
        # If the user selected a config file, load the config from the file
        elif config_file:
            with open(config_file, "rb") as f:
                self.config = pickle.load(f)
            # Store the config in the session state
            st.session_state.config = self.config
        else:
            # If the user didn't select a config file, load the config from the session state
            self.config = []
            st.session_state.config_file = {}
        # Return the config
        return self.config


    @st.dialog('Save config')
    def save_config(self):
        """
        Saves the config as a .pkl file.
        """
        config = {}
        # Iterate over all the figures and save the config
        for i in range(6):
            if st.session_state.get(f'figure_{i}', None) is not None:
                config[f'figure_{i}'] = st.session_state[f'figure_{i}']
        # Save the options in the config
        config['options'] = st.session_state.options

        # Ask the user to enter a name for the config file
        file_config_name = st.text_input(" Save the config file ('name')")
        if file_config_name:
            # Save the config file
            with open(f"./dashboard_streamlit/database_object/pipe_{self.name.lower()}_{file_config_name}.pkl", "wb") as f:
                time.sleep(1)
                dill.dump(config, f)
                time.sleep(1)
                st.rerun()

    def reset_dashboard(self):
        """
        Resets the dashboard by deleting all the config files and resetting the session state.
        """
        # Delete all the config files
        for i in range(10):
            st.session_state[f"selected_figures{i}"] = "None"
        # Reset the session state
        st.session_state.config = {}
        # Reset the dashboard
        st.rerun
