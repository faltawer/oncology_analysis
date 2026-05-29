import subprocess
import warnings
from datetime import datetime

import streamlit as st

warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore",
                        message="The localize method is no longer necessary, as this time zone supports the fold attribute")

# List of default initialization files
DEFAULT_INIT_FILES = ["nanogbm.ini", "nanosmart.ini", "nanorad.ini", "nanorad2.ini", "dummy.ini"]
# Path to the script to be executed
script_path = './main.py'


def generation_database():
    """
       Runs a series of initialization scripts and updates the progress in a Streamlit sidebar.

       This function sequentially executes a list of initialization scripts, displaying progress
       updates and status messages in a Streamlit sidebar. The scripts are expected to be in the
       same directory as the main script.

       The progress bar starts at 10% and is incremented based on the number of scripts. The
       function also displays the start time and removes the progress bar and info message upon
       completion.
       """
    # Create a container in the sidebar for progress and info messages
    with st.sidebar.container():
        # Initialize progress bar at 10%
        progress = st.progress(0.1)
        incrementation = 0
        create_figure = "False"

        # Get the current time and format it to display rounded to the second
        current_time = datetime.now().time()
        formatted_time = current_time.strftime("%H:%M:%S")

        # Create a placeholder for the info message
        info_placeholder = st.empty()
        with st.spinner(f'Loading ...⏳◌⟳↻ Please wait around 4 min. Start : :red[{formatted_time}]'):
            # Loop through each initialization file
            for init_file in DEFAULT_INIT_FILES:
                try:
                    # Run the script with the current initialization file
                    subprocess.run(['python', script_path, init_file, create_figure], check=True)
                    print(f"Script executed successfully for {init_file}.")
                except subprocess.CalledProcessError as e:
                    print(f"Error running script for {init_file}: {e}")

                # Update progress bar
                incrementation += 1 / len(DEFAULT_INIT_FILES)
                progress.progress(incrementation)

            # Clear the progress bar after completion
            progress.empty()
        st.balloons()
    # Remove the info message after script execution
    info_placeholder.empty()
