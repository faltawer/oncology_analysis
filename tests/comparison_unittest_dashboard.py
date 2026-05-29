import os
from datetime import datetime

import streamlit as st

st.set_page_config(page_title="Oncology Analysis",
                   layout="wide", initial_sidebar_state="auto",
                   menu_items={'About': "# Oncology dashboard. *NHTherAguix* !"})

# Set the directories containing the figures
fig_dir1 = './new_figures'
fig_dir2 = './reference'


def get_image_files(directory):
    image_files = []
    for root, dirs, files in os.walk(directory):
        for file in files:
            if file.endswith(('.png', '.jpg', '.jpeg')):
                image_files.append(os.path.join(root, file))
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
