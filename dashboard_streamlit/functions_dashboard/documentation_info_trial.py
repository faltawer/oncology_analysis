import os

import pandas as pd
import streamlit as st
from docx import Document
from streamlit_pdf_viewer import pdf_viewer


def info_trial(name):
    # Initialize session state variables
    if 'i' not in st.session_state:
        st.session_state.i = 0

    path_to_files = rf".\dashboard\documentation\{name}"

    # Define a function to check if a file is a PDF
    def display_file(file_path):
        file = file_path.split('/')[-1]

        # Determine the type of file based on the file extension
        ext = file.split('.')[-1]
        if ext == 'pdf':
            with open(file_path, "rb") as f:
                st.write(f'# PDF :')
                binary_data = f.read()
                # Display the PDF file using the pdf_viewer function
                pdf_viewer(input=binary_data, width=1000, height=1000)
        elif ext in ['xlsx', 'xlsm', 'xls', 'xlsb', 'xltx', 'xltm', 'xlt', 'xlam', 'xlw', 'csv']:
            st.write(f'# Excel : ')
            df = pd.read_excel(file_path)
            st.dataframe(df)
        elif ext in ['docx', 'docm', 'doc', 'dotx', 'dotm', 'dot', 'rtf', 'txt']:
            st.write(f'# Word :')
            doc = Document(file_path)
            for paragraph in doc.paragraphs:
                st.write(paragraph.text)
        elif ext in ['jpg', 'jpeg', 'png', 'bmp', 'gif']:
            st.write(f'# Picture :')
            st.image(file_path)

        else:
            # Display a message indicating that the current file is not a PDF
            st.write(
                'To display the file: it must be a pdf, xlsx or docx in order to be display. You can open it in your OS wit the above button')

    # Get a list of files in the directory
    files = os.listdir(os.path.abspath(path_to_files))
    if files:
        with st.container():
            col1, col2, col3 = st.columns([0.5, 0.2, 0.3])
            file = col1.selectbox("Select the file", files)
            open_pdf = col1.button('📂 Open', type="primary")
        file_path = os.path.join(path_to_files, file)
        if open_pdf:
            os.startfile(file_path)
        # Check if there are any files in the directory
        display_file(file_path)

    else:
        # Display a message indicating that the directory is empty
        st.image('./dashboard/documentation/no_data.png', use_column_width="always")
        st.write("There are no files in the directory.")
