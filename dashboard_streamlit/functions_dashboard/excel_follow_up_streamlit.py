import tempfile
import time
import tkinter as tk
from tkinter import filedialog

import pandas as pd
import streamlit as st
from openpyxl import load_workbook
from openpyxl.styles import PatternFill


def excel_tools():
    def compare_excel_files(file1, file2):
        # Charger les fichiers Excel
        df1 = pd.read_excel(file1, dtype=str, na_values=['NA'])
        df2 = pd.read_excel(file2, dtype=str, na_values=['NA'])

        # Remplacer les valeurs manquantes par une chaîne vide
        df1 = df1.fillna('')
        df2 = df2.fillna('')

        # Vérifier que les fichiers ont les mêmes dimensions
        if df1.shape != df2.shape:
            raise ValueError("Les fichiers Excel n'ont pas les mêmes dimensions.")

        # Comparer les DataFrames et identifier les différences
        diff = (df1 != df2)

        # Charger le fichier Excel d'origine pour l'édition
        wb = load_workbook(file2)
        ws = wb.active

        # Définir le style de remplissage pour les cellules différentes (rouge)
        red_fill = PatternFill(start_color="FFFF0000", end_color="FFFF0000", fill_type="solid")

        # Parcourir les différences et appliquer la mise en forme
        for row in range(1, diff.shape[0] + 1):
            for col in range(1, diff.shape[1] + 1):
                if diff.iat[row - 1, col - 1]:
                    cell = ws.cell(row=row + 1, column=col)  # +1 pour correspondre aux indices de DataFrame
                    cell.fill = red_fill
        # Enregistrer le fichier de sortie dans un fichier temporaire
        temp_file = tempfile.NamedTemporaryFile(delete=False, suffix='.xlsx')
        wb.save(temp_file.name)
        return temp_file.name

    # Définir l'application Streamlit
    st.title('Excel comparator')

    def load_excel(text):
        """Load an external metadata to the dashboard."""

        root = tk.Tk()
        root.withdraw()
        root.wm_attributes('-topmost', 1)
        selected_directory = filedialog.askopenfilename(master=root)

        # if selected_directory:
        #     file = pd.read_excel(selected_directory)
        return selected_directory

    if st.button("First excel (old)"):
        st.session_state['file1'] = load_excel('Number 1')
    if st.button("Second excel (new)"):
        st.session_state['file2'] = load_excel('Number 2')

    file1 = st.session_state.get('file1')
    st.write('file1', file1)
    file2 = st.session_state.get('file2')
    st.write('file2', file2)

    if file1 and file2:
        result_file = compare_excel_files(file1, file2)
        # st.write(result_file)
        progress_text = "Operation in progress. Please wait."
        my_bar = st.progress(0, text=progress_text)
        for percent_complete in range(100):
            time.sleep(0.005)
            my_bar.progress(percent_complete + 1, text=progress_text)

        my_bar.empty()
        st.success('FILES WAS COMPARED WITH SUCCESS')
        st.download_button('DOWNLOAD THE FILE', data=open(result_file, 'rb').read(),
                               file_name='file_comparison.xlsx')
        # except ValueError as e:
        #     st.error(f"Erreur: {str(e)}")
        # except Exception as e:
        #     st.error(f"Une erreur est survenue: {str(e)}")
