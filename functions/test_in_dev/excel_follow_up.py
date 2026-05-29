import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import PatternFill


def compare_excel_files(file1, file2, output_file):
    # Charger les fichiers Excel
    xls1 = pd.ExcelFile(file1)
    xls2 = pd.ExcelFile(file2)

    # Verify sheet names match
    if set(xls1.sheet_names) != set(xls2.sheet_names):
        raise ValueError("Les fichiers Excel n'ont pas les mêmes noms de feuilles.")

    # Load the second Excel file workbook for editing
    wb = load_workbook(file2)

    # Define red fill style for highlighting differences
    red_fill = PatternFill(start_color="FFFF0000", end_color="FFFF0000", fill_type="solid")
    wb = load_workbook(file1)
    # Iterate through all sheets in the workbook of file2
    for sheet_name in wb.sheetnames:
        if sheet_name in xls1.sheet_names:
            # Load sheets into DataFrames
            df1 = pd.read_excel(file1, sheet_name=sheet_name, dtype=str, na_values=['NA']).fillna('')
            df2 = pd.read_excel(file2, sheet_name=sheet_name, dtype=str, na_values=['NA']).fillna('')

            # Verify that both DataFrames have the same dimensions
            # Clean and compare values
            merged_df = pd.merge(df1, df2, how='outer', indicator=True)
            diff_rows = merged_df[merged_df['_merge'] != 'both']

            # Load the original Excel file for editing

            ws = wb[sheet_name]

            # Define fill style for different cells (red)
            red_fill = PatternFill(start_color="FFFF0000", end_color="FFFF0000", fill_type="solid")

            # Apply formatting for different rows
            for idx in diff_rows.index:
                for col in range(merged_df.shape[1]):
                    if diff_rows.at[idx, '_merge'] != 'both':
                        cell = ws.cell(row=idx + 2, column=col + 1)  # +2 to match DataFrame indices
                        cell.fill = red_fill


        # Enregistrer le fichier de sortie
    wb.save(output_file)
    print('Done')


# Utilisation du programme
file_old = r'C:\Users/florian/NHTheraguix Dropbox/Florian Sautier\DATA ROOM CLIN REG\CLINICAL TRIALS\2.Ongoing trials\4_NANO-GBM _PHRC funded\Data\2024\NANOGBMEXPORT_20240412 2.xlsx'
file_new = r'C:\Users\florian\Downloads\_NANOGBMEXPORT_20240620 2 .xlsx'
# file2 = 'fichier2.xlsx'
output_file = 'fichier_comparaison.xlsx'

compare_excel_files(file_old, file_new, output_file)
