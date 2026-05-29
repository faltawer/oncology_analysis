import configparser
import pickle
import time
import tempfile
import os

import pyperclip
import streamlit as st

from dashboard_streamlit.functions_dashboard.visualizing_data import visualizing_data
from functions.utils.utils import cutoff_in_metadata


def population_filter_to_ini(self):
    def export_to_ini(unique_patients, new_list_name='New_list', name=None):
        config = configparser.ConfigParser(comment_prefixes='/', allow_no_value=True)
        config.optionxform = str

        filename = f'./ini/{name}.ini'
        config.read(filename)  # Load existing configuration if it exists
        if 'POPULATION' not in config:  # Check if 'POPULATION' section exists
            config['POPULATION'] = {}
        config['POPULATION'][new_list_name] = str(unique_patients)
        with open(filename, 'w') as configfile:
            config.write(configfile)
        st.success(f"Population exported to {filename}.ini", icon="✅")

    database = st.session_state.database
    options = database.options
    metadata = database.get_metadata(options['population'])
    metadata = metadata[metadata['Group'].isin(options['groups'])]
    metadata = cutoff_in_metadata(metadata, options['cutoff_date'])

    def apply_colors(row):
        color = self.color_dict[row.Group]
        rgba_color = 'rgba({}, {}, {}, 0.5)'.format(*tuple(int(color[i:i + 2], 16) for i in (1, 3, 5)))
        return ['background-color: {}'.format(rgba_color)] * len(row)

    styled_metadata = metadata.set_index('Patient').style.apply(apply_colors, axis=1)
    st.dataframe(styled_metadata)
    # st.data_editor(metadata.set_index('Patient'))
    # st.dataframe(metadata.set_index('Patient'))
    # metadata['ECOG PS'] = np.where(metadata['ECOG PS'] > 1.0, '>1.0', '≤1.0')

    # Allow the user to select columns using multiselect
    meta_col = [None] + sorted(metadata.columns)
    filter_type = None
    groupby_value = None

    # Column selection
    with st.expander('╰┈➤Data Filter and Grouping Tool'):
        st.subheader('Data Filter and Grouping Tool')
        with st.container(border=True):
            col1, col2, col3, col4, col5 = st.columns(5)
            selected_columns_with_groupby_2 = None
            selected_columns_with_groupby_3 = None
            selected_columns_with_groupby_4 = None

            with col1:
                numeric_cols = [None] + list(metadata.select_dtypes(include=['number']).columns)
                selected_columns_for_comparison = st.selectbox('Select column of :blue[numbers] for comparison:',
                                                               numeric_cols)
                st.write('Selected column for comparison:', f":blue[{selected_columns_for_comparison}]")

            with col2:
                selected_columns_with_groupby = st.selectbox('Select column of :green[categorical] for selection:',
                                                             meta_col)
                st.write('Selected column for categorical selection:', f":green[{selected_columns_with_groupby}]")
            #
            if selected_columns_with_groupby:
                with col3:
                    selected_columns_with_groupby_2 = st.selectbox(
                        'Select column of :green[categorical] for selection2:',
                        meta_col)
                    st.write('Selected column for categorical selection:', f":green[{selected_columns_with_groupby_2}]")

            if selected_columns_with_groupby_2:
                with col4:
                    selected_columns_with_groupby_3 = st.selectbox(
                        'Select column of :green[categorical] for selection3:',
                        meta_col)
                    st.write('Selected column for categorical selection:', f":green[{selected_columns_with_groupby_3}]")
            if selected_columns_with_groupby_3:
                with col5:
                    selected_columns_with_groupby_4 = st.selectbox(
                        'Select column of :green[categorical] for selection4:',
                        meta_col)
                    st.write('Selected column for categorical selection:', f":green[{selected_columns_with_groupby_4}]")
            # with col3:
            #     selected_columns_with_str = st.selectbox('Select column of strings:', meta_col)
            #     st.write('Selected column for strings:', selected_columns_with_str)

        # Filters and inputs
        st.subheader('Filters and Inputs:')


        filter_type, filter_value, groupby_value, text_value, not_text_value = None, None, None, None, None
        with st.container(border=True):
            col1, col2, col3, col4, col5 = st.columns(5)
            if selected_columns_for_comparison:
                with col1:
                    filter_type = st.selectbox(':blue[Filter Type:]', ['None', 'Greater Than', 'Less Than'])
                    filter_value = st.number_input('Enter a Value:', value=0)

            if selected_columns_with_groupby:
                with col2:
                    groupby_value = st.multiselect(':green[Group by values:]',
                                                   metadata[selected_columns_with_groupby].unique())
            if selected_columns_with_groupby_2:
                with col3:
                    groupby_value_2 = st.multiselect(':green[Group by values2:]',
                                                     metadata[selected_columns_with_groupby_2].unique())
            if selected_columns_with_groupby_3:
                with col4:
                    groupby_value_3 = st.multiselect(':green[Group by values3:]',
                                                     metadata[selected_columns_with_groupby_3].unique())
            if selected_columns_with_groupby_4:
                with col5:
                    groupby_value_4 = st.multiselect(':green[Group by values4:]',
                                                     metadata[selected_columns_with_groupby_4].unique())
            # if selected_columns_with_str:
            #     with col3:
            #         split_1, split_2 = st.columns(2)
            #         text_value = split_1.text_input('String to include:', key='include')
            #         not_text_value = split_2.text_input('String to exclude:', key='exclude')

        if selected_columns_for_comparison == 'Age' and metadata['Age'].mean() > 100:
            filter_value = filter_value * 365
        # Add a radio button to switch between 'AND' and 'OR' filters
        combine_type = st.radio('Combine filters with:', ['AND', 'OR'])

        # Filter condition list to be combined later
        conditions = []

        # Numeric comparison filter
        if filter_type == 'Greater Than':
            conditions.append(metadata[selected_columns_for_comparison] >= filter_value)
        elif filter_type == 'Less Than':
            conditions.append(metadata[selected_columns_for_comparison] < filter_value)

        # Group by filters
        if selected_columns_with_groupby and groupby_value:
            conditions.append(metadata[selected_columns_with_groupby].isin(groupby_value))
        if selected_columns_with_groupby_2 and groupby_value_2:
            conditions.append(metadata[selected_columns_with_groupby_2].isin(groupby_value_2))
        if selected_columns_with_groupby_3 and groupby_value_3:
            conditions.append(metadata[selected_columns_with_groupby_3].isin(groupby_value_3))
        if selected_columns_with_groupby_4 and groupby_value_4:
            conditions.append(metadata[selected_columns_with_groupby_4].isin(groupby_value_4))

        # Combine conditions with 'AND' or 'OR'
        if conditions:
            if combine_type == 'AND':
                combined_condition = conditions[0]
                for condition in conditions[1:]:
                    combined_condition &= condition
            else:  # OR
                combined_condition = conditions[0]
                for condition in conditions[1:]:
                    combined_condition |= condition
            metadata = metadata[combined_condition]

        # Apply the combined condition to filter metadata

        # if filter_type == 'Greater Than':
        #     metadata = metadata[metadata[selected_columns_for_comparison] >= filter_value]
        # elif filter_type == 'Less Than':
        #     metadata = metadata[metadata[selected_columns_for_comparison] < filter_value]
        # if selected_columns_with_groupby:
        #     metadata = metadata[metadata[selected_columns_with_groupby].isin(groupby_value)]
        # if selected_columns_with_groupby_2:
        #     metadata = metadata[metadata[selected_columns_with_groupby_2].isin(groupby_value_2)]
        # if selected_columns_with_groupby_3:
        #     metadata = metadata[metadata[selected_columns_with_groupby_3].isin(groupby_value_3)]
        # if selected_columns_with_groupby_4:
        #     metadata = metadata[metadata[selected_columns_with_groupby_4].isin(groupby_value_4)]
        # # if selected_columns_with_str:
        # #     metadata = metadata[metadata[selected_columns_with_str].str.contains(text_value, case=False, na=False) & ~metadata[
        # #         selected_columns_with_str].str.contains(not_text_value, case=False, na=False)]
        # else:
        #     metadata = metadata
    # def count_profile_elements(df, profile):
    #     mask = (df['BM status'] == profile['BM status']) & \
    #            (df['ECOG PS'] == profile['ECOG PS']) & \
    #            (df['BM number'] == profile['BM number']) & \
    #            (df['Hippocampal sparing'] == profile['Hippocampal sparing'])
    #     return mask.sum()
    #
    # # Define all possible profiles
    # profiles = [
    #     {'BM status': '>60 mm', 'ECOG PS': '>1.0', 'BM number': '>10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '>60 mm', 'ECOG PS': '>1.0', 'BM number': '>10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '>60 mm', 'ECOG PS': '>1.0', 'BM number': '≤10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '>60 mm', 'ECOG PS': '>1.0', 'BM number': '≤10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '>60 mm', 'ECOG PS': '≤1.0', 'BM number': '>10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '>60 mm', 'ECOG PS': '≤1.0', 'BM number': '>10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '>60 mm', 'ECOG PS': '≤1.0', 'BM number': '≤10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '>60 mm', 'ECOG PS': '≤1.0', 'BM number': '≤10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '>1.0', 'BM number': '>10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '>1.0', 'BM number': '>10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '>1.0', 'BM number': '≤10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '>1.0', 'BM number': '≤10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '≤1.0', 'BM number': '>10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '≤1.0', 'BM number': '>10', 'Hippocampal sparing': 'No'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '≤1.0', 'BM number': '≤10', 'Hippocampal sparing': 'Yes'},
    #     {'BM status': '≤60 mm', 'ECOG PS': '≤1.0', 'BM number': '≤10', 'Hippocampal sparing': 'No'},
    # ]
    #
    # # Count elements for each profile
    # for i, profile in enumerate(profiles, 1):
    #     count = count_profile_elements(metadata, profile)
    #     st.write(f"Group {i}:")
    #     st.write(f"Profile: {profile}")
    #     st.write(f"Count: {count}")

    # Filters and inputs
    st.subheader('Outputs:')
    with st.container(border=True):
        col1, col2 = st.columns([0.15, 0.85])
        text = f'number of patients : :red[{len(metadata)}]'
        unique_patients = list(metadata['Patient'])
        formatted_list = f"Subset population = `{unique_patients}`"
        col2.markdown(formatted_list)
        col2.write(text)

        if col1.button(":blue[Copy List to Clipboard]"):
            pyperclip.copy(str(unique_patients))
            col1.success("List copied to clipboard!")
            st.session_state.subset_population = str(unique_patients)
            st.rerun()
        col1.write(metadata.Group.value_counts())
        if st.button(":blue[ℹ️ Info]", type="primary", key="1"):
            # st.write("Clicked")
            st.info(
                "If you click 'Copy list to clipboard,' the list will be copied in the clipboard and automatically added to the "
                " 'population list'.",
                icon='ℹ️')

    # Create subpopulation in the ini
    st.subheader('Export population:')
    with st.container(border=True):
        # Create subpopulation in the ini
        new_list_name = st.text_input("Enter population name here:")
        name_list_map = {'NANORAD 2': 'Nanorad2', 'DUMMY': 'Dummy', 'NANO-GBM': 'Nanogbm', 'NANO-SMART': 'Nanosmart',
                         'NANO-RAD': 'Nanorad'}

        name = name_list_map[st.session_state.current_name].lower()

        if st.button(":blue[Export Population to INI]"):
            export_to_ini(unique_patients, new_list_name, name)
            st.session_state['population'].update({new_list_name: unique_patients})
            database.options['all_population_of_ini_file'][new_list_name] = unique_patients

            # Add a timer to avoid read and write at the same time causing some crash error.
            time.sleep(1)
            # with open(f"./dashboard_streamlit/database_object/database_{name}.pkl", "wb") as file:
            #     pickle.dump(database, file)
            # Write the file with error handling and temp file approach
            file_path = f"./dashboard_streamlit/database_object/database_{name}.pkl"
            try:
                # Write to a temporary file first
                with tempfile.NamedTemporaryFile(delete=False) as temp_file:
                    pickle.dump(database, temp_file)

                # Replace original file with the temp file after successful write
                os.replace(temp_file.name, file_path)

            except Exception as e:
                st.error(f"Failed to save database: {e}")
                if os.path.exists(temp_file.name):
                    os.remove(temp_file.name)  # Clean up temp file if error occurs
        if st.button(":blue[ℹ️ Info]", type="primary", key="2"):
            # st.write("Clicked")
            st.info(
                "The population will be saved in the ini file. Now, you can select it in the population (under the"
                " name of your choice). \nWORK IN PROGRESS ⛏️ : Sometimes a crash can occur. If so you need to recreate the database object.",
                icon='ℹ️')

    # Create subpopulation in the ini file from the population n=74 (NSCL, pronostic and pronostic NSCL)
    # if st.sidebar.button("Export population : fav prono, NSCLC & pronoNSCLC", key="pronostic"):
    #     # To find populations
    #     ppp = metadata[~(metadata.get('Complete treatment') == False)]
    #     ppp = ppp.dropna(subset="Randomization")
    #     pronostic = list(
    #         ppp[(ppp['Age group'] == '≤70') | (ppp['DS-GPA'] == '>1') | (ppp['Presence of ECM'] == 'No')]['Patient'])
    #     nsclc = list(ppp[ppp['NSCLC']]['Patient'])
    #     pronostic_nscl = [i for i in nsclc if i in pronostic]
    #     export_to_ini(pronostic, "Pronostic")
    #     export_to_ini(nsclc, "NSCLC")
    #     export_to_ini(pronostic_nscl, "Pronostic_nscl")

    visualizing_data(self, database)
