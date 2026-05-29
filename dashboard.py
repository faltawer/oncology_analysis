import base64
import os
import pickle
import tkinter as tk
from datetime import datetime
import random
from tkinter import filedialog

import numpy as np
import pandas as pd
import streamlit as st
import json

from streamlit_lottie import st_lottie_spinner
from streamlit_option_menu import option_menu

from dashboard_streamlit.functions_dashboard.config import ConfigManager
from dashboard_streamlit.functions_dashboard.dashboard_css import css_style
from dashboard_streamlit.functions_dashboard.quality import quality, verify_settings
from functions.utils.utils import parse_value

from dashboard_streamlit.functions_dashboard.cancer_type_distribution import load_image
from dashboard_streamlit.functions_dashboard.documentation_info_trial import info_trial
from dashboard_streamlit.functions_dashboard.excel_follow_up_streamlit import excel_tools
from dashboard_streamlit.functions_dashboard.functions_st import function_names, get_function_options, \
    add_number_to_function_names
from dashboard_streamlit.functions_dashboard.generate_data import generation_database
from dashboard_streamlit.functions_dashboard.population_subset import population_filter_to_ini
from dashboard_streamlit.functions_dashboard.st_social_media_links import SocialMediaIcons
from dashboard_streamlit.functions_dashboard.statistical_tools import sample_size_calculator


class OncologyAnalysisApp:
    def __init__(self):
        self.database = None
        self.options = None
        self.number_of_figures = 10
        self.col_number = 2
        self.figures_data = []
        self._initialize_variables()
        self._initialize_streamlit()
        css_style()

    def run(self):
        # Display a centered title

        # Display the sidebar menu
        self.sidebar_menu()
        # Create the DataFrame

        # Processing the data
        self.processing()

        # Header
        self.header(self.selected)

        # Create all the figure
        self.functions.get(self.selected, lambda: print("Invalid selection"))()

        # Display the social widgets
        self.social()

        # Save the figure
        if self.name is not None:
            if self.save_fig:
                self.database.options['after_study'] = st.session_state.options['after_study']
                self.save_figure_to_directory()

    def sidebar_menu(self):
        """
        This function displays the sidebar menu and performs actions based on user input.
        """
        # Display the sidebar
        with st.sidebar:
            # Create an option menu with specified options and icons
            self.selected = option_menu(menu_title="Menu",
                                        options=['Analysis', 'Data Visualization',
                                                 'Data Quality'],
                                        icons=['house', 'eye', 'check2-square'],
                                        menu_icon="menu-button-wide", styles={"nav-link": {"--hover-color": "#e1eeff"}})

        # Container for the sidebar columns (Generate data)
        with st.sidebar.container():
            # If the first column's button is clicked, generate data
            if st.button('🏭 Generate data', use_container_width=True,
                         help=f'Create all data for the following clinical trial:\n\n:green[{self.values}]', ):
                generation_database()

        # Container for the sidebar columns (Quality check)
        with st.sidebar.container(border=True):
            col1, col2 = st.columns([0.4, 0.6], vertical_alignment='center')
            if col1.button('Quality check',
                           help='Make sure all the settings are correct. Please pay attention to it ! (Not mandatory)'):
                verify_settings()
            if not st.session_state.get('config_verified', False):
                col2.warning("⚠️ Please verify all settings before proceeding.")
            else:
                col2.success('✅ All settings are verified.')

        # If 'current_name' is in session state, set name_selected to current_name, else set to first value in values
        if "current_name" in st.session_state:
            self.name_selected = st.session_state.current_name
        else:
            self.name_selected = self.values[0]

        # Container for the sidebar columns (Select clinical trial, load config, save config)
        with st.sidebar.container(border=True):
            col1, col2, col3 = st.columns([0.7, 0.1, 0.2], vertical_alignment='bottom')

            # Create a selectbox with specified options and set the selected value to name_selected
            self.name = col1.selectbox("👩🏻‍🔬‍ Select a Clinical Trial", self.values,
                                       index=self.values.index(self.name_selected),
                                       help=self.clinical_trials[self.name_selected])

            # Create an instance of config manager (config.py)
            config_manager = ConfigManager(self.name)
            config_manager.number = self.number
            config_manager.config_help = self.config_help

            # Save the config
            # st.button()
            col3.button("💾", on_click=config_manager.save_config, use_container_width=True)
            # For now, the popover is under the selectbox, but it will move in the second column in future streamlit update
            with st.popover("📥 Load Config", use_container_width=True):
                # Load the config if it exists
                # st.write('test')
                self.config = config_manager.load_config_file()

    def processing(self):
        """
        Process the sidebar menu and update session state accordingly.
        """
        # Check if name is not None and is different from current_name in session state
        if self.name is not None and self.name != st.session_state.get('current_name'):
            # Update current_name in session state and rerun the app
            st.session_state.current_name = self.name
            self.database = None
            self.st_analysis(f"{self.name}")

            # Reset the config, to avoid overwriting the config.
            st.session_state.config = {}
            st.session_state.default_options = None
            st.session_state['subset_population'] = None

            # Set all the figure to None
            for i in range(self.number_of_figures):
                st.session_state[f"selected_figures{i}"] = "None"

            # rerun to apply the changes
            st.rerun()

        # Check if options is not None and is different from current_options in session state
        if self.options is not None and self.options != st.session_state.get('options'):
            # Update current_options in session state
            st.session_state.options = self.options
            # rerun to apply the changes
            st.rerun()

        # Get database from session state or use default database
        self.database = st.session_state.get('database', self.database)
        # Get analysis options
        self.options = self.get_analysis_options()

        # Update options in session state
        st.session_state.options = self.options

        # Update options in database
        self.database.options.update(st.session_state.options)

        # Update population_name in database
        self.database.options['population_name'] = st.session_state.population_name

    def social(self):
        """
        Display social media icons.
        """
        social_media_links = ["https://nhtheraguix.com/home",
                              "https://www.linkedin.com/company/nh-theraguix/mycompany/", ]
        social_media_icons = SocialMediaIcons(social_media_links)
        social_media_icons.render()

    def header(self, name):
        """
        Display header for the dashboard page.

        Args:
            name (str): The name of the dashboard page.
        """

        with st.container():
            col, col2, col3, col4 = st.columns([0.20, 0.46, 0.1, 0.1])
            col2.markdown(f"""<h1 style="text-align: center; color:#3B658E;">{name}</h1>""", unsafe_allow_html=True)
            col4.image(r'./dashboard_streamlit/documentation/logo-NHT.png', width=100)

    def display_figure_in_columns(self, start_index, function_name=None):
        """
        Display figures in two columns.

        Args:
            figures_data (list): A list to store figure data.
            start_index (int): The starting index for the figures (to avoid duplicate widgets).
            col_number (int): The number of columns to display the figures.
        """

        # Create a spinner to wait for the figure to load
        with st_lottie_spinner(self.lottie_spinner, key=f"spinner{start_index}", height=100):
            with st.container(border=True):
                # for each col,
                for i, col in enumerate(st.columns(self.col_number)):
                    self.number_figure = start_index * self.col_number + i
                    selected_figure_name, figure = self.create_box(col, self.number_figure)
                    if figure is not None:
                        self.figures_data.append({"selected_figure_name": selected_figure_name, "figure": figure})

    def create_box(self, col, i, quality_figure=None):
        """
        Create a figure in the specified column.

        Args:
            col (streamlit.columns): The column in which to create the figure.
            i (int): The index for the figure.

        Returns:
            Tuple: A tuple containing the selected function and the figure.
        """

        name_trial = st.session_state.current_name
        self.number_figure = i
        # Initialize variables to store the selected function and figure
        selected_function_options, figure = None, None
        self.pipe_config = False
        if self.config:
            if len(self.config) > self.number_figure:
                if self.config.get(f'figure_{self.number_figure}'):
                    st.session_state[f'selected_figures{i}'] = self.config[f'figure_{self.number_figure}']['name']
                    if st.session_state[f'selected_figures{i}'] is not None:
                        self.pipe_config = True

        # Add the number before the function
        x = function_names()
        number_of_figure = len(x) + 1

        # function_names_x = add_number_to_function_names(x)

        def add_number_to_function_names(x):
            st.session_state['numberoffigure}'] += 1
            bob = st.session_state['numberoffigure}']
            if x in ["Forest Plot", "Kaplan Meier Plot", "Swimmer Plot"]:
                x = f'⭐{x}'
            if x == 'None':
                return x
            return f'{bob - number_of_figure} - {x}'

        if quality_figure is None:
            st.session_state['numberoffigure}'] = 0
            selected_figure_name = col.selectbox(f"{self.number.get(i + 1, None)} Select Figures", x,
                                                 key=f"selected_figures{i}", format_func=add_number_to_function_names)
            self.selected_figure_name = selected_figure_name
        else:
            self.selected_figure_name = quality_figure

        # If it's the first column and a figure is selected, display the sidebar title
        if i == 0 and self.selected_figure_name != "None":
            st.sidebar.title('Figure')

        # If a figure is selected, retrieve the options for this specific function
        if self.selected_figure_name != "None":
            selected_function_options = get_function_options(self.database, self.selected_figure_name, i + 1)

            # Generate the key for the figure in the cache
            figure_key = f"figure_{i}_{self.selected_figure_name}_{name_trial}"

            # Initialize the options in the cache if they are not already present
            if figure_key + 'options' not in st.session_state:
                st.session_state[figure_key + 'options'] = {}
            if figure_key + 'option_annexe' not in st.session_state:
                st.session_state[figure_key + 'option_annexe'] = {}

            # Sort the dictionaries to ensure they are the same as the previous ones
            option_annexe = f"""{self.sort_dict_by_keys(st.session_state[figure_key + 'option_annexe'])}"""
            option_annexe_exist = f"""{self.sort_dict_by_keys(selected_function_options['arguments'])}"""

            # Check if the figure is in the cache
            if self.sort_dict_by_keys(self.options) == self.sort_dict_by_keys(
                    st.session_state[figure_key + 'options']) and \
                    option_annexe == option_annexe_exist and figure_key in st.session_state:
                figure = st.session_state[figure_key]
            else:
                # Create the figure and add it to the cache
                figure = self.create_figure(self.database, selected_function_options, self.options, col)
                st.session_state[figure_key] = figure
                st.session_state[figure_key + 'options'] = st.session_state[f'figure_{self.number_figure}']['options']
                st.session_state[figure_key + 'option_annexe'] = selected_function_options['arguments']

            # Display the figure

            self.figure_display(figure, col)

        return self.selected_figure_name, figure

    def sort_dict_by_keys(self, d):
        """Sort the dict by keys/values"""
        if isinstance(d, dict):
            return {k: self.sort_dict_by_keys(d[k]) for k in sorted(d)}
        else:
            return d

    def create_figure(self, database, selected_function, options, col):
        """
        Display a figure in the specified column.

        Args:
            database: The database.
            selected_function (dict): The selected function and its arguments.
            options (dict): Analysis options.
        """
        if self.pipe_config:
            all_arguments = self.config[f'figure_{self.number_figure}']
        else:
            all_arguments = {**selected_function['arguments'], "options": options,
                             'name': self.selected_figure_name}

        st.session_state[f'figure_{self.number_figure}'] = all_arguments
        all_arguments['database'] = database

        figure_function = selected_function['function']

        try:
            figure = figure_function(**all_arguments)
        except Exception as e:
            col.warning(f"Error creating figure: {e}")
            figure = None

        return figure

    def figure_display(self, figure, col):
        """Display the figure, if it's a matplotlib, or graphviz or a dataframe"""

        # Try to display a Matplotlib figure
        try:
            if hasattr(figure, 'figure'):
                col.pyplot(figure.figure)
                return
        except Exception as e1:
            # Continue to the next type of figure
            error_message = f"Matplotlib display error: {e1}"
            col.warning(f"Error displaying figure or chart: {error_message}")

        # Try to display a Pandas DataFrame
        try:
            if isinstance(figure, pd.DataFrame):
                col.dataframe(figure)
                return
        except Exception as e3:
            # Continue to the final error handling
            error_message = f"Pandas DataFrame display error: {e3}"

            # If none of the above worked, display an error message
            col.warning(f"Error displaying figure or chart: {error_message}")

    def save_figure_to_directory(self):
        """
        Save the figure to a selected directory.

        Args:
            figures_data (list): A list of figure data.
            options (dict): Analysis options, including save options.
        """
        root = tk.Tk()
        root.withdraw()
        root.wm_attributes('-topmost', 1)
        selected_directory = filedialog.askdirectory(master=root)

        current_datetime = datetime.now()
        formatted_datetime = current_datetime.strftime("%Y-%m-%d-%H-%M")

        if selected_directory:
            for data in self.figures_data:
                selected_figure_name = data["selected_figure_name"]
                figure = data["figure"]
                population_name = self.options.get('subset_population', 'pop')
                text = selected_figure_name.replace(" ", "_")
                # Append the formatted date and time to the text
                text_with_date = f"{formatted_datetime}-{text}"

                figure.save(os.path.join(selected_directory, f"{text_with_date}_{population_name}.png"))
                figure.save(os.path.join(selected_directory, f"{text_with_date}_{population_name}.svg"))
                st.sidebar.success(
                    f"Congratulations! Your file has been saved to the following directory: {selected_directory}")
            with open(os.path.join(selected_directory, f"{formatted_datetime}-options.txt"), "w") as f:
                f.write(str(self.database.options))
        else:
            st.sidebar.error("Failed to save the file. Please check the save options and try again.")

    def load_excel_metadata(self):
        """Load an external metadata to the dashboard."""
        root = tk.Tk()
        root.withdraw()
        root.wm_attributes('-topmost', 1)
        selected_directory = filedialog.askopenfilename(master=root)

        if selected_directory:
            self.database.metadata = pd.read_excel(selected_directory)
            self.database.metadata_loaded = True

    def _initialize_variables(self):
        self.name_list_map = {"DUMMY": "dummy",
                              # "NANO-GBM": "nanogbm", "NANORAD 2": "nanorad2", "NANO-RAD": "nanorad",
                              # "NANO-SMART": "nanosmart",
                              }
        self.values = list(self.name_list_map.keys())
        self.config = []
        st.session_state.remove_config = False
        self.config_help = {'Reset': 'Reset the dashboard to its initial state. Remove all figures and options.'}
        self.color_dict = {
            'AGuIX': '#ff7f0e', 'Experimental': '#ff7f0e', 'STUPP': '#1f77b4',
            'WBRT': '#1f77b4', 'Control': '#1f77b4', '100 mg/kg': '#ff7f0e',
            '75 mg/kg': '#2ca02c', '50 mg/kg': '#d62728', '30 mg/kg': '#8c564b',
            '15 mg/kg': '#9467bd'
        }
        self.color = {
            'Blue': '#1f77b4', 'Orange': '#ff7f0e', 'Green': '#2ca02c',
            'Red': '#d62728', 'Purple': '#9467bd', 'Brown': '#8c564b',
            'Pink': '#e377c2', 'Gray': '#7f7f7f', 'Yellow': '#bcbd22',
            'Cyan': '#17becf'
        }
        # Dictionary with clinical trial names and their explanations
        self.clinical_trials = {
            "NANO-GBM": "A phase I/II trial evaluating AGuIX nanoparticles combined with radiotherapy and temozolomide for newly diagnosed glioblastoma, exploring three dose levels.",
            "NANO-RAD": "A phase 1 study evaluating AGuIX®, a gadolinium nanoparticle-based radiosensitizing agent, in patients with multiple brain metastases.",
            "NANORAD 2": "A phase 2 study assessing the efficacy of radiotherapy combined with AGuIX® gadolinium nanoparticles in patients with multiple brain metastases.",
            "NANO-SMART": "An adaptive phase I-II trial studying AGuIX nanoparticles with MR-guided stereotactic body radiation therapy for centrally located lung tumors and locally advanced unresectable pancreatic ductal adenocarcinoma.",
            "DUMMY": "Dummy serves as a control trial to validate methodologies and protocols in nanoparticle research."
        }

        # Lottie spinner
        self.lottie_spinner = self.load_lottiefile()

        self.functions = {
            'Analysis': lambda: [self.display_figure_in_columns(i) for i in range(self.number_of_figures // 2)],
            # 'Cancer Type Distribution': lambda: load_image(self),
            'Data Visualization': lambda: population_filter_to_ini(self),
            'Data Quality': lambda: quality(self),
            # 'Documentation': lambda: info_trial(self.name),
            # 'News': lambda: st.components.v1.iframe("https://nhtheraguix.com/news/", height=800, scrolling=True),
            # 'Tools': excel_tools,
            # 'Statistical Tools': sample_size_calculator,

        }
        # Initialize the number with nice emoji 1️⃣2️⃣3️⃣4️⃣
        self.number = {1: ':one:', 2: ':two:', 3: ':three:', 4: ':four:', 5: ':five:', 6: ':six:',
                       7: ':seven:', 8: ':eight:', 9: ':nine:', 10: ':keycap_ten:', 11: '⏸️', 12: ':one::two:',
                       13: ':one::three:', 14: ':one::four:', 15: ':one::five:', 16: ':one::six:', 17: ':one::seven:',
                       18: ':one::eight:', 19: ':one::nine:', 20: ':two::zero:'}

    def _initialize_streamlit(self):

        st.set_page_config(page_title='Oncology Analysis', page_icon='./dashboard_streamlit/documentation/logo-NHT.png',
                           layout='wide', initial_sidebar_state='auto',
                           menu_items={'About': '# Oncology dashboard. *:blue-background[:blue[NHTherAguix]]* !'})

        st.logo(r'./dashboard_streamlit/documentation/logo-NHT.png', link="https://nhtheraguix.com/",
                icon_image=r'./dashboard_streamlit/documentation/logo-NHT.png')

    def load_lottiefile(self):
        "Load and return the contents of a JSON file."
        lottie_path = r".\dashboard_streamlit\documentation\Lottie Lego.json"
        with open(lottie_path, "r") as f:
            return json.load(f)

    def get_analysis_options(self):

        if st.session_state.get("default_options") is None or self.config:
            st.session_state.default_options = self._get_default_options()
        self.default_options = st.session_state.default_options

        st.sidebar.title('Analysis Options')

        options = {}

        with st.sidebar.container(border=True):
            options.update(self._get_main_options())

        with st.sidebar.container(border=True):
            options.update(self._get_additional_options())

        with st.sidebar.container(border=True):
            self._add_metadata_and_save_options()

        return options

    def _get_default_options(self):
        if self.config:
            return self.config["options"]
        else:
            return {
                "nb_patients": 100,
                "followup_time": 15.0,
                "followup_time_max": 40.0,
                "groups": self.database.get_metadata()["Group"].dropna().unique(),
                "arm": self.database.get_metadata().get("Arm").dropna().unique() if self.name == 'nanogbm' else np.NaN,
                "visits": self._get_visits(),
                "metric": "Diameter",
                "criteria": None,
                "cutoff_date": datetime.now(),
                "population": 'pp',
                "adjust_pfs": False,
                "stat_analysis": True,
                "save_figure": False,
                "after_study": 'No',
                "end": "End",
                # "start": "Randomization" if self.name == 'nanorad2' else "Start"
            }

    def _get_visits(self):
        if self.name == 'NANO-GBM':
            return ['W11', 'W23', 'W35', 'M12', "M18"]
        elif self.name == 'NANORAD 2':
            return ["W6", "M3", "M6", "M9", "M12", "M15"]
        else:
            return ['M3', 'M6', 'M9', 'M12', 'M15']

    def _get_main_options(self):
        options = {}
        options['cutoff_date'] = self._get_cutoff_date()
        options['followup_time'] = self._get_followup_time()
        options['groups'] = self._get_groups()
        options['visits'] = self._get_visits_input()
        options['population'], options['subset_population'] = self._get_population()
        options['metric'] = self._get_metric()
        options['criteria'] = self._get_criteria()
        options['list_colors'] = self._get_colors(options['groups'])
        options['save_figure'] = self.default_options.get("save_figure", False)
        return options

    def _get_additional_options(self):
        options = {}
        index_adjust = [False, True].index(self.default_options.get("adjust_pfs", False))
        options['adjust_pfs'] = st.selectbox('\u274c Censoring Patient If Missing Data', ['No', 'Yes'],
                                             key=f'{self.name}missing', index=index_adjust) == 'Yes'
        # index_start = ['Start', 'Randomization'].index(self.default_options.get("start", 'Start'))
        #
        # options['start'] = st.selectbox('🚩 Start', ['Start', 'Randomization'], index=index_start,
        #                                 key=f'{self.name}start')
        index_after = ['No', 'Yes'].index(self.default_options.get("after_study", 'No'))
        after_study = st.selectbox(':end: Post-Trial Outcomes', ['No', 'Yes'], index=index_after,
                                   key=f'{self.name}Outcomes')
        options['after_study'] = after_study

        options['end'] = "Death date (all)" if after_study == 'Yes' else self.default_options["end"]

        return options

    def _add_metadata_and_save_options(self):
        col1, col2 = st.columns(2)
        self.save_fig = col1.button(':red-background[:floppy_disk: Save]', self.default_options["save_figure"],
                                    help="💾 Save all figures created in the dashboard. The figures will automatically be named 'figure_population'.")
        if col2.button(':rainbow-background[🔄 Load metadata]',
                       help="PROTOTYPE 🧩: You can add metadata. If it fits the standard requirements - check the [**README**](https://github.com/NH-TherAguix/OncologyAnalysis/blob/main/README.md) - "):
            self.load_excel_metadata()

    def _get_cutoff_date(self):
        # Convert the string date to a datetime.date object
        cutoff_date = self.default_options.get('cutoff_date', None)
        if isinstance(cutoff_date, str):
            cutoff_date = datetime.strptime(cutoff_date, "%d/%m/%Y").date()
        # Use the date object in the date_input
        cutoff_date = st.date_input(":date: Cutoff Date", cutoff_date, key=f'{self.name}date')

        return cutoff_date.strftime("%d/%m/%Y") if cutoff_date else None

    def _get_followup_time(self):
        return round(st.slider(":hourglass_flowing_sand: Follow-up Time",
                               min_value=0.0,
                               max_value=self.default_options["followup_time"] * 3,
                               value=self.default_options["followup_time"],
                               key=f'{self.name}slider'), 1)

    def _get_groups(self):
        sorted_groups = sorted(self.database.get_metadata()["Group"].dropna().unique(),
                               key=lambda x: (x != "Control", x != "WBRT", x != "STUPP"))
        sorted_groups_default = sorted(self.default_options["groups"],
                                       key=lambda x: (x != "Control", x != "WBRT", x != "STUPP"))
        if self.database.options['name'].lower() == "nanogbm":
            custom_order = {'STUPP': 0, 'AGuIX': 1, '75 mg/kg': 2, '50 mg/kg': 3}
            sorted_groups = sorted(sorted_groups, key=lambda x: custom_order.get(x, float('inf')))
            sorted_groups_default = sorted(self.default_options["groups"],
                                           key=lambda x: custom_order.get(x, float('inf')))

        return st.multiselect(":man_standing:/:standing_person: Groups", sorted_groups,
                              default=sorted_groups_default,
                              key=f'{self.name}multi',
                              help="Pick your groups for the analysis. \n\nNote: Some analyses work better with only two groups.")

    def _get_visits_input(self):
        if self.selected == "Data Visualization":
            if "Baseline" not in self.default_options["visits"]:
                self.default_options["visits"].insert(0, "Baseline")
        else:
            if "Baseline" in self.default_options["visits"]:
                self.default_options["visits"].remove("Baseline")

        visits = st.text_input(":hospital: Visits",
                               ", ".join(self.default_options["visits"]),
                               help='Refer to the IRM visits starting from baseline.')
        return [visit.strip() for visit in visits.split(",")]

    def _get_population(self):
        population = st.session_state.get('population', {})
        value = st.session_state.get('subset_population')
        supp = st.text_input('👥 Sub-population', value=value,
                             placeholder="Enter your subpopulation list (not mandatory)",
                             help='You can create a sub-population in "Data Visualization" tab \n\n Make sure "supp" in population is selected')

        if supp:
            st.info('If you want to use the population select **Supp** below ⬇️', icon="📢")
            text = ':rainbow-background[👩‍👩‍👧‍👦 Population]'
            population['supp'] = supp
            subset_population = st.selectbox(text, list(population.keys()),
                                             key=f"Subsetdd_tst",
                                             index=list(population.keys()).index('supp'))
        else:
            text = ":woman-woman-girl-boy: Population"
            st.session_state.subset_population = None
            population['supp'] = supp
            index_pop = list(population.keys()).index(
                self.default_options.get("subset_population", 'pp')) if self.default_options.get("subset_population",
                                                                                                 'pp') in population.keys() else 0

            subset_population = st.selectbox(text, population, key=f'{self.name}subset', index=index_pop)

        st.session_state.population_name = subset_population
        return parse_value(population[subset_population]), subset_population

    def _get_metric(self):
        default = [self.default_options["metric"]] + ["Diameter", "Volume", "Diameter (Committee)", "Product"]
        return st.selectbox(":straight_ruler: Metric",
                            default,
                            key=f'{self.name}metric', help='🚧 WIP : Metric will be remove in futur release')

    def _get_criteria(self):
        criteria_options = ["RANO", "computed RANO", "computed RANO no clinic", "rRECIST", "rRECIST (Committee)"] \
            if self.database.options['name'].lower() == "nanogbm" \
            else [ "rRECIST (Committee)","rRECIST", "computed RANO", "RANO"]
        if self.default_options.get("criteria") is not None:
            index_criteria = criteria_options.index(self.default_options.get("criteria"))
        else:
            index_criteria = 0
        #     criteria_options = [self.default_options.get("criteria")] + criteria_options

        criteria = st.selectbox(":chart_with_downwards_trend: Criteria Response",
                                criteria_options, index=index_criteria,
                                key=f'{self.name}criteria')
        st.write(criteria)

        return criteria

    def _get_colors(self, groups):
        hex_to_name = {v: k for k, v in self.color.items()}
        sorted_colors = [hex_to_name[self.color_dict[group]] for group in groups if
                         group in self.color_dict and self.color_dict[group] in hex_to_name]
        sorted_colors.extend([color for color in self.color if color not in sorted_colors])
        list_colors = st.multiselect("🎨🖌️: Colors",
                                     sorted_colors,
                                     default=sorted_colors[:len(groups)],
                                     key=f'{self.name}bmuilti',
                                     help='Choose your preferred colors for the analysis and remove any colors you don\'t want to include.')
        # colors = self.default_options.get('list_colors', )

        return [self.color[color] for color in list_colors]

    def st_analysis(self, init_file="dummy"):
        """load a database object from a pickle file."""
        init_file = self.name_list_map[init_file]
        # Save the database object to a file
        with open(f"./dashboard_streamlit/database_object/database_{init_file}.pkl", "rb") as file:
            self.database = pickle.load(file)
        self.database.new_version = True

        # Add to the session state the database object and the population
        st.session_state.database = self.database
        st.session_state.population = self.database.options['all_population_of_ini_file']


if __name__ == "__main__":
    app = OncologyAnalysisApp()
    app.run()
