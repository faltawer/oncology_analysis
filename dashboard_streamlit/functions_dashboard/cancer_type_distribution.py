import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from functions.utils.utils import parse_value


def load_image(self):
    """Create a cancer type distribution with circle by size of percentage in the population"""
    img = plt.imread('./dashboard_streamlit/documentation/man_organe.png')

    # load database
    database = self.database
    population = database.options['all_population_of_ini_file']
    population = parse_value(population[st.session_state.population_name])

    # Retrieve the metadata, options.
    metadata = database.get_metadata(population=population)
    options = database.options
    metadata = metadata[metadata['Group'].isin(options['groups'])]

    # Create a figure with the graph
    fig, ax = plt.subplots(1)
    ax.imshow(img)
    ax.axis('off')

    # Define coords for the different part of the body.
    coords = {
        'Gliomastoma': (620, 120),
        'Melanoma': (620, 120),
        'Lung': (590, 360),
        'Breast': (660, 360),
        'Kidney': (670, 560),
        'Ovary': (620, 680),
        'Pancreas': (610, 510),
        'Other': (960, 710)
    }

    cancer_type = metadata['Cancer type'].value_counts()
    metadata['Cancer type'] = metadata['Cancer type'].map(lambda x: x if x in coords else "Other")

    # Filter the coords dictionary based on the cancer types in the metadata
    coords = {cancer: coord for cancer, coord in coords.items() if cancer in cancer_type}

    # Normalize the counts to a suitable scale for circle radii
    max_count = cancer_type.max()
    normalized_counts = (cancer_type.loc[coords.keys()] / max_count * 100) ** (1 / 1.4)

    # Create a DataFrame for the circles
    df = pd.DataFrame({
        'x': [x for x, y in coords.values()],
        'y': [y for x, y in coords.values()],
        'size': normalized_counts,
        'cancer': list(coords.keys())
    })

    # Add circles to the plot
    plt.scatter(df['x'], df['y'], s=df['size'] * 100, alpha=0.6, c='r', edgecolors='k', linewidth=1)

    # Add a hover tool
    fontsize = 3
    for i, row in df.iterrows():
        plt.text(row['x'], row['y'] + fontsize, s=row['cancer'], fontsize=fontsize, ha='center', va='bottom', color='w')

    # Display the plot using Streamlit
    st.pyplot(fig)
    # name_list_map = {"Nanorad2": "NANORAD 2", "Dummy": "DUMMY", "Nanogbm": "NANO-GBM",
    #                  "Nanosmart": "NANO-SMART", "Nanorad": "NANO-RAD"}
    st.info(
        f'This figure shows the distribution of different cancer types in the clinical trial :blue-background[{self.name}] , with circle sizes indicating'
        ' how common each cancer is and their locations on the body.', icon="ℹ️")
