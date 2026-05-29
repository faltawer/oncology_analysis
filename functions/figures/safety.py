import os
import warnings
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from clinlib.displaying import Figure
from functions.utils.utils import merge_options


def plot_bar(database, column_to_analyze=None, mean_or_sum="mean",
             options={}, **kwargs):
    """
    Plot a bar chart to visualize the quantity of Adverse Events (AE) per dose for different groups.

    Parameters:
        database (DataFrame): The pandas DataFrame containing the data.
        options (dict): A dictionary containing optional parameters for customization.
            'groups' (list or None): The list of group names/categories for comparison. If not provided, it will be derived from the 'Group' column in the DataFrame.
            'stat_analysis' (bool): Whether to perform statistical analysis (e.g., Fisher's exact test) on the data. Default is False.
    """
    # Retrieve optional parameters from the options dictionary
    (followup_time, visits, metric, criteria, cutoff_date, groups, population, save_figure, adjust_pfs, population_text,
     stat_analysis, list_colors) = merge_options(options, **kwargs)

    grade_list = [f"Grade {i}" for i in range(1, 6)]
    if column_to_analyze is None:
        column_to_analyze = grade_list
    elif None in column_to_analyze:
        column_to_analyze = grade_list
    # Get the metadata from the database DataFrame
    metadata = database.get_metadata(population=population)

    # If groups are not provided, derive them from the 'Group' column in the DataFrame
    if groups is None:
        groups = sorted(list(metadata["Group"].dropna().unique()))

    # Create a new figure
    figure = Figure(1)
    figure.set_figsize((1.5, 1))
    ax = figure.get_axes()[0, 0]
    colors = figure.get_colors(list_colors)

    # Set the width of the bars and space between bars on the x-axis
    bar_width = 1
    bar_spacing = len(groups) / 2.5 + bar_width * 2
    column_to_analyze_temp = []

    # Check if the provided list_columns exist in the metadata
    for i, col in enumerate(column_to_analyze):
        if col in metadata.columns:
            column_to_analyze_temp.append(col)
            # Convert boolean values (True/False) to numeric (1/0) for each "Grade {i+1} Y/N" column
            metadata[f"Col {i} Y"] = (metadata[col] > 2).astype(int)
            metadata[f"Col {i} N"] = (metadata[col] <= 2).astype(int)
            i += 1
        else:
            warnings.warn(f"No column name : {col}")

    if column_to_analyze_temp is None and not any(col in grade_list for col in column_to_analyze_temp):
        raise ValueError(f'{column_to_analyze_temp} not in database, please check again.')

    column_to_analyze = column_to_analyze_temp

    # Create the positions for the bars on the x-axis
    x_positions = np.arange(len(groups)) * bar_width
    x_positions = x_positions.astype("float64")
    num_values = len(column_to_analyze)

    # Get unique group values for generating box pairs for statistical analysis
    box_pairs = list(combinations(set(groups), 2))

    list_legend = []
    for i in range(num_values):
        # Get values for each group from the DataFrame and plot the bars
        filtered_metadata = metadata[metadata["Group"].isin(groups)]
        filtered_metadata['Group'] = pd.Categorical(filtered_metadata['Group'], categories=groups, ordered=True)
        if mean_or_sum == 'mean':
            mean_values = filtered_metadata.groupby("Group")[column_to_analyze[i]].mean()
            std_dev_values = filtered_metadata.groupby("Group")[column_to_analyze[i]].std()

            # Add the STD error bar
            x_pos = [x_positions[j] for j, _ in enumerate(groups)]
            y_pos = list(pd.Series(mean_values, index=groups))
            ax.errorbar(x_pos, y_pos, yerr=std_dev_values, fmt='none', ecolor='black', capsize=5, alpha=0.5)
        else:
            mean_values = filtered_metadata.groupby("Group")[column_to_analyze[i]].sum()
        values_list = list(pd.Series(mean_values, index=groups))
        if i == 0:
            ax.bar(x_positions, values_list, width=bar_width, label=groups, color=colors, alpha=0.65)

        else:
            ax.bar(x_positions, values_list, width=bar_width, color=colors, alpha=0.65)

        # Update the positions for the next set of bars
        y_pos = 0

        def perform_statistical_test(pair, metadata, i):
            group1 = metadata[metadata["Group"] == pair[0]]
            group2 = metadata[metadata["Group"] == pair[1]]
            if len(group1) >= 0 and len(group2) >= 0:  # TODO ADD >2/ 0 FOR TRY ONLY
                contingency_table = create_contingency_table(group1, group2, i)
                odds_ratio, p_value = fisher_exact(contingency_table, alternative="greater")
                # odds_ratio, p_value = mannwhitneyu(group1, group2, alternative="two-sided")

                return p_value
            else:
                warnings.warn("Not enough samples. At least two samples are required for a statistical test.")

        def create_contingency_table(group1, group2, i):
            group1_Y = group1[f"Col {i} Y"].sum()
            group1_N = group1[f"Col {i} N"].sum()
            group2_Y = group2[f"Col {i} Y"].sum()
            group2_N = group2[f"Col {i} N"].sum()

            return np.array([[group1_Y, group2_Y], [group1_N, group2_N]])

        def plot_comparison(ax, x_pos1, x_pos2, y_pos, p_value):
            x_pos_mid = (x_pos1 + x_pos2) / 2
            ax.text(x_pos_mid, y_pos + 0.5, f"p = {p_value:.2f}", ha="center")
            ax.plot([x_pos1, x_pos2], [y_pos, y_pos], color="black")

        for pair in box_pairs:
            y_pos = (y_pos + 2 + max(values_list) / 100) if y_pos else \
                (max(values_list) + 0.5 + max(values_list) / 100)
            x_pos1 = x_positions[groups.index(pair[0])]
            x_pos2 = x_positions[groups.index(pair[1])]
            p_value = perform_statistical_test(pair, metadata, i)
            plot_comparison(ax, x_pos1, x_pos2, y_pos, p_value)

        label_position_pair = (x_positions[len(groups) // 2]) if len(groups) % 2 != 0 else (
                x_positions[len(groups) // 2] - bar_width / 2)
        list_legend.append(label_position_pair)
        x_positions += bar_spacing

    ax.set_ylim(auto=True)
    ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1] + 5)
    ax.text(0.5, 2, "Fisher-exact test", ha="left", va="top", transform=plt.gca().transAxes, fontsize=12, )

    # Set the x-axis labels
    ax.set_xticks(list_legend, column_to_analyze)

    # Set the y-axis label
    ax.set_ylabel("Mean of adverse events per patient" if mean_or_sum == "mean" else "Sum of adverse events")

    # Show the legend
    ax.legend()

    # Save the figure as PNG and SVG files
    if save_figure:
        figure.save(os.path.join(database.folders["figures"], "Barplot_Adverse_Event.png"))
        figure.save(os.path.join(database.folders["figures"], "Barplot_Adverse_Event.svg"))

    return figure
