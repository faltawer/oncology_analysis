from matplotlib import pyplot as plt
from cycler import cycler
import numpy as np
import seaborn as sns
import os


class Figure:

    def __init__(self, nb_axes=1, nb_columns=3, sharex='none', sharey='none', dpi=200):
        if not isinstance(nb_axes, int) or nb_axes <= 0:
            raise ValueError("nb_axes must be a positive integer")
        if not isinstance(nb_columns, int) or nb_columns <= 0:
            raise ValueError("nb_columns must be a positive integer")
        if not isinstance(dpi, (int, float)) or dpi <= 0:
            raise ValueError("dpi must be a positive number")
        self.fontsize = {'title': 18, 'labels': 16, 'text': 12, 'legend': 12, 'ticks': 12}
        self.dpi = dpi

        self.nb_axes = nb_axes
        self.nb_rows = (self.nb_axes + nb_columns - 1) // nb_columns
        self.nb_columns = min(self.nb_axes, nb_columns)

        self.figsize = tuple((8 if self.nb_columns == 1 else self.nb_columns * 5,
                              5 if self.nb_rows == 1 else self.nb_rows * 5))
        self.figure, self.axes = plt.subplots(self.nb_rows, self.nb_columns, sharex=sharex, sharey=sharey,
                                              figsize=self.figsize)

        if self.nb_axes == 1:
            self.axes = [self.axes]
        if self.nb_rows == 1:
            self.axes = np.array([self.axes])
        if self.nb_columns == 1:
            self.axes = self.axes.reshape((-1, 1))

    def get_axes(self):
        return self.axes

    def fig(self, external_figure):
        """Accepts an external matplotlib figure"""
        self.figure = external_figure
        self.axes = self.figure.get_axes()

    def get_indexes(self):
        idx = [(i, j) for i in range(self.nb_rows) for j in range(self.nb_columns)]
        return idx[:self.nb_axes]

    def get_colors(self, list_colors=None, n_colors=None):
        if n_colors is None:
            if not list_colors:
                plt.rcParams['axes.prop_cycle'] = cycler('color',
                                                         ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
                                                          '#8c564b',
                                                          '#e377c2', '#7f7f7f', '#bcbd22', '#17becf'] * 10)
            else:
                plt.rcParams['axes.prop_cycle'] = cycler('color',
                                                         list_colors * 10)
            return plt.rcParams['axes.prop_cycle'].by_key()['color'] * 10
        else:
            return sns.color_palette('husl', n_colors=n_colors)

    def set_figsize(self, figprop):
        self.figsize = tuple(l * r for l, r in zip(self.figsize, figprop))
        self.figure.set_size_inches(self.figsize[0], self.figsize[1])

    def config(self, style='seaborn-white'):
        # Set the plot style
        if style:
            plt.style.use(style)

        # Configure each subplot
        for i, j in self.get_indexes():
            ax = self.axes[i][j]  # Access axis once

            # Enable grid
            ax.grid(True)

            # Add legend if there are labels
            handles, labels = ax.get_legend_handles_labels()
            if labels:
                ax.legend(prop={'size': self.fontsize['legend']})

            # Set font sizes for various elements
            ax.title.set_size(self.fontsize['title'])
            ax.xaxis.label.set_size(self.fontsize['labels'])
            ax.yaxis.label.set_size(self.fontsize['labels'])
            ax.tick_params(labelsize=self.fontsize['ticks'])

            # Make gridlines appear behind the plot elements
            ax.set_axisbelow(True)

    def show(self):
        self.figure.show()

    def save(self, filename, multiple_plot=True):
        """Save the figure"""
        if multiple_plot == True:
            filename = create_file(filename)
        self.figure.savefig(filename, bbox_inches='tight', dpi=self.dpi)

    def close(self):
        plt.close(self.figure)


def create_file(file_path):
    """Add the possibility to create a new version of a file with an incremental index."""
    if os.path.exists(file_path):
        base_path, file_extension = os.path.splitext(file_path)
        index = 1
        new_file_path = f"{base_path}-1{file_extension}"
        while os.path.exists(new_file_path):
            index += 1
            new_file_path = f"{base_path}-{index}{file_extension}"
        return new_file_path
    else:
        return file_path
