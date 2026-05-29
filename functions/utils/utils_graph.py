import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap


# TODO CLEAN
def render_mpl_table(data, col_width=2.0, row_height=0.45, font_size=14, header_color='#40466e',
                     row_colors=['#f1f1f2', 'w'], edge_color='w', bbox=[0, 0, 1, 1], header_columns=0, ax=None,
                     **kwargs):
    N = 200
    vals = np.ones((N, 4))
    vals[:, 0] = np.concatenate((np.linspace(0, 1, N // 2), np.linspace(1, 1, N // 2)), axis=None)
    vals[:, 1] = np.concatenate((np.linspace(.9, .5, N // 2), np.linspace(.5, 0, N // 2)), axis=None)
    vals[:, 2] = np.concatenate((np.linspace(0, 0, N // 2), np.linspace(0, 0, N // 2)), axis=None)
    my_cmap = ListedColormap(vals)

    def make_pretty(styler, column):
        styler.background_gradient(axis=None, vmin=10, vmax=30, cmap=my_cmap, subset=column)
        styler.format(precision=1)
        return styler

    data.style.pipe(make_pretty, column='Balance')
    data.insert(loc=0, column=' ', value=data.index)

    if ax is None:
        size = (data.shape[1] * col_width, len(data) * row_height)
        fig, ax = plt.subplots(figsize=size)
    ax.axis('off')

    mpl_table = ax.table(cellText=data.values, bbox=bbox, colLabels=data.columns, **kwargs)
    # #
    # for i in range(data.shape[1]):
    #     mpl_table.auto_set_column_width(i)

    mpl_table.auto_set_font_size(False)
    mpl_table.set_fontsize(font_size)

    longest_index_length = 0.3

    for k, cell in mpl_table._cells.items():
        cell.set_edgecolor(edge_color)
        if k[0] == 0 or k[1] < header_columns:
            cell.set_text_props(weight='bold', color='w')
            cell.set_facecolor(header_color)
        else:
            cell.set_facecolor(row_colors[k[0] % len(row_colors)])
    for k, cell in mpl_table._cells.items():
        if k[1] == 0:  # First column
            cell.set_width(longest_index_length)
    return ax.get_figure(), ax
