# Figure Class Documentation

The `Figure` class is a Python class designed for creating and customizing Matplotlib figures with multiple subplots.

## Class Initialization

### `Figure(nb_axes=1, nb_columns=3, sharex='none', sharey='none', dpi=200)`

- **Parameters:**
  - `nb_axes` (int, optional): Number of subplots (default is 1).
  - `nb_columns` (int, optional): Number of columns for the subplots (default is 3).
  - `sharex` (str, optional): Shared X-axis mode ('none', 'all', 'row', or 'col').
  - `sharey` (str, optional): Shared Y-axis mode ('none', 'all', 'row', or 'col').
  - `dpi` (int, optional): Dots per inch for the figure (default is 200).

- **Attributes:**
  - `fontsize` (dict): Font size settings for titles, labels, text, legend, and ticks.
  - `dpi` (int): Dots per inch for the figure.
  - `nb_axes` (int): Number of subplots.
  - `nb_rows` (int): Number of rows for subplots.
  - `nb_columns` (int): Number of columns for subplots.
  - `figsize` (tuple): Size of the figure in inches.
  - `figure` (Matplotlib Figure): The main figure object.
  - `axes` (list): List of subplot axes.

- **Methods:**
  - `get_axes()`: Retrieves the subplot axes.
  - `Fig()`: Retrieves the Matplotlib Figure object.
  - `get_indexes()`: Retrieves the index positions for subplots.
  - `get_colors(n_colors=None)`: Retrieves a list of colors for plotting.
  - `set_figsize(figprop)`: Sets the figure size based on a scale factor.
  - `config()`: Configures styling options for subplots.
  - `show()`: Displays the figure.
  - `save(filename, multiple_plot=True)`: Saves the figure to a file, optionally creating new versions.
  - `close()`: Closes the figure.

## Example Usage
![Image Alt Text](resume_os_pfs-1.png)
```python
# Import the necessary libraries
from matplotlib import pyplot as plt
from cycler import cycler
import numpy as np
import seaborn as sns
import os

# Create a Figure object with 2 subplots arranged in 1 row and 2 columns
figure = Figure(nb_axes=2, nb_columns=2)

# Retrieve subplot axes
ax = figure.get_axes()[0, 0]
ax2 = figure.get_axes()[0, 1]

# Sample data
x = np.linspace(0, 10, 100)
y1 = np.sin(x)
y2 = np.cos(x)

# Configure the figure
figure.config()

# Plot on the first subplot
ax.plot(x, y1, label='sin(x)')
ax.set_title('Plot 1')
ax.set_xlabel('X-axis')
ax.set_ylabel('Y-axis')

# Plot on the second subplot
ax2.plot(x, y2, label='cos(x)', color='orange')
ax2.plot(x, y1, label='sin(x)')
ax2.set_title('Plot 2')
ax2.set_xlabel('X-axis')
ax2.set_ylabel('Y-axis')

#add legend 
ax.legend(loc="upper left", bbox_to_anchor=(1.02, 0.95))

# Display the figure
figure.show()

# Save the figure as PNG and SVG files
figure.save(os.path.join(database.folders["figures"], "resume_os_pfs.png"))
figure.save(os.path.join(database.folders["figures"], "resume_os_pfs.svg"))

# Close the figure
figure.close()
