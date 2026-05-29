import matplotlib
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd


class EffectMeasurePlot:
    """Used to generate effect measure (AKA forest) plots. Estimates and confidence intervals are plotted in a diagram
    on the left and a table of the corresponding estimates is provided in the same plot. See the Graphics page on
    ReadTheDocs examples of the plots

    Parameters
    --------------
    label : list
        List of labels to use for y-axis
    effect_measure : list
        List of numbers for point estimates to plot. If point estimate has trailing zeroes,
        input as a character object rather than a float
    lcl : list
        List of numbers for upper confidence limits to plot. If point estimate has trailing
        zeroes, input as a character object rather than a float
    ucl : list
        List of numbers for upper confidence limits to plot. If point estimate has
        trailing zeroes, input as a character object rather than a float

    """

    def __init__(self, label, effect_measure, lcl, ucl, n_pop, n_events, groups=['Group1', 'Group2'], median=None,
                 survival_month_1=None, survival_month_2=None, event='OS'):
        self.df = pd.DataFrame()
        self.df['study'] = label
        self.df['OR'] = effect_measure
        self.df['LCL'] = lcl
        self.df['UCL'] = ucl
        self.df['OR2'] = self.df['OR'].astype(str).astype(float)
        if (all(isinstance(item, float) for item in lcl)) & (all(isinstance(item, float) for item in effect_measure)):
            self.df['LCL_dif'] = self.df['OR'] - self.df['LCL']
        else:
            self.df['LCL_dif'] = (pd.to_numeric(self.df['OR'])) - (pd.to_numeric(self.df['LCL']))
        if (all(isinstance(item, float) for item in ucl)) & (all(isinstance(item, float) for item in effect_measure)):
            self.df['UCL_dif'] = self.df['UCL'] - self.df['OR']
        else:
            self.df['UCL_dif'] = (pd.to_numeric(self.df['UCL'])) - (pd.to_numeric(self.df['OR']))
        self.em = ' \nHR'
        self.ci = ' \n95% CI'
        self.scale = 'linear'
        self.center = 1
        self.errc = 'dimgrey'
        self.shape = 'd'
        self.pc = 'k'
        self.linec = 'gray'

        self.df['N'] = n_pop
        self.df['Ev'] = n_events
        self.df['MED'] = median
        self.df['6MONTHS'] = survival_month_1[1:]
        self.df['9MONTHS'] = survival_month_2[1:]
        self.df['MED2'] = median
        # self.n = 'N'
        # self.ev = 'Events'
        if event == 'PFS':
            survival = "Progression-free"
        else:
            survival = "Survival"

        self.ev = f' \nEvents/N {groups[0]}'
        self.med = " \nMedian (Month)"
        self.month = f" \n{survival_month_1[0]}-Month {survival} (%)"
        self.month_9 = f" \n{survival_month_2[0]}-Month {survival} (%)"
        self.n = f'  \nEvents/N {groups[1]}'
        self.med1 = "  \nMedian (Month)"
        self.month1 = f"  \n{survival_month_1[0]}-Month {survival} (%)"
        self.month_91 = f"  \n{survival_month_2[0]}-Month {survival} (%)"
        self.space = " "

    def labels(self, **kwargs):
        """Function to change the labels of the outputted table. Additionally, the scale and reference
        value can be changed.

        Parameters
        -------------
        effectmeasure : string, optional
            Changes the effect measure label
        conf_int : string, optional
            Changes the confidence interval label
        scale : string, optional
            Changes the scale to either log or linear
        center : float, integer, optional
            Changes the reference line for the center
        n_pop :
            Sample sizes in each group
        n_events :
            Number of events observed in each group
        """
        if 'effectmeasure' in kwargs:
            self.em = kwargs['effectmeasure']
        if 'conf_int' in kwargs:
            self.ci = kwargs['conf_int']
        if 'scale' in kwargs:
            self.scale = kwargs['scale']
        if 'center' in kwargs:
            self.center = kwargs['center']
        if 'n_pop' in kwargs:
            self.n_pop = kwargs['n_pop']
        if 'n_events' in kwargs:
            self.n_events = kwargs['n_events']

    def colors(self, **kwargs):
        """Function to change colors and shapes.

        Parameters
        ---------------
        errorbarcolor : string, optional
            Changes the error bar colors
        linecolor : string, optional
            Changes the color of the reference line
        pointcolor : string, optional
            Changes the color of the points
        pointshape : string, optional
            Changes the shape of points
        """
        if 'errorbarcolor' in kwargs:
            self.errc = kwargs['errorbarcolor']
        if 'pointshape' in kwargs:
            self.shape = kwargs['pointshape']
        if 'linecolor' in kwargs:
            self.linec = kwargs['linecolor']
        if 'pointcolor' in kwargs:
            self.pc = kwargs['pointcolor']

    def plot(self, figsize=(3, 3), t_adjuster=0.01, decimal=3, size=3, max_value=None, min_value=None, text_size=12):
        """Generates the matplotlib effect measure plot with the default or specified attributes.
        The following variables can be used to further fine-tune the effect measure plot

        Parameters
        -----------------
        figsize : tuple, optional
            Adjust the size of the figure. Syntax is same as matplotlib `figsize`
        t_adjuster : float, optional
            Used to refine alignment of the table with the line graphs. When generate plots, trial and error for this
            value are usually necessary. I haven't come up with an algorithm to determine this yet...
        decimal : integer, optional
            Number of decimal places to display in the table
        size : integer,
            Option to adjust the size of the lines and points in the plot
        max_value : float, optional
            Maximum value of x-axis scale. Default is None, which automatically determines max value
        min_value : float, optional
            Minimum value of x-axis scale. Default is None, which automatically determines min value
        text_size : int, float, optional
            Text size for the table. Default is 12.

        Returns
        ---------
        matplotlib axes
        """
        tval = []
        ytick = []
        for i in range(len(self.df)):
            if not np.isnan(self.df['OR2'][i]):
                if ((isinstance(self.df['OR'][i], float)) & (isinstance(self.df['LCL'][i], float)) &
                        (isinstance(self.df['UCL'][i], float))):
                    # tval.append([str(self.df['Ev'][i][0]) + '/' + str(self.df['N'][i][0]),
                    #              str(self.df['Ev'][i][1]) + '/' + str(self.df['N'][i][1]),
                    #              f"{round(self.df['OR2'][i], decimal):.2f}", (
                    #                      '[' + f"{round(self.df['LCL'][i], decimal):.2f}" + ', ' +
                    #                      f"{round(self.df['UCL'][i], decimal):.2f}" + ']')]
                    #             )
                    tval.append([str(self.df['Ev'][i][0]) + '/' + str(self.df['N'][i][0]),
                                 f"{self.df['MED'][i][0]}",
                                 f"{self.df['6MONTHS'][i][0]}",
                                 f"{self.df['9MONTHS'][i][0]}",
                                 '  ',
                                 str(self.df['Ev'][i][1]) + '/' + str(self.df['N'][i][1]),

                                 f"{self.df['MED'][i][1]}",
                                 f"{self.df['6MONTHS'][i][1]}",
                                 f"{self.df['9MONTHS'][i][1]}",
                                 '  ',
                                 f"{round(self.df['OR2'][i], decimal):.2f}", (
                                         '(' + f"{round(self.df['LCL'][i], decimal):.2f}" + '-' +
                                         f"{round(self.df['UCL'][i], decimal):.2f}" + ')')]
                                )
                else:
                    tval.append(
                        [self.df['OR'][i], ('[' + str(self.df['LCL'][i]) + ', ' + str(self.df['UCL'][i]) + ']')])
                ytick.append(i)
            else:
                tval.append([' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' ', ' '])
                # tval.append([' ', ' ', ' ', ' '])
                ytick.append(i)
        if max_value is None:
            if pd.to_numeric(self.df['UCL']).max() < 1:
                maxi = round(((pd.to_numeric(self.df['UCL'])).max() + 0.05),
                             2)  # setting x-axis maximum for UCL less than 1
            if (pd.to_numeric(self.df['UCL']).max() < 9) and (pd.to_numeric(self.df['UCL']).max() >= 1):
                maxi = round(((pd.to_numeric(self.df['UCL'])).max() + 1),
                             0)  # setting x-axis maximum for UCL less than 10
            if pd.to_numeric(self.df['UCL']).max() > 9:
                maxi = round(((pd.to_numeric(self.df['UCL'])).max() + 10),
                             0)  # setting x-axis maximum for UCL less than 100
        else:
            maxi = max_value
        if min_value is None:
            if pd.to_numeric(self.df['LCL']).min() > 0:
                mini = round(((pd.to_numeric(self.df['LCL'])).min() - 0.1), 1)  # setting x-axis minimum
            if pd.to_numeric(self.df['LCL']).min() < 0:
                mini = round(((pd.to_numeric(self.df['LCL'])).min() - 0.05), 2)  # setting x-axis minimum
        else:
            mini = min_value
        plt.figure(figsize=figsize)

        # blank figure
        gspec = gridspec.GridSpec(1, 9)  # sets up grid
        plot = plt.subplot(gspec[0, 0:4])  # plot of data
        tabl = plt.subplot(gspec[0, 4:])  # table of OR & CI
        plot.set_ylim(-1, (len(self.df)))  # spacing out y-axis properly

        if self.scale == 'log':
            try:
                plot.set_xscale('log')
            except:
                raise ValueError('For the log scale, all values must be positive')
        plot.axvline(self.center, color=self.linec, zorder=1)
        plot.errorbar(self.df.OR2, self.df.index, xerr=[self.df.LCL_dif, self.df.UCL_dif], marker='None', zorder=2,
                      ecolor=self.errc, elinewidth=(size / size), linewidth=0)
        plot.scatter(self.df.OR2, self.df.index, c=self.pc, s=(size * 25), marker=self.shape, zorder=3,
                     edgecolors='None')
        plot.xaxis.set_ticks_position('bottom')
        plot.yaxis.set_ticks_position('left')
        plot.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        plot.get_xaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
        plot.set_yticks(ytick)
        plot.set_xlim([mini, maxi])
        plot.set_xticks([mini, self.center, maxi])
        plot.set_xticklabels([mini, self.center, maxi])
        font_props = {'family': 'Arial', 'size': text_size}
        plot.set_yticklabels(self.df.study, fontdict=font_props)

        plot.tick_params(axis='y', which='major', pad=-150)
        plot.yaxis.set_ticks_position('none')
        plot.invert_yaxis()  # invert y-axis to align values properly with table

        tb = tabl.table(cellText=tval, cellLoc='center', loc='right',
                        colLabels=[self.n, self.med, self.month, self.month_9, self.space, self.ev, self.med1,
                                   self.month1, self.month_91, self.space, self.em, self.ci],
                        bbox=[0.05, t_adjuster, 1, 1], )

        tb.auto_set_font_size(False)
        for key, cell in tb.get_celld().items():
            if key[0] == 0:  # Exclude the header cells
                cell.set_fontsize(text_size)
                cell.set_text_props(fontsize=text_size, verticalalignment='bottom', ha='left')
                # cell.get_text()
                text_object = cell.get_text()
                text_object.set_rotation(40)

            else:
                cell.set_fontsize(text_size)
                if cell.get_text().get_text() != " ":
                    cell.set_facecolor('#f7fafb')
                # if cell.get_text().get_text() == " ":
                #     cell.set_facecolor('#e1e1e1')
                # if key[1] == 10 or key[1] == 11:
                #     cell.set_facecolor('#a7b5bc')
            cell.set_linewidth(0)

        tabl.axis('off')

        return plot
