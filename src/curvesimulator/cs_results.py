from __future__ import annotations
import copy
import json
import math
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import os
from typing import TYPE_CHECKING

from curvesimulator.cs_observations import TotalObservations
from curvesimulator.cs_parameters import CurveSimParameters

if TYPE_CHECKING:
    from curvesimulator.cs_bodies import CurveSimBodies
    from curvesimulator.cs_body import CurveSimBody


class Transit(dict):
    def __init__(self, eclipsed_body):
        super().__init__()
        self["Transit_params"] = {}
        transit_params = ["EclipsedBody", "T1", "T2", "TT", "T3", "T4", "T12", "T23", "T34", "T14", "b"]
        for key in transit_params:
            self["Transit_params"][key] = None
        self["Transit_params"]["EclipsedBody"] = eclipsed_body.name


class CurveSimResults(dict):
    def __init__(self, bodies: CurveSimBodies, p: CurveSimParameters, empty=False):
        super().__init__()
        if empty:
            return
        self["CurveSimulator Documentation"] = "https://github.com/lichtgestalter/curvesimulator/wiki"
        self["ProgramParameters"] = {}
        self["Bodies"] = {}
        for body in bodies:
            self["Bodies"][body.name] = {}
            self["Bodies"][body.name]["BodyParameters"] = {}
            self["Bodies"][body.name]["Transits"] = []
        # self.bodies2results(bodies)
        self["Fit"] = {}

    def __repr__(self):
        string = ""
        for body in self["Bodies"]:
            if len(self["Bodies"][body]["Transits"]) == 1:
                string += f"{body:15} {len(self["Bodies"][body]["Transits"]):3} transit\n"
            elif len(self["Bodies"][body]["Transits"]) > 1:
                string += f"{body:15} {len(self["Bodies"][body]["Transits"]):3} transits\n"
        return "CurveSimResults:\n" + string[:-1]

    def bodies2results(self, bodies: CurveSimBodies):
        exclude = ["area_2d", "color", "positions", "positions_left", "positions_right", "velocity", "circle_left", "circle_right", "acceleration", "d", "h", "angle", "eclipsed_area", "patch_radius"]
        for body in bodies:
            for key in body.__dict__.keys():
                if body.body_type == "planet" and key in ["luminosity", "intensity"]:
                    continue
                if key not in exclude:
                    self["Bodies"][body.name]["BodyParameters"][key] = getattr(body, key)

            for param, unit in body.unit.items():
                if body.body_type == "planet" and param in ["luminosity", "intensity"]:
                    continue
                value = getattr(body, param, None)
                scale = body.scale[param]
                if value is not None and scale != 1:
                    self["Bodies"][body.name]["BodyParameters"][f"{param}_{unit}"] = value * scale

    def remove_null_values(self):
        """Crawls through self's hierarchy of dictionaries and lists and removes
        every item whose value is None or NaN. Mutates self in place."""

        def is_null(value):
            if value is None:
                return True
            if isinstance(value, float) and math.isnan(value):
                return True
            return False

        def clean(o):
            if isinstance(o, dict):
                for key in [k for k, v in o.items() if is_null(v)]:
                    del o[key]
                for value in o.values():
                    clean(value)
            elif isinstance(o, list):
                o[:] = [item for item in o if not is_null(item)]
                for item in o:
                    clean(item)

        clean(self)

    def results2json(self, p: CurveSimParameters):
        """Converts self to JSON and saves it."""
        filename = p.result_file
        with open(filename, "w", encoding="utf8") as file:
            json.dump(self, file, indent=4, ensure_ascii=False)

    def save_results(self, p: CurveSimParameters):
        p_copy = copy.deepcopy(p)
        to_remove = [
            "fitting_params", "fitting_params_plus", "standard_sections", "eclipsers", "eclipsees",
            "fitting_param_dic", "update_from_theta_function",
            "offset_map", "jitter_map", "rv_body",
        ]
        for name in to_remove:
            if hasattr(p_copy, name):
                delattr(p_copy, name)

        for name in ("dummy1", "dummy2"):  # List names of list-attributes here, in order to convert them to something JSON can understand
            if hasattr(p_copy, name):
                orig = getattr(p_copy, name)
                p_copy.__dict__[name] = [float(i) for i in orig]

        self["ProgramParameters"] = p_copy.__dict__

        self.remove_null_values()
        self.results2json(p_copy)
        if p.verbose:
            print(self)

    # @staticmethod
    # def load_results(resultfilename):
    #     """Load JSON results from `resultfilename` and return a CurveSimResults object."""
    #     if not os.path.exists(resultfilename):
    #         raise FileNotFoundError(resultfilename)
    #     try:
    #         with open(resultfilename, "r", encoding="utf8") as f:
    #             data = json.load(f)
    #     except Exception as e:
    #         raise RuntimeError(f"Failed to read or parse {resultfilename}: {e}")
    #     if not isinstance(data, dict):
    #         raise ValueError(f"Invalid results file {resultfilename}: top-level JSON must be an object")
    #     results = CurveSimResults(None, p=None, empty=True)
    #     results.clear()
    #     results.update(data)
    #     return results

    @staticmethod
    def save_sim_flux_with_observation_timeline(o: TotalObservations, p: CurveSimParameters):
        df = pd.DataFrame({"time": o.flux.time_d, "flux": o.flux.computed})
        # df = pd.DataFrame({"time": o.flux.time_d, "flux": o.sim.simflux})
        df.to_csv(p.computed_flux_file, index=False)

    @staticmethod
    def _to_list(val, default):
        if val is None:
            return [default]
        if isinstance(val, (list, tuple)):
            return list(val)
        return [val]

    @staticmethod
    def _expand_param(lst, name, n):
        if len(lst) == 1:
            return lst * n
        if len(lst) == n:
            return lst
        raise ValueError(f"{name} must have length 1 or {n}")

    @staticmethod
    def bin_time_window(time, value, half_window_size):
        """
        Vectorized binning: for each time[i], compute mean of values within
        [time[i] - half_window_size, time[i] + half_window_size].

        Returns a numpy array of length len(time) with NaN where no points fall in window.

        Ensure `half_window_size` is in the same units as `time` (e.g. days).
        """
        time_arr = np.asarray(time)
        val_arr = np.asarray(value, dtype=float)

        if time_arr.size == 0:
            return np.array([], dtype=float)

        # sort by time for fast search
        order = np.argsort(time_arr)
        sorted_time = time_arr[order]
        sorted_val = val_arr[order]

        # mask NaNs in values: contribute 0 to sum and 0 to count
        valid_mask = ~np.isnan(sorted_val)
        vals_for_sum = np.where(valid_mask, sorted_val, 0.0)

        # cumulative sums for sums and counts (prepend zero for easy range subtraction)
        cumsum_vals = np.concatenate(([0.0], np.cumsum(vals_for_sum)))
        cumsum_counts = np.concatenate(([0], np.cumsum(valid_mask.astype(int))))

        # compute left/right indices for each original time (use original times so result keeps input order)
        left = np.searchsorted(sorted_time, time_arr - half_window_size, side="left")
        right = np.searchsorted(sorted_time, time_arr + half_window_size, side="right")

        # window sums and counts
        window_sums = cumsum_vals[right] - cumsum_vals[left]
        window_counts = cumsum_counts[right] - cumsum_counts[left]

        # compute means, set NaN where count == 0
        means = np.full(len(time_arr), np.nan, dtype=float)
        nonzero = window_counts > 0
        means[nonzero] = window_sums[nonzero] / window_counts[nonzero]

        return means

    @staticmethod
    def rv_plots(o: TotalObservations, p: CurveSimParameters):
        CurveSimResults.sim_rv_plot(p, "rv_computed", o)  # plot computed RV
        CurveSimResults.rv_observed_computed_plot(p, "rv_o_vs_c", o)  # plot computed and observed RV
        CurveSimResults.rv_residuals_plot(p, "rv_residuals", o)  # plot RV residuals

    @staticmethod
    def flux_plots(o: TotalObservations, p: CurveSimParameters):
        CurveSimResults.flux_observed_computed_plots_time(p, "flux_o_vs_c_x=time", o)  # plot computed and observed flux
        CurveSimResults.flux_observed_computed_plot_data(p, "flux_o_vs_c_x=data", o)  # plot computed and observed flux
        CurveSimResults.flux_chi_squared_plot_data(p, "flux_chi2_x=data", o)  # plot flux chi squared per datapoint
        CurveSimResults.flux_residuals_all_plots_time(p, "flux_residuals_x=time", o)  # plot Flux residuals
        CurveSimResults.flux_residuals_plot_data(p, "flux_residuals_x=data", o)  # plot Flux residuals

    @staticmethod
    def plot_this(
            x_lists,            # positions of data points on x-axis
            y_lists: list,      # each list item is a list or numpy array which will be displayed as a curve
            data_labels=None,   # each list item is a string representing the label of a curve
            title=None,         # plot title
            x_label=None,       # label of x-axis
            y_label=None,       # label of y-axis
            markers=None,       # single marker or list/tuple of markers
            markersizes=None,   # single markersize or list/tuple of markersizes
            linestyles=None,    # single linestyle or list/tuple of linestyles
            colors=None,        # single color or list/tuple of colors
            linewidths=None,    # single linewidt or list/tuple of linewidts
            left=None,          # cut off x-axis
            right=None,         # cut off x-axis
            bottom=None,        # cut off y-axis
            top=None,           # cut off y-axis
            legend=None,        # bool: display legend?
            grid=None,          # bool: display grid?
            show_plot=False,    # bool: show plot?
            plot_file=None,     # file name if the plot shall be saved as .png
            dpi=100,            # 100 dpi generates png files with 600x1000 pixels with default width and height
            width=10,           # [inch]
            height=6,           # [inch]
    ) -> None:
        if data_labels is None:
            data_labels = [f"data{i}" for i in range(len(y_lists))]
        plt.figure(figsize=(width, height))
        plt.xlabel(x_label)
        plt.ylabel(y_label)
        plt.title(title)
        plt.ticklabel_format(useOffset=False, style="plain", axis="x")   # show x-labels as they are

        n = len(y_lists)
        markers_list = CurveSimResults._to_list(markers, "o")
        markersizes_list = CurveSimResults._to_list(markersizes, 1)
        linestyles_list = CurveSimResults._to_list(linestyles, "None")
        colors_list = CurveSimResults._to_list(colors, "xkcd:tomato")
        linewidths_list = CurveSimResults._to_list(linewidths, 1.5)

        markers_per_curve = CurveSimResults._expand_param(markers_list, "markers", n)
        markersizes_per_curve = CurveSimResults._expand_param(markersizes_list, "markersizes", n)
        linestyles_per_curve = CurveSimResults._expand_param(linestyles_list, "linestyles", n)
        colors_per_curve = CurveSimResults._expand_param(colors_list, "colors", n)
        linewidths_per_curve = CurveSimResults._expand_param(linewidths_list, "linewidths", n)

        # Determine x arrays for each y-list:
        # If x_lists is a list/tuple with same length as y_lists and length > 1, treat as per-curve x arrays.
        # Otherwise treat x_lists as a single x array and broadcast to all curves.
        if isinstance(x_lists, (list, tuple)) and ((len(x_lists) == len(y_lists) and len(x_lists) > 1) or len(x_lists) == 1):
            x_iter = x_lists
        else:
            # single x array (can be ndarray or list); convert to numpy array for plotting
            single_x = np.array(x_lists)
            x_iter = [single_x] * len(y_lists)

        if left or right:
            plt.xlim(left=left, right=right)
        if bottom or top:
            plt.ylim(bottom=bottom, top=top)

        for x, data, data_label, marker, msize, ls, col, lw in zip(
                x_iter, y_lists, data_labels, markers_per_curve, markersizes_per_curve, linestyles_per_curve, colors_per_curve, linewidths_per_curve):
            plt.plot(x, data, marker=marker, markersize=msize, linestyle=ls, label=data_label, color=col, linewidth=lw)

        if legend:
            plt.legend()
        if grid:
            plt.grid(True)
        if plot_file:
            plt.savefig(plot_file, dpi=dpi)
        if show_plot:
            plt.show()
        plt.close()

    def plot_param(self, p, eclipser, eclipsee, param, start, end, filename="", title=None):
        if not title:
            title = f"{os.path.splitext(os.path.basename(filename))[0]}, {self["ProgramParameters"]["comment"]} (dt={self["ProgramParameters"]["dt"]})"
        transit_times = self.get_transit_data(eclipser, eclipsee, "TT")
        param_list = self.get_transit_data(eclipser, eclipsee, param)
        CurveSimResults.plot_this(
            x_lists=transit_times,
            y_lists=[param_list],
            data_labels=[eclipser],
            title=title,
            x_label="Transit Times [BJD]",
            y_label=param,
            linestyles="-",
            markersizes=4,
            grid=True,
            left=start,
            right=end,
            plot_file=filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    def get_transit_data(self, eclipser, eclipsee, param):
        transits = self["Bodies"][eclipser]["Transits"]
        param_list = [transit["Transit_params"][param] for transit in transits if transit["Transit_params"]["EclipsedBody"] == eclipsee]
        return param_list

    @staticmethod
    def ttv_to_date_plot_toi4504_specific(o: TotalObservations, p: CurveSimParameters, amplitude: float, period, x_offset, osc_per):
        tt_tess = np.array(o.tt.measured_tt["tt"][:13], dtype=float)
        transit_numbers = np.array(o.tt.measured_tt["nr"][:13], dtype=float)
        ttv_to_date = [tt - tt_tess[0] - n * osc_per for n, tt in zip(transit_numbers, tt_tess)]

        x4sine = np.linspace(tt_tess[0], tt_tess[-1], 300)
        sine_curve = amplitude * np.sin(2 * np.pi * (x4sine - tt_tess[0] - x_offset) / period)
        sine_curve -= sine_curve[0]

        CurveSimResults.plot_this(
            title=f"TESS TT vs. mean osculating Period of TOI-4504 c \nOsc.per.={osc_per:.2f} d, Amplitude={amplitude:.2f} d, x-Offset={x_offset:.2f} d, Super Period={period:.2f})",
            x_label="Transit Times [BJD]",
            y_label="TTV to date [days]",
            x_lists=    [tt_tess,       x4sine],
            y_lists=    [ttv_to_date,   sine_curve],
            data_labels=["TTV to date", "Sine Curve"],
            linestyles= ["",            "-"],
            markersizes=[4,             0],
            colors=     ["xkcd:tomato",         "xkcd:black"],
            linewidths= [0,             1],
            grid=True,
            legend=True,
            plot_file=f"TTV_to_date_{osc_per:.4f}.png",
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def ttv_to_date_plot(o: TotalObservations, p: CurveSimParameters, eclipser: CurveSimBody, amplitude: float, period, x_offset, osc_per):
        """ unused and untested
            This is a generalized version of ttv_to_date_plot_TOI4504_specific()
            To use this meaningfully, you need reasonable values for amplitude, period, x_offset and osc_per
            Getting those would require a simple but completely new fitting process.
            I do not think that is worth the effort right now.
            """
        tt_df = o.tt.measured_tt.copy()
        tt_df = tt_df[tt_df["eclipser"] == eclipser]
        tt_df = tt_df.sort_values("tt")
        tt_observed = np.array(tt_df["tt"], dtype=float)
        transit_numbers = np.array(tt_df["nr"], dtype=float)
        ttv_to_date = [tt - tt_observed[0] - n * osc_per for n, tt in zip(transit_numbers, tt_observed)]

        x4sine = np.linspace(tt_observed[0], tt_observed[-1], 300)
        sine_curve = amplitude * np.sin(2 * np.pi * (x4sine - tt_observed[0] - x_offset) / period)
        sine_curve -= sine_curve[0]

        CurveSimResults.plot_this(
            title=f"Observed transit midpoints of {eclipser} vs. mean osculating Period\nOsc.per.={osc_per:.2f} d, Amplitude={amplitude:.2f} d, x-Offset={x_offset:.2f} d, Super Period={period:.2f})",
            x_label="Transit Times [BJD]",
            y_label="TTV to date [days]",
            x_lists=    [tt_observed,       x4sine],
            y_lists=    [ttv_to_date,   sine_curve],
            data_labels=["TTV to date", "Sine Curve"],
            linestyles= ["",            "-"],
            markersizes=[4,             0],
            colors=     ["xkcd:tomato",         "xkcd:black"],
            linewidths= [0,             1],
            grid=True,
            legend=True,
            plot_file=f"TTV_to_date_{osc_per:.4f}.png",
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def sim_rv_plot(p: CurveSimParameters, plot_filename, o: TotalObservations):
        CurveSimResults.plot_this(
            title=f"Simulated Radial Velocity",
            x_label="Time [BJD]",
            y_label="RV [m/s]",
            x_lists=    [o.sim.time_d],
            y_lists=    [o.sim.simrv],
            data_labels=["sim rv"],
            linestyles= ["-"],
            markersizes=[0],
            colors=     ["xkcd:black"],
            linewidths= [1],
            grid=False,
            legend=False,
            plot_file=p.results_directory + plot_filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def rv_observed_computed_plot(p: CurveSimParameters, plot_filename, o: TotalObservations):
        min_t = np.min(o.rv.time_d)
        max_t = np.max(o.rv.time_d)
        min_time = min_t - 0.03 * (max_t - min_t)  # 3% padding to make sure that datapoints at the edges are visible
        max_time = max_t + 0.03 * (max_t - min_t)
        CurveSimResults.plot_this(
            title=f"Radial Velocity: observed vs. computed",
            x_label="Time [BJD]",
            y_label="RV [m/s]",
            x_lists=    [o.sim.time_d,  o.rv.time_d],
            y_lists=    [o.sim.simrv,   o.rv.corrected],
            data_labels=["computed",    "observed"],
            linestyles= ["-",           ""],
            markersizes=[0,             3],
            colors=     ["xkcd:black",  "xkcd:nice blue"],
            linewidths= [1,             0],
            grid=False,
            legend=True,
            left=min_time,
            right=max_time,
            plot_file=p.results_directory + plot_filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def flux_observed_computed_plots_time(p: CurveSimParameters, plot_filename, o: TotalObservations):
        left = np.min(o.flux.time_d)
        right = np.max(o.flux.time_d)
        left -= (right - left) * 0.02
        right += (right - left) * 0.02
        bin_30min = CurveSimResults.bin_time_window(o.flux.time_d, o.flux.corrected, 30 / (2 * 60 * 24))
        CurveSimResults.plot_this(
            title=f"Flux: observed vs. computed",
            x_label="Time [BJD]",
            y_label="Normalized Flux",
            x_lists=    [o.flux.time_d,    o.flux.time_d],
            y_lists=    [o.flux.corrected, o.flux.computed],
            data_labels=["observed",       "computed"],
            linestyles= ["",               ""],
            markersizes=[1,                1],
            colors=     ["xkcd:nice blue", "xkcd:black"],
            # linewidths= [1,                0],
            grid=False,
            legend=True,
            left=left,
            right=right,
            # top=p.flux_plots_top,
            # bottom=p.flux_plots_bottom,
            plot_file=p.results_directory + plot_filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )
        if not o.tt.measured_tt.empty:
        # if o.tt.measured_tt is not None:
            directory = p.results_directory + "flux_per_transit/"
            os.makedirs(directory)
            for transit in o.tt.measured_tt.itertuples(index=False):
                CurveSimResults.plot_this(
                    title=f"{transit.eclipser} Transit nr. {transit.nr}: observed vs. computed flux",
                    x_label="Time [BJD]",
                    y_label="Normalized Flux",
                    x_lists=    [o.flux.time_d,    o.flux.time_d,    o.flux.time_d],
                    y_lists=    [o.flux.corrected, bin_30min,        o.flux.computed],
                    data_labels=["observed",       "obs. 30 min",    "computed"],
                    linestyles= ["",               "-",              ""],
                    markersizes=[1,                0,                1],
                    colors=     ["xkcd:nice blue", "xkcd:nice blue", "xkcd:black"],
                    # linewidths= [1,                0],
                    grid=False,
                    legend=True,
                    left=transit.tt - p.tt_padding,
                    right=transit.tt + p.tt_padding,
                    top=p.flux_plots_top,
                    bottom=p.flux_plots_bottom,
                    plot_file=f"{directory}{transit.eclipser}_{transit.nr}_{plot_filename}",
                    dpi=p.plot_dpi,
                    width=p.plot_width,
                    height=p.plot_height,
                )

    @staticmethod
    def flux_observed_computed_plot_data(p: CurveSimParameters, plot_filename, o: TotalObservations):
        CurveSimResults.plot_this(
            title=f"Flux: observed vs. computed",
            x_label="Datapoints",
            y_label="Normalized Flux",
            x_lists=    [[x for x in range(o.flux.observation_count)],     [x for x in range(o.flux.observation_count)]],
            y_lists=    [o.flux.corrected,                                 o.flux.computed],
            data_labels=["observed",                                       "computed"],
            linestyles= ["",                                               ""],
            markersizes=[1,                                                1],
            colors=     ["xkcd:nice blue",                                 "xkcd:black"],
            # linewidths= [1,                                                0],
            grid=False,
            legend=True,
            plot_file=p.results_directory + plot_filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def flux_chi_squared_plot_data(p: CurveSimParameters, plot_filename, o: TotalObservations):
        CurveSimResults.plot_this(
            title=f"Flux: Chi Squared per data point",
            x_label="Datapoints",
            y_label="Chi Squared",
            x_lists=    [[x for x in range(o.flux.observation_count)]],
            y_lists=    [o.flux.chi_squared_vector],
            data_labels=["chi_squared"],
            linestyles= [""],
            markersizes=[1],
            colors=     ["xkcd:tree green"],
            linewidths= [1],
            grid=False,
            legend=True,
            plot_file=p.results_directory + plot_filename,
            dpi=p.plot_dpi,
            width=p.plot_width,
            height=p.plot_height,
        )

    @staticmethod
    def rv_residuals_plot(p: CurveSimParameters, plot_filename, o: TotalObservations):
        title = f"Radial Velocity: Residuals (observed minus computed)"
        x_label = "Time [BJD]"
        y_label = "RV [m/s]"
        x = [o.rv.time_d]
        y = [o.rv.residuals]
        data_labels = ["residual"]
        linestyles = [""]
        markers = ["o"]
        markersizes = [4]
        colors = ["xkcd:nice blue"]
        linewidths = [0]
        xpaddings = [0.01]
        # xpaddings = [0.01 * (np.max(x) - np.min(x))]
        left = np.min(x) - xpaddings[0] * (np.max(x[0]) - np.min(x[0]))
        right = np.max(x) + xpaddings[0] * (np.max(x[0]) - np.min(x[0]))
        # bottom = None
        # top = None
        plot_file = p.results_directory + plot_filename

        plt.figure(figsize=(p.plot_width, p.plot_height))
        plt.xlabel(x_label)
        plt.ylabel(y_label)
        plt.title(title)
        # plt.legend()
        # plt.grid(True)
        plt.ticklabel_format(useOffset=False, style="plain", axis="x")   # show x-labels as they are
        plt.xlim(left=left, right=right)
        # plt.ylim(bottom=bottom, top=top)

        for time, residual, error in zip(x, y, o.rv.total_error):
            plt.vlines(time, residual - error, residual + error, colors="xkcd:black", linewidth=1)

        plt.plot(x[0], y[0], marker=markers[0], markersize=markersizes[0], linestyle=linestyles[0], label=data_labels[0], color=colors[0], linewidth=linewidths[0])
        plt.hlines(0, left, right, colors="xkcd:black", linewidth=1)
        plt.hlines(o.rv.total_error.mean(), left, right, colors="xkcd:warm grey", linewidth=1, linestyles="--")
        plt.hlines(-o.rv.total_error.mean(), left, right, colors="xkcd:warm grey", linewidth=1, linestyles="--")
        plt.savefig(plot_file, dpi=p.plot_dpi)
        plt.close()

    @staticmethod
    def flux_residuals_all_plots_time(p: CurveSimParameters, plot_filename, o: TotalObservations):
        CurveSimResults.flux_residuals_plot_time(p, plot_filename, o)
        if not o.tt.measured_tt.empty:
            subdirectory = "fluxresiduals_per_transit/"
            os.makedirs(p.results_directory + subdirectory)
            for transit in o.tt.measured_tt.itertuples(index=False):
                title = f"{transit.eclipser} Transit nr. {transit.nr}: flux residuals"
                left = transit.tt - p.tt_padding
                right = transit.tt + p.tt_padding
                plot_file = f"{transit.eclipser}_{transit.nr}_{plot_filename}"
                CurveSimResults.flux_residuals_plot_time(p, plot_file, o, left=left, right=right, title=title, subdirectory=subdirectory)

    @staticmethod
    def flux_residuals_plot_time(p: CurveSimParameters, plot_filename, o: TotalObservations, left=None, right=None, title=None, subdirectory=""):
        if title is None:
            title = f"Flux Residuals (observed minus computed)"
        x_label = "Time [BJD]"
        y_label = "Normalized Flux"
        x = [o.flux.time_d]
        y = [o.flux.residuals]
        data_labels = ["residual"]
        linestyles = [""]
        markers = ["o"]
        markersizes = [3]
        colors = ["xkcd:nice blue"]
        linewidths = [0]
        xpaddings = [0.01]
        # xpaddings = [0.01 * (np.max(x) - np.min(x))]
        if left is None:
            left = np.min(x) - xpaddings[0] * (np.max(x[0]) - np.min(x[0]))
        if right is None:
            right = np.max(x) + xpaddings[0] * (np.max(x[0]) - np.min(x[0]))
        # bottom = None
        # top = None
        plot_file = p.results_directory + subdirectory + plot_filename

        plt.figure(figsize=(p.plot_width, p.plot_height))
        plt.xlabel(x_label)
        plt.ylabel(y_label)
        plt.title(title)
        # plt.legend()
        # plt.grid(True)
        plt.ticklabel_format(useOffset=False, style="plain", axis="x")   # show x-labels as they are
        plt.xlim(left=left, right=right)
        # plt.ylim(bottom=bottom, top=top)
        plt.vlines(o.flux.time_d, o.flux.residuals - o.flux.total_error, o.flux.residuals + o.flux.total_error, colors="xkcd:black", linewidth=1)
        plt.plot(x[0], y[0], marker=markers[0], markersize=markersizes[0], linestyle=linestyles[0], label=data_labels[0], color=colors[0], linewidth=linewidths[0])
        plt.hlines(0, left, right, colors="xkcd:black", linewidth=1)
        plt.savefig(plot_file, dpi=p.plot_dpi)
        plt.close()

    @staticmethod
    def flux_residuals_plot_data(p: CurveSimParameters, plot_filename, o: TotalObservations):
        title = f"Flux Residuals (observed minus computed)"
        x_label = "Datapoints"
        y_label = "Normalized Flux"
        x = [[x for x in range(o.flux.observation_count)]]
        y = [o.flux.residuals]
        data_labels = ["residual"]
        linestyles = [""]
        markers = ["o"]
        markersizes = [3]
        colors = ["xkcd:nice blue"]
        linewidths = [0]
        plot_file = p.results_directory + plot_filename

        plt.figure(figsize=(p.plot_width, p.plot_height))
        plt.xlabel(x_label)
        plt.ylabel(y_label)
        plt.title(title)
        # plt.legend()
        # plt.grid(True)
        plt.ticklabel_format(useOffset=False, style="plain", axis="x")   # show x-labels as they are
        plt.vlines(x[0], o.flux.residuals - o.flux.total_error, o.flux.residuals + o.flux.total_error, colors="xkcd:black", linewidth=1)
        # plt.vlines(o.flux.time_d, o.flux.residuals - o.flux.total_error, o.flux.residuals + o.flux.total_error, colors="xkcd:black", linewidth=1)
        plt.plot(x[0], y[0], marker=markers[0], markersize=markersizes[0], linestyle=linestyles[0], label=data_labels[0], color=colors[0], linewidth=linewidths[0])
        plt.hlines(0, x[0][0], x[0][-1], colors="xkcd:black", linewidth=1)
        plt.savefig(plot_file, dpi=p.plot_dpi)
        plt.close()
