"""Render the AFNI ISC chapter's three figures and save editable 1dPetePlot projects."""

import argparse
import csv
import json
import subprocess
import sys
import tempfile
from collections import defaultdict
from itertools import takewhile
from pathlib import Path

import nibabel as nib
import numpy as np


def table(path):
    """Read an AFNI manifest, ignoring its comment and status records."""
    with path.open() as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith("#")),
                                   delimiter="\t"))


def voxel(path, ras):
    """Sample one on-grid RAS point, retaining the dataset's brick ordering and scaling."""
    img = nib.load(path)
    ijk = nib.affines.apply_affine(np.linalg.inv(img.affine), ras)
    index = np.rint(ijk).astype(int)
    if (not np.allclose(ijk, index, atol=1e-4, rtol=0) or
            np.any(index < 0) or np.any(index >= img.shape[:3])):
        raise ValueError(f"{ras} is not a voxel center in {path}")
    return np.asarray(img.dataobj[tuple(index)]).reshape(-1)


def coefficients(path, ras, names):
    """Select fitted coefficients by AFNI brick label, including when t bricks are interleaved."""
    labels = subprocess.check_output(["3dinfo", "-label", str(path)], text=True).strip().split("|")
    values = voxel(path, ras)
    if len(labels) != len(values) or any(labels.count(name) != 1 for name in names):
        raise ValueError(f"Expected unique coefficient labels {names} in {path}")
    return [float(values[labels.index(name)]) for name in names]


def fingerprint(path):
    """Match the change detector stored for each input in a native project."""
    data = path.read_bytes()
    value = 0xcbf29ce484222325
    for byte in data:
        value = ((value ^ byte) * 0x100000001b3) & 0xffffffffffffffff
    return f"fnv1a64:{len(data)}:{value:016x}"


class Project:
    """Collect fingerprinted table selections and their display settings for one figure."""

    def __init__(self, title, output):
        self.title = title
        self.output = output
        self.panels = []
        self.imports = []
        self.views = []

    def add(self, filename, columns, y, *, x=None, kind="Lines", bounds, title="", xlabel="",
            ylabel="", style=None, options=(), missing="error"):
        selector = ",".join(str(i) for i in y)
        args = ["-infiles", f"{filename}[{selector}]"]
        digest = fingerprint(self.output / filename)
        sources = [{"argument": 1, "fingerprint": digest}]
        if x is not None:
            args.extend(["-xfile", f"{filename}[{x}]"])
            sources.append({"argument": 3, "fingerprint": digest})
        flag = {"Heatmap": "-heat", "Scatter": "-scatter", "Timeline": "-timeline"}.get(kind)
        if flag:
            args.append(flag)
        if kind in ("Lines", "Scatter") and len(y) > 1:
            args.append("-one")
        for flag, limits in zip(("-xaxis", "-yaxis"), bounds):
            args.extend([flag, f"{limits[0]}:{limits[1]}"])
        args.extend(["-missing", missing, *options])
        index = len(self.panels)
        self.imports.append(dict(id=index, origin=dict(arguments=args, sources=sources),
                                 roles=dict(columns=columns, x=x, y=y, kind=kind, missing=missing)))
        self.panels.append(dict(id=index, title=title, xlabel=xlabel, ylabel=ylabel,
                                caption="", style=style or {}))
        self.views.append(dict(x=bounds[0], y=bounds[1]))

    def save(self, name, rows, columns, cells, height, caption, link_x=False, link_y=False):
        grid = dict(rows=rows, columns=columns, cells=cells, link_x_by_column=link_x,
                    link_y_by_row=link_y)
        presentation = dict(title=self.title, subtitle="ISC chapter", caption=caption,
                            columns=len(columns), grid=grid, panels=self.panels)
        state = dict(presentation=presentation, views=self.views, width=1650, height=height,
                     full_plot=True)
        path = self.output / f"isc_{name}.peteplot.json"
        path.write_text(json.dumps(dict(format="1dPetePlot", version=5,
                                        origin=dict(arguments=[], sources=[], imports=self.imports),
                                        state=state), indent=2, allow_nan=False) + "\n")
        return path


def write_table(output, filename, columns, data):
    np.savetxt(output / filename, data, fmt="%.10g", delimiter="\t",
               header="\t".join(columns), comments="")


def span(values, *, include=(), padding=0.1):
    """Pad a common axis range, ignoring unavailable observations."""
    data = np.r_[np.ravel(values), include]
    data = data[np.isfinite(data)]
    if not len(data):
        raise ValueError("No finite observations for axis range")
    lo, hi = data.min(), data.max()
    extra = (hi - lo or 1) * padding
    return [float(lo - extra), float(hi + extra)]


def opening(data, output, people, ras, tr):
    """Display an excerpt in whole-story SD units beside full-length pair correlations."""
    project = Project("Four listeners hear the same excerpt", output)
    samples = np.array([voxel(data / p["InputFile"], ras) for p in people[:4]], dtype=float)
    if len(samples) != 4 or samples.shape[1] < 140 or not np.all(np.isfinite(samples)):
        raise ValueError("Opening figure needs four aligned finite series with at least 140 samples")
    sd = samples.std(axis=1, keepdims=True)
    if np.any(sd == 0):
        raise ValueError("Cannot standardize a constant listener time series")
    scaled = (samples - samples.mean(axis=1, keepdims=True)) / sd
    times = np.arange(60, 140) * tr
    letters = list("ABCD")
    columns = ["seconds", *letters]
    write_table(output, "excerpt.tsv", columns, np.column_stack((times, scaled[:, 60:140].T)))
    ylim = span(scaled[:, 60:140], include=[-3.6, 3.6], padding=0)
    for i, label in enumerate(letters):
        project.add("excerpt.tsv", columns, [i+1], x=0, ylabel=label,
                    xlabel="Time in run 1 (s)" if i == 3 else "",
                    bounds=([times[0], times[-1]], ylim),
                    options=["-colors", "#147d92" if i == 0 else "#293b4b"])
    matrix = np.corrcoef(samples)
    matrix[np.tril_indices(4)] = np.nan
    write_table(output, "four_pairs.tsv", letters, matrix)
    project.add("four_pairs.tsv", letters, list(range(4)), kind="Heatmap", missing="gap",
                bounds=([0, 4], [0, 4]), title="Six whole-story correlations",
                style=dict(axes=dict(matrix=dict(labels=letters, cell_values=True,
                                                 highlight_row=0))))
    cells = [dict(row=i, column=0) for i in range(4)] + [dict(row=0, column=1, rows=4)]
    return project.save("pairs", [1]*4, [1.6, 1], cells, 1090,
                        f"Traces use whole-story SD units. Cells show Pearson r over all "
                        f"{samples.shape[1]:,} samples. Tinted cells share listener A.", link_x=True)


def groups(data, output, people, ras, fits):
    """Show every unordered pair once and keep model estimates separate from observations."""
    project = Project("Whole-story listener pairs", output)
    people = sorted(people, key=lambda p: (p["Group"], p["Subj"]))
    ids = [p["Subj"] for p in people]
    index = {name: i for i, name in enumerate(ids)}
    names = ["high__high", "high__low", "low__low"]
    if len(index) != len(ids) or {p["Group"] for p in people} != {"high", "low"}:
        raise ValueError("Expected unique listeners in high and low groups")
    size = len(ids)
    matrix = np.full((size, size), np.nan)
    values = {key: [] for key in names}
    seen = set()
    for row in table(data / "pairs.tsv"):
        i, j = sorted([index[row["Subj1"]], index[row["Subj2"]]])
        category = people[i]["Group"] + "__" + people[j]["Group"]
        if i == j or (i, j) in seen or row["PairType"] != category:
            raise ValueError(f"Invalid listener pair {row}")
        seen.add((i, j))
        z, = voxel(data / row["InputFile"], ras)
        r = np.tanh(z) if np.isfinite(z) else np.nan
        matrix[i, j] = r
        if np.isfinite(r):
            values[category].append(r)
    write_table(output, "whole_pairs.tsv", ids, matrix)
    nh = sum(p["Group"] == "high" for p in people)
    project.add("whole_pairs.tsv", ids, list(range(size)), kind="Heatmap", missing="gap",
                bounds=([0, size], [0, size]), title="One entry per listener pair",
                xlabel="Listeners by score group", ylabel="Listeners by score group",
                style=dict(axes=dict(matrix=dict(labels=ids, groups=[["High", nh], ["Low", size-nh]],
                                                 colorbar_label="Whole-story Pearson r"))),
                options=["-cbar", "viridis", "-clim", "-0.10:0.35"])
    rng = np.random.default_rng(51)
    rows, ticks = [], []
    for i, name in enumerate(names):
        observations = values[name]
        rows.extend((x, r, np.nan) for x, r in zip(i + rng.uniform(-.21, .21, len(observations)),
                                                    observations))
        rows.append((i, np.nan, np.tanh(fits[i])))
        ticks.append([i, f"{name.replace('__', '–').capitalize()}\n{len(observations)} pairs"])
    columns = ["category", "observed_r", "fitted_r"]
    write_table(output, "pair_groups.tsv", columns, rows)
    project.add("pair_groups.tsv", columns, [1, 2], x=0, kind="Scatter", missing="gap",
                bounds=([-.55, 2.55], span(np.array(rows)[:, 1:], include=[0], padding=.2)),
                title="Observed pairs and fitted means", ylabel="Whole-story Pearson r",
                style=dict(axes=dict(x_ticks=ticks, hlines=[[0, ""]]),
                           series=[dict(marker="circle", label="Observed pair", color="#788e9d"),
                                   dict(marker="diamond", label="3dISC fitted mean", color="#ac4725",
                                        marker_radius=7)]))
    return project.save("groups", [1], [1, 1.15], [dict(row=0, column=i) for i in (0, 1)],
                        830, "Each dot is one pair. Diamonds show the three 3dISC coefficients transformed to Pearson r.")


def run_lengths(data):
    """Read the chapter's full-run requests before sliding-window expansion."""
    with (data / "windows.selection_summary.txt").open() as stream:
        for line in stream:
            if line.startswith("Requested intervals (before window expansion"):
                break
        rows = csv.DictReader(takewhile(str.strip, stream), delimiter="\t")
        lengths = {}
        for row in rows:
            run = int(row["Run"])
            if not run:
                continue
            length = int(row["StopTR"]) + 1
            if int(row["StartTR"]) != 0 or lengths.setdefault(run, length) != length:
                raise ValueError(f"Expected one full-run request per listener in run {run}")
    return lengths


def window_data(data, ras):
    """Join descriptive bricks and fitted contrasts by selection ID and run-relative TRs."""
    schedule = {}
    for row in table(data / "windows.selections.tsv"):
        if row["Role"] != "window":
            continue
        key = row["SelectionID"]
        times = (int(row["Run"]), int(row["StartTR"]), int(row["StopTR"]), float(row["TRSeconds"]))
        if schedule.setdefault(key, times) != times:
            raise ValueError(f"Window timing differs between listeners for {key}")
    bricks = {}
    for row in table(data / "windows.bricks.tsv"):
        if row["Kind"] != "result" or row["Label"] not in ("ISC_high", "ISC_low"):
            continue
        key = (row["SelectionID"], row["Label"])
        index = int(row["Brick"])
        if key in bricks or index < 0:
            raise ValueError(f"Ambiguous or invalid descriptive brick for {key}")
        bricks[key] = (data / row["File"], index)
    bundle = data / "window_models.isc"
    by_run = defaultdict(list)
    seen = set()
    lengths = run_lengths(data)
    trs = {}
    for job in table(bundle / "jobs.tsv"):
        key = job["SelectionID"]
        if key not in schedule:
            continue
        run, a, b, tr = schedule[key]
        if (key in seen or not 0 <= a <= b < lengths[run] or not np.isfinite(tr)
                or tr <= 0 or trs.setdefault(run, tr) != tr):
            raise ValueError(f"Duplicate job or invalid run timing for {key}")
        seen.add(key)
        medians = []
        for label in ["ISC_high", "ISC_low"]:
            path, idx = bricks[key, label]
            medians.append(voxel(path, ras)[idx])
        contrast, = coefficients(bundle / job["FitPrefix"], ras, ["HHminusLL"])
        by_run[run].append([a*tr, (b+1)*tr, (a+b)*tr/2, *medians, contrast])
    if seen != schedule.keys() or not by_run:
        raise ValueError("Incomplete window fits")
    return {run: (lengths[run]*trs[run], np.array(sorted(arr)))
            for run, arr in sorted(by_run.items())}, trs


def windows(output, by_run, whole):
    """Use common y ranges and scale each run's x axis to its full duration."""
    project = Project("Sliding-window ISC by run", output)
    med_range = span(np.concatenate([a[:, 3:5].ravel() for _, a in by_run.values()]), include=[0])
    fit_range = span(np.concatenate([a[:, 5] for _, a in by_run.values()]), include=[0, whole])
    cells, lengths = [], []
    for col, (run, (length, a)) in enumerate(by_run.items()):
        lengths.append(length)
        filename = f"run{run}_windows.tsv"
        columns = ["start_s", "end_s", "center_s", "high_r", "low_r", "HHminusLL_z", "lane"]
        write_table(output, filename, columns, np.column_stack((a, 1-np.arange(len(a)) % 2)))
        tail = float(a[:, 1].max())
        shade = ["-shade", f"{tail}:{length}", "-shade-color", "#89989b"] if tail < length else []
        xlim = [0, length]
        width = a[0, 1] - a[0, 0]
        ticks = [[float(t), f"{t:g}"] for t in np.arange(0, length, width)]
        project.add(filename, columns, [0, 1, 6], kind="Timeline", bounds=(xlim, [-.5, 1.5]),
                    title=f"Run {run} · {len(a)} windows", ylabel=f"Selected {width:g} s", options=[*shade, "-colors", "#90b6bf", "#537987"], style=dict(axes=dict(x_ticks=ticks)))
        project.add(filename, columns, [3, 4], x=2, bounds=(xlim, med_range), ylabel="Median pair r",
                    missing="gap", options=shade, style=dict(legend=col == 0,
                        axes=dict(x_ticks=ticks, hlines=[[0, ""]]), series=[
                            dict(marker="circle", color="#00746e", label="High"),
                            dict(marker="square", dashed=True, color="#ac4725", label="Low")]))
        project.add(filename, columns, [5], x=2, bounds=(xlim, fit_range), missing="gap",
                    xlabel="Time in run (s)", ylabel="HH minus LL (fitted Fisher z)", options=shade,
                    style=dict(axes=dict(x_ticks=ticks, hlines=[[0, ""], [whole, "Whole story"]]),
                               series=[dict(marker="circle", color="#293b4b")]))
        cells.extend(dict(row=r, column=col) for r in range(3))
    return project.save("windows", [.5, 1.25, 1.25], lengths, cells, 1150,
                        "Points mark window centers. Shaded tails follow the last complete window.",
                        link_x=True, link_y=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="completed AFNI chapter isc_demo directory")
    parser.add_argument("output", type=Path, help="directory for tables, projects and PNGs")
    local_build = Path(__file__).resolve().parents[2] / "target" / "release" / "1dPetePlot"
    parser.add_argument("--plotter", default=str(local_build) if local_build.is_file() else "1dPetePlot",
                        help="executable (default: local release build, then PATH)")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    ras = np.loadtxt(args.data / "center.1D").reshape(3)
    people = table(args.data / "subjects.tsv")
    fits = coefficients(args.data / "groups.nii", ras, ["HH", "HL", "LL", "HHminusLL"])
    by_run, trs = window_data(args.data, ras)
    if not np.all(np.isfinite(fits)):
        raise ValueError("The whole-story coefficients must be finite at the chapter voxel")
    # Finish reading the source data and rendering all projects before replacing earlier exports.
    with tempfile.TemporaryDirectory(dir=args.output) as staging:
        staged = Path(staging)
        projects = [opening(args.data, staged, people, ras, trs[1]),
                    groups(args.data, staged, people, ras, fits), windows(staged, by_run, fits[3])]
        for project in projects:
            png = project.with_suffix("").with_suffix(".png")
            render = subprocess.run([args.plotter, "-recipe", str(project), "-prefix", str(png)],
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if render.returncode:
                print(render.stdout, file=sys.stderr)
                render.check_returncode()
        for path in sorted(staged.iterdir(), key=lambda p: p in projects):
            path.replace(args.output / path.name)
        for project in projects:
            print(args.output / project.with_suffix("").with_suffix(".png").name)
            print(args.output / project.name)


if __name__ == "__main__":
    main()
