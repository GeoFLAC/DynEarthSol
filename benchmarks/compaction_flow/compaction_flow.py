#!/usr/bin/env python3
"""Compaction flow against exact solutions: the compaction length, and planar and round solitary waves.

length: on a closed base the solid of a column sinks into its fluid, slower the nearer it is to the base. The deficit
    falls off over the compaction length, which a fit to the velocity gives. Two laws of the compaction viscosity.
wave: a planar wave of porosity keeps its shape and rises at a constant speed, faster the higher it is. Three
    porosities of the background.
round: the same for one wave that is a circle in 2D and a sphere in 3D. With --fast the model is a half of it in 2D and
    a quarter in 3D, and the figures label the part that they mirror.
mesh: a half of the round wave in 2D on seven meshes. It runs only if --only asks for it.

compaction_reference.py holds the exact solutions and names their papers.

Each draws a figure of the model and of its values against the exact ones: compaction_length.png, planar_wave.png, and
round_wave.png with round_wave_fields.png, and round_wave_mesh.png. Runs in 2D and in 3D with the same OUT share them.

Usage: compaction_flow.py EXECUTABLE OUT [--ndims 2|3] [--only length|wave|round|mesh|figures] [--rows N] [--jobs N]
       [--fast]
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import partial
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import curve_fit, minimize_scalar
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / 'tests' / 'functional')]
from Dynearthsol import Dynearthsol
from check_compaction_mechanics import (LAGS, WAVE_RISE, WAVE_START, column, run_from_porosity, run_wave,
                                        sinking_column)
from check_compaction_transport import State
from compaction_reference import Rock, RoundWave, Wave
from des_test_utils import run_des

POROSITIES = (0.01, 0.02, 0.05, 0.1, 0.2, 0.3)
# The ratio and the exponent of the compaction viscosity.
LAWS = {'constant ζ': (2., 0.), 'ζ ~ 1/porosity': (0.1, 1.)}
WAVES = {0.01: (2, 3, 4, 6, 8), 0.03: (2, 3, 4, 6, 8), 0.05: (2, 3, 4, 5, 6)}     # background: peaks over it
SHOWN_LENGTH, SHOWN_WAVE = ('constant ζ', 0.05), (0.03, 3)      # the runs that the figures show
RISE = 12                                       # in compaction lengths, of the waves that the figures show
# The round wave: background and peak over it; in compaction lengths, the distance of the side walls from its axis, the
# height of the model and the center of the wave at the start; the number of frames on its way. The wave adds 1 % to the
# background at the base at the start, and 0.2 % at the side walls and at the top at the end.
ROUND, WIDTH, HEIGHT, START, FRAMES = (0.002, 3.), 16, 42, -28, 4
PEAK_AT_SPEED_4 = {2: 1.70618, 3: 1.97488}      # over the background, by Simpson and Spiegelman (2011)
MESHES = (1, 1.5, 2, 3, 4, 6, 8)                # compaction length over mesh.resolution
# The same of the other runs, unless --rows gives it.
ROWS = {'length': {2: 6, 3: 6}, 'wave': {2: 4, 3: 4}, 'round': {2: 4, 3: 1.5}}
LIMITS = {2: 0.02, 3: 0.03}                                                         # of the relative error


def measure_length(exe, out, name, rock, porosity, rows):
    """The compaction length over the exact one, once the pressures have settled, before the porosity changes."""
    length = rock.compaction_length(porosity)
    # It barely deforms. A remesh, for an element that is poor from the start, would only add frames.
    changes = [('mesh', 'quality_check_step_interval', 1000000000)]
    if rock.ndims == 3:
        # 2.5 elements across: with 2, TetGen left an element of zero volume in 3 of these 12 columns on x86.
        changes += [('mesh', side, 2.5 * length / rows) for side in ('xlength', 'ylength')]
    run_des(exe, out, name, sinking_column(rock, name, porosity, 12, rows, 2, 500, changes), timeout=1800)
    des = Dynearthsol(str(out / name))
    measured = []
    for frame in (1, 2):
        height = des.read_field(frame, 'coordinate')[:, -1]
        sinking = -des.read_field(frame, 'velocity')[:, rock.ndims - 1] / rock.free_flux(porosity)
        (scale, speed), _ = curve_fit(lambda z, scale, speed: speed * (1 - np.exp(-z / scale)),
                                      (height - height.min()) / length, sinking, (1., 1.))
        measured.append(scale)
    change = np.abs(des.read_field(2, 'porosity') / porosity - 1).max()
    print(f'{name}: compaction length {length:.4g} m, measured {scale:.4f} of it; far from the base the solid sinks at '
          f'{speed:.4f} of the exact speed; the porosity changes by {change:.2g}', flush=True)
    assert abs(measured[0] - scale) < 0.01, 'The column has not settled'
    return scale


def length_name(law, porosity):
    return f'length{LAWS[law][1]:g}_{100 * porosity:g}'


def wave_name(background, peak):
    return f'wave{100 * background:g}_{peak:g}'


def check_length(exe, out, ndims, rows, jobs):
    cases = [(law, porosity) for law in LAWS for porosity in POROSITIES]
    with ThreadPoolExecutor(jobs) as pool:
        return list(pool.map(lambda case: measure_length(
            exe, out, f'{ndims}d_{length_name(*case)}', Rock(ndims, 0.05, 5., *LAWS[case[0]]), case[1], rows), cases))


def check_wave(exe, out, ndims, rows, jobs):
    def measure(case):
        # The exact wave has no inertia and an incompressible fluid.
        rise = RISE if case == SHOWN_WAVE else WAVE_RISE
        speed, _, _, log = run_wave(exe, out, f'{ndims}d_{wave_name(*case)}', Wave(ndims, *case), rows,
                                    [('mat', 'fluid_bulk_modulus', 1e9)], crossings=60 * rise, timeout=3600, rise=rise)
        assert LAGS not in log
        return speed

    cases = [(background, peak) for background, peaks in WAVES.items() for peak in peaks]
    with ThreadPoolExecutor(jobs) as pool:
        return list(pool.map(measure, cases))


def run_round(exe, out, name, ndims, rows, threads, fast):
    """Returns the number of elements, the speed over the exact one, and by how much the shape and the peak are off at
    the end, over the background."""
    wave = RoundWave(ndims, *ROUND)
    axis = 0 if fast else WIDTH * wave.length       # x and y of the center of the wave
    width = axis + WIDTH * wave.length

    def config(name, restart):
        return column(wave, name, wave.background, HEIGHT * wave.length, wave.length / rows,
                      RISE * wave.length / wave.speed, FRAMES, 90, [
                          ('mesh', 'xlength', width), ('mesh', 'ylength', width), ('mat', 'fluid_bulk_modulus', 1e9),
                          ('bc', 'hbc_z0', 3), ('bc', 'hbc_val_z0', -wave.flux), *restart])

    def distance(x, center):
        return np.hypot(np.linalg.norm(x[:, :-1] - axis, axis=1), x[:, -1] - center)

    log = run_from_porosity(exe, out, name, config, lambda x: wave.porosity(distance(x, START * wave.length)),
                            timeout=7200, threads=threads)
    assert LAGS not in log
    des, centers, times = Dynearthsol(str(out / name)), [], []
    for frame in range(2, 2 + FRAMES):
        state = State(out, name, frame)
        x = des.read_field(frame, 'coordinate')[des.read_field(frame, 'connectivity')].mean(axis=1)
        misfit = lambda center: np.average((state.porosity - wave.porosity(distance(x, center)))**2,
                                           weights=state.volume * (distance(x, center) < 10 * wave.length))
        expected = START * wave.length + wave.speed * state.time
        centers.append(minimize_scalar(misfit, bounds=(expected - wave.length, expected + wave.length),
                                       method='bounded').x)
        times.append(state.time)
    # It starts from rest, so the first interval does not count.
    speed = (centers[-1] - centers[0]) / (times[-1] - times[0]) / wave.speed
    shape = np.sqrt(misfit(centers[-1])) / wave.background
    peak = state.porosity.max() / wave.background - wave.amplitude
    print(f'{name}, {len(x)} elements: speed {speed:.4f} of the exact one, shape off by {shape:.4f} and peak by '
          f'{peak:.3f} of the background', flush=True)
    return len(x), speed, shape, peak


def check_round(exe, out, ndims, rows, threads, fast):
    published = RoundWave(ndims, ROUND[0], PEAK_AT_SPEED_4[ndims])
    assert abs(published.speed * published.background / published.flux - 4) < 1e-4
    return [run_round(exe, out, f'{ndims}d_round', ndims, rows, threads, fast)[1]]


def check_mesh(exe, out, ndims, rows, threads):
    assert ndims == 2, 'The mesh study is for 2D'
    return [run_round(exe, out, f'{ndims}d_mesh{rows:g}', ndims, rows, threads, fast=True) for rows in MESHES]


# The same in every figure. A black line is the theory, a mark DES, and the color of a mark is the case: BLUE is the one
# that is also shown as a model. Maps: porosity in blue, a flow in green, a field with a sign in violet and orange.
INK, GRID, BLUE, ORANGE, GREEN = '#222222', '#e8e8e8', '#257de0', '#f47230', '#00b894'
MARKS = {2: dict(marker='o', ms=4, mew=0), 3: dict(marker='s', ms=4.6, mew=0.9, mfc='none')}
DASHES = {2: '-', 3: (0, (4, 1.6))}
POROSITY = ('#f7fafe', '#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e')
FLOW = ('#f6fbf9', '#c3ebdf', '#84d3bd', '#3fb497', '#128f74', '#056b56', '#04483b')
SIGNED = ('#4b2fb3', '#8d7be0', '#cbc3f1', '#f5f4f2', '#fbc7a5', '#f08a4b', '#b34a10')


def pyplot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'], 'font.size': 8,
        'mathtext.fontset': 'custom', 'mathtext.rm': 'sans', 'mathtext.it': 'sans:italic', 'mathtext.bf': 'sans:bold',
        'axes.titlesize': 8, 'axes.titlelocation': 'left', 'axes.titlepad': 4, 'axes.linewidth': 0.6,
        'axes.edgecolor': INK, 'axes.labelcolor': INK, 'text.color': INK, 'axes.spines.top': False,
        'axes.spines.right': False, 'axes.axisbelow': True, 'grid.color': GRID, 'grid.linewidth': 0.6,
        'xtick.color': INK, 'ytick.color': INK, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
        'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'legend.frameon': False, 'lines.linewidth': 1,
        'pdf.fonttype': 42, 'savefig.dpi': 300, 'figure.constrained_layout.use': True})
    return plt


class Section:
    """A frame on the vertical plane y = 0. Lengths are over LENGTH, heights above the z of DATUM lengths, and x and y
    from the axis of the model. That is its edge, or in a whole round wave the line x = y = AXIS lengths."""
    def __init__(self, out, name, frame, ndims, length, datum, axis=0):
        self.des, self.frame, self.ndims = Dynearthsol(str(out / f'{ndims}d_{name}')), frame, ndims
        self.time = self.des.meta(frame)['time']
        self.nodes, self.conn = self.read('coordinate') / length, self.read('connectivity')
        self.whole = axis > 0 and self.nodes[:, 0].max() > 1.5 * axis
        if self.whole: self.nodes[:, :-1] -= axis
        self.nodes[:, -1] -= datum
        corners = self.nodes[self.conn]
        self.centroids = corners.mean(axis=1)
        # The elements that the axis passes or touches, for the profiles.
        across = corners[:, :, :-1]
        self.at_axis = ((across.min(axis=1) < 1e-6) & (across.max(axis=1) > -1e-6)).all(axis=1)
        self.elements, self.polygons = np.arange(len(self.conn)), corners
        if ndims == 3:
            # Just inside, as a side of the model can be on the plane.
            corners = corners - np.array([0, 1e-3, 0])
            self.elements = np.flatnonzero((corners[:, :, 1].min(axis=1) < 0) & (corners[:, :, 1].max(axis=1) > 0))
            self.polygons = [self.cut(tetrahedron) for tetrahedron in corners[self.elements]]

    @staticmethod
    def cut(tetrahedron):
        """The polygon in which the plane y = 0 cuts it, in x and z."""
        y = tetrahedron[:, 1]
        points = np.array([(y[i] * tetrahedron[j] - y[j] * tetrahedron[i]) / (y[i] - y[j])
                           for i in range(4) for j in range(i) if y[i] * y[j] < 0])[:, ::2]
        return points[np.argsort(np.arctan2(*(points - points.mean(axis=0)).T))]

    def read(self, field):
        return self.des.read_field(self.frame, field)

    def draw(self, ax, values, colors, low, high, mirrored=False):
        from matplotlib.collections import PolyCollection
        from matplotlib.colors import LinearSegmentedColormap
        for side in (1, -1) if mirrored else (1,):
            image = ax.add_collection(PolyCollection(
                [polygon * (side, 1) for polygon in self.polygons], array=values[self.elements], clim=(low, high),
                cmap=LinearSegmentedColormap.from_list('', colors), edgecolors='none', antialiased=False,
                rasterized=True))
        if mirrored:
            ax.axvline(0, color=INK, lw=0.5, ls=(0, (2, 2)))
            ax.text(ax.get_xlim()[0] + 0.5, ax.get_ylim()[0] + 0.7, 'mirror image', fontsize=6.5)
        return image

    def arrows(self, ax, vectors, longest, key=None):
        """A vector field on nodes or elements as arrows, also on the mirrored side if the model is not whole. Nothing
        is interpolated: each has the value of one node or element, those nearest to the points of an even grid. An
        arrow for LONGEST is 2.6 long. key: the value and the name of an arrow above the map."""
        points = self.centroids if len(vectors) == len(self.conn) else self.nodes
        side, (low, high) = ax.get_xlim()[1], ax.get_ylim()
        x = np.arange(1.2, side, 2.4)
        if self.whole: x = np.concatenate((-x[::-1], x))
        x, z = (values.ravel() for values in np.meshgrid(x, np.arange(low + 1.5, high, 2.8)))
        shown = np.unique(cKDTree(points).query(np.stack((x, z) if self.ndims == 2 else (x, 0 * x, z), axis=1))[1])
        for mirror in (1,) if self.whole else (1, -1):
            arrows = ax.quiver(mirror * points[shown, 0], points[shown, -1], mirror * vectors[shown, 0],
                               vectors[shown, -1], angles='xy', scale_units='xy', scale=longest / 2.6, width=0.01,
                               headwidth=3.4, headlength=3.6, headaxislength=3.2, minlength=0.5, pivot='mid',
                               color=INK, edgecolor='white', linewidth=0.25)
        if key: ax.quiverkey(arrows, 0.93, 1.045, *key, labelpos='W', labelsep=0.04, coordinates='axes')

    def profile(self, ax, values, color=BLUE, marks=32):
        """Of the elements at the axis, or of so many of them that about MARKS are drawn."""
        height, shown = self.centroids[:, -1], np.flatnonzero(self.at_axis)
        shown = shown[np.argsort(height[shown])][::max(1, len(shown) // marks)]
        ax.plot(values[shown], height[shown], color=color, ls='', **MARKS[self.ndims])


def new_figure(plt, height, dimensions):
    """A figure as wide as a page, with the legend that all of them share at its top. Returns the part below."""
    figure = plt.figure(figsize=(7.2, height))
    strip, body = figure.subfigures(2, 1, height_ratios=(0.2, height - 0.2))
    handles = []
    for ndims in dimensions:
        handles += [plt.Line2D([], [], color=INK, ls='', label=f'DES {ndims}D', **MARKS[ndims]),
                    plt.Line2D([], [], color=INK, ls=DASHES[ndims], label=f'theory {ndims}D')]
    strip.legend(handles=handles, loc='center', ncols=len(handles), handlelength=2.4, columnspacing=2.2)
    return figure, body


def name_panels(axes, titles=()):
    """A letter for each panel, and its title."""
    for ax, letter, title in zip(axes, 'abcdefgh', (*titles, *[''] * len(axes))):
        ax.set_title(rf'$\bf{{{letter}}}$  {title}')


def color_bar(figure, image, axes, label, ticks=None, **look):
    bar = figure.colorbar(image, ax=axes, location='bottom', label=label, ticks=ticks, **{'aspect': 30, **look})
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2)


def save(figure, path):
    for kind in ('.png', '.pdf'): figure.savefig(path.with_suffix(kind))
    print('wrote', path)


def columns_and_values(plt, dimensions, strips, limits):
    """Left the axes of columns, drawn wider than they are, and of a profile along them. Right values over the porosity
    and how far they are off."""
    figure, body = new_figure(plt, 3.6, dimensions)
    left, right = body.subfigures(1, 2, width_ratios=(1 + 0.16 * strips, 1.45))
    axes = left.subplots(1, strips + 1, sharey=True, width_ratios=(*[0.16] * strips, 1))
    top, bottom = right.subplots(2, 1, sharex=True, height_ratios=(3, 1))
    for ax in axes[:-1]: ax.set_xticks([])
    for ax in (axes[-1], top, bottom): ax.grid()
    axes[0].set(ylim=limits, ylabel=r'height $z/\delta$')
    bottom.axhline(0, color=INK, lw=0.8)
    bottom.set(ylim=(-2.5, 2.5), yticks=(-2, 0, 2), ylabel='error (%)')
    return figure, left, axes, top, bottom


def plot_values(top, bottom, series, results):
    """series: [(color, porosities, porosities of the line, exact values(ndims, porosities))]. results: {ndims: measured
    over exact values, in this order}"""
    for ndims, measured in results.items():
        ratios = iter(measured)
        for color, porosity, line, exact in series:
            ratio = np.array([next(ratios) for _ in porosity])
            top.plot(100 * line, exact(ndims, line), color=INK, lw=0.8, ls=DASHES[ndims], zorder=1)
            for ax, value in ((top, exact(ndims, np.array(porosity)) * ratio), (bottom, 100 * (ratio - 1))):
                ax.plot(100 * np.array(porosity), value, color=color, ls='', **MARKS[ndims])


def plot_length(out, results):
    plt = pyplot()
    law, porosity = SHOWN_LENGTH
    figure, left, (*strips, profile), top, bottom = columns_and_values(plt, results, len(results), (0, 12))
    height = np.linspace(0, 12, 200)
    for ax, ndims in zip(strips, results):
        rock = Rock(ndims, 0.05, 5., *LAWS[law])
        section = Section(out, length_name(law, porosity), 2, ndims, rock.compaction_length(porosity), -12)
        velocity = section.read('velocity')[section.conn, ndims - 1].mean(axis=1) / rock.free_flux(porosity)
        image = section.draw(ax, velocity, SIGNED[:4], -1, 0)
        ax.set_xlim(0, section.nodes[:, 0].max())
        section.profile(profile, velocity)
        profile.plot(np.exp(-height) - 1, height, color=INK, lw=0.8, ls=DASHES[ndims], zorder=1)
    name_panels((*strips, profile), [f'{ndims}D' for ndims in results])
    profile.set(xlabel=r'solid velocity $v_z/q_0$', xticks=(-1, -0.5, 0))
    color_bar(left, image, strips, r'$v_z/q_0$', (-1, 0), aspect=12)
    colors = dict(zip(LAWS, (BLUE, ORANGE)))
    plot_values(top, bottom, [
        (colors[label], POROSITIES, np.geomspace(POROSITIES[0], POROSITIES[-1], 100),
         lambda ndims, phi, law=law: Rock(ndims, 0.05, 5., *law).compaction_length(phi) / 5)
        for label, law in LAWS.items()], results)
    top.set(xscale='log', yscale='log', ylabel=r'compaction length $\delta/\delta_{5\,\%}$')
    top.set_xticks(100 * np.array(POROSITIES), [f'{100 * p:g}' for p in POROSITIES])
    top.yaxis.set_major_formatter('{x:g}')
    top.minorticks_off()
    top.text(2.3, 0.2, r'constant $\zeta$')
    top.text(1, 0.36, r'$\zeta \propto 1/\phi$')
    letters = 'abcdefgh'[len(results) + 1:]
    for ax, letter in zip((top, bottom), letters): ax.set_title(rf'$\bf{{{letter}}}$')
    bottom.set_xlabel(r'porosity $\phi$ (%)')
    save(figure, out / 'compaction_length.png')


def plot_wave(out, results):
    plt = pyplot()
    background, peak = SHOWN_WAVE
    figure, left, (*strips, profile), top, bottom = columns_and_values(plt, results, 3 * len(results), (-12, 24))
    axes, height = iter(strips), np.linspace(-12, 24, 500)
    for ndims in results:
        wave = Wave(ndims, background, peak)
        for frame in (1, 1 + RISE // 2, 1 + RISE):
            section = Section(out, wave_name(background, peak), frame, ndims, wave.length, WAVE_START)
            porosity, risen = section.read('porosity') / background, wave.speed * section.time / wave.length
            ax = next(axes)
            image = section.draw(ax, porosity, POROSITY, 1, peak)
            ax.set_xlim(0, section.nodes[:, 0].max())
            ax.set_xlabel(f'{risen:.0f}')
            if frame == 1:
                # A text, as a title wider than its axes would push the next ones away.
                title = rf'$\bf{{{"ab"[ndims != min(results)]}}}$  {ndims}D, risen by ($\delta$)'
                ax.annotate(title, (0, 1), (0, 4), xycoords='axes fraction', textcoords='offset points',
                            annotation_clip=False).set_in_layout(False)
            section.profile(profile, porosity)
            profile.plot(wave.porosity((height - risen) * wave.length) / background, height, color=INK, lw=0.8,
                         ls=DASHES[ndims], zorder=1)
            if ndims == max(results): profile.text(peak + 0.14, risen, rf'${risen:.0f}\,\delta$', va='center')
    profile.set(xlabel=r'porosity $\phi/\phi_0$', xlim=(0.85, peak + 0.65), xticks=(1, 2, 3))
    color_bar(left, image, strips, r'porosity $\phi/\phi_0$', (1, 2, 3))
    colors = {0.01: ORANGE, 0.03: BLUE, 0.05: GREEN}
    plot_values(top, bottom, [
        (colors[background], background * np.array(peaks), background * np.linspace(1.05, max(peaks) + 0.3, 50),
         lambda ndims, phi, background=background: relative_speed(ndims, background, phi / background))
        for background, peaks in WAVES.items()], results)
    for x, y, text in ((9.3, 11.4, r'$\phi_0$ = 1 %'), (24.6, 10.5, '3 %'), (30.8, 8, '5 %')): top.text(x, y, text)
    top.set(ylim=(2, 13), xlim=(0, 34), ylabel=r'wave speed $c/w_0$')
    for ax, letter in zip((profile, top, bottom), 'cde' if len(results) == 2 else 'bcd'):
        ax.set_title(rf'$\bf{{{letter}}}$')
    bottom.set_xlabel(r'peak porosity (%)')
    save(figure, out / 'planar_wave.png')


def relative_speed(ndims, background, peaks):
    """Of planar waves, over the speed of the fluid in the background."""
    waves = [Wave(ndims, background, peak) for peak in peaks]
    return np.array([wave.speed * background / wave.flux for wave in waves])


def plot_round(out, results):
    plt = pyplot()
    low, high, side = -11, 23, 12       # what the maps show, in compaction lengths from the start of the wave
    height = np.linspace(low, high, 500)
    waves = {ndims: RoundWave(ndims, *ROUND) for ndims in results}
    sections = {ndims: [Section(out, 'round', frame, ndims, wave.length, START, WIDTH)
                        for frame in (1, 1 + FRAMES // 2, 1 + FRAMES)] for ndims, wave in waves.items()}

    def risen(ndims, section):
        return waves[ndims].speed * section.time / waves[ndims].length

    def start(titles, profile_label):
        figure, body = new_figure(plt, 0.8 + 2.45 * len(waves), waves)
        axes = body.subplots(len(waves), 4, sharey=True, squeeze=False)
        for row, ndims in zip(axes, waves):
            row[0].set_ylabel(f'{ndims}D' + '\n' + r'height $z/\delta$')
            for ax in row[:3]: ax.set(aspect='equal', xlim=(-side, side), ylim=(low, high), xticks=(-10, 0, 10))
            row[3].grid()
            row[3].set_box_aspect((high - low) / (2 * side))        # as high as the maps
        name_panels(axes.flat, titles)
        for ax in axes[-1, :3]: ax.set_xlabel(r'$x/\delta$')
        axes[-1, 3].set_xlabel(profile_label)
        return figure, body, axes

    first = next(iter(waves))
    figure, body, axes = start([rf'risen by ${risen(first, section):.0f}\,\delta$' for section in sections[first]] +
                               ['along the axis'], r'porosity $\phi/\phi_0$')
    for row, (ndims, wave) in zip(axes, waves.items()):
        for ax, section in zip(row, sections[ndims]):
            porosity, center = section.read('porosity') / wave.background, risen(ndims, section)
            image = section.draw(ax, porosity, POROSITY, 1, wave.amplitude, mirrored=not section.whole)
            section.profile(row[3], porosity)
            exact = wave.porosity(np.abs(height - center) * wave.length) / wave.background
            row[3].plot(exact, height, color=INK, lw=0.8, ls=DASHES[ndims], zorder=1)
            row[3].text(wave.amplitude + 0.14, center, rf'${center:.0f}\,\delta$', va='center')
        row[3].set(xlim=(0.85, wave.amplitude + 0.75), xticks=(1, 2, 3))
    color_bar(body, image, axes[:, :3], r'porosity $\phi/\phi_0$', (1, 2, 3), shrink=0.4)
    save(figure, out / 'round_wave.png')

    figure, body, axes = start(('fluid overpressure', 'fluid flow', 'solid velocity', 'along the axis'),
                               r'overpressure $(p_f - P_t)/\Delta\rho g\delta$')
    for row, (ndims, wave) in zip(axes, waves.items()):
        section = sections[ndims][1]
        porosity, fluid, stress = (section.read(field) for field in ('porosity', 'fluid pressure', 'stress'))
        mixture = porosity * fluid - (1 - porosity) * stress[:, :ndims].mean(axis=1)
        overpressure = (fluid - mixture) / (wave.excess * wave.length)
        flux, velocity = section.read('darcy flux'), section.read('velocity')
        flow, solid = flux[:, ndims - 1] / wave.flux, velocity[section.conn, ndims - 1].mean(axis=1) / wave.flux
        images = [section.draw(ax, values, *colors, mirrored=not section.whole) for ax, values, colors in zip(
            row, (overpressure, flow, solid), ((SIGNED, -1.2, 1.2), (FLOW, 1, 17), (SIGNED, -7, 7)))]
        section.arrows(row[1], flux / wave.flux, 17, (10, r'10 $q_0$') if ndims == first else None)
        section.arrows(row[2], velocity / wave.flux, 7, (5, r'5 $q_0$') if ndims == first else None)
        section.profile(row[3], overpressure)
        above = (height - risen(ndims, section)) * wave.length
        exact = wave.overpressure(np.abs(above), above) / (wave.excess * wave.length)
        row[3].plot(exact, height, color=INK, lw=0.8, ls=DASHES[ndims], zorder=1)
        row[3].set(xlim=(-1.3, 1.3), xticks=(-1, 0, 1))
    for column_axes, image, label, ticks in zip(
            axes.T, images, (r'$(p_f - P_t)/\Delta\rho g\delta$', r'$q_z/q_0$', r'$v_z/q_0$'),
            ((-1, 0, 1), (1, 9, 17), (-7, 0, 7))):
        color_bar(body, image, column_axes, label, ticks, shrink=0.8, aspect=18)
    save(figure, out / 'round_wave_fields.png')


def plot_mesh(out, results):
    """results: {2: [(elements, speed over the exact one, shape and peak off by), ...]}, in the order of MESHES"""
    plt = pyplot()
    wave, (low, high) = RoundWave(2, *ROUND), (0, 23)
    elements, speed, shape, _ = np.array(results[2]).T
    colors = dict(zip(MESHES, ('#a9cff8', '#8dbef4', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e')))
    figure, body = new_figure(plt, 3, (2,))
    left, right = body.subfigures(1, 2, width_ratios=(2.6, 1))
    axes = left.subplots(1, 5, sharey=True, width_ratios=(1, 1, 1, 1, 1.3))
    *maps, profile = axes
    shown = (1, 2, 4, 8)
    for ax, rows in zip(maps, shown):
        section = Section(out, f'mesh{rows:g}', 1 + FRAMES, 2, wave.length, START)
        porosity = section.read('porosity') / wave.background
        image = section.draw(ax, porosity, POROSITY, 1, wave.amplitude)
        ax.set(aspect='equal', xlim=(0, 10), ylim=(low, high), xticks=(0, 5, 10), xlabel=r'$x/\delta$')
        ax.text(5, 0.5, f'{elements[MESHES.index(rows)]:,.0f} elements', ha='center', fontsize=6.5)
        section.profile(profile, porosity, colors[rows])
    name_panels(axes, [rf'$\delta/h$ = {rows:g}' for rows in shown])
    height, risen = np.linspace(low, high, 400), wave.speed * section.time / wave.length
    profile.plot(wave.porosity(np.abs(height - risen) * wave.length) / wave.background, height, color=INK, lw=0.8,
                 zorder=1)
    profile.set(xlabel=r'porosity $\phi/\phi_0$', xticks=(1, 2, 3))
    profile.set_box_aspect((high - low) / 13)
    profile.grid()
    profile.legend(handles=[plt.Line2D([], [], color=colors[rows], ls='', label=f'{rows:g}', **MARKS[2])
                            for rows in shown], loc='center left', title=r'$\delta/h$', handletextpad=0.1)
    for ax in axes: ax.set_anchor('S')
    maps[0].set_ylabel(r'height $z/\delta$')
    color_bar(left, image, maps, r'porosity $\phi/\phi_0$', (1, 2, 3), shrink=0.5)

    top, bottom = right.subplots(2, 1, sharex=True)
    for ax, values, letter in ((top, 100 * (speed - 1), 'f'), (bottom, 100 * shape, 'g')):
        ax.plot(MESHES, values, color='#999999', lw=0.8, zorder=1)
        for rows, value in zip(MESHES, values): ax.plot(rows, value, color=colors[rows], ls='', **MARKS[2])
        ax.grid()
        ax.set_title(rf'$\bf{{{letter}}}$')
    top.axhline(0, color=INK, lw=0.8)
    top.set(ylabel='speed error (%)', xscale='log')
    bottom.set(ylim=(0, None), ylabel=r'shape error (% of $\phi_0$)', xlabel=r'$\delta/h$')
    bottom.set_xticks(MESHES, [f'{rows:g}' for rows in MESHES])
    bottom.minorticks_off()
    save(figure, out / 'round_wave_mesh.png')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('executable', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--ndims', type=int, choices=(2, 3), default=2)
    parser.add_argument('--only', choices=(*ROWS, 'mesh', 'figures'), help='figures: from the runs that OUT holds')
    parser.add_argument('--rows', type=float, help='compaction length over mesh.resolution')
    parser.add_argument('--jobs', type=int, default=4, help='threads: runs at a time, or those of the round wave')
    parser.add_argument('--fast', action='store_true', help='a half (2D) or a quarter (3D) of the round wave')
    args = parser.parse_args()
    exe, out, ndims = args.executable.resolve(), args.output.resolve(), args.ndims
    out.mkdir(parents=True, exist_ok=True)
    saved = out / 'results.json'
    checks = {'length': check_length, 'wave': check_wave, 'round': partial(check_round, fast=args.fast)}
    if args.only == 'mesh': checks = {'mesh': check_mesh}
    for name, check in checks.items():
        if args.only in (None, name):
            measured = check(exe, out, ndims, args.rows or ROWS.get(name, {}).get(ndims), args.jobs)
            # Read now, as a run of the other dimension can have written in the meantime.
            results = json.loads(saved.read_text()) if saved.exists() else {}
            results.setdefault(str(ndims), {})[name] = measured
            saved.write_text(json.dumps(results))
            if name != 'mesh':
                worst = max(abs(ratio - 1) for ratio in measured)
                print(f'{name}: at most {100 * worst:.2f} % off', flush=True)
                assert worst < LIMITS[ndims]
    results = {int(key): value for key, value in sorted(json.loads(saved.read_text()).items())}
    for name, plot in {'length': plot_length, 'wave': plot_wave, 'round': plot_round, 'mesh': plot_mesh}.items():
        done = {ndims: result[name] for ndims, result in results.items() if name in result}
        if done: plot(out, done)
    print('PASS')


if __name__ == '__main__':
    main()
