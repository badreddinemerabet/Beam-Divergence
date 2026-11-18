"""Illustrate ground pointing and the support for an airborne optical relay."""

from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, Polygon


OUT = Path(__file__).resolve().parents[1] / 'ground-to-leo-relay-layout'
INK = '#183444'
SLATE = '#47616f'
TEAL = '#176c66'
STEEL = '#36586b'
LIGHT = '#cce9e7'
PANEL = '#f6fafb'
EDGE = '#dce7ec'
AMBER = '#b65419'
GLOW = '#f7d6a7'
LAND = '#e2eee5'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none'})
fig = plt.figure(figsize=(14.2, 7.35), facecolor='white')
ax = fig.add_axes((0, 0, 1, 1))
ax.set(xlim=(0, 1420), ylim=(735, 0), aspect='equal')
ax.axis('off')


def text(x, y, message, size, color=INK, bold=False, align='left'):
    ax.text(x, y, message, size=size, ha=align, va='center', color=color,
            fontweight='bold' if bold else 'normal', zorder=12, linespacing=1.34)


def box(x, y, width, height, fill, radius=5, outline='none', layer=4):
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=f'round,pad=0,rounding_size={radius}',
                               facecolor=fill, edgecolor=outline, linewidth=1.1, zorder=layer))


def line(points, color, width=1.1, layer=3):
    across, down = zip(*points)
    ax.plot(across, down, color=color, linewidth=width, solid_capstyle='round', zorder=layer)


def dot(x, y, radius, fill, outline='none', layer=7):
    ax.add_patch(Circle((x, y), radius, facecolor=fill, edgecolor=outline, linewidth=1.2, zorder=layer))


def arrow(start, end, color, width, style='-|>'):
    ax.add_patch(FancyArrowPatch(start, end, color=color, linewidth=width, arrowstyle=style,
                                 mutation_scale=13, shrinkA=0, shrinkB=0, zorder=5))


def optical_path(start, end):
    line((start, end), GLOW, 5.6, 2)
    start = np.asarray(start)
    step = np.asarray(end) - start
    arrow(start + .12 * step, start + .85 * step, AMBER, 1.5)


def satellite(x, y):
    for solar_x in (x - 68, x + 21):
        box(solar_x, y - 7, 47, 18, '#275a7a', radius=2, layer=5)
        line(((solar_x + 3, y + 2), (solar_x + 44, y + 2)), '#83a9bd', .6, 6)
        for panel_x in (solar_x + 12, solar_x + 24, solar_x + 35):
            line(((panel_x, y - 7), (panel_x, y + 11)), '#83a9bd', .6, 6)
    box(x - 20, y - 17, 40, 40, STEEL, radius=6, layer=6)
    box(x - 13, y - 10, 26, 25, '#728c9b', radius=4, layer=7)
    box(x - 8, y + 18, 16, 9, LIGHT, radius=2, outline=TEAL, layer=8)


def telescope(x, y, toward):
    box(x - 41, y + 31, 82, 14, '#b7c9cb', radius=3, layer=5)
    box(x - 14, y + 5, 28, 28, STEEL, radius=4, layer=6)
    pivot = np.array([x, y])
    upstream = np.asarray(toward) - pivot
    upstream = upstream / np.linalg.norm(upstream)
    across = np.array([-upstream[1], upstream[0]])
    corners = [pivot - back * upstream + edge * across for back, edge in ((17, -15), (-30, -15), (-30, 15), (17, 15))]
    ax.add_patch(Polygon(corners, closed=True, facecolor=STEEL, edgecolor='none', zorder=6))
    end = pivot + 30 * upstream
    line((end + 15 * across, end - 15 * across), TEAL, 4.1, 7)
    line((end + 12 * across, end - 12 * across), LIGHT, 2.15, 8)
    dot(x, y, 9, '#7d9ba8', INK)


def panel(x, title, subtitle, featured=False):
    box(x, 132, 640, 533, PANEL, 16, EDGE, 0)
    text(x + 25, 164, title, 17.5, TEAL if featured else INK, True)
    text(x + 25, 196, subtitle, 11.6, SLATE)
    box(x + 1, 592, 638, 72, LAND, 14, layer=1)
    line(((x + 2, 592), (x + 638, 592)), '#adc4b7', .8, 2)


text(47, 45, 'Where the optics go on a ground-to-LEO link', 29, bold=True)
text(49, 88, '4 µm uplink  •  Example: a satellite at 500 km altitude', 14.2, SLATE)
panel(47, 'Direct uplink', 'The pointing telescope carries the optics.', featured=True)
panel(733, 'Uplink via an airborne relay', 'The platform carries a stabilized optical payload.')

satellite(469, 264)
text(553, 264, 'LEO\nsatellite', 12, bold=True)
optical_path((257, 534), (469, 291))
telescope(241, 553, (469, 290))
text(368, 432, 'The telescope steers\nas the satellite moves.', 13, color=TEAL, bold=True)
text(241, 625, 'Optical ground station', 12.5, bold=True, align='center')

satellite(1052, 264)
text(1178, 264, 'LEO\nsatellite', 12, bold=True, align='center')
telescope(820, 553, (935, 468))
optical_path((841, 536), (974, 468))
optical_path((978, 454), (1052, 290))

ax.add_patch(Ellipse((895, 358), 100, 62, facecolor='#eef5f6', edgecolor='#87a8b1', linewidth=1.25, zorder=3))
ax.add_patch(Ellipse((895, 358), 52, 62, facecolor='none', edgecolor='#b4ccd1', linewidth=1., zorder=4))
line(((871, 385), (895, 425), (920, 385)), '#87a0aa', 1.3, 4)
line(((895, 425), (968, 425), (968, 447)), STEEL, 4.0, 5)
dot(968, 448, 9, '#8baab1', TEAL, 6)
box(956, 449, 52, 29, STEEL, radius=5, layer=6)
box(958, 458, 13, 16, LIGHT, radius=3, outline=TEAL, layer=7)
box(975, 447, 17, 8, LIGHT, radius=3, outline=TEAL, layer=7)

text(895, 317, 'Balloon example', 11.5, SLATE, True, 'center')
line(((1010, 468), (1059, 463), (1087, 463)), '#77949e', 1.1, 6)
dot(1009, 468, 3.5, 'white', TEAL)
text(1098, 443, 'Relay at ~20 km', 13.5, TEAL, True)
text(1098, 485, 'Optics bolt inside the payload.\nA motorized mount keeps it aimed.', 11.5, SLATE)
text(854, 625, 'Optical ground station', 12.5, bold=True, align='center')
text(47, 698, 'Schematic: paths and altitudes are not to scale. Orange represents the infrared beam.', 10.8, SLATE)

fig.savefig(OUT.with_suffix('.png'), dpi=155, facecolor='white')
fig.savefig(OUT.with_suffix('.svg'), facecolor='white')
