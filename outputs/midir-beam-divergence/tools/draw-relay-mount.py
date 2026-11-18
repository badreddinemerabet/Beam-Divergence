"""Illustrate a ground-mounted lens cell and pier for the 100 km relay."""

from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch, Polygon
from matplotlib.path import Path as DrawingPath


OUT = Path(__file__).resolve().parents[1] / 'relay-mount-100km'
INK = '#172f40'
SLATE = '#47606d'
STEEL = '#274657'
MID_STEEL = '#557785'
TEAL = '#08756f'
LIGHT_TEAL = '#cdf0ec'
AMBER = '#c46824'
RULE = '#c6d9df'
EARTH = '#e5eee7'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none'})
fig = plt.figure(figsize=(15.6, 9.65), facecolor='white')
ax = fig.add_axes((0, 0, 1, 1))
ax.set(xlim=(0, 1560), ylim=(965, 0), aspect='equal')
ax.axis('off')


def label(x, y, value, size, color=INK, weight='normal', align='left'):
    ax.text(x, y, value, fontsize=size, color=color, fontweight=weight, ha=align, va='center', zorder=10)


def rect(x, y, width, height, color, radius=4, edge='none', thickness=1, order=3):
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=f'round,pad=0,rounding_size={radius}',
                                facecolor=color, edgecolor=edge, linewidth=thickness, zorder=order))


def circle(x, y, radius, color, edge='none', thickness=1, order=4):
    ax.add_patch(Circle((x, y), radius, facecolor=color, edgecolor=edge, linewidth=thickness, zorder=order))


def line(points, color, thickness=1.25, order=5, style='-'):
    horizontal, vertical = zip(*points)
    ax.plot(horizontal, vertical, color=color, linewidth=thickness, linestyle=style,
            solid_capstyle='round', solid_joinstyle='round', zorder=order)


def arrow(start, finish, color, style='-|>', thickness=1.5, size=13, order=6):
    ax.add_patch(FancyArrowPatch(start, finish, arrowstyle=style, mutation_scale=size, linewidth=thickness,
                                 shrinkA=0, shrinkB=0, color=color, zorder=order))


def section(top, height, name):
    rect(58, top, 1444, height, '#f7fafb', radius=17, edge='#dce8ec', thickness=.95, order=0)
    label(92, top + 33, name, 17, weight='bold')


def leader(start, elbow, end, text_y, title, description):
    line((start, elbow, end), MID_STEEL, 1.05)
    circle(*start, 4, 'white', TEAL, 1.5, 7)
    label(end[0] + 17, text_y, title, 15, TEAL, 'bold')
    label(end[0] + 17, text_y + 29, description, 12.3, SLATE)


label(59, 49, 'How the relay lens is held', 32, weight='bold')
label(61, 97, 'A fixed relay station for the 100 km mid-infrared link', 15.5, SLATE)

section(135, 291, 'Where the station goes')
axis_height = 278
tx, rx = 221, 1391
site = tx + .724 * (rx - tx)

ground = [(80, 366), (129, 362), (179, 325), (229, 325), (265, 326), (318, 360), (409, 373),
          (486, 359), (526, 361), (591, 367), (671, 348), (737, 349), (864, 373), (935, 355),
          (1010, 332), (1052, 332), (1090, 332), (1156, 360), (1240, 372), (1318, 348),
          (1360, 325), (1400, 325), (1430, 325), (1469, 349), (1480, 351)]
ax.add_patch(Polygon([*ground, (1480, 382), (80, 382)], closed=True, facecolor=EARTH, edgecolor='none', zorder=1))
line(ground, '#a8c1b2', 1.25, 2)

for x, name in ((tx, 'Transmitter'), (site, 'Relay station'), (rx, 'Receiver')):
    label(x, 224, name, 12.5, TEAL if x == site else INK, 'bold', 'center')
label((tx + site) / 2, 251, '72.4 km', 12, SLATE, 'bold', 'center')
label((site + rx) / 2, 251, '27.6 km', 12, SLATE, 'bold', 'center')

line(((tx, axis_height), (rx, axis_height)), '#ffcc85', 4.0, 4)
arrow((tx + 35, axis_height), (site - 29, axis_height), AMBER, thickness=1.75)
arrow((site + 19, axis_height), (rx - 22, axis_height), AMBER, thickness=1.75)

rect(tx - 11, 293, 16, 33, MID_STEEL, order=5)
rect(tx - 37, 266, 48, 25, STEEL, order=7)
rect(tx + 7, 268, 9, 21, LIGHT_TEAL, edge=TEAL, order=8)
rect(rx + 1, 293, 16, 33, MID_STEEL, order=5)
rect(rx - 9, 266, 40, 25, STEEL, order=7)
rect(rx - 13, 268, 9, 21, LIGHT_TEAL, edge=TEAL, order=8)
rect(site - 20, 311, 40, 23, '#8e9fa5', order=3)
rect(site - 11, 296, 22, 19, MID_STEEL, order=5)
rect(site - 18, 253, 36, 51, STEEL, radius=8, order=7)
rect(site - 9, 259, 18, 39, LIGHT_TEAL, radius=8, edge=TEAL, thickness=1.4, order=8)
line(((site - 9, axis_height), (site + 9, axis_height)), '#e2ae67', 1.7, 9)
label(91, 402, 'Pick a fixed site where both beam paths clear the terrain.', 11.8, SLATE)

section(448, 454, 'How the station holds the lens')
label(92, 514, 'Front view, looking along the beam', 11.5, SLATE)

center_x, center_y = 495, 661
ground_level = 843
rect(235, ground_level, 520, 35, EARTH, radius=4, order=1)
line(((236, ground_level), (755, ground_level)), '#acbeb6', 1.25, 2)
for x in (247, 272, 298, 323, 352, 580, 609, 633, 660, 687, 713, 736):
    line(((x, ground_level + 24), (x + 13, ground_level + 13)), '#baccc2', .8, 2)

rect(center_x - 94, ground_level + 7, 188, 20, '#aab9be', order=3)
rect(center_x - 69, 797, 138, 65, '#c6d2d7', order=4, edge='#91a5ad', thickness=1.15)
rect(center_x - 85, 786, 170, 17, MID_STEEL, order=5)
for delta in (-53, 53):
    rect(center_x + delta - 3, 781, 6, 26, STEEL, radius=2, order=6)
    rect(center_x + delta - 6, 782, 12, 5, STEEL, radius=1, order=6)

line(((center_x - 109, 675), (center_x - 141, 675), (center_x - 141, 749),
      (center_x - 104, 773), (center_x + 104, 773), (center_x + 141, 749),
      (center_x + 141, 675), (center_x + 109, 675)), STEEL, 12.0, 4)
rect(center_x - 154, 654, 41, 29, MID_STEEL, order=4, edge=STEEL)
rect(center_x + 113, 654, 41, 29, MID_STEEL, order=4, edge=STEEL)
rect(center_x - 66, 772, 132, 17, STEEL, order=4)

circle(center_x, center_y, 122, STEEL, order=5)
circle(center_x, center_y, 110, MID_STEEL, '#7796a3', .9, 6)
circle(center_x, center_y, 102, LIGHT_TEAL, TEAL, 1.55, 7)
for angle in np.linspace(np.pi / 8, 2 * np.pi + np.pi / 8, 8, endpoint=False):
    slope_x, slope_y = np.cos(angle), np.sin(angle)
    line(((center_x + 103 * slope_x, center_y + 103 * slope_y),
          (center_x + 111 * slope_x, center_y + 111 * slope_y)), '#68b9ae', 4.8, 8)

highlight_nodes = [(center_x - 81, center_y - 36), (center_x - 70, center_y - 60),
                   (center_x - 52, center_y - 75), (center_x - 28, center_y - 83)]
ax.add_patch(PathPatch(DrawingPath(highlight_nodes, [DrawingPath.MOVETO, *[DrawingPath.CURVE4] * 3]),
                       facecolor='none', edgecolor='white', linewidth=2.0, capstyle='round', alpha=.9, zorder=8))
width_y = center_y + 19
arrow((center_x - 94, width_y), (center_x + 94, width_y), TEAL, '<->', 1.05, 15, order=8)
for x in (center_x - 94, center_x + 94):
    line(((x, width_y - 8), (x, width_y + 8)), TEAL, .9, 8)
label(center_x, center_y - 9, '1.0 m clear opening', 10.7, TEAL, 'bold', 'center')

leader((593, 586), (703, 571), (802, 571), 567,
       'Lens cell with edge supports', 'Holds the glass around its rim. The beam passes through the center.')
leader((629, 728), (721, 714), (802, 714), 710,
       'Adjustable steel mount', 'Set the lens height, center and angle, then secure the mount.')
leader((561, 829), (709, 826), (802, 826), 822,
       'Concrete pier anchored to stable ground', 'Provides a rigid base for the lens and its mount.')

label(60, 931, 'Concept sketch. Terrain, beam and hardware sizes are not to scale.', 10.5, SLATE)
fig.savefig(OUT.with_suffix('.png'), dpi=155, facecolor='white')
fig.savefig(OUT.with_suffix('.svg'), facecolor='white')
