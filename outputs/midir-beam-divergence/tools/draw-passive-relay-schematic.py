"""Draw an optical layout of the passive relay without analytical plots."""

from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, PathPatch
from matplotlib.path import Path as DrawingPath


INK = '#172e3d'
SLATE = '#475e6c'
TEAL = '#087a77'
AMBER = '#e98236'
RAY = '#b55017'
RULE = '#adc1cb'
MIDDLE = 391
TX = 217
RX = 1448
RELAY = TX + .724 * (RX - TX)
OUT = Path(__file__).resolve().parents[1] / 'passive-relay-layout'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'svg.fonttype': 'none'})
fig = plt.figure(figsize=(16, 7.45), facecolor='white')
ax = fig.add_axes((0, 0, 1, 1))
ax.set(xlim=(0, 1600), ylim=(745, 0), aspect='equal')
ax.axis('off')


def label(x, y, content, size, color=INK, align='left', weight='normal'):
    ax.text(x, y, content, color=color, fontsize=size, ha=align, va='center', fontweight=weight, zorder=20)


def rounded(x, y, width, height, radius, color, order=4, edge='none', lw=1):
    shape = FancyBboxPatch((x, y), width, height, boxstyle=f'round,pad=0,rounding_size={radius}',
                           facecolor=color, edgecolor=edge, linewidth=lw, zorder=order)
    ax.add_patch(shape)


def bezier(points, commands, color, order, edge='none', width=0, alpha=1):
    shape = PathPatch(DrawingPath(points, commands), facecolor=color, edgecolor=edge, linewidth=width,
                      alpha=alpha, zorder=order, capstyle='round', joinstyle='round')
    ax.add_patch(shape)


def beam_ribbon(start, curves, opacity=.1, fraction=1., edge='none', width=0):
    def top(point):
        return point[0], MIDDLE - fraction * point[1]

    def bottom(point):
        return point[0], MIDDLE + fraction * point[1]

    whole = [start, *curves]
    points = [*[top(point) for point in whole], *[bottom(point) for point in reversed(whole)], top(start)]
    commands = [DrawingPath.MOVETO, *([DrawingPath.CURVE4] * len(curves)), DrawingPath.LINETO,
                *([DrawingPath.CURVE4] * len(curves)), DrawingPath.CLOSEPOLY]
    bezier(points, commands, AMBER, order=2, edge=edge, width=width, alpha=opacity)


def arrow(x1, x2, y, color=RAY, order=5, style='-|>', thickness=1.5, head=12):
    ax.add_patch(FancyArrowPatch((x1, y), (x2, y), arrowstyle=style, mutation_scale=head,
                                 linewidth=thickness, color=color, zorder=order, shrinkA=0, shrinkB=0))


def stage(x, number, name, aperture, active=False):
    rounded(x - 19, 168, 38, 28, 8, TEAL if active else '#eaf0f3')
    label(x, 182, number, 11, 'white' if active else INK, 'center', 'bold')
    label(x, 222, name, 21, TEAL if active else INK, 'center', 'bold')
    label(x, 251, aperture, 12.5, SLATE, 'center')


label(64, 50, 'How a passive relay refocuses the beam', 31, weight='bold')
label(65, 98, '4 µm mid-infrared light  •  100 km optical path', 15, SLATE)
ax.plot([65, 1535], [132, 132], color='#d9e3e7', linewidth=1, zorder=1)

stage(173, '01', 'Transmitter', '65 cm clear aperture')
stage(RELAY, '02', 'Passive focusing relay', '1.0 m clear aperture', active=True)
stage(1454, '03', 'Receiver', '30 cm clear aperture')

before = ((TX + 111, 34), (TX + 216, 25), (TX + 345, 25), (TX + 500, 25), (RELAY - 196, 46), (RELAY + 1, 76))
after = ((RELAY + 106, 52), (RX - 112, 21), (RX + 4, 16))
beam_ribbon((TX, 37), before, .26, edge=AMBER, width=.9)
beam_ribbon((RELAY - 1, 62), after, .26, edge=AMBER, width=.9)
for band, opacity in ((.78, .10), (.55, .12), (.34, .15), (.15, .17)):
    beam_ribbon((TX, 37), before, opacity, band)
    beam_ribbon((RELAY - 1, 62), after, opacity, band)

for direction in (-1, 1):
    ax.plot([RELAY - 88, RELAY - 8], [MIDDLE + direction * 63, MIDDLE + direction * 73],
            color=RAY, linewidth=.95, dashes=(2.7, 3.3), alpha=.78, zorder=3)

arrow(508, 633, MIDDLE, thickness=1.55, head=14)
arrow(1227, 1313, MIDDLE, thickness=1.55, head=14)
label(656, 466, 'The beam spreads on the way to the relay', 13, SLATE, 'center')
label(1286, 466, 'The beam converges', 13, SLATE, 'center')

rounded(77, 359, 125, 64, 13, '#253f52')
rounded(84, 367, 108, 13, 5, '#345267')
rounded(119, 423, 57, 7, 2.5, '#b1c1cc', order=3)
rounded(178, 351, 39, 80, 6, '#263f51')
rounded(201, 354, 18, 74, 6, '#d5eaed', order=5, edge='#2c7380', lw=1.5)
rounded(208, 360, 8, 62, 3, '#f2f9fa', order=6)
rounded(94, 389, 54, 6, 2, '#9dbac8', order=5)
rounded(94, 403, 32, 5, 2, '#758d9e', order=5)
ax.add_patch(Circle((162, 396), 4.5, facecolor='#ffc48e', edgecolor='none', zorder=6))

rounded(RELAY - 7, 295, 14, 35, 4, '#314b5d', order=6)
rounded(RELAY - 7, 453, 14, 35, 4, '#314b5d', order=6)
lens_commands = [DrawingPath.MOVETO, *([DrawingPath.CURVE4] * 6), DrawingPath.CLOSEPOLY]
lens_vertices = [(RELAY, 329), (RELAY + 25, 349), (RELAY + 25, 434), (RELAY, 453),
                 (RELAY - 25, 434), (RELAY - 25, 349), (RELAY, 329), (RELAY, 329)]
bezier(lens_vertices, lens_commands, '#caf0ee', 7, TEAL, 2.1, .94)
bezier([(RELAY - 4, 342), (RELAY - 13, 353), (RELAY - 17, 374), (RELAY - 17, 386)],
       [DrawingPath.MOVETO, *([DrawingPath.CURVE4] * 3)], 'none', 8, 'white', 1.8, .95)

rounded(RX + 1, 361, 98, 60, 9, '#263f51', order=6)
rounded(RX + 19, 369, 71, 44, 5, '#102839', order=7)
rounded(RX - 7, 367, 15, 48, 4, '#355366', order=7)
rounded(RX - 8, 372, 15, 38, 4.5, '#daf1ef', order=8, edge='#297c80', lw=1.4)
bezier([(RX + 7, 378), (RX + 57, 389), (RX + 57, 393), (RX + 7, 404), (RX + 7, 378)],
       [DrawingPath.MOVETO, DrawingPath.LINETO, DrawingPath.LINETO, DrawingPath.LINETO, DrawingPath.CLOSEPOLY],
       '#f7a865', 8, alpha=.8)
rounded(RX + 57, 382, 8, 18, 2, '#e7ecef', order=9)
rounded(RX + 25, 421, 46, 7, 2.5, '#a8bbc6', order=5)

dimension = 544
for x, start in ((TX, 444), (RELAY, 495), (RX, 442)):
    ax.plot([x, x], [start, dimension + 12], color=RULE, linewidth=1, dashes=(3.5, 4), zorder=1)
arrow(TX + 8, RELAY - 8, dimension, SLATE, 3, '<->', 1.15, 13)
arrow(RELAY + 8, RX - 8, dimension, SLATE, 3, '<->', 1.15, 13)
label((TX + RELAY) / 2, 572, '72.4 km  ·  first hop', 13, INK, 'center')
label((RELAY + RX) / 2, 572, '27.6 km  ·  second hop', 13, INK, 'center')

rounded(65, 622, 1470, 56, 13, '#edf6f6', order=1)
label(86, 650, 'What the relay does', 13.5, '#096764', weight='bold')
label(326, 650, 'The lens catches the spreading light and focuses it toward the receiver. No second laser is needed.',
      13, INK)
label(65, 709, 'Schematic. Beam widths and optic sizes are exaggerated; orange represents the infrared light.', 10.5, SLATE)

fig.savefig(OUT.with_suffix('.png'), dpi=165, facecolor='white')
fig.savefig(OUT.with_suffix('.svg'), facecolor='white')
