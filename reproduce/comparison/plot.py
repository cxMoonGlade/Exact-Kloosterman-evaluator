"""Draw Figs. 3 and 4 using the original log scales, markers and whiskers."""

import math
from pathlib import Path

PREAMBLE = r"""% Common style for the two timing plots at 178 mm.
\usepackage{tikz}
\usetikzlibrary{plotmarks}
\usepackage[T1]{fontenc}
% Sans-serif text in the face that the manuscript uses for its diagrams.
\renewcommand{\sfdefault}{phv}
\renewcommand{\familydefault}{\sfdefault}
\definecolor{cbBlue}{RGB}{0,114,178}
\definecolor{cbOrange}{RGB}{230,159,0}
\definecolor{cbGreen}{RGB}{0,158,115}
\definecolor{cbVermillion}{RGB}{213,94,0}
\definecolor{cbPurple}{RGB}{204,121,167}
\definecolor{cbBlack}{RGB}{0,0,0}
\definecolor{cbGray}{RGB}{150,150,150}
\newcommand{\tickfont}{\fontsize{7.5}{8.5}\selectfont}
\newcommand{\legendfont}{\fontsize{8}{9}\selectfont}
\newcommand{\labelfont}{\fontsize{8.5}{10}\selectfont}
\newcommand{\titlefont}{\fontsize{9}{10}\selectfont}
\tikzset{
  every node/.style={inner sep=0pt,font=\labelfont},
  heading/.style={font=\titlefont},
  key/.style={font=\legendfont,anchor=west},
  number/.style={font=\tickfont},
  frame/.style={line width=.5pt},
  tickline/.style={line width=.4pt},
  gridline/.style={line width=.32pt,black!18},
  series/.style={line width=.72pt},
  whisker/.style={line width=.5pt},
}"""

STYLES = {
    'ah': ('cbBlue', '*', 'solid', 'Evaluator (AH)'),
    'pari_cyclic': ('cbGray', 'square*', 'solid', 'PARI'),
    'conv_sequential': ('cbGray', 'triangle*', 'densely dotted', 'Sequential convolution'),
    'conv_binary': ('cbGray', 'diamond*', 'dashed', 'Binary convolution'),
    'kronecker_binary': ('cbGray', 'pentagon*', 'dashdotted', 'Packed convolution'),
    'fwht': ('cbVermillion', 'square*', 'solid', 'Table by WHT'),
    32: ('cbBlue', '*', 'dashed', r'$N$ = 32'),
    48: ('cbGreen', 'square*', 'dashed', r'$N$ = 48'),
    64: ('cbVermillion', 'triangle*', 'dashed', r'$N$ = 64'),
}
FIELD = tuple(STYLES)[:6]
RANKS = (4, 6, 8, 12, 16)
DEGREES = (4, 6, 8, 12, 16, 24, 32, 48, 64)
SAMPLE = (32, 48, 64)


def at(x, y):
    return f'({x:.6f},{y:.6f})'


def line(x, y, u, v, style):
    return rf'\draw[{style}] {at(x, y)} -- {at(u, v)};'


def label(x, y, value, style=''):
    return rf'\node[{style}] at {at(x, y)} {{{value}}};'


def mark(x, y, key):
    color, shape, _, _ = STYLES[key]
    size = 1.95 if shape in ('triangle*', 'star', 'diamond*') else 1.45
    return (rf'\draw[{color}] plot[mark={shape},mark size={size}pt,'
            rf'mark options={{line width=.55pt}}] coordinates {{{at(x,y)}}};')


def legend(x, y, key):
    color, _, dash, text = STYLES[key]
    return [line(x, y, x+6, y, f'series,{color},{dash}'), mark(x+3, y, key),
            label(x+7.5, y, text, 'key')]


def axis(draw, title, box, limits, ticks, ylabel, xlabel=''):
    left, bottom, width, height = box
    xmin, xmax, ymin, ymax = limits
    xticks, yticks = ticks
    right, top = left+width, bottom+height

    def x(n):
        assert xmin <= n <= xmax
        return left + width * math.log2(n/xmin) / math.log2(xmax/xmin)

    def y(t):
        assert ymin <= t <= ymax
        return bottom + height * math.log10(t/ymin) / math.log10(ymax/ymin)

    draw.append(label(left+width/2, top+3.7, title, 'heading'))
    for power in yticks:
        z = y(10**power)
        draw.append(line(left, z, right, z, 'gridline'))
        if ylabel:
            draw.append(line(left-1.1, z, left, z, 'tickline'))
            # Text mode keeps every label in the sans-serif face; an en dash serves as the minus sign.
            exponent = str(power).replace('-', '--')
            draw.append(label(left-1.7, z, rf'10\textsuperscript{{{exponent}}}', 'number,anchor=east'))
    if ylabel:
        draw.append(label(left-11.3, bottom+height/2, ylabel, 'rotate=90'))
    for tick in xticks:
        draw.append(line(x(tick), bottom, x(tick), bottom-1, 'tickline'))
        if xticks == DEGREES:
            draw.append(label(x(tick), bottom-1.9, f'{tick}', 'number,rotate=60,anchor=east'))
        else:
            draw.append(label(x(tick), bottom-3, f'{tick}', 'number'))
    if xlabel:
        draw.append(label(left+width/2, bottom-7.6, xlabel))
    draw.extend([line(left, bottom, right, bottom, 'frame'),
                 line(left, bottom, left, top, 'frame')])
    return x, y


def series(draw, x, y, key, observations, fit=None):
    color, _, pattern, _ = STYLES[key]
    curve = fit or [(n, m) for n, m, lo, hi in observations]
    path = ' -- '.join(at(x(n), y(m)) for n, m in curve)
    draw.append(rf'\draw[series,{color},{pattern}] {path};')
    half = .72 if fit else .37
    for n, m, lo, hi in observations:
        u, a, b = x(n), y(lo), y(hi)
        assert a <= y(m) <= b
        for part in [(u, a, u, b), (u-half, a, u+half, a), (u-half, b, u+half, b)]:
            draw.append(line(*part, f'whisker,{color}'))
        draw.append(mark(u, y(m), key))


def build(name, height, draw):
    source = Path(f'{name}.tex')
    source.write_text('\n'.join([
        r'\documentclass[border=0pt]{standalone}', PREAMBLE, r'\begin{document}',
        r'\begin{tikzpicture}[x=1mm,y=1mm]',
        rf'\path[use as bounding box] (0,0) rectangle (178,{height});',
        *draw, r'\end{tikzpicture}', r'\end{document}', '']))
    return source


def figure3(name, data):
    """Use (median, minimum, maximum) seconds keyed by (rank, method, degree)."""
    draw = []
    for j, r in enumerate(RANKS):
        x, y = axis(draw, rf'\textbf{{({chr(97+j)})}}\enspace $r$ = {r}',
                    (13.5+j*33.1, 17.3, 30.75, 39.7), (3.55, 73, .025, 6000),
                    (DEGREES, range(-1, 4)), 'Elapsed time (s)' if j == 0 else '')
        # Draw the four gray curves first so that the two main curves lie on top.
        order = sorted(zip(FIELD, (9, 5, 5, 5, 5, 6)), key=lambda m: m[0] in ('ah', 'fwht'))
        for method, count in order:
            series(draw, x, y, method, [(n, *data[r, method, n]) for n in DEGREES[:count]])
    draw.append(label(94.9, 8.4, r'Field degree $N$'))
    for method, left in zip(('ah', 'fwht'), [34, 70]):
        draw.extend(legend(left, 2.85, method))
    # Section VII-C describes the four programs represented by the gray curves.
    draw.extend([line(104, 2.85, 110, 2.85, 'series,cbGray,solid'),
                 label(111.5, 2.85, 'Table by four other programs', 'key')])
    build(name, 63.5, draw)
