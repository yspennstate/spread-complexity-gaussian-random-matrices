"""Redraw the figure of the paper from the output of figdata.py:

    python3 figdata.py > fig.out
    python3 make_fig.py

The figure block of the .tex file next to this script is rewritten in place."""
import io
import os
import re

here = os.path.dirname(os.path.abspath(__file__))


def read(name):
    with io.open(os.path.join(here, name), encoding='utf-8') as f:
        return f.read()


out = read('fig.out')
block = out.split('BEGIN\n', 1)[1].split('END', 1)[0].strip().split('\n')
names = block[0].split()
rows = [[float(x) for x in line.split()] for line in block[1:]]
col = {n: [r[i] for r in rows] for i, n in enumerate(names)}


def coords(x, y):
    pts = ['(%g,%.5f)' % p for p in zip(x, y)]
    return '\n'.join(' '.join(pts[i:i + 5]) for i in range(0, len(pts), 5))


s = col['s']
for n in (100, 1000):
    for e in ('gue', 'goe'):
        d = [a - b for a, b in zip(col[e + str(n)], col[e])]
        col['d_%s%d' % (e, n)] = d
        big = max(range(len(d)), key=lambda i: abs(d[i]))
        print(e, n, 'largest difference %.5f at s=%g; beyond s=0.5: %.5f'
              % (d[big], s[big], max(abs(v) for v, t in zip(d, s) if t >= 0.5)))
for e in ('gue', 'goe'):
    m = max(range(len(s)), key=lambda i: col[e][i])
    print(e, 'grid maximum', col[e][m], 'at', s[m], 'value at 6', col[e][-1])

fig = [r'\begin{figure}[t]', r'\centering', r'\begin{tikzpicture}',
       r'\begin{axis}[width=0.93\textwidth,height=0.52\textwidth,xmin=0,xmax=6,ymin=0,ymax=0.52,',
       r'xlabel={$s$},ylabel={$K_N(Ns)/N$},legend pos=south east,legend columns=2,',
       r'legend style={font=\small},tick label style={font=\small},ytick={0,0.1,0.2,0.3,0.4,0.5}]']


def plot(style, y, legend=None, x=s):
    fig.append(r'\addplot[%s] coordinates {' % style)
    fig.append(coords(x, y))
    fig.append('};')
    fig.append(r'\addlegendentry{%s}' % legend if legend else r'\addlegendimage{empty legend}\addlegendentry{}' if False else '')


plot('blue,thick,smooth', col['gue'], 'GUE limit')
plot('red,thick,smooth', col['goe'], 'GOE limit')
plot('blue,only marks,mark=o,mark size=1.6pt', col['gue1000'], 'GUE, $N=1000$')
plot('red,only marks,mark=o,mark size=1.6pt', col['goe1000'], 'GOE, $N=1000$')
plot('blue!60,only marks,mark=x,mark size=1.8pt', col['gue100'], 'GUE, $N=100$')
plot('red!60,only marks,mark=x,mark size=1.8pt', col['goe100'], 'GOE, $N=100$')
for value, colour in ((0.40337100, 'blue'), (0.34111688, 'red')):
    fig.append(r'\addplot[%s,dashed,forget plot] coordinates {(0,%.8f) (6,%.8f)};' % (colour, value, value))
fig += [r'\end{axis}', r'\end{tikzpicture}', r'\medskip', '', r'\begin{tikzpicture}',
        r'\begin{axis}[width=0.93\textwidth,height=0.34\textwidth,xmin=0,xmax=6,',
        r'xlabel={$s$},ylabel={difference},scaled y ticks=false,',
        r'yticklabel style={/pgf/number format/fixed,/pgf/number format/precision=3},',
        r'legend columns=4,legend style={at={(0.5,-0.3)},anchor=north,font=\small},tick label style={font=\small}]']
for e, c in (('gue', 'blue'), ('goe', 'red')):
    plot(c + '!60,mark=x,mark size=1.8pt', col['d_%s100' % e], e.upper() + ', $N=100$')
    plot(c + ',mark=o,mark size=1.2pt', col['d_%s1000' % e], e.upper() + ', $N=1000$')
fig += [r'\end{axis}', r'\end{tikzpicture}',
        r'\caption{Haar start. Above: the limit $C(s)$ for the GUE (blue) and the GOE (red), computed from the'
        r' walk formulas of Propositions \ref{prop:gue} and \ref{prop:goe} by Monte Carlo with $1.12\cdot10^7$'
        r' samples; the plateaus $L$ of Theorem \ref{thm:peak} (dashed); and means of $K_N(Ns)/N$ over $448$'
        r' matrices of dimension $1000$ (circles) and $2240$ matrices of dimension $100$ (crosses) drawn from the'
        r' tridiagonal model of Section \ref{sec:speed}. The standard errors are below $2\cdot10^{-4}$ for the'
       r' curves and below $10^{-3}$ for the means. Below: the'
        r' differences between these means and $C(s)$.}', r'\label{fig:curves}', r'\end{figure}']

tex = read('spread-complexity-gaussian-random-matrices.tex')
block_tex = '%FIGURE-BEGIN\n' + '\n'.join(l for l in fig if l is not None) + '\n%FIGURE-END'
if '%FIGURE-BEGIN' in tex:
    tex = re.sub(r'%FIGURE-BEGIN.*?%FIGURE-END', lambda m: block_tex, tex, flags=re.S)
else:
    assert tex.count('%FIGURE') == 1
    tex = tex.replace('%FIGURE', block_tex)
with io.open(os.path.join(here, 'spread-complexity-gaussian-random-matrices.tex'), 'w', encoding='utf-8', newline='\n') as f:
    f.write(tex)
