#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Compare the field along the reference orbit with the motion of one proton."""
import argparse
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def plot(original, early, revised, output):
    mpl.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
                         'font.size': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
                         'axes.linewidth': .65, 'pdf.fonttype': 42, 'axes.unicode_minus': True,
                         'xtick.direction': 'in', 'ytick.direction': 'in'})
    fig = plt.figure(figsize=(6.65, 2.48))
    a = fig.add_axes((.08, .19, .391, .765))
    b = fig.add_axes((.575, .19, .403, .765))
    for ax in (a, b):
        ax.set(xlim=(-.21, 1.25), xticks=[-.2, 0, .2, .4, .6, .8, 1., 1.2])
        ax.set_xlabel(r'$\ell$ (m)', labelpad=1)
        for x in (0, np.pi/6, np.pi/3):
            ax.axvline(x, color='.57', ls=':', lw=.7, zorder=0)
    a.set(ylim=(-.065, 1.17), yticks=np.arange(0, 1.01, .2))
    a.set_ylabel(r'$B_y$ (T)', labelpad=2)
    b.set(ylim=(-17, 270), yticks=np.arange(0, 251, 50))
    b.set_ylabel(r'$x_\perp$ (mm)', labelpad=2)
    labels = ('Revised', '3.08', '2023')
    for folder, label, colour, line, marker, phase in zip(
            (revised, original, early), labels, ('#155c79', '#151515', '#ba4f20'),
            ('-', (0, (5, 2.7)), (0, (1.4, 2.1))), ('^', 'o', 's'), (2, 7, 12)):
        ell, by = np.loadtxt(folder/'profile.csv', delimiter=',', skiprows=1).T
        a.plot(ell/1000, by, color=colour, ls=line, lw=1.25)
        ell, track, ref = np.loadtxt(folder/'displacement.csv', delimiter=',', skiprows=1).T
        b.plot(ell/1000, ref, color=colour, lw=.9)
        take = np.r_[np.arange(phase, len(ell)-10, 17), len(ell)-1]
        b.plot(ell[take]/1000, track[take], ls='none', marker=marker, ms=3.7,
               mec=colour, mfc='white', mew=.85, label=label)
    a.text(.028, .899, '(a)', transform=a.transAxes)
    b.text(.028, .899, '(b)', transform=b.transAxes)
    a.text(.692, .86, 'Revised', color='#155c79', ha='center', fontsize=9)
    a.text(.758, .09, '3.08 and 2023', ha='center', fontsize=9)
    a.text(.29, .61, '3.08 and\nrevised', ha='center', fontsize=9)
    a.annotate('', xy=(-.026, .232), xytext=(.177, .528),
               arrowprops={'arrowstyle': '-', 'lw': .65})
    a.annotate('2023', xy=(-.06, .005), xytext=(.145, .16), color='#ba4f20',
               arrowprops={'arrowstyle': '-', 'lw': .65, 'color': '#ba4f20'}, fontsize=9)
    b.legend(loc='upper left', bbox_to_anchor=(.15, .984), frameon=False, fontsize=9,
             handlelength=1, handletextpad=.25, labelspacing=.33)
    fig.savefig(output, metadata={'CreationDate': None, 'Title': 'Field and proton displacement in the negative bend'})
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('original', 'early', 'revised', 'output'):
        parser.add_argument(name, type=Path)
    plot(**vars(parser.parse_args()))
