#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-2.0-or-later
"""Render the measured median-plane field regions and external orbit as vectors."""
import argparse
from math import sqrt
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np

from study import reference, XS, ZS


def field(folder):
    grid = np.loadtxt(folder/'field.csv', skiprows=1, delimiter=',', usecols=(0,1,2,3))
    x, y, z, by = grid[grid[:,1] == 0].T
    if (not np.array_equal(np.unique(x), XS) or not np.array_equal(np.unique(z), ZS)
            or not np.isin(by, (0,1)).all()):
        raise ValueError('Unexpected scan')
    return by.reshape(len(ZS), len(XS))


def strips(ax, mask, color):
    # Join neighbouring cells in a row. Keep the measured cell edges in the PDF.
    for row, z in zip(mask, ZS):
        changes = np.flatnonzero(np.diff(np.r_[False, row, False]))
        for i, j in changes.reshape(-1, 2):
            ax.add_patch(Rectangle(((XS[i]-5)/1000,(z-5)/1000), (j-i)/100, .01,
                                   ec=color, lw=.18, fc=color, zorder=1))


def plot(original, fixed, output):
    mpl.rcParams.update({'font.family':'STIXGeneral', 'mathtext.fontset':'stix',
                         'font.size':10, 'xtick.labelsize':9, 'ytick.labelsize':9,
                         'axes.linewidth':.65, 'pdf.fonttype':42,
                         'xtick.direction':'in', 'ytick.direction':'in'})
    fig = plt.figure(figsize=(6.65, 2.49))
    a = fig.add_axes((.073,.193,.354,.776))
    b = fig.add_axes((.549,.193,.437,.776))
    old, new = field(original), field(fixed)
    if np.any(new > old):
        raise ValueError('Unexpected added field')
    strips(a, new == 1, '#246682')
    strips(a, old > new, '#e2955c')
    a.set(xlim=(-.2,2.2), ylim=(-.1,2.1), xticks=[0,.5,1,1.5,2], yticks=[0,.5,1,1.5,2])
    a.set_aspect('equal')
    a.set_xlabel(r'$x$ (m)', labelpad=1)
    a.set_ylabel(r'$z$ (m)', labelpad=1)
    a.plot(1,1,'k+',mew=.7,ms=6)
    a.text(.82,.85,r'$C$')
    a.text(.70,1.78,'Sector',fontsize=9)
    a.text(.57,.24,'Opposite\nsector',fontsize=9,ha='center')
    a.annotate('', (1.52,.149),(.76,.245),arrowprops={'arrowstyle':'-', 'lw':.6})
    a.text(1.65,1.84,'Strip',fontsize=9,ha='center')
    a.plot([1.84,1.95],[1.87,1.87],'k-',lw=.6)
    a.text(.035,.92,'(a)',transform=a.transAxes)
    a.plot([1.9],[.5],marker='o',mec='black',mfc='white',ms=4,mew=.8,zorder=4)
    a.text(1.70,.46,r'$A$')
    a.plot([.1],[1.4],marker='o',mec='black',mfc='white',ms=4,mew=.8,zorder=4)
    a.text(.23,1.33,r'$B$')
    s = np.linspace(0,1000,1001)
    x = np.array([reference(1,d+500,True)[0] for d in s])
    a.plot(x/1000,(500+s)/1000,color='black',lw=.9)
    a.plot([1.9,1.9],[.5,1.5],color='black',lw=.9,ls='--')
    b.set(xlim=(-20,1030), ylim=(-251,20),
          xticks=range(0,1001,200), yticks=range(-250,1,50))
    b.set_xlabel(r'$z-z_0$ (mm)', labelpad=1)
    b.set_ylabel(r'$x-x_0$ (mm)', labelpad=1)
    b.grid(axis='y', color='.86', lw=.45)
    b.set_axisbelow(True)
    b.plot(s,x-1900,'k-',lw=1, label='Calculated')
    b.plot(s,np.zeros_like(s),'k--',lw=.85)
    q = (900-sqrt(134000))/2.08
    b.axvline(q, ymin=.435, ymax=.81, color='.38', lw=.65, ls=':')
    b.text(q+21,-134,'Exit from the\nopposite sector',fontsize=8.8,va='top')
    for folder, label, color, marker in [(original, '3.08', '#a8410e','o'),
                                        (fixed, 'Corrected', '#125c7d','s')]:
        z, x = np.loadtxt(folder/'sample.csv', skiprows=1, delimiter=',',usecols=(0,1)).T
        b.plot(z-500,x-1900,ms=4.2,marker=marker,ls='none',mew=1,mfc='white',mec=color,
               label=label)
    b.text(.035,.695,'(b)',transform=b.transAxes)
    b.legend(loc='lower left', frameon=False, fontsize=9, handlelength=1.3,
             handletextpad=.45, labelspacing=.3, borderaxespad=.4)
    fig.savefig(output, metadata={'CreationDate':None,'Title':'Sector field and external proton trajectory'})
    plt.close(fig)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('original', type=Path)
    p.add_argument('fixed', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    plot(args.original, args.fixed, args.output)
