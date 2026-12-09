#!/usr/bin/env python3
"""
Plots from the neutron_events files of the simulation.

    python3 scripts/make_figures.py <directory with the csv files> -o figures

Only events with both detectors selected are used (column bothSel). The time
difference between the liquid and the paddle detector gives the kinetic
energy, and the three direction fits of the liquid are compared.
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

KE_MIN, KE_MAX = 10., 5000.    # MeV, range of the plots against the energy

FITS = [('theta_pca', 'PCA'),
        ('theta_reg', 'line fit'),
        ('theta_cen', 'centroids')]


def load(directory):
    files = sorted(glob.glob(os.path.join(directory, 'neutron_events_[0-9]*.csv')))
    if not files:
        files = glob.glob(os.path.join(directory, 'neutron_events.csv'))
    if not files:
        sys.exit('no neutron_events csv file in ' + directory)
    frames = []
    for name in files:
        df = pd.read_csv(name)
        print('%-26s %9d events, both selected %7d'
              % (os.path.basename(name), len(df), df['bothSel'].sum()))
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def plot_dt(sel, outdir):
    dt = sel['dt'].values
    dt = dt[dt < 50]
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.hist(dt, bins=100, range=(0, 50), histtype='stepfilled', alpha=0.8)
    ax.axvline(np.median(dt), color='red', ls='--',
               label='median %.2f ns' % np.median(dt))
    ax.set_xlabel('t(liquid) - t(paddle) [ns]')
    ax.set_ylabel('events')
    ax.set_title('Time difference, %d events' % len(dt))
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'time_difference.png'), dpi=150)
    plt.close(fig)


def plot_ke(sel, outdir):
    ke = sel['KE_MeV'].values
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    for ax, scale in zip(axes, ('linear', 'log')):
        ax.hist(ke, bins=100, histtype='stepfilled', alpha=0.8)
        ax.axvline(np.median(ke), color='red', ls='--',
                   label='median %.0f MeV' % np.median(ke))
        ax.set_yscale(scale)
        ax.set_xlabel('kinetic energy from time of flight [MeV]')
        ax.set_ylabel('events')
        ax.legend()
        ax.grid(alpha=0.3)
    fig.suptitle('Kinetic energy, %d events' % len(ke))
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'kinetic_energy.png'), dpi=150)
    plt.close(fig)


def plot_pe_vs_ke(sel, outdir):
    d = sel[sel['lqPE'] > 0]
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    h = axes[0].hist2d(d['KE_MeV'], d['lqPE'], bins=80, norm=LogNorm(vmin=1))
    fig.colorbar(h[3], ax=axes[0], label='events')
    axes[0].set_xlabel('kinetic energy [MeV]')
    axes[0].set_ylabel('PE in the liquid')

    h = axes[1].hist2d(np.log10(d['KE_MeV']), np.log10(d['lqPE']), bins=80,
                       norm=LogNorm(vmin=1))
    fig.colorbar(h[3], ax=axes[1], label='events')
    axes[1].set_xlabel('log10 of kinetic energy [MeV]')
    axes[1].set_ylabel('log10 of PE in the liquid')

    fig.suptitle('Light in the liquid against kinetic energy, %d events' % len(d))
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'liquid_pe_vs_energy.png'), dpi=150)
    plt.close(fig)


def plot_direction(sel, column, label, outdir):
    d = sel[sel[column] >= 0]
    if len(d) < 20:
        print('%s: only %d events, no plot' % (column, len(d)))
        return
    lo, hi = d['KE_MeV'].quantile(0.02), d['KE_MeV'].quantile(0.98)

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    h = axes[0].hist2d(d['KE_MeV'], d[column], bins=[80, 60],
                       range=[[lo, hi], [0, 90]], cmap='inferno',
                       norm=LogNorm(vmin=1))
    fig.colorbar(h[3], ax=axes[0], label='events')
    axes[0].set_xlabel('kinetic energy [MeV]')
    axes[0].set_ylabel('angle to the z axis of the detector [deg]')

    # mean and spread of the angle in bins of the energy
    edges = np.linspace(lo, hi, 25)
    which = np.digitize(d['KE_MeV'], edges) - 1
    centers, means, sigmas = [], [], []
    for i in range(len(edges) - 1):
        angles = d[column].values[which == i]
        if len(angles) < 2:
            continue
        centers.append(0.5 * (edges[i] + edges[i + 1]))
        means.append(angles.mean())
        sigmas.append(angles.std(ddof=1))
    axes[1].errorbar(centers, means, yerr=sigmas, fmt='o-', capsize=3,
                     label='mean and standard deviation')
    axes[1].set_xlabel('kinetic energy [MeV]')
    axes[1].set_ylabel('angle to the z axis of the detector [deg]')
    axes[1].legend()
    axes[1].grid(alpha=0.3)

    fig.suptitle('Direction from %s, %d events' % (label, len(d)))
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'direction_%s.png' % column[6:]), dpi=150)
    plt.close(fig)


def plot_direction_fits(sel, outdir):
    fig, ax = plt.subplots(figsize=(8, 6))
    for column, label in FITS:
        angles = sel[sel[column] >= 0][column]
        if len(angles) == 0:
            continue
        ax.hist(angles, bins=60, range=(0, 90), histtype='step', lw=1.5,
                label='%s, mean %.1f deg' % (label, angles.mean()))
    ax.set_xlabel('angle to the z axis of the detector [deg]')
    ax.set_ylabel('events')
    ax.set_title('The three direction fits')
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'direction_fits.png'), dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.strip().split('\n')[0])
    parser.add_argument('directory', help='directory with the neutron_events csv files')
    parser.add_argument('-o', '--output', default='figures', help='where the plots go')
    args = parser.parse_args()

    data = load(args.directory)
    print('\nevents with a deposit   %9d' % len(data))
    print('liquid selected         %9d' % data['lqSel'].sum())
    print('paddle selected         %9d' % data['p1Sel'].sum())
    print('both selected           %9d' % data['bothSel'].sum())

    tof = data[(data['bothSel'] == 1) & (data['dt'] > 0.1)]
    sel = tof[(tof['KE_MeV'] > KE_MIN) & (tof['KE_MeV'] < KE_MAX)]
    print('with a time difference  %9d' % len(tof))
    print('energy %g to %g MeV  %9d' % (KE_MIN, KE_MAX, len(sel)))
    if len(sel) == 0:
        sys.exit('no event left, nothing to plot')

    print('\ndt      median %7.2f ns' % sel['dt'].median())
    print('energy  median %7.1f MeV' % sel['KE_MeV'].median())
    for column, label in FITS:
        angles = sel[sel[column] >= 0][column]
        if len(angles):
            print('%-10s mean %5.1f deg, rms %5.1f deg'
                  % (label, angles.mean(), angles.std()))

    os.makedirs(args.output, exist_ok=True)
    plot_dt(tof, args.output)
    plot_ke(sel, args.output)
    plot_pe_vs_ke(sel, args.output)
    for column, label in FITS:
        plot_direction(sel, column, label, args.output)
    plot_direction_fits(sel, args.output)
    print('\nplots written to ' + args.output)


if __name__ == '__main__':
    main()
