"""Figures of the radial compressor map (CompressorRadialMeanLine.generate_map), 2026-12-25."""

import matplotlib.pyplot as plt
import numpy as np


def compressor_map_plot(df, operating_point=None, n_labels=5, figsize=(14, 5.5), dpi=150):
    """
    Left : pressure ratio P_ex/P_su (static exit / total inlet) against the mass flow, speed lines and contours of the
           total-to-static efficiency. Right: shaft power against the mass flow.

    df              : map at ONE inlet state (DataFrame of generate_map)
    operating_point : dict(m_dot= [kg/s], P_su= [Pa], P_ex= [Pa], W_dot= [W]), drawn on both plots (optional)
    n_labels        : number of speeds named in the legend
    The left end of the lines is the smallest mass flow computed (m_min of generate_map), NOT the surge limit.
    Returns fig, (ax_ratio, ax_power).
    """
    if df['P_su'].nunique() > 1 or df['T_su'].nunique() > 1:
        raise ValueError("compressor_map_plot: the map has several inlet states, select one first")

    # Regular grid (speed, position t on the speed line), complete lines only
    lines = []
    for N, line in df.groupby('N_rot'):
        if line['converged'].all():
            lines.append(line.sort_values('t'))
    if len(lines) < 2:
        raise ValueError("compressor_map_plot: at least 2 complete speed lines are needed")
    m_dot = np.array([line['m_dot'] for line in lines])
    ratio = np.array([line['P_ex_calc']/line['P_su'] for line in lines])
    eta = np.array([line['eta_is'] for line in lines])
    power = np.array([line['W_dot'] for line in lines])/1e3

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=figsize, dpi=dpi, constrained_layout=True)

    # Efficiency contours, closer to each other near the maximum
    top = np.floor(eta.max()*100)/100
    levels = np.sort(top - np.array([0.4, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0.0]))
    filled = ax1.contourf(m_dot, ratio, eta, levels=levels, cmap='viridis', extend='both')
    fig.colorbar(filled, ax=ax1, label='Total-to-static isentropic efficiency [-]', ticks=levels, format='%.2f')

    # Speed lines
    named = np.unique(np.linspace(0, len(lines) - 1, n_labels).round().astype(int))
    colors = plt.get_cmap('viridis')(np.linspace(0, 0.9, len(lines)))
    for k, line in enumerate(lines):
        ax1.plot(m_dot[k], ratio[k], color='k', lw=1)
        if k in named:
            speed = line['N_rot'].iloc[0]
            ax1.annotate(f"{speed:.0f} rpm", (m_dot[k, 0], ratio[k, 0]), fontsize=7, ha='right', va='bottom')
            ax2.plot(m_dot[k], power[k], color=colors[k], lw=2, label=f"{speed:.0f} rpm")
    ax1.plot(m_dot[:, -1], ratio[:, -1], 'k--', lw=1.5, label='Choking')

    if operating_point is not None:
        ratio_op = operating_point['P_ex']/operating_point['P_su']
        ax1.plot(operating_point['m_dot'], ratio_op, 'o', ms=8, mfc='w', mec='k', ls='none', label='Operating point')
        ax2.plot(operating_point['m_dot'], operating_point['W_dot']/1e3, 'o', ms=8, mfc='w', mec='k', ls='none')

    ax1.set_ylabel('Pressure ratio P_ex/P_su [-]')
    ax2.set_ylabel('Shaft power [kW]')
    for ax in (ax1, ax2):
        ax.set_xlabel('Mass flow [kg/s]')
        ax.spines[['top', 'right']].set_visible(False)
    ax1.set_xlim(m_dot.min() - 0.15*np.ptp(m_dot), m_dot.max() + 0.03*np.ptp(m_dot))
    ax1.legend(frameon=False, fontsize=8)
    ax2.grid(True, alpha=0.3)
    ax2.legend(frameon=False, fontsize=8)
    return fig, (ax1, ax2)
