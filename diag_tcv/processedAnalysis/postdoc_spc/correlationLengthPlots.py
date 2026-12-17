#%%

from DBS.beamtracing.DBSbeam import _DBSbeam
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
from diag_tcv.shotAnalysis.dischargeInfoMdsObject import plot_profiles_comparison
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend, prep_multiple_subplots
from matplotlib.colors import Normalize, BoundaryNorm
from matplotlib.cm import ScalarMappable
from matplotlib.colors import ListedColormap, LinearSegmentedColormap

import pandas as pd 

data_path= '/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
# df_nbi = pd.read_csv(data_path+'correlationLengthDeuteriumPostdocspc.csv')
# df_ech = pd.read_csv(data_path+'correlationLengthDeuteriumPostdocspcECH.csv')

#Method correlation
df_nbi_amp_D = pd.read_csv(data_path+'AmpCorrelationLengthDeuteriumPostdocspc.csv')
df_ech_amp_D = pd.read_csv(data_path+'AmpcorrelationLengthDeuteriumPostdocspcECH.csv')

df_nbi_D = pd.read_pickle(data_path+'PmusCorrelationLengthDeuteriumPostdocspc.pkl')
df_ech_D = pd.read_pickle(data_path+'PmuscorrelationLengthDeuteriumPostdocspcECH.pkl')

#Only high quality avalanches: aval_quality == 0:
df_nbi_D_aval1 = df_nbi_D[df_nbi_D['aval_quality']<2]
df_ech_D_aval1 = df_ech_D[df_ech_D['aval_quality']<2]



#I want to select shots where the mean of kperp_ref is below 4 and where the max of kperp_hop is below 4, the min of kperp_hop is above 2
df_nbi_D_low_kperp = df_nbi_D_aval1[df_nbi_D_aval1['k_perp_ref'].apply(lambda x: np.mean(x)<4)]
df_nbi_D_low_kperp = df_nbi_D_low_kperp[df_nbi_D_low_kperp['k_perp_hop'].apply(lambda x: np.max(x)<4)]
df_nbi_D_low_kperp = df_nbi_D_low_kperp[df_nbi_D_low_kperp['k_perp_hop'].apply(lambda x: np.min(x)>2)]

# df_ech_D_low_kperp = df_ech_D_aval1[df_ech_D_aval1['k_perp_ref'].apply(lambda x: np.mean(x)<4)]
# df_ech_D_low_kperp = df_ech_D_low_kperp[df_ech_D_low_kperp['k_perp_hop'].apply(lambda x: np.max(x)<4)]


#Hydrogen shots
# df_nbi_H = pd.read_csv(data_path+'AmpCorrelationLengthHydrogenNBIPostdocspc.csv')
# df_ech_H = pd.read_csv(data_path+'AmpCorrelationLengthHydrogenECHPostdocspc.csv')

# %%
def plot_correl_NBI(df_nbi, printOhmic=True, plotAval=True, plotCorrel=True, plotErrors=True, norm='rho_s', ax=None, save=False):
    """
    Plot turbulence correlation length vs rho for different NBI powers.

    Parameters
    ----------
    printOhmic : bool
        If False, skip data points with NB1 == 0 (Ohmic).
    printAvalanches : bool
        If True, overplot avalanche size data.
    plotErrors : bool
        If False, do not plot error bars.
    norm : str
        'rho_s' (default), 'cm', or 'rho_i'
    save : bool
        If True, save the figure.
    """

    # --- data arrays (ensure numpy arrays for broadcasting) ---
    NB1 = pd.to_numeric(df_nbi['NB1']).values
    rho = pd.to_numeric(df_nbi['rho']).values
    rho_s = pd.to_numeric(df_nbi['rho_s']).values
    #rho_i = np.asarray(df_nbi['rho_i'])

    # mean and asymmetric errors as numpy arrays
    y1_lc = pd.to_numeric(df_nbi['lc']).values
    y2_lc = pd.to_numeric(df_nbi['lcplus']).values
    ymean_lc = (y1_lc + y2_lc) / 2.0
    yerr_max_lc = np.abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + pd.to_numeric(df_nbi['lcerr']).values + pd.to_numeric(df_nbi['lcpluserr']).values
    yerr_min_lc = np.abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + pd.to_numeric(df_nbi['lcerr']).values + pd.to_numeric(df_nbi['lcpluserr']).values
    yerr_lc = np.array([yerr_min_lc, yerr_max_lc])  # shape (2, N)

    # avalanche length
    yaval = pd.to_numeric(df_nbi['laval']).values 
    yavalerr = pd.to_numeric(df_nbi['lavalerr']).values
    

    # --- normalization handling ---
    if norm == 'cm':
        ymean = ymean_lc * rho_s
        yerr = yerr_lc * rho_s[np.newaxis, :]
        yaval = yaval * rho_s
        yavalerr = yavalerr * rho_s
        y_label = r'$l_c$ [cm]'
    # elif norm == 'rho_i':
    #     ymean = ymean_lc * rho_s / rho_i
    #     yerr = yerr_lc * (rho_s / rho_i)[np.newaxis, :]
    #     y_label = r'$l_c$ [$\rho_i$]'
    else:
        ymean = ymean_lc
        yerr = yerr_lc
        y_label = r'$l_c$ [$\rho_s$]'

    # --- choose which NB values to include in the color scale ---
    unique_vals_nbi = np.unique(NB1)
    if printOhmic:
        vals_for_cbar = unique_vals_nbi
    else:
        vals_for_cbar = unique_vals_nbi[unique_vals_nbi != 0]

    # If theres no non-zero NBI (edge case), fall back to full set
    if vals_for_cbar.size == 0:
        vals_for_cbar = unique_vals_nbi

    # build a discrete colormap and matching BoundaryNorm from the values we want shown
    ncolors = len(vals_for_cbar)
    cmap_nbi = plt.get_cmap("plasma", ncolors)  # discrete
    # boundaries run from v-0.5 to v+0.5 so midpoints are exactly the integer values
    boundaries = np.append(vals_for_cbar - 0.5, vals_for_cbar[-1] + 0.5)
    norm_nbi = BoundaryNorm(boundaries=boundaries, ncolors=ncolors)


    # --- plotting ---
    if ax is not None:
        fig = ax.figure
    else:
        fig, ax = plot_1d([], [], grid=True, constrained_layout=False)

    # Errorbars per NBI value (colored by bin index)
    for i, v in enumerate(vals_for_cbar):
        # if user excluded ohmic and v==0 will not be in vals_for_cbar; safe either way
        mask = NB1 == v
        if mask.sum() == 0:
            continue
        if plotErrors:
            if plotCorrel:
                ax.errorbar(rho[mask],
                            ymean[mask],
                            yerr=yerr[:, mask],
                            fmt='none',
                            ecolor=cmap_nbi(i),
                            capsize=5,
                            alpha=0.7)
            if plotAval:
                ax.errorbar(rho[mask],
                            yaval[mask],
                            yerr=yavalerr[mask],
                            fmt='none',
                            ecolor=cmap_nbi(i),
                            capsize=5,
                            alpha=0.7,
                            marker='x',
                            linestyle='none')
               
               

    # Scatter: either include or exclude NB1==0
    scatter_mask = np.ones_like(NB1, dtype=bool) if printOhmic else (NB1 != 0)

    if plotCorrel:
        sc = ax.scatter(rho[scatter_mask],
                        ymean[scatter_mask],
                        c=NB1[scatter_mask],
                        s=40,
                        cmap=cmap_nbi,
                        norm=norm_nbi,
                        marker='o',
                        edgecolor='black')
    if plotAval:
        sc = ax.scatter(rho[scatter_mask],
                             yaval[scatter_mask],
                             c=NB1[scatter_mask],
                             s=60,
                             cmap=cmap_nbi,
                             norm=norm_nbi,
                             marker='x',
                             edgecolor='black')

    # --- Colorbar: ticks at midpoints of each colorbox, no boundary/minor ticks ---
    midpoints = 0.5 * (boundaries[:-1] + boundaries[1:])
    cbar = plt.colorbar(sc, ax=ax, boundaries=boundaries, ticks=midpoints)
    # ensure labels show the actual NBI values (keeps order)
    cbar.set_ticklabels([f"{v:g}" for v in vals_for_cbar])

    # remove small ticks between colors: disable/minor ticks and set tick length to desired
    cbar.ax.tick_params(which='both', length=4)     # major ticks length
    cbar.ax.tick_params(which='minor', length=0)    # no minor ticks
    # Also remove ticks at boundaries: ensure only midpoints are set
    cbar.set_ticks(midpoints)                       # re-assert only midpoints

    cbar.set_label('NB1 [kW]')

    # --- labels / finish ---
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(y_label)
    ax.set_title('Correlation length as a function of NBI power')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0, 0))
    #ax.set_ylim(bottom=0
    #plt.tight_layout()

    if save:
        plt.savefig(fig_path + f'correlationShear_correlNbi_{norm}.pdf', bbox_inches='tight')


    #plot Caval as a function of rho and colorcode with NBI
    fig2, ax2 = None, None
    if plotAval:
        fig2, ax2 = plot_1d([], [], grid=True, constrained_layout=False)
        Caval = pd.to_numeric(df_nbi['Caval']).values
        Cavalerr = pd.to_numeric(df_nbi['Cavalerr']).values
        for i, v in enumerate(vals_for_cbar):
            # if user excluded ohmic and v==0 will not be in vals_for_cbar; safe either way
            mask = NB1 == v
            if mask.sum() == 0:
                continue
            if plotErrors:
                ax2.errorbar(rho[mask],
                            Caval[mask],
                            yerr=Cavalerr[mask],
                            fmt='none',
                            ecolor=cmap_nbi(i),
                            capsize=5,
                            alpha=0.7)
        sc = ax2.scatter(rho[scatter_mask],
                        Caval[scatter_mask],
                        c=NB1[scatter_mask],
                        s=40,
                        cmap=cmap_nbi,
                        norm=norm_nbi,
                        marker='o',
                        edgecolor='black')
        # --- Colorbar: ticks at midpoints of each colorbox, no boundary/minor ticks ---
        midpoints = 0.5 * (boundaries[:-1] + boundaries[1:])
        cbar = plt.colorbar(sc, ax=ax2, boundaries=boundaries, ticks=midpoints)
        # ensure labels show the actual NBI values (keeps order)
        cbar.set_ticklabels([f"{v:g}" for v in vals_for_cbar])
        ax2.set_xlabel(r'$\rho$')
        ax2.set_ylabel(r'$C_{aval}$ [$\rho_s$]')
        ax2.set_title('Avalanche beginning correlation')

    return fig, ax, fig2, ax2


def plot_correl_ECH(df_ech, printOhmic=True, plotAval=True, plotCorrel=True, plotErrors=True, norm='rho_s', ax=None, save=False):


    # --- data arrays (ensure numpy arrays for broadcasting) ---
    ECH = pd.to_numeric(df_ech['ECH']).values
    rho = pd.to_numeric(df_ech['rho']).values
    rho_s = pd.to_numeric(df_ech['rho_s']).values
    #rho_i = np.asarray(df_ech['rho_i'])

    # mean and asymmetric errors as numpy arrays
    y1_lc = pd.to_numeric(df_ech['lc']).values
    y2_lc = pd.to_numeric(df_ech['lcplus']).values
    ymean_lc = (y1_lc + y2_lc) / 2.0
    yerr_max_lc = np.abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_ech['lcerr'].values + df_ech['lcpluserr'].values
    yerr_min_lc = np.abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_ech['lcerr'].values + df_ech['lcpluserr'].values
    yerr_lc = np.array([yerr_min_lc, yerr_max_lc])  # shape (2, N)

    # avalanche length
    yaval = pd.to_numeric(df_ech['laval']).values
    yavalerr = pd.to_numeric(df_ech['lavalerr']).values
    

    # --- normalization handling ---
    if norm == 'cm':
        ymean = ymean_lc * rho_s
        yerr = yerr_lc * rho_s[np.newaxis, :]
        yaval = yaval * rho_s
        yavalerr = yavalerr * rho_s
        y_label = r'$l_c$ [cm]'
    # elif norm == 'rho_i':
    #     ymean = ymean_lc * rho_s / rho_i
    #     yerr = yerr_lc * (rho_s / rho_i)[np.newaxis, :]
    #     y_label = r'$l_c$ [$\rho_i$]'
    else:
        ymean = ymean_lc
        yerr = yerr_lc
        y_label = r'$l_c$ [$\rho_s$]'

    # --- choose which ECH values to include in the color scale ---
    unique_vals_ech = np.unique(ECH)
    if printOhmic:
        vals_for_cbar = unique_vals_ech
    else:
        vals_for_cbar = unique_vals_ech[unique_vals_ech != 0]

    # If theres no non-zero ECH (edge case), fall back to full set
    if vals_for_cbar.size == 0:
        vals_for_cbar = unique_vals_ech

    # build a discrete colormap and matching BoundaryNorm from the values we want shown
    ncolors = len(vals_for_cbar)
    cmap_ech = plt.get_cmap("plasma", ncolors)  # discrete
    # boundaries run from v-0.5 to v+0.5 so midpoints are exactly the integer values
    boundaries = np.append(vals_for_cbar - 0.5, vals_for_cbar[-1] + 0.5)
    norm_ech = BoundaryNorm(boundaries=boundaries, ncolors=ncolors)


    # --- plotting ---
    if ax is not None:
        fig = ax.figure
    else:
        fig, ax = plot_1d([], [], grid=True, constrained_layout=False)

    # Errorbars per NBI value (colored by bin index)
    for i, v in enumerate(vals_for_cbar):
        # if user excluded ohmic and v==0 will not be in vals_for_cbar; safe either way
        mask = ECH == v
        if mask.sum() == 0:
            continue
        if plotErrors:
            if plotCorrel:
                ax.errorbar(rho[mask],
                            ymean[mask],
                            yerr=yerr[:, mask],
                            fmt='none',
                            ecolor=cmap_ech(i),
                            capsize=5,
                            alpha=0.7)
            if plotAval:
                ax.errorbar(rho[mask],
                            yaval[mask],
                            yerr=yavalerr[mask],
                            fmt='none',
                            ecolor=cmap_ech(i),
                            capsize=5,
                            alpha=0.7,
                            marker='x',
                            linestyle='none')
               
               

    # Scatter: either include or exclude ECH==0
    scatter_mask = np.ones_like(ECH, dtype=bool) if printOhmic else (ECH != 0)

    if plotCorrel:
        sc = ax.scatter(rho[scatter_mask],
                        ymean[scatter_mask],
                        c=ECH[scatter_mask],
                        s=40,
                        cmap=cmap_ech,
                        norm=norm_ech,
                        marker='o',
                        edgecolor='black')
    if plotAval:
        sc = ax.scatter(rho[scatter_mask],
                         yaval[scatter_mask],
                         c=ECH[scatter_mask],
                         s=60,
                         cmap=cmap_ech,
                         norm=norm_ech,
                         marker='x',
                         edgecolor='black')

    # --- Colorbar: ticks at midpoints of each colorbox, no boundary/minor ticks ---
    midpoints = 0.5 * (boundaries[:-1] + boundaries[1:])
    cbar = plt.colorbar(sc, ax=ax, boundaries=boundaries, ticks=midpoints)
    # ensure labels show the actual ECH values (keeps order)
    cbar.set_ticklabels([f"{v:g}" for v in vals_for_cbar])

    # remove small ticks between colors: disable/minor ticks and set tick length to desired
    cbar.ax.tick_params(which='both', length=4)     # major ticks length
    cbar.ax.tick_params(which='minor', length=0)    # no minor ticks
    # Also remove ticks at boundaries: ensure only midpoints are set
    cbar.set_ticks(midpoints)                       # re-assert only midpoints

    cbar.set_label('ECH [kW]')

    # --- labels / finish ---
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(y_label)
    ax.set_title('Correlation length as a function of ECH power')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0, 0))
    #ax.set_ylim(bottom=0
    #plt.tight_layout()

    if save:
        plt.savefig(fig_path + f'correlationShear_correlEch_{norm}.pdf', bbox_inches='tight')


    #plot Caval as a function of rho and colorcode with ECH
    fig2, ax2 = None, None
    if plotAval:
        fig2, ax2 = plot_1d([], [], grid=True, constrained_layout=False)
        Caval = pd.to_numeric(df_ech['Caval']).values
        Cavalerr = pd.to_numeric(df_ech['Cavalerr']).values
        for i, v in enumerate(vals_for_cbar):
            # if user excluded ohmic and v==0 will not be in vals_for_cbar; safe either way
            mask = ECH == v
            if mask.sum() == 0:
                continue
            if plotErrors:
                ax2.errorbar(rho[mask],
                            Caval[mask],
                            yerr=Cavalerr[mask],
                            fmt='none',
                            ecolor=cmap_ech(i),
                            capsize=5,
                            alpha=0.7)
        sc = ax2.scatter(rho[scatter_mask],
                        Caval[scatter_mask],
                        c=ECH[scatter_mask],
                        s=40,
                        cmap=cmap_ech,
                        norm=norm_ech,
                        marker='o',
                        edgecolor='black')
        # --- Colorbar: ticks at midpoints of each colorbox, no boundary/minor ticks ---
        midpoints = 0.5 * (boundaries[:-1] + boundaries[1:])
        cbar = plt.colorbar(sc, ax=ax2, boundaries=boundaries, ticks=midpoints)
        # ensure labels show the actual NBI values (keeps order)
        cbar.set_ticklabels([f"{v:g}" for v in vals_for_cbar])
        ax2.set_xlabel(r'$\rho$')
        ax2.set_ylabel(r'$C_{aval}$ [$\rho_s$]')
        ax2.set_title('Avalanche beginning correlation')

    return fig, ax, fig2, ax2
    
        
#%%
# Plot the short correlation length as a function of the local gradient 

def plot_correl_gradient(df_nbi, save=False):
    y1_lc = pd.to_numeric(df_nbi['lc']).values
    y2_lc = pd.to_numeric(df_nbi['lcplus']).values
    ymean_lc = (y1_lc+y2_lc)/2
    yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_nbi['lcerr'].values + df_nbi['lcpluserr'].values
    yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_nbi['lcerr'].values + df_nbi['lcpluserr'].values
    rho_s = df_nbi['rho_s']
    yerr_lc = np.array([yerr_min_lc, yerr_max_lc])
    dn_dr_n_loc = df_nbi['dn_dr_loc']
    
    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=False)
    ax.errorbar(dn_dr_n_loc, ymean_lc, yerr=yerr_lc, fmt='o', ecolor='black', capsize=5, alpha=0.7)
    ax.set_xlabel(r'$\nabla n_e$ [$10^{19} m^{-4}$]')
    ax.set_ylabel(r'$l_c$ [$\rho_s$]')
    ax.set_title('Correlation length as a function of local density gradient')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax.set_ylim(bottom=0)
    plt.tight_layout()
    
    #Plot avalanche length as a function of density gradient
    fig2, ax2 = plot_1d([] ,[], grid=True, constrained_layout=False)
    yaval = pd.to_numeric(df_nbi['laval']).values
    yavalerr = pd.to_numeric(df_nbi['lavalerr']).values
    ax2.errorbar(dn_dr_n_loc, yaval, yerr=yavalerr, fmt='o', ecolor='black', capsize=5, alpha=0.7)
    ax2.set_xlabel(r'$\nabla n_e$ [$10^{19} m^{-4}$]')
    ax2.set_ylabel(r'$l_{aval}$ [$\rho_s$]')
    ax2.set_title('Avalanche size as a function of local density gradient')
    ax2.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax2.set_ylim(bottom=0)
    plt.tight_layout()
    
    #Plot Caval as a function of density gradient
    fig3, ax3 = plot_1d([] ,[], grid=True, constrained_layout=False)
    Caval = pd.to_numeric(df_nbi['Caval']).values
    Cavalerr = pd.to_numeric(df_nbi['Cavalerr']).values
    ax3.errorbar(dn_dr_n_loc, Caval, yerr=Cavalerr, fmt='o', ecolor='black', capsize=5, alpha=0.7)
    ax3.set_xlabel(r'$\nabla n_e$ [$10^{19} m^{-4}$]')
    ax3.set_ylabel(r'$C_{aval}$ [$\rho_s$]')
    ax3.set_title('Avalanche beginning correlation as a function of local density gradient')
    ax3.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax3.set_ylim(bottom=0, top=1)
    plt.tight_layout()
    
    
    if save:
        plt.savefig(fig_path + 'correlationShear_correlGradient.pdf', bbox_inches='tight')




#%% PLOT KPERP AND KHOP 

def plot_kperp(df_ech_D_aval1):
    n = len(df_ech_D_aval1)

    cmap = plt.cm.viridis
    colors = cmap(np.linspace(0, 1, n))

    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)


    for color, row in zip(colors, df_ech_D_aval1.itertuples()):
        label = f"{row.shot}-{row.sweep}-{row.plateau}"
        ax.plot(row.k_perp_ref, color=color, label=label)
        # ax.plot(row.k_perp_ref*row.rho_s, color=color, label=label)

    ax.set_xlabel('Frequency index')
    ax.set_ylabel(r'$k_\perp \rho_s$')
    ax.set_title('reference channel')
    ax.legend(fontsize='small', loc='upper right', bbox_to_anchor=(1.3, 1))


    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)

    for color, row in zip(colors, df_ech_D_aval1.itertuples()):
        label = f"{row.shot}-{row.sweep}-{row.plateau}"
        ax.plot(row.k_perp_hop, color=color, label=label)
        # ax.plot(row.k_perp_hop*row.rho_s, color=color, label=label)

    ax.set_xlabel('Frequency index')
    ax.set_ylabel(r'$k_\perp \rho_s$')
    ax.set_title('hopping channel')
    ax.legend(fontsize='small', loc='upper right', bbox_to_anchor=(1.3, 1))



# %%

#%% PLOT rho_s and rho_i 
def plot_rho_rho_s(df_nbi,df_ech, save=False):
  
    
    
    # NBI colorbar
    NB1 = pd.to_numeric(df_nbi['NB1']).values
    unique_vals = np.unique(NB1)
    # Create a discrete colormap using ListedColormap
    cmap = plt.get_cmap("PuBuGn", len(unique_vals))  # Get a colormap with N discrete colors
    norm = BoundaryNorm(boundaries=np.append(unique_vals - 0.5, unique_vals[-1] + 0.5), ncolors=len(unique_vals))



    # ECH colorbar
    ech = pd.to_numeric(df_ech['ECH']).values
    unique_vals_ech = np.unique(ech)
    vals_for_cbar = unique_vals_ech
    ncolors = len(vals_for_cbar)

    # Create a discrete colormap using ListedColormap
    # cmap_ech = plt.get_cmap("Purples", len(unique_vals_ech))  # Get a colormap with N discrete colors
    # boundaries run from v-0.5 to v+0.5 so midpoints are exactly the integer values
    boundaries = np.append(vals_for_cbar - 0.5, vals_for_cbar[-1] + 0.5)
    norm_ech = BoundaryNorm(boundaries=boundaries, ncolors=ncolors)
    
    colors = ['plum', 'mediumvioletred', 'blueviolet', 'indigo']
    cmap_name = 'custom1'
    n_bin = 4
    # Create a ListedColormap with those colors
    # custom_cmap = ListedColormap(colors)
    custom_cmap = LinearSegmentedColormap.from_list(cmap_name, colors, N=n_bin)

    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=True)
    sc = ax.scatter(df_nbi['rho'], df_nbi['rho_s']*10, c=NB1, s=120, cmap=cmap, norm=norm, marker='o', edgecolors='black', label='NBI')
    sc_ech = ax.scatter(df_ech['rho'], df_ech['rho_s']*10, c=ech,s=120, cmap=custom_cmap, norm=norm_ech, marker='d', edgecolors='black', label='ECH')
    my_legend(ax, loc='upper right')
    ## Colorbar NBI
    cbarnbi = plt.colorbar(sc, ax=ax, ticks=[], shrink=1, aspect=20)#, pad=-0.04)
    cbarnbi.ax.xaxis.set_label_position('top')
    cbarnbi.ax.xaxis.set_ticks_position('top')  # Move the ticks to the top as well
    cbarnbi.ax.set_xlabel('NB1', labelpad=10, ha='center')  # Re-set label with proper alignment

    ##Colorbar ECH
    cbar_ech = plt.colorbar(sc_ech, ax=ax, ticks=[], shrink=1, aspect=20)
    cbar_ech.ax.xaxis.set_label_position('top')
    cbar_ech.ax.xaxis.set_ticks_position('top')  # Move the ticks to the top as well
    cbar_ech.ax.set_xlabel('ECH', labelpad=10, ha='center')  # Re-set label with proper alignment


    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$\rho_s$ [$mm$]')
    ax.set_title('Larmor radius')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    if save:
        plt.savefig(fig_path + 'correlationShear_rhoRho_s.pdf', bbox_inches='tight')



#%%
# DEPRECATED
def plot_correl_NBI(printOhmic=True, save=False):
    NB1 = pd.to_numeric(df_nbi['NB1']).values
    unique_vals_nbi = np.unique(NB1)
    # Create a discrete colormap using ListedColormap
    cmap_nbi = plt.get_cmap("plasma", len(unique_vals_nbi))  # Get a colormap with N discrete colors
    norm_nbi = BoundaryNorm(boundaries=np.append(unique_vals_nbi - 0.5, unique_vals_nbi[-1] + 10), ncolors=len(unique_vals_nbi))
        

    y1_lc = df_nbi['lc']
    y2_lc = df_nbi['lcplus']
    ymean_lc = (y1_lc+y2_lc)/2
    yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_nbi['lcerr']+df_nbi['lcpluserr']
    yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_nbi['lcerr']+df_nbi['lcpluserr']
    rho_s = df_nbi['rho_s']
    yerr_lc = np.array([yerr_min_lc, yerr_max_lc])
    
    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=False)
    #I want to errorbar and the errorbar tip of the color of the NB1
    for i, val in enumerate(unique_vals_nbi):
        mask = NB1 == val
        #I want an option to not plot if nbi is equal to 0
        if val == 0:
            continue
        ax.errorbar(df_nbi['rho'][mask], ymean_lc[mask], yerr=yerr_lc[:,mask], fmt='none', ecolor=cmap_nbi(i), capsize=5, alpha=0.7)

    #I want an option to not plot the scatters if nbi is equal to 0
    sc = ax.scatter(df_nbi['rho'], ymean_lc, c=NB1, s=40, cmap=cmap_nbi, norm=norm_nbi, marker='o', edgecolor='black')
    #sc = ax.scatter(df_nbi['rho'], df_nbi['laval'], c=NB1, s=120, cmap=cmap_nbi, norm=norm_nbi, marker='+')
    cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
    cbar.set_label('NB1')
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$l_c$ [$\rho_s$]')
    # ax.scatter([],[], color='black', marker='+', label=r'$l_c$')
    # ax.scatter([],[], color='black', marker='+', label=r'$L_a$')
    
    # my_legend(ax, loc='upper center', fontsize='16')
    ax.set_title('Correlation length as a function of NBI power')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax.set_ylim(bottom=0)
    plt.tight_layout()
    if save:
        plt.savefig(fig_path + 'correlationShear_correlNbi.pdf', bbox_inches='tight')



def plot_both(printOhmic=True, plotErrors=True, norm='rho_s', save=False):
    fig, axs = prep_multiple_subplots(1,2, figsize=(12,5), sharey=True)
    ax_nbi = axs[0]
    ax_ech = axs[1]
    plot_correl_NBI(printOhmic=printOhmic, plotErrors=plotErrors, norm=norm, ax=ax_nbi, save=save)
    plot_correl_ECH(printOhmic=printOhmic, plotErrors=plotErrors, norm=norm, ax=ax_ech, save=save)
    ax_nbi.set_title('NBI')
    ax_ech.set_title('ECH')
    if save:
        plt.savefig(fig_path + f'correlationShear_correlBoth_{norm}.pdf', bbox_inches='tight')

def plot_correl_ECH_each_heating(df_ech, plotErrors=True, norm='rho_s', save=False):
    '''
    I want to separate each ECH power in a different subplot
    '''

    ECH = pd.to_numeric(df_ech['ECH']).values
    rho = np.asarray(df_ech['rho'])
    rho_s = np.asarray(df_ech['rho_s'])
    # Get unique ECH values
    unique_vals_ech = np.unique(ECH)
    print(unique_vals_ech)
    
    fig, axs = prep_multiple_subplots(1, len(unique_vals_ech), figsize=(5*len(unique_vals_ech),5), sharey=True)


    # mean and asymmetric errors as numpy arrays
    y1_lc = np.asarray(df_ech['lc'])
    y2_lc = np.asarray(df_ech['lcplus'])
    ymean_lc = (y1_lc + y2_lc) / 2.0
    yerr_max_lc = np.abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + np.asarray(df_ech['lcerr']) + np.asarray(df_ech['lcpluserr'])
    yerr_min_lc = np.abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + np.asarray(df_ech['lcerr']) + np.asarray(df_ech['lcpluserr'])
    yerr_lc = np.array([yerr_min_lc, yerr_max_lc])  # shape (2, N)
    # --- normalization handling ---
    if norm == 'cm':
        ymean = ymean_lc * rho_s
        yerr = yerr_lc * rho_s[np.newaxis, :]
        y_label = r'$l_c$ [cm]'
    # elif norm == 'rho_i':
    #     ymean = ymean_lc * rho_s / rho_i
    #     yerr = yerr_lc * (rho_s / rho_i)[np.newaxis, :]
    #     y_label = r'$l_c$ [$\rho_i$]'
    else:
        ymean = ymean_lc
        yerr = yerr_lc
        y_label = r'$l_c$ [$\rho_s$]'
    cmap = plt.get_cmap("plasma", len(unique_vals_ech))  # discrete
    
    for i, val in enumerate(unique_vals_ech):
        ax = axs[i]
        ax.grid()
        ax.set_xlim(0.75, 1.01)
        ax.axvline(1, color='black', linestyle='--', alpha=1)
        mask = ECH == val
        color = cmap(i)
        if mask.sum() == 0:
            continue
        if plotErrors:
            ax.errorbar(rho[mask],
                        ymean[mask],
                        yerr=yerr[:, mask],
                        fmt='none',
                        ecolor=color,
                        capsize=5,
                        alpha=0.7)
        sc = ax.scatter(rho[mask],
                        ymean[mask],
                        c=ECH[mask],
                        s=40,
                        cmap='plasma',
                        marker='^',
                        edgecolor='black')
        ax.set_xlabel(r'$\rho$')
        if i == 0:
            ax.set_ylabel(y_label)
        ax.set_title(f'ECH = {val} kW')
        ax.ticklabel_format(axis='y', style='plain', scilimits=(0, 0))
        #ax.set_ylim(bottom=0
  
    if save:
        plt.savefig(fig_path + f'correlationShear_correlEch_each_{norm}.pdf', bbox_inches='tight')
