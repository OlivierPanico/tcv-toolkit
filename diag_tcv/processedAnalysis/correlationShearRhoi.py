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
'''
Objective:
 - Compute first and second slopes of Deuterium discharges at different NBI powers
'''
import pandas as pd 
data_path = '/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/'

fig_path = '/home/panico/figuresThesis/img/'


df_nbi = pd.read_csv(data_path+'correlationLengthDeuteriumNbiSpectralFitRhoi.csv')
df_ech = pd.read_csv(data_path+'correlationLengthDeuteriumEcrhSpectralFitRhoi.csv')

def plot_rho_rho_s(save=False):
    # NBI colorbar
    NB1 = pd.to_numeric(df_nbi['NB1']).values
    unique_vals = np.unique(NB1)
    # Create a discrete colormap using ListedColormap
    cmap = plt.get_cmap("PuBuGn", len(unique_vals))  # Get a colormap with N discrete colors
    norm = BoundaryNorm(boundaries=np.append(unique_vals - 0.5, unique_vals[-1] + 0.5), ncolors=len(unique_vals))

    # ECH colorbar
    ech = pd.to_numeric(df_ech['ECH']).values
    unique_vals_ech = np.unique(ech)
    # Create a discrete colormap using ListedColormap
    # cmap_ech = plt.get_cmap("Purples", len(unique_vals_ech))  # Get a colormap with N discrete colors
    norm_ech = BoundaryNorm(boundaries=np.append(unique_vals_ech - 0.5, unique_vals_ech[-1] + 0.5), ncolors=len(unique_vals_ech))

    colors = ['plum', 'mediumvioletred', 'blueviolet', 'indigo']
    cmap_name = 'custom1'
    n_bin = 4
    # Create a ListedColormap with those colors
    # custom_cmap = ListedColormap(colors)
    custom_cmap = LinearSegmentedColormap.from_list(cmap_name, colors, N=n_bin)

    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=True)
    sc = ax.scatter(df_nbi['rho'], df_nbi['rho_i']*10, c=NB1, s=120, cmap=cmap, norm=norm, marker='o', edgecolors='black', label='NBI')
    sc_ech = ax.scatter(df_ech['rho'], df_ech['rho_i']*10, c=ech,s=120, cmap=custom_cmap, norm=norm_ech, marker='d', edgecolors='black', label='ECH')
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

    # cbar_ech = plt.colorbar(sc_ech, ax=ax, ticks=unique_vals_ech)
    # cbar_ech.set_label('ECH')

    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$\rho_s$ [$mm$]')
    ax.set_title('Larmor radius')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    if save:
        plt.savefig(fig_path + 'correlationShear_rhoRho_s.pdf', bbox_inches='tight')
        
        




        
        
def plot_lc_laval(save=False):
    y1_lc = df_ech['lc']
    y2_lc = df_ech['lcplus']
    ymean_lc = (y1_lc+y2_lc)/2
    yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_ech['lcerr']+df_ech['lcpluserr']
    yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_ech['lcerr']+df_ech['lcpluserr']

    fig, ax = plot_1d([] ,[], grid=True)
    ax.errorbar(df_ech['rho'], df_ech['laval'], yerr=df_ech['lavalerr'],c='xkcd:amethyst', mec='xkcd:amethyst', marker='o', fillstyle='none', linestyle='' , label=r'$L_a$')
    ax.errorbar(df_ech['rho'], (df_ech['lc']+df_ech['lcplus'])/2, yerr=[yerr_min_lc,yerr_max_lc], c='xkcd:amethyst', marker='^', linestyle='' , label=r'$l_c$')
    my_legend(ax, loc='upper right', fontsize='16')
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$L$ [$\rho_s$]')
    # plt.title('correlation lengths rho_s')
    ax.set_xlim(0.75,1.02)
    ax.set_ylim(0,15)
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax.set_title('ECH')
    # my_text(ax, 0.1, 0.9, 'ECH')
    if save:
        plt.savefig(fig_path + 'correlationShear_lcLavalEch.pdf', bbox_inches='tight')

    fig, ax = plot_1d([] ,[], grid=True)
    ax.errorbar(df_nbi['rho'], df_nbi['laval'], yerr=df_nbi['lavalerr'], c='teal',  mec='teal', marker='o', fillstyle='none', linestyle='', label=r'$L_a$')
    ax.errorbar(df_nbi['rho'], (df_nbi['lc']+df_nbi['lcplus'])/2, yerr=df_nbi['lcerr']+df_nbi['lcpluserr'], c='teal', marker='^', linestyle='' , label=r'$L_c$')
    my_legend(ax, loc='upper right', fontsize='16')
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$L$ [$\rho_s$]')
    # plt.title('correlation lengths rho_s')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    ax.set_xlim(0.75,1.02)
    ax.set_ylim(0,15)
    ax.set_title('NBI')
    # my_text(ax, 0.1, 0.9, 'NBI')
    if save:
        plt.savefig(fig_path + 'correlationShear_lcLavalNbi.pdf', bbox_inches='tight')
        
        
        
def plot_correl_vperp_ECH(save=False):     
    a = CorrelationAnalysis(82612, numDemod=False)
    velocity_prof_82612_3 = a.get_velocity_isweep(3, retdata=True)
    velocity_prof_82612_5 = a.get_velocity_isweep(5, retdata=True)

    a = CorrelationAnalysis(82611, numDemod=False)
    velocity_prof_82611_3 = a.get_velocity_isweep(3, retdata=True)
    velocity_prof_82611_4 = a.get_velocity_isweep(4, retdata=True)
    velocity_prof_82611_5 = a.get_velocity_isweep(5, retdata=True)


    fig, axs = prep_multiple_subplots(2,1, axgrid=[0,1], figsize=(8,8), sharex=True)

    # colors = plt.cm.Dark2(np.linspace(0, 1, 6))
    colors = plt.cm.plasma(np.linspace(0, 1, 4))

    # colors = ['plum', 'mediumvioletred', 'blueviolet', 'indigo']
    axs[0].errorbar(velocity_prof_82611_3['rho_psi'], velocity_prof_82611_3['v_perp'],   color=colors[0], marker='o', linewidth=0.5, label='ECH = 590 kW')
    # ax.errorbar(velocity_prof_82611_4['rho_psi'], velocity_prof_82611_4['v_perp'], color='green', marker='s', linewidth=0.5)
    axs[0].errorbar(velocity_prof_82611_5['rho_psi'], velocity_prof_82611_5['v_perp'],   color=colors[1], marker='^', linewidth=0.5, label='ECH = 810 kW')
    axs[0].errorbar(velocity_prof_82612_3['rho_psi'], velocity_prof_82612_3['v_perp'], label='ECH = 890 kW', color=colors[2], marker='s', linewidth=0.5)
    axs[0].errorbar(velocity_prof_82612_5['rho_psi'], velocity_prof_82612_5['v_perp'], label='ECH = 1180 kW', color=colors[3], marker='d', linewidth=0.5)

    my_legend(axs[0], loc='upper left', ncols=2, fontsize="16")
    # axs[0].set_xlabel(r'$\rho$')
    axs[0].set_ylabel(r'$v_\perp$ $[m/s]$')
    axs[0].axhline(0, color='black', linestyle='--')
    axs[0].axvline(1, color='black', linestyle='--')
    axs[0].set_xlim(0.83,1.02)
    axs[0].set_ylim(-2.1e3,500)
    axs[0].ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    ech = pd.to_numeric(df_ech['ECH']).values
    unique_vals_ech = np.unique(ech)
    marker_list = ['o', '^', 's', 'd']

    for i in range(len(unique_vals_ech)):
        df_loc = df_ech[ech==unique_vals_ech[i]]
        
        y1_lc = df_loc['lc']
        y2_lc = df_loc['lcplus']
        ymean_lc = (y1_lc+y2_lc)/2
        yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_loc['lcerr']+df_loc['lcpluserr']
        yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_loc['lcerr']+df_loc['lcpluserr']

        xerr = np.zeros((2, len(df_loc['lc'])))
        xerr[1] = df_loc['rho_hop_err_plus'].values
        xerr[0] = df_loc['rho_hop_err_minus'].values
        # if df_loc['laval'].notna().any():
            # ax.errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker='o', linestyle='' , color=colors[i])
        axs[1].errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker='*', linestyle='' , color=colors[i], markersize=12)
        axs[1].errorbar(df_loc['rho'], ymean_lc, yerr=[yerr_min_lc,yerr_max_lc], marker=marker_list[i], linestyle='' , color=colors[i], mfc=colors[i], mec='black', markersize=12)


        # axs[1].scatter(df_loc['rho'], df_loc['laval'], s=120, marker='+', color=colors[i])
        # axs[1].scatter(df_loc['rho'], ymean_lc, s=120, marker=marker_list[i], color=colors[i], facecolor=colors[i], edgecolor='black')

    # my_legend(ax, loc='upper left', ncols=2)
    # my_legend(axs[1], loc='upper right', fontsize="16")
    axs[1].set_xlabel(r'$\rho$')
    axs[1].set_ylabel(r'$l_c$ ; $L_a$ [$\rho_s$]')
    axs[1].axvline(1, color='black', linestyle='--')
    axs[1].set_ylim(0,8)
    axs[1].plot([],[], color='black', marker='o', label=r'$l_c$')
    axs[1].plot([],[], color='black', marker='*', label=r'$L_a$')
    axs[0].set_title('Velocity shear & correlation lengths', fontsize=18)

    # for i in range(len(unique_vals_ech)):
    #     df_loc = df_ech[ech==unique_vals_ech[i]]
        
        
    #     if df_loc['laval'].notna().any():
    #         axs[2].errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker=marker_list[i], linestyle='' , color=colors[i])
    #     # axs[1].errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker='o', linestyle='' , color=colors[i], label='ECH = {} kW'.format(unique_vals_ech[i]))
    
    # # my_legend(ax, loc='upper left', ncols=2)
    # axs[2].set_xlabel(r'$\rho$')
    # axs[2].set_ylabel(r'$L_a$ [$\rho_s$]')
    # axs[2].axvline(1, color='black', linestyle='--')
    # axs[2].set_ylim(0,10)

    if save:
        plt.savefig(fig_path + 'correlationShear_correlVperpEch.pdf', bbox_inches='tight')


def plot_correl_NBI(save=False):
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

    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=False)
    sc = ax.scatter(df_nbi['rho'], ymean_lc, c=NB1, s=120, cmap=cmap_nbi, norm=norm_nbi, marker='^', edgecolor='black')
    sc = ax.scatter(df_nbi['rho'], df_nbi['laval'], c=NB1, s=120, cmap=cmap_nbi, norm=norm_nbi, marker='+')
    cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
    cbar.set_label('NB1')

    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$l_c$ ; $L_a$   [$\rho_s$]')
    ax.scatter([],[], color='black', marker='^', label=r'$l_c$')
    ax.scatter([],[], color='black', marker='+', label=r'$L_a$')
    my_legend(ax, loc='upper center', fontsize='16')
    ax.set_title('Correlation length as a function of NBI power')
    ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    plt.tight_layout()
    if save:
        plt.savefig(fig_path + 'correlationShear_correlNbi.pdf', bbox_inches='tight')
    
    fig, ax = plot_1d([] ,[], grid=True)
    sc=ax.scatter(df_nbi['rho'], df_nbi['Caval'], c=NB1, cmap=cmap_nbi, norm=norm_nbi, edgecolor='black', s=120)
    cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
    cbar.set_label('NB1')
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'max. correlation beg. avalanche')
    ax.set_ylim(0,1)
    ax.set_title('Importance of the avalanche')
    plt.tight_layout()
    if save:
        plt.savefig(fig_path + 'correlationShear_correlNbiCaval.pdf', bbox_inches='tight')


 
 
 
 
#%%
    my_legend(axs[0], loc='upper left', ncols=2, fontsize="14")
    # axs[0].set_xlabel(r'$\rho$')
    axs[0].set_ylabel(r'$v_\perp$')
    axs[0].axhline(0, color='black', linestyle='--')
    axs[0].axvline(1, color='black', linestyle='--')
    axs[0].set_xlim(0.83,1.02)
    axs[0].set_ylim(-2.1e3,500)
    axs[0].ticklabel_format(axis='y', style='sci', scilimits=(0,0))

    ech = pd.to_numeric(df_ech['ECH']).values
    unique_vals_ech = np.unique(ech)
    marker_list = ['o', '^', 's', 'd']

    for i in range(len(unique_vals_ech)):
        df_loc = df_ech[ech==unique_vals_ech[i]]
        
        xerr = np.zeros((2, len(df_loc['lc'])))
        xerr[1] = df_loc['rho_hop_err_plus'].values
        xerr[0] = df_loc['rho_hop_err_minus'].values
        # if df_loc['laval'].notna().any():
            # ax.errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker='o', linestyle='' , color=colors[i])
        axs[1].errorbar(df_loc['rho'], df_loc['laval'], yerr=df_loc['lavalerr'], marker='+', linestyle='' , color=colors[i])
        axs[1].errorbar(df_loc['rho'], (df_loc['lc']+df_loc['lcplus'])/2, yerr=df_loc['lcerr']+df_loc['lcpluserr'], marker=marker_list[i], linestyle='' , color=colors[i])

    # my_legend(ax, loc='upper left', ncols=2)
    axs[1].set_xlabel(r'$\rho$')
    axs[1].set_ylabel(r'$l_c$ ; $L_a$ [$\rho_s$]')
    axs[1].axvline(1, color='black', linestyle='--')
    axs[1].set_ylim(0,8)
    axs[1].plot([],[], color='black', marker='o', label=r'$l_c$')
    axs[1].plot([],[], color='black', marker='+', label=r'$L_a$')
    
    
#%%

def plot_vperp_nbi_ech_ohmic(save=False):
    a = CorrelationAnalysis(82607, numDemod=True)
    velocity_82607_5 = a.get_velocity_isweep(5, retdata=True)

    a = CorrelationAnalysis(82615, numDemod=True)
    velocity_82615_4 = a.get_velocity_isweep(4, retdata=True)

    a = CorrelationAnalysis(81065, numDemod=True)
    velocity_81069_6 = a.get_velocity_isweep(6, retdata=True)


    a = CorrelationAnalysis(82611, numDemod=True)
    velocity_82611_3 = a.get_velocity_isweep(3, retdata=True)
    
    a = CorrelationAnalysis(82612, numDemod=True)
    velocity_prof_82612_5 = a.get_velocity_isweep(5, retdata=True)
    

    fig, ax = plot_1d([] ,[], grid=True, constrained_layout=True)
    ax.errorbar(velocity_82615_4['rho_psi'], velocity_82615_4['v_perp'], yerr=velocity_82615_4['dv_perp'], color='red',marker='o', linestyle='', linewidth=0.5, label=r'#{} ; sweep {}'.format(82615, 4))
    ax.errorbar(velocity_82607_5['rho_psi'], velocity_82607_5['v_perp'], yerr=velocity_82607_5['dv_perp'], color='blue',marker='o', linestyle='',linewidth=0.5, label=r'#{} ; sweep {}'.format(82607, 5))

    ax.errorbar(velocity_82611_3['rho_psi'], velocity_82611_3['v_perp'], yerr=velocity_82611_3['dv_perp'], color='purple',marker='d', linestyle='', linewidth=0.5, label=r'#{} ; sweep {}'.format(82611, 3))
    # ax.errorbar(velocity_prof_82612_5['rho_psi'], velocity_prof_82612_5['v_perp'], yerr=velocity_prof_82612_5['dv_perp'], color='k',marker='^', linestyle='', linewidth=0.5, label=r'#{} ; sweep {}'.format(82612, 5))
    ax.errorbar(velocity_81069_6['rho_psi'], velocity_81069_6['v_perp'], yerr=velocity_81069_6['dv_perp'], color='green',marker='^', linestyle='', linewidth=0.5, label=r'#{} ; sweep {}'.format(81065, 6))

    bbox={'facecolor': 'none', 'edgecolor': 'none', 'pad': 3.0}
    # my_legend(ax, loc='upper right', fontsize='12')
    my_text(ax, 0.33, 0.08, 'Ohmic', color='green', bbox=bbox)
    my_text(ax, 0.12, 0.43, 'ECH-590 kW', color='purple', bbox=bbox)
    my_text(ax, 0.26, 0.56, 'NB1-167 kW', color='blue', bbox=bbox)
    my_text(ax, 0.52, 0.87, 'NB1-406 kW', color='red', bbox=bbox)
    ax.set_xlabel(r'$\rho_{hop}$')
    ax.set_ylabel(r'$v_\perp$ [m/s]')
    ax.set_title('Perpendicular velocity')
    ax.axhline(0, color='black', linestyle='--', linewidth=1)
    ax.axvline(1, color='black', linestyle='--', linewidth=1)
    ax.set_ylim(-2.8e3,3e3)
    ax.set_xlim(0.7,1.01)
    if save:
        plt.savefig(fig_path + 'correlationShear_vperpNbiEchOhmic.pdf', bbox_inches='tight')
        




def plot_prof_nbi_ech_ohmic(save=False):
    axs = plot_profiles_comparison([82615, 82607, 82611, 81065 ], [1.05, 1.35,0.75, 1.1], label_list = ['NB1-406 kW', 'NB1-167 kW', 'ECH-590 kW', 'Ohmic'], 
                             plot_err=True, tavg=0.1, rhomin = 0.3, rhomax=1, title_on=False, markersize=12, elinewidth=0.5, linewidth=4)   

    axs[1,0].ticklabel_format(axis='y', style='plain', scilimits=(0,0))
    if save:
        plt.savefig(fig_path + 'correlationShear_profNbiEchOhmic.pdf', bbox_inches='tight')

    colors = ['red', 'blue', 'purple', 'green']
    markerlist = ['o', 'o', 'd', '^']
    list_label = ['NB1-406 kW', 'NB1-167 kW', 'ECH-590 kW', 'Ohmic']
    
    # fig, ax = prep_multiple_subplots(2, 1, figsize=None, axgrid=[0,1], constrained_layout=True, sharex=True, sharey=False)
    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)
    for i,line in enumerate(axs[1, 0].get_lines()):
        ax.plot(line.get_xdata(), line.get_ydata(), label=line.get_label(), marker=markerlist[i], color=colors[i], markevery=5)
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$v_{\phi}$ [km/s]')
    ax.set_title(r'Toroidal velocity')
    ax.ticklabel_format(axis='y', style='plain')
    # ax.set_xlim(0.7,1.01)
    fig.tight_layout()
    if save:
        plt.savefig(fig_path + 'profNbiEchOhmic_vphi.pdf', bbox_inches='tight')

    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)
    for i,line in enumerate(axs[1, 1].get_lines()):
        ax.plot(line.get_xdata(), line.get_ydata(), label=line.get_label(), marker=markerlist[i], color=colors[i], markevery=5)
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$T_{i}$ [keV]')
    ax.set_title(r'Ion temperature')
    ax.ticklabel_format(axis='y', style='plain')
    # ax.set_xlim(0.7,1.01)
    fig.tight_layout()
    if save:
        plt.savefig(fig_path + 'profNbiEchOhmic_Ti.pdf', bbox_inches='tight')

    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)
    for i,line in enumerate(axs[0, 0].get_lines()):
        ax.plot(line.get_xdata(), line.get_ydata(),  marker=markerlist[i], color=colors[i], markevery=1, label=list_label[i])
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$n_{e}$ [$10^{19} \ m^{-3}$]')
    ax.set_title(r'Density')
    ax.ticklabel_format(axis='y', style='plain')
    # ax.set_xlim(0.7,1.01)
    my_legend(ax)
    fig.tight_layout()
    if save:
        plt.savefig(fig_path + 'profNbiEchOhmic_ne.pdf', bbox_inches='tight')
    
    fig, ax = plot_1d([], [], grid=True, constrained_layout=False)
    for i,line in enumerate(axs[0, 1].get_lines()):
        ax.plot(line.get_xdata(), line.get_ydata(), label=line.get_label(), marker=markerlist[i], color=colors[i], markevery=1)
    ax.set_xlabel(r'$\rho$')
    ax.set_ylabel(r'$T_{e}$ [keV]')
    ax.set_title(r'Electron temperature')
    # ax.set_xlim(0.7,1.01)
    fig.tight_layout()
    if save:
        plt.savefig(fig_path + 'profNbiEchOhmic_Te.pdf', bbox_inches='tight')
        



# %%

    # if save:
    #     plt.savefig(fig_path + 'correlationShear_profNbiEchOhmic.pdf', bbox_inches='tight')

    # colors = ['red', 'blue', 'purple', 'green']
    # markerlist = ['o', 'o', 'd', '^']
    # list_label = ['NB1-406 kW', 'NB1-167 kW', 'ECH-590 kW', 'Ohmic']
