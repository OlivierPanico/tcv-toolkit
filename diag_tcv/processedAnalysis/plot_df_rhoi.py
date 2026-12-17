#%%

from DBS.beamtracing.DBSbeam import _DBSbeam
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend
from matplotlib.colors import Normalize, BoundaryNorm
from matplotlib.cm import ScalarMappable
'''
Objective:
 - Compute first and second slopes of Deuterium discharges at different NBI powers
'''
import pandas as pd

# df_nbi = pd.read_csv('correlationLengthDeuteriumNbiSpectral.csv')
# df_ech = pd.read_csv('correlationLengthDeuteriumEcrhSpectral.csv')


# df_nbi = pd.read_csv('correlationLengthDeuteriumNbiTime.csv')
# df_ech = pd.read_csv('correlationLengthDeuteriumEcrhTime.csv')


df_nbi = pd.read_csv('correlationLengthDeuteriumNbiSpectralFitRhoi.csv')
df_ech = pd.read_csv('correlationLengthDeuteriumEcrhSpectralFitRhoi.csv')

#%%
#%% Rho s vs Rho
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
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
ax.set_ylabel(r'$\rho_i$ [mm]')
ax.set_title('ion Larmor radius')
ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
# plt.tight_layout()
# Show the plot
plt.show()


#%% Correlation and avalanche ECH
y1_lc = df_ech['lc']
y2_lc = df_ech['lcplus']
ymean_lc = (y1_lc+y2_lc)/2
yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc)) + df_ech['lcerr']+df_ech['lcpluserr']
yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) + df_ech['lcerr']+df_ech['lcpluserr']

fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_ech['rho'], df_ech['laval'], yerr=df_ech['lavalerr'],c='xkcd:amethyst', mec='xkcd:amethyst', marker='o', fillstyle='none', linestyle='' , label=r'$L_a$')
ax.errorbar(df_ech['rho'], (df_ech['lc']+df_ech['lcplus'])/2, yerr=[yerr_min_lc,yerr_max_lc], c='xkcd:amethyst', marker='^', linestyle='' , label=r'$l_c$')
my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
# plt.title('correlation lengths rho_s')
ax.set_xlim(0.75,1.02)
ax.set_ylim(0,15)
ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))


fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_nbi['rho'], df_nbi['laval'], yerr=df_nbi['lavalerr'], c='teal',  mec='teal', marker='o', fillstyle='none', linestyle='', label=r'$L_a$')
ax.errorbar(df_nbi['rho'], (df_nbi['lc']+df_nbi['lcplus'])/2, yerr=df_nbi['lcerr']+df_nbi['lcpluserr'], c='teal', marker='^', linestyle='' , label=r'$L_c$')
# my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
# plt.title('correlation lengths rho_s')
ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))
ax.set_xlim(0.75,1.02)
ax.set_ylim(0,15)


#%% 

ech = pd.to_numeric(df_ech['ECH']).values
unique_vals_ech = np.unique(ech)
# Create a discrete colormap using ListedColormap
cmap_ech = plt.get_cmap("jet", len(unique_vals_ech))  # Get a colormap with N discrete colors
norm_ech = BoundaryNorm(boundaries=np.append(unique_vals_ech - 0.5, unique_vals_ech[-1] + 0.5), ncolors=len(unique_vals_ech))

fig, ax = plot_1d([] ,[], grid=True)
sc = ax.scatter(df_ech['rho'], ((df_ech['lc']+df_ech['lcplus'])/2), c=ech, cmap=cmap_ech, norm=norm_ech, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_ech)
cbar.set_label('ECH')
plt.title('Correlation length')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
# ax.set_ylim(0,7)
# ax.set_xlim(0.95, 1.02)

fig, ax = plot_1d([] ,[], grid=True)
sc = ax.scatter(df_ech['rho'], df_ech['laval'], c=ech, cmap=cmap_ech, norm=norm_ech, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_ech)
cbar.set_label('ECH')
plt.title('Avalanche length')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
# ax.set_ylim(0,7)




fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_ech['rho'], df_ech['laval']*df_ech['rho_i'], yerr=df_ech['lavalerr']*df_ech['rho_i'], marker='o', linestyle='' , label=r'$L_a$')
ax.errorbar(df_ech['rho'], df_ech['rho_i']*(df_ech['lc']+df_ech['lcplus'])/2, yerr=df_ech['lcerr']*df_ech['rho_i']+df_ech['lcpluserr']*df_ech['rho_i'], marker='^', linestyle='' , label=r'$L_c$')
my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$cm$]')
plt.title('correlation lengths cm')


fig, ax = plot_1d([] ,[], grid=True)
ax.scatter(df_ech['rho'], df_ech['Caval'], c=ech, cmap=cmap_ech, norm=norm_ech)
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_ech)
cbar.set_label('ECH')
plt.title('Beginning avalanche slope')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
ax.set_ylim(0,1)
#%%
sorted_df = df_ech.sort_values(by='rho')
x=sorted_df['rho']
y1_lc=sorted_df['lc']
y2_lc=sorted_df['lcplus']
ymean_lc = (y1_lc+y2_lc)/2
yerr_max_lc = abs(ymean_lc - np.maximum(y1_lc, y2_lc))
yerr_min_lc = abs(ymean_lc - np.minimum(y1_lc, y2_lc)) 
mincurve_lc = np.minimum(y1_lc, y2_lc)
maxcurve_lc = np.maximum(y1_lc, y2_lc)


wherenotnan = sorted_df['laval'].notna().values
xlaval = sorted_df['rho'][wherenotnan]
laval = sorted_df['laval'][wherenotnan]
lavalerr = sorted_df['lavalerr'][wherenotnan]

fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(x, ymean_lc, yerr=[yerr_min_lc, yerr_max_lc],color='blue', marker='o', linestyle='' , label=r'$l_c$')
ax.errorbar(xlaval, laval, yerr=lavalerr, color='red', marker='d', linestyle='' , label=r'$l_a$')
# ax.fill_between(x, mincurve_lc, maxcurve_lc, color='skyblue', alpha=0.4, zorder=0)
# ax.fill_between(xlaval, laval-lavalerr, laval+lavalerr, color='salmon', alpha=0.4, zorder=0)
my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylim(0,17)
ax.set_ylabel(r'$L$ [$\rho_s$]')
ax.ticklabel_format(axis='y', style='plain', scilimits=(0,0))


#%% Correlation length NBI
NB1 = pd.to_numeric(df_nbi['NB1']).values
unique_vals_nbi = np.unique(NB1)
# Create a discrete colormap using ListedColormap
cmap_nbi = plt.get_cmap("jet", len(unique_vals_nbi))  # Get a colormap with N discrete colors
norm_nbi = BoundaryNorm(boundaries=np.append(unique_vals_nbi - 0.5, unique_vals_nbi[-1] + 0.5), ncolors=len(unique_vals_nbi))


fig, ax = plot_1d([] ,[], grid=True)
sc = ax.scatter(df_nbi['rho'], ((df_nbi['lc']+df_nbi['lcplus'])/2), c=NB1, cmap=cmap_nbi, norm=norm_nbi, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
cbar.set_label('NB1')
plt.title('Correlation length')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
ax.set_ylim(0,7)

fig, ax = plot_1d([] ,[], grid=True)
sc = ax.scatter(df_nbi['rho'], df_nbi['laval'], c=NB1, cmap=cmap_nbi, norm=norm_nbi, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
cbar.set_label('NB1')
plt.title('Avalanche length')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
# ax.set_xlim(0.93, 0.98)


fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_nbi['rho'], df_nbi['laval'], yerr=df_nbi['lavalerr'], marker='o', linestyle='' , label=r'$L_a$')
ax.errorbar(df_nbi['rho'], (df_nbi['lc']+df_nbi['lcplus'])/2, yerr=df_nbi['lcerr']+df_nbi['lcpluserr'], marker='^', linestyle='' , label=r'$L_c$')
my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
plt.title('correlation lengths rho_s')



fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_nbi['rho'], df_nbi['laval']*df_nbi['rho_i'], yerr=df_nbi['lavalerr']*df_nbi['rho_i'], marker='o', linestyle='' , label=r'$L_a$')
ax.errorbar(df_nbi['rho'], df_nbi['rho_i']*(df_nbi['lc']+df_nbi['lcplus'])/2, yerr=df_nbi['lcerr']*df_nbi['rho_i']+df_nbi['lcpluserr']*df_nbi['rho_i'], marker='^', linestyle='' , label=r'$L_c$')
my_legend(ax, loc='upper right')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$cm$]')
plt.title('correlation lengths cm')


fig, ax = plot_1d([] ,[], grid=True)
sc=ax.scatter(df_nbi['rho'], df_nbi['Caval'], c=NB1, cmap=cmap_nbi, norm=norm_nbi)
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals_nbi)
cbar.set_label('NB1')
plt.title('Beginning avalanche slope')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
ax.set_ylim(0,1)



df_nbi_loc = df_nbi[(df_nbi['rho'] >0.94) & (df_nbi['rho'] < 1.02)]
fig, ax = plot_1d([] ,[], grid=True)
ax.plot(df_nbi_loc['NB1'], df_nbi_loc['laval'], linestyle='', marker='o', label='laval')

#%% Comparison NBI / ECH

fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_nbi['rho'], df_nbi['laval'], yerr=df_nbi['lavalerr'], marker='o', color='red', linestyle='' , label=r'$NBI$')
ax.errorbar(df_ech['rho'], df_ech['laval'], yerr=df_ech['lavalerr'], marker='D', color='blue', linestyle='' , label=r'$ECH$')
my_legend(ax, loc='upper left')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
plt.title('correlation lengths rho_s')


fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_nbi['rho'], (df_nbi['lc']+df_nbi['lcplus'])/2, yerr=df_nbi['lcerr']+df_nbi['lcpluserr'], marker='o', color='red', linestyle='' , label=r'$NBI$')
ax.errorbar(df_ech['rho'], (df_ech['lc']+df_ech['lcplus'])/2, yerr=df_ech['lcerr']+df_ech['lcpluserr'], marker='D', color='blue', linestyle='' , label=r'$ECH$')
my_legend(ax, loc='upper left')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L$ [$\rho_s$]')
plt.title('lc rho_s')




#%%
fig, ax = plot_1d([] ,[], grid=True)
ax.errorbar(df_ech['rho'], df_ech['laval']/df_ech['lc'], color='blue',marker='D', linestyle='' , label=r'ech')
ax.errorbar(df_nbi['rho'], df_nbi['laval']/df_nbi['lc'], color='red', marker='o', linestyle='' , label=r'nbi')
my_legend(ax, loc='upper left')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$L_a/L_c$ ')
plt.title('avalanche lengths in units of correlation lengths')


#%% DEPRECATED
#%%


NB1 = pd.to_numeric(df_nbi['NB1']).values
unique_vals = np.unique(NB1)
# Create a discrete colormap using ListedColormap
cmap = plt.get_cmap("jet", len(unique_vals))  # Get a colormap with N discrete colors
norm = BoundaryNorm(boundaries=np.append(unique_vals - 0.5, unique_vals[-1] + 0.5), ncolors=len(unique_vals))

# sepdf = df_nbi[(df_nbi['rho'] <0.9) ]
# plt.errorbar(sepdf['rho'], (sepdf['lc']) *sepdf['rho_i'], sepdf['lcerr'], linestyle='', marker='o')

fig, ax = plot_1d([] ,[], grid=True)
# sc = ax.scatter(df_nbi['rho'], df_nbi['laval'], c=NB1, cmap=cmap, norm=norm)
sc = ax.scatter(df_nbi['rho'], ((df_nbi['lc']+df_nbi['lcplus'])/2) , c=NB1, cmap=cmap, norm=norm, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals)
cbar.set_label('NB1')
ax.set_ylim(0,7)


sepdf = df_nbi[(df_nbi['rho'] >0.95) ]
NB1 = pd.to_numeric(sepdf['NB1']).values
unique_vals = np.unique(NB1)
# Create a discrete colormap using ListedColormap
cmap = plt.get_cmap("jet", len(unique_vals))  # Get a colormap with N discrete colors
norm = BoundaryNorm(boundaries=np.append(unique_vals - 0.5, unique_vals[-1] + 0.5), ncolors=len(unique_vals))

fig, ax = plt.subplots()
sc = ax.scatter(sepdf['lc'], sepdf['laval'], c=NB1, cmap=cmap, norm=norm, marker='s')
cbar = plt.colorbar(sc, ax=ax, ticks=unique_vals)
cbar.set_label('NB1')


# fig, ax = plot_1d([] ,[], grid=True)
# ax.plot(df_nbi['rho'], df_nbi['lc'], linestyle='', marker='o')
