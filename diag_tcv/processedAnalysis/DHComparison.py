#%%
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend

#sweep 6 quite close

a=CorrelationAnalysis(82547, numDemod=False)
prepDataH = a.prepare_coherence_for_plot(6, x_norm='rho_s', add_pt_zero=False, retdata=True)

a=CorrelationAnalysis(82615, numDemod=False)
prepDataD = a.prepare_coherence_for_plot(6, x_norm='rho_s', add_pt_zero=False, retdata=True)

#%%
fig, ax = plot_1d([], [], grid=True)
ax.scatter(prepDataD['plateau1']['delta'], prepDataD['plateau1']['fit_maxspectralcoh'], label='D', color='blue', marker='o')
ax.scatter(prepDataH['plateau1']['delta'], prepDataH['plateau1']['fit_maxspectralcoh'], label='H', color='red', marker='^')

my_text(ax, 0.1,0.9, r'$\rho_s$ = {:.2f}'.format(prepDataD['plateau1']['rho_s_loc']), fontsize=12, color='blue')
my_text(ax, 0.1,0.7, r'$\rho_s$ = {:.2f}'.format(prepDataH['plateau1']['rho_s_loc']), fontsize=12, color='red')

my_text(ax, 0.3,0.9, r'$\rho$ = {:.2f}'.format(prepDataD['plateau1']['rho_loc']), fontsize=12, color='blue')
my_text(ax, 0.3,0.7, r'$\rho$ = {:.2f}'.format(prepDataH['plateau1']['rho_loc']), fontsize=12, color='red')

ax.set_xlabel(r'$\Delta$ [$\rho_s$]')
ax.set_ylabel('Coherence')
ax.set_yscale('log')
ax.set_ylim(0.1,1.1)
my_legend(ax, loc='lower right')
plt.tight_layout()
# %%
fig, ax = plot_1d([], [], grid=True)
ax.scatter(prepDataD['plateau2']['delta'], prepDataD['plateau2']['fit_maxspectralcoh'], label='D', color='blue', marker='o')
ax.scatter(prepDataH['plateau2']['delta'], prepDataH['plateau2']['fit_maxspectralcoh'], label='H', color='red', marker='^')

my_text(ax, 0.1,0.9, r'$\rho_s$ = {:.2f}'.format(prepDataD['plateau2']['rho_s_loc']), fontsize=12, color='blue')
my_text(ax, 0.1,0.7, r'$\rho_s$ = {:.2f}'.format(prepDataH['plateau2']['rho_s_loc']), fontsize=12, color='red')

my_text(ax, 0.3,0.9, r'$\rho$ = {:.2f}'.format(prepDataD['plateau2']['rho_loc']), fontsize=12, color='blue')
my_text(ax, 0.3,0.7, r'$\rho$ = {:.2f}'.format(prepDataH['plateau2']['rho_loc']), fontsize=12, color='red')

ax.set_xlabel(r'$\Delta$ [$\rho_s$]')
ax.set_ylabel('Coherence')
ax.set_yscale('log')
ax.set_ylim(0.1,1.1)
my_legend(ax, loc='lower right')
plt.tight_layout()

#%% IF APPLICABLE

fig, ax = plot_1d([], [], grid=True)
ax.scatter(prepDataD['plateau3']['delta'], prepDataD['plateau3']['fit_maxspectralcoh'], label='D', color='blue', marker='o')
ax.scatter(prepDataH['plateau3']['delta'], prepDataH['plateau3']['fit_maxspectralcoh'], label='H', color='red', marker='^')

my_text(ax, 0.1,0.9, r'$\rho_s$ = {:.2f}'.format(prepDataD['plateau3']['rho_s_loc']), fontsize=12, color='blue')
my_text(ax, 0.1,0.7, r'$\rho_s$ = {:.2f}'.format(prepDataH['plateau3']['rho_s_loc']), fontsize=12, color='red')

my_text(ax, 0.3,0.9, r'$\rho$ = {:.2f}'.format(prepDataD['plateau3']['rho_loc']), fontsize=12, color='blue')
my_text(ax, 0.3,0.7, r'$\rho$ = {:.2f}'.format(prepDataH['plateau3']['rho_loc']), fontsize=12, color='red')

ax.set_xlabel(r'$\Delta$ [$\rho_s$]')
ax.set_ylabel('Coherence')
ax.set_yscale('log')
ax.set_ylim(0.1,1.1)
my_legend(ax, loc='lower right')
plt.tight_layout()
# %%
