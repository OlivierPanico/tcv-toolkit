#%% 
from dataAnalysis.utils.plot_utils import prep_multiple_subplots, plot_1d, plot_2d, get_cmap_list, my_legend, my_text

from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis


def plot_correlation_comparison(dataD, dataH, x_norm='cm', ax=None):

    fig, ax = plot_1d([], [], grid=True)
    ax.plot(dataD['plateau0']['delta'], dataD['plateau0']['maxcorr'], color='blue', marker='o', linestyle='none', label='Deuterium')
    ax.plot(dataH['plateau0']['delta'], dataH['plateau0']['maxcorr'], color='red', marker='o', linestyle='none', label='Hydrogen')
    my_legend(ax, loc='lower right')
    if x_norm == 'cm':
        ax.set_xlabel(r'$\Delta$ (cm)')
    elif x_norm == 'rho_s':
        ax.set_xlabel(r'$\Delta$ ($\rho_s$)')
    elif x_norm == 'rho_i':
        ax.set_xlabel(r'$\Delta$ ($\rho_i$)')
    else:
        ax.set_xlabel(r'$\Delta$')
    ax.set_ylabel('max correlation')
    ax.set_yscale('log')
    my_text(ax, 0.1, 0.85, r'$\rho = $'+ '{:.2f}'.format(dataD['plateau0']['rho_loc']), color='blue')
    my_text(ax, 0.1, 0.7, r'$\rho = $'+ '{:.2f}'.format(dataH['plateau0']['rho_loc']), color='red')
    
    fig, ax = plot_1d([], [], grid=True)
    ax.plot(dataD['plateau1']['delta'], dataD['plateau1']['maxcorr'], color='blue', marker='o', linestyle='none', label='Deuterium')
    ax.plot(dataH['plateau1']['delta'], dataH['plateau1']['maxcorr'], color='red', marker='o', linestyle='none', label='Hydrogen')
    my_legend(ax, loc='lower right')
    if x_norm == 'cm':
        ax.set_xlabel(r'$\Delta$ (cm)')
    elif x_norm == 'rho_s':
        ax.set_xlabel(r'$\Delta$ ($\rho_s$)')
    elif x_norm == 'rho_i':
        ax.set_xlabel(r'$\Delta$ ($\rho_i$)')
    else:
        ax.set_xlabel(r'$\Delta$')
    ax.set_ylabel('max correlation')
    ax.set_yscale('log')
    my_text(ax, 0.1, 0.85, r'$\rho = $'+ '{:.2f}'.format(dataD['plateau1']['rho_loc']), color='blue')
    my_text(ax, 0.1, 0.7, r'$\rho = $'+ '{:.2f}'.format(dataH['plateau1']['rho_loc']), color='red')
    
    fig, ax = plot_1d([], [], grid=True)
    ax.plot(dataD['plateau2']['delta'], dataD['plateau2']['maxcorr'], color='blue', marker='o', linestyle='none', label='Deuterium')
    ax.plot(dataH['plateau2']['delta'], dataH['plateau2']['maxcorr'], color='red', marker='o', linestyle='none', label='Hydrogen')
    my_legend(ax, loc='lower right')
    if x_norm == 'cm':
        ax.set_xlabel(r'$\Delta$ (cm)')
    elif x_norm == 'rho_s':
        ax.set_xlabel(r'$\Delta$ ($\rho_s$)')
    elif x_norm == 'rho_i':
        ax.set_xlabel(r'$\Delta$ ($\rho_i$)')
    else:
        ax.set_xlabel(r'$\Delta$')
    ax.set_ylabel('max correlation')
    ax.set_yscale('log')
    my_text(ax, 0.1, 0.85, r'$\rho = $'+ '{:.2f}'.format(dataD['plateau2']['rho_loc']), color='blue')
    my_text(ax, 0.1, 0.7, r'$\rho = $'+ '{:.2f}'.format(dataH['plateau2']['rho_loc']), color='red')

    return


#%% 
x_norm = 'rho_i'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82611)
prepData = a.prepare_coherence_for_plot(6, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82549)
prepData2 = b.prepare_coherence_for_plot(5, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)
#%% 
x_norm = 'rho_i'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82611)
prepData = a.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82549)
prepData2 = b.prepare_coherence_for_plot(3, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)

#%%
x_norm = 'rho_i'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82612)
prepData = a.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82563)
prepData2 = b.prepare_coherence_for_plot(3, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)

#%%

x_norm = 'rho_i'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82612)
prepData = a.prepare_coherence_for_plot(6, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82563)
prepData2 = b.prepare_coherence_for_plot(5, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)

#%%
##########################################################
##########################################################
##########################################################
# NBI heated plasmas
##########################################################
##########################################################
##########################################################
# %%

x_norm = 'cm'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(81065)
prepData = a.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(80940)
prepData2 = b.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)


#%%

x_norm = 'rho_i'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(81065)
prepData = a.prepare_coherence_for_plot(9, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(80949)
prepData2 = b.prepare_coherence_for_plot(9, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)



#%% 
x_norm = 'cm'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82615)
prepData = a.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82547)
prepData2 = b.prepare_coherence_for_plot(3, x_norm=x_norm, retdata=True)

plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)






# %%
x_norm = 'cm'  # 'rho_s', 'rho_i', 'cm'
a = CorrelationAnalysis(82607, verbose=True)
prepData = a.prepare_coherence_for_plot(4, x_norm=x_norm, retdata=True)
b = CorrelationAnalysis(82556, verbose=True)
prepData2 = b.prepare_coherence_for_plot(3, x_norm=x_norm, retdata=True)
plot_correlation_comparison(prepData, prepData2, x_norm=x_norm)
# %%
