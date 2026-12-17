#%% imports

from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions import correlation_wrapper, show_spec_csd
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions import normalize_complex_1d, choose_mode, compute_psd_csd, compute_correlation_function, shift_correlation_function, scipy_correlation_function

from dataAnalysis.utils.utils import get_closest_ind

import numpy as np
from scipy import signal
import matplotlib.pyplot as plt
import pandas as pd


#%%
shots, isweep = [86611, 86613], 3

a = CorrelationAnalysis( shots[0], isweep )
a.plot_freq_pattern_sweep(3)

b = CorrelationAnalysis( shots[1], isweep )
b.plot_freq_pattern_sweep(3)


# #%%
# a = CorrelationAnalysis(86611, numDemod=True)
# z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep = a.get_normalized_data_isweep(3, ret=True)

# #%%
# from dataAnalysis.utils.utils import get_closest_ind
# ind_first_plat = get_closest_ind(t_reduced_list_ref_sweep[:,0], 1.1)
# delta_sweep = a.get_delta(isweep, retdata=True)

# #%%

# rho_s_plateaus_sweep = a.get_rho_s_plateau(isweep, retdata=True)
#%% 
def load_sweep_data_for_correlation(shot, isweep): 
    a = CorrelationAnalysis(shot, numDemod=False)
    z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep = a.get_normalized_data_isweep(isweep, ret=True)
    delta_sweep = a.get_delta(isweep, retdata=True)
    rho_s_plateaus_sweep = a.get_rho_s_plateau(isweep, retdata=True)
    rho_ref_sweep, rho_hop_sweep = a.get_raytracing_isweep(isweep, retdata=True)
    plateaus_indices = a.plateaus_indices
    return z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateaus_indices



def correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau, plot_every_csd=False): 
    
    # if nbplateau == 0:
    #     istart = 0
    #     iend = 20
    # elif nbplateau == 1:
    #     istart = 20
    #     iend = 40
    # elif nbplateau == 2:
    #     istart = 40
    #     iend = 60
    # elif nbplateau == 3:
    #     istart = 60
    #     iend = 80
    # elif nbplateau == 4:
    #     istart = 80
    #     iend = 100
    # else:
    #     raise ValueError(f'Unknown plateau number: {nbplateau}')
    
    istart = plateau_indices[nbplateau][0]
    iend = plateau_indices[nbplateau][1]+1
    
    print(f'Using indices from {istart} to {iend}')
    
    indplat = nbplateau#(np.arange(istart, iend)//20)[0]

    rho_loc = np.mean(rho_ref_sweep[istart:iend])
    z_list_ref = z_list_ref_sweep[istart:iend,:] 
    z_list_hop = z_list_hop_sweep[istart:iend,:] 
    t_reduced_list_ref = t_reduced_list_ref_sweep[istart:iend,:] 
    t_reduced_list_hop = t_reduced_list_hop_sweep[istart:iend,:] 
    delta = delta_sweep[istart:iend]
    rho_s_plateau = rho_s_plateaus_sweep[indplat]
    rholoc = np.mean(rho_ref_sweep[istart:iend])

    print(f'Using plateau {indplat} with rho_s = {rho_s_plateau:.2f} m and rholoc = {rholoc:.2f} m')


    corr_from_full = []
    
    #corr_from_fit = []
    
    #Correlation parameters
    nperseg=1024
    noverlap=512
    noise_freq_range=[0.9*4.9e6, 4.9e6]
    fmin=50e3
    fmax=10e6
    mode = 'full'
    csdmode='amp'  # 'amp', 'real', 'imag', 'phase
    fit_type='taylor' # 'gaussian', 'lorentzian', 'taylor'
    
    for i in range(20):
        
        #print(f'Processing frequency index {i}')

        z_ref = z_list_ref[i,:]
        z_hop = z_list_hop[i,:]
        t_ref = t_reduced_list_ref[i,:]
        t_hop = t_reduced_list_hop[i,:]

        dt = t_hop[1]-t_hop[0]

        z_hop_norm = normalize_complex_1d(z_hop)
        z_ref_norm = normalize_complex_1d(z_ref)

        z_ref, z_hop = choose_mode(z_ref_norm, z_hop_norm, mode=mode)

        try:
            specobjcsd, tcorr, corr_csd = correlation_wrapper(z_ref, z_hop, dt, nperseg=nperseg, noverlap=noverlap, noise_freq_range=noise_freq_range, fmin=fmin, fmax=fmax, fit_type=fit_type, csdmode=csdmode, verbose=False)

            corr_from_full.append(corr_csd)
            
            if plot_every_csd:
                show_spec_csd(specobjcsd, legend=True, show_curves=['fittedPSD', 'fit_gaussian', 'fit_lorentzian', 'fit_taylor'])
        
        except Exception as e:
            print(f'Could not show specobj for frequency index {i}: {e}')

    return delta, rho_s_plateau, rholoc, tcorr, np.array(corr_from_full)


def get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full):
    ''' 
    Compute the correlation function as a function of delta by choosing the delay for which the correlation is 
    maximum for each frequency.
    '''
    
    max_corr_from_full = np.max(np.sqrt(corr_from_full.real**2+corr_from_full.imag**2), axis=1)
    #max_corr_from_fit = np.max(np.sqrt(corr_from_fit.real**2+corr_from_fit.imag**2), axis=1)
    delay_full = tcorr[np.argmax(np.sqrt(corr_from_full.real**2+corr_from_full.imag**2), axis=1)]
    #delay_fit = tcorr_spec[np.argmax(np.sqrt(corr_from_fit.real**2+corr_from_fit.imag**2), axis=1)]

    return delay_full, max_corr_from_full


def plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full):
    colors = plt.cm.jet(np.linspace(0, 1, 20))

    fig, ax = plot_1d([],[], grid=True)
    ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')
    ax.set_xlabel(r'time delay [$\mu s$]')
    ax.set_ylabel(r'correlation')
    my_text(ax, 0.15, 0.88, r'$\rho$ = {:.2f}'.format(rholoc), fontsize=12)
    my_legend(ax)
    for i in range(corr_from_full.shape[0]):
        ax.plot(tcorr*1e6, np.sqrt(corr_from_full[i,:].real**2+corr_from_full[i,:].imag**2), 
                label=f'delta={delta[i]:.2f} m', alpha=0.6, color=colors[i])
        ax.scatter(tcorr[np.argmax(np.sqrt(corr_from_full[i,:].real**2+corr_from_full[i,:].imag**2))]*1e6, np.max(np.sqrt(corr_from_full[i,:].real**2+corr_from_full[i,:].imag**2)), color=colors[i], s=100, marker='o', edgecolor='k')
    ax.set_xlim(-4, 4)
    ax.set_ylim(-0.01, 1.1)
    ax.axhline(1, color='k', linestyle='--', linewidth=0.8)
    ax.axvline(0, color='k', linestyle='--', linewidth=0.8)

    fig, ax = plot_1d([],[], grid=True)
    ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')
    ax.set_xlabel(r'$\Delta / \rho_s$')
    ax.set_ylabel('correlation')
    my_text(ax, 0.15, 0.88, r'$\rho_s$ = {:.2f} mm'.format(rho_s_plateau*10) + '\n' + r'$\rho$ = {:.2f}'.format(rholoc), fontsize=12)
    ax.set_yscale('log')
    ax.axhline(1, color='k', linestyle='--', linewidth=0.8)
    ax.axvline(0, color='k', linestyle='--', linewidth=0.8)
    for i in range(len(delta)):
        ax.scatter(delta[i]/rho_s_plateau, max_corr_from_full[i], color=colors[i], s=100, marker='o', edgecolor='k')

    fig, ax = plot_1d([],[], grid=True)
    ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')
    ax.set_xlabel(r'$\Delta / \rho_s$')
    ax.set_ylabel(r'delay [$\mu s$]')
    my_text(ax, 0.15, 0.88, r'$\rho_s$ = {:.2f} mm'.format(rho_s_plateau*10) + '\n' + r'$\rho$ = {:.2f}'.format(rholoc), fontsize=12)
    ax.axhline(0, color='k', linestyle='--', linewidth=0.8)
    ax.axvline(0, color='k', linestyle='--', linewidth=0.8)
    ax.set_ylim(-3, 3)
    for i in range(len(delta)):
        ax.scatter(delta[i]/rho_s_plateau, delay_full[i]*1e6, color=colors[i], s=100, marker='o', edgecolor='k')


#%%
shotnb = 86611
isweep = 3

z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices = load_sweep_data_for_correlation(shotnb, isweep)

rho_86611 = []
lc_86611 = []

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = None
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86611.append(rho)
lc_86611.append(lc)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos =[0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86611.append(rho)
lc_86611.append(lc)

#%%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86611.append(rho)
lc_86611.append(lc)

#%%
nbplateau = 3
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86611.append(rho)
lc_86611.append(lc)


#%%
shotnb = 86613
isweep = 3

z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices = load_sweep_data_for_correlation(shotnb, isweep)

rho_86613 = []
lc_86613 = []
    
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [3,13]
ind_aval = [13,19]
ind_turb_pos = None
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86613.append(rho)
lc_86613.append(lc)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,17]
ind_aval = None
ind_turb_pos =[0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86613.append(rho)
lc_86613.append(lc)

#%%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86613.append(rho)
lc_86613.append(lc)

#%%
nbplateau = 3
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, plateau_indices, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False,  xunit='cm', retdata=True)


lc = data['lc']
rho = rholoc

rho_86613.append(rho)
lc_86613.append(lc)

# %%
fig, ax = plot_1d([],[], grid=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep} - lc vs rho')
ax.set_xlabel(r'$\rho$')
# ax.set_ylabel(r'$l_c$ [$\rho_s$]')
ax.set_ylabel(r'$l_c$ [cm]')
ax.scatter(rho_86611, np.array(lc_86611), color='red', s=100, marker='^', edgecolor='k',  label='86611')
ax.scatter(rho_86613, np.array(lc_86613), color='blue', s=100, marker='s', edgecolor='k', label='86613')   

my_legend(ax)
# %%
# %%

##############################

# Test with coherence 

##############################
#%%

#%%
from DBS.beamtracing.DBSbeam import _DBSbeam
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
import diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions as cF
import numpy as np 
import matplotlib.pyplot as plt
import scipy
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend
import pandas as pd

'''
Objective:
 - Compute first and second slopes of Deuterium discharges at different NBI powers
'''

#%%
#%%
df_T_NT = pd.DataFrame(columns = ['shot','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval','lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])


save_df = True

#%%
a=CorrelationAnalysis(86611, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [15,20]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)


ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)



#%%
ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)

#%%
ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau3']['delta']
fit_maxspectralcoh=prepData['plateau3']['fit_maxspectralcoh']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)

# %%
a=CorrelationAnalysis(86613, numDemod=True)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [7,15]
ind_aval = [0,7]
ind_turb_pos = [15,20]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['fit_maxspectralcoh']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)

#%%  
ind_turb = [9,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['fit_maxspectralcoh']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)



#%%
ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['fit_maxspectralcoh']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)

#%%
ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau3']['delta']
fit_maxspectralcoh=prepData['plateau3']['fit_maxspectralcoh']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT = pd.concat([df_T_NT, new_row], ignore_index=True)
# %%
fig, ax = plot_1d([],[], grid=True)
ax.set_title('Correlation length T vs NT')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$l_c$ [$\rho_s$]')
# ax.set_ylabel(r'$l_c$ [cm]')

lcminus_86611 = df_T_NT[df_T_NT['shot']==86611]['lc'].values
lcplus_86611 = df_T_NT[df_T_NT['shot']==86611]['lcplus'].values
lc_86611 = (lcminus_86611 + lcplus_86611)/2


yerr_lc_86611 = abs(lc_86611 - np.maximum(lcminus_86611, lcplus_86611)) + df_T_NT[df_T_NT['shot']==86611]['lcerr'].values + df_T_NT[df_T_NT['shot']==86611]['lcpluserr'].values
yerr_lc_86613 = abs(lc_86613 - np.maximum(lcminus_86613, lcplus_86613)) + df_T_NT[df_T_NT['shot']==86613]['lcerr'].values + df_T_NT[df_T_NT['shot']==86613]['lcpluserr'].values
    



lcminus_86613 = df_T_NT[df_T_NT['shot']==86613]['lc'].values
lcplus_86613 = df_T_NT[df_T_NT['shot']==86613]['lcplus'].values
lc_86613 = (lcminus_86613 + lcplus_86613)/2

ax.errorbar(df_T_NT[df_T_NT['shot']==86611]['rho'], lc_86611, yerr=yerr_lc_86611, fmt='^', color='red', markersize=10, markeredgecolor='k', label='86611')
ax.errorbar(df_T_NT[df_T_NT['shot']==86613]['rho'], lc_86613, yerr=yerr_lc_86613, fmt='s', color='blue', markersize=10, markeredgecolor='k', label='86613')
my_legend(ax, loc='lower left')


fig, ax = plot_1d([],[], grid=True)
ax.set_title('Correlation length T vs NT')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$l_c$ [cm]')
ax.errorbar(df_T_NT[df_T_NT['shot']==86611]['rho'], lc_86611*df_T_NT[df_T_NT['shot']==86611]['rho_s'], yerr=yerr_lc_86611*df_T_NT[df_T_NT['shot']==86611]['rho_s'], fmt='^', color='red', markersize=10, markeredgecolor='k', label='86611')
ax.errorbar(df_T_NT[df_T_NT['shot']==86613]['rho'], lc_86613*df_T_NT[df_T_NT['shot']==86613]['rho_s'], yerr=yerr_lc_86613*df_T_NT[df_T_NT['shot']==86613]['rho_s'], fmt='s', color='blue', markersize=10, markeredgecolor='k', label='86613')
my_legend(ax, loc='lower left')


#%%
##############################

# WITH AMPLITUDE CORRELATION

############################## 
# %%
df_T_NT_corr = pd.DataFrame(columns = ['shot','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval','lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])


save_df = True

#%%
a=CorrelationAnalysis(86611, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [1,15]
ind_aval = None
ind_turb_pos = None #[15,20]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)


ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)



#%%
ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)

#%%
ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau3']['delta']
fit_maxspectralcoh=prepData['plateau3']['raw_maxspectralcoh']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86611], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)

# %%
a=CorrelationAnalysis(86613, numDemod=False)
prepData = a.prepare_coherence_for_plot(3, x_norm='rho_s', retdata=True)

#%%
ind_turb = [4,15]
ind_aval = None #[0,4]
ind_turb_pos = None #[15,20]
delta=prepData['plateau0']['delta']
fit_maxspectralcoh=prepData['plateau0']['maxcorr']
err_fit_maxspectralcoh_list = prepData['plateau0']['err_fit_maxspectralcoh_list']
rho_s = prepData['plateau0']['rho_s_loc']
rho_loc = prepData['plateau0']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh,err=err_fit_maxspectralcoh_list, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)

#%%  
ind_turb = [2,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau1']['delta']
# fit_maxspectralcoh=prepData['plateau1']['raw_maxspectralcoh']
fit_maxspectralcoh=prepData['plateau1']['maxcorr']
rho_s = prepData['plateau1']['rho_s_loc']
rho_loc = prepData['plateau1']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,xunit='rho_s',  retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)



#%%
ind_turb = [3,15]
ind_aval = None
ind_turb_pos = [16,21]
delta=prepData['plateau2']['delta']
fit_maxspectralcoh=prepData['plateau2']['maxcorr']
rho_s = prepData['plateau2']['rho_s_loc']
rho_loc = prepData['plateau2']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True, impose_max=False)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)


#%%
ind_turb = [3,16]
ind_aval = None
ind_turb_pos = [15,21]
delta=prepData['plateau3']['delta']
fit_maxspectralcoh=prepData['plateau3']['raw_maxspectralcoh']
rho_s = prepData['plateau3']['rho_s_loc']
rho_loc = prepData['plateau3']['rho_loc']
ax,data = plot_correlation_slopes(delta, fit_maxspectralcoh, rho_s = rho_s, rho_loc=rho_loc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos, retdata=True)

new_row = pd.DataFrame({'shot': [86613], 'rho': [rho_loc], 'rho_s': [rho_s], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    df_T_NT_corr = pd.concat([df_T_NT_corr, new_row], ignore_index=True)
# %%
fig, ax = plot_1d([],[], grid=True)
ax.set_title('Correlation length T vs NT')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$l_c$ [$\rho_s$]')
# ax.set_ylabel(r'$l_c$ [cm]')

lcminus_86611 = df_T_NT_corr[df_T_NT_corr['shot']==86611]['lc'].values
lcplus_86611 = df_T_NT_corr[df_T_NT_corr['shot']==86611]['lcplus'].values
lc_86611 = lcplus_86611 #(lcminus_86611 + lcplus_86611)/2

lcminus_86613 = df_T_NT_corr[df_T_NT_corr['shot']==86613]['lc'].values
lcplus_86613 = df_T_NT_corr[df_T_NT_corr['shot']==86613]['lcplus'].values
lc_86613 = lcplus_86613 #(lcminus_86613 + lcplus_86613)/2


yerr_lc_86611 = abs(lc_86611 - np.maximum(lcminus_86611, lcplus_86611)) + df_T_NT_corr[df_T_NT_corr['shot']==86611]['lcerr'].values + df_T_NT_corr[df_T_NT_corr['shot']==86611]['lcpluserr'].values
yerr_lc_86613 = abs(lc_86613 - np.maximum(lcminus_86613, lcplus_86613)) + df_T_NT_corr[df_T_NT_corr['shot']==86613]['lcerr'].values + df_T_NT_corr[df_T_NT_corr['shot']==86613]['lcpluserr'].values
lcminus_86613 = df_T_NT_corr[df_T_NT_corr['shot']==86613]['lc'].values
lcplus_86613 = df_T_NT_corr[df_T_NT_corr['shot']==86613]['lcplus'].values
lc_86613 = (lcminus_86613 + lcplus_86613)/2

ax.errorbar(df_T_NT_corr[df_T_NT_corr['shot']==86611]['rho'], lc_86611, yerr=yerr_lc_86611, fmt='^', color='red', markersize=10, markeredgecolor='k', label='86611')
ax.errorbar(df_T_NT_corr[df_T_NT_corr['shot']==86613]['rho'], lc_86613, yerr=yerr_lc_86613, fmt='s', color='blue', markersize=10, markeredgecolor='k', label='86613')
my_legend(ax, loc='lower left')


fig, ax = plot_1d([],[], grid=True)
ax.set_title('Correlation length T vs NT')
ax.set_xlabel(r'$\rho$')
ax.set_ylabel(r'$l_c$ [cm]')
ax.errorbar(df_T_NT_corr[df_T_NT_corr['shot']==86611]['rho'], lc_86611*df_T_NT_corr[df_T_NT_corr['shot']==86611]['rho_s'], yerr=yerr_lc_86611*df_T_NT_corr[df_T_NT_corr['shot']==86611]['rho_s'], fmt='^', color='red', markersize=10, markeredgecolor='k', label='86611')
ax.errorbar(df_T_NT_corr[df_T_NT_corr['shot']==86613]['rho'], lc_86613*df_T_NT_corr[df_T_NT_corr['shot']==86613]['rho_s'], yerr=yerr_lc_86613*df_T_NT_corr[df_T_NT_corr['shot']==86613]['rho_s'], fmt='s', color='blue', markersize=10, markeredgecolor='k', label='86613')
my_legend(ax, loc='lower left')
# %%
