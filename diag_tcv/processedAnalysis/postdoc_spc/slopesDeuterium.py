#%% imports

from diag_tcv.dbsAnalysis.correlationAnalysis.correlationAnalysis import CorrelationAnalysis, plot_correlation_slopes
from dataAnalysis.utils.plot_utils import plot_1d, my_text, my_legend
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions import correlation_wrapper, show_spec_csd
from diag_tcv.dbsAnalysis.correlationAnalysis.correlationFunctions import normalize_complex_1d, choose_mode, compute_psd_csd, compute_correlation_function, shift_correlation_function, scipy_correlation_function



import numpy as np
from scipy import signal
import matplotlib.pyplot as plt
import pandas as pd
#%% 
dfDoubleSlope_postdocspc = pd.DataFrame(columns = ['NB1','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval',
           'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df = False


#%%

def load_sweep_data_for_correlation(shot, isweep): 
    a = CorrelationAnalysis(shot, numDemod=False)
    z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep = a.get_normalized_data_isweep(isweep, ret=True)
    delta_sweep = a.get_delta(isweep, retdata=True)
    rho_s_plateaus_sweep = a.get_rho_s_plateau(isweep, retdata=True)
    rho_ref_sweep, rho_hop_sweep = a.get_raytracing_isweep(isweep, retdata=True)
    return z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep



def correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False): 
    
    if nbplateau == 0:
        istart = 0
        iend = 20
    elif nbplateau == 1:
        istart = 20
        iend = 40
    elif nbplateau == 2:
        istart = 40
        iend = 60
    else:
        raise ValueError(f'Unknown plateau number: {nbplateau}')
    
    indplat = (np.arange(istart, iend)//20)[0]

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

        z_ref, z_hop = choose_mode(z_ref_norm, z_hop_norm, mode='full')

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
    ax.set_ylim(-1, 1)
    for i in range(len(delta)):
        ax.scatter(delta[i]/rho_s_plateau, delay_full[i]*1e6, color=colors[i], s=100, marker='o', edgecolor='k')


#%%
shotnb = 81069
isweep = 4


z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
# nbplateau = 0
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)

# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

# ind_turb = [5,17]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)

# new_row = pd.DataFrame({'NB1': [500], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)


nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
shotnb = 81069
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)


nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)

new_row = pd.DataFrame({'NB1': [500], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)


# %%
########### ##########
shot = 81069
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shot, isweep)

#%% 
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=True)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

ind_turb = [5,10]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shot = 81069
isweep = 7
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shot, isweep)
#%% 
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

ind_turb = [5,10]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shot = 81069
isweep = 8
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shot, isweep)
#%%
# nbplateau = 0
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

# ind_turb = [5,18]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [164], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [167], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
    
# %%
############ ##########
shot = 81069
isweep = 9
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shot, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [167], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [167], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shot = 81069
isweep = 10
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shot, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

ind_turb = [5,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [167], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
# nbplateau = 1
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [5,11]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
############ ##########
#### =========== ##########
############ ##########
shotnb = 81084
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

a = CorrelationAnalysis(shotnb,numDemod=True)
a.plot_heating_with_sweeps([4,5,6,7,8,9])
#%%
# nbplateau = 0
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=False)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)

# ind_turb = [5,13]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,3]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
############ ##########
shotnb = 81084
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [0,4]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

#%%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,3]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shotnb = 81084
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
############ ##########
shotnb = 81084
isweep = 7
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shotnb = 81084
isweep = 8
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
############ ##########
shotnb = 81084
isweep = 9
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
    
# %%
############ ##########
shotnb = 81084
isweep = 10
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,16]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
# nbplateau = 1
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [6,15]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [300], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
    
# %%
############ ##########
#### =========== ##########
############ ##########
shotnb = 81065
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

a = CorrelationAnalysis(shotnb,numDemod=True)
a.plot_heating_with_sweeps([4,5,6,7,8,9])
#%%
# nbplateau = 0
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [5,15]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [260], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [260], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81065
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [260], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [260], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81065
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
shotnb = 81065
isweep = 7
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,16]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81065
isweep = 8
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,19]
ind_aval = None
ind_turb_pos = [1,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [355], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,16]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [355], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81065
isweep = 9
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,20]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [355], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [355], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81065
isweep = 10
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,19]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [355], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
# nbplateau = 1
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [6,15]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [0], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
############ ##########
#### =========== ##########
############ ##########
shotnb = 82607
isweep = 3
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

a = CorrelationAnalysis(shotnb,numDemod=True)
a.plot_heating_with_sweeps([3,4,5,6,7])


#%%
# nbplateau = 0
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [5,15]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)


#%%
shotnb = 82607
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [250], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
shotnb = 82607
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
'''
FAILS AT FREQUENCY 18 FOR SOME REASON: FIT DOES NOT WORK?


# nbplateau = 2
# delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau, plot_every_csd=True)
# delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
# plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


# ind_turb = [6,13]
# ind_aval = None
# ind_turb_pos = [0,5]
# ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
# ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

# new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
#                         'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

# if save_df:
#     dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
'''
#%%
shotnb = 82607
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)

#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,20]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [140], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 82615
isweep = 3
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 82615
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [406], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
shotnb = 82615
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,16]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
shotnb = 82615
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)
    

# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'NB1': [330], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df:
    dfDoubleSlope_postdocspc = pd.concat([dfDoubleSlope_postdocspc, new_row], ignore_index=True)

# %%
############# ##########
#### =========== ##########
############# ##########
if save_df:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_postdocspc.to_csv(data_path + 'correlationLengthDeuteriumPostdocspc.csv')


# %%
############# ########## ############# ########## ############# ##########
#### =========== ########## #### =========== ########## #### =========== ##########
############# ########## ############# ########## ############# ##########
# ECH heated plasmas 

dfDoubleSlope_ech_postdocspc = pd.DataFrame(columns = ['NB1','rho', 'rho_s', 'lc', 'lcplus', 'laval', 'Caval',
           'lcerr', 'lcpluserr', 'lavalerr', 'Cavalerr'])

save_df_ech = False


#%% 
shotnb = 81087
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
    
# %%
shotnb = 81087
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)


# %%
shotnb = 82611
isweep = 3
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   

# %%
shotnb = 82611
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [7,15]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [590], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   
    
# %%
shotnb = 82611
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [1,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   

# %%
shotnb = 82611
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [810], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   
    
# %%############# ##########
#### =========== ##########
############# ##########
shotnb = 82612
isweep = 3
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   
    
# %%
shotnb = 82612
isweep = 4
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,17]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [890], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   

# %%
shotnb = 82612
isweep = 5
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,18]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   
    
# %%
shotnb = 82612
isweep = 6
z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep = load_sweep_data_for_correlation(shotnb, isweep)
#%%
nbplateau = 0
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 1
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [5,13]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)
# %%
nbplateau = 2
delta, rho_s_plateau, rholoc, tcorr, corr_from_full = correlation_sweep_wrapper(z_list_ref_sweep, z_list_hop_sweep, t_reduced_list_ref_sweep, t_reduced_list_hop_sweep, delta_sweep, rho_s_plateaus_sweep, rho_ref_sweep, rho_hop_sweep, nbplateau)
delay_full, max_corr_from_full = get_correlation_function(delta, rho_s_plateau, rholoc, tcorr, corr_from_full)
plot_correlation_results(shotnb, isweep, nbplateau, delta, rho_s_plateau, rholoc, tcorr, corr_from_full, delay_full, max_corr_from_full)


ind_turb = [6,14]
ind_aval = None
ind_turb_pos = [0,5]
ax,data = plot_correlation_slopes(delta/rho_s_plateau, max_corr_from_full, rho_s = rho_s_plateau, rho_loc=rholoc, ind_turb=ind_turb, ind_aval=ind_aval, ind_turb_pos=ind_turb_pos,exclude_aval=None, impose_max=False, retdata=True)
ax.set_title(f'Shot {shotnb}, sweep {isweep}, plateau {nbplateau}')

new_row = pd.DataFrame({'ECH': [1180], 'rho': [rholoc], 'rho_s': [rho_s_plateau], 'lc': [data['lc']], 'lcplus': [data['lcplus']], 'laval': [data['laval']], 'Caval': [data['Caval']],
                        'lcerr': [data['lcerr']], 'lcpluserr': [data['lcpluserr']], 'lavalerr': [data['lavalerr']], 'Cavalerr': [data['Cavalerr']]})

if save_df_ech:
    dfDoubleSlope_ech_postdocspc = pd.concat([dfDoubleSlope_ech_postdocspc, new_row], ignore_index=True)   
    
# %%
############# ##########
#### =========== ##########
############# ##########
if save_df_ech:
    data_path='/home/panico/tcv-toolkit/diag_tcv/processedAnalysis/postdoc_spc/'
    dfDoubleSlope_ech_postdocspc.to_csv(data_path + 'correlationLengthDeuteriumPostdocspcECH.csv')

# %%
